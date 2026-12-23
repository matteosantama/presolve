// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Mutable working model and shared rule transformations. Every mutation
//! updates sparse views, locks, dirty activities, and rule queues together.
//! Record families in `crate::rules` drive the mutations; the recovery tape
//! records them for `crate::postsolve` to reverse.
//! Native dual signs satisfy:
//! `P x + c = A^T y + z`, with positive multipliers on lower bounds.

pub(crate) mod activity;
mod edits;
mod export;
mod input;
pub(crate) mod objective;
pub(crate) mod queues;
mod substitution;
pub(crate) mod tape;

pub(crate) use input::Input;
pub(crate) use substitution::SubstitutionFailure;

use crate::{
    matrix::{linked::LinkedMatrix, sparse::Entries},
    model::{
        activity::{Activity, Locks},
        objective::Objective,
        queues::Queues,
        tape::{Certificate, Equation, Point, Record, Recovery, RecoveryTape},
    },
    problem::Bounds,
    result::{ReductionKind, Reductions, RuleId, Size},
};
use std::{sync::Arc, time::Instant};

/// Working row domains; conic coordinates remain distinct from ranged linear rows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum RowDomain {
    Linear(Bounds),
    Cone { rhs: f64, block: usize },
    Deleted,
}

pub(crate) struct Model {
    pub a: LinkedMatrix,
    pub objective: Objective,
    pub rows: Vec<RowDomain>,
    pub bounds: Vec<Bounds>,
    pub alive: Vec<bool>,
    pub locks: Vec<Locks>,
    pub queues: Queues,
    pub postsolve: RecoveryTape,
    activities: Vec<Activity>,
    /// Previous coefficients of the row being replaced, kept between calls
    /// so row edits do not allocate a fresh copy each time.
    row_scratch: Entries,
    /// Contiguous staging storage reused across accepted and rejected substitutions.
    substitution_scratch: substitution::Scratch,
    /// Snapshot of each linear row for the tape, shared until the row's
    /// coefficients or sides change. Repeated propagation rounds over an
    /// unchanged row then reuse one copy instead of taking one per round.
    equations: Vec<Option<Arc<Equation>>>,
    pub revision: usize,
    /// Bumped by every row-domain or matrix edit, but not by variable-bound
    /// changes; the parallel-row scan reads nothing else.
    pub rows_revision: usize,
    /// Revision at which the last fruitless parallel-row / parallel-column
    /// scan ran, so an exact repeat on an unchanged model is skipped.
    pub parallel_rows_seen: usize,
    pub parallel_columns_seen: usize,
    pub coupled_fix_seen: usize,
    /// Run configuration, applied once by `configure`.
    pub settings: crate::settings::Settings,
    pub dual_scratch: crate::rules::dual_propagation::DualScratch,
    pub dominated_scratch: crate::rules::dominated_columns::DominatedScratch,
    pub equality_stats: crate::result::EqualityStats,
    /// Hessian revision plus one at which a coupled column's elimination was
    /// last rejected, so cleanup does not retry it on every visit.
    pub elimination_rejected: Vec<usize>,
    pub deadline: Option<Instant>,
    pub cones: Vec<crate::problem::Cone>,
    pub cone_rows: Vec<Vec<usize>>,
    /// Record credited with reductions recorded from now on; `None` before
    /// scheduling starts.
    pub rule: Option<RuleId>,
    pub reductions: Reductions,
}

/// Inverse of a compact-to-stable map; unmapped stable indices hold `usize::MAX`.
fn inverse(map: &[usize], len: usize) -> Vec<usize> {
    let mut out = vec![usize::MAX; len];
    for (at, &j) in map.iter().enumerate() {
        out[j] = at;
    }
    out
}

/// Translate a right-hand side under x_k = offset + ... . Infinite sides
/// remain infinite; overflow of a formerly finite side rejects the rule.
pub(crate) fn shifted(domain: RowDomain, shift: f64) -> Option<RowDomain> {
    if !shift.is_finite() {
        return None;
    }
    let side = |value: f64| {
        if value.is_finite() {
            (value - shift).is_finite().then_some(value - shift)
        } else {
            Some(value)
        }
    };
    Some(match domain {
        RowDomain::Linear(b) => RowDomain::Linear(Bounds {
            lower: side(b.lower)?,
            upper: side(b.upper)?,
        }),
        RowDomain::Cone { rhs, block } => RowDomain::Cone {
            rhs: side(rhs)?,
            block,
        },
        RowDomain::Deleted => return None,
    })
}

impl Model {
    fn size(&self) -> Size {
        let mut size = Size {
            variables: self.alive.iter().filter(|&&v| v).count(),
            p_nonzeros: self.objective.p.nnz(),
            ..Size::default()
        };
        for (i, row) in self.rows.iter().enumerate() {
            match row {
                RowDomain::Linear(_) => {
                    size.linear_rows += 1;
                    size.a_nonzeros += self.a.row(i).len();
                }
                RowDomain::Cone { .. } => {
                    size.conic_rows += 1;
                    size.g_nonzeros += self.a.row(i).len();
                }
                RowDomain::Deleted => (),
            }
        }
        size
    }

    pub fn set_cones(&mut self, cones: Vec<crate::problem::Cone>) {
        if cones.is_empty() {
            return;
        }
        self.cone_rows = vec![Vec::new(); cones.len()];
        for (i, row) in self.rows.iter().enumerate() {
            if let RowDomain::Cone { block, .. } = *row {
                self.cone_rows[block].push(i);
            }
        }
        self.cones = cones;
    }

    pub fn from_parts(
        a: LinkedMatrix,
        objective: Objective,
        rows: Vec<RowDomain>,
        bounds: Vec<Bounds>,
    ) -> Self {
        let n = bounds.len();
        let m = rows.len();
        // Lock counts are order independent, so sweep in storage order.
        let mut locks = vec![Locks::default(); n];
        for (row, col, value) in a.storage_entries() {
            locks[col].add(Locks::contribution(value, rows[row]));
        }
        let queues = Queues::new(&a, &rows, &bounds);
        Self {
            a,
            objective,
            rows,
            bounds,
            alive: vec![true; n],
            locks,
            queues,
            postsolve: RecoveryTape::default(),
            activities: vec![Activity::STALE; m],
            row_scratch: Vec::new(),
            substitution_scratch: Default::default(),
            equations: vec![None; m],
            revision: 0,
            rows_revision: 0,
            parallel_rows_seen: usize::MAX,
            parallel_columns_seen: usize::MAX,
            coupled_fix_seen: usize::MAX,
            settings: crate::settings::Settings::default(),
            dual_scratch: Default::default(),
            dominated_scratch: Default::default(),
            equality_stats: crate::result::EqualityStats::default(),
            elimination_rejected: vec![0; n],
            deadline: None,
            cones: vec![],
            cone_rows: vec![],
            rule: None,
            reductions: Reductions::default(),
        }
    }

    /// A linear column: alive, absent from the Hessian, and absent from every
    /// conic row, so its reduced cost is `c_j - Σ a_ij y_i` over linear rows.
    pub fn linear_column(&self, j: usize) -> bool {
        self.alive[j]
            && self.objective.p.column(j).is_empty()
            && (self.cones.is_empty()
                || self
                    .a
                    .column(j)
                    .iter()
                    .all(|(i, _)| matches!(self.rows[i], RowDomain::Linear(_))))
    }

    /// Credit reductions to `rule` until the next call. Every rule entry
    /// point calls this first, so nested primitives need no bookkeeping.
    pub fn enter(&mut self, rule: RuleId) {
        self.rule = Some(rule);
    }
    /// Credit reductions made inside `f` to `rule`, then restore the caller's.
    pub fn with_rule<T>(&mut self, rule: RuleId, f: impl FnOnce(&mut Self) -> T) -> T {
        let previous = self.rule.replace(rule);
        let out = f(self);
        self.rule = previous;
        out
    }
    /// Count a reduction that leaves no recovery record.
    pub fn count(&mut self, kind: ReductionKind) {
        if let Some(rule) = self.rule {
            self.reductions.add(rule, kind);
        }
    }
    /// Append a recovery record and count it for the current rule.
    pub fn record(&mut self, record: Record) {
        if let Some(kind) = record.kind() {
            self.count(kind);
        }
        self.postsolve.records.push(record);
    }

    pub fn configure(&mut self, settings: &crate::settings::Settings, deadline: Option<Instant>) {
        self.settings = settings.clone();
        self.settings.propagation = settings.propagation.sanitized();
        self.deadline = deadline;
    }

    pub fn equation(&mut self, row: usize) -> Option<Arc<Equation>> {
        let RowDomain::Linear(bounds) = self.rows[row] else {
            return None;
        };
        let equation = self.equations[row].get_or_insert_with(|| {
            Arc::new(Equation {
                row,
                entries: self.a.row(row).to_vec(),
                bounds,
            })
        });
        Some(Arc::clone(equation))
    }

    /// Structural edits are infrequent relative to activity queries. Cache
    /// activities until an incident bound or coefficient changes; recomputing
    /// dirty rows also avoids cumulative subtract/add cancellation error.
    #[inline]
    pub fn activity(&mut self, row: usize) -> Activity {
        if self.activities[row].is_stale() {
            self.recompute_activity(row);
        }
        self.activities[row]
    }

    // Keep the recomputation loop out of the frequently inlined cache-hit path.
    #[inline(never)]
    pub(crate) fn recompute_activity(&mut self, row: usize) {
        self.activities[row] = Activity::compute(self.a.row(row), &self.bounds);
    }

    pub fn residual_activity(&self, row: usize, column: usize) -> Activity {
        // This direct path is the cancellation fallback for the propagation
        // rule, which first tries subtracting from cached extremes.
        Activity::compute_excluding(self.a.row(row), &self.bounds, column)
    }

    /// A zero point in working coordinates, for certificates and probes.
    pub(crate) fn point(&self) -> Point {
        Point::zeros(self.bounds.len(), self.rows.len())
    }

    /// Farkas certificate with multipliers `y` on rows and `z` on columns.
    pub(super) fn primal_certificate(
        &self,
        y: impl IntoIterator<Item = (usize, f64)>,
        z: impl IntoIterator<Item = (usize, f64)>,
    ) -> Certificate {
        let mut point = self.point();
        for (i, v) in y {
            point.y[i] = v;
        }
        for (j, v) in z {
            point.z[j] = v;
        }
        Certificate {
            mode: Recovery::PrimalInfeasibility,
            point,
        }
    }

    /// Recession direction with the given nonzero components.
    pub(super) fn dual_certificate(
        &self,
        x: impl IntoIterator<Item = (usize, f64)>,
    ) -> Certificate {
        let mut point = self.point();
        for (j, v) in x {
            point.x[j] = v;
        }
        Certificate {
            mode: Recovery::DualInfeasibility,
            point,
        }
    }

    /// Fixing changes coupled linear coefficients as well as row sides.
    /// No state changes if any transformed coefficient would be nonfinite.
    pub fn fix(&mut self, column: usize, value: f64) -> bool {
        assert!(self.alive[column]);
        // `shifted` is pure, so check every row first and recompute while
        // applying rather than collecting the domains.
        if !self
            .a
            .column(column)
            .iter()
            .all(|(i, a)| shifted(self.rows[i], a * value).is_some())
        {
            return false;
        }
        let Ok(gradient) = self
            .objective
            .substitute(column, value, &[], 0, false, None)
        else {
            return false;
        };
        for &(j, _) in &gradient.terms {
            self.queues.column_changed(j, &self.a);
        }
        self.alive[column] = false;
        let bounds = self.bounds[column];
        let entries = self.a.remove_column(column);
        for &(i, a) in &entries {
            let domain = shifted(self.rows[i], a * value).expect("checked above");
            self.locks[column].remove(Locks::contribution(a, self.rows[i]));
            self.rows[i] = domain;
            // Keep the cached activity warm: the removed term is the column's
            // old contribution, so subtracting it is the same incremental
            // update a bound change makes. Rules that fix many columns of
            // shared long rows would otherwise recompute those rows each time.
            let mut kept = self.activities[i];
            kept.shift_bound(a, bounds, Bounds::fixed(0.0));
            self.refresh_row(i, kept);
        }
        self.record(Record::Fixed {
            column,
            value,
            gradient,
            entries,
        });
        self.revision += 1;
        true
    }

    pub fn aggregate(&mut self, keep: usize, removed: usize, ratio: f64, tolerance: f64) -> bool {
        if !ratio.is_finite()
            || ratio == 0.0
            || !self.objective.parallel(keep, removed, ratio, tolerance)
        {
            return false;
        }
        let b = self.bounds[keep];
        let c = self.bounds[removed];
        let (l, u) = if ratio > 0.0 {
            (c.lower, c.upper)
        } else {
            (c.upper, c.lower)
        };
        let lower = b.lower + ratio * l;
        let upper = b.upper + ratio * u;
        if lower.is_nan()
            || upper.is_nan()
            || (b.lower.is_finite() && l.is_finite() && !lower.is_finite())
            || (b.upper.is_finite() && u.is_finite() && !upper.is_finite())
        {
            return false;
        }
        self.record(Record::ParallelColumns {
            keep,
            removed,
            ratio,
            keep_bounds: b,
            removed_bounds: c,
        });
        self.set_bounds(keep, Bounds { lower, upper });
        self.alive[removed] = false;
        for (i, a) in self.a.remove_column(removed) {
            self.locks[removed].remove(Locks::contribution(a, self.rows[i]));
            self.refresh_row(i, Activity::STALE);
        }
        for (j, _) in self.objective.p.column(removed) {
            self.queues.column_changed(j, &self.a);
        }
        self.objective.aggregate(removed);
        self.revision += 1;
        true
    }

    /// Minimize a free column that no row contains out of the objective. The
    /// stationarity condition `p_jj x_j + Σ p_jk x_k + c_j = 0` is an affine
    /// substitution, so the Hessian update is the same Schur complement the
    /// equality substitutions apply, under the same fill limit. Net Hessian
    /// growth is never allowed here: a chain of such eliminations is a dense
    /// factorization, which is the solver's job.
    pub fn eliminate_coupled(&mut self, column: usize, max_fill: usize) -> bool {
        debug_assert!(self.a.column(column).is_empty() && self.bounds[column] == Bounds::FREE);
        let diagonal = self.objective.p.get(column, column);
        if !diagonal.is_finite() || diagonal <= 0.0 {
            return false;
        }
        let offset = -self.objective.c[column] / diagonal;
        let slopes: Entries = self
            .objective
            .p
            .row(column)
            .iter()
            .filter(|&(k, _)| k != column)
            .map(|(k, p)| (k, -p / diagonal))
            .collect();
        if !offset.is_finite() || slopes.iter().any(|&(_, s)| !s.is_finite()) {
            return false;
        }
        if self
            .objective
            .substitute(column, offset, &slopes, max_fill, false, self.deadline)
            .is_err()
        {
            return false;
        }
        for &(k, _) in &slopes {
            self.queues.column_changed(k, &self.a);
        }
        self.alive[column] = false;
        self.record(Record::Eliminated {
            column,
            offset,
            slopes,
        });
        self.revision += 1;
        true
    }

    /// Symbolic-infinity elimination, restricted to a flat quadratic
    /// direction. The rule supplies the unlocked direction proof.
    pub fn remove_unlocked(&mut self, column: usize) {
        assert!(self.objective.p.column(column).is_empty() && self.objective.c[column] == 0.0);
        let rows: Vec<_> = self
            .a
            .column(column)
            .iter()
            .map(|(i, _)| i)
            .collect::<Vec<_>>()
            .into_iter()
            .map(|i| {
                self.equation(i)
                    .expect("a cone row locks both directions")
                    .as_ref()
                    .clone()
            })
            .collect();
        self.alive[column] = false;
        for equation in &rows {
            self.clear_row(equation.row);
        }
        self.record(Record::Unlocked {
            column,
            bounds: self.bounds[column],
            rows,
        });
        self.revision += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::sparse::SymmetricMatrix;

    #[test]
    fn propagation_rechecks_roundoff_in_cached_row_contradictions() {
        for sign in [1.0, -1.0] {
            let old = [10_000_000.2, 10_000_000.4, 1.0];
            let mut model = Model::from_parts(
                LinkedMatrix::from_columns(1, 3, |_| std::iter::once((0, sign))),
                Objective {
                    p: SymmetricMatrix::zeros(3),
                    c: vec![0.0; 3],
                    constant: 0.0,
                    scratch: Default::default(),
                },
                vec![RowDomain::Linear(if sign > 0.0 {
                    Bounds {
                        lower: f64::NEG_INFINITY,
                        upper: 0.0,
                    }
                } else {
                    Bounds {
                        lower: 0.0,
                        upper: f64::INFINITY,
                    }
                })],
                old.map(|lower| Bounds {
                    lower,
                    upper: f64::INFINITY,
                })
                .to_vec(),
            );
            model.activity(0);
            // Each update passes the local cancellation guard, but earlier
            // rounding survives after every finite contribution reaches zero.
            for j in 0..3 {
                model.set_bounds(
                    j,
                    Bounds {
                        lower: 0.0,
                        upper: f64::INFINITY,
                    },
                );
            }
            let cached = model.activity(0);
            assert!(if sign > 0.0 {
                cached.min.value().unwrap() > 1.5e-9
            } else {
                cached.max.value().unwrap() < -1.5e-9
            });
            assert!(model.propagate_bounds().is_ok());
            assert!(model.bounds.iter().all(|b| *b == Bounds::fixed(0.0)));

            // A real contradiction must still be reported on either side.
            model.set_bounds(0, Bounds::fixed(1.0));
            assert!(model.propagate_bounds().is_err());
        }
    }
}
