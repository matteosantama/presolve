// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Substitute singleton columns and doubleton or short equalities.
//! Shared model mutations account for Hessian fill and gradient recovery.

use super::pivot::{Pivot, stable_pivot};
use crate::{
    model::{Model, RowDomain, SubstitutionFailure},
    problem::Bounds,
    result::{EqualityStats, RuleId},
    settings::WorkLimit,
};
use std::time::Instant;

impl EqualityStats {
    fn reject(&mut self, reason: SubstitutionFailure) {
        self.rejected_updates += 1;
        match reason {
            SubstitutionFailure::Numerical => self.numerical_rejections += 1,
            SubstitutionFailure::ConstraintFill => self.constraint_fill_rejections += 1,
            SubstitutionFailure::QuadraticFill => self.quadratic_fill_rejections += 1,
            SubstitutionFailure::HessianGrowth => self.hessian_growth_rejections += 1,
            SubstitutionFailure::Deadline => self.deadline_rejections += 1,
        }
    }
}

impl Model {
    /// Equality substitution with bounded stable alternatives and sparse-work scoring.
    pub fn short_equalities(&mut self, deadline: Instant) {
        self.enter(RuleId::ShortEqualities);
        let options = self.settings.equalities;
        let requeue = !matches!(options.work_limit, WorkLimit::Default);
        let mut work = options.work_limit.resolve(self.a.nnz().saturating_mul(2));
        let mut candidates = Vec::new();
        for i in self.queues.short_equalities.take_round() {
            if work == 0 || Instant::now() >= deadline {
                if !requeue {
                    break;
                }
                self.queues.short_equalities.push(i);
                continue;
            }
            let RowDomain::Linear(bounds) = self.rows[i] else {
                continue;
            };
            if !bounds.equality() {
                continue;
            }
            self.short_pivots(i, &mut candidates);
            let mut deferred = false;
            for &pivot in &candidates {
                let j = pivot.column;
                if Instant::now() >= deadline {
                    deferred = true;
                    break;
                }
                let cost = pivot.work(self);
                if cost > work {
                    self.equality_stats.work_rejections += 1;
                    deferred = true;
                    continue;
                }
                work -= cost;
                self.equality_stats.estimated_work =
                    self.equality_stats.estimated_work.saturating_add(cost);
                let effective = if self.bounds[j] == Bounds::FREE {
                    Bounds::FREE
                } else {
                    let implied = self.pivot_range(i, j, self.a.get(i, j), bounds.lower);
                    self.non_implied_bounds(j, implied)
                };
                let fill = pivot.fill_limit(self, i, effective);
                self.equality_stats.attempts += 1;
                match self.substitute(i, j, effective, fill) {
                    Ok(()) => {
                        self.equality_stats.accepted += 1;
                        deferred = false;
                        break;
                    }
                    Err(reason) => self.equality_stats.reject(reason),
                }
            }
            if deferred && requeue {
                self.queues.short_equalities.push(i);
            }
        }
    }

    fn short_pivots(&mut self, i: usize, candidates: &mut Vec<Pivot>) {
        let options = self.settings.equalities;
        candidates.clear();
        self.equality_stats.rows_examined += 1;
        let row = self.a.row(i);
        let length = row.len();
        if length < 3 || length > options.max_row_length || options.max_pivot_attempts == 0 {
            self.equality_stats.structural_rejections += 1;
            return;
        }
        // The bound and Hessian tests reject most candidates; load the
        // column header and the row maximum only for the survivors.
        let priority = |p: &Pivot| {
            (
                self.bounds[p.column] != Bounds::FREE,
                p.rank(options),
                p.column,
            )
        };
        let mut largest = None;

        for (j, a) in row {
            if (options.require_free_variable && self.bounds[j] != Bounds::FREE)
                || (options.require_linear_variable && !self.objective.p.column(j).is_empty())
            {
                self.equality_stats.structural_rejections += 1;
                continue;
            }
            let degree = self.a.column(j).len();
            if degree < options.min_column_length || degree > options.max_column_length {
                self.equality_stats.structural_rejections += 1;
                continue;
            }
            let largest = *largest
                .get_or_insert_with(|| row.iter().map(|(_, a)| a.abs()).fold(0.0, f64::max));
            if !stable_pivot(a, largest, options.relative_pivot) {
                self.equality_stats.pivot_rejections += 1;
                continue;
            }
            let pivot = Pivot::new(self, j, degree, length);
            if options.max_pivot_attempts == 1 && !candidates.is_empty() {
                if priority(&pivot) < priority(&candidates[0]) {
                    candidates[0] = pivot;
                }
            } else {
                candidates.push(pivot);
            }
        }
        if options.max_pivot_attempts > 1 {
            Pivot::shortlist(candidates, options.max_pivot_attempts, priority);
        }
    }

    /// Bounds of the pivot value when its row is made tight at `rhs`.
    /// These prove which original bounds can be removed with the column.
    fn pivot_range(&self, row: usize, column: usize, pivot: f64, rhs: f64) -> Bounds {
        let residual = self.residual_activity(row, column);
        let (lower, upper) = if pivot > 0.0 {
            (residual.max.value(), residual.min.value())
        } else {
            (residual.min.value(), residual.max.value())
        };
        Bounds {
            lower: lower.map_or(f64::NEG_INFINITY, |v| (rhs - v) / pivot),
            upper: upper.map_or(f64::INFINITY, |v| (rhs - v) / pivot),
        }
    }

    pub(super) fn non_implied_bounds(&self, column: usize, implied: Bounds) -> Bounds {
        let b = self.bounds[column];
        Bounds {
            lower: if implied.lower.is_finite() && implied.lower >= b.lower {
                f64::NEG_INFINITY
            } else {
                b.lower
            },
            upper: if implied.upper.is_finite() && implied.upper <= b.upper {
                f64::INFINITY
            } else {
                b.upper
            },
        }
    }

    fn singleton_bounds(&mut self, i: usize, j: usize, a: f64, rhs: f64) -> Bounds {
        let b = self.bounds[j];
        if b == Bounds::FREE {
            return b;
        }
        // With both bounds still needed, no singleton substitution is possible.
        // Screen these columns in constant time on wide rows. Recompute the
        // residual directly before discarding any bound.
        if b.lower.is_finite() && b.upper.is_finite() {
            let (lo, hi) = self
                .activity(i)
                .implied(a, b, Bounds::fixed(rhs), || self.residual_activity(i, j));
            let (lo, hi) = if a > 0.0 { (lo, hi) } else { (hi, lo) };
            if lo.is_none_or(|l| self.separated(b.lower, l))
                && hi.is_none_or(|u| self.separated(u, b.upper))
            {
                return b;
            }
        }
        self.non_implied_bounds(j, self.pivot_range(i, j, a, rhs))
    }

    pub fn singleton_columns(&mut self) {
        self.enter(RuleId::SingletonColumns);
        let max_fill = self.settings.substitution.max_fill;
        // A neighbour's bound may make this column implied free without
        // changing its own degree. Inspect each affected row once per round.
        for i in self.queues.changed_activities.take_singleton_round() {
            // A deleted row has no entries, so its singleton count is zero.
            if self.a.row_singletons(i) == 0 {
                continue;
            }
            for (j, _) in self.a.row(i) {
                if self.a.column(j).len() == 1 {
                    self.queues.singleton_columns.push(j);
                }
            }
        }
        for j in self.queues.singleton_columns.take_round() {
            if self.deadline.is_some_and(|d| Instant::now() >= d) {
                break;
            }
            if !self.alive[j] {
                continue;
            }
            let column = self.a.column(j);
            if column.len() != 1 {
                continue;
            };
            let (i, a) = column.iter().next().unwrap();
            let RowDomain::Linear(b) = self.rows[i] else {
                continue;
            };
            if self.a.row(i).len() <= 1 {
                continue;
            }
            if b.equality() {
                let effective = self.singleton_bounds(i, j, a, b.lower);
                // Defer columns with two non-implied bounds to the doubleton rule.
                if effective.lower.is_finite() && effective.upper.is_finite() {
                    continue;
                }
                // A small pivot can repeatedly amplify curvature and create
                // a huge objective constant that later cancels at the solution.
                // Defer curved singletons to a better-scaled doubleton pivot.
                if !self.objective.p.column(j).is_empty()
                    && self.a.row(i).iter().any(|(_, v)| v.abs() > a.abs())
                {
                    continue;
                }
                let _ = self.substitute(i, j, effective, max_fill);
                continue;
            }
            // A linear singleton prefers a particular side of its row. A
            // coupled or curved objective may prefer an interior point, so
            // the LP inequality-to-equality rule does not apply to it.
            if !self.objective.p.column(j).is_empty() {
                continue;
            }
            let c = self.objective.c[j];
            let rhs = if c / a > 0.0 {
                b.lower
            } else if c / a < 0.0 {
                b.upper
            } else if b.lower.is_finite() {
                b.lower
            } else {
                b.upper
            };
            // Infinite improving sides are handled by simple_dual_fix, which
            // also constructs the recession certificate.
            if !rhs.is_finite() {
                continue;
            }
            let effective = self.singleton_bounds(i, j, a, rhs);
            let reachable = if c > 0.0 {
                !effective.lower.is_finite()
            } else if c < 0.0 {
                !effective.upper.is_finite()
            } else {
                effective == Bounds::FREE
            };
            if reachable {
                let _ = self.substitute_on_side(i, j, rhs, effective, max_fill);
            }
        }
    }

    pub fn doubleton_equalities(&mut self) {
        self.enter(RuleId::DoubletonEqualities);
        let round = self.queues.doubleton_rows.take_round();
        self.batch_doubleton_chains(&round);
        self.doubleton_round(round);
    }

    fn doubleton_round(&mut self, round: Vec<usize>) {
        for i in round {
            if self.deadline.is_some_and(|d| Instant::now() >= d) {
                break;
            }
            if !matches!(self.rows[i],RowDomain::Linear(b) if b.equality()) {
                continue;
            }
            let row = self.a.row(i);
            if row.len() != 2 {
                continue;
            };
            let mut entries = row.iter();
            let (j, a) = entries.next().unwrap();
            let (k, b) = entries.next().unwrap();
            let nj = self.a.column(j).len();
            let nk = self.a.column(k).len();
            // Prefer singleton pivots, then integral substitution
            // ratio, then the shorter column. QP fill is checked afterwards.
            let integer = |v: f64| v.is_finite() && (v - v.round()).abs() <= 1e-12 * v.abs();
            let quadratic =
                !self.objective.p.column(j).is_empty() || !self.objective.p.column(k).is_empty();
            // Every new survivor entry replaces a deleted pivot entry. The
            // equality loses at least one entry even if retained for bounds.
            // Unit slope avoids coefficient scaling; linear columns leave P unchanged.
            let max_fill = if self.settings.substitution.allow_unit_doubleton_fill
                && !quadratic
                && a.abs() == b.abs()
            {
                usize::MAX
            } else {
                self.settings.substitution.max_fill
            };
            let remove_j = if quadratic && a.abs() != b.abs() {
                // LP's integral-ratio preference may repeatedly square an
                // amplifying factor in P. Use the larger pivot for QPs.
                a.abs() > b.abs()
            } else if nj == 1 && nk != 1 {
                true
            } else if nk == 1 && nj != 1 {
                false
            } else if integer(b / a) != integer(a / b) {
                integer(b / a)
            } else {
                nj < nk
            };
            let (first, second, ratio) = if remove_j {
                (j, k, b / a)
            } else {
                (k, j, a / b)
            };
            // Only linear doubletons can retry the other pivot safely.
            if !ratio.is_finite() || !(1e-7..=1e7).contains(&ratio.abs()) {
                continue;
            }
            if self
                .substitute(i, first, self.bounds[first], max_fill)
                .is_err()
                && !quadratic
            {
                let _ = self.substitute(i, second, self.bounds[second], max_fill);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        matrix::{linked::LinkedMatrix, sparse::SymmetricMatrix},
        model::{
            objective::Objective,
            tape::{Point, Recovery},
        },
    };

    #[test]
    fn unit_doubleton_exception_replaces_fill_without_changing_hessian() {
        // Each pivot direction creates 65 entries, exceeding the default gross
        // cap, but every one replaces an old entry in a different column.
        for enabled in [false, true] {
            for (slope, curved_pivot, bounded) in [
                (1.0, false, false),
                (-1.0, false, true),
                (2.0, false, false),
                (1.0, true, false),
            ] {
                let mut columns = [vec![(0, 1.0)], vec![(0, slope)], vec![]];
                for i in 1..=130 {
                    columns[usize::from(i > 65)].push((i, 1.0));
                    columns[2].push((i, 1.0));
                }
                let mut rows = vec![RowDomain::Linear(Bounds::fixed(0.0))];
                rows.extend(vec![
                    RowDomain::Linear(Bounds {
                        lower: f64::NEG_INFINITY,
                        upper: 100.0,
                    });
                    130
                ]);
                let mut model = Model::from_parts(
                    LinkedMatrix::from_columns(131, 3, |j| columns[j].iter().copied()),
                    Objective {
                        p: SymmetricMatrix::from_upper_columns(3, |j| {
                            ((j == 2) || (curved_pivot && j < 2))
                                .then_some((j, 1.0))
                                .into_iter()
                        }),
                        c: vec![0.0, 0.0, -2.0],
                        constant: 0.0,
                        scratch: Default::default(),
                    },
                    rows,
                    vec![
                        if bounded {
                            Bounds {
                                lower: -5.0,
                                upper: 5.0,
                            }
                        } else {
                            Bounds::FREE
                        };
                        3
                    ],
                );
                model.settings.substitution.allow_unit_doubleton_fill = enabled;
                let original = Point {
                    x: vec![-slope, 1.0, 2.0],
                    y: vec![0.0; 131],
                    z: vec![0.0; 3],
                };
                let before_p = model.objective.p.nnz();
                model.doubleton_round(vec![0]);
                let accepted = enabled && slope.abs() == 1.0 && !curved_pivot;
                assert_eq!(
                    model.alive.iter().filter(|&&alive| alive).count(),
                    if accepted { 2 } else { 3 }
                );
                assert_eq!(
                    model.a.nnz(),
                    if accepted {
                        260 + usize::from(bounded)
                    } else {
                        262
                    }
                );
                assert_eq!(model.objective.p.nnz(), before_p);
                if accepted {
                    let mut point = original.clone();
                    model.postsolve.reduce_point(&mut point, &mut []);
                    model.postsolve.recover(&mut point, Recovery::Solution);
                    assert_eq!(point.x, original.x);
                    assert_eq!(point.y, original.y);
                    assert_eq!(point.z, original.z);
                }
            }
        }
    }
}
