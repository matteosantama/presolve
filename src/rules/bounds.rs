// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Propagate implied bounds and remove redundant variable bounds.

use crate::result::RuleId;
use crate::{
    model::{
        Model, RowDomain,
        activity::Activity,
        tape::{Certificate, Equation, Side},
    },
    problem::{Bounds, Cone},
};
use std::sync::Arc;

impl Model {
    /// One medium-phase propagation round. Each bound proof owns the equation
    /// used to derive it; follow-up structural changes cannot invalidate tape.
    pub fn propagate_bounds(&mut self) -> Result<usize, Certificate> {
        self.enter(RuleId::BoundPropagation);
        let mut tightened = 0;
        for i in self.queues.changed_activities.take_round() {
            let RowDomain::Linear(original_bounds) = self.rows[i] else {
                continue;
            };
            if self.a.row(i).len() <= 1 {
                continue;
            }
            let mut activity = self.activity(i);
            let mut bounds = original_bounds;
            if bounds.upper.is_finite()
                && activity
                    .min
                    .value()
                    .is_some_and(|v| self.separated(v, bounds.upper))
            {
                // Incremental updates can retain roundoff from terms that
                // have since disappeared. Confirm a contradiction directly
                // before turning that cached estimate into a certificate.
                self.recompute_activity(i);
                activity = self.activity(i);
                if activity
                    .min
                    .value()
                    .is_some_and(|v| self.separated(v, bounds.upper))
                {
                    return Err(self.row_certificate(i, -1.0));
                }
            }
            if bounds.lower.is_finite()
                && activity
                    .max
                    .value()
                    .is_some_and(|v| self.separated(bounds.lower, v))
            {
                self.recompute_activity(i);
                activity = self.activity(i);
                if activity
                    .max
                    .value()
                    .is_some_and(|v| self.separated(bounds.lower, v))
                {
                    return Err(self.row_certificate(i, 1.0));
                }
            }
            // Redundancy requires actual containment; a small interval may
            // carry a large quadratic objective cost.
            if bounds.lower.is_finite() && activity.min.value().is_some_and(|v| v >= bounds.lower) {
                bounds.lower = f64::NEG_INFINITY;
            }
            if bounds.upper.is_finite() && activity.max.value().is_some_and(|v| v <= bounds.upper) {
                bounds.upper = f64::INFINITY;
            }
            if bounds == Bounds::FREE {
                self.delete_row(i);
                continue;
            }
            if bounds != original_bounds {
                self.relax_row(i, bounds);
            }
            // Removing one term cannot make an extreme with two unbounded
            // contributions finite. Keep the row checks above this shortcut.
            if (!bounds.lower.is_finite() || activity.max.infinite >= 2)
                && (!bounds.upper.is_finite() || activity.min.infinite >= 2)
            {
                continue;
            }
            // Bound changes leave coefficients intact. Snapshot them only if
            // a tightening needs a proof, and share it for the rest of this row.
            let mut equation = None;
            let mut cursor = self.a.row(i).cursor();
            while let Some((j, a)) = cursor.next(&self.a) {
                let (lower, upper) = self
                    .activity(i)
                    .implied(a, self.bounds[j], bounds, || self.residual_activity(i, j));
                if let Some(value) = lower {
                    tightened += usize::from(self.implied_bound(
                        j,
                        if a > 0.0 { Side::Lower } else { Side::Upper },
                        value,
                        |model| {
                            equation
                                .get_or_insert_with(|| model.equation(i).unwrap())
                                .clone()
                        },
                        true,
                    )?);
                }
                if let Some(value) = upper {
                    tightened += usize::from(self.implied_bound(
                        j,
                        if a > 0.0 { Side::Upper } else { Side::Lower },
                        value,
                        |model| {
                            equation
                                .get_or_insert_with(|| model.equation(i).unwrap())
                                .clone()
                        },
                        true,
                    )?);
                }
            }
        }
        Ok(tightened)
    }

    /// Remove redundant bounds after the main rule phases,
    /// so implied bounds help rules without becoming extra barrier terms.
    /// Recompute implications as bounds are removed to avoid circular proofs.
    pub fn remove_redundant_bounds(&mut self) {
        self.enter(RuleId::RedundantBounds);
        let mut columns: Vec<_> = (0..self.bounds.len())
            .filter(|&j| {
                self.alive[j]
                    && !self.a.column(j).is_empty()
                    && (self.bounds[j].lower.is_finite() || self.bounds[j].upper.is_finite())
            })
            .collect();
        self.a.sort_columns_by_length(&mut columns);
        let mut lower_candidates = Vec::new();
        for j in columns {
            let b = self.bounds[j];
            // Preserve the existing one-sided sweep before trying extra sides.
            // An early lower-bound removal can invalidate a later upper-bound
            // proof, leaving more bound rows than the original cleanup did.
            if b.upper.is_finite() {
                if b.lower.is_finite() {
                    lower_candidates.push(j);
                }
                self.remove_redundant_bound(j, Side::Upper);
            } else if b.lower.is_finite() {
                self.remove_redundant_bound(j, Side::Lower);
            }
        }
        for j in lower_candidates {
            self.remove_redundant_bound(j, Side::Lower);
        }
        for block in 0..self.cones.len() {
            let heads = match self.cones[block] {
                Cone::SecondOrder(_) => 1,
                Cone::RotatedSecondOrder(_) => 2,
                _ => continue,
            };
            for k in 0..heads.min(self.cone_rows[block].len()) {
                self.remove_cone_head_bound(self.cone_rows[block][k]);
            }
        }
    }

    /// A singleton head enforces rhs − a xⱼ ≥ 0. Drop an identical bound
    /// only when the product is exact, since rhs / a can round inward.
    fn remove_cone_head_bound(&mut self, i: usize) {
        let RowDomain::Cone { rhs, .. } = self.rows[i] else {
            return;
        };
        let row = self.a.row(i);
        if row.len() != 1 {
            return;
        }
        let (j, a) = row.iter().next().unwrap();
        let side = if a > 0.0 { Side::Upper } else { Side::Lower };
        let bounds = self.bounds[j];
        let value = side.value(bounds);
        if !bounds.equality()
            && value.is_finite()
            && super::dependencies::exact_product(a, value) == Some(rhs)
        {
            self.relax_bound(j, side);
        }
    }

    fn remove_redundant_bound(&mut self, j: usize, side: Side) {
        if self.bound_implied(j, side, true) {
            self.relax_bound(j, side);
        }
    }

    /// Whether one retained linear row and the other variables' current
    /// bounds already enforce this finite side of column `j`. With
    /// `recompute`, a row whose cached extreme cannot exclude the column's
    /// term is recomputed; without it, such a row is skipped, which is
    /// conservative.
    pub(super) fn bound_implied(&mut self, j: usize, side: Side, recompute: bool) -> bool {
        self.implying_row(j, side, recompute).is_some()
    }

    /// The first row that proves `bound_implied`.
    pub(super) fn implying_row(&mut self, j: usize, side: Side, recompute: bool) -> Option<usize> {
        let b = self.bounds[j];
        if !side.value(b).is_finite() {
            return None;
        }
        let mut cursor = self.a.column(j).cursor();
        while let Some((i, a)) = cursor.next(&self.a) {
            let RowDomain::Linear(row) = self.rows[i] else {
                continue;
            };
            let bound = self.activity(i).implied_side(a, b, row, side, || {
                if recompute {
                    self.residual_activity(i, j)
                } else {
                    Activity::UNKNOWN
                }
            });
            let Some(bound) = bound.filter(|v| v.is_finite()) else {
                continue;
            };
            let implied = match side {
                Side::Lower => bound >= b.lower,
                Side::Upper => bound <= b.upper,
            };
            if implied {
                return Some(i);
            }
        }
        None
    }

    pub(super) fn implied_bound(
        &mut self,
        j: usize,
        side: Side,
        value: f64,
        proof: impl FnOnce(&mut Self) -> Arc<Equation>,
        propagation: bool,
    ) -> Result<bool, Certificate> {
        if !value.is_finite() || (propagation && value.abs() >= self.settings.numerics.huge_bound) {
            return Ok(false);
        }
        let old = self.bounds[j];
        let opposite = match side {
            Side::Lower => old.upper,
            Side::Upper => old.lower,
        };
        let (lower, upper) = match side {
            Side::Lower => (value, opposite),
            Side::Upper => (opposite, value),
        };
        if lower > upper {
            if self.separated(lower, upper) {
                let equation = proof(self);
                let a = self.a.get(equation.row, j);
                let sign = match side {
                    Side::Lower => a.signum(),
                    Side::Upper => -a.signum(),
                };
                return Err(self.row_certificate(equation.row, sign));
            }
            return Ok(false);
        }
        let previous = side.value(old);
        let gain = match side {
            Side::Lower => value - previous,
            Side::Upper => previous - value,
        };
        if gain <= 0.0 {
            return Ok(false);
        }
        if propagation
            && previous.is_finite()
            && value != opposite
            && gain <= self.settings.minimum_gain(previous)
        {
            return Ok(false);
        }
        let equation = proof(self);
        Ok(self.tighten_bound(j, side, value, equation))
    }

    pub(super) fn separated(&self, lower: f64, upper: f64) -> bool {
        lower > upper + self.settings.numerics.feasibility * (1.0 + lower.abs().max(upper.abs()))
    }
}
