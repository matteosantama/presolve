// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Variable transformations, including the associated row multipliers.

use super::{Direction::*, DoubletonStep, Equation, Recovery, Replay};
use crate::{model::objective::Gradient, problem::Bounds};

// Common finite sums keep their original rounding. If summation overflows,
// scaling by the largest finite magnitude keeps the mean representable.
fn group_mean(values: &[f64], group: &[usize]) -> f64 {
    let sum = group.iter().map(|&j| values[j]).sum::<f64>();
    let count = group.len() as f64;
    if sum.is_finite() || group.iter().any(|&j| !values[j].is_finite()) {
        return sum / count;
    }
    let scale = group.iter().map(|&j| values[j].abs()).fold(0.0, f64::max);
    let scaled = group.iter().map(|&j| values[j] / scale).sum::<f64>();
    (scaled / count) * scale
}

impl Replay<'_> {
    pub(super) fn covering_columns(self, caps: &[(usize, f64)], transfers: &[(usize, usize)]) {
        let p = self.point;
        match self.direction {
            Reduce => {
                for &(j, k) in transfers {
                    p.x[k] += p.x[j];
                }
                for &(j, _) in caps {
                    p.z[j] = p.z[j].max(0.0);
                }
            }
            Recover(mode) if mode.primal() => {
                for &(j, upper) in caps {
                    p.x[j] = p.x[j].min(mode.offset(upper));
                }
            }
            Recover(_) => {}
        }
    }

    #[inline(always)]
    pub(super) fn lp_fold(self, columns: &[Vec<usize>], rows: &[Vec<usize>]) {
        let p = self.point;
        match self.direction {
            Reduce => {
                for group in columns {
                    p.x[group[0]] = group_mean(&p.x, group);
                    p.z[group[0]] = group.iter().map(|&j| p.z[j]).sum();
                }
                for group in rows {
                    p.y[group[0]] = group.iter().map(|&i| p.y[i]).sum();
                }
            }
            Recover(mode) => {
                for group in columns {
                    let x = p.x[group[0]];
                    let z = p.z[group[0]] / group.len() as f64;
                    for &j in group {
                        if mode.primal() {
                            p.x[j] = x;
                        }
                        if mode.dual() {
                            p.z[j] = z;
                        }
                    }
                }
                if mode.dual() {
                    for group in rows {
                        let y = p.y[group[0]] / group.len() as f64;
                        for &i in group {
                            p.y[i] = y;
                        }
                    }
                }
            }
        }
    }

    #[inline(always)]
    pub(super) fn bound_shift(
        self,
        column: usize,
        other: usize,
        row: usize,
        pivot: f64,
        slope: f64,
        offset: f64,
    ) {
        let p = self.point;
        match self.direction {
            Reduce => {
                p.x[column] -= slope * p.x[other] + offset;
                p.z[other] += slope * p.z[column];
                p.z[column] += pivot * p.y[row];
                p.y[row] = 0.0;
            }
            Recover(mode) => {
                if mode.primal() {
                    p.x[column] += slope * p.x[other] + mode.offset(offset);
                }
                if mode.dual() {
                    p.y[row] = p.z[column] / pivot;
                    p.z[column] = 0.0;
                }
            }
        }
    }

    #[inline(always)]
    pub(super) fn doubleton_chain(self, steps: &[DoubletonStep]) {
        let p = self.point;
        match self.direction {
            Reduce => {
                for step in steps.iter().rev() {
                    p.z[step.parent] -= step.other * p.z[step.column] / step.pivot;
                    p.z[step.column] = 0.0;
                    p.y[step.row] = 0.0;
                }
            }
            Recover(mode) => {
                // Primal values depend on parents, multipliers on children.
                if mode.primal() {
                    for step in steps {
                        p.x[step.column] =
                            (mode.offset(step.rhs) - step.other * p.x[step.parent]) / step.pivot;
                    }
                }
                if mode.dual() {
                    for step in steps.iter().rev() {
                        let g = mode.offset(step.objective);
                        p.z[step.column] = 0.0;
                        p.y[step.row] =
                            (g - step.entries.iter().map(|&(i, a)| a * p.y[i]).sum::<f64>())
                                / step.pivot;
                    }
                }
            }
        }
    }

    pub(super) fn fixed(
        self,
        column: usize,
        value: f64,
        gradient: &Gradient,
        entries: &[(usize, f64)],
    ) {
        let p = self.point;
        match self.direction {
            Reduce => {
                p.x[column] = value;
                p.z[column] = 0.0;
            }
            Recover(mode) => {
                if mode.primal() {
                    p.x[column] = mode.offset(value);
                }
                if mode.dual() {
                    p.z[column] = mode.stationarity_residual(p, gradient, entries);
                }
            }
        }
    }

    #[inline(always)]
    pub(super) fn substituted(
        self,
        column: usize,
        equation: &Equation,
        gradient: &Gradient,
        other_rows: &[(usize, f64)],
        retained: bool,
    ) {
        let p = self.point;
        let a = equation.coefficient(column);
        match self.direction {
            Reduce => {
                let z = p.z[column];
                if retained {
                    p.y[equation.row] = -z / a;
                } else {
                    p.y[equation.row] = 0.0;
                    for &(j, b) in &equation.entries {
                        if j != column {
                            p.z[j] -= b * z / a;
                        }
                    }
                }
                p.z[column] = 0.0;
            }
            Recover(mode) => {
                if mode.primal() {
                    p.x[column] = (mode.offset(equation.bounds.lower)
                        - equation.activity(&p.x, Some(column)))
                        / a;
                }
                if mode.dual() {
                    let y = if retained { p.y[equation.row] } else { 0.0 };
                    p.z[column] = -a * y;
                    p.y[equation.row] = y + mode.stationarity_residual(p, gradient, other_rows) / a;
                }
            }
        }
    }

    pub(super) fn parallel_columns(
        self,
        keep: usize,
        removed: usize,
        ratio: f64,
        keep_bounds: Bounds,
        removed_bounds: Bounds,
    ) {
        let p = self.point;
        match self.direction {
            Reduce => {
                p.x[keep] += ratio * p.x[removed];
                p.z[removed] = 0.0;
            }
            Recover(mode) => {
                if mode.primal() {
                    let b = mode.bounds(keep_bounds);
                    let c = mode.bounds(removed_bounds);
                    let sum = p.x[keep];
                    let anchor = if b.lower.is_finite() {
                        b.lower
                    } else if b.upper.is_finite() {
                        b.upper
                    } else {
                        0.0
                    };
                    let other = ((sum - anchor) / ratio).max(c.lower).min(c.upper);
                    p.x[removed] = other;
                    p.x[keep] = sum - ratio * other;
                }
                if mode.dual() {
                    p.z[removed] = ratio * p.z[keep];
                }
            }
        }
    }

    pub(super) fn eliminated(self, column: usize, offset: f64, slopes: &[(usize, f64)]) {
        let p = self.point;
        if let Recover(mode) = self.direction {
            if mode.primal() {
                p.x[column] = slopes
                    .iter()
                    .fold(mode.offset(offset), |x, &(k, s)| x + s * p.x[k]);
            }
            if !mode.dual() {
                return;
            }
        }
        p.z[column] = 0.0;
    }

    pub(super) fn unlocked(self, column: usize, bounds: Bounds, rows: &[Equation]) {
        let p = self.point;
        if let Recover(mode) = self.direction {
            if mode.primal() {
                let mut b = mode.bounds(bounds);
                for equation in rows {
                    let a = equation.coefficient(column);
                    let residual = equation.activity(&p.x, Some(column));
                    let row_bounds = mode.bounds(equation.bounds);
                    let (l, u) = if a > 0.0 {
                        (row_bounds.lower, row_bounds.upper)
                    } else {
                        (row_bounds.upper, row_bounds.lower)
                    };
                    b.lower = b.lower.max((l - residual) / a);
                    b.upper = b.upper.min((u - residual) / a);
                }
                p.x[column] = 0.0_f64.max(b.lower).min(b.upper);
            }
            if !mode.dual() {
                return;
            }
        }
        p.z[column] = 0.0;
        for equation in rows {
            p.y[equation.row] = 0.0;
        }
    }
}

impl Recovery {
    /// Evaluate a coupled gradient only after restoring its primal value.
    /// Farkas multipliers satisfy the homogeneous stationarity equation.
    fn stationarity_residual(
        self,
        point: &super::Point,
        gradient: &Gradient,
        entries: &[(usize, f64)],
    ) -> f64 {
        let g = if self == Self::Solution {
            gradient.evaluate(&point.x)
        } else {
            0.0
        };
        g - entries.iter().map(|&(i, a)| a * point.y[i]).sum::<f64>()
    }
}
