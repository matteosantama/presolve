// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Linear row and bound transformations.

use super::{Direction::*, Equation, Point, Recovery, Replay, Side};
use crate::matrix::sparse::Entries;

/// Move the multiplier `z` of `column` onto the saved row, whose columns
/// all have their multipliers at this point of the reversal.
fn move_to_row(point: &mut Point, column: usize, equation: &Equation, z: f64) {
    let theta = z / equation.coefficient(column);
    point.y[equation.row] += theta;
    for &(j, a) in &equation.entries {
        point.z[j] -= a * theta;
    }
    point.z[column] = 0.0;
}

fn active(x: f64, bound: f64) -> bool {
    bound.is_finite() && (x - bound).abs() <= 1e-8 * (1.0 + x.abs().max(bound.abs()))
}

impl Replay<'_> {
    #[inline(always)]
    pub(super) fn row_combination(
        self,
        reference: usize,
        targets: &[(usize, f64)],
        activity: Option<&(usize, Entries)>,
    ) {
        let p = self.point;
        match self.direction {
            Reduce => {
                if let Some((j, terms)) = activity {
                    p.x[*j] = terms.iter().map(|&(k, a)| a * p.x[k]).sum();
                    p.z[*j] = p.y[reference];
                }
                for &(i, alpha) in targets {
                    p.y[reference] += alpha * p.y[i];
                }
            }
            Recover(mode) if mode.dual() => {
                for &(i, alpha) in targets {
                    p.y[reference] -= alpha * p.y[i];
                }
            }
            Recover(_) => {}
        }
    }

    pub(super) fn dependent_row(self, row: usize, coefficients: &[(usize, f64)]) {
        if let Reduce = self.direction {
            for &(j, a) in coefficients {
                self.point.y[j] += a * self.point.y[row];
            }
        }
        self.deleted_row(row);
    }

    pub(super) fn merged_row(self, keep: usize, removed: usize, ratio: f64) {
        if let Reduce = self.direction {
            self.point.y[keep] += self.point.y[removed] / ratio;
        }
        self.deleted_row(removed);
    }

    pub(super) fn deleted_row(self, row: usize) {
        if self.direction.maps_dual() {
            self.point.y[row] = 0.0;
        }
    }

    #[inline(always)]
    pub(super) fn tightened_bound(self, column: usize, equation: &Equation, side: Side, old: f64) {
        let p = self.point;
        match self.direction {
            Reduce => {
                if equation.entries.len() == 1 {
                    p.z[column] += equation.coefficient(column) * p.y[equation.row];
                    p.y[equation.row] = 0.0;
                }
            }
            Recover(mode) => {
                let z = p.z[column];
                if !mode.dual() || !side.used(z) {
                    return;
                }
                if mode == Recovery::Solution && active(p.x[column], old) {
                    return;
                }
                // Interior-point iterates can have nonzero multipliers away
                // from a bound. Transfer those too to preserve stationarity.
                move_to_row(p, column, equation, z);
            }
        }
    }

    pub(super) fn implied_side(self, column: usize, equation: &Equation, side: Side) {
        // This reduction requires the side to carry no multiplier even
        // when the original bound is active.
        if let Recover(mode) = self.direction
            && mode.dual()
        {
            let z = self.point.z[column];
            if side.used(z) {
                move_to_row(self.point, column, equation, z);
            }
        }
    }

    pub(super) fn tightened_row(self, row: usize, source: usize, ratio: f64, side: Side) {
        let y = &mut self.point.y;
        match self.direction {
            Reduce => {
                let value = y[source] / ratio;
                if side.used(value) {
                    y[row] += value;
                    y[source] = 0.0;
                }
            }
            Recover(mode) => {
                if mode.dual() && side.used(y[row]) {
                    y[source] += ratio * y[row];
                    y[row] = 0.0;
                }
            }
        }
    }
}
