// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Cone coordinate transformations and surviving slack positions.

use super::{Direction::*, Record, RecoveryTape, Replay, SocDirection};

impl RecoveryTape {
    /// Original and reduced indices of slacks that can be copied verbatim.
    pub(crate) fn direct_slacks(
        &self,
        input: &[usize],
        reduced: &[usize],
        total_rows: usize,
    ) -> Vec<(usize, usize)> {
        if reduced.is_empty() {
            return Vec::new();
        }
        let mut original = crate::model::inverse(input, total_rows);
        for record in &self.records {
            // Representatives can keep their row IDs but change coordinates.
            match record {
                Record::SocAggregated { row, .. } => original[*row] = usize::MAX,
                Record::SharedNorm(group) => {
                    for row in group.priced.cone.rows() {
                        original[row] = usize::MAX;
                    }
                }
                _ => {}
            }
        }
        reduced
            .iter()
            .enumerate()
            .filter_map(|(at, &row)| (original[row] != usize::MAX).then_some((original[row], at)))
            .collect()
    }
}

/// Project a conic dual or an independently supplied slack onto the retained direction.
fn project(values: &mut [f64], row: usize, members: &[SocDirection]) {
    let value = members
        .iter()
        .map(|m| m.sign * m.weight * values[m.row])
        .sum();
    for member in members {
        values[member.row] = 0.0;
    }
    values[row] = value;
}

impl Replay<'_> {
    #[inline(always)]
    pub(super) fn soc_aggregated(self, column: usize, row: usize, members: &[SocDirection]) {
        let p = self.point;
        match self.direction {
            Reduce => {
                let x = members.iter().map(|m| m.weight * p.x[m.column]).sum();
                let z = members.iter().map(|m| m.weight * p.z[m.column]).sum();
                for member in members {
                    p.z[member.column] = 0.0;
                }
                p.x[column] = x;
                p.z[column] = z;
                project(&mut p.y, row, members);
                if !self.slacks.is_empty() {
                    project(self.slacks, row, members);
                }
            }
            Recover(mode) => {
                let x = p.x[column];
                let y = p.y[row];
                let slack = self.slacks.get(row).copied().unwrap_or(0.0);
                for member in members {
                    if mode.primal() {
                        p.x[member.column] = member.weight * x;
                        if !self.slacks.is_empty() {
                            self.slacks[member.row] = member.sign * member.weight * slack;
                        }
                    }
                    if mode.dual() {
                        p.y[member.row] = member.sign * member.weight * y;
                        p.z[member.column] = 0.0;
                    }
                }
            }
        }
    }

    pub(super) fn cone_slack(self, row: usize, rhs: f64, entries: &[(usize, f64)]) {
        if let Recover(mode) = self.direction
            && mode.primal()
            && !self.slacks.is_empty()
        {
            self.slacks[row] = mode.offset(rhs)
                - entries
                    .iter()
                    .map(|&(j, a)| a * self.point.x[j])
                    .sum::<f64>();
        }
    }

    pub(super) fn soc_constant_tail(self, head: usize, tail: &[(usize, f64)], norm: f64) {
        // The head multiplier is unchanged. For a solution or Farkas certificate,
        // lift λ to (λ, −λ z / ‖z‖₂), preserving stationarity and the dual objective.
        let y = &mut self.point.y;
        for &(i, value) in tail {
            match self.direction {
                Reduce => y[i] = 0.0,
                Recover(mode) => {
                    if mode.dual() {
                        y[i] = -y[head] * (value / norm);
                    }
                    if mode.primal() && !self.slacks.is_empty() {
                        self.slacks[i] = mode.offset(value);
                    }
                }
            }
        }
    }

    pub(super) fn soc_to_linear(self, head: usize, tail: usize) {
        if !self.direction.maps_dual() {
            return;
        }
        let y = &mut self.point.y;
        let (a, b) = (y[head], y[tail]);
        (y[head], y[tail]) = match self.direction {
            Reduce => (0.5 * (a + b), 0.5 * (a - b)),
            Recover(_) => (a + b, a - b),
        };
    }

    pub(super) fn soc_face(self, head: usize, tail: &[usize]) {
        let y = &mut self.point.y;
        match self.direction {
            Reduce => y[head] = 0.0,
            Recover(mode) if mode.dual() => {
                y[head] = -tail.iter().fold(0.0_f64, |norm, &i| norm.hypot(y[i]));
            }
            Recover(_) => {}
        }
    }

    pub(super) fn psd_zero_face(self, rows: &[usize], order: usize) {
        if !self.direction.maps_dual() {
            return;
        }
        let y = &mut self.point.y;
        let diagonal = |j: usize| rows[j * (j + 1) / 2 + j];
        for j in 0..order {
            y[diagonal(j)] = 0.0;
        }
        if let Recover(_) = self.direction {
            // Make the recovered negative dual matrix diagonally dominant.
            for j in 0..order {
                for i in 0..j {
                    let w = y[rows[j * (j + 1) / 2 + i]].abs() * std::f64::consts::FRAC_1_SQRT_2;
                    y[diagonal(j)] -= w;
                    y[diagonal(i)] -= w;
                }
            }
        }
    }
}
