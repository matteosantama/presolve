//! Forward and reverse maps for squared and shared Euclidean norms.

use super::{Direction, Recovery, Replay};
use crate::matrix::sparse::Entries;

/// A cone with tail scale * D x, where D stores the coordinate signs.
#[derive(Clone, Debug)]
pub(crate) struct ScaledNorm {
    pub head: usize,
    pub scale: f64,
    pub tail: Vec<(usize, f64)>,
}

impl ScaledNorm {
    pub fn rows(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.head).chain(self.tail.iter().map(|&(i, _)| i))
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Radius {
    pub cone: ScaledNorm,
    pub column: usize,
    /// Original variable = factor * shared radius.
    pub factor: f64,
}

#[derive(Clone, Debug)]
pub(crate) struct SharedNorm {
    pub priced: Radius,
    pub cost: f64,
    pub auxiliary: Radius,
    pub caps: Vec<(ScaledNorm, f64)>,
    /// Head whose upper limit became the bound on the shared radius.
    pub binding: usize,
    pub external: Entries,
}

impl SharedNorm {
    fn cones(&self) -> impl Iterator<Item = &ScaledNorm> {
        [&self.priced.cone, &self.auxiliary.cone]
            .into_iter()
            .chain(self.caps.iter().map(|(c, _)| c))
    }
}

impl Replay<'_> {
    pub(super) fn quadratic_epigraph(
        self,
        column: usize,
        head: usize,
        half: usize,
        tail: &[(usize, usize, f64)],
    ) {
        let Direction::Recover(mode) = self.direction else {
            // No surviving coordinate changes meaning.
            return;
        };
        // At a solution the dual of (½, t, z) is (2t, 1, −2z).
        // A recession ray is in the nullspace of the added diagonal.
        let p = self.point;
        let mut squared = 0.0;
        for &(i, j, sign) in tail {
            let z = if mode == Recovery::Solution {
                sign * p.x[j]
            } else {
                0.0
            };
            squared += z * z;
            p.y[i] = 2.0 * z;
            if let Some(s) = self.slacks.get_mut(i) {
                *s = z;
            }
        }
        p.x[column] = squared;
        p.z[column] = 0.0;
        p.y[head] = -mode.offset(1.0);
        p.y[half] = -2.0 * squared;
        if !self.slacks.is_empty() {
            self.slacks[half] = mode.offset(0.5);
            self.slacks[head] = squared;
        }
    }

    pub(super) fn shared_norm(self, group: &SharedNorm) {
        match self.direction {
            Direction::Reduce => self.reduce_norm(group),
            Direction::Recover(mode) => self.recover_norm(group, mode),
        }
    }

    fn reduce_norm(self, group: &SharedNorm) {
        let p = self.point;
        let t = &group.priced;
        let q = &group.auxiliary;
        let r = t.column;
        let base = &t.cone;
        // Take the tightest radius and its corresponding slack. A feasible
        // start then stays feasible even if the priced radius was loose.
        let mut source = base;
        p.x[r] /= t.factor;
        let other = p.x[q.column] / q.factor;
        if other < p.x[r] {
            p.x[r] = other;
            source = &q.cone;
        }
        p.z[r] = t.factor * p.z[r] + q.factor * p.z[q.column];
        for (cone, rhs) in &group.caps {
            let limit = rhs / cone.scale;
            if limit < p.x[r] {
                p.x[r] = limit;
                source = cone;
            }
            p.z[r] += cone.scale * p.y[cone.head];
        }
        if !self.slacks.is_empty() {
            self.slacks[base.head] = self.slacks[source.head] / source.scale;
            for (&(i, _), &(j, sign)) in base.tail.iter().zip(&source.tail) {
                self.slacks[i] = self.slacks[j] * sign / source.scale;
            }
        }
        // Pull all cone duals back to the normalized (r, x) coordinates.
        p.y[base.head] = group.cones().map(|c| c.scale * p.y[c.head]).sum();
        for (k, &(i, _)) in base.tail.iter().enumerate() {
            p.y[i] = group
                .cones()
                .map(|c| {
                    let (row, sign) = c.tail[k];
                    c.scale * sign * p.y[row]
                })
                .sum();
        }
    }

    fn recover_norm(self, group: &SharedNorm, mode: Recovery) {
        let p = self.point;
        let t = &group.priced;
        let q = &group.auxiliary;
        let base = &t.cone;
        let r = p.x[t.column];
        if mode.primal() {
            p.x[t.column] = t.factor * r;
            p.x[q.column] = q.factor * r;
            if !self.slacks.is_empty() {
                let slack = self.slacks[base.head];
                self.slacks[base.head] = slack * base.scale;
                self.slacks[q.cone.head] = slack * q.cone.scale;
                for (cone, rhs) in &group.caps {
                    self.slacks[cone.head] = mode.offset(*rhs);
                }
            }
        }

        let mut denominator = 0.0;
        if mode.dual() {
            // Route the bound multiplier to one tight cap. Stationarity of
            // the two original radius variables determines their cone heads.
            let bound = (-p.z[t.column]).max(0.0);
            let multiplier = |c: &ScaledNorm| if c.head == group.binding { bound } else { 0.0 };
            let external: f64 = group.external.iter().map(|&(i, a)| a * p.y[i]).sum();
            let head = -p.y[base.head];
            for (radius, cost) in [(t, mode.offset(group.cost)), (q, -external)] {
                let cone = &radius.cone;
                let j = radius.column;
                p.z[j] = -multiplier(cone) / radius.factor;
                p.y[cone.head] = -((cost - p.z[j]) * radius.factor / cone.scale).max(0.0);
                denominator -= cone.scale * p.y[cone.head];
            }
            for (cone, _) in &group.caps {
                p.y[cone.head] = -multiplier(cone) / cone.scale;
                denominator -= cone.scale * p.y[cone.head];
            }
            // These agree at stationarity. Use the larger value to keep
            // the lifted duals in the cone for approximate solutions.
            denominator = denominator.max(head);
        }
        // Split the common tail in proportion to the recovered head duals.
        // Read each retained coordinate before overwriting it.
        for (k, &(i, _)) in base.tail.iter().enumerate() {
            let direction = if denominator > 0.0 {
                p.y[i] / denominator
            } else {
                0.0
            };
            let slack = self.slacks.get(i).copied().unwrap_or_default();
            for cone in group.cones() {
                let (row, sign) = cone.tail[k];
                if mode.dual() {
                    p.y[row] = -p.y[cone.head] * sign * direction;
                }
                if let Some(s) = self.slacks.get_mut(row) {
                    *s = slack * cone.scale * sign;
                }
            }
        }
    }
}
