//! Repeated two-edge paths x ≤ tᵢ ≤ y all project to the same inequality.
//! Choose tᵢ = x and let the existing parallel-row pass merge the copies.

use crate::{
    model::{Model, RowDomain},
    problem::Bounds,
    result::RuleId,
};
use std::{collections::HashMap, time::Instant};

impl Model {
    fn path_middle(&self, j: usize) -> bool {
        self.a.column(j).len() == 2
            && self.bounds[j] == Bounds::FREE
            && self.objective.c[j] == 0.0
            && self.objective.p.column(j).is_empty()
    }

    // Return the endpoints and the row on which we can safely set t = x.
    fn path(&self, t: usize) -> Option<((usize, usize), usize)> {
        let (mut lower, mut upper) = (None, None);
        for (i, a) in self.a.column(t).iter() {
            let RowDomain::Linear(b) = self.rows[i] else {
                return None;
            };
            if a.abs() != 1.0 || self.a.row(i).len() != 2 {
                return None;
            }
            let (k, c) = self.a.row(i).iter().find(|&(k, _)| k != t)?;
            // Keep paths disjoint at their interiors so earlier substitutions
            // cannot invalidate the endpoint pairs we collect.
            if c != -a || self.path_middle(k) {
                return None;
            }
            let sign = if b.upper == 0.0 && b.lower == f64::NEG_INFINITY {
                a
            } else if b.lower == 0.0 && b.upper == f64::INFINITY {
                -a
            } else {
                return None;
            };
            if sign < 0.0 {
                lower = Some((k, i));
            } else {
                upper = Some(k);
            }
        }
        let (x, row) = lower?;
        let y = upper?;
        (x != y).then_some(((x, y), row))
    }

    pub(super) fn repeated_paths(&mut self, deadline: Instant) -> bool {
        self.enter(RuleId::RepeatedPaths);
        let mut counts = HashMap::new();
        let mut paths = Vec::new();
        for j in 0..self.alive.len() {
            if j.is_multiple_of(1024) && Instant::now() >= deadline {
                return false;
            }
            if self.alive[j]
                && self.path_middle(j)
                && let Some((ends, i)) = self.path(j)
            {
                *counts.entry(ends).or_insert(0usize) += 1;
                paths.push((ends, i, j));
            }
        }
        let mut changed = false;
        let fill = self.settings.substitution.max_fill.min(2);
        for (ends, i, j) in paths {
            if counts[&ends] > 1 {
                changed |= self
                    .substitute_on_side(i, j, 0.0, Bounds::FREE, fill)
                    .is_ok();
            }
        }
        changed
    }
}
