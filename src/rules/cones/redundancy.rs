//! Delete linear inequalities certified by retained radius caps or SOCs.

use crate::{
    model::{Model, RowDomain},
    problem::Cone,
    result::RuleId,
};
use std::time::Instant;

#[derive(Clone, Copy)]
struct Coordinate {
    block: usize,
    rhs: f64,
    coefficient: f64,
}

impl Model {
    pub(crate) fn remove_soc_redundancy(&mut self, deadline: Instant) {
        self.enter(RuleId::SocRedundancy);
        let mut coordinates = vec![None; self.bounds.len()];
        for (block, cone) in self.cones.iter().enumerate() {
            if block.is_multiple_of(256) && Instant::now() >= deadline {
                return;
            }
            if !matches!(cone, Cone::SecondOrder(_)) || !self.intact(block) {
                continue;
            }
            let rows = &self.cone_rows[block];
            if !self.a.row(rows[0]).is_empty() || self.cone_rhs(rows[0]) < 0.0 {
                continue;
            }
            // Any subset of a ball's coordinates satisfies the same radius
            // bound. Assign each variable to just one singleton coordinate.
            for &i in &rows[1..] {
                let row = self.a.row(i);
                if row.len() == 1 {
                    let (j, coefficient) = row.iter().next().unwrap();
                    coordinates[j] = Some(Coordinate {
                        block,
                        rhs: self.cone_rhs(i),
                        coefficient,
                    });
                }
            }
        }
        let mut terms = Vec::new();
        for i in 0..self.rows.len() {
            if i.is_multiple_of(256) && Instant::now() >= deadline {
                return;
            }
            let RowDomain::Linear(bounds) = self.rows[i] else {
                continue;
            };
            if bounds.lower.is_finite() || !bounds.upper.is_finite() || self.a.row(i).len() < 2 {
                continue;
            }
            // Sharing norm epigraphs can give every radius in a sum a finite cap.
            let upper = self.a.row(i).iter().try_fold(0.0, |sum, (j, a)| {
                (a > 0.0).then(|| (sum + (a * self.bounds[j].upper).next_up()).next_up())
            });
            if upper.is_some_and(|u| self.separated(bounds.upper, u)) {
                self.delete_row(i);
                continue;
            }
            if let Some(j) = self.redundant_penalty(i, bounds.upper, &coordinates, &mut terms) {
                self.delete_row(i);
                // The row no longer needs the nonnegative, positively priced slack.
                self.fix(j, 0.0);
            }
        }
    }

    /// For aᵀx − βt ≤ b, prove aᵀx < b over the retained balls. With
    /// ‖D x − r‖ ≤ R and q = D⁻ᵀa, the contribution is at most qᵀr + R‖q‖.
    fn redundant_penalty(
        &self,
        i: usize,
        rhs: f64,
        coordinates: &[Option<Coordinate>],
        terms: &mut Vec<(usize, f64)>,
    ) -> Option<usize> {
        terms.clear();
        let mut penalty = None;
        let mut upper = 0.0;
        for (j, a) in self.a.row(i) {
            if a < 0.0
                && self.a.column(j).len() == 1
                && self.bounds[j].lower == 0.0
                && self.bounds[j].upper == f64::INFINITY
                && self.objective.c[j] > 0.0
                && self.objective.p.column(j).is_empty()
            {
                if penalty.replace(j).is_some() {
                    return None;
                }
                continue;
            }
            let coord = coordinates[j]?;
            // Round outward at each operation, including the division defining q.
            let q = a / coord.coefficient;
            let end = if coord.rhs < 0.0 {
                q.next_down()
            } else {
                q.next_up()
            };
            upper = (upper + (end * coord.rhs).next_up()).next_up();
            let magnitude = q.abs().next_up();
            terms.push((coord.block, (magnitude * magnitude).next_up()));
        }
        let j = penalty?;
        terms.sort_unstable_by_key(|t| t.0);
        for group in terms.chunk_by(|a, b| a.0 == b.0) {
            let radius = self.cone_rhs(self.cone_rows[group[0].0][0]);
            let norm2 = group.iter().fold(0.0, |s, t| (s + t.1).next_up());
            upper = (upper + (radius * norm2.sqrt().next_up()).next_up()).next_up();
        }
        (upper.is_finite() && self.separated(rhs, upper)).then_some(j)
    }
}
