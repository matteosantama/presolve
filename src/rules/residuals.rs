//! Eliminate an isolated square w t² when t = a x + b y. This trades a row
//! and a column for at most one new off-diagonal pair in the Hessian.

use super::dependencies::{exact_difference, exact_product};
use crate::{
    model::{Model, RowDomain},
    problem::Bounds,
    result::RuleId,
};
use std::time::Instant;

impl Model {
    // Rounding a rank-one update can make a singular Hessian indefinite.
    // The ±1 pivot cancels in every product. Match stage_quadratic's order.
    fn preserves_convexity(&self, row: usize, column: usize) -> bool {
        let p = &self.objective.p;
        let w = p.get(column, column);
        let mut terms = self.a.row(row).iter().filter(|&(j, _)| j != column);
        let (x, a) = terms.next().unwrap();
        let (y, b) = terms.next().unwrap();
        let xx = p.get(x, x);
        let yy = p.get(y, y);

        // With independent diagonal curvature, certify the rounded block
        // directly. A tie between rounded products is inconclusive.
        if (xx > 0.0 || yy > 0.0)
            && p.column(x).len() == usize::from(xx != 0.0)
            && p.column(y).len() == usize::from(yy != 0.0)
        {
            let xy = w * a * b;
            if (xx + w * a * a) * (yy + w * b * b) > xy * xy {
                return true;
            }
        }

        // For a coupled or singular block, require an exact rank-one update.
        let exact = |old, a, b| {
            let delta = exact_product(exact_product(w, a)?, b)?;
            exact_difference(old, -delta)
        };
        exact(xx, a, a).is_some() && exact(p.get(x, y), a, b).is_some() && exact(yy, b, b).is_some()
    }

    pub(super) fn quadratic_residuals(&mut self, deadline: Instant) {
        self.enter(RuleId::QuadraticResiduals);
        for j in 0..self.alive.len() {
            if j.is_multiple_of(1024) && Instant::now() >= deadline {
                return;
            }
            if !self.alive[j]
                || self.a.column(j).len() != 1
                || self.bounds[j] != Bounds::FREE
                || self.objective.c[j] != 0.0
                || self.objective.p.column(j).len() != 1
                || self.objective.p.get(j, j) <= 0.0
            {
                continue;
            }
            let (i, pivot) = self.a.column(j).iter().next().unwrap();
            if pivot.abs() != 1.0
                || self.rows[i] != RowDomain::Linear(Bounds::fixed(0.0))
                || self.a.row(i).len() != 3
                || self.a.row(i).iter().any(|(_, a)| a.abs() > 4.0)
                || !self.preserves_convexity(i, j)
            {
                continue;
            }
            // Only this substitution can grow P. Keep the ordinary fill cap.
            if let Some(equation) = self.equation(i) {
                let fill = self.settings.substitution.max_fill.min(4);
                let _ = self.substitute_with_growth(j, equation, Bounds::FREE, fill, true);
            }
        }
    }
}
