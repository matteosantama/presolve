//! Eliminate an isolated square w t² when t = a x + b y. This trades a row
//! and a column for at most one new off-diagonal pair in the Hessian.

use crate::{
    model::{Model, RowDomain},
    problem::Bounds,
    result::RuleId,
};
use std::time::Instant;

impl Model {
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
