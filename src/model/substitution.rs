// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Eliminate one variable using an equality. Stage the constraint rows first,
//! then check and apply the objective update. No edit can fail after that.

use super::{
    Model, RowDomain, shifted,
    tape::{Equation, Record},
};
use crate::{
    matrix::{linked::View, sparse::Entries},
    problem::Bounds,
};
use std::{ops::Range, sync::Arc, time::Instant};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SubstitutionFailure {
    Numerical,
    ConstraintFill,
    QuadraticFill,
    HessianGrowth,
    Deadline,
}

#[derive(Default)]
pub(super) struct Scratch {
    slopes: Entries,
    entries: Entries,
    rows: Vec<RowUpdate>,
}

struct RowUpdate {
    row: usize,
    entries: Range<usize>,
    domain: RowDomain,
}

/// With pivot * x + r = rhs, any remaining bounds on x become bounds on r.
fn pivot_domain(rhs: f64, pivot: f64, bounds: Bounds) -> Result<RowDomain, SubstitutionFailure> {
    if bounds == Bounds::FREE {
        return Ok(RowDomain::Deleted);
    }
    let (l, u) = if pivot > 0.0 {
        (bounds.upper, bounds.lower)
    } else {
        (bounds.lower, bounds.upper)
    };
    let lower = rhs - pivot * l;
    let upper = rhs - pivot * u;
    if (l.is_finite() && !lower.is_finite()) || (u.is_finite() && !upper.is_finite()) {
        return Err(SubstitutionFailure::Numerical);
    }
    Ok(RowDomain::Linear(Bounds { lower, upper }))
}

impl Scratch {
    /// Merge the two sorted supports in a single pass, omitting the pivot.
    fn stage_row(
        &mut self,
        row: View<'_, 0>,
        column: usize,
        scale: f64,
        remaining_fill: &mut usize,
    ) -> Result<Range<usize>, SubstitutionFailure> {
        let start = self.entries.len();
        self.entries.reserve(row.len() + self.slopes.len());
        let mut original = row.iter().filter(|&(j, _)| j != column).peekable();
        for &(j, slope) in &self.slopes {
            while original.peek().is_some_and(|&(k, _)| k < j) {
                self.entries.push(original.next().unwrap());
            }
            let old = original.next_if(|&(k, _)| k == j).map_or(0.0, |(_, v)| v);
            let change = scale * slope;
            let value = old + change;
            if value == 0.0 {
                continue;
            }
            // A nearly cancelled coefficient could be chosen as a tiny pivot later.
            if !value.is_finite() || value.abs() < 1e-10 * old.abs().max(change.abs()) {
                return Err(SubstitutionFailure::Numerical);
            }
            if old == 0.0 {
                *remaining_fill = remaining_fill
                    .checked_sub(1)
                    .ok_or(SubstitutionFailure::ConstraintFill)?;
            }
            self.entries.push((j, value));
        }
        self.entries.extend(original);
        Ok(start..self.entries.len())
    }
}

impl Model {
    /// Equality substitution shared by singleton columns and doubleton rows.
    /// `effective_bounds` may omit sides proved implied by the rule. Any
    /// remaining sides become a ranged row; a doubleton's resulting singleton
    /// can then be converted to a variable bound.
    pub fn substitute(
        &mut self,
        row: usize,
        column: usize,
        effective_bounds: Bounds,
        max_fill: usize,
    ) -> Result<(), SubstitutionFailure> {
        let Some(equation) = self.equation(row) else {
            return Err(SubstitutionFailure::Numerical);
        };
        if !equation.bounds.equality() || !self.alive[column] {
            return Err(SubstitutionFailure::Numerical);
        }
        self.substitute_equation(column, equation, effective_bounds, max_fill)
    }

    /// The singleton rule has proved this inequality side can be active
    /// at an optimum. Keep the change transactional with the substitution.
    pub fn substitute_on_side(
        &mut self,
        row: usize,
        column: usize,
        side: f64,
        effective_bounds: Bounds,
        max_fill: usize,
    ) -> Result<(), SubstitutionFailure> {
        if !matches!(self.rows[row], RowDomain::Linear(_))
            || !side.is_finite()
            || !self.alive[column]
        {
            return Err(SubstitutionFailure::Numerical);
        }
        // The tape needs the row at the chosen side, not the shared snapshot.
        let equation = Arc::new(Equation {
            row,
            entries: self.a.row(row).to_vec(),
            bounds: Bounds::fixed(side),
        });
        self.substitute_equation(column, equation, effective_bounds, max_fill)
    }

    fn substitute_equation(
        &mut self,
        column: usize,
        equation: Arc<Equation>,
        effective_bounds: Bounds,
        max_fill: usize,
    ) -> Result<(), SubstitutionFailure> {
        self.substitute_with_growth(
            column,
            equation,
            effective_bounds,
            max_fill,
            self.settings.substitution.allow_hessian_growth,
        )
    }

    pub(crate) fn substitute_with_growth(
        &mut self,
        column: usize,
        equation: Arc<Equation>,
        effective_bounds: Bounds,
        mut remaining_fill: usize,
        allow_hessian_growth: bool,
    ) -> Result<(), SubstitutionFailure> {
        let row = equation.row;
        let pivot = self.a.get(row, column);
        if pivot == 0.0 {
            return Err(SubstitutionFailure::Numerical);
        }
        let rhs = equation.bounds.lower;
        let offset = rhs / pivot;
        if !offset.is_finite() {
            return Err(SubstitutionFailure::Numerical);
        }
        let domain = pivot_domain(rhs, pivot, effective_bounds)?;
        let retained = domain != RowDomain::Deleted;
        let staged = &mut self.substitution_scratch;
        staged.rows.clear();
        staged.entries.clear();
        staged.slopes.clear();
        for &(j, a) in &equation.entries {
            if j != column {
                let slope = -a / pivot;
                if !slope.is_finite() {
                    return Err(SubstitutionFailure::Numerical);
                }
                staged.slopes.push((j, slope));
            }
        }

        let other_rows: Entries = self
            .a
            .column(column)
            .iter()
            .filter(|&(i, _)| i != row)
            .collect();
        staged.rows.reserve(other_rows.len());
        for &(i, a) in &other_rows {
            if self.deadline.is_some_and(|d| Instant::now() >= d) {
                return Err(SubstitutionFailure::Deadline);
            }
            let domain = shifted(self.rows[i], a * offset).ok_or(SubstitutionFailure::Numerical)?;
            let entries = staged.stage_row(self.a.row(i), column, a, &mut remaining_fill)?;
            staged.rows.push(RowUpdate {
                row: i,
                entries,
                domain,
            });
        }

        let gradient = self.objective.substitute(
            column,
            offset,
            &staged.slopes,
            remaining_fill,
            allow_hessian_growth,
            self.deadline,
        )?;
        for &(j, _) in gradient.terms.iter().chain(&staged.slopes) {
            self.queues.column_changed(j, &self.a);
        }
        self.alive[column] = false;
        // Detach the buffers only for the infallible row edits.
        let mut staged = std::mem::take(staged);
        for update in staged.rows.drain(..) {
            self.replace_row(update.row, &staged.entries[update.entries], update.domain);
        }
        staged.entries.clear();
        if retained {
            staged.entries.extend(
                equation
                    .entries
                    .iter()
                    .copied()
                    .filter(|&(j, _)| j != column),
            );
        }
        self.replace_row(row, &staged.entries, domain);
        self.substitution_scratch = staged;
        self.record(Record::Substituted {
            column,
            equation,
            gradient,
            other_rows,
            retained,
        });
        self.revision += 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        matrix::{linked::LinkedMatrix, sparse::SymmetricMatrix},
        model::objective::Objective,
    };

    #[test]
    fn rejected_row_staging_is_cleared_before_subsequent_substitutions() {
        let dense = [[1., 1., 1., 0.], [1., 2., 2., 0.], [1., 0., 0., 1.]];
        let a = LinkedMatrix::from_columns(3, 4, |j| {
            dense
                .iter()
                .enumerate()
                .filter_map(move |(i, row)| (row[j] != 0.).then_some((i, row[j])))
        });
        let mut model = Model::from_parts(
            a,
            Objective {
                p: SymmetricMatrix::zeros(4),
                c: vec![1., 2., 3., 4.],
                constant: 0.,
                scratch: Default::default(),
            },
            [3., 5., 4.]
                .map(|b| RowDomain::Linear(Bounds::fixed(b)))
                .to_vec(),
            vec![Bounds::FREE; 4],
        );
        let original: Vec<_> = (0..3).map(|i| model.a.row(i).to_vec()).collect();
        let equation = model.equation(0).unwrap();
        assert_eq!(
            model.substitute_equation(0, Arc::clone(&equation), Bounds::FREE, 0),
            Err(SubstitutionFailure::ConstraintFill)
        );
        assert_eq!(
            (0..3).map(|i| model.a.row(i).to_vec()).collect::<Vec<_>>(),
            original
        );
        assert_eq!(model.objective.c, [1., 2., 3., 4.]);
        assert!(model.alive.iter().all(|&v| v));
        model.deadline = Some(Instant::now());
        assert_eq!(
            model.substitute_equation(0, Arc::clone(&equation), Bounds::FREE, usize::MAX),
            Err(SubstitutionFailure::Deadline)
        );
        model.deadline = None;
        model
            .substitute_equation(0, equation, Bounds::FREE, usize::MAX)
            .unwrap();
        assert!(model.a.row(0).is_empty());
        assert_eq!(model.a.row(1).to_vec(), [(1, 1.), (2, 1.)]);
        assert_eq!(model.a.row(2).to_vec(), [(1, -1.), (2, -1.), (3, 1.)]);
        assert_eq!(model.objective.c, [0., 1., 2., 4.]);
        assert_eq!(model.objective.constant, 3.);
        let equation = model.equation(1).unwrap();
        model
            .substitute_equation(2, equation, Bounds::FREE, usize::MAX)
            .unwrap();
        assert!(model.a.row(1).is_empty());
        assert_eq!(model.a.row(2).to_vec(), [(3, 1.)]);
        assert_eq!(model.rows[2], RowDomain::Linear(Bounds::fixed(3.)));
        assert_eq!(model.objective.c, [0., -1., 0., 4.]);
        assert_eq!(model.objective.constant, 7.);
    }
}
