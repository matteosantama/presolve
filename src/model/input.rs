//! Conversion from the caller's CSC data to the editable working model.
use super::{Model, RowDomain, objective::Objective};
use crate::{
    matrix::{CscMatrix, linked::LinkedMatrix, sparse::SymmetricMatrix},
    postsolve::OriginalMap,
    problem::{Bounds, Cone, Constraint, Problem, row_indices},
    result::Size,
    settings::Settings,
};
use std::time::Instant;

/// Original buffers and row indices needed for export and certificate recovery.
/// The working model owns the linear objective and any explicit variable bounds.
pub(crate) struct Input {
    pub(crate) before: Size,
    pub(super) linear: Vec<usize>,
    pub(super) conic: Vec<usize>,
    pub(super) p: Option<CscMatrix>,
    a: CscMatrix,
    rows: Vec<Constraint>,
    cones: Vec<Cone>,
    implicit_bounds: Option<Vec<Bounds>>,
    c0: f64,
}

impl Input {
    pub(crate) fn map(&self) -> OriginalMap<'_> {
        OriginalMap {
            columns: self.before.variables,
            linear: &self.linear,
            conic: &self.conic,
        }
    }

    pub(super) fn restore(self, model: Model) -> Problem {
        Problem {
            p: self.p,
            c: model.objective.c,
            c0: self.c0,
            a: self.a,
            rows: self.rows,
            cones: self.cones,
            variable_bounds: self.implicit_bounds.unwrap_or(model.bounds),
        }
    }
}

impl Model {
    pub(crate) fn prepare(
        problem: Problem,
        settings: &Settings,
        deadline: Option<Instant>,
    ) -> (Self, Input) {
        let n = problem.c.len();
        let (linear, conic) = row_indices(&problem.rows);
        let rows = problem
            .rows
            .iter()
            .map(|&row| match row {
                Constraint::Linear(b) => RowDomain::Linear(b),
                Constraint::Cone { rhs, block } => RowDomain::Cone { rhs, block },
            })
            .collect();
        let (bounds, implicit_bounds) = if problem.variable_bounds.is_empty() {
            (vec![Bounds::FREE; n], Some(problem.variable_bounds))
        } else {
            (problem.variable_bounds, None)
        };
        let a = &problem.a;
        let a = LinkedMatrix::from_columns(a.rows(), a.columns(), |j| a.as_ref().column(j));
        let objective = Objective {
            p: problem.p.as_ref().map_or_else(
                || SymmetricMatrix::zeros(n),
                |p| SymmetricMatrix::from_upper_columns(p.columns(), |j| p.as_ref().column(j)),
            ),
            c: problem.c,
            constant: problem.c0,
            scratch: Default::default(),
        };
        let mut model = Self::from_parts(a, objective, rows, bounds);
        model.configure(settings, deadline);
        model.set_cones(problem.cones.clone());

        // With only linear rows, the arena counts give the size without a scan.
        let before = if conic.is_empty() {
            Size {
                variables: n,
                linear_rows: model.rows.len(),
                a_nonzeros: model.a.nnz(),
                p_nonzeros: model.objective.p.nnz(),
                ..Size::default()
            }
        } else {
            model.size()
        };
        let input = Input {
            before,
            linear,
            conic,
            p: problem.p,
            a: problem.a,
            rows: problem.rows,
            cones: problem.cones,
            implicit_bounds,
            c0: problem.c0,
        };
        (model, input)
    }
}
