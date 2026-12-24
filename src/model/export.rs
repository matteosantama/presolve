//! Export the surviving rows and columns and their postsolve map.
use super::{Input, Model, RowDomain, inverse};
use crate::{
    matrix::CscMatrix,
    postsolve::{Coordinates, Postsolve, SolutionRef},
    problem::{Cone, Constraint, Problem},
    result::{Outcome, ReducedProblem, Size},
};
use std::sync::Arc;

impl Model {
    pub(crate) fn export(self, input: Input) -> (Outcome, Size, bool) {
        if self.revision == 0 {
            let before = input.before;
            return (Outcome::Unchanged(input.restore(self)), before, false);
        }
        let after = self.size();
        let survivors = survivors(&self);
        // Cone reductions can remove variables without editing P's entries.
        let quadratic_changed = if input.p.is_some() {
            self.objective.p.revision != 0
                || !survivors
                    .columns
                    .iter()
                    .copied()
                    .eq(0..input.before.variables)
        } else {
            self.objective.p.nnz() != 0
        };
        let outcome = pack(self, input, survivors, quadratic_changed);
        (outcome, after, quadratic_changed)
    }
}

/// Surviving columns and rows of the working model, in stable indices, with
/// the cone blocks that keep at least one coordinate.
struct Survivors {
    columns: Vec<usize>,
    linear_rows: Vec<usize>,
    conic_rows: Vec<usize>,
    cones: Vec<Cone>,
}

fn survivors(model: &Model) -> Survivors {
    let columns = (0..model.alive.len()).filter(|&j| model.alive[j]).collect();
    let linear_rows = (0..model.rows.len())
        .filter(|&i| matches!(model.rows[i], RowDomain::Linear(_)))
        .collect();
    let mut conic_rows = Vec::new();
    let mut cones = Vec::new();
    for (block, block_rows) in model.cone_rows.iter().enumerate() {
        let surviving: Vec<_> = block_rows
            .iter()
            .copied()
            .filter(|&i| matches!(model.rows[i], RowDomain::Cone { block: b, .. } if b == block))
            .collect();
        if !surviving.is_empty() {
            cones.push(model.cones[block]);
            conic_rows.extend(surviving);
        }
    }
    Survivors {
        columns,
        linear_rows,
        conic_rows,
        cones,
    }
}

/// The recovery map takes the survivor index vectors and the model's tape.
fn build_postsolve(
    model: &mut Model,
    (input_linear, input_conic): (Vec<usize>, Vec<usize>),
    survivors: Survivors,
    before: Size,
) -> (Postsolve, Vec<Cone>) {
    let coordinates = Coordinates {
        compact_to_stable_columns: Arc::new(survivors.columns),
        compact_to_stable_linear_rows: survivors.linear_rows,
        compact_to_stable_conic_rows: survivors.conic_rows,
    };
    let direct_slacks = model.postsolve.direct_slacks(
        &input_conic,
        &coordinates.compact_to_stable_conic_rows,
        model.rows.len(),
    );
    let postsolve = Postsolve {
        total_columns: model.bounds.len(),
        total_rows: model.rows.len(),
        original_columns: before.variables,
        tape: std::mem::take(&mut model.postsolve),
        direct_slacks,
        coordinates,
        input_linear,
        input_conic,
    };
    (postsolve, survivors.cones)
}

/// Pack the working model's survivors into a new problem. The input Hessian
/// is reused when presolve neither edited it nor removed a column.
fn compact_problem(
    model: Model,
    original_p: Option<CscMatrix>,
    coordinates: &Coordinates,
    cones: Vec<Cone>,
    quadratic_changed: bool,
) -> Problem {
    let compact_to_stable_columns = &coordinates.compact_to_stable_columns;
    let stable_to_compact_columns = inverse(compact_to_stable_columns, model.alive.len());
    let n = compact_to_stable_columns.len();
    let p = if !quadratic_changed {
        original_p
    } else {
        Some(
            model
                .objective
                .p
                .pack_upper(compact_to_stable_columns, &stable_to_compact_columns),
        )
    };
    let mut c = model.objective.c;
    let mut bounds = model.bounds;
    for (j, &old) in compact_to_stable_columns.iter().enumerate() {
        c[j] = c[old];
        bounds[j] = bounds[old];
    }
    c.truncate(n);
    bounds.truncate(n);
    let packed_rows: Vec<usize> = coordinates
        .compact_to_stable_linear_rows
        .iter()
        .chain(&coordinates.compact_to_stable_conic_rows)
        .copied()
        .collect();
    let mut domains = Vec::new();
    for &i in &coordinates.compact_to_stable_linear_rows {
        let RowDomain::Linear(b) = model.rows[i] else {
            unreachable!()
        };
        domains.push(Constraint::Linear(b));
    }
    let mut block_index = 0;
    let mut last_block = None;
    for &i in &coordinates.compact_to_stable_conic_rows {
        let RowDomain::Cone { rhs, block } = model.rows[i] else {
            unreachable!()
        };
        if last_block.is_some_and(|b| b != block) {
            block_index += 1;
        }
        last_block = Some(block);
        domains.push(Constraint::Cone {
            rhs,
            block: block_index,
        });
    }
    Problem {
        p,
        c,
        c0: model.objective.constant,
        variable_bounds: bounds,
        rows: domains,
        cones,
        a: model.a.pack(&packed_rows, &stable_to_compact_columns, n),
    }
}

fn pack(mut model: Model, input: Input, survivors: Survivors, quadratic_changed: bool) -> Outcome {
    let (postsolve, cones) = build_postsolve(
        &mut model,
        (input.linear, input.conic),
        survivors,
        input.before,
    );
    let coordinates = &postsolve.coordinates;
    if coordinates.compact_to_stable_columns.is_empty()
        && coordinates.compact_to_stable_linear_rows.is_empty()
        && coordinates.compact_to_stable_conic_rows.is_empty()
    {
        return Outcome::Solved(postsolve.recover_solution(SolutionRef {
            x: &[],
            y: &[],
            z: &[],
            conic_dual: &[],
            conic_slack: &[],
        }));
    }
    let problem = compact_problem(model, input.p, coordinates, cones, quadratic_changed);
    Outcome::Reduced(Box::new(ReducedProblem { problem, postsolve }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{problem::Bounds, settings::Settings};

    #[test]
    fn auxiliary_replacing_an_original_column_rebuilds_the_hessian() {
        let p = CscMatrix::from_triplets(2, 2, vec![0, 1], vec![0, 1], vec![2., 3.]).unwrap();
        let problem = Problem {
            p: Some(p),
            c: vec![0.; 2],
            c0: 0.,
            a: CscMatrix::from_parts(1, 2, vec![0, 1, 2], vec![0, 0], vec![1., 1.]),
            rows: vec![Constraint::Linear(Bounds {
                lower: f64::NEG_INFINITY,
                upper: 2.,
            })],
            variable_bounds: vec![],
            cones: vec![],
        };
        let (mut model, input) = Model::prepare(problem, &Settings::default(), None);
        assert!(model.fix(0, 1.));
        model.add_variable(Bounds::FREE);
        let (Outcome::Reduced(r), _, quadratic_changed) = model.export(input) else {
            panic!()
        };
        assert!(quadratic_changed);
        let p = r.problem.p.as_ref().unwrap().as_ref();
        assert_eq!(p.column(0).collect::<Vec<_>>(), [(0, 3.)]);
        assert_eq!(p.column(1).count(), 0);
        assert_eq!(r.problem.c0, 1.);
    }
}
