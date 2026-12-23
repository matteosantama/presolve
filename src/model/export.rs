//! Export the surviving rows and columns and their postsolve map.
use super::{Input, Model, RowDomain};
use crate::{
    matrix::CscMatrix,
    postsolve::{Coordinates, Postsolve, SolutionRef},
    problem::{Cone, Constraint, Problem},
    result::{Outcome, ReducedProblem, Size},
};
use std::sync::Arc;

impl Model {
    pub(crate) fn export(self, input: Input) -> (Outcome, Size) {
        if self.revision == 0 {
            let before = input.before;
            return (Outcome::Unchanged(input.restore(self)), before);
        }
        let after = self.size();
        (pack(self, input), after)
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

/// Inverse of a compact-to-stable map; unmapped stable indices hold `usize::MAX`.
fn inverse(map: &[usize], len: usize) -> Vec<usize> {
    let mut out = vec![usize::MAX; len];
    for (at, &j) in map.iter().enumerate() {
        out[j] = at;
    }
    out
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
    // Surviving cone coordinates keep their input position for slack copies.
    let original_positions = if input_conic.is_empty() {
        Vec::new()
    } else {
        inverse(&input_conic, model.rows.len())
    };
    let transformed: std::collections::HashSet<_> =
        if coordinates.compact_to_stable_conic_rows.is_empty() {
            std::collections::HashSet::new()
        } else {
            model
                .postsolve
                .records
                .iter()
                .filter_map(|record| {
                    if let crate::model::tape::Record::SocAggregated { row, .. } = record {
                        Some(*row)
                    } else {
                        None
                    }
                })
                .collect()
        };
    let direct_slacks = coordinates
        .compact_to_stable_conic_rows
        .iter()
        .enumerate()
        .filter(|&(_, i)| !transformed.contains(i))
        .map(|(at, &i)| (original_positions[i], at))
        .collect();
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
    before: Size,
) -> Problem {
    let compact_to_stable_columns = &coordinates.compact_to_stable_columns;
    let stable_to_compact_columns = inverse(compact_to_stable_columns, model.alive.len());
    let n = compact_to_stable_columns.len();
    let p = if model.objective.p.revision == 0
        && compact_to_stable_columns
            .iter()
            .copied()
            .eq(0..before.variables)
    {
        original_p
    } else if original_p.is_some() || model.objective.p.nnz() != 0 {
        Some(
            model
                .objective
                .p
                .pack_upper(compact_to_stable_columns, &stable_to_compact_columns),
        )
    } else {
        None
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

fn pack(mut model: Model, input: Input) -> Outcome {
    let survivors = survivors(&model);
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
    let problem = compact_problem(model, input.p, coordinates, cones, input.before);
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
        let (Outcome::Reduced(r), _) = model.export(input) else {
            panic!()
        };
        let p = r.problem.p.as_ref().unwrap().as_ref();
        assert_eq!(p.column(0).collect::<Vec<_>>(), [(0, 3.)]);
        assert_eq!(p.column(1).count(), 0);
        assert_eq!(r.problem.c0, 1.);
    }
}
