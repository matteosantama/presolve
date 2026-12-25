use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::Solution,
    problem::{Bounds, Constraint},
    result::{ReductionKind, RuleId},
    settings::Rules,
};

fn presolver() -> Presolver {
    Presolver::new(Settings {
        rules: Rules {
            redundant_inequalities: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
}

fn problem<const N: usize>(rows: [[f64; N]; 3], rhs: f64) -> Problem {
    Problem {
        p: None,
        c: rows[2].iter().map(|a| -a).collect(),
        c0: 0.,
        a: CscMatrix::from_triplets(
            3,
            N,
            (0..3).flat_map(|i| [i; N]).collect(),
            (0..3).flat_map(|_| 0..N).collect(),
            rows.into_iter().flatten().collect(),
        )
        .unwrap(),
        rows: [0., 22., rhs]
            .map(|upper| {
                Constraint::Linear(Bounds {
                    lower: f64::NEG_INFINITY,
                    upper,
                })
            })
            .into(),
        variable_bounds: vec![Bounds::FREE; N],
        cones: vec![],
    }
}

#[test]
fn shear_wall_inequality_transfers_dual_warm_start_and_recovers_solution() {
    // The third inequality is four times the first plus the second.
    let p = problem([[1., 1.], [1., -1.], [5., 3.]], 22.);
    let result = presolver().presolve(p);
    assert_eq!(
        result
            .stats
            .reductions
            .count(RuleId::RedundantInequalities, ReductionKind::DependentRow),
        1
    );
    let Outcome::Reduced(r) = result.outcome else {
        panic!()
    };
    assert_eq!(r.problem.row_count(), 2);
    let point = Solution {
        x: vec![11., -11.],
        y: vec![0., 0., -1.],
        z: vec![0.; 2],
        conic_slack: vec![],
        conic_dual: vec![],
    };
    let warm = r.postsolve.reduce_warm_start(point.as_ref());
    assert_eq!(warm.y, [-4., -1.]);
    let recovered = r.postsolve.recover_solution(warm.as_ref());
    assert_eq!(recovered.x, point.x);
    assert_eq!(recovered.y, [-4., -1., 0.]);
}

#[test]
fn checks_all_coefficients_and_the_bound_exactly() {
    let solver = presolver();
    // The first two columns are proportional. The third determines the weights.
    let rows = [[1., 1., 1.], [1., 1., -1.], [5., 5., 3.]];
    assert!(matches!(
        solver.presolve(problem(rows, 23.)).outcome,
        Outcome::Reduced(_)
    ));
    for p in [
        problem(rows, 21.),
        problem(rows, 22.0_f64.next_down()),
        problem([[1., 1., 1.], [1., -1., 1.], [5., 3., 6.]], 22.),
        problem([[1., 1., 1.], [1., -1., 1.], [-5., -3., -5.]], 22.),
    ] {
        assert!(matches!(solver.presolve(p).outcome, Outcome::Unchanged(_)));
    }
}
