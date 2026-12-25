use presolve::{
    Outcome, Presolver, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, Solution},
    problem::{Bounds, Constraint, Problem},
    settings::Rules,
};

fn upper(upper: f64) -> Constraint {
    Constraint::Linear(Bounds {
        lower: f64::NEG_INFINITY,
        upper,
    })
}

fn presolve(p: Problem) -> Outcome {
    Presolver::new(Settings {
        rules: Rules {
            covering_columns: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
    .presolve(p)
    .outcome
}

// x + y ≥ 1, x + z ≥ 1. The cheaper x can cover both rows.
fn covering() -> Problem {
    Problem {
        p: None,
        c: vec![1., 2., 2.],
        c0: 0.,
        a: CscMatrix::from_triplets(2, 3, vec![0, 1, 0, 1], vec![0, 0, 1, 2], vec![-1.; 4])
            .unwrap(),
        rows: vec![upper(-1.); 2],
        variable_bounds: vec![
            Bounds {
                lower: 0.,
                upper: 1.
            };
            3
        ],
        cones: vec![],
    }
}

#[test]
fn covering_transfers_a_warm_start_and_restores_caps_and_reduced_costs() {
    let Outcome::Reduced(r) = presolve(covering()) else {
        panic!()
    };
    assert_eq!(r.problem.c, [1.]);
    assert_eq!(r.problem.variable_bounds[0].upper, f64::INFINITY);
    let warm = Solution {
        x: vec![0., 1., 1.],
        y: vec![0., 0.],
        z: vec![-1., 0., 0.],
        conic_dual: vec![],
        conic_slack: vec![],
    };
    let mut mapped = r.postsolve.reduce_warm_start(warm.as_ref());
    assert_eq!(mapped.x, [2.]);
    assert_eq!(mapped.z, [0.]);
    assert_eq!(
        r.postsolve.recover_solution(mapped.as_ref()).x,
        [1., 0., 0.]
    );
    mapped.x[0] = 1.;
    mapped.y = vec![-0.5, -0.5];
    let point = r.postsolve.recover_solution(mapped.as_ref());
    assert_eq!(point.z, [0., 1.5, 1.5]);
    assert_eq!(r.postsolve.recover_primal_ray(&[1.]), [0.; 3]);
}

#[test]
fn budget_blocks_dominance_and_farkas_multipliers_lift() {
    let mut p = covering();
    // The budget x ≤ 0 blocks both transfers, although clipping x is safe.
    p.a = CscMatrix::from_triplets(
        3,
        3,
        vec![0, 1, 0, 1, 2],
        vec![0, 0, 1, 2, 0],
        vec![-1., -1., -1., -1., 1.],
    )
    .unwrap();
    p.rows.push(upper(0.));
    assert!(matches!(presolve(p.clone()), Outcome::Unchanged(_)));
    // x + y + z ≤ 0 allows both transfers and contradicts either cover.
    p.a = CscMatrix::from_triplets(
        3,
        3,
        vec![0, 1, 0, 1, 2, 2, 2],
        vec![0, 0, 1, 2, 0, 1, 2],
        vec![-1., -1., -1., -1., 1., 1., 1.],
    )
    .unwrap();
    let Outcome::Reduced(r) = presolve(p) else {
        panic!()
    };
    assert_eq!(r.problem.variable_count(), 1);
    let proof = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[-1., 0., -1.],
        z: &[0.],
        conic_dual: &[],
    });
    assert_eq!(proof.z, [0., 0., 1.]);
}

#[test]
fn retain_caps_when_clipping_can_break_a_row_or_raise_cost() {
    let mut p = covering();
    p.rows[0] = upper(-1.5);
    p.c[2] = -1.;
    assert!(matches!(presolve(p), Outcome::Unchanged(_)));
    let mut p = covering();
    p.variable_bounds[0].lower = -1.;
    assert!(matches!(presolve(p), Outcome::Unchanged(_)));
}
