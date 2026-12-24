use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, Solution},
    problem::{Bounds, Cone, Constraint},
    result::ReducedProblem,
    settings::Rules,
};

fn reduce(p: Problem, cone: bool) -> Box<ReducedProblem> {
    let presolver = Presolver::new(Settings {
        rules: Rules {
            cones: cone,
            quadratic_residuals: cone,
            repeated_paths: !cone,
            parallel_rows: !cone,
            ..Rules::none()
        },
        ..Default::default()
    })
    .unwrap();
    let Outcome::Reduced(out) = presolver.presolve(p).outcome else {
        panic!("missing reduction")
    };
    out
}
fn paths() -> Problem {
    // x ≤ u ≤ y and x ≤ v ≤ y, stored with opposite row signs.
    let upper = Constraint::Linear(Bounds {
        lower: f64::NEG_INFINITY,
        upper: 0.,
    });
    let lower = Constraint::Linear(Bounds {
        lower: 0.,
        upper: f64::INFINITY,
    });
    Problem {
        c: vec![-1., 0., 0., 1.],
        c0: 0.,
        p: None,
        a: CscMatrix::from_triplets(
            4,
            4,
            vec![0, 0, 1, 1, 2, 2, 3, 3],
            vec![0, 1, 1, 3, 0, 2, 2, 3],
            vec![1., -1., 1., -1., -1., 1., -1., 1.],
        )
        .unwrap(),
        rows: vec![upper, upper, lower, lower],
        cones: vec![],
        variable_bounds: vec![Bounds::FREE; 4],
    }
}
fn check_dual(y: &[f64]) {
    assert!(y[0] <= 0. && y[1] <= 0. && y[2] >= 0. && y[3] >= 0.);
    assert_eq!(y[0], y[1]);
    assert_eq!(y[2], y[3]);
    assert_eq!(y[2] - y[0], 1.);
}
fn price(r: &ReducedProblem) -> f64 {
    let Constraint::Linear(b) = r.problem.rows[0] else {
        panic!()
    };
    if b.upper == 0. { -1. } else { 1. }
}
#[test]
fn path_solution_and_warm_start() {
    let r = reduce(paths(), false);
    assert_eq!(r.problem.c, [-1., 1.]);
    assert_eq!(r.problem.rows.len(), 1);
    let s = Solution {
        x: vec![2., 2.],
        y: vec![price(&r)],
        z: vec![0.; 2],
        conic_dual: vec![],
        conic_slack: vec![],
    };
    let mut orig = r.postsolve.recover_solution(s.as_ref());
    assert_eq!(orig.x, [2.; 4]);
    check_dual(&orig.y);
    orig.y = vec![-0.4, -0.4, 0.6, 0.6];
    let warm = r.postsolve.reduce_warm_start(orig.as_ref());
    assert_eq!(warm.x, s.x);
    assert_eq!(warm.y, s.y);
}
#[test]
fn path_ray_and_infeasibility() {
    let mut p = paths();
    p.c[3] = 0.5;
    let r = reduce(p, false);
    assert_eq!(r.postsolve.recover_primal_ray(&[1., 1.]), [1.; 4]);
    let mut p = paths();
    p.variable_bounds[0].lower = 2.;
    p.variable_bounds[3].upper = 1.;
    let r = reduce(p, false);
    let f = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[price(&r)],
        z: &[1., -1.],
        conic_dual: &[],
    });
    assert_eq!(f.z, [1., 0., 0., -1.]);
    check_dual(&f.y);
}
#[test]
fn path_skip_if_not_repeated_or_not_flat() {
    let mut p = paths();
    p.c[1] = 1.;
    let driver = Presolver::new(Settings {
        rules: Rules {
            repeated_paths: true,
            parallel_rows: true,
            ..Rules::none()
        },
        ..Default::default()
    })
    .unwrap();
    assert!(matches!(driver.presolve(p).outcome, Outcome::Unchanged(_)));
    let mut p = paths();
    p.variable_bounds[1].lower = 0.;
    assert!(matches!(driver.presolve(p).outcome, Outcome::Unchanged(_)));
    let mut p = paths();
    p.rows[0] = Constraint::Linear(Bounds::fixed(0.));
    assert!(matches!(driver.presolve(p).outcome, Outcome::Unchanged(_)));
}
fn residual() -> Problem {
    // min t - 4x - 6y, z = 2x + 3y, (1/2,t,z) in Qr.
    Problem {
        c: vec![-4., -6., 0., 1.],
        c0: 0.,
        p: None,
        a: CscMatrix::from_triplets(
            4,
            4,
            vec![0, 0, 0, 2, 3],
            vec![0, 1, 2, 3, 2],
            vec![-2., -3., 1., -1., -1.],
        )
        .unwrap(),
        rows: vec![
            Constraint::Linear(Bounds::fixed(0.)),
            Constraint::Cone { rhs: 0.5, block: 0 },
            Constraint::Cone { rhs: 0., block: 0 },
            Constraint::Cone { rhs: 0., block: 0 },
        ],
        cones: vec![Cone::RotatedSecondOrder(3)],
        variable_bounds: vec![Bounds::FREE; 4],
    }
}
#[test]
fn residual_epigraph_composition() {
    let r = reduce(residual(), true);
    assert_eq!(r.problem.c, [-4., -6.]);
    assert_eq!(r.problem.p.as_ref().unwrap().values(), [8., 12., 18.]);
    assert!(r.problem.rows.is_empty());
    let s = Solution {
        x: vec![0.5, 0.],
        y: vec![],
        z: vec![0.; 2],
        conic_dual: vec![],
        conic_slack: vec![],
    };
    let orig = r.postsolve.recover_solution(s.as_ref());
    assert_eq!(orig.x, [0.5, 0., 1., 1.]);
    assert_eq!(orig.y, [2.]);
    assert_eq!(orig.conic_slack, [0.5, 1., 1.]);
    assert_eq!(orig.conic_dual, [2., 1., -2.]);
    assert_eq!(orig.z, [0.; 4]);
    let warm = r.postsolve.reduce_warm_start(orig.as_ref());
    assert_eq!(warm.x, s.x);
    assert_eq!(warm.z, s.z);
}
#[test]
fn residual_keeps_the_square_when_expansion_would_be_indefinite() {
    // Rounding (1 + 2⁻²⁸)² down makes the 2×2 Hessian indefinite.
    let mut p = residual();
    p.a.values_mut()[..2].copy_from_slice(&[-1., -(1. + 2_f64.powi(-28))]);
    let r = reduce(p, true);
    assert_eq!(r.problem.variable_count(), 3);
    assert_eq!(r.problem.rows, [Constraint::Linear(Bounds::fixed(0.))]);
    assert_eq!(r.problem.p.unwrap().values(), [2.]);
}

#[test]
fn residual_can_round_with_independent_diagonal_curvature() {
    // As in chainsing, the y² term makes the expanded block positive definite.
    let mut p = residual();
    p.cones[0] = Cone::RotatedSecondOrder(4);
    p.rows.push(Constraint::Cone { rhs: 0., block: 0 });
    p.a = CscMatrix::from_triplets(
        5,
        4,
        vec![0, 0, 0, 2, 3, 4],
        vec![0, 1, 2, 3, 2, 1],
        vec![-1., -(1. + 2_f64.powi(-28)), 1., -1., -1., -1.],
    )
    .unwrap();
    let r = reduce(p, true);
    assert_eq!(r.problem.variable_count(), 2);
    assert!(r.problem.rows.is_empty());
}

#[test]
fn residual_homogeneous_maps() {
    let mut p = residual();
    p.c[0] = -5.;
    let r = reduce(p, true);
    assert_eq!(
        r.postsolve.recover_primal_ray(&[3., -2.]),
        [3., -2., 0., 0.]
    );
    let mut p = residual();
    p.variable_bounds[0].upper = 0.;
    p.rows.push(Constraint::Linear(Bounds::fixed(1.)));
    p.a = CscMatrix::from_triplets(
        5,
        4,
        vec![0, 0, 0, 2, 3, 4],
        vec![0, 1, 2, 3, 2, 0],
        vec![-2., -3., 1., -1., -1., 1.],
    )
    .unwrap();
    let r = reduce(p, true);
    let f = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[1.],
        z: &[-1., 0.],
        conic_dual: &[],
    });
    assert_eq!(f.y, [0., 1.]);
    assert_eq!(f.z, [-1., 0., 0., 0.]);
    assert_eq!(f.conic_dual, [0.; 3]);
}
