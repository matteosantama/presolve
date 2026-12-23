use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, SolutionRef},
    problem::{Bounds, Cone, Constraint},
    settings::Rules,
};

fn bounds_only(p: Problem) -> Outcome {
    Presolver::new(Settings {
        rules: Rules {
            redundant_bounds: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
    .presolve(p)
    .outcome
}

// The cone slack is (2x − 2, 6 − 3y, z).
fn problem(cone: Cone) -> Problem {
    Problem {
        p: None,
        c: vec![2., 0., 0.],
        c0: 0.,
        a: CscMatrix::from_parts(3, 3, vec![0, 1, 2, 3], vec![0, 1, 2], vec![-2., 3., -1.]),
        rows: [-2., 6., 0.]
            .map(|rhs| Constraint::Cone { block: 0, rhs })
            .to_vec(),
        variable_bounds: vec![
            Bounds {
                lower: 1.,
                upper: 4.,
            },
            Bounds {
                upper: 2.,
                ..Bounds::FREE
            },
            Bounds {
                lower: 0.,
                ..Bounds::FREE
            },
        ],
        cones: vec![cone],
    }
}

#[test]
fn soc_drops_only_the_head_bound_and_keeps_the_cone_multiplier() {
    let p = problem(Cone::SecondOrder(3));
    let mut expected = p.variable_bounds.clone();
    expected[0].lower = f64::NEG_INFINITY;
    let Outcome::Reduced(r) = bounds_only(p) else {
        panic!()
    };
    assert_eq!(r.problem.variable_bounds, expected);
    let s = r.postsolve.recover_solution(SolutionRef {
        x: &[1., 2., 0.],
        y: &[],
        z: &[0.; 3],
        conic_dual: &[1., 0., 0.],
        conic_slack: &[0.; 3],
    });
    assert_eq!(s.z, [0.; 3]);
    assert_eq!(s.conic_dual, [1., 0., 0.]);
}

#[test]
fn rotated_heads_imply_opposite_sides_and_preserve_a_certificate() {
    let mut p = problem(Cone::RotatedSecondOrder(3));
    // The additional row x ≤ 0 contradicts the first head.
    p.a = CscMatrix::from_parts(
        4,
        3,
        vec![0, 2, 3, 4],
        vec![0, 3, 1, 2],
        vec![-2., 1., 3., -1.],
    );
    p.rows.push(Constraint::Linear(Bounds {
        upper: 0.,
        ..Bounds::FREE
    }));
    p.variable_bounds[0].upper = f64::INFINITY;
    let tail = p.variable_bounds[2];
    let Outcome::Reduced(r) = bounds_only(p) else {
        panic!()
    };
    assert_eq!(
        r.problem.variable_bounds,
        [Bounds::FREE, Bounds::FREE, tail]
    );
    let cert = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[-1.],
        z: &[0.; 3],
        conic_dual: &[0.5, 0., 0.],
    });
    assert_eq!(cert.y, [-1.]);
    assert_eq!(cert.z, [0.; 3]);
    assert_eq!(cert.conic_dual, [0.5, 0., 0.]);
}

#[test]
fn fixed_and_rounded_bounds_are_retained() {
    let mut p = problem(Cone::RotatedSecondOrder(3));
    p.variable_bounds[0] = Bounds::fixed(1.);
    // The stored upper bound is below 1/3, even though its product with 3 rounds to 1.
    p.rows[1] = Constraint::Cone { block: 0, rhs: 1. };
    p.variable_bounds[1].upper = 1. / 3.;
    assert!(matches!(bounds_only(p), Outcome::Unchanged(_)));
}
