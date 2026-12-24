use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, Solution},
    problem::{Bounds, Cone, Constraint},
    settings::Rules,
};

// ‖(2x − 2, −y + 1)‖ ≤ 1 implies 2x + y ≤ 3 + √2.
// The separate coordinate intervals give only 2x + y ≤ 5.
fn soft_constraint(rhs: f64) -> Problem {
    Problem {
        p: None,
        c: vec![0., 0., 3.],
        c0: 0.,
        a: CscMatrix::from_triplets(
            4,
            3,
            vec![0, 0, 0, 2, 3],
            vec![0, 1, 2, 0, 1],
            vec![2., 1., -2., 2., -1.],
        )
        .unwrap(),
        rows: vec![
            Constraint::Linear(Bounds {
                lower: f64::NEG_INFINITY,
                upper: rhs,
            }),
            Constraint::Cone { rhs: 1., block: 0 },
            Constraint::Cone { rhs: 2., block: 0 },
            Constraint::Cone { rhs: -1., block: 0 },
        ],
        variable_bounds: vec![
            Bounds::FREE,
            Bounds::FREE,
            Bounds {
                lower: 0.,
                upper: f64::INFINITY,
            },
        ],
        cones: vec![Cone::SecondOrder(3)],
    }
}

fn soc_redundancy() -> Presolver {
    Presolver::new(Settings {
        rules: Rules {
            soc_redundancy: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
}

#[test]
fn soc_support_proves_a_penalty_unnecessary_and_recovers_its_price() {
    let driver = soc_redundancy();
    let Outcome::Reduced(r) = driver.presolve(soft_constraint(4.5)).outcome else {
        panic!()
    };
    assert_eq!(r.problem.variable_count(), 2);
    assert_eq!(r.problem.row_count(), 3);
    let reduced = Solution {
        x: vec![1., 1.],
        y: vec![],
        z: vec![0.; 2],
        conic_slack: vec![1., 0., 0.],
        conic_dual: vec![0.; 3],
    };
    let point = r.postsolve.recover_solution(reduced.as_ref());
    let warm = r.postsolve.reduce_warm_start(point.as_ref());
    assert_eq!(warm.x, reduced.x);
    assert_eq!(warm.conic_slack, reduced.conic_slack);
    assert_eq!(point.x, [1., 1., 0.]);
    assert_eq!(point.y, [0.]);
    assert_eq!(point.z, [0., 0., 3.]);
    let proof = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[],
        z: &[0.; 2],
        conic_dual: &[0.; 3],
    });
    assert_eq!(proof.z, [0.; 3]);
    assert!(matches!(
        driver.presolve(soft_constraint(4.4)).outcome,
        Outcome::Unchanged(_)
    ));
    let mut p = soft_constraint(5.);
    p.c[2] = -1.;
    assert!(matches!(driver.presolve(p).outcome, Outcome::Unchanged(_)));
}

#[test]
fn remove_a_sum_only_when_the_retained_caps_certify_it() {
    let mut p = soft_constraint(1.);
    p.a = CscMatrix::from_triplets(
        4,
        3,
        vec![0, 0, 2, 3],
        vec![0, 1, 0, 1],
        vec![2., 1., 2., -1.],
    )
    .unwrap();
    p.variable_bounds[0].upper = 1.;
    p.variable_bounds[1].upper = 1.;
    p.rows[0] = Constraint::Linear(Bounds {
        lower: f64::NEG_INFINITY,
        upper: 3.1,
    });
    let driver = soc_redundancy();
    let Outcome::Reduced(r) = driver.presolve(p.clone()).outcome else {
        panic!()
    };
    assert_eq!(r.problem.row_count(), 3);
    assert_eq!(r.problem.variable_bounds, p.variable_bounds);
    p.variable_bounds[1].upper = 1.2;
    assert!(matches!(driver.presolve(p).outcome, Outcome::Unchanged(_)));
}
