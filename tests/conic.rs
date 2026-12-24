use presolve::{
    Outcome, Presolver, Problem,
    matrix::CscMatrix,
    postsolve::Solution,
    problem::{Bounds, Cone, Constraint},
};

#[test]
fn a_constant_rotated_cone_can_rule_out_an_unbounded_lp() {
    let solve = |rhs: [f64; 3]| {
        Presolver::default()
            .presolve(Problem {
                p: None,
                c: vec![-1.],
                c0: 0.,
                a: CscMatrix::zeros(3, 1).unwrap(),
                rows: rhs.map(|rhs| Constraint::Cone { rhs, block: 0 }).to_vec(),
                cones: vec![Cone::RotatedSecondOrder(3)],
                variable_bounds: vec![],
            })
            .outcome
    };
    for rhs in [
        [1e16, -0.5, 0.],
        [-0.5, 1e16, 0.],
        [1e16, 0.5, 2e8],
        [0.5, 1e16, 2e8],
        [0., 0., 1.],
    ] {
        let Outcome::Infeasible(c) = solve(rhs) else {
            panic!("{rhs:?}")
        };
        let w = &c.conic_dual;
        assert!(w[0] >= 0. && w[1] >= 0. && 2. * w[0] * w[1] >= w[2] * w[2]);
        assert!(w.iter().zip(rhs).map(|(a, b)| a * b).sum::<f64>() < 0.);
    }

    // A violation of one ulp is too close to certify either way.
    assert!(matches!(
        solve([0.5, 1., 1_f64.next_up()]),
        Outcome::Unchanged(_)
    ));
    let Outcome::Unbounded(c) = solve([1e16, 0.5, 5e7]) else {
        panic!()
    };
    assert!(c.ray[0] > 0.);
}

#[test]
fn conic_export_follows_row_order_with_and_without_bound_expansion() {
    for expand in [false, true] {
        let p = Problem {
            p: None,
            c: vec![0.],
            c0: 0.,
            a: CscMatrix::from_parts(3, 1, vec![0, 3], vec![0, 1, 2], vec![1., 2., 3.]),
            rows: vec![
                Constraint::Cone { block: 1, rhs: 1. },
                Constraint::Cone { block: 1, rhs: 2. },
                Constraint::Cone { block: 0, rhs: 0. },
            ],
            cones: vec![Cone::Zero(1), Cone::Nonnegative(2)],
            variable_bounds: if expand {
                vec![Bounds::fixed(0.)]
            } else {
                vec![]
            },
        };
        let export = p.into_conic();
        let offset = usize::from(expand);
        assert_eq!(export.map.conic_offset(), offset);
        assert_eq!(
            &export.problem.cones[offset..],
            &[Cone::Nonnegative(2), Cone::Zero(1)]
        );
        assert_eq!(&export.problem.b[offset..], &[1., 2., 0.]);
        assert_eq!(&export.problem.a.values()[offset..], &[1., 2., 3.]);
        let dual = &[4., 5., 6., -7.][1 - offset..];
        let c = export.map.dual(dual);
        assert_eq!(c.conic_dual, [5., 6., -7.]);
        let s = Solution {
            x: vec![0.],
            y: c.y,
            z: c.z,
            conic_dual: c.conic_dual,
            conic_slack: vec![1., 2., 0.],
        };
        assert_eq!(export.map.warm_dual(&s), dual);
    }
}
