use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::SolutionRef,
    problem::{Bounds, Cone, Constraint},
    settings::Rules,
};

// Minimize −2x with (h − x, z) in the second-order cone.
fn problem(h: f64, z: &[f64]) -> Problem {
    let dim = z.len() + 1;
    Problem {
        p: None,
        c: vec![-2.0],
        c0: 0.0,
        a: CscMatrix::from_parts(dim, 1, vec![0, 1], vec![0], vec![1.0]),
        rows: std::iter::once(h)
            .chain(z.iter().copied())
            .map(|rhs| Constraint::Cone { block: 0, rhs })
            .collect(),
        variable_bounds: vec![],
        cones: vec![Cone::SecondOrder(dim)],
    }
}

fn cones_only() -> Presolver {
    Presolver::new(Settings {
        rules: Rules {
            cones: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
}

#[test]
fn constant_tail_becomes_one_inequality_and_lifts_its_dual() {
    let Outcome::Reduced(r) = cones_only().presolve(problem(7., &[3., 0., -4.])).outcome else {
        panic!()
    };
    assert!(r.problem.cones.is_empty());
    assert_eq!(
        r.problem.rows,
        [Constraint::Linear(Bounds {
            lower: f64::NEG_INFINITY,
            upper: 2.
        })]
    );
    let reduced = SolutionRef {
        x: &[2.],
        y: &[-2.],
        z: &[0.],
        conic_dual: &[],
        conic_slack: &[],
    };
    let solution = r.postsolve.recover_solution(reduced);
    assert_eq!(solution.conic_slack, [5., 3., 0., -4.]);
    assert_eq!(solution.conic_dual, [2., -1.2, 0., 1.6]);
    let warm = r.postsolve.reduce_warm_start(solution.as_ref());
    assert_eq!(warm.x, reduced.x);
    assert_eq!(warm.y, reduced.y);
    assert!(warm.conic_slack.is_empty() && warm.conic_dual.is_empty());
}

#[test]
fn fixed_variable_exposes_a_constant_tail_and_recovers_its_multiplier() {
    // The second tail coordinate is −v, with v fixed to 4.
    let mut p = problem(7., &[3., 0.]);
    p.a = CscMatrix::from_parts(3, 2, vec![0, 1, 2], vec![0, 2], vec![1., 1.]);
    p.c.push(0.);
    p.variable_bounds = vec![Bounds::FREE, Bounds::fixed(4.)];
    let Outcome::Solved(s) = Presolver::default().presolve(p).outcome else {
        panic!()
    };
    assert_eq!(s.x, [2., 4.]);
    assert_eq!(s.conic_slack, [5., 3., -4.]);
    assert_eq!(s.conic_dual, [2., -1.2, 1.6]);
    assert_eq!(s.z, [0., 1.6]);
}

#[test]
fn conflicting_lower_bound_lifts_a_farkas_certificate() {
    let mut p = problem(7., &[3., -4.]);
    p.variable_bounds = vec![Bounds {
        lower: 3.,
        upper: f64::INFINITY,
    }];
    let Outcome::Infeasible(c) = Presolver::default().presolve(p).outcome else {
        panic!()
    };
    let w = &c.conic_dual;
    assert_eq!(c.z[0], w[0]);
    assert!(w[0] >= w[1].hypot(w[2]));
    assert!(3. * c.z[0] > 7. * w[0] + 3. * w[1] - 4. * w[2]);
}

#[test]
fn nearly_cancelling_head_and_tail_keep_the_cone() {
    // ‖(2, 2, 1)‖ = 3. Dividing a rounded negative bound by 1e−7
    // used to make the feasible boundary point x = 0 look infeasible.
    for z in [[2., 2., 1.], [2., 1., 2.], [1., 2., 2.]] {
        for scale in [1.0, 2.0_f64.powi(23)] {
            let h = 3.0 * scale;
            for head in [h.next_down(), h, h.next_up()] {
                let mut p = problem(head, &z.map(|v| v * scale));
                p.a.values_mut()[0] = 1e-7;
                p.variable_bounds = vec![Bounds {
                    lower: 0.,
                    upper: f64::INFINITY,
                }];
                assert!(matches!(
                    Presolver::default().presolve(p).outcome,
                    Outcome::Unchanged(_)
                ));
            }
        }
    }
}

#[test]
fn constant_tail_uses_a_scaled_norm_and_skips_unrepresentable_bounds() {
    let solver = cones_only();
    let Outcome::Reduced(r) = solver.presolve(problem(0., &[3e200, 4e200])).outcome else {
        panic!()
    };
    let [Constraint::Linear(b)] = r.problem.rows[..] else {
        panic!()
    };
    assert!((b.upper / 5e200 + 1.).abs() <= f64::EPSILON);
    for p in [
        problem(-f64::MAX, &[f64::MAX]),
        problem(0., &[f64::MAX, f64::MAX]),
        problem(0., &[f64::from_bits(1)]),
    ] {
        assert!(matches!(solver.presolve(p).outcome, Outcome::Unchanged(_)));
    }
}
