use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, Solution},
    problem::{Bounds, Cone, Constraint},
    result::{ReducedProblem, ReductionKind, RuleId},
    settings::Rules,
};

fn presolver() -> Presolver {
    Presolver::new(Settings {
        rules: Rules {
            cones: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap()
}

fn reduce(p: Problem, kind: ReductionKind) -> Box<ReducedProblem> {
    let result = presolver().presolve(p);
    assert_eq!(result.stats.reductions.count(RuleId::Cones, kind), 1);
    assert_eq!(
        result.stats.quadratic_changed,
        kind == ReductionKind::QuadraticEpigraph
    );
    let Outcome::Reduced(r) = result.outcome else {
        panic!()
    };
    r
}

fn close(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (&a, &b) in actual.iter().zip(expected) {
        assert!((a - b).abs() < 1e-12, "{a} != {b}");
    }
}

fn round_trip(r: &ReducedProblem, reduced: &Solution) -> Solution {
    let original = r.postsolve.recover_solution(reduced.as_ref());
    let warm = r.postsolve.reduce_warm_start(original.as_ref());
    close(&warm.x, &reduced.x);
    close(&warm.z, &reduced.z);
    close(&warm.y, &reduced.y);
    close(&warm.conic_dual, &reduced.conic_dual);
    close(&warm.conic_slack, &reduced.conic_slack);
    original
}

// min t − 6x − 8y subject to (½, t, x, −y) in the rotated cone.
fn squared(half: usize) -> Problem {
    Problem {
        p: None,
        c: vec![1., -6., -8.],
        c0: 0.,
        a: CscMatrix::from_triplets(
            4,
            3,
            vec![1 - half, 2, 3],
            vec![0, 1, 2],
            vec![-1., -1., 1.],
        )
        .unwrap(),
        rows: (0..4)
            .map(|i| Constraint::Cone {
                rhs: if i == half { 0.5 } else { 0. },
                block: 0,
            })
            .collect(),
        variable_bounds: vec![Bounds::FREE; 3],
        cones: vec![Cone::RotatedSecondOrder(4)],
    }
}

#[test]
fn squared_norm_adds_diagonal_curvature_and_lifts_both_head_orders() {
    for half in [0, 1] {
        let r = reduce(squared(half), ReductionKind::QuadraticEpigraph);
        assert_eq!(r.problem.c, [-6., -8.]);
        assert!(r.problem.rows.is_empty());
        let p = r.problem.p.as_ref().unwrap();
        assert_eq!(p.row_indices(), [0, 1]);
        assert_eq!(p.values(), [2., 2.]);
        let reduced = Solution {
            x: vec![3., 4.],
            z: vec![0.; 2],
            y: vec![],
            conic_slack: vec![],
            conic_dual: vec![],
        };
        let point = round_trip(&r, &reduced);
        close(&point.x, &[25., 3., 4.]);
        let mut slack = [0.5, 25., 3., -4.];
        let mut dual = [50., 1., -6., 8.];
        slack.swap(0, half);
        dual.swap(0, half);
        close(&point.conic_slack, &slack);
        close(&point.conic_dual, &dual);
    }
}

// r = ‖(x,y)‖. The original cones imply t ≥ 2r, q ≥ r/2 and r ≤ 5.
// The external row q − x ≤ −½ is monotone in q.
fn shared() -> Problem {
    let mut rows = vec![Constraint::Linear(Bounds {
        lower: f64::NEG_INFINITY,
        upper: -0.5,
    })];
    for (block, rhs) in [15., 0., 0.].into_iter().enumerate() {
        for rhs in [rhs, 0., 0.] {
            rows.push(Constraint::Cone { rhs, block });
        }
    }
    Problem {
        p: None,
        c: vec![1., 0., -0.4, -3.2],
        c0: 0.,
        a: CscMatrix::from_triplets(
            10,
            4,
            vec![0, 0, 2, 3, 4, 5, 6, 7, 8, 9],
            vec![1, 2, 2, 3, 1, 2, 3, 0, 2, 3],
            vec![1., -1., 3., -3., -2., -1., 1., -1., 2., 2.],
        )
        .unwrap(),
        rows,
        variable_bounds: vec![Bounds::FREE; 4],
        cones: vec![Cone::SecondOrder(3); 3],
    }
}

#[test]
fn shared_norm_invalidates_an_explicit_empty_hessian() {
    let mut p = shared();
    p.p = Some(CscMatrix::zeros(4, 4).unwrap());
    let result = presolver().presolve(p);
    assert!(result.stats.quadratic_changed);
    let Outcome::Reduced(r) = result.outcome else {
        panic!()
    };
    assert_eq!(r.problem.p.unwrap().columns(), 3);
}

#[test]
fn shared_norm_splits_duals_and_routes_the_tightest_upper_bound() {
    for bounded in [false, true] {
        let mut p = shared();
        if bounded {
            p.variable_bounds[1].upper = 2.5;
            p.rows[1] = Constraint::Cone { rhs: 18., block: 0 };
        }
        let r = reduce(p, ReductionKind::SharedNorm);
        assert_eq!(r.problem.cones, [Cone::SecondOrder(3)]);
        assert!(r.postsolve.surviving_conic_coordinates().is_empty());
        assert_eq!(r.problem.variable_bounds[0].upper, 5.);
        close(&r.problem.c, &[2., -0.4, -3.2]);
        assert_eq!(
            r.problem.a.as_ref().column(0).collect::<Vec<_>>(),
            [(0, 0.5), (1, -1.)]
        );
        let reduced = Solution {
            x: vec![5., 3., 4.],
            y: vec![-2.],
            z: vec![-1., 0., 0.],
            conic_slack: vec![5., 3., 4.],
            conic_dual: vec![4., -2.4, -3.2],
        };
        let point = round_trip(&r, &reduced);
        close(&point.x, &[10., 2.5, 3., 4.]);
        let (cap, w, u, z) = if bounded {
            (18., 0., 2., -2.)
        } else {
            (15., 1. / 3., 1., 0.)
        };
        close(&point.z, &[0., z, 0., 0.]);
        close(
            &point.conic_slack,
            &[cap, -9., 12., 5., 3., -4., 10., -6., -8.],
        );
        close(
            &point.conic_dual,
            &[w, 0.6 * w, -0.8 * w, u, -0.6 * u, 0.8 * u, 1., 0.6, 0.8],
        );

        let mut independent = point;
        independent.conic_slack[6..].copy_from_slice(&[12., -4., 2.]);
        let warm = r.postsolve.reduce_warm_start(independent.as_ref());
        close(&warm.conic_slack, &[6., 2., -1.]);

        // t is loose. Normalizing its slack alone would make s₀ ≠ r.
        independent.x[0] = 12.;
        independent.conic_slack[6..].copy_from_slice(&[12., -6., -8.]);
        let warm = r.postsolve.reduce_warm_start(independent.as_ref());
        close(&warm.x, &reduced.x);
        close(&warm.conic_slack, &reduced.conic_slack);
    }
}

#[test]
fn shared_budget_recovers_each_radius_with_its_own_coefficient() {
    // Two copies of the same cones with the second budget term and cost
    // doubled. The reduced budget is r₁/2 − x₁ + r₂ − 2x₂ ≤ −1.5.
    let mut p = shared();
    p.rows[0] = Constraint::Linear(Bounds {
        lower: f64::NEG_INFINITY,
        upper: -1.5,
    });
    p.rows.extend_from_within(1..);
    for row in &mut p.rows[10..] {
        let Constraint::Cone { block, .. } = row else {
            unreachable!()
        };
        *block += 3;
    }
    p.cones.extend_from_within(..);
    p.variable_bounds.extend_from_within(..);
    p.c.extend([2., 0., -0.8, -6.4]);
    let mut pointers = p.a.column_pointers().to_vec();
    let mut rows = p.a.row_indices().to_vec();
    let mut values = p.a.values().to_vec();
    for j in 0..4 {
        for (i, a) in p.a.as_ref().column(j) {
            rows.push(if i == 0 { 0 } else { i + 9 });
            values.push(if i == 0 { 2. * a } else { a });
        }
        pointers.push(values.len());
    }
    p.a = CscMatrix::from_parts(19, 8, pointers, rows, values);
    let result = presolver().presolve(p);
    assert_eq!(
        result
            .stats
            .reductions
            .count(RuleId::Cones, ReductionKind::SharedNorm),
        2
    );
    let Outcome::Reduced(r) = result.outcome else {
        panic!()
    };
    let budget: Vec<_> = (0..6)
        .flat_map(|j| r.problem.a.as_ref().column(j))
        .filter_map(|(i, a)| (i == 0).then_some(a))
        .collect();
    close(&budget, &[0.5, -1., 1., -2.]);
    let reduced = Solution {
        x: [5., 3., 4.].repeat(2),
        y: vec![-2.],
        z: vec![-1., 0., 0., -2., 0., 0.],
        conic_slack: [5., 3., 4.].repeat(2),
        conic_dual: vec![4., -2.4, -3.2, 8., -4.8, -6.4],
    };
    let original = round_trip(&r, &reduced);
    close(&original.x, &[10., 2.5, 3., 4.].repeat(2));
    close(&original.conic_dual[3..6], &[1., -0.6, 0.8]);
    close(&original.conic_dual[12..15], &[2., -1.2, 1.6]);
}

#[test]
fn shared_norm_farkas_multiplier_has_no_objective_term() {
    let mut p = shared();
    // q ≤ −½ contradicts q ≥ r/2. In reduced coordinates r/2 ≤ −½.
    p.a = CscMatrix::from_triplets(
        10,
        4,
        vec![0, 2, 3, 4, 5, 6, 7, 8, 9],
        vec![1, 2, 3, 1, 2, 3, 0, 2, 3],
        vec![1., 3., -3., -2., -1., 1., -1., 2., 2.],
    )
    .unwrap();
    let r = reduce(p, ReductionKind::SharedNorm);
    let cert = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[-2.],
        z: &[0.; 3],
        conic_dual: &[1., 0., 0.],
    });
    close(&cert.y, &[-2.]);
    close(&cert.z, &[0.; 4]);
    close(&cert.conic_dual, &[0., 0., 0., 1., 0., 0., 0., 0., 0.]);
}

#[test]
fn skip_bounded_epigraph_nonmonotone_radius_and_unsafe_scaling() {
    let mut bounded = squared(0);
    bounded.variable_bounds[0].upper = 1.;
    let mut nonmonotone = shared();
    nonmonotone.rows[0] = Constraint::Linear(Bounds::fixed(1.));
    let mut overflow = shared();
    overflow.c[0] = f64::MAX;
    for p in [bounded, nonmonotone, overflow] {
        assert!(matches!(
            presolver().presolve(p).outcome,
            Outcome::Unchanged(_)
        ));
    }
}

// Two rotated epigraphs of the same x², with opposite tail signs.
// An unrelated free variable and linear row survive the projection.
#[test]
fn repeated_diagonal_and_homogeneous_recovery() {
    let p = Problem {
        p: None,
        c: vec![1., 1., 0., -1.],
        c0: 0.,
        a: CscMatrix::from_triplets(
            7,
            4,
            vec![0, 2, 3, 5, 6],
            vec![0, 2, 1, 2, 2],
            vec![-1., -1., -1., 1., 1.],
        )
        .unwrap(),
        rows: (0..6)
            .map(|i| Constraint::Cone {
                rhs: if i % 3 == 1 { 0.5 } else { 0. },
                block: i / 3,
            })
            .chain([Constraint::Linear(Bounds::fixed(1.))])
            .collect(),
        variable_bounds: vec![Bounds::FREE; 4],
        cones: vec![Cone::RotatedSecondOrder(3); 2],
    };
    let mut infeasible = p.clone();
    infeasible.variable_bounds[2].upper = 0.;
    let Outcome::Reduced(r) = presolver().presolve(p).outcome else {
        panic!()
    };
    assert_eq!(r.problem.p.as_ref().unwrap().values(), [4.]);
    close(
        &r.postsolve.recover_primal_ray(&[0., 1.]),
        &[0., 0., 0., 1.],
    );
    let Outcome::Reduced(r) = presolver().presolve(infeasible).outcome else {
        panic!()
    };
    let cert = r.postsolve.recover_primal_certificate(CertificateRef {
        y: &[1.],
        z: &[-1., 0.],
        conic_dual: &[],
    });
    close(&cert.conic_dual, &[0.; 6]);
    close(&cert.z, &[0., 0., -1., 0.]);
    close(&cert.y, &[1.]);
}
