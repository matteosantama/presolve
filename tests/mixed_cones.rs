use presolve::{
    Outcome, Presolver, Problem,
    matrix::CscMatrix,
    postsolve::{CertificateRef, SolutionRef},
    problem::{Bounds, Cone, Constraint},
};

// With v fixed at 4, scale · (7 − sign·x, 3, −v) ∈ Q gives sign·x ≤ 2.
// The rotated cone (t, ½, 0, sign·x) gives t ≥ x². For the infeasible
// variant, replace it by (sign·x − 3, ½, 0, t), requiring sign·x ≥ 3.
fn problem(sign: f64, scale: f64, reverse: bool, infeasible: bool) -> Problem {
    let mut rows = Vec::new();
    let (mut i, mut j, mut a) = (vec![], vec![], vec![]);
    let mut row = |block, rhs, column, value| {
        if value != 0. {
            i.push(rows.len());
            j.push(column);
            a.push(value);
        }
        rows.push(Constraint::Cone { block, rhs });
    };
    for block in if reverse { [1, 0] } else { [0, 1] } {
        if block == 0 {
            row(0, 7. * scale, 0, sign * scale);
            row(0, 3. * scale, 0, 0.);
            row(0, 0., 1, scale);
        } else {
            if infeasible {
                row(1, -3., 0, -sign);
            } else {
                row(1, 0., 2, -1.);
            }
            row(1, 0.5, 0, 0.);
            row(1, 0., 0, 0.);
            if infeasible {
                row(1, 0., 2, -1.);
            } else {
                row(1, 0., 0, -sign);
            }
        }
    }
    Problem {
        p: None,
        c: vec![-6. * sign, 0., 1.],
        c0: 0.,
        a: CscMatrix::from_triplets(rows.len(), 3, i, j, a).unwrap(),
        rows,
        variable_bounds: vec![Bounds::FREE, Bounds::fixed(4.), Bounds::FREE],
        cones: vec![Cone::SecondOrder(3), Cone::RotatedSecondOrder(4)],
    }
}

fn variants(mut check: impl FnMut(f64, f64, bool)) {
    for sign in [-1., 1.] {
        for scale in [0.125, 8.] {
            for reverse in [false, true] {
                check(sign, scale, reverse);
            }
        }
    }
}

fn ordered(soc: [f64; 3], rotated: [f64; 4], reverse: bool) -> Vec<f64> {
    let mut values = Vec::from(soc);
    values.extend(rotated);
    if reverse {
        values.rotate_left(3);
    }
    values
}

#[test]
fn fixed_column_and_two_cone_reductions_preserve_the_optimum_and_warm_start() {
    variants(|sign, scale, reverse| {
        let p = problem(sign, scale, reverse, false);
        p.validate().unwrap();
        let Outcome::Reduced(r) = Presolver::default().presolve(p).outcome else {
            panic!()
        };
        r.problem.validate().unwrap();
        // The rotated epigraph becomes x². Minimize x² − 6 sign·x
        // subject to the bound sign·x ≤ 2 from the ordinary cone.
        assert!(r.problem.cones.is_empty());
        assert_eq!(r.problem.p.as_ref().unwrap().values(), &[2.]);
        assert_eq!(r.problem.c, [-6. * sign]);
        let reduced = SolutionRef {
            x: &[2. * sign],
            y: &[],
            z: &[-2. * sign],
            conic_slack: &[],
            conic_dual: &[],
        };
        let sol = r.postsolve.recover_solution(reduced);
        assert_eq!(sol.x, [2. * sign, 4., 4.]);
        assert_eq!(sol.z, [0., 1.6, 0.]);
        assert_eq!(
            sol.conic_slack,
            ordered(
                [5. * scale, 3. * scale, -4. * scale],
                [4., 0.5, 0., 2.],
                reverse
            )
        );
        assert_eq!(
            sol.conic_dual,
            ordered(
                [2. / scale, -1.2 / scale, 1.6 / scale],
                [1., 8., 0., -4.],
                reverse
            )
        );
        let warm = r.postsolve.reduce_warm_start(sol.as_ref());
        assert_eq!(warm.x, reduced.x);
        assert_eq!(warm.z, reduced.z);
        assert_eq!(warm.conic_slack, reduced.conic_slack);
        assert_eq!(warm.conic_dual, reduced.conic_dual);
    });
}

#[test]
fn recovered_ray_has_zero_fixed_coordinate_and_decreases_cost() {
    variants(|sign, scale, reverse| {
        let mut p = problem(sign, scale, reverse, false);
        p.c[2] = -1.;
        let Outcome::Reduced(r) = Presolver::default().presolve(p).outcome else {
            panic!()
        };
        // With a negative cost the epigraph survives. A feasible base point
        // needs the fixed offset v = 4, but its recession direction must not.
        assert_eq!(r.problem.cones, [Cone::RotatedSecondOrder(3)]);
        let base = r.postsolve.recover_solution(SolutionRef {
            x: &[0., 1.],
            y: &[],
            z: &[0., 0.],
            conic_slack: &[1., 0.5, 0.],
            conic_dual: &[0.; 3],
        });
        assert_eq!(base.x, [0., 4., 1.]);
        assert_eq!(
            base.conic_slack,
            ordered(
                [7. * scale, 3. * scale, -4. * scale],
                [1., 0.5, 0., 0.],
                reverse
            )
        );
        // Increasing only t preserves both cones and decreases the objective.
        assert_eq!(r.postsolve.recover_primal_ray(&[0., 1.]), [0., 0., 1.]);
    });
}

#[test]
fn conflicting_cone_heads_lift_a_farkas_certificate() {
    variants(|sign, scale, reverse| {
        let p = problem(sign, scale, reverse, true);
        let Outcome::Reduced(r) = Presolver::default().presolve(p).outcome else {
            panic!()
        };
        let proof = r.postsolve.recover_primal_certificate(CertificateRef {
            y: &[],
            z: &[-sign, 0.],
            conic_dual: &[1., 0., 0.],
        });
        // The lifted multipliers cancel the x and v coefficients. The
        // contradiction margin is 4·0.8 − (7 − 3·0.6 − 3) = 1.
        assert_eq!(proof.z, [0., 0.8, 0.]);
        assert_eq!(
            proof.conic_dual,
            ordered(
                [1. / scale, -0.6 / scale, 0.8 / scale],
                [1., 0., 0., 0.],
                reverse
            )
        );
    });
}
