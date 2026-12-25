use presolve::{
    Outcome, Presolver, Problem, Settings,
    matrix::CscMatrix,
    postsolve::{CertificateRef, SolutionRef},
    problem::{Bounds, Cone, Constraint, ProblemError},
    settings::Rules,
};
use std::panic::{AssertUnwindSafe, catch_unwind};

fn problem() -> Problem {
    Problem {
        p: None,
        c: vec![1., 0.],
        c0: 0.,
        a: CscMatrix::from_parts(4, 2, vec![0, 1, 2], vec![0, 1], vec![1., -1.]),
        rows: vec![
            Constraint::Cone { block: 1, rhs: 1. },
            Constraint::Cone { block: 1, rhs: 0. },
            Constraint::Linear(Bounds::fixed(0.)),
            Constraint::Cone { block: 0, rhs: 1. },
        ],
        variable_bounds: vec![],
        cones: vec![Cone::Nonnegative(1), Cone::SecondOrder(2)],
    }
}

#[test]
fn validate_checks_untrusted_csc_data_objectives_and_bounds() {
    let mut p = problem();
    p.validate().unwrap();
    p.a = CscMatrix::from_parts(4, 2, vec![0, 3, 2], vec![0, 1], vec![1., -1.]);
    assert!(matches!(
        p.validate(),
        Err(ProblemError::Matrix { name: "A", .. })
    ));
    let mut p = problem();
    p.p = Some(CscMatrix::from_parts(
        2,
        2,
        vec![0, 1, 1],
        vec![1],
        vec![1.],
    ));
    assert!(matches!(p.validate(), Err(ProblemError::Objective(_))));
    p.p = None;
    p.variable_bounds = vec![Bounds::FREE];
    assert!(matches!(p.validate(), Err(ProblemError::Dimension(_))));
    p.variable_bounds.push(Bounds::fixed(f64::NAN));
    assert!(matches!(
        p.validate(),
        Err(ProblemError::Bounds { index: 1, .. })
    ));
    p.variable_bounds.clear();
    p.c0 = f64::INFINITY;
    assert!(matches!(p.validate(), Err(ProblemError::Objective(_))));
}

#[test]
fn cone_blocks_can_be_permuted_but_must_be_contiguous_and_well_formed() {
    let mut p = problem();
    p.validate().unwrap();
    p.rows.swap(1, 2);
    assert!(matches!(
        p.validate(),
        Err(ProblemError::Cone { block: 1, .. })
    ));
    p.rows.swap(1, 2);
    for cone in [
        Cone::RotatedSecondOrder(1),
        Cone::PositiveSemidefinite { order: usize::MAX },
        Cone::Nonnegative(2),
    ] {
        p.cones[0] = cone;
        assert!(p.validate().is_err());
    }
    p.cones = vec![Cone::Power { alpha: 0.5 }];
    p.rows[..3].fill(Constraint::Cone { block: 0, rhs: 0. });
    p.rows[3] = Constraint::Linear(Bounds::FREE);
    p.validate().unwrap();
    p.cones[0] = Cone::Power { alpha: f64::NAN };
    assert!(p.validate().is_err());
}

#[test]
fn bad_dual_lengths_leave_output_buffers_untouched() {
    let map = problem().into_conic().map;
    let mut y = [4.];
    let mut z = [5., 6.];
    let mut w = [7.; 3];
    for n in [map.output_dimension() - 1, map.output_dimension() + 1] {
        assert!(
            catch_unwind(AssertUnwindSafe(|| map.dual_into(
                &vec![0.; n],
                &mut y,
                &mut z,
                &mut w
            )))
            .is_err()
        );
    }
    assert!(
        catch_unwind(AssertUnwindSafe(|| map.dual_into(
            &[0.; 4],
            &mut y,
            &mut z[..1],
            &mut w
        )))
        .is_err()
    );
    assert_eq!((y, z, w), ([4.], [5., 6.], [7.; 3]));
}

#[test]
fn recovery_rejects_truncated_and_oversized_slices_before_scattering() {
    let mut p = problem();
    p.variable_bounds = vec![Bounds::fixed(0.), Bounds::FREE];
    let solver = Presolver::new(Settings {
        rules: Rules {
            fixed_variables: true,
            ..Rules::none()
        },
        ..Settings::default()
    })
    .unwrap();
    let Outcome::Reduced(r) = solver.presolve(p).outcome else {
        panic!()
    };
    let map = r.postsolve;
    let mut original = map.solution();
    let reduced = map.reduce_warm_start(original.as_ref());
    let point = SolutionRef {
        conic_slack: &[],
        ..reduced.as_ref()
    };
    assert!(catch_unwind(|| map.recover_solution(point)).is_err());
    assert!(catch_unwind(|| map.recover_primal_ray(&[0.; 2])).is_err());
    let cert = CertificateRef {
        y: &[],
        z: &reduced.z,
        conic_dual: &reduced.conic_dual,
    };
    assert!(catch_unwind(|| map.recover_primal_certificate(cert)).is_err());
    original.y.clear();
    assert!(catch_unwind(|| map.reduce_warm_start(original.as_ref())).is_err());
    assert!(
        catch_unwind(AssertUnwindSafe(|| map.recover_into(
            reduced.as_ref(),
            original.as_mut(),
            &mut map.workspace()
        )))
        .is_err()
    );
}
