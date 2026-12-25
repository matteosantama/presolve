use presolve::{
    Presolver, Settings,
    settings::{Progress, WorkLimit},
};
use std::time::Duration;

#[test]
fn defaults_enable_structural_reductions_without_unbounded_or_quadratic_fill() {
    let s = Settings::default();
    assert_eq!(s.time_limit, Duration::from_secs(60));
    assert!(s.rules.lp_folding && s.rules.implied_free_equalities);
    assert!(s.substitution.allow_unit_doubleton_fill && s.final_parallel_scan);
    assert!(!s.substitution.allow_hessian_growth);
    assert_eq!(s.substitution.max_fill, 64);
    assert_eq!(s.equalities.relative_pivot, 1.0);
    assert!(matches!(s.equalities.work_limit, WorkLimit::Default));
    assert!(matches!(s.folding.work_limit, WorkLimit::Default));
}

#[test]
fn presolver_reports_effective_settings() {
    let defaults = Settings::default();
    let mut settings = defaults.clone();
    settings.numerics.feasibility = -1.0;
    settings.numerics.parallel = f64::INFINITY;
    settings.numerics.huge_bound = f64::NAN;
    settings.propagation.minimum_relative_gain = f64::NAN;
    settings.propagation.minimum_gain_factor = -1.0;
    settings.equalities.relative_pivot = 0.0;
    settings.progress = Progress::Nonzeros {
        minimum_reduction: 2.0,
    };
    settings.convex_dominance.minimum_reduction = f64::NAN;
    settings.rules.bound_shift = true;
    settings.bound_shift.max_ratio = 0.5;

    let presolver = Presolver::new(settings).unwrap();
    let s = presolver.settings();
    assert_eq!(s.numerics.feasibility, defaults.numerics.feasibility);
    assert_eq!(s.numerics.parallel, defaults.numerics.parallel);
    assert_eq!(s.numerics.huge_bound, defaults.numerics.huge_bound);
    assert_eq!(
        s.propagation.minimum_relative_gain,
        defaults.propagation.minimum_relative_gain
    );
    assert_eq!(
        s.propagation.minimum_gain_factor,
        defaults.propagation.minimum_gain_factor
    );
    assert_eq!(
        s.equalities.relative_pivot,
        defaults.equalities.relative_pivot
    );
    assert!(matches!(
        s.progress,
        Progress::Nonzeros {
            minimum_reduction: 1.0
        }
    ));
    assert_eq!(
        s.convex_dominance.minimum_reduction,
        defaults.convex_dominance.minimum_reduction
    );
    assert!(!s.rules.bound_shift);
}

#[test]
fn zero_tolerances_and_an_unlimited_bound_cutoff_are_valid() {
    let mut settings = Settings::default();
    settings.numerics.feasibility = 0.0;
    settings.numerics.parallel = 0.0;
    settings.numerics.huge_bound = f64::INFINITY;
    settings.propagation.minimum_relative_gain = 0.0;
    settings.propagation.minimum_gain_factor = 0.0;

    let presolver = Presolver::new(settings).unwrap();
    let s = presolver.settings();
    assert_eq!(s.numerics.feasibility, 0.0);
    assert_eq!(s.numerics.parallel, 0.0);
    assert_eq!(s.numerics.huge_bound, f64::INFINITY);
    assert_eq!(s.propagation.minimum_relative_gain, 0.0);
    assert_eq!(s.propagation.minimum_gain_factor, 0.0);
}
