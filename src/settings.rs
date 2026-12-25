//! Rule selection, numerical tolerances, and work limits.

use std::time::Duration;

mod rules;
pub use rules::Rules;

const DEFAULT_REDUCTION: f64 = 0.05;

/// Configuration shared by all calls to a [`Presolver`](crate::Presolver).
#[derive(Clone, Debug)]
pub struct Settings {
    /// Soft budget per call, including model preparation and result export.
    /// A transaction in progress can finish after the limit.
    pub time_limit: Duration,
    /// Execution threads for parallel discovery. One runs serially. Zero lets
    /// Rayon choose the count when the presolver creates its dedicated pool.
    pub threads: usize,
    pub rules: Rules,
    pub numerics: Numerics,
    pub progress: Progress,
    /// Revisit parallel rows after the final reductions if parallel rows are enabled.
    pub final_parallel_scan: bool,
    pub substitution: SubstitutionSettings,
    pub equalities: EqualitySettings,
    pub propagation: PropagationSettings,
    pub dual_propagation: DualPropagationSettings,
    pub dominated_columns: DominatedColumnSettings,
    pub convex_dominance: ConvexDominanceSettings,
    pub bound_shift: BoundShiftSettings,
    pub folding: FoldingSettings,
    pub sparsification: SparsificationSettings,
    pub dependencies: DependencySettings,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            time_limit: Duration::from_secs(60),
            threads: 1,
            rules: Rules::default(),
            numerics: Numerics::default(),
            progress: Progress::default(),
            final_parallel_scan: true,
            substitution: SubstitutionSettings::default(),
            equalities: EqualitySettings::default(),
            propagation: PropagationSettings::default(),
            dual_propagation: DualPropagationSettings::default(),
            dominated_columns: DominatedColumnSettings::default(),
            convex_dominance: ConvexDominanceSettings::default(),
            bound_shift: BoundShiftSettings::default(),
            folding: FoldingSettings::default(),
            sparsification: SparsificationSettings::default(),
            dependencies: DependencySettings::default(),
        }
    }
}

impl Settings {
    /// Resolve numerical policies once. Work allowances still depend on the
    /// current matrix and are resolved at the start of each pass.
    pub(crate) fn normalized(mut self) -> Self {
        fn nonnegative(value: f64, default: f64) -> f64 {
            if value.is_finite() && value >= 0.0 {
                value
            } else {
                default
            }
        }

        fn fraction(value: f64) -> f64 {
            if value.is_nan() {
                DEFAULT_REDUCTION
            } else {
                value.clamp(0.0, 1.0)
            }
        }

        let defaults = Numerics::default();
        let numerics = &mut self.numerics;
        numerics.feasibility = nonnegative(numerics.feasibility, defaults.feasibility);
        numerics.parallel = nonnegative(numerics.parallel, defaults.parallel);
        if numerics.huge_bound.is_nan() || numerics.huge_bound < 0.0 {
            numerics.huge_bound = defaults.huge_bound;
        }

        let defaults = PropagationSettings::default();
        let propagation = &mut self.propagation;
        propagation.minimum_relative_gain = nonnegative(
            propagation.minimum_relative_gain,
            defaults.minimum_relative_gain,
        );
        propagation.minimum_gain_factor = nonnegative(
            propagation.minimum_gain_factor,
            defaults.minimum_gain_factor,
        );

        if let Progress::Nonzeros { minimum_reduction } = &mut self.progress {
            *minimum_reduction = fraction(*minimum_reduction);
        }
        self.convex_dominance.minimum_reduction = fraction(self.convex_dominance.minimum_reduction);

        let pivot = self.equalities.relative_pivot;
        if !(pivot > 0.0 && pivot <= 1.0) {
            self.equalities.relative_pivot = EqualitySettings::default().relative_pivot;
        }
        if !self.bound_shift.max_ratio.is_finite() || self.bound_shift.max_ratio < 1.0 {
            self.rules.bound_shift = false;
            self.bound_shift.max_ratio = BoundShiftSettings::default().max_ratio;
        }
        self
    }

    /// Threshold shared by finite primal and dual bound improvements.
    pub(crate) fn minimum_gain(&self, old: f64) -> f64 {
        (self.propagation.minimum_gain_factor * self.numerics.feasibility)
            .max(self.propagation.minimum_relative_gain * old.abs())
    }
}

/// Fill and growth limits shared by the substitution rules.
#[derive(Clone, Copy, Debug)]
pub struct SubstitutionSettings {
    /// Maximum number of new A and P coefficients per substitution.
    /// Use `usize::MAX` for unrestricted fill.
    pub max_fill: usize,
    /// Exempt linear unit-slope doubletons from the fill cap when they
    /// strictly reduce the total number of constraint coefficients.
    pub allow_unit_doubleton_fill: bool,
    /// Permit a net increase in Hessian nonzeros for standard equality and
    /// singleton substitutions. Squared-norm epigraphs and the optional
    /// quadratic residual rule have separate growth policies.
    pub allow_hessian_growth: bool,
}

impl Default for SubstitutionSettings {
    fn default() -> Self {
        Self {
            max_fill: 64,
            allow_unit_doubleton_fill: true,
            allow_hessian_growth: false,
        }
    }
}

/// Negative values and NaNs use the corresponding defaults. Only
/// `huge_bound` accepts positive infinity.
#[derive(Clone, Copy, Debug)]
pub struct Numerics {
    /// Relative margin for separation checks. Structural zeros remain exact.
    pub feasibility: f64,
    /// Relative coefficient tolerance for parallel rows and columns.
    pub parallel: f64,
    /// Propagation skips bounds with absolute value at least this large.
    /// Use positive infinity to remove the cutoff.
    pub huge_bound: f64,
}

impl Default for Numerics {
    fn default() -> Self {
        Self {
            feasibility: 1e-9,
            parallel: 1e-12,
            huge_bound: 1e7,
        }
    }
}

/// Pivot screening and work limits for short and implied-free equalities.
/// Both rules share the fill and growth policy in [`SubstitutionSettings`].
#[derive(Clone, Copy, Debug)]
pub struct EqualitySettings {
    /// Minimum pivot magnitude divided by the row maximum. Values outside (0, 1]
    /// use 1.0. The default forbids amplification; smaller values are experimental.
    pub relative_pivot: f64,
    /// Maximum transactional pivot attempts per equality per pass; zero disables them.
    pub max_pivot_attempts: usize,
    /// Rank candidates by estimated A and P work, after preferring free variables.
    pub cost_aware: bool,
    pub max_row_length: usize,
    pub min_column_length: usize,
    pub max_column_length: usize,
    pub require_free_variable: bool,
    pub require_linear_variable: bool,
    /// Limit fill to the entries removed with the equation and pivot column.
    pub preserve_nonzeros: bool,
    /// Default allowance: twice the current constraint nonzeros per short-equality
    /// pass, or sixteen times for the implied-free aggregation pass.
    pub work_limit: WorkLimit,
}

impl Default for EqualitySettings {
    fn default() -> Self {
        Self {
            relative_pivot: 1.0,
            max_pivot_attempts: 1,
            cost_aware: false,
            max_row_length: 8,
            min_column_length: 2,
            max_column_length: 8,
            require_free_variable: true,
            require_linear_variable: true,
            preserve_nonzeros: true,
            work_limit: WorkLimit::Default,
        }
    }
}

/// Work allowances count estimated sparse-entry visits, not elapsed time.
/// The independent time limit applies even with Unlimited.
#[derive(Clone, Copy, Debug, Default)]
pub enum WorkLimit {
    #[default]
    Default,
    Entries(usize),
    Unlimited,
}

impl WorkLimit {
    pub(crate) fn resolve(self, default: usize) -> usize {
        match self {
            Self::Default => default,
            Self::Entries(n) => n,
            Self::Unlimited => usize::MAX,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PropagationSettings {
    /// Accept a finite non-fixing bound change only above this fraction of the
    /// old bound magnitude and the feasibility-scaled floor below.
    /// Finite nonnegative values are valid; other values use the default 0.01.
    pub minimum_relative_gain: f64,
    /// Absolute gain floor = this factor times Numerics::feasibility.
    /// Finite nonnegative values are valid; other values use the default 1e4.
    pub minimum_gain_factor: f64,
    /// Extra rounds after the initial propagation pass. usize::MAX removes the cap.
    pub additional_rounds: usize,
    /// Default allowance: max(A nonzeros / 4, 256) across the extra rounds.
    pub work_limit: WorkLimit,
}

impl Default for PropagationSettings {
    fn default() -> Self {
        Self {
            minimum_relative_gain: 0.01,
            minimum_gain_factor: 1e4,
            additional_rounds: 3,
            work_limit: WorkLimit::Default,
        }
    }
}

/// Decide whether to repeat the fast phases and full exploration cycles.
#[derive(Clone, Copy, Debug)]
pub enum Progress {
    /// Require a strictly larger fractional reduction in A + P nonzeros.
    /// Values are clamped to `[0, 1]`; NaN is treated as the default 0.05.
    Nonzeros { minimum_reduction: f64 },
    /// Continue after any model edit, including bound changes and substitutions
    /// that increase nonzeros. This does not assert a mathematical fixed point:
    /// rule-specific candidate, numerical, work, and time limits still apply.
    AnyChange,
}

impl Default for Progress {
    fn default() -> Self {
        Self::Nonzeros {
            minimum_reduction: DEFAULT_REDUCTION,
        }
    }
}

/// Work allowance for the single dual propagation pass after the final phases.
#[derive(Clone, Copy, Debug, Default)]
pub struct DualPropagationSettings {
    /// Default: four times the constraint nonzeros, counting column visits;
    /// direction extraction shares the same allowance.
    pub work_limit: WorkLimit,
}

/// Minimum structural saving required before applying a convex-dominance batch.
#[derive(Clone, Copy, Debug)]
pub struct ConvexDominanceSettings {
    /// Require a strictly larger fractional reduction in the current A + P
    /// nonzeros. The default is 0.05 (5%). Zero accepts any nonempty batch.
    /// Values are clamped to `[0, 1]`; NaN uses 0.05. This gate is independent
    /// of Settings::progress and does not guarantee fewer solver iterations.
    pub minimum_reduction: f64,
}

impl Default for ConvexDominanceSettings {
    fn default() -> Self {
        Self {
            minimum_reduction: DEFAULT_REDUCTION,
        }
    }
}

/// Search scope for dominated columns.
#[derive(Clone, Copy, Debug, Default)]
pub struct DominatedColumnSettings {
    /// Also search from each column's shortest row, finding pairs with nested
    /// or overlapping supports. The default only tests columns of identical
    /// support, which the parallel-column scan already groups at no extra cost.
    pub general_search: bool,
    /// Default: twice the constraint nonzeros, counting visits and merge steps.
    pub work_limit: WorkLimit,
}

/// Safeguards for inequality-to-bound coordinate changes.
#[derive(Clone, Copy, Debug)]
pub struct BoundShiftSettings {
    /// Maximum newly introduced constraint coefficients per change.
    pub max_fill: usize,
    /// Maximum number of rows incident to the pivot variable.
    pub max_column_length: usize,
    /// Maximum absolute coefficient ratio and its reciprocal in the affine change.
    /// Nonfinite values and values below one disable bound shifting.
    pub max_ratio: f64,
    /// Default allowance: 64 times the current constraint nonzeros. A change
    /// scans all rows incident to its pivot, including their other entries.
    pub work_limit: WorkLimit,
}

impl Default for BoundShiftSettings {
    fn default() -> Self {
        Self {
            max_fill: 64,
            max_column_length: 64,
            max_ratio: 1e4,
            work_limit: WorkLimit::Default,
        }
    }
}

/// Limits for LP partition refinement and exact verification.
#[derive(Clone, Copy, Debug)]
pub struct FoldingSettings {
    /// Maximum alternating row/column refinement rounds.
    pub max_rounds: usize,
    /// Default allowance: 64 times the constraint nonzeros plus linear scans.
    pub work_limit: WorkLimit,
}

impl Default for FoldingSettings {
    fn default() -> Self {
        Self {
            max_rounds: 16,
            work_limit: WorkLimit::Default,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SparsificationSettings {
    /// Allow inequality references, which introduce an auxiliary activity variable.
    /// False restricts the pass to equality references.
    pub allow_auxiliary_variables: bool,
    /// Default allowance: max(8 * (A nonzeros + bound entries), 1024).
    pub work_limit: WorkLimit,
}

impl Default for SparsificationSettings {
    fn default() -> Self {
        Self {
            allow_auxiliary_variables: true,
            work_limit: WorkLimit::Default,
        }
    }
}

/// Scratch-basis bounds for exact-arithmetic equality dependency detection.
#[derive(Clone, Copy, Debug)]
pub struct DependencySettings {
    /// Maximum input and intermediate scratch row length.
    pub max_row_length: usize,
    /// Maximum independent rows retained in the scratch basis.
    pub max_basis_rows: usize,
    /// Default: four times the constraint nonzeros, once after ordinary phases.
    pub work_limit: WorkLimit,
}

impl Default for DependencySettings {
    fn default() -> Self {
        Self {
            max_row_length: 128,
            max_basis_rows: 64,
            work_limit: WorkLimit::Default,
        }
    }
}
