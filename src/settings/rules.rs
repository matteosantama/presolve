/// Independent switches for rule families.
#[derive(Clone, Copy, Debug)]
pub struct Rules {
    pub fixed_variables: bool,
    pub empty_columns: bool,
    /// Minimize a free, row-less column with positive curvature out of the
    /// objective through its stationarity condition (a Schur complement).
    pub quadratic_elimination: bool,
    /// Collapse repeated x ≤ tᵢ ≤ y paths with free, unpriced middle columns.
    /// Requires parallel rows. Disabled by default.
    pub repeated_paths: bool,
    /// Substitute a two-term residual into an isolated square. Allows limited
    /// Hessian growth for this rule only. Disabled by default.
    pub quadratic_residuals: bool,
    pub empty_rows: bool,
    pub dual_fixing: bool,
    /// Propagate the dual constraints to find directions along which any
    /// feasible point can slide onto a row side or a variable bound without
    /// increasing the objective; each direction is verified exactly before the
    /// reduction is applied. Off by default: one pass costs about 6% of
    /// presolve time on the benchmark corpora.
    pub dual_propagation: bool,
    pub singleton_rows: bool,
    pub singleton_columns: bool,
    pub doubleton_equalities: bool,
    pub short_equalities: bool,
    /// Eliminate equality pivots whose bounds are implied by the same row.
    /// Prefer columns with at most two entries, including in long equalities.
    /// Uses equality pivot/work limits and substitution fill/Hessian policies;
    /// row and column length caps apply only to columns with more than two entries.
    /// Enabled by default.
    pub implied_free_equalities: bool,
    /// Replace an inequality by a variable bound through an invertible affine
    /// change of coordinates. Only linear pivot columns are eligible. Off by default.
    pub bound_shift: bool,
    /// Compress an LP using exactly verified equitable row/column partitions.
    /// Recovery lifts primal values and redistributes multipliers over each class.
    /// Enabled by default; quadratic and conic models are excluded.
    pub lp_folding: bool,
    /// Remove columns above a verified one-dimensional lower convex hull.
    pub convex_dominance: bool,
    /// Remove exact dependencies in balanced incidence equalities.
    pub network_equalities: bool,
    pub equality_dependencies: bool,
    /// Remove short upper inequalities implied by positive combinations of two
    /// others with the same support. Off by default.
    pub redundant_inequalities: bool,
    pub bound_propagation: bool,
    pub redundant_bounds: bool,
    pub parallel_rows: bool,
    pub parallel_columns: bool,
    /// Fix a linear column whose weight can always be shifted onto another
    /// column without violating a row or increasing the objective. Off by
    /// default: the identical-support test costs about 2% of presolve time on
    /// the benchmark corpora.
    pub dominated_columns: bool,
    pub sparsification: bool,
    /// Structural and constant-block cone rules with finite dual recovery.
    /// Partial PSD faces that can destroy dual attainment are retained.
    pub cones: bool,
    /// Recheck linear inequalities using radius caps and constant-head SOCs. Off by default.
    pub soc_redundancy: bool,
    /// Relax safe upper bounds and eliminate dominated covering columns. Off by default.
    pub covering_columns: bool,
}

impl Rules {
    /// Disable all reductions. Use struct update syntax to opt into individual rules.
    pub const fn none() -> Self {
        Self {
            fixed_variables: false,
            empty_columns: false,
            quadratic_elimination: false,
            repeated_paths: false,
            quadratic_residuals: false,
            empty_rows: false,
            dual_fixing: false,
            dual_propagation: false,
            singleton_rows: false,
            singleton_columns: false,
            doubleton_equalities: false,
            short_equalities: false,
            implied_free_equalities: false,
            bound_shift: false,
            lp_folding: false,
            convex_dominance: false,
            network_equalities: false,
            equality_dependencies: false,
            redundant_inequalities: false,
            bound_propagation: false,
            redundant_bounds: false,
            parallel_rows: false,
            parallel_columns: false,
            dominated_columns: false,
            sparsification: false,
            cones: false,
            soc_redundancy: false,
            covering_columns: false,
        }
    }
}

impl Default for Rules {
    fn default() -> Self {
        Self {
            fixed_variables: true,
            empty_columns: true,
            quadratic_elimination: true,
            empty_rows: true,
            dual_fixing: true,
            singleton_rows: true,
            singleton_columns: true,
            doubleton_equalities: true,
            short_equalities: true,
            implied_free_equalities: true,
            lp_folding: true,
            convex_dominance: true,
            network_equalities: true,
            bound_propagation: true,
            redundant_bounds: true,
            parallel_rows: true,
            parallel_columns: true,
            sparsification: true,
            cones: true,
            ..Self::none()
        }
    }
}
