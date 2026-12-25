# presolve

Sparse presolve and postsolve for convex quadratic and conic optimization in Rust.
The library simplifies a problem before it reaches a solver, then maps solutions
and certificates back to the original variables and constraints.

The default settings enable structural LP reductions and a final parallel-row
scan. Standard substitutions limit fill and reject net growth in Hessian
nonzeros by default. Squared-norm epigraph elimination can add diagonal
entries to the Hessian. Equality dependency checks, dual propagation, and
dominated columns can be enabled independently.

## Installation

```sh
cargo add presolve
```

Requires Rust 1.89 or newer. See the [API documentation](https://docs.rs/presolve)
for usage and examples.

## Problem model and terminology

The native problem is

```text
minimize    ½ xᵀ P x + cᵀ x + c₀
subject to  lᵣ ≤ A x ≤ uᵣ
            lₓ ≤ x   ≤ uₓ
            G x + s = h,  s ∈ K
```

`P` is positive semidefinite; omitting it gives a linear objective. Linear and
conic rows share the `Problem.a` sparse matrix and are distinguished by
`Constraint::Linear` and `Constraint::Cone`. The notation `A` and `G` above separates
these two row domains for readability.

- A **singleton** row or column has one nonzero; a **doubleton** has two.
- A **free** variable has neither a finite lower bound nor a finite upper bound.
- A row's **activity interval** is the minimum and maximum of its linear
  expression over the current variable bounds.
- A direction is **locked** when moving a variable in that direction can violate
  a constraint. An incident conic row conservatively locks both directions.
- **Fill** means newly introduced nonzero coefficients during a transformation.

Supply only the upper triangle of `P`. Empty `variable_bounds` means all
variables are free. Call `problem.validate()?` to check dimensions, CSC
structure, finite data, bounds, and cone blocks before presolve or conic
export. Both operations skip this scan. Each cone block must occupy consecutive
rows, but blocks may appear in any order. The caller remains responsible for
convexity and the geometry of opaque cones. See
[problem data](src/problem/mod.rs) and [cone conventions](src/problem/cone.rs).

## Rule catalog

The switch names below are fields of [`settings::Rules`](src/settings/rules.rs).
An enabled rule still checks its structural, numerical, and work limits before
applying. Several rules can perform the same underlying operation: for example,
turning off `fixed_variables` does not prevent `empty_columns` or `dual_fixing`
from fixing a variable themselves.

| Category | Rule switch | Main effect |
| --- | --- | --- |
| Local cleanup | `fixed_variables` | Substitute a variable whose bounds agree. |
| Local cleanup | `empty_columns` | Optimize and remove an independent variable. |
| Local cleanup | `quadratic_elimination` | Minimize a free, row-less variable with curvature out of the objective. |
| Local cleanup | `empty_rows` | Delete a satisfied constant linear row or detect infeasibility. |
| Local cleanup | `singleton_rows` | Convert a one-variable linear row to variable bounds. |
| Bounds and optimality | `bound_propagation` | Derive bounds, remove redundant row sides, and detect contradictions. |
| Bounds and optimality | `redundant_bounds` | Remove variable-bound sides implied by retained rows. |
| Bounds and optimality | `dual_fixing` | Use objective derivatives and unlocked directions to eliminate variables. |
| Bounds and optimality | `dual_propagation` | Prove strict multiplier signs from the dual constraints, then make rows tight and bounds active. |
| Substitution | `singleton_columns` | Eliminate a variable occurring in one linear row. |
| Substitution | `doubleton_equalities` | Eliminate one variable from a two-variable equality. |
| Substitution | `implied_free_equalities` | Prove pivot bounds implied by an equality before eliminating the variable. |
| Substitution | `short_equalities` | Substitute from equalities under configurable candidate and fill limits. |
| Substitution | [`repeated_paths`](src/rules/paths.rs) | Collapse repeated x ≤ tᵢ ≤ y paths with free, unpriced intermediate variables. Requires `parallel_rows`. |
| Substitution | [`quadratic_residuals`](src/rules/residuals.rs) | Substitute t = ax + by into an isolated square, permitting local Hessian growth within the fill cap. |
| Redundancy | `convex_dominance` | Remove nonnegative linear columns dominated by convex combinations. |
| Redundancy | `network_equalities` | Remove exact dependencies in balanced incidence equalities. |
| Redundancy | `equality_dependencies` | Remove exact linear combinations of equalities using a bounded scratch basis. |
| Redundancy | [`redundant_inequalities`](src/rules/inequalities.rs) | Remove short inequalities implied by two other rows. Off by default. |
| Parallel structure | `lp_folding` | Compress an LP using verified equitable partitions. |
| Parallel structure | `parallel_rows` | Merge proportional linear constraints. |
| Parallel structure | `parallel_columns` | Aggregate interchangeable variables or exploit objective dominance. |
| Parallel structure | `dominated_columns` | Fix a linear column whose weight can always shift onto another column. |
| Parallel structure | [`covering_columns`](src/rules/covering.rs) | Open safely restorable LP bounds and transfer dominated covering variables. Off by default. |
| Matrix sparsity | `sparsification` | Cancel shared coefficients between linear rows. |
| Cone geometry | `cones` | Simplify constant blocks and recognized structural cone patterns. |
| Cone geometry | [`soc_redundancy`](src/rules/cones/redundancy.rs) | Remove inequalities implied by radius caps or constant-head SOCs. Off by default. |

### Local cleanup

**Fixed variables — `fixed_variables`.** When a variable has exactly equal,
finite bounds, substitute that value into every incident linear or conic row and
into the objective, then remove the column. Quadratic cross terms update the
remaining linear objective, and constant terms update `c₀`. For example, fixing
`x = 2` changes `3x + y ≤ 10` to `y ≤ 4`. Fixing introduces no new coefficients;
nonfinite transformed values cause the operation to be skipped.
Source: [variables.rs](src/rules/variables.rs),
[shared transformations](src/model/mod.rs).

**Empty columns — `empty_columns`.** A variable absent from all linear and conic
rows can be optimized separately if it has no off-diagonal Hessian couplings.
For its scalar objective `½ p x² + c x`, the rule chooses `-c/p` clipped to the
bounds when `p > 0`. With `p = 0`, it chooses the lower bound for `c > 0`, the
upper bound for `c < 0`, or zero clipped to the bounds for `c = 0`. A finite
choice is substituted and removed. A linear objective with an infinite improving
side produces a recession ray. Variables coupled through `P` are retained
unless the next rule applies.
Source: [variables.rs](src/rules/variables.rs).

**Quadratic elimination — `quadratic_elimination`.** A free variable absent
from all rows but coupled through `P` with `pⱼⱼ > 0` has the closed-form
minimizer `xⱼ = -(cⱼ + Σₖ pⱼₖ xₖ)/pⱼⱼ`. Substituting this affine expression is
the Schur complement `P′ = P₋ⱼ - pⱼpⱼᵀ/pⱼⱼ`, `c′ = c₋ⱼ - cⱼpⱼ/pⱼⱼ`, and
`c₀′ = c₀ - cⱼ²/(2pⱼⱼ)`, applied through the same objective update as the
equality substitutions and subject to `substitution.max_fill`. This rule always
forbids net Hessian growth because a chain of such eliminations is a dense
factorization. For example, minimizing `½(x² + 2xy + 3y²) + x` over
free `x` gives `x = -(1 + y)` and the reduced objective `y² - y - ½`. Postsolve
evaluates the expression and sets the reduced cost to zero; the eliminated
column's stationarity holds by construction. A bounded coupled variable is
retained, since its clipped minimizer is not affine. The rule visits only the
columns the empty-column queue already delivers.
Source: [variables.rs](src/rules/variables.rs), [model.rs](src/model/mod.rs).

**Empty rows — `empty_rows`.** A linear row with no coefficients reduces to
`l ≤ 0 ≤ u`. The rule deletes it if satisfied within the feasibility tolerance,
or produces an infeasibility certificate if a side excludes zero by more than
that tolerance. Conic constant rows are handled as blocks by `cones`.
Source: [rows.rs](src/rules/rows.rs).

**Singleton rows — `singleton_rows`.** Convert `l ≤ a x ≤ u` into bounds on `x`,
reversing the sides when `a < 0`, and intersect them with the existing bounds.
For example, `2 ≤ -2x ≤ 6` gives `-3 ≤ x ≤ -1`. Delete the row only after the
variable bounds fully represent its restriction. Contradictions beyond tolerance
produce a certificate; overflow or a small inconsistent interval can leave the
row in place. An equality can expose a fixed variable for the next cleanup pass.
Source: [rows.rs](src/rules/rows.rs).

### Bounds and optimality

**Bound propagation — `bound_propagation`.** For each changed linear row with
at least two nonzeros, compute its activity interval from the variable bounds.
The rule performs three related reductions:

1. Detect infeasibility if the attainable activity lies beyond a row side by more
   than the feasibility margin. Recompute an apparent cached contradiction from
   the current row and bounds before issuing a certificate.
2. Remove a row side already guaranteed by the activity interval. Delete the
   entire row when both sides are redundant. Redundancy requires actual
   containment, without a tolerance-based relaxation.
3. Isolate each variable using the other terms' activity interval. For example,
   `x + y ≤ 5` and `y ≥ 2` imply `x ≤ 3`.

For a positive coefficient `aⱼ` and residual activity `[r_min, r_max]`, the implied
bounds are `(l - r_max)/aⱼ ≤ xⱼ ≤ (u - r_min)/aⱼ`; negative coefficients reverse
the bound directions. Unbounded residuals may prevent an implication. The rule
skips very large or insignificant changes as described under numerical controls.
Source: [bounds.rs](src/rules/bounds.rs).

**Redundant variable bounds — `redundant_bounds`.** After the main phases, remove
a finite bound side if a retained linear row and the other variables' current
bounds imply a restriction at least as strong. For example, `x + y ≤ 5` and
`y ≥ 2` make an explicit `x ≤ 4` unnecessary. Implications are recomputed as
bounds disappear to avoid circular proofs. The pass also drops exact duplicates
of bounds enforced by a single-variable cone head (the first coordinate of an
SOC or either of the first two coordinates of a rotated SOC). This final pass
lets explicit bounds help earlier rules before removing them from the solve.
It is skipped when the main run reports a time limit.
Source: [bounds.rs](src/rules/bounds.rs).

**Dual fixing — `dual_fixing`.** Use objective derivatives to prove that an
optimum can be chosen at a variable bound when constraints do not block movement
toward it. This switch controls two passes:

- **Simple dual fixing:** for an uncoupled objective term, fix to a finite lower
  bound if decreasing the variable is unlocked and the derivative there is
  nonnegative. Apply the symmetric test at an upper bound. A nonzero linear cost
  with an infinite improving side gives a recession ray. For a flat objective,
  choose a finite unlocked bound; if that side is infinite, remove the variable
  and its incident rows, saving them so postsolve can choose a finite feasible
  value later.
- **Coupled quadratic dual fixing:** bound the derivative using the other
  variables' bounds. A resolved positive derivative at an unlocked lower bound,
  or negative derivative at an unlocked upper bound, permits fixing. This pass
  requires a positive diagonal and a Hessian row with 2–33 nonzeros. It rejects
  nonfinite derivative bounds and signs unresolved by its roundoff margin.

For example, minimizing `x` with `x ≥ 0` and only upper-sided constraints having
positive coefficients of `x` permits fixing `x = 0`.
Source: [dual_fixing.rs](src/rules/dual_fixing.rs).

**Dual propagation — `dual_propagation`.** Locks only use the structure of a
column. This rule also uses magnitudes: it propagates the dual constraints
`Σᵢ aᵢⱼ yᵢ + zⱼ = cⱼ` over the multiplier signs the row sides allow, exactly as
bound propagation treats the primal rows. A column absent from `P` and from
every conic row contributes one dual row: `Σᵢ aᵢⱼ yᵢ = cⱼ` for a free
variable, `≤ cⱼ` with only a lower bound, and `≥ cⱼ` with only an upper bound.
The pass runs once, after redundant variable bounds have been removed, so an
implied-free column already supplies a dual equality. Propagation runs in
rounds under `dual_propagation.work_limit` and records, for every multiplier
bound it derives, which dual row produced it.

A multiplier proved strictly signed, or a reduced cost proved strictly
signed, is only a candidate. Each derived bound is a conic combination of dual
rows, and that combination is a primal direction `d` supported on linear
columns: the rule accumulates it from the proof records and verifies it on the
current model, exactly in floating point. `d` must move every variable away
from its finite bounds, keep every row activity on its allowed side with an
exact zero on equalities and ranged rows, and satisfy `cᵀd ≤ 0`. A direction
that also drives a variable onto its bound lets any feasible point slide there
without leaving the feasible set or increasing the objective, so the variable
is fixed; one that drives a row activity onto a side restricts the row to that
side. Both are the same shift argument dual fixing and dominated columns use,
so no optimal solution has to exist: feasibility, the infimum, and
unboundedness are all preserved, and recovered multipliers keep the original
signs without a postsolve record. A verified direction that reaches nothing is
an improving recession direction and is returned as an unboundedness
certificate. A conclusion whose direction fails the exact test is skipped.

For example, with a free `x` costing `-1` in the single row `x - y ≤ 0`, the
dual equality `y₀ = -1` proposes making the row tight; its direction is the
unit step along `x`, which increases the row activity and lowers the objective,
so the row becomes an equality. Dual propagation is off by default.
In the Netlib and Maros–Mészáros comparison it removed
1481 variables and 474 rows (MAROS-R7 860 columns, 80BAU3B 377 columns and 300
rows) but its single pass added about 6% to the corpus presolve time, mostly
on problems where it proves nothing.
Source: [dual_propagation.rs](src/rules/dual_propagation.rs).

### Substitution

All substitution rules solve an equality for a pivot variable, replace that
variable in other rows and the objective, and record how to recover it. For
`x = Tz + d`, the quadratic update is

```text
P′  = Tᵀ P T
c′  = Tᵀ(c + P d)
c₀′ = c₀ + cᵀd + ½ dᵀP d
```

Bounds on an eliminated variable that are not proved implied become a linear
row on the remaining variables. Thus a substitution may remove a column while
retaining a transformed row. These rules reject nonfinite arithmetic and limit
fill according to `substitution.max_fill`. Setting that limit to `usize::MAX`
removes the cap. For standard substitutions, net Hessian growth requires
`substitution.allow_hessian_growth`. The optional `quadratic_residuals` rule
allows growth within its own fill limit of `min(substitution.max_fill, 4)`.
See the [substitution rules](src/rules/substitution.rs),
[constraint updates](src/model/substitution.rs), and [objective updates](src/model/objective.rs).

**Singleton columns — `singleton_columns`.** Consider a variable appearing in
exactly one row of the shared constraint matrix, where that row is linear and
has at least two nonzeros.

- In an equality, substitute the variable after discarding bounds implied by
  the equality and the other variables' bounds. If both bound sides remain,
  defer to doubleton or generalized equality substitution. A variable appearing in `P` is also deferred if
  its coefficient is smaller in magnitude than another coefficient in the row.
- In an inequality or ranged row, the variable must be absent from `P`. Its
  linear cost selects a preferred finite row side: lower when `cⱼ/aⱼ > 0`,
  upper when `cⱼ/aⱼ < 0`. A zero cost selects an available finite side.
  Substitute on that side only when the implied-bound checks establish that it
  is reachable without a blocking variable bound.

For example, a free singleton `x` in `2x + y = 6` can be replaced by `3 - y/2`.
A curved objective generally cannot justify making an inequality tight, because
its optimum may be in the interior.

**Doubleton equalities — `doubleton_equalities`.** An equality
`a x + b y = r` allows replacing one variable by an affine function of the other.
Any retained bounds become a singleton row and may then become bounds on the
survivor. With quadratic involvement, prefer the larger-magnitude pivot to avoid
amplifying curvature. Otherwise prefer a singleton column, an integral
substitution ratio, then the shorter column. The chosen ratio magnitude must
lie in `[1e-7, 1e7]`. For a purely linear pair, the other pivot is tried if the
preferred substitution fails its fill or arithmetic checks.

By default, `substitution.allow_unit_doubleton_fill` exempts a doubleton
from the gross fill cap when both columns are linear and `|a| = |b|`.
Each new survivor entry replaces a deleted pivot entry, and deleting the equality
removes two entries (at least one if its row is retained for bounds). Thus total
constraint nonzeros strictly decrease, `P` is unchanged, and the substitution
slope is `±1`. The same certificate applies to eligible batched chains. Arithmetic,
cancellation, and time guards remain; this certificate does not bound affine
offsets or guarantee a faster solve. Set the flag to `false` to enforce the gross
fill cap for these substitutions too.

**Short equalities — `short_equalities`.** By default, consider rows with 3–8
nonzeros and a free pivot absent from `P`, appearing in 2–8 constraint rows.
The pivot must have maximum coefficient magnitude in the equality. Prefer free
variables, then shorter columns. Default substitutions remove both the variable
and equality, leave `P` unchanged, and cap fill by the removed entries.

`settings.equalities` can widen the row and column limits, admit bounded and
quadratic pivots, and change the work allowance. `equalities.preserve_nonzeros`
limits the combined nonzeros in the constraint matrix and Hessian.
`substitution.allow_hessian_growth` controls growth in the Hessian alone.
Necessary bounds on a bounded pivot become a ranged row. Bounds proved
implied are omitted. `relative_pivot` defaults to `1.0` (maximum magnitude).
Lower values permit amplification and should be tested on the intended models.
`max_pivot_attempts` defaults to `1`. Raising it lets the rule try other
eligible pivots after a rejected substitution.
`cost_aware` ranks candidates using estimated constraint and Hessian work.
It defaults to `false`: measured speed and Hessian-size improvements came with
mixed dimensional results. Work budgets include quadratic update visits under
either ordering. Finite-arithmetic and cancellation checks remain in effect.
`result.stats.equalities` reports candidate decisions and rejection reasons.
The historical rule name is retained even for long equalities.

**Convex dominance — `convex_dominance`.** Enabled by default. After the other
phases, group linear columns with identical support and bounds `[0, +∞]`.
A group is eligible only when its coefficients match exactly in every row
except one. A lower convex hull in that coefficient and objective cost finds
columns replaceable by a mixture of surviving columns, preserving every row
activity without increasing the objective. Columns participating in quadratic
terms or conic rows are excluded. Cost comparisons use outward-rounded
intervals; uncertain comparisons retain the column. The rule adds no fill,
rewrites no retained coefficients, and uses fixed-variable recovery records.

Convex-dominance removals are planned before changing the model. Set
`settings.convex_dominance.minimum_reduction` to the required fractional
reduction in the current `A + P` nonzeros. The default is `0.05` (more than 5%).
Set it to `0.0` to accept any nonempty batch. This setting is independent
of `Settings::progress`. Values are clamped to `[0, 1]`, and NaN uses `0.05`.
The gate is a structural work-saving heuristic, not a guarantee of fewer solver
iterations. Expiration during planning discards the plan; an accepted batch
completes as one soft-budget transaction.

**Network equalities — `network_equalities`.** Enabled by default. After the other
phases, find components of nonempty zero-right-hand-side equalities in which
each participating column appears in exactly two rows with opposite coefficients.
The homogeneous search runs first. A second search includes nonzero equality
right-hand sides only when both positive and negative values are present, a
necessary condition for their sum to be zero. Every addition in the component's
RHS sum must be exact and finite, and the final sum must be zero; uncertain or
unbalanced components remain. A qualifying component's longest row is removed;
ties prefer the lowest row index. This introduces no matrix fill and applies to
both LPs and QPs. Coefficients are compared exactly, not within a tolerance.
Inequalities are outside this search. The recovery tape preserves the dependency
for dual warm starts and postsolve. Consequence rules retain their own switches and limits.

**Equality dependencies — `equality_dependencies`.** After the ordinary phases,
construct a bounded scratch basis of equality rows. Delete a row only after
exact arithmetic establishes that both its coefficients and right-hand side
are a linear combination of surviving equalities. No variables or Hessian
entries change in this pass. An inconsistent exact relation can produce a
Farkas certificate. Postsolve transfers deleted-row multipliers for warm starts.

Products and differences must pass exactness checks; very small products whose
rounding residual could underflow are rejected. This is a conservative subset
of numerical rank detection and can miss dependent decimal-valued rows.
`dependencies.max_row_length` (128), `max_basis_rows` (64), and `work_limit`
(default four times A nonzeros) bound scratch work and memory. The pass runs
once and drains consequences through the existing cleanup rules. Enable it
with `settings.rules.equality_dependencies = true`.

**Redundant inequalities — `redundant_inequalities`.** For example, four times
`t + s ≤ 0` plus `t − s ≤ 22` implies `5t + 3s ≤ 22`. The pass checks upper
inequalities on the same two to four variables. It searches the least frequent
column and skips it if it occurs in more than 24 rows. A row is removed only
when exact integer arithmetic proves that a positive combination matches all
coefficients and gives an equal or tighter bound. Dual warm starts transfer
the multiplier to the two supporting rows. Postsolve assigns it zero.

### Parallel structure

**LP folding — `lp_folding`.** Before asymmetric pivot choices, refine row and
column classes until both partitions are equitable, then construct the quotient
and record primal/dual recovery. This default-enabled rule excludes quadratic and conic
models. Singleton classes need no signatures or sorting. An unchanged column
partition proves stability immediately after row refinement; from the second
round onward, an unchanged row partition also proves stability because columns
were already refined against it. The rule never applies an unfinished partition.
Singleton rows incident only to singleton column classes remain untouched in the
quotient. These shortcuts retain the configured work allowance and round cap;
completing more folds can still trade downstream solve time between problems.
Source: [folding.rs](src/rules/folding.rs).

**Parallel rows — `parallel_rows`.** Identify linear rows with matching support
and proportional coefficients, scale their bounds into the same coordinates,
intersect the intervals, and remove the duplicate row. For example,
`x + y ≤ 4` and `2x + 2y ≤ 6` reduce to `x + y ≤ 3`. Negative ratios reverse the
sides. Hashes and `numerics.parallel` screen candidates. Merging requires exact
proportionality and exactly representable scaled bounds. A contradiction
certificate also requires a representable ratio and a gap beyond the feasibility
margin.
Source: [parallel.rs](src/rules/parallel.rs).

**Parallel columns — `parallel_columns`.** Suppose the shared constraint columns
satisfy `M[:, k] = r M[:, j]`, where `M` includes both linear and conic rows.
The rule requires exact proportionality and the exact curvature relation
`P[:, k] = r P[:, j]`. It then considers:

- **Aggregation:** if `cₖ = r cⱼ`, constraints and objective depend only on
  `v = xⱼ + r xₖ`. Replace the pair with `v`, whose bounds are the interval sum
  of the original bounds with sign-aware scaling. For instance, two identical
  columns with bounds `[0, 2]` and `[1, 3]` aggregate to bounds `[1, 5]`.
- **Objective dominance:** if the costs differ, movement along
  `(Δxⱼ, Δxₖ) = (-r d, d)` leaves constraints and curvature unchanged while
  changing the linear objective. If one variable can move indefinitely in the
  improving direction, fix the other at its limiting bound. If both can move
  indefinitely, produce an improving recession ray.

Approximate column relations are insufficient for either reduction, even when
they pass the initial candidate comparison. Postsolve splits an aggregate value
back into variables satisfying their original bounds.
Source: [parallel.rs](src/rules/parallel.rs).

**Dominated columns — `dominated_columns`.** Column `j` dominates column `k`
when `cⱼ ≤ cₖ` and every row allows moving weight from `k` to `j`: the
difference `aᵢⱼ - aᵢₖ` is zero in an equality or ranged row, nonpositive in an
upper-sided row, and nonnegative in a lower-sided row. Both columns must be
absent from `P` and from conic rows. Moving along `(Δxⱼ, Δxₖ) = (δ, -δ)` then
keeps every row feasible without increasing the objective, so a feasible point
can slide until one variable meets a bound. If `xⱼ` has no upper bound, or
rows already imply it, `xₖ` is fixed at its finite lower bound; symmetrically
`xⱼ` is fixed at its upper bound when `xₖ` is free below. Two infinite sides
with different costs give a recession ray. For example, with `x + y ≥ 1`,
`x, y ≥ 0`, and costs `1` and `2`, `x` dominates `y` and `y` is fixed at zero.
The fixed variable's recovered reduced cost inherits the sign of the
dominating column's, so no dual transformation is recorded.

The search tests columns with identical constraint support, which the
parallel-column scan already groups: each member of a support run is compared
with up to 32 followers under `dominated_columns.work_limit`.
`dominated_columns.general_search` additionally examines, for each column, the
columns of its shortest row of at most 256 entries, which finds pairs with
nested or overlapping supports at a cost proportional to the visits.

The rule is off by default. In the Netlib and Maros–Mészáros comparison the
identical-support test removed 1638 variables (STANDATA, STANDGUB and QSTANDAT lose 324
each, WOODW 242) but added about 2% to the corpus presolve time.
Source: [dominated_columns.rs](src/rules/dominated_columns.rs).

**Covering columns — `covering_columns`.** For nonnegative LP variables with
nonnegative cost, remove an upper bound when clipping back to it preserves
feasibility. Each affected covering constraint must be satisfied by that
variable alone at its cap. Transfer a variable to a retained, no-more-expensive
column only after checking all constraints, including budget rows. Keep all
bounds if no column can be eliminated. Recovery clips the surviving values
to their original caps.

### Matrix sparsity

**Row sparsification — `sparsification`.** Search for substantial coefficient
cancellation between linear rows, using reference rows with at least 10 nonzeros.
For an equality `aᵀx = b`, replace a target expression by
`a_targetᵀx - α aᵀx` and shift its bounds by `-αb`.

For a reference inequality or ranged row `l ≤ aᵀx ≤ u`, introduce an activity
variable `t` with bounds `[l, u]` and the equality `aᵀx - t = 0`. Target rows can
then use `(a_target - αa)ᵀx + αt`, preserving their original bounds. This may add
a variable while reducing the total coefficient count in a conic export.

The rule requires each rewritten target to be shorter and a positive total
saving after accounting for the activity variable and finite bound sides. It
limits search work, coefficient growth, and scaling; rejects overflow and tiny
nonzero cancellation residuals; and does not change `P`. Cleanup runs afterward
to exploit any new singletons or bound implications.
Source: [sparsification.rs](src/rules/sparsification.rs).

### Cone geometry

**SOC redundancy — `soc_redundancy`.** Recheck
weighted sums against the remaining upper bounds. For a ball ‖Dx − r‖ ≤ R
with diagonal D, bound aᵀx by qᵀr + R‖q‖ with q = D⁻ᵀa. If this proves a
soft constraint redundant, fix its positively priced, nonnegative singleton
penalty to zero. Keep the caps and cones used in these proofs.

The following reductions share the **`cones`** switch. A coordinate is
**structurally zero** only when its constraint row is empty and its right-hand
side is exactly zero, so its slack is identically zero. Near-zero values do not
qualify. Sources: [cones.rs](src/rules/cones.rs),
[membership and separation](src/problem/cone.rs).

| Cone or pattern | Implemented reduction |
| --- | --- |
| Constant recognized block | When every row is empty, test `h ∈ K`. Delete a block classified inside; return an infeasibility certificate when a sufficiently separated dual witness is found. An inconclusive classification does not itself remove the block. |
| Zero cone | Convert every coordinate to a linear equality `Gᵢx = hᵢ`. |
| Nonnegative cone | Convert every coordinate to an upper-sided linear row `Gᵢx ≤ hᵢ`. |
| Second-order cone: negative constant head | Detect infeasibility when the constant head is below `-numerics.feasibility`. |
| Second-order cone: zero head | Since `0 ≥ ‖z‖₂` forces every tail coordinate to zero, replace the tail by linear equalities and remove the head. |
| Second-order cone: zero tail coordinates | Remove structurally zero tail coordinates and shrink the cone. |
| Second-order cone with constant tail | If every tail row is empty, replace `(h − aᵀx, z) ∈ Q` with `aᵀx ≤ h − ‖z‖₂`. |
| Second-order cone: dimension 1 or 2 | Convert a lone head to nonnegativity. Convert `(t, z)` with `t ≥ |z|` into the two linear inequalities `t + z ≥ 0` and `t - z ≥ 0`. |
| Rotated second-order cone | Remove structurally zero tail coordinates. If only the two heads remain, replace the cone by their two nonnegativity constraints. |
| Squared norm | For `(½, t, z)` or `(t, ½, z)` with a free unit-cost `t` used only here and signed unit tail variables, replace `t` by `‖z‖²` in the objective. This adds only diagonal entries to `P`. |
| Shared norm | Merge a positive-cost radius, a costless auxiliary radius and constant caps on the same norm. The priced radius must occur only in its cone, and lowering the auxiliary radius must preserve every other constraint. Keep the tightest upper bound. |
| PSD cone: all diagonals structurally zero | PSD then forces every off-diagonal to zero. Replace off-diagonals by linear equalities and remove the diagonal coordinates. |
| PSD cone: independent principal blocks | Split along connected components of structurally nonzero off-diagonal expressions. Keep larger components as smaller PSD cones, turn scalar components into nonnegativity constraints, and remove zero coordinates between components. |
| Exponential and power cones | Apply constant-block membership/separation only; there are no additional structural reductions. |
| Opaque cones | Preserve the caller's geometry, identifier, and coordinates; do not attempt membership tests or cone-specific simplification. |

PSD coordinates use upper-triangular, column-major `svec` storage with
off-diagonals multiplied by `√2`. Partial PSD zero faces are deliberately retained:
removing them can prevent finite dual recovery. The all-zero-diagonal face has a
dedicated finite dual reconstruction. Rotated cones do not have a corresponding
zero-head face reduction in this implementation.

## Scheduling and numerical controls

The [scheduler](src/rules/scheduler.rs) runs rules in the following order. The
thresholds below describe the default configuration. When enabled, LP folding
runs first, after extracting singleton bounds, so later pivot choices have not
yet broken the original symmetry:

1. **Cleanup to stability:** fixed variables, cones, empty columns, simple dual
   fixing, singleton rows, empty rows, and cones again.
2. **Fast exploration:** singleton columns, implied-free equalities when enabled,
   doubleton equalities, and short equalities, with cleanup between groups. Repeat fast phases while each reduces
   `nnz(A) + nnz(G) + nnz(P)` by more than 5%.
3. **Medium exploration:** bound propagation, coupled dual fixing, implied-free
   and short equalities, parallel rows, and parallel columns with the dominated-column
   test when enabled, interleaved with cleanup.
   Propagation permits up to three extra rounds subject to work and time limits.
   Start another fast/medium cycle only if the completed cycle reduced the same
   nonzero measure by more than 5%.
4. **Final passes:** enabled equality dependency checks and row sparsification,
   redundant variable-bound removal, then enabled implied-free substitutions,
   bound shifts, dual propagation, network equalities, and convex dominance.
   Drain consequences when a rule changes the model. The default schedule then
   revisits parallel rows once to catch coincidences exposed by these reductions.
   The row revision cache skips unchanged fruitless scans; successful scans drain
   substitution consequences without repeating the redundant-bound sweep.
   The optional covering-column pass runs next.
   With a linear objective, the [epigraph pass](src/rules/cones/epigraphs.rs)
   merges shared norms and eliminates squared-norm epigraphs.
   Optional SOC redundancy and redundant inequality checks follow.
   Two other optional passes run last. `repeated_paths`
   merges the parallel rows exposed by substitution. `quadratic_residuals`
   can eliminate residual variables exposed by the cone pass.
   Final passes stop when the run reports a time limit.

The progress threshold and bounded searches mean presolve need not exhaust every
possible reduction. For this measure, Hessian off-diagonal entries count twice. `Progress::AnyChange`
continues fast phases and full cycles after any model edit, including bound-only
changes or substitutions that increase nonzeros. Rule-specific limits and the
time budget can still prevent further reductions.

| Setting | Default | Meaning |
| --- | --- | --- |
| `time_limit` | 60 seconds | Per-call soft budget including model construction and export preparation, excluding `Presolver` initialization; an in-progress transaction can finish before the limit is observed. |
| `final_parallel_scan` | `true` | Revisit parallel rows after final reductions if `rules.parallel_rows` is enabled. |
| `substitution.max_fill` | `64` | Maximum new constraint and Hessian coefficients per substitution. Use `usize::MAX` to remove the cap. |
| `substitution.allow_unit_doubleton_fill` | `true` | Exempt linear unit-slope doubletons that strictly reduce total constraint nonzeros from the fill cap. |
| `substitution.allow_hessian_growth` | `false` | Allow standard equality and singleton substitutions to increase Hessian nonzeros within the fill cap. |
| `equalities.relative_pivot` | `1.0` | Minimum coefficient magnitude divided by the row maximum; invalid values use 1.0. |
| `equalities.max_pivot_attempts` | `1` | Maximum alternative transactions per row and pass; 0 disables them. |
| `equalities.cost_aware` | `false` | Prefer estimated A and P work after free-variable status, instead of column length. |
| `equalities.max_row_length` | `8` | Maximum equality row length for the generalized substitution rule. |
| `equalities.min_column_length` / `max_column_length` | `2` / `8` | Candidate pivot column degree range; use `1` / `usize::MAX` to admit all nonempty columns. |
| `equalities.require_free_variable` | `true` | Require a variable with no explicit bounds. |
| `equalities.require_linear_variable` | `true` | Require a pivot absent from the Hessian. |
| `equalities.preserve_nonzeros` | `true` | Cap new coefficients by removed constraint entries, preventing net growth in total constraint and Hessian nonzeros. |
| `equalities.work_limit` | `Default` | Estimated entry visits per pass; default is twice the current constraint nonzeros. |
| `propagation.minimum_relative_gain` | `0.01` | Relative threshold for finite non-fixing bound changes. |
| `propagation.minimum_gain_factor` | `1e4` | Absolute threshold multiplier applied to `numerics.feasibility`. |
| `propagation.additional_rounds` | `3` | Extra propagation rounds after the initial pass; `usize::MAX` removes the cap. |
| `propagation.work_limit` | `Default` | Work allowance across extra rounds; default is `max(constraint nonzeros / 4, 256)`. |
| `dual_propagation.work_limit` | `Default` | Column visits in the dual propagation pass; default is four times the constraint nonzeros. |
| `dominated_columns.general_search` | `false` | Also search from each column's shortest row. |
| `dominated_columns.work_limit` | `Default` | Candidate visits and merge steps per dominated-column scan; default is twice the constraint nonzeros. |
| `bound_shift.max_ratio` | `1e4` | Maximum coefficient ratio in either direction. Values below one or nonfinite values disable bound shifting. |
| `convex_dominance.minimum_reduction` | `0.05` | Minimum fractional nonzero decrease required to apply a convex-dominance batch. |
| `progress` | `Nonzeros { minimum_reduction: 0.05 }` | Fractional nonzero decrease required to continue, or `AnyChange` to continue after any edit. |
| `sparsification.allow_auxiliary_variables` | `true` | Allow inequality references that introduce activity variables; `false` uses equality references only. |
| `sparsification.work_limit` | `Default` | Work allowance per pass; default is `max(8 * (constraint nonzeros + bound entries), 1024)`. |
| `threads` | `1` | Thread count for fingerprinting and sorting: `1` is serial, `0` lets Rayon select automatically. |
| `numerics.feasibility` | `1e-9` | Relative feasibility margin for separation checks; it does not round bounds or cone coordinates to zero. |
| `numerics.parallel` | `1e-12` | Relative coefficient tolerance for parallel candidates; operations requiring exact relations still enforce them. |
| `numerics.huge_bound` | `1e7` | Propagation skips candidate bounds with absolute value at least this large. |

`Presolver::new` normalizes the settings once. `Presolver::settings()` returns
the effective values. Negative or nonfinite tolerances and gain thresholds
use their defaults. For `numerics.huge_bound`, positive infinity removes the cutoff.
Reduction fractions are clamped to `[0, 1]`, with NaN falling back to `0.05`.

For propagation to improve an already finite bound, the gain must exceed
`max(minimum_gain_factor * feasibility, minimum_relative_gain * abs(old_bound))`,
using the propagation settings (defaults `1e4` and `0.01`), except when the new bound exactly
meets the opposite bound. Singleton-row bound extraction does not use this gain
filter or `huge_bound`. Numerical scaling and cancellation safeguards remain
internal constants. Each `WorkLimit` accepts `Default`, `Entries(n)`, or
`Unlimited`. These work budgets are independent of `time_limit`. The time limit
is soft: matrix preparation, an in-progress operation, and result packing may
extend elapsed time beyond it; it is not a memory limit.

Select rule families through `Settings`, for example:

```rust
use presolve::{Settings, settings::Rules};

let settings = Settings {
    rules: Rules {
        fixed_variables: true,
        empty_columns: true,
        empty_rows: true,
        singleton_rows: true,
        ..Rules::none()
    },
    ..Settings::default()
};
```

### Default structural reductions

```rust
use presolve::Settings;
use std::time::Duration;

let settings = Settings {
    time_limit: Duration::from_secs(2),
    ..Settings::default()
};
```

Defaults enable LP folding, implied-free equality substitution, the certified
unit-slope doubleton fill exception, and a final parallel-row scan. Implied-free
substitution uses an equality to prove a pivot's bounds redundant before
eliminating it, avoiding unnecessary retained bound rows. Search budgets,
numerical tolerances, and the progress policy are configurable. Eligibility
comes from matrix structure and transformation invariants, not model names.

Folding avoids work once a refinement half-round proves the partition stable
and skips reconstruction of unchanged singleton classes. The final row scan
runs after reductions that can expose duplicates. These schedules avoid redundant
work; they do not promise a speedup on every problem. Solver-specific integrations
may retain their existing eligibility checks when using these defaults.

Equality substitution also rejects near-cancellation when a nonzero updated
coefficient is smaller than `1e-10` times the larger contributing term. This
prevents roundoff from becoming a later pivot. Exact zeros remain valid; rejected
substitutions leave the model unchanged.

### Optional parallel execution

```rust
use presolve::{InitError, Presolver, Problem, Settings};

fn process(problems: impl IntoIterator<Item = Problem>) -> Result<(), InitError> {
    let presolver = Presolver::new(Settings {
        threads: 4,
        ..Settings::default()
    })?;
    for problem in problems {
        let result = presolver.presolve(problem);
        // Use result.outcome and result.stats here.
    }
    Ok(())
}
```

The first parallel implementation computes row/column fingerprints and sorts
candidate keys concurrently. Proportionality checks, reductions, cleanup, and
postsolve record creation remain serial. Sorting uses original indices to break
ties, preserving serial candidate and reduction order. Runs that stop on the
wall-clock limit can still differ in how much work they complete.

Set `threads` to `1` for serial execution (the default), to a larger number for
that many worker threads, or to `0` for Rayon's automatic selection, which honors
`RAYON_NUM_THREADS`. `Presolver::new` creates a dedicated pool and returns
`InitError` if initialization fails. With `threads: 1`, it creates no pool.
An internal executor selects ordinary serial iterators or work in the owned
Rayon pool. There is no global pool cache, and Rayon's global pool is unaffected.

The presolver retains its settings and pool across calls; `threads()` reports
the effective thread count. Each call has its own working model and recovery
tape, so calls may run concurrently through `&self`, and results can outlive the
presolver. The time budget and elapsed statistic reset for each call and exclude
pool initialization.

Scans currently stay serial below 1,024 row/column slots or 32,768 estimated
nonzeros, or when the resolved thread count is one. These initial thresholds
limit scan overhead; pool initialization still happens in `Presolver::new`, even
for small problems. Enabling the option does not guarantee a speedup. The scan
estimates use constraint nonzeros for rows and constraint plus Hessian nonzeros
for columns.

## Results and postsolve

`presolver.presolve(problem)` consumes a `Problem` and returns an outcome plus
size and execution statistics. `Problem` is a plain struct of CSC matrices,
vectors, and tags; `p` is the upper triangle of the symmetric Hessian on input
and on output. Presolve works on its own copies, packs a reduced problem back
into CSC, and hands an unchanged problem's buffers back untouched. `Presolver::default()` uses the default settings serially;
`Presolver::new(settings)` creates the execution resources once and returns
`InitError` if they cannot be initialized. That error is separate from
optimization outcomes:

| Outcome | Meaning |
| --- | --- |
| `Unchanged` | No rule was applied; returns the input problem. |
| `Reduced` | Returns a smaller or transformed problem and its `Postsolve` map. |
| `Solved` | Presolve eliminated the full problem and returns an original-coordinate solution. Remaining opaque cones prevent this outcome. |
| `Infeasible` | Returns original-coordinate Farkas multipliers proving a contradiction. |
| `Unbounded` | Returns both a feasible point and an objective-decreasing recession ray. |

Finding a recession ray alone does not prove primal unboundedness. The entry
point also checks a cheap feasible-point candidate; if that check fails, it
returns a reduced or unchanged problem for a solver to handle.

`Stats` reports the model size before and after, elapsed time, the number of
fast and medium scheduler phases, and a `Reductions` table counting every
applied transformation by the rule family that applied it (`RuleId`, named
after the `Rules` switches) and by kind (`ReductionKind`, one per recovery
record plus relaxed implied bounds). The table is a pure function of the input
and settings whenever the time limit is not reached, so it is suitable for
regression comparisons.

Applied transformations record recovery data on a tape. Reversing the tape
restores eliminated variables, linear and bound multipliers, conic duals, and
conic slacks. `Postsolve` exposes solution recovery, primal-ray recovery,
infeasibility-certificate recovery, and warm-start reduction. Native dual signs
satisfy `P x + c - Aᵀ y - z + Gᵀ w = 0`: linear and bound multipliers are positive
on lower sides and negative on upper sides. The optional `covering_columns`
rule clips surviving variables to restore the upper bounds it removed.
Recovery does not enforce strict interiority. After removing redundant
constraints, a reduced warm start may no longer be optimal or stationary
and may need refinement by the solver.

Recovery, warm-start reduction, and dual mapping panic on mismatched buffer
lengths. For repeated recovery, create a `Postsolve::workspace()` once and call
`recover_borrowed(point, &mut workspace)`. The returned `RecoveredSolution`
borrows primal and bound-multiplier slices and exposes iterators over linear
duals, conic duals, and conic slacks in their original block order. These use
the same signs as the owned `Solution`, without intermediate result copies.
Release the view before reusing the workspace. `recover_into` and
`recover_solution` remain available for callers that need owned output buffers.

`Problem::into_conic()` expands ranged rows and bounds to `Ax + s = b` form
and returns an additional map for translating conic-form multipliers into
native coordinates before postsolve.
See [results](src/result.rs), [postsolve](src/postsolve/mod.rs), and
[conic export](src/problem/conic.rs).

## Development

Requires Rust 1.89 or newer. Run the library tests and documentation examples with:

```sh
cargo test -p presolve
```

The `benchmark` crate records presolve's reductions on a corpus of LP and QP
instances and compares them between versions; see
[benchmark/README.md](benchmark/README.md).

Licensed under [Apache-2.0](LICENSE). Attribution is recorded in [NOTICE](NOTICE).
