// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! One record per transformation, in application order. Warm starts follow
//! the tape forward. Solutions and certificates follow it backward.

mod columns;
mod cones;
mod epigraphs;
mod rows;
#[cfg(test)]
mod tests;

use crate::{
    matrix::sparse::Entries, model::objective::Gradient, problem::Bounds, result::ReductionKind,
};
pub(crate) use epigraphs::{Radius, ScaledNorm, SharedNorm};
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Recovery {
    Solution,
    /// Native-sign Farkas multipliers: A^T y + z = 0.
    PrimalInfeasibility,
    /// A feasible recession direction with negative objective slope.
    DualInfeasibility,
}

impl Recovery {
    fn primal(self) -> bool {
        self != Self::PrimalInfeasibility
    }
    fn dual(self) -> bool {
        self != Self::DualInfeasibility
    }
    fn offset(self, value: f64) -> f64 {
        if self == Self::Solution { value } else { 0.0 }
    }
    fn bounds(self, bounds: Bounds) -> Bounds {
        if self == Self::Solution {
            bounds
        } else {
            bounds.recession()
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Side {
    Lower,
    Upper,
}

impl Side {
    pub fn used(self, multiplier: f64) -> bool {
        match self {
            Self::Lower => multiplier > 0.0,
            Self::Upper => multiplier < 0.0,
        }
    }
    pub fn value(self, bounds: Bounds) -> f64 {
        match self {
            Self::Lower => bounds.lower,
            Self::Upper => bounds.upper,
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Equation {
    pub row: usize,
    pub entries: Entries,
    pub bounds: Bounds,
}

impl Equation {
    fn coefficient(&self, column: usize) -> f64 {
        let index = self
            .entries
            .binary_search_by_key(&column, |&(j, _)| j)
            .expect("saved row contains the eliminated or tightened column");
        self.entries[index].1
    }
    fn activity(&self, x: &[f64], exclude: Option<usize>) -> f64 {
        self.entries
            .iter()
            .filter(|&&(j, _)| Some(j) != exclude)
            .map(|&(j, a)| a * x[j])
            .sum()
    }
}

/// One equation in a parent-before-child doubleton chain.
#[derive(Clone, Debug)]
pub(crate) struct DoubletonStep {
    pub column: usize,
    pub parent: usize,
    pub row: usize,
    pub pivot: f64,
    pub other: f64,
    pub rhs: f64,
    pub objective: f64,
    pub entries: Entries,
}

/// A free SOC tail variable: its original slack is `sign * x[column]`.
#[derive(Clone, Debug)]
pub(crate) struct SocDirection {
    pub column: usize,
    pub row: usize,
    pub weight: f64,
    pub sign: f64,
}

/// A record of one applied reduction and the data needed to reverse it.
#[derive(Clone, Debug)]
pub(crate) enum Record {
    /// The bound and fixed-column edits are counted separately.
    CoveringColumns {
        caps: Entries,
        transfers: Vec<(usize, usize)>,
    },
    /// An equitable LP quotient. Representatives occupy the first group slot.
    LpFold {
        columns: Vec<Vec<usize>>,
        rows: Vec<Vec<usize>>,
    },
    /// x[column] = new_x[column] + slope*x[other] + offset. The removed
    /// doubleton inequality becomes the retained column's one-sided bound.
    BoundShift {
        column: usize,
        other: usize,
        row: usize,
        pivot: f64,
        slope: f64,
        offset: f64,
    },
    DoubletonChain {
        steps: Vec<DoubletonStep>,
    },
    QuadraticEpigraph {
        column: usize,
        head: usize,
        half: usize,
        // (row, column, sign) of each original slack.
        tail: Vec<(usize, usize, f64)>,
    },
    SharedNorm(Box<SharedNorm>),
    /// Keep one normalized direction and discard orthogonal, unconstrained
    /// directions. The same isometry lifts primal and conic dual coordinates.
    SocAggregated {
        column: usize,
        row: usize,
        members: Vec<SocDirection>,
    },
    /// Evaluate at this point in reverse traversal, before earlier variable
    /// aggregations/substitutions change the meaning of the stored coefficients.
    ConeSlack {
        row: usize,
        rhs: f64,
        entries: Entries,
    },
    /// The head becomes a linear row. Its multiplier determines the tail dual.
    SocConstantTail {
        head: usize,
        tail: Entries,
        norm: f64,
    },
    SocToLinear {
        head: usize,
        tail: usize,
    },
    SocFace {
        head: usize,
        tail: Vec<usize>,
    },
    PsdZeroFace {
        rows: Vec<usize>,
        order: usize,
    },
    /// Replace target rows by a_i - alpha*a_ref, using a bounded activity
    /// variable t = a_ref*x when the reference is not an equality.
    RowCombination {
        reference: usize,
        targets: Entries,
        activity: Option<(usize, Entries)>,
    },
    Fixed {
        column: usize,
        value: f64,
        gradient: Gradient,
        entries: Entries,
    },
    /// Substitution in the objective and every other row is one reversible
    /// transaction. `retained` means the equality became the column's bounds.
    Substituted {
        column: usize,
        equation: Arc<Equation>,
        gradient: Gradient,
        other_rows: Entries,
        retained: bool,
    },
    DependentRow {
        row: usize,
        coefficients: Entries,
    },
    /// A_keep = ratio * A_removed. Transfer any multiplier still on a
    /// redundant parallel row before discarding its warm-start coordinate.
    MergedRow {
        keep: usize,
        removed: usize,
        ratio: f64,
    },
    DeletedRow(usize),
    TightenedBound {
        column: usize,
        equation: Arc<Equation>,
        side: Side,
        old: f64,
    },
    TightenedRow {
        row: usize,
        source: usize,
        /// A_row = ratio * A_source.
        ratio: f64,
        side: Side,
    },
    /// A reduction relied on `equation` implying this finite `side` of
    /// `column`, which stays in the model. Reversal moves any multiplier on
    /// that side into the row, so the reduction may treat the side as absent.
    /// A dual transformation only; it is not counted as a reduction. The
    /// saved row may also hold columns fixed between saving it and this
    /// record; their `Fixed` records are reversed later and overwrite the
    /// multipliers this moves onto them.
    ImpliedSide {
        column: usize,
        equation: Arc<Equation>,
        side: Side,
    },
    ParallelColumns {
        keep: usize,
        removed: usize,
        ratio: f64,
        keep_bounds: Bounds,
        removed_bounds: Bounds,
    },
    /// A flat objective permits movement indefinitely in one direction.
    /// Save the removed rows to recover a finite feasible value afterwards.
    Unlocked {
        column: usize,
        bounds: Bounds,
        rows: Vec<Equation>,
    },
    /// A free column absent from every row was minimized out of a convex
    /// quadratic objective: `x = offset + Σ slope_k x_k` is its stationarity
    /// condition, so its reduced cost is zero and nothing else changes.
    Eliminated {
        column: usize,
        offset: f64,
        slopes: Entries,
    },
}
impl Record {
    /// The reduction this record counts as, if it is one.
    pub(crate) fn kind(&self) -> Option<ReductionKind> {
        Some(match self {
            Self::LpFold { .. } => ReductionKind::LpFold,
            Self::BoundShift { .. } => ReductionKind::BoundShift,
            Self::DoubletonChain { .. } => ReductionKind::DoubletonChain,
            Self::SocAggregated { .. } => ReductionKind::SocAggregated,
            Self::QuadraticEpigraph { .. } => ReductionKind::QuadraticEpigraph,
            Self::SharedNorm(_) => ReductionKind::SharedNorm,
            Self::ConeSlack { .. } => ReductionKind::ConeSlack,
            Self::SocToLinear { .. } | Self::SocConstantTail { .. } => ReductionKind::SocToLinear,
            Self::SocFace { .. } => ReductionKind::SocFace,
            Self::PsdZeroFace { .. } => ReductionKind::PsdZeroFace,
            Self::RowCombination { .. } => ReductionKind::RowCombination,
            Self::Fixed { .. } => ReductionKind::Fixed,
            Self::Substituted { .. } => ReductionKind::Substituted,
            Self::DependentRow { .. } => ReductionKind::DependentRow,
            Self::MergedRow { .. } => ReductionKind::MergedRow,
            Self::DeletedRow(_) => ReductionKind::DeletedRow,
            Self::TightenedBound { .. } => ReductionKind::TightenedBound,
            Self::TightenedRow { .. } => ReductionKind::TightenedRow,
            Self::ParallelColumns { .. } => ReductionKind::ParallelColumns,
            Self::Unlocked { .. } => ReductionKind::Unlocked,
            Self::Eliminated { .. } => ReductionKind::Eliminated,
            Self::ImpliedSide { .. } | Self::CoveringColumns { .. } => return None,
        })
    }
}

/// Infeasibility proof or recession ray in stable working coordinates.
#[derive(Debug)]
pub(crate) struct Certificate {
    pub mode: Recovery,
    pub point: Point,
}

#[derive(Clone, Debug)]
pub(crate) struct Point {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub z: Vec<f64>,
}

impl Point {
    pub fn zeros(columns: usize, rows: usize) -> Self {
        Self {
            x: vec![0.0; columns],
            y: vec![0.0; rows],
            z: vec![0.0; columns],
        }
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct RecoveryTape {
    pub(crate) records: Vec<Record>,
}

impl RecoveryTape {
    /// Transform independent warm-start slacks alongside the primal and dual
    /// coordinates. An empty slice skips slack work when every survivor is direct.
    pub fn reduce_point(&self, point: &mut Point, slacks: &mut [f64]) {
        for record in &self.records {
            Replay {
                direction: Direction::Reduce,
                point,
                slacks,
            }
            .apply(record);
        }
    }

    pub fn recover(&self, point: &mut Point, mode: Recovery) {
        self.recover_with_slacks(point, mode, &mut []);
    }

    pub fn recover_with_slacks(&self, point: &mut Point, mode: Recovery, slacks: &mut [f64]) {
        for record in self.records.iter().rev() {
            Replay {
                direction: Direction::Recover(mode),
                point,
                slacks,
            }
            .apply(record);
        }
    }
}

#[derive(Clone, Copy)]
enum Direction {
    Reduce,
    Recover(Recovery),
}

impl Direction {
    fn maps_dual(self) -> bool {
        match self {
            Self::Reduce => true,
            Self::Recover(mode) => mode.dual(),
        }
    }
}

/// Stable working coordinates. A row or column can change meaning at each
/// record, so replay all coordinates together before advancing the tape.
struct Replay<'a> {
    direction: Direction,
    point: &'a mut Point,
    slacks: &'a mut [f64],
}

impl Replay<'_> {
    // Inline dispatch and the larger mappings so each loop can eliminate
    // the other direction's code, including the branch on every record.
    #[inline(always)]
    fn apply(self, record: &Record) {
        match *record {
            Record::CoveringColumns {
                ref caps,
                ref transfers,
            } => self.covering_columns(caps, transfers),
            Record::LpFold {
                ref columns,
                ref rows,
            } => self.lp_fold(columns, rows),
            Record::BoundShift {
                column,
                other,
                row,
                pivot,
                slope,
                offset,
            } => self.bound_shift(column, other, row, pivot, slope, offset),
            Record::DoubletonChain { ref steps } => self.doubleton_chain(steps),
            Record::QuadraticEpigraph {
                column,
                head,
                half,
                ref tail,
            } => self.quadratic_epigraph(column, head, half, tail),
            Record::SharedNorm(ref group) => self.shared_norm(group),
            Record::SocAggregated {
                column,
                row,
                ref members,
            } => self.soc_aggregated(column, row, members),
            Record::ConeSlack {
                row,
                rhs,
                ref entries,
            } => self.cone_slack(row, rhs, entries),
            Record::SocConstantTail {
                head,
                ref tail,
                norm,
            } => self.soc_constant_tail(head, tail, norm),
            Record::SocToLinear { head, tail } => self.soc_to_linear(head, tail),
            Record::SocFace { head, ref tail } => self.soc_face(head, tail),
            Record::PsdZeroFace { ref rows, order } => self.psd_zero_face(rows, order),
            Record::RowCombination {
                reference,
                ref targets,
                ref activity,
            } => self.row_combination(reference, targets, activity.as_ref()),
            Record::Fixed {
                column,
                value,
                ref gradient,
                ref entries,
            } => self.fixed(column, value, gradient, entries),
            Record::Substituted {
                column,
                ref equation,
                ref gradient,
                ref other_rows,
                retained,
            } => self.substituted(column, equation, gradient, other_rows, retained),
            Record::DependentRow {
                row,
                ref coefficients,
            } => self.dependent_row(row, coefficients),
            Record::MergedRow {
                keep,
                removed,
                ratio,
            } => self.merged_row(keep, removed, ratio),
            Record::DeletedRow(row) => self.deleted_row(row),
            Record::TightenedBound {
                column,
                ref equation,
                side,
                old,
            } => self.tightened_bound(column, equation, side, old),
            Record::TightenedRow {
                row,
                source,
                ratio,
                side,
            } => self.tightened_row(row, source, ratio, side),
            Record::ImpliedSide {
                column,
                ref equation,
                side,
            } => self.implied_side(column, equation, side),
            Record::ParallelColumns {
                keep,
                removed,
                ratio,
                keep_bounds,
                removed_bounds,
            } => self.parallel_columns(keep, removed, ratio, keep_bounds, removed_bounds),
            Record::Unlocked {
                column,
                bounds,
                ref rows,
            } => self.unlocked(column, bounds, rows),
            Record::Eliminated {
                column,
                offset,
                ref slopes,
            } => self.eliminated(column, offset, slopes),
        }
    }
}
