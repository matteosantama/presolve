// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Reduction rules and their shared measure of progress.

mod bound_shift;
mod bounds;
mod cones;
mod convex_dominance;
mod dependencies;
pub(crate) mod dominated_columns;
mod doubleton_chains;
mod dual_fixing;
pub(crate) mod dual_propagation;
mod folding;
mod implied_free;
mod network;
mod parallel;
mod pivot;
mod rows;
mod scheduler;
mod sparsification;
mod substitution;
mod variables;

pub(crate) use scheduler::{Run, run};

use crate::{model::Model, settings::Progress};

impl Model {
    fn work_size(&self) -> usize {
        // In a QP, trading fewer A entries for a much denser Hessian need not
        // be progress. Include P when measuring progress between phases and cycles.
        self.a.nnz() + self.objective.p.nnz()
    }
}

fn significant_progress(policy: Progress, before: usize, after: usize, changed: bool) -> bool {
    match policy {
        Progress::AnyChange => changed,
        Progress::Nonzeros { minimum_reduction } => {
            let threshold = if minimum_reduction.is_nan() {
                0.05
            } else {
                minimum_reduction.clamp(0.0, 1.0)
            };
            before > 0 && (after as f64) < (1.0 - threshold) * (before as f64)
        }
    }
}
