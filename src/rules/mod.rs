// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Reduction rules and their shared measure of progress.

mod bound_shift;
mod bounds;
mod cones;
mod convex_dominance;
mod covering;
mod dependencies;
pub(crate) mod dominated_columns;
mod doubleton_chains;
mod dual_fixing;
pub(crate) mod dual_propagation;
mod folding;
mod implied_free;
mod inequalities;
mod network;
mod parallel;
mod paths;
mod pivot;
mod residuals;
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
            before > 0 && (after as f64) < (1.0 - minimum_reduction) * (before as f64)
        }
    }
}
