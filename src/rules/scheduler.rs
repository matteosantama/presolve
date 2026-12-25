// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Order reduction rules, repeat phases while they make progress, and
//! apply the local consequences of the final passes.
use super::significant_progress;
use crate::{
    executor::Executor,
    model::{Model, tape::Certificate},
    result::Phases,
    settings::Progress,
};
use std::time::Instant;

pub(crate) struct Run {
    pub phases: Phases,
    pub parallel_comparisons: usize,
    pub certificate: Option<Certificate>,
}

pub(crate) fn run(model: &mut Model, executor: &Executor, deadline: Instant) -> Run {
    let mut scheduler = Scheduler {
        model,
        executor,
        deadline,
        phases: Phases::default(),
        parallel_comparisons: 0,
    };
    let mut certificate = scheduler.run().err();
    if let Some(cert) = &mut certificate {
        // Early certificates still use stable working indices.
        scheduler
            .model
            .postsolve
            .recover(&mut cert.point, cert.mode);
    }
    Run {
        phases: scheduler.phases,
        parallel_comparisons: scheduler.parallel_comparisons,
        certificate,
    }
}

struct Scheduler<'a> {
    model: &'a mut Model,
    executor: &'a Executor,
    deadline: Instant,
    phases: Phases,
    parallel_comparisons: usize,
}

/// Each fast phase and each full cycle have their own progress test.
struct Checkpoint {
    work_size: usize,
    revision: usize,
}

/// How far to follow the consequences of a final pass.
#[derive(PartialEq, Eq)]
enum FollowUp {
    Cleanup,
    Substitutions,
    PropagationAndSubstitutions,
}

impl Scheduler<'_> {
    fn run(&mut self) -> Result<(), Certificate> {
        self.initial_folding()?;
        self.explore()?;
        self.final_passes()
    }

    fn has_time(&self) -> bool {
        Instant::now() < self.deadline
    }

    /// Folding needs the original symmetry before asymmetric pivot choices.
    fn initial_folding(&mut self) -> Result<(), Certificate> {
        if !self.model.settings.rules.lp_folding || !self.has_time() {
            return Ok(());
        }
        let model = &mut self.model;
        // Conic callers can encode variable bounds as singleton rows.
        if model.settings.rules.singleton_rows
            && model.cones.is_empty()
            && model.objective.p.nnz() == 0
        {
            model.singleton_rows()?;
        }
        model.fold_lp(self.deadline);
        Ok(())
    }

    /// Repeat fast phases until progress slows, then run one medium phase.
    /// Only the full cycle counts the initial cleanup toward progress.
    fn explore(&mut self) -> Result<(), Certificate> {
        loop {
            let cycle = self.checkpoint();
            while self.has_time() {
                self.cleanup()?;
                let phase = self.checkpoint();
                self.fast_phase()?;
                if !self.made_progress_since(phase) {
                    break;
                }
            }
            if !self.has_time() {
                return Ok(());
            }
            self.cleanup()?;
            self.medium_phase()?;
            if !self.made_progress_since(cycle) {
                return Ok(());
            }
            if matches!(self.model.settings.progress, Progress::AnyChange) {
                self.model.queues.requeue_equalities();
            }
        }
    }

    fn fast_phase(&mut self) -> Result<(), Certificate> {
        self.phases.fast += 1;
        if self.model.settings.rules.singleton_columns {
            self.model.singleton_columns();
        }
        self.cleanup()?;
        self.substitute_equalities();
        self.cleanup()
    }

    fn medium_phase(&mut self) -> Result<(), Certificate> {
        self.phases.medium += 1;
        let rules = self.model.settings.rules;
        if rules.bound_propagation {
            self.propagate_rounds()?;
        }
        if rules.dual_fixing {
            self.model.coupled_dual_fix();
        }
        self.cleanup()?;
        if rules.implied_free_equalities {
            self.model.implied_free_equalities(self.deadline);
        }
        if rules.short_equalities {
            self.model.short_equalities(self.deadline);
        }
        self.cleanup()?;
        if rules.parallel_rows {
            self.parallel_comparisons += self.model.parallel_rows(self.executor)?;
        }
        if rules.parallel_columns {
            self.parallel_comparisons +=
                self.model.parallel_columns(self.executor, self.deadline)?;
        }
        if rules.dominated_columns && self.model.settings.dominated_columns.general_search {
            self.model.dominated_columns()?;
        }
        self.cleanup()
    }

    fn final_passes(&mut self) -> Result<(), Certificate> {
        use FollowUp::{Cleanup, PropagationAndSubstitutions, Substitutions};

        let rules = self.model.settings.rules;
        if rules.equality_dependencies && self.has_time() {
            let removed = self.model.equality_dependencies(self.deadline)?;
            self.after_pass(removed > 0, PropagationAndSubstitutions)?;
        }
        if rules.sparsification && self.has_time() {
            let changed = self.model.sparsify_rows(self.deadline);
            self.after_pass(changed > 0, PropagationAndSubstitutions)?;
        }
        // Removing implied bounds exposes free pivots and one-sided columns.
        if rules.redundant_bounds && self.has_time() {
            self.model.remove_redundant_bounds();
        }
        if rules.implied_free_equalities && self.has_time() {
            let eliminated = self.model.implied_free_equalities(self.deadline);
            self.after_pass(eliminated > 0, Substitutions)?;
        }
        if rules.bound_shift && self.has_time() {
            let shifted = self.model.bound_shift(self.deadline);
            self.after_pass(shifted > 0, Substitutions)?;
        }
        // One dual sweep here sees the implied-free columns exposed above.
        if rules.dual_propagation && self.has_time() {
            let changed = self.model.dual_propagation()?;
            self.after_pass(changed > 0, Substitutions)?;
        }
        if rules.network_equalities && self.has_time() {
            let removed = self.model.network_equalities(self.deadline);
            self.after_pass(removed > 0, Substitutions)?;
        }
        if rules.convex_dominance && self.has_time() {
            let removed = self.model.convex_dominance(self.deadline);
            self.after_pass(removed > 0, Cleanup)?;
        }
        // Revisit row coincidences without repeating the redundant-bound sweep.
        if self.model.settings.final_parallel_scan && rules.parallel_rows && self.has_time() {
            let before = self.model.revision;
            self.parallel_comparisons += self.model.parallel_rows(self.executor)?;
            self.after_pass(self.model.revision != before, Substitutions)?;
        }
        if rules.covering_columns && self.has_time() {
            self.model.covering_columns(self.deadline);
        }
        if rules.cones && !self.model.cones.is_empty() && self.has_time() {
            self.model.simplify_epigraphs();
        }
        if rules.soc_redundancy && !self.model.cones.is_empty() && self.has_time() {
            self.model.remove_soc_redundancy(self.deadline);
        }
        if rules.redundant_inequalities && self.has_time() {
            self.model.remove_redundant_inequalities(self.deadline);
        }
        if rules.repeated_paths
            && rules.parallel_rows
            && self.has_time()
            && self.model.repeated_paths(self.deadline)
            && self.has_time()
        {
            self.parallel_comparisons += self.model.parallel_rows(self.executor)?;
        }
        if rules.quadratic_residuals && self.has_time() {
            self.model.quadratic_residuals(self.deadline);
        }
        Ok(())
    }

    /// Small edits can expose substitutions even below the cycle threshold.
    fn after_pass(&mut self, changed: bool, follow_up: FollowUp) -> Result<(), Certificate> {
        if !changed {
            return Ok(());
        }
        if follow_up == FollowUp::Cleanup {
            return self.cleanup();
        }
        let propagate = follow_up == FollowUp::PropagationAndSubstitutions
            && self.model.settings.rules.bound_propagation;
        while self.has_time() {
            let before = self.model.revision;
            self.cleanup()?;
            if propagate {
                self.model.propagate_bounds()?;
            }
            self.substitute_and_cleanup()?;
            if self.model.revision == before {
                break;
            }
        }
        Ok(())
    }

    /// Repeat cheap rules until no edits remain. Later rules can create
    /// new singletons for the next pass.
    fn cleanup(&mut self) -> Result<(), Certificate> {
        let model = &mut self.model;
        let rules = model.settings.rules;
        loop {
            let before = model.revision;
            if rules.fixed_variables {
                model.fixed_variables();
            }
            if rules.cones && !model.cones.is_empty() {
                model.simplify_cones()?;
            }
            if rules.empty_columns {
                model.empty_columns()?;
            }
            if rules.dual_fixing {
                model.simple_dual_fix()?;
            }
            if rules.singleton_rows {
                model.singleton_rows()?;
            }
            if rules.empty_rows {
                model.empty_rows()?;
            }
            if rules.cones && !model.cones.is_empty() {
                model.simplify_cones()?;
            }
            if model.revision == before {
                return Ok(());
            }
        }
    }

    fn substitute_equalities(&mut self) {
        let rules = self.model.settings.rules;
        if rules.implied_free_equalities {
            self.model.implied_free_equalities(self.deadline);
        }
        if rules.doubleton_equalities {
            self.model.doubleton_equalities();
        }
        if rules.short_equalities {
            self.model.short_equalities(self.deadline);
        }
    }

    /// Within propagation and final passes, batch all substitutions before cleanup.
    fn substitute_and_cleanup(&mut self) -> Result<(), Certificate> {
        if self.model.settings.rules.singleton_columns {
            self.model.singleton_columns();
        }
        self.substitute_equalities();
        self.cleanup()
    }

    /// Extra rounds share a work allowance and skip global parallel scans.
    fn propagate_rounds(&mut self) -> Result<(), Certificate> {
        let mut tightened = self.model.propagate_bounds()?;
        let settings = self.model.settings.propagation;
        let mut work = settings
            .work_limit
            .resolve((self.model.a.nnz() / 4).max(256));
        for _ in 0..settings.additional_rounds {
            if tightened == 0 || !self.has_time() {
                break;
            }
            let cost = self
                .model
                .queues
                .changed_activities
                .iter()
                .try_fold(0usize, |cost, i| {
                    let cost = cost.saturating_add(self.model.a.row(i).len());
                    (cost <= work).then_some(cost)
                });
            let Some(cost) = cost else { break };
            if cost == 0 {
                break;
            }
            work -= cost;
            self.cleanup()?;
            self.substitute_and_cleanup()?;
            tightened = self.model.propagate_bounds()?;
        }
        Ok(())
    }

    fn checkpoint(&self) -> Checkpoint {
        Checkpoint {
            work_size: self.model.work_size(),
            revision: self.model.revision,
        }
    }

    fn made_progress_since(&self, before: Checkpoint) -> bool {
        significant_progress(
            self.model.settings.progress,
            before.work_size,
            self.model.work_size(),
            before.revision != self.model.revision,
        )
    }
}
