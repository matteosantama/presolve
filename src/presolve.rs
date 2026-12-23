//! Presolve driver and certificate handling.
use crate::{
    executor::Executor,
    model::{
        Input, Model, RowDomain,
        tape::{Certificate, Recovery},
    },
    postsolve::{OriginalMap, PrimalCertificate},
    problem::Problem,
    result::{Outcome, PresolveResult, Stats, UnboundednessCertificate},
    rules,
    settings::Settings,
};
use std::time::{Duration, Instant};

/// Longest budget the scheduler tracks. Larger settings mean no limit and
/// would overflow `Instant` arithmetic.
const MAX_BUDGET: Duration = Duration::from_secs(1 << 32);

/// Failure to create the requested execution resources.
#[derive(Debug, thiserror::Error)]
#[error("failed to initialize presolver threads: {0}")]
pub struct InitError(#[from] rayon::ThreadPoolBuildError);

/// Reusable presolve configuration and its dedicated execution resources.
/// Each call owns a separate working model and recovery tape. Results do not
/// borrow this object, and concurrent calls may share it through `&self`.
#[derive(Debug)]
pub struct Presolver {
    settings: Settings,
    executor: Executor,
}

/// Default settings run serially, so construction cannot fail.
impl Default for Presolver {
    fn default() -> Self {
        Self {
            settings: Settings::default(),
            executor: Executor::Serial,
        }
    }
}

impl Presolver {
    /// Configure execution once. A thread count of 1 creates no worker threads;
    /// 0 lets Rayon choose automatically. Pool creation errors are returned.
    pub fn new(settings: Settings) -> Result<Self, InitError> {
        let executor = Executor::new(settings.threads)?;
        Ok(Self { settings, executor })
    }

    /// Immutable settings used for every call.
    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Effective execution thread count, including automatic selection.
    pub fn threads(&self) -> usize {
        self.executor.threads()
    }

    /// Consume a problem, reusing this presolver's threads. The time budget and
    /// elapsed statistic start fresh for each call and exclude `Self::new`.
    /// Input validity is the caller's responsibility.
    pub fn presolve(&self, problem: Problem) -> PresolveResult {
        let start = Instant::now();
        let budget = self.settings.time_limit.min(MAX_BUDGET);
        let (mut model, input) = Model::prepare(problem, &self.settings, start.checked_add(budget));
        let run = model.run(budget.saturating_sub(start.elapsed()), &self.executor);
        finish(model, input, run, start)
    }
}

fn finish(
    mut model: Model,
    input: Input,
    run: Result<rules::Stats, Certificate>,
    start: Instant,
) -> PresolveResult {
    let (phases, terminal) = match run {
        Ok(phases) => (phases, None),
        Err(certificate) => (
            rules::Stats::default(),
            certificate_outcome(&model, input.map(), certificate),
        ),
    };
    let time_limit = model.settings.time_limit;
    let mut stats = Stats {
        before: input.before,
        after: None,
        equalities: model.equality_stats,
        reductions: std::mem::take(&mut model.reductions),
        phases: model.phases,
        quadratic_changed: model.objective.p.revision != 0,
        parallel_comparisons: phases.parallel_comparisons,
        time_limit_reached: phases.time_limit,
        elapsed: Duration::ZERO,
    };
    let outcome = match terminal {
        Some(outcome) => outcome,
        None => {
            let (outcome, after) = model.export(input);
            stats.after = Some(after);
            outcome
        }
    };
    stats.elapsed = start.elapsed();
    stats.time_limit_reached |= stats.elapsed >= time_limit;
    PresolveResult { outcome, stats }
}

/// A recession ray only proves unboundedness if we also have a feasible point.
/// Otherwise return the working problem through the usual export path.
fn certificate_outcome(
    model: &Model,
    original: OriginalMap<'_>,
    certificate: Certificate,
) -> Option<Outcome> {
    match certificate.mode {
        Recovery::PrimalInfeasibility => {
            let (y, z, conic_dual) = original.gather_dual(&certificate.point);
            Some(Outcome::Infeasible(PrimalCertificate { y, z, conic_dual }))
        }
        Recovery::DualInfeasibility => {
            let mut point = feasible_point(model)?;
            point.truncate(original.columns);
            let ray = original.gather(certificate.point, Vec::new()).x;
            Some(Outcome::Unbounded(UnboundednessCertificate { point, ray }))
        }
        Recovery::Solution => unreachable!(),
    }
}

fn feasible_point(model: &Model) -> Option<Vec<f64>> {
    let mut p = model.point();
    for (j, b) in model.bounds.iter().enumerate() {
        if model.alive[j] {
            p.x[j] = 0.0_f64.max(b.lower).min(b.upper);
        }
    }
    for (i, row) in model.rows.iter().enumerate() {
        if let RowDomain::Linear(b) = row {
            let value = model.a.row(i).iter().map(|(j, a)| a * p.x[j]).sum::<f64>();
            if !b.contains(value) {
                return None;
            }
        }
    }
    for (block, rows) in model.cone_rows.iter().enumerate() {
        let rhs: Vec<_> = rows
            .iter()
            .filter_map(|&i| match model.rows[i] {
                RowDomain::Cone { rhs, block: b } if b == block => {
                    Some(rhs - model.a.row(i).iter().map(|(j, a)| a * p.x[j]).sum::<f64>())
                }
                _ => None,
            })
            .collect();
        if !rhs.is_empty()
            && !matches!(
                model.cones[block].classify(&rhs, 0.),
                crate::problem::Membership::Inside
            )
        {
            return None;
        }
    }
    model.postsolve.recover(&mut p, Recovery::Solution);
    // Auxiliary columns are appended; the caller truncates to input dimensions.
    Some(p.x)
}
