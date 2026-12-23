//! Shared pivot screening and work estimates for short and implied-free equalities.

use crate::{model::Model, problem::Bounds, settings::EqualitySettings};

pub(super) fn stable_pivot(value: f64, largest: f64, relative: f64) -> bool {
    value.abs() >= largest
        || (relative > 0.0 && relative < 1.0 && value.abs() / largest >= relative)
}

#[derive(Clone, Copy)]
pub(super) struct Pivot {
    pub column: usize,
    pub degree: usize,
    estimate: usize,
}

impl Pivot {
    pub fn new(model: &Model, column: usize, degree: usize, length: usize) -> Self {
        let diagonal = usize::from(model.objective.p.get(column, column) != 0.0);
        let off_diagonal = model.objective.p.column(column).len() - diagonal;
        let slopes = length - 1;
        let quadratic = off_diagonal
            .saturating_mul(slopes)
            .saturating_add(diagonal.saturating_mul(slopes.saturating_mul(slopes)))
            .saturating_mul(2);
        let estimate = length.saturating_mul(degree).saturating_add(quadratic);
        Self {
            column,
            degree,
            estimate,
        }
    }

    pub fn rank(self, options: EqualitySettings) -> usize {
        if options.cost_aware {
            self.estimate
        } else {
            self.degree
        }
    }

    pub fn shortlist<K: Ord>(pivots: &mut Vec<Self>, limit: usize, key: impl Fn(&Self) -> K) {
        if pivots.len() > limit {
            pivots.select_nth_unstable_by_key(limit, &key);
            pivots.truncate(limit);
        }
        pivots.sort_unstable_by_key(key);
    }

    /// Include the affected rows only for candidates we actually try.
    pub fn work(self, model: &Model) -> usize {
        model
            .a
            .column(self.column)
            .iter()
            .fold(self.estimate, |cost, (i, _)| {
                cost.saturating_add(model.a.row(i).len())
            })
    }

    pub fn fill_limit(self, model: &Model, row: usize, bounds: Bounds) -> usize {
        let limit = model.settings.substitution_fill;
        if !model.settings.equalities.preserve_nonzeros {
            return limit;
        }
        // Eliminating a free variable also removes the rest of its equality.
        let extra = if bounds == Bounds::FREE {
            model.a.row(row).len() - 1
        } else {
            0
        };
        limit.min(self.degree.saturating_add(extra))
    }
}
