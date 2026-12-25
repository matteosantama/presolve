// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Working-model edits. Keep locks, cached row data, revisions and rule
//! queues consistent with changes to the sparse matrix and bounds.
use super::{
    Model, RowDomain,
    activity::{Activity, Locks},
    tape::{Equation, Record, Side},
};
use crate::{matrix::sparse::Entries, problem::Bounds, result::ReductionKind};
use std::sync::Arc;

impl Model {
    /// Refresh one affected row. A column edit may touch many rows but
    /// advances the model revision only once.
    #[inline]
    pub(super) fn refresh_row(&mut self, row: usize, activity: Activity) {
        self.rows_revision += 1;
        self.activities[row] = activity;
        self.equations[row] = None;
        self.queues
            .row_changed(row, self.rows[row], self.a.row(row).len());
    }

    fn finish_row_edit(&mut self, row: usize) {
        self.refresh_row(row, Activity::STALE);
        self.revision += 1;
    }

    pub(crate) fn replace_row(&mut self, row: usize, entries: &[(usize, f64)], domain: RowDomain) {
        self.a.replace_row_into(row, entries, &mut self.row_scratch);
        let old = &self.row_scratch;
        let previous = std::mem::replace(&mut self.rows[row], domain);
        // Merge the sorted supports to skip unchanged lock contributions.
        // Queue the old columns in order before visiting newly added columns.
        let mut next = 0;
        for &(j, a) in old {
            let removed = Locks::contribution(a, previous);
            while next < entries.len() && entries[next].0 < j {
                let (k, b) = entries[next];
                self.locks[k].add(Locks::contribution(b, domain));
                next += 1;
            }
            if next < entries.len() && entries[next].0 == j {
                let added = Locks::contribution(entries[next].1, domain);
                if added != removed {
                    self.locks[j].remove(removed);
                    self.locks[j].add(added);
                }
                next += 1;
            } else {
                self.locks[j].remove(removed);
            }
            if self.alive[j] {
                self.queues.column_changed(j, &self.a);
            }
        }
        for &(k, b) in &entries[next..] {
            self.locks[k].add(Locks::contribution(b, domain));
        }
        let mut next = 0;
        for &(j, _) in entries {
            while next < old.len() && old[next].0 < j {
                next += 1;
            }
            if next < old.len() && old[next].0 == j {
                next += 1;
                continue;
            }
            if self.alive[j] {
                self.queues.column_changed(j, &self.a);
            }
        }
        self.finish_row_edit(row);
    }

    /// Remove the row. The caller records how to recover its multiplier.
    pub(crate) fn clear_row(&mut self, row: usize) {
        debug_assert!(self.rows[row] != RowDomain::Deleted);
        self.replace_row(row, &[], RowDomain::Deleted);
    }

    /// Delete a row whose multiplier is simply zeroed on recovery.
    pub(crate) fn delete_row(&mut self, row: usize) {
        self.clear_row(row);
        self.record(Record::DeletedRow(row));
    }

    pub(crate) fn replace_rows_batch(&mut self, updates: Vec<(usize, Entries, RowDomain)>) {
        let mut changed = Vec::with_capacity(updates.len());
        let mut matrix_updates = Vec::with_capacity(updates.len());
        for (i, entries, domain) in updates {
            for (j, a) in self.a.row(i) {
                self.locks[j].remove(Locks::contribution(a, self.rows[i]));
            }
            for &(j, a) in &entries {
                self.locks[j].add(Locks::contribution(a, domain));
            }
            self.rows[i] = domain;
            changed.push(i);
            matrix_updates.push((i, entries));
        }
        for j in self.a.replace_rows(matrix_updates) {
            if self.alive[j] {
                self.queues.column_changed(j, &self.a);
            }
        }
        // Domain changes also affect locks of coefficients that stayed equal.
        for i in changed {
            for (j, _) in self.a.row(i) {
                self.queues.unlocked_columns.push(j);
            }
            self.finish_row_edit(i);
        }
    }

    /// Changing row sides affects locks and eligibility even with fixed coefficients.
    fn replace_row_bounds(&mut self, row: usize, bounds: Bounds) {
        let old = self.rows[row];
        let domain = RowDomain::Linear(bounds);
        for (j, a) in self.a.row(row) {
            self.locks[j].remove(Locks::contribution(a, old));
            self.locks[j].add(Locks::contribution(a, domain));
            if self.alive[j] {
                self.queues.column_changed(j, &self.a);
            }
        }
        self.rows[row] = domain;
        self.finish_row_edit(row);
    }

    /// Change a parallel row's side after the rule verifies proportionality.
    /// Deletion of the source must follow this record, so reversal initializes
    /// its multiplier to zero before transferring the tightened side's dual.
    pub(crate) fn tighten_row(
        &mut self,
        row: usize,
        source: usize,
        ratio: f64,
        side: Side,
        value: f64,
    ) {
        let RowDomain::Linear(mut bounds) = self.rows[row] else {
            unreachable!()
        };
        match side {
            Side::Lower => bounds.lower = value,
            Side::Upper => bounds.upper = value,
        }
        self.replace_row_bounds(row, bounds);
        self.record(Record::TightenedRow {
            row,
            source,
            ratio,
            side,
        });
    }

    /// Removing a redundant side needs no dual transformation: the reduced
    /// row's remaining multiplier already has a sign valid for the original.
    pub(crate) fn relax_row(&mut self, row: usize, bounds: Bounds) {
        self.replace_row_bounds(row, bounds);
    }

    /// Restrict a row to one of its finite sides. The caller has a direction
    /// that moves any feasible point onto that side without leaving the
    /// feasible set or increasing the objective, so the reduced equality's
    /// multiplier already has the side's sign and no record is needed.
    pub(crate) fn restrict_row(&mut self, row: usize, side: Side) {
        let RowDomain::Linear(bounds) = self.rows[row] else {
            unreachable!()
        };
        self.replace_row_bounds(row, Bounds::fixed(side.value(bounds)));
    }

    pub(crate) fn add_variable(&mut self, bounds: Bounds) -> usize {
        let j = self.a.add_column();
        self.elimination_rejected.push(0);
        self.objective.p.add_variable();
        self.objective.c.push(0.0);
        self.bounds.push(bounds);
        self.alive.push(true);
        self.locks.push(Locks::default());
        self.revision += 1;
        j
    }

    /// Retire a variable after its constraint and Hessian entries have been
    /// removed. Its stable index and bounds remain available for recovery.
    pub(crate) fn deactivate_column(&mut self, column: usize) {
        debug_assert!(self.alive[column]);
        debug_assert!(self.a.column(column).is_empty());
        debug_assert!(self.objective.p.column(column).is_empty());
        debug_assert_eq!(self.locks[column], Locks::default());
        self.objective.c[column] = 0.0;
        self.alive[column] = false;
        self.revision += 1;
    }

    pub(crate) fn set_bounds(&mut self, column: usize, bounds: Bounds) {
        let old = std::mem::replace(&mut self.bounds[column], bounds);
        if bounds.equality() {
            self.queues.fixed_columns.push(column);
        }
        let require_free = self.settings.equalities.require_free_variable;
        for (i, a) in self.a.column(column) {
            self.activities[i].shift_bound(a, old, bounds);
            self.queues.bound_changed(i, &self.rows[i], require_free);
        }
        self.queues.column_changed(column, &self.a);
        self.revision += 1;
    }

    /// Redundant-bound removal updates activities for later implication
    /// checks. Relaxation alone does not schedule another round of reductions.
    pub(crate) fn relax_bound(&mut self, column: usize, side: Side) {
        let mut bounds = self.bounds[column];
        match side {
            Side::Lower => bounds.lower = f64::NEG_INFINITY,
            Side::Upper => bounds.upper = f64::INFINITY,
        }
        let old = std::mem::replace(&mut self.bounds[column], bounds);
        for (i, a) in self.a.column(column) {
            self.activities[i].shift_bound(a, old, bounds);
        }
        self.count(ReductionKind::RelaxedBound);
        self.revision += 1;
    }

    /// The rule checks feasibility and the implication proof before
    /// calling this primitive. Reversal attributes the new bound to its row.
    pub(crate) fn tighten_bound(
        &mut self,
        column: usize,
        side: Side,
        value: f64,
        equation: Arc<Equation>,
    ) -> bool {
        if !value.is_finite() {
            return false;
        }
        let mut bounds = self.bounds[column];
        let old = side.value(bounds);
        match side {
            Side::Lower if value > old => bounds.lower = value,
            Side::Upper if value < old => bounds.upper = value,
            _ => return false,
        }
        self.record(Record::TightenedBound {
            column,
            equation,
            side,
        });
        self.set_bounds(column, bounds);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        matrix::{linked::LinkedMatrix, sparse::SymmetricMatrix},
        model::objective::Objective,
    };

    #[test]
    fn relaxing_a_bound_then_fixing_a_column_refreshes_the_row() {
        // x + y + z = 2 and nonnegativity already imply x ≤ 2.
        let mut model = Model::from_parts(
            LinkedMatrix::from_columns(1, 3, |_| std::iter::once((0, 1.))),
            Objective {
                p: SymmetricMatrix::zeros(3),
                c: vec![0.; 3],
                constant: 0.,
                scratch: Default::default(),
            },
            vec![RowDomain::Linear(Bounds::fixed(2.))],
            vec![
                Bounds {
                    lower: 0.,
                    upper: 2.
                };
                3
            ],
        );
        let equation = model.equation(0).unwrap();
        assert_eq!(model.activity(0).max.value(), Some(6.));
        assert_eq!(model.queues.changed_activities.take_round(), [0]);
        assert_eq!(model.queues.short_equalities.pop(), Some(0));

        model.relax_bound(0, Side::Upper);
        assert_eq!(model.activity(0).max.value(), None);
        assert!(model.queues.changed_activities.take_round().is_empty());
        assert!(Arc::ptr_eq(&equation, &model.equation(0).unwrap()));

        assert!(model.fix(0, 1.));
        assert_eq!(model.activity(0).max.value(), Some(4.));
        assert_eq!(model.equation(0).unwrap().bounds, Bounds::fixed(1.));
        assert_eq!(model.locks[0], Locks::default());
        assert_eq!(model.queues.changed_activities.take_round(), [0]);
        assert_eq!(model.queues.doubleton_rows.pop(), Some(0));

        model.queues.requeue_equalities();
        assert!(model.queues.short_equalities.is_empty());
        assert_eq!(model.queues.doubleton_rows.pop(), Some(0));
    }
}
