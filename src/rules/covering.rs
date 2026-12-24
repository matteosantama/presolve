//! Open upper bounds that can be restored by clipping, then transfer
//! dominated covering variables to retained columns.

use crate::{
    model::{
        Model, RowDomain,
        tape::{Record, Side},
    },
    result::RuleId,
};
use std::time::Instant;

impl Model {
    pub(super) fn covering_columns(&mut self, deadline: Instant) {
        if self.objective.p.nnz() != 0 || !self.cones.is_empty() {
            return;
        }
        self.enter(RuleId::CoveringColumns);

        // In a pure covering row all other terms stay nonpositive even
        // when several upper bounds are opened together.
        let covering: Vec<_> = self
            .rows
            .iter()
            .enumerate()
            .map(|(i, row)| {
                matches!(row, RowDomain::Linear(b) if b.lower == f64::NEG_INFINITY && b.upper < 0.0)
                    && self
                        .a
                        .row(i)
                        .iter()
                        .all(|(j, a)| a < 0.0 && self.bounds[j].lower >= 0.0)
            })
            .collect();
        if !covering.contains(&true) {
            return;
        }
        let mut caps = Vec::new();
        for (j, b) in self.bounds.iter().enumerate() {
            if !self.alive[j]
                || b.lower != 0.0
                || !b.upper.is_finite()
                || b.upper <= 0.0
                || self.objective.c[j] < 0.0
            {
                continue;
            }
            let mut covers = false;
            let safe = self.a.column(j).iter().all(|(i, a)| {
                let RowDomain::Linear(row) = self.rows[i] else {
                    return false;
                };
                if row.lower.is_finite() {
                    return false;
                }
                if a > 0.0 {
                    return true;
                }
                // Clipping improves positive terms. For a negative term the
                // clipped variable alone must still cover the entire row.
                covers = true;
                let value = a * b.upper;
                let upper = if b.upper == 1.0 || a == -1.0 {
                    value
                } else {
                    value.next_up()
                };
                covering[i] && upper <= row.upper
            });
            if safe && covers {
                caps.push((j, b.upper));
            }
        }
        if caps.is_empty() || Instant::now() >= deadline {
            return;
        }
        // Cheapest first, preferring larger supports on ties. A witness must
        // cover every negative entry, including those in the shortest row.
        caps.sort_unstable_by(|&(j, _), &(k, _)| {
            self.objective.c[j]
                .total_cmp(&self.objective.c[k])
                .then_with(|| self.a.column(k).len().cmp(&self.a.column(j).len()))
                .then(j.cmp(&k))
        });
        let mut retained = vec![Vec::<(usize, u64)>::new(); self.rows.len()];
        let mut transfers = Vec::new();
        let mut work = self
            .settings
            .dominated_columns
            .work_limit
            .resolve(self.a.nnz().saturating_mul(64));
        for (index, &(j, _)) in caps.iter().enumerate() {
            if index.is_multiple_of(256) && Instant::now() >= deadline {
                return;
            }
            let mut mask = 0u64;
            let mut candidates: Option<&[(usize, u64)]> = None;
            for (i, a) in self.a.column(j) {
                if a < 0.0 {
                    mask |= 1 << (i % 64);
                    if candidates.is_none_or(|c| retained[i].len() < c.len()) {
                        candidates = Some(&retained[i]);
                    }
                }
            }
            let mut witness = None;
            for &(k, support) in candidates.unwrap_or_default() {
                if work == 0 {
                    break;
                }
                work -= 1;
                if support & mask != mask {
                    continue;
                }
                // The mask only rejects pairs. Verify every coefficient,
                // including packing rows and any other side constraints.
                let (dominates, steps) = self.dominates(k, j);
                work = work.saturating_sub(steps);
                if dominates {
                    witness = Some(k);
                    break;
                }
            }
            if let Some(k) = witness {
                transfers.push((j, k));
            } else {
                for (i, a) in self.a.column(j) {
                    if a < 0.0 {
                        retained[i].push((j, mask));
                    }
                }
            }
            if work == 0 {
                break;
            }
        }
        // Opening bounds is useful here only to enable column elimination.
        if transfers.is_empty() || Instant::now() >= deadline {
            return;
        }
        for &(j, _) in &caps {
            self.relax_bound(j, Side::Upper);
        }
        // Transfer before Fixed records zero the warm-start coordinates.
        let removed: Vec<_> = transfers.iter().map(|&(j, _)| j).collect();
        self.record(Record::CoveringColumns { caps, transfers });
        for j in removed {
            // A zero substitution in a linear model cannot overflow.
            assert!(self.fix(j, 0.0));
        }
    }
}
