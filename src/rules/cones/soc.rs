//! Structural reductions for ordinary and rotated second-order cones.

use super::upper_bound;
use crate::{
    matrix::sparse::Entries,
    model::{
        Model, RowDomain,
        tape::{Certificate, Record, SocDirection},
    },
    problem::{Bounds, Cone},
};
use std::time::Instant;

/// A tail slack equals sign * x[column]. The variable has just one other
/// coefficient, in the external linear row.
struct TailCoordinate {
    external: usize,
    column: usize,
    row: usize,
    coefficient: f64,
    sign: f64,
}

impl Model {
    pub(super) fn simplify_soc(
        &mut self,
        block: usize,
        mut rows: Vec<usize>,
    ) -> Result<(), Certificate> {
        let head = rows[0];
        if self.a.row(head).is_empty() && self.cone_rhs(head) < -self.settings.numerics.feasibility
        {
            return Err(self.primal_certificate([(head, -1.)], []));
        }
        if self.zero_coordinate(head) {
            self.clear_row(head);
            for &i in &rows[1..] {
                self.linear_cone_row(i, Bounds::fixed);
            }
            self.record(Record::SocFace {
                head,
                tail: rows[1..].to_vec(),
            });
            return Ok(());
        }

        self.simplify_soc_tail(&rows[1..]);
        rows.retain(|&i| self.rows[i] != RowDomain::Deleted);
        self.cones[block] = Cone::SecondOrder(rows.len());
        match *rows.as_slice() {
            [head] => self.linear_cone_row(head, upper_bound),
            [head, ref tail @ ..]
                if !self.a.row(head).is_empty()
                    && tail.iter().all(|&i| self.a.row(i).is_empty()) =>
            {
                self.linearize_constant_tail(head, tail);
            }
            [head, tail] => self.linearize_soc(head, tail),
            _ => {}
        }
        self.cone_rows[block] = rows;
        Ok(())
    }

    pub(super) fn simplify_rotated_soc(&mut self, block: usize, mut rows: Vec<usize>) {
        for &i in &rows[2..] {
            if self.zero_coordinate(i) {
                self.remove_cone_row(i);
            }
        }
        rows.retain(|&i| self.rows[i] != RowDomain::Deleted);
        self.cones[block] = Cone::RotatedSecondOrder(rows.len());
        if rows.len() == 2 {
            for &i in &rows {
                self.linear_cone_row(i, upper_bound);
            }
        }
        self.cone_rows[block] = rows;
    }

    fn simplify_soc_tail(&mut self, tail: &[usize]) {
        let mut candidates = Vec::new();
        for (at, &row) in tail.iter().enumerate() {
            if at != 0
                && at.is_multiple_of(256)
                && self.deadline.is_some_and(|d| Instant::now() >= d)
            {
                return;
            }
            if self.zero_coordinate(row) {
                self.remove_cone_row(row);
            } else if let Some(candidate) = self.tail_coordinate(row) {
                candidates.push(candidate);
            }
        }
        candidates.sort_unstable_by_key(|c| (c.external, c.column));
        for group in candidates.chunk_by(|a, b| a.external == b.external) {
            if self.deadline.is_some_and(|d| Instant::now() >= d) {
                break;
            }
            if group.len() > 1 {
                self.aggregate_soc_tail(group);
            }
        }
    }

    fn tail_coordinate(&self, row: usize) -> Option<TailCoordinate> {
        let entries = self.a.row(row);
        if entries.len() != 1 || self.cone_rhs(row) != 0.0 {
            return None;
        }
        let (column, a) = entries.iter().next()?;
        if a.abs() != 1.0
            || self.a.column(column).len() != 2
            || self.bounds[column] != Bounds::FREE
            || self.objective.c[column] != 0.0
            || !self.objective.p.column(column).is_empty()
        {
            return None;
        }
        let (external, coefficient) = self.a.column(column).iter().find(|&(i, _)| i != row)?;
        matches!(self.rows[external], RowDomain::Linear(_)).then_some(TailCoordinate {
            external,
            column,
            row,
            coefficient,
            sign: -a,
        })
    }

    /// Only the normalized direction of the external coefficients matters.
    /// Recovery sets the unconstrained orthogonal directions to zero.
    fn aggregate_soc_tail(&mut self, group: &[TailCoordinate]) {
        let norm = group
            .iter()
            .fold(0.0_f64, |norm, c| norm.hypot(c.coefficient));
        // Subnormal norms may have too much relative error for a unit direction.
        if !norm.is_normal() || group.iter().any(|c| c.coefficient / norm == 0.0) {
            return;
        }
        let TailCoordinate {
            external,
            column,
            row,
            ..
        } = group[0];
        let members: Vec<_> = group
            .iter()
            .map(|c| SocDirection {
                column: c.column,
                row: c.row,
                weight: c.coefficient / norm,
                sign: c.sign,
            })
            .collect();

        // The members and the external row are both ordered by column.
        let mut member = 0;
        let entries: Entries = self
            .a
            .row(external)
            .iter()
            .filter_map(|(j, a)| {
                if member < members.len() && members[member].column == j {
                    member += 1;
                    (j == column).then_some((j, norm))
                } else {
                    Some((j, a))
                }
            })
            .collect();
        if self.deadline.is_some_and(|d| Instant::now() >= d) {
            return;
        }
        self.replace_row(external, &entries, self.rows[external]);
        self.replace_row(row, &[(column, -1.0)], self.rows[row]);
        for member in &members[1..] {
            self.clear_row(member.row);
            self.deactivate_column(member.column);
        }
        self.record(Record::SocAggregated {
            column,
            row,
            members,
        });
    }

    /// With a constant tail z, the only constraint is aᵀx ≤ h − ‖z‖₂.
    fn linearize_constant_tail(&mut self, head: usize, rows: &[usize]) {
        let norm = rows.iter().fold(0.0_f64, |r, &i| r.hypot(self.cone_rhs(i)));
        let upper = self.cone_rhs(head) - norm;
        // A subnormal norm may not give a unit direction for the dual lift.
        if !norm.is_normal() || !upper.is_finite() {
            return;
        }
        // Each hypot can contribute roundoff. Near cancellation, even the
        // sign of the bound can be lost before singleton-row scaling.
        if rows.len() > 1 && upper.abs() <= rows.len() as f64 * f64::EPSILON * norm {
            return;
        }

        self.linear_cone_row(head, |_| upper_bound(upper));
        let mut tail = Vec::with_capacity(rows.len());
        for &i in rows {
            tail.push((i, self.cone_rhs(i)));
            self.clear_row(i);
        }
        self.record(Record::SocConstantTail { head, tail, norm });
    }

    /// A two-dimensional SOC is equivalent to head + tail ≥ 0 and head − tail ≥ 0.
    fn linearize_soc(&mut self, head: usize, tail: usize) {
        let h0 = self.cone_rhs(head);
        let h1 = self.cone_rhs(tail);
        if !(h0 + h1).is_finite() || !(h0 - h1).is_finite() {
            return;
        }
        let r0 = self.a.row(head).to_vec();
        let r1 = self.a.row(tail).to_vec();
        let Some((plus, minus)) = sum_and_difference(&r0, &r1) else {
            return;
        };
        self.replace_row(head, &plus, RowDomain::Linear(upper_bound(h0 + h1)));
        self.replace_row(tail, &minus, RowDomain::Linear(upper_bound(h0 - h1)));
        self.record(Record::SocToLinear { head, tail });
        self.record(Record::ConeSlack {
            row: head,
            rhs: h0,
            entries: r0,
        });
        self.record(Record::ConeSlack {
            row: tail,
            rhs: h1,
            entries: r1,
        });
    }
}

/// Merge both sorted supports once. Check both rows before replacing either.
fn sum_and_difference(head: &[(usize, f64)], tail: &[(usize, f64)]) -> Option<(Entries, Entries)> {
    let capacity = head.len().max(tail.len());
    let mut plus = Vec::with_capacity(capacity);
    let mut minus = Vec::with_capacity(capacity);
    let mut head = head.iter().copied().peekable();
    let mut tail = tail.iter().copied().peekable();
    while head.peek().is_some() || tail.peek().is_some() {
        let j = head
            .peek()
            .map_or(usize::MAX, |e| e.0)
            .min(tail.peek().map_or(usize::MAX, |e| e.0));
        let a = head.next_if(|e| e.0 == j).map_or(0.0, |e| e.1);
        let b = tail.next_if(|e| e.0 == j).map_or(0.0, |e| e.1);
        if !(a + b).is_finite() || !(a - b).is_finite() {
            return None;
        }
        if a + b != 0.0 {
            plus.push((j, a + b));
        }
        if a - b != 0.0 {
            minus.push((j, a - b));
        }
    }
    Some((plus, minus))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linearization_merges_supports_and_drops_exact_cancellations() {
        let head = [(0, 2.), (2, 4.), (3, 1.)];
        let tail = [(1, 3.), (2, 4.), (3, -1.)];
        let (plus, minus) = sum_and_difference(&head, &tail).unwrap();
        assert_eq!(plus, [(0, 2.), (1, 3.), (2, 8.)]);
        assert_eq!(minus, [(0, 2.), (1, -3.), (3, 2.)]);

        for b in [f64::MAX, -f64::MAX] {
            assert!(sum_and_difference(&[(0, f64::MAX)], &[(0, b)]).is_none());
        }
    }
}
