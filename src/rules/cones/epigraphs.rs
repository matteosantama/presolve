//! Recognize norm epigraphs after substitutions and bound removal.

use super::upper_bound;
use crate::{
    model::{
        Model, RowDomain,
        tape::{Radius, Record, ScaledNorm, SharedNorm},
    },
    problem::{Bounds, Cone},
    result::RuleId,
};
use std::{collections::HashMap, time::Instant};

impl Model {
    pub(crate) fn simplify_epigraphs(&mut self) {
        if self.objective.p.nnz() != 0 {
            return;
        }
        self.enter(RuleId::Cones);
        // A group needs a priced radius, a second radius and at least one cap.
        let mut groups = HashMap::<Vec<usize>, Vec<usize>>::new();
        for (block, &cone) in self.cones.iter().enumerate() {
            if block.is_multiple_of(256) && self.deadline.is_some_and(|d| Instant::now() >= d) {
                return;
            }
            let Cone::SecondOrder(n) = cone else { continue };
            let rows = &self.cone_rows[block];
            if n < 3 || !self.intact(block) {
                continue;
            }
            // Signs may differ, but the ordered tail columns must coincide.
            let columns: Option<Vec<_>> = rows[1..]
                .iter()
                .map(|&i| self.single_slack(i).map(|(j, _)| j))
                .collect();
            if let Some(columns) = columns {
                groups.entry(columns).or_default().push(block);
            }
        }
        // Process in input order, independent of the hash seed.
        let mut candidates: Vec<_> = groups
            .into_iter()
            .filter(|(_, blocks)| blocks.len() >= 3)
            .collect();
        candidates.sort_unstable_by_key(|(_, blocks)| blocks[0]);
        let mut merges = Vec::new();
        let mut radii = HashMap::new();
        let mut external_rows = Vec::new();
        for (columns, blocks) in candidates {
            if self.deadline.is_some_and(|d| Instant::now() >= d) {
                return;
            }
            if let Some((group, upper)) = self.shared_norm(&blocks) {
                let q = &group.auxiliary;
                radii.insert(q.column, (group.priced.column, q.factor));
                external_rows.extend(group.external.iter().map(|&(i, _)| i));
                merges.push((columns, group, upper));
            }
        }
        // Radii belong to disjoint cone groups, but many can share a budget
        // row. Rewrite each row once, retaining the old coefficients for recovery.
        external_rows.sort_unstable();
        external_rows.dedup();
        for i in external_rows {
            let mut row = self.a.row(i).to_vec();
            for (j, a) in &mut row {
                if let Some(&(r, factor)) = radii.get(j) {
                    *j = r;
                    *a *= factor;
                }
            }
            row.sort_unstable_by_key(|e| e.0);
            self.replace_row(i, &row, self.rows[i]);
        }
        for (columns, group, upper) in merges {
            self.merge_norms(&columns, group, upper);
        }
        for block in 0..self.cones.len() {
            if block.is_multiple_of(256) && self.deadline.is_some_and(|d| Instant::now() >= d) {
                return;
            }
            if matches!(self.cones[block], Cone::RotatedSecondOrder(n) if n >= 3)
                && self.intact(block)
            {
                self.eliminate_epigraph(block);
            }
        }
    }

    /// A single variable with no constant offset, in slack coordinates b − Ax.
    fn single_slack(&self, row: usize) -> Option<(usize, f64)> {
        let entries = self.a.row(row);
        if entries.len() != 1 || self.cone_rhs(row) != 0.0 {
            return None;
        }
        entries.iter().next().map(|(j, a)| (j, -a))
    }

    /// Minimizing a free, unit-cost t in (½, t, z) sets t = ‖z‖².
    /// Signed unit coordinates add only diagonal entries to P.
    fn eliminate_epigraph(&mut self, block: usize) {
        let rows = &self.cone_rows[block];
        let (half, head) = if self.a.row(rows[0]).is_empty() {
            (rows[0], rows[1])
        } else {
            (rows[1], rows[0])
        };
        if !self.a.row(half).is_empty() || self.cone_rhs(half) != 0.5 {
            return;
        }
        let Some((column, 1.0)) = self.single_slack(head) else {
            return;
        };
        if self.a.column(column).len() != 1
            || self.bounds[column] != Bounds::FREE
            || !self.objective.p.column(column).is_empty()
            || self.objective.c[column] != 1.0
        {
            return;
        }
        let mut tail = Vec::with_capacity(rows.len() - 2);
        for &i in &rows[2..] {
            let Some((j, sign)) = self.single_slack(i) else {
                return;
            };
            if sign.abs() != 1.0 {
                return;
            }
            tail.push((i, j, sign));
        }
        self.clear_row(half);
        self.clear_row(head);
        self.alive[column] = false;
        self.objective.c[column] = 0.0;
        for &(i, j, _) in &tail {
            self.clear_row(i);
            let diagonal = self.objective.p.get(j, j);
            self.objective.p.set(j, j, diagonal + 2.0);
        }
        self.record(Record::QuadraticEpigraph {
            column,
            head,
            half,
            tail,
        });
    }

    /// One priced radius, one auxiliary radius and constant upper limits on
    /// the same norm. Decreasing either radius to its minimum must be safe.
    fn shared_norm(&self, blocks: &[usize]) -> Option<(SharedNorm, f64)> {
        let mut priced = None;
        let mut auxiliary = None;
        let mut caps = Vec::new();
        let mut upper = f64::INFINITY;
        let mut binding = None;
        for &b in blocks {
            let rows = &self.cone_rows[b];
            let head = rows[0];
            let scale = self.single_slack(rows[1])?.1.abs();
            if !scale.is_normal() {
                return None;
            }
            let mut tail = Vec::with_capacity(rows.len() - 1);
            for &i in &rows[1..] {
                let (_, a) = self.single_slack(i)?;
                if a.abs() != scale {
                    return None;
                }
                tail.push((i, a.signum()));
            }
            let cone = ScaledNorm { head, scale, tail };
            let limit = if self.a.row(head).is_empty() {
                let rhs = self.cone_rhs(head);
                caps.push((cone, rhs));
                rhs / scale
            } else {
                let (column, a) = self.single_slack(head)?;
                let factor = scale / a;
                let bounds = self.bounds[column];
                if a <= 0.0 || !factor.is_normal() || bounds.lower.is_finite() {
                    return None;
                }
                let radius = Radius {
                    cone,
                    column,
                    factor,
                };
                let cost = self.objective.c[column];
                if cost > 0.0
                    && priced.is_none()
                    && self.a.column(column).len() == 1
                    && (cost * factor).is_normal()
                    && (cost * factor / scale).is_normal()
                {
                    priced = Some(radius);
                } else if cost == 0.0 && auxiliary.is_none() {
                    auxiliary = Some(radius);
                } else {
                    return None;
                }
                if !bounds.upper.is_finite() {
                    continue;
                }
                bounds.upper / factor
            };
            if !limit.is_normal() || limit <= 0.0 {
                return None;
            }
            if limit < upper {
                upper = limit;
                binding = Some(head);
            }
        }
        let priced = priced?;
        let auxiliary = auxiliary?;
        let mut external = Vec::new();
        for (i, a) in self.a.column(auxiliary.column).iter() {
            if i == auxiliary.cone.head {
                continue;
            }
            let RowDomain::Linear(bounds) = self.rows[i] else {
                return None;
            };
            if (a > 0.0 && bounds.lower.is_finite())
                || (a < 0.0 && bounds.upper.is_finite())
                || !(a * auxiliary.factor).is_normal()
            {
                return None;
            }
            external.push((i, a));
        }
        let cost = self.objective.c[priced.column];
        Some((
            SharedNorm {
                priced,
                cost,
                auxiliary,
                caps,
                binding: binding?,
                external,
            },
            upper,
        ))
    }

    fn merge_norms(&mut self, columns: &[usize], group: SharedNorm, upper: f64) {
        let r = group.priced.column;
        let q = &group.auxiliary;
        self.objective.c[r] *= group.priced.factor;
        self.set_bounds(r, upper_bound(upper));
        for (i, j) in group
            .priced
            .cone
            .rows()
            .zip(std::iter::once(r).chain(columns.iter().copied()))
        {
            self.replace_row(i, &[(j, -1.0)], self.rows[i]);
        }
        for cone in std::iter::once(&q.cone).chain(group.caps.iter().map(|(cone, _)| cone)) {
            for i in cone.rows() {
                self.clear_row(i);
            }
        }
        self.alive[q.column] = false;
        self.record(Record::SharedNorm(Box::new(group)));
    }
}
