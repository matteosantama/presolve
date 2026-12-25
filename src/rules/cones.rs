//! Incremental, exact structural cone simplification.

mod epigraphs;
mod psd;
mod redundancy;
mod soc;

use crate::{
    model::{
        Model, RowDomain,
        tape::{Certificate, Record},
    },
    problem::{Bounds, Cone, Membership},
    result::RuleId,
};
use std::time::Instant;

fn upper_bound(rhs: f64) -> Bounds {
    Bounds {
        lower: f64::NEG_INFINITY,
        upper: rhs,
    }
}

impl Model {
    pub fn simplify_cones(&mut self) -> Result<(), Certificate> {
        self.enter(RuleId::Cones);
        let mut visited = 0_usize;
        while let Some(block) = self.queues.changed_cones.pop() {
            if visited.is_multiple_of(256) && self.deadline.is_some_and(|d| Instant::now() >= d) {
                self.queues.changed_cones.push(block);
                break;
            }
            visited += 1;
            let Some(&cone) = self.cones.get(block) else {
                continue;
            };
            if matches!(cone, Cone::Opaque { .. }) {
                continue;
            }
            let rows: Vec<_> = self.cone_rows[block]
                .iter()
                .copied()
                .filter(|&i| matches!(self.rows[i], RowDomain::Cone { block: b, .. } if b == block))
                .collect();
            if rows.is_empty() {
                continue;
            }
            if rows.iter().all(|&i| self.a.row(i).is_empty())
                && self.remove_constant_cone(cone, &rows)?
            {
                continue;
            }
            match cone {
                Cone::Zero(_) => {
                    for i in rows {
                        self.linear_cone_row(i, Bounds::fixed);
                    }
                }
                Cone::Nonnegative(_) => {
                    for i in rows {
                        self.linear_cone_row(i, upper_bound);
                    }
                }
                Cone::SecondOrder(_) => self.simplify_soc(block, rows)?,
                Cone::RotatedSecondOrder(_) => self.simplify_rotated_soc(block, rows),
                Cone::PositiveSemidefinite { order } => self.simplify_psd(block, rows, order),
                Cone::Exponential | Cone::Power { .. } | Cone::Opaque { .. } => {}
            }
        }
        Ok(())
    }

    /// A separating dual vector certifies infeasibility in the current coordinates.
    /// An inconclusive test leaves the block available for structural reductions.
    fn remove_constant_cone(&mut self, cone: Cone, rows: &[usize]) -> Result<bool, Certificate> {
        let rhs: Vec<_> = rows.iter().map(|&i| self.cone_rhs(i)).collect();
        match cone.classify(&rhs, self.settings.numerics.feasibility) {
            Membership::Inside => {
                for &i in rows {
                    self.remove_cone_row(i);
                }
                Ok(true)
            }
            Membership::Outside(dual) => {
                Err(self.primal_certificate(rows.iter().zip(dual).map(|(&i, v)| (i, -v)), []))
            }
            Membership::Unknown => Ok(false),
        }
    }

    fn intact(&self, block: usize) -> bool {
        self.cone_rows[block].len() == self.cones[block].dimension()
            && self.cone_rows[block]
                .iter()
                .all(|&i| matches!(self.rows[i], RowDomain::Cone { block: b, .. } if b == block))
    }

    fn cone_rhs(&self, i: usize) -> f64 {
        match self.rows[i] {
            RowDomain::Cone { rhs, .. } => rhs,
            _ => unreachable!(),
        }
    }

    fn zero_coordinate(&self, i: usize) -> bool {
        self.a.row(i).is_empty() && self.cone_rhs(i) == 0.0
    }

    fn remove_cone_row(&mut self, i: usize) {
        let rhs = self.cone_rhs(i);
        if rhs != 0.0 || !self.a.row(i).is_empty() {
            self.record(Record::ConeSlack {
                row: i,
                rhs,
                entries: self.a.row(i).to_vec(),
            });
        }
        self.delete_row(i);
    }

    fn linear_cone_row(&mut self, i: usize, bounds: impl FnOnce(f64) -> Bounds) {
        let rhs = self.cone_rhs(i);
        let entries = self.a.row(i).to_vec();
        self.replace_row(i, &entries, RowDomain::Linear(bounds(rhs)));
        self.record(Record::ConeSlack {
            row: i,
            rhs,
            entries,
        });
    }
}
