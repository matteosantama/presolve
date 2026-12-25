//! PSD zero faces and independent principal blocks in packed upper-triangle order.

use super::upper_bound;
use crate::{
    model::{Model, RowDomain, tape::Record},
    problem::{Bounds, Cone},
};
use std::collections::BTreeMap;

fn index(i: usize, j: usize) -> usize {
    j * (j + 1) / 2 + i
}

impl Model {
    pub(super) fn simplify_psd(&mut self, block: usize, rows: Vec<usize>, order: usize) {
        if (0..order).all(|j| self.zero_coordinate(rows[index(j, j)])) {
            // The whole zero face admits a finite dual lift by diagonal
            // dominance. Partial faces need not admit one.
            for j in 0..order {
                for i in 0..j {
                    self.linear_cone_row(rows[index(i, j)], Bounds::fixed);
                }
                self.clear_row(rows[index(j, j)]);
            }
            self.record(Record::PsdZeroFace { rows, order });
            return;
        }

        let components = self.psd_components(&rows, order);
        if components.len() == 1 && order != 1 {
            return;
        }
        let mut kept = vec![false; rows.len()];
        for component in components.values() {
            if let &[j] = component.as_slice() {
                let k = index(j, j);
                kept[k] = true;
                self.linear_cone_row(rows[k], upper_bound);
                continue;
            }
            let new_block = self.cones.len();
            let cone = Cone::PositiveSemidefinite {
                order: component.len(),
            };
            let mut new_rows = Vec::with_capacity(cone.dimension());
            for (at, &j) in component.iter().enumerate() {
                for &i in &component[..=at] {
                    let k = index(i, j);
                    kept[k] = true;
                    let row = rows[k];
                    self.rows[row] = RowDomain::Cone {
                        rhs: self.cone_rhs(row),
                        block: new_block,
                    };
                    new_rows.push(row);
                }
            }
            self.cones.push(cone);
            self.cone_rows.push(new_rows);
            self.queues.changed_cones.push(new_block);
        }
        for (k, &i) in rows.iter().enumerate() {
            if !kept[k] {
                self.remove_cone_row(i);
            }
        }
        self.cone_rows[block].clear();
        self.revision += 1;
    }

    /// A structurally nonzero off-diagonal expression connects two indices.
    /// Iterate components in root order to preserve the exported block order.
    fn psd_components(&self, rows: &[usize], order: usize) -> BTreeMap<usize, Vec<usize>> {
        fn root(parent: &[usize], mut i: usize) -> usize {
            while parent[i] != i {
                i = parent[i];
            }
            i
        }
        let mut parent: Vec<_> = (0..order).collect();
        for j in 0..order {
            for i in 0..j {
                if !self.zero_coordinate(rows[index(i, j)]) {
                    let a = root(&parent, i);
                    let b = root(&parent, j);
                    parent[b] = a;
                }
            }
        }
        let mut components = BTreeMap::<usize, Vec<usize>>::new();
        for i in 0..order {
            components.entry(root(&parent, i)).or_default().push(i);
        }
        components
    }
}
