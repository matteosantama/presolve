//! Remove a short inequality when two other rows imply it exactly.

use crate::{
    model::{Model, RowDomain, tape::Record},
    result::RuleId,
};
use std::time::Instant;

const MAX_WIDTH: usize = 4;
const MAX_COLUMN_LENGTH: usize = 24;

struct Inequality {
    index: usize,
    columns: [usize; MAX_WIDTH],
    a: [i128; MAX_WIDTH],
    rhs: i128,
    scale: f64,
}

impl Inequality {
    /// Solve d · self = u · x + v · y on two independent columns, then
    /// check the full relation and the bound before dividing for postsolve.
    fn weights(&self, x: &Self, y: &Self) -> Option<(f64, f64)> {
        for j in 1..MAX_WIDTH {
            let det = x.a[0] * y.a[j] - y.a[0] * x.a[j];
            if det == 0 {
                continue;
            }
            let d = det.abs();
            let u = det.signum() * (self.a[0] * y.a[j] - y.a[0] * self.a[j]);
            let v = det.signum() * (x.a[0] * self.a[j] - self.a[0] * x.a[j]);
            if u <= 0
                || v <= 0
                || u * x.rhs + v * y.rhs > d * self.rhs
                || (0..MAX_WIDTH).any(|k| u * x.a[k] + v * y.a[k] != d * self.a[k])
            {
                return None;
            }
            let alpha = (u as f64 / d as f64) * (x.scale / self.scale);
            let beta = (v as f64 / d as f64) * (y.scale / self.scale);
            return (alpha.is_normal() && beta.is_normal()).then_some((alpha, beta));
        }
        None
    }
}

impl Model {
    fn short_inequality(&self, index: usize) -> Option<Inequality> {
        let RowDomain::Linear(bounds) = self.rows[index] else {
            return None;
        };
        let row = self.a.row(index);
        if bounds.lower.is_finite()
            || !bounds.upper.is_finite()
            || !(2..=MAX_WIDTH).contains(&row.len())
        {
            return None;
        }

        // Scale by a power of two so every magnitude is below 2³⁵. The
        // determinant checks involve sums of at most four triple products,
        // which then fit in i128. Skip rows that cannot be scaled exactly.
        let max = row
            .iter()
            .fold(bounds.upper.abs(), |m, (_, a)| m.max(a.abs()));
        if !max.is_normal() {
            return None;
        }
        let exponent = (max.to_bits() >> 52) as i32 - 1023;
        let scale = 2.0_f64.powi(34 - exponent);
        let integer = |value: f64| {
            let n = value * scale;
            (n.fract() == 0.0 && (n != 0.0 || value == 0.0)).then_some(n as i128)
        };
        let mut columns = [usize::MAX; MAX_WIDTH];
        let mut a = [0; MAX_WIDTH];
        for (k, (j, value)) in row.iter().enumerate() {
            columns[k] = j;
            a[k] = integer(value)?;
        }
        Some(Inequality {
            index,
            columns,
            a,
            rhs: integer(bounds.upper)?,
            scale,
        })
    }

    pub(super) fn remove_redundant_inequalities(&mut self, deadline: Instant) {
        self.enter(RuleId::RedundantInequalities);
        let mut candidates = Vec::new();
        for i in 0..self.rows.len() {
            if i % 256 == 0 && Instant::now() >= deadline {
                return;
            }
            let Some(target) = self.short_inequality(i) else {
                continue;
            };
            // Every possible witness shares the least frequent column.
            let row = self.a.row(i);
            let j = *target.columns[..row.len()]
                .iter()
                .min_by_key(|&&j| self.a.column(j).len())
                .unwrap();
            let column = self.a.column(j);
            if !(3..=MAX_COLUMN_LENGTH).contains(&column.len()) {
                continue;
            }
            candidates.clear();
            for (k, _) in column {
                if k != i
                    && self.a.row(k).len() == row.len()
                    && let Some(other) = self.short_inequality(k)
                    && other.columns == target.columns
                {
                    candidates.push(other);
                }
            }
            'pairs: for (k, x) in candidates.iter().enumerate() {
                for y in &candidates[k + 1..] {
                    if let Some((alpha, beta)) = target.weights(x, y) {
                        self.clear_row(i);
                        self.record(Record::DependentRow {
                            row: i,
                            coefficients: vec![(x.index, alpha), (y.index, beta)],
                        });
                        break 'pairs;
                    }
                }
            }
        }
    }
}
