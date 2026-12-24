// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Detect parallel rows and columns. Support and coefficient hashes
//! propose groups; sparse comparisons establish proportionality before edits.

use crate::result::RuleId;
use crate::{
    arithmetic::{equal_products, exact_product},
    executor::Executor,
    model::tape::{Certificate, Record, Side},
    model::{Model, RowDomain},
    problem::Bounds,
};
use std::time::Instant;
use wide::{f64x4, u32x4};

// Avoid scheduling small scans. Work estimates count constraint entries and,
// for columns, full symmetric Hessian entries. These are initial cutoffs, not
// guarantees of a speedup on every matrix or machine.
const MIN_PARALLEL_ITEMS: usize = 1024;
const MIN_PARALLEL_NONZEROS: usize = 32 * 1024;

// Allow linear work even when many bounded columns collide in the coarse
// fingerprint. A group of truly parallel duplicates needs only n − 1 visits.
const PAIR_VISITS_PER_COLUMN: usize = 32;

/// djb2 support hash and rounded, sign-normalized coefficient hash.
/// Division by the maximum avoids overflow from forming its reciprocal first.
#[inline]
fn fingerprint<I: ExactSizeIterator<Item = (usize, f64)> + Clone>(mut entries: I) -> (u32, u32) {
    let max = entries.clone().map(|(_, v)| v.abs()).fold(0.0, f64::max);
    let sign = entries.clone().next().unwrap().1.signum();
    let scalar = |(support, coefficients): (u32, u32), (j, a): (usize, f64)| {
        let quantized = (1e6 * (a / max) * sign).round() as i32 as u32;
        (
            support.wrapping_mul(33).wrapping_add(j as u32),
            coefficients.wrapping_mul(33).wrapping_add(quantized),
        )
    };
    // Packing costs more than it saves on very short rows/columns.
    if entries.len() < 8 {
        return entries.fold((5381, 5381), scalar);
    }

    // Four interleaved djb2 streams advance by 33^4 per block. Weighting
    // them by [33^3, 33^2, 33, 1] at the end reconstructs the original hash
    // modulo 2^32, including the seed. This avoids a reduction in every block.
    const SEED: u32x4 = u32x4::new([0, 0, 0, 5381]);
    const STRIDE: u32x4 = u32x4::new([1_185_921; 4]);
    const WEIGHTS: u32x4 = u32x4::new([35_937, 1089, 33, 1]);
    const MILLION: f64x4 = f64x4::new([1e6; 4]);
    let mut support = SEED;
    let mut coefficients = support;
    let scale = f64x4::splat(max);
    let sign = f64x4::splat(sign);
    while entries.len() >= 4 {
        // Stack packing works for both symmetric and linked matrix iterators without allocating or changing traversal.
        let block = std::array::from_fn::<_, 4, _>(|_| entries.next().unwrap());
        let values = f64x4::new(block.map(|(_, a)| a));
        let normalized = MILLION * (values / scale) * sign;
        // Keep Rust's ties-away-from-zero rounding in each lane.
        // Normalization bounds finite values by 1e6, so converting
        // via i64 preserves the original i32 result (and NaN still maps to 0)
        // while allowing SIMD conversion on targets with 64-bit float lanes.
        let quantized = normalized.to_array().map(|a| a.round() as i64 as u32);
        support = support * STRIDE + u32x4::new(block.map(|(j, _)| j as u32));
        coefficients = coefficients * STRIDE + u32x4::new(quantized);
    }
    let collapse = |lanes: u32x4| {
        (lanes * WEIGHTS)
            .to_array()
            .into_iter()
            .fold(0u32, u32::wrapping_add)
    };
    entries.fold((collapse(support), collapse(coefficients)), scalar)
}

/// One word keeps the lexicographic (support, coefficients) order while the
/// candidate sort compares and moves smaller keys.
#[inline]
fn packed((support, coefficients): (u32, u32)) -> u64 {
    (u64::from(support) << 32) | u64::from(coefficients)
}

/// Prove proportionality and report whether the ratio itself is representable.
/// A rounded ratio such as 1/3 can still relate two rows exactly.
#[inline]
fn proportional<const AXIS: usize>(
    base: crate::matrix::linked::View<'_, AXIS>,
    other: crate::matrix::linked::View<'_, AXIS>,
    tolerance: f64,
) -> Option<(f64, bool)> {
    if base.is_empty() || base.len() != other.len() {
        return None;
    }
    let a0 = base.iter().next()?.1;
    let b0 = other.iter().next()?.1;
    let ratio = a0 / b0;
    if !ratio.is_finite() || ratio == 0.0 {
        return None;
    }
    let exact = exact_product(ratio, b0) == Some(a0);
    for ((j, a), (k, b)) in base.iter().zip(other) {
        let scaled = ratio * b;
        if j != k
            || !scaled.is_finite()
            || (a - scaled).abs() > tolerance * a.abs().max(scaled.abs())
        {
            return None;
        }
        // A rounded multiplication can hide a nonzero determinant.
        let matches = if exact {
            exact_product(ratio, b) == Some(a)
        } else {
            equal_products(a, b0, b, a0)
        };
        if !matches {
            return None;
        }
    }
    Some((ratio, exact))
}

/// Packed constraint fingerprint plus the packed Hessian column fingerprint
/// when present. The support hash occupies the high word, so sorting by this
/// key keeps every column with the same support hash contiguous.
pub(super) type ColumnKey = (u64, Option<u64>);

/// The support hash of a packed fingerprint.
pub(super) fn support_hash(key: u64) -> u32 {
    (key >> 32) as u32
}

/// Candidates sorted by `(key, index)`. `prefix` gives the leading packed
/// word of the key, which orders like `Ord` and drives the radix passes.
fn sorted_candidates<K: Ord + Copy + Send>(
    count: usize,
    nonzeros: usize,
    executor: &Executor,
    key: impl Fn(usize) -> Option<K> + Sync,
    prefix: impl Fn(&K) -> u64,
) -> Vec<(K, usize)> {
    let enough_work = count >= MIN_PARALLEL_ITEMS && nonzeros >= MIN_PARALLEL_NONZEROS;
    let entry = |i| key(i).map(|key| (key, i));
    // The index is a unique tiebreaker, making group and member order identical
    // regardless of worker scheduling or sorting algorithm.
    executor.filter_map_sorted(count, enough_work, entry, |(key, _)| prefix(key))
}

/// Runs of equal keys with at least two members, as index ranges into the
/// sorted entries, in sorted order.
fn runs<K: PartialEq>(entries: &[(K, usize)]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut start = 0;
    while start < entries.len() {
        let mut end = start + 1;
        while end < entries.len() && entries[end].0 == entries[start].0 {
            end += 1;
        }
        if end - start > 1 {
            out.push((start, end));
        }
        start = end;
    }
    out
}

#[cfg(test)]
fn groups_from<K: PartialEq>(entries: &[(K, usize)]) -> Vec<Vec<usize>> {
    runs(entries)
        .into_iter()
        .map(|(start, end)| entries[start..end].iter().map(|(_, i)| *i).collect())
        .collect()
}

#[cfg(test)]
fn candidate_groups<K: Ord + Copy + Send>(
    count: usize,
    nonzeros: usize,
    executor: &Executor,
    key: impl Fn(usize) -> Option<K> + Sync,
    prefix: impl Fn(&K) -> u64,
) -> Vec<Vec<usize>> {
    groups_from(&sorted_candidates(count, nonzeros, executor, key, prefix))
}

impl Model {
    pub fn parallel_rows(&mut self, executor: &Executor) -> Result<usize, Certificate> {
        self.enter(RuleId::ParallelRows);
        // A scan is a function of the row domains and the matrix; a repeat
        // of a fruitless scan on the same state finds nothing.
        let input = self.rows_revision;
        if self.parallel_rows_seen == input {
            return Ok(0);
        }
        let entries = sorted_candidates(
            self.rows.len(),
            self.a.nnz(),
            executor,
            |i| {
                (matches!(self.rows[i], RowDomain::Linear(_)) && self.a.row(i).len() > 1)
                    .then(|| packed(fingerprint(self.a.row(i).iter())))
            },
            |&hash| hash,
        );
        let mut comparisons = 0;
        let mut unmatched = Vec::new();
        for (start, end) in runs(&entries) {
            let group = &entries[start..end];
            let base = group[0].1;
            unmatched.clear();
            // Preserve the usual linear-time path and its representative order.
            for &(_, other) in &group[1..] {
                comparisons += 1;
                if !self.merge_parallel_rows(base, other)? {
                    unmatched.push((other, 0.0));
                }
            }
            if unmatched.len() < 2 {
                continue;
            }
            // A coarse fingerprint can contain several proportional classes.
            // Canonical ordering brings their members together without an
            // all-pairs search. Normalize once per row; avoid reciprocals that
            // overflow for small coefficients. Only collision bins pay this cost.
            for (i, scale) in &mut unmatched {
                let row = self.a.row(*i);
                *scale = row
                    .iter()
                    .map(|(_, a)| a.abs())
                    .fold(0.0, f64::max)
                    .copysign(row.iter().next().unwrap().1);
            }
            unmatched.sort_unstable_by(|&(i, a), &(j, b)| {
                let left = self.a.row(i);
                let right = self.a.row(j);
                left.len()
                    .cmp(&right.len())
                    .then_with(|| {
                        left.iter()
                            .zip(right)
                            .find_map(|((k, x), (l, y))| {
                                let order = k.cmp(&l).then_with(|| (x / a).total_cmp(&(y / b)));
                                (!order.is_eq()).then_some(order)
                            })
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
                    .then_with(|| i.cmp(&j))
            });
            let mut base = unmatched[0].0;
            for &(other, _) in &unmatched[1..] {
                comparisons += 1;
                if !self.merge_parallel_rows(base, other)? {
                    base = other;
                }
            }
        }
        if self.rows_revision == input {
            self.parallel_rows_seen = input;
        }
        Ok(comparisons)
    }

    /// Authoritative comparison and mutation, shared by both discovery paths.
    fn merge_parallel_rows(&mut self, base: usize, other: usize) -> Result<bool, Certificate> {
        let Some((ratio, exact)) = proportional(
            self.a.row(base),
            self.a.row(other),
            self.settings.numerics.parallel,
        ) else {
            return Ok(false);
        };
        let RowDomain::Linear(b) = self.rows[base] else {
            return Ok(false);
        };
        let RowDomain::Linear(c) = self.rows[other] else {
            return Ok(false);
        };
        let (cl, cu) = if ratio > 0.0 {
            (c.lower, c.upper)
        } else {
            (c.upper, c.lower)
        };
        let lower = ratio * cl;
        let upper = ratio * cu;
        // A rounded side can tighten an equality or create a false conflict.
        let scale_exact = |side: f64, scaled: f64| {
            if side.is_infinite() {
                return true;
            }
            if !scaled.is_finite() {
                return false;
            }
            if exact {
                exact_product(ratio, side) == Some(scaled)
            } else {
                let a = self.a.row(base).iter().next().unwrap().1;
                let b = self.a.row(other).iter().next().unwrap().1;
                equal_products(scaled, b, side, a)
            }
        };
        if !scale_exact(cl, lower) || !scale_exact(cu, upper) {
            return Ok(false);
        }
        let intersection = Bounds {
            lower: b.lower.max(lower),
            upper: b.upper.min(upper),
        };
        if intersection.lower > intersection.upper {
            let gap = intersection.lower - intersection.upper;
            if !exact
                || gap
                    <= self.settings.numerics.feasibility
                        * (1.0 + intersection.lower.abs().max(intersection.upper.abs()))
            {
                return Ok(false);
            }
            let sign = if b.lower > upper { 1.0 } else { -1.0 };
            return Err(self.primal_certificate([(base, sign), (other, -ratio * sign)], []));
        }
        if intersection.lower > b.lower {
            self.tighten_row(base, other, ratio, Side::Lower, intersection.lower);
        }
        if intersection.upper < b.upper {
            self.tighten_row(base, other, ratio, Side::Upper, intersection.upper);
        }
        self.clear_row(other);
        self.record(Record::MergedRow {
            keep: base,
            removed: other,
            ratio,
        });
        Ok(true)
    }

    pub fn parallel_columns(
        &mut self,
        executor: &Executor,
        deadline: Instant,
    ) -> Result<usize, Certificate> {
        self.enter(RuleId::ParallelColumns);
        let input = self.revision;
        if self.parallel_columns_seen == input || Instant::now() >= deadline {
            return Ok(0);
        }
        // Sort by the constraint key alone, then hash the Hessian column only
        // inside runs of equal constraint key, where it decides the order.
        // The result is the lexicographic `((a, p), index)` order, and almost
        // no column sits in such a run, so almost no Hessian column is hashed.
        let by_constraint: Vec<(u64, usize)> = sorted_candidates(
            self.bounds.len(),
            self.a.nnz().saturating_add(self.objective.p.nnz()),
            executor,
            |j| {
                (self.alive[j] && !self.a.column(j).is_empty())
                    .then(|| packed(fingerprint(self.a.column(j).iter())))
            },
            |&hash| hash,
        );
        let mut entries: Vec<(ColumnKey, usize)> = Vec::with_capacity(by_constraint.len());
        let mut start = 0;
        while start < by_constraint.len() {
            let hash = by_constraint[start].0;
            let mut end = start + 1;
            while end < by_constraint.len() && by_constraint[end].0 == hash {
                end += 1;
            }
            if end - start == 1 {
                entries.push(((hash, None), by_constraint[start].1));
            } else {
                let run_start = entries.len();
                for &(_, j) in &by_constraint[start..end] {
                    let p = self.objective.p.column(j);
                    let key = (!p.is_empty()).then(|| packed(fingerprint(p.iter())));
                    entries.push(((hash, key), j));
                }
                entries[run_start..].sort_unstable();
            }
            start = end;
        }
        // Reuse the first sort's storage. Keep entries in support order for
        // the separate dominated-column pass.
        let mut candidates = by_constraint;
        let mut comparisons = 0;
        let mut visits = 0usize;
        for (start, end) in runs(&entries) {
            let group = &entries[start..end];
            // Only aggregation is possible with finite bounds on both sides.
            // Proportional columns must then have equal cⱼ / Aᵢⱼ, using
            // their first nonzero row i. The sparse checks remain decisive.
            let bounded = group.iter().all(|&(_, j)| {
                self.bounds[j].lower.is_finite() && self.bounds[j].upper.is_finite()
            });
            candidates.clear();
            for &(_, j) in group {
                let cost = if bounded {
                    self.objective.c[j] / self.a.column(j).iter().next().unwrap().1
                } else {
                    0.0
                };
                let key = if cost == 0.0 { 0 } else { cost.to_bits() };
                candidates.push((key, j));
            }
            if bounded {
                candidates.sort_unstable();
            }
            // Leave open directions searchable even if the improving pair
            // comes last. The deadline applies to both kinds of group.
            let allowance = group.len().saturating_mul(PAIR_VISITS_PER_COLUMN);
            let first_visit = visits;
            'group: for (at, &(cost, j)) in candidates.iter().enumerate() {
                if !self.alive[j] {
                    continue;
                }
                for &(other, k) in &candidates[at + 1..] {
                    if cost != other {
                        break;
                    }
                    if bounded && visits - first_visit >= allowance {
                        break 'group;
                    }
                    if visits.is_multiple_of(256) && Instant::now() >= deadline {
                        return Ok(comparisons);
                    }
                    visits += 1;
                    if !self.alive[k] {
                        continue;
                    }
                    comparisons += 1;
                    let Some((ratio, exact)) = proportional(
                        self.a.column(k),
                        self.a.column(j),
                        self.settings.numerics.parallel,
                    ) else {
                        continue;
                    };
                    // If the ratio rounds (e.g. 1/3), try aggregating in the
                    // opposite direction. A successful merge removes j.
                    if !exact {
                        if let Some((reverse, true)) =
                            proportional(self.a.column(j), self.a.column(k), 0.0)
                            && self.aggregate(k, j, reverse, 0.0)
                        {
                            break;
                        }
                        continue;
                    }
                    if !self.objective.parallel_curvature(j, k, ratio, 0.0) {
                        continue;
                    }
                    if self.aggregate(j, k, ratio, 0.0) {
                        continue;
                    }
                    let delta = self.objective.c[k] - ratio * self.objective.c[j];
                    if !delta.is_finite() || delta == 0.0 {
                        continue;
                    }
                    let dk = -delta.signum();
                    let dj = -ratio * dk;
                    let bj = if dj > 0.0 {
                        self.bounds[j].upper
                    } else {
                        self.bounds[j].lower
                    };
                    let bk = if dk > 0.0 {
                        self.bounds[k].upper
                    } else {
                        self.bounds[k].lower
                    };
                    if !bj.is_finite() && !bk.is_finite() {
                        return Err(self.dual_certificate([(j, dj), (k, dk)]));
                    }
                    if !bj.is_finite() {
                        self.fix(k, bk);
                    } else if !bk.is_finite() && self.fix(j, bj) {
                        break;
                    }
                }
            }
        }
        if self.settings.rules.dominated_columns {
            comparisons += self.with_rule(RuleId::DominatedColumns, |m| {
                m.dominated_support_groups(&entries)
            })?;
        }
        if self.revision == input {
            self.parallel_columns_seen = input;
        }
        Ok(comparisons)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scalar_fingerprint<I: Iterator<Item = (usize, f64)> + Clone>(entries: I) -> (u32, u32) {
        let max = entries.clone().map(|(_, a)| a.abs()).fold(0.0, f64::max);
        let sign = entries.clone().next().unwrap().1.signum();
        entries.fold((5381u32, 5381u32), |(h, g), (j, a)| {
            let q = (1e6 * (a / max) * sign).round() as i32 as u32;
            (
                h.wrapping_mul(33).wrapping_add(j as u32),
                g.wrapping_mul(33).wrapping_add(q),
            )
        })
    }

    #[test]
    fn fingerprints_preserve_scalar_rounding_tails_and_overflow() {
        let mut random = 0x1234_5678_abcd_ef01u64;
        for len in 1..=129 {
            for _ in 0..16 {
                let entries: Vec<_> = (0..len)
                    .map(|_| {
                        random ^= random << 13;
                        random ^= random >> 7;
                        random ^= random << 17;
                        // Include subnormals and both signs, excluding NaN/Inf.
                        let bits = (random & 0x800f_ffff_ffff_ffff) | ((random % 2047) << 52);
                        (random as usize, f64::from_bits(bits))
                    })
                    .collect();
                assert_eq!(
                    fingerprint(entries.iter().copied()),
                    scalar_fingerprint(entries.iter().copied()),
                    "length {len}"
                );
            }
        }

        let half = 0.5f64;
        let cases = [
            vec![
                1e6,
                half.next_down(),
                half,
                half.next_up(),
                -half.next_down(),
                -half,
                -half.next_up(),
                1.5,
                -1.5,
                2.5,
                -2.5,
            ],
            vec![
                f64::MAX,
                -f64::MAX,
                f64::MIN_POSITIVE,
                f64::from_bits(1),
                -f64::from_bits(1),
                0.0,
                -0.0,
                1.0,
                -1.0,
            ],
            vec![
                f64::from_bits(1),
                -f64::from_bits(1),
                f64::from_bits(2),
                -f64::from_bits(2),
                0.0,
                -0.0,
                f64::from_bits(3),
                f64::from_bits(4),
            ],
            vec![0.0; 11],
            vec![
                f64::INFINITY,
                f64::NAN,
                1.0,
                -1.0,
                -f64::INFINITY,
                0.0,
                -0.0,
                2.0,
                3.0,
            ],
        ];
        for values in cases {
            for sign in [1.0, -1.0] {
                let entries: Vec<_> = values
                    .iter()
                    .enumerate()
                    .map(|(j, a)| (usize::MAX - j, a * sign))
                    .collect();
                assert_eq!(
                    fingerprint(entries.iter().copied()),
                    scalar_fingerprint(entries.iter().copied())
                );
            }
        }
    }

    #[test]
    fn fingerprints_match_on_shared_hessian_coefficients() {
        use crate::matrix::sparse::SymmetricMatrix;
        for n in [1, 2, 7, 8, 9, 15, 16, 17, 64, 129] {
            let mut matrix = SymmetricMatrix::from_upper_columns(n, |j| {
                (0..=j).map(move |i| (i, (1 + i + 7 * j) as f64))
            });
            // Deletion and reinsertion break coefficient locality while keeping
            // support sorted, including diagonals and partial SIMD blocks.
            for j in (0..n).step_by(2) {
                matrix.remove_variable(j);
            }
            for j in (0..n).step_by(2) {
                for i in 0..n {
                    matrix.set(i, j, -((1 + i + j) as f64));
                }
            }
            for j in 0..n {
                let row = matrix.row(j);
                assert_eq!(
                    fingerprint(row.iter()),
                    scalar_fingerprint(row.to_vec().into_iter())
                );
            }
        }
    }

    #[test]
    fn fingerprints_match_on_fragmented_linked_rows_and_columns() {
        use crate::matrix::linked::LinkedMatrix;
        for len in [2, 7, 8, 9, 15, 16, 17, 64, 129] {
            for (rows, cols) in [(len, 3), (3, len)] {
                let mut matrix = LinkedMatrix::from_columns(rows, cols, |j| {
                    (0..rows).map(move |i| {
                        (
                            i,
                            (1 + i + 7 * j) as f64 * if i % 2 == 0 { 1.0 } else { -1.0 },
                        )
                    })
                });
                // Reusing the free list in deletion order reverses physical
                // slot order, while the logical rows and columns stay sorted.
                for i in (0..rows).step_by(2) {
                    for j in (0..cols).step_by(2) {
                        matrix.set(i, j, 0.0);
                    }
                }
                for i in (0..rows).step_by(2) {
                    for j in (0..cols).step_by(2) {
                        matrix.set(i, j, (1 + i + 7 * j) as f64);
                    }
                }
                fn check<const AXIS: usize>(view: crate::matrix::linked::View<'_, AXIS>) {
                    let expected = scalar_fingerprint(view.iter());
                    assert_eq!(fingerprint(view.iter()), expected);
                    assert_eq!(fingerprint(view.to_vec().iter().copied()), expected);
                }
                for i in 0..rows {
                    check(matrix.row(i));
                }
                for j in 0..cols {
                    check(matrix.column(j));
                }
            }
        }
    }

    #[test]
    fn discovery_uses_requested_threads_and_preserves_filtered_group_order() {
        let key = |i: usize| (!i.is_multiple_of(5)).then_some(i % 17);
        let prefix = |&k: &usize| k as u64;
        let executor = Executor::new(3).unwrap();
        let serial = candidate_groups(2048, MIN_PARALLEL_NONZEROS, &Executor::Serial, key, prefix);
        let parallel = candidate_groups(
            2048,
            MIN_PARALLEL_NONZEROS,
            &executor,
            |i| {
                assert_eq!(rayon::current_num_threads(), 3);
                key(i)
            },
            prefix,
        );
        assert_eq!(serial, parallel);

        // Both the slot and work thresholds must be met before using a pool.
        for (count, work) in [(1023, MIN_PARALLEL_NONZEROS), (2048, 32767)] {
            candidate_groups(
                count,
                work,
                &executor,
                |i| {
                    assert!(rayon::current_thread_index().is_none());
                    key(i)
                },
                prefix,
            );
        }
    }
}
