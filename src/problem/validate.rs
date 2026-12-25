use super::{Bounds, Cone, Constraint, Problem};
use crate::matrix::{CscMatrix, CscMatrixRef, MatrixError};

/// Invalid input to [`Problem::validate`]. Indices are zero-based.
#[derive(Debug, thiserror::Error, PartialEq)]
#[non_exhaustive]
pub enum ProblemError {
    #[error("{0}")]
    Dimension(&'static str),
    #[error("invalid matrix {name} ({source})")]
    Matrix {
        name: &'static str,
        source: MatrixError,
    },
    #[error("{0}")]
    Objective(&'static str),
    #[error("invalid bounds on {kind} {index}")]
    Bounds { kind: &'static str, index: usize },
    #[error("cone block {block} {reason}")]
    Cone { block: usize, reason: &'static str },
}

fn validate_matrix(name: &'static str, m: &CscMatrix) -> Result<(), ProblemError> {
    if m.rows().max(m.columns()).max(m.values().len()) >= u32::MAX as usize {
        return Err(ProblemError::Dimension(
            "matrix exceeds the 32-bit index limit",
        ));
    }
    CscMatrixRef::new(
        m.rows(),
        m.columns(),
        m.column_pointers(),
        m.row_indices(),
        m.values(),
    )
    .map_err(|source| ProblemError::Matrix { name, source })?;
    Ok(())
}

fn valid_bounds(b: Bounds) -> bool {
    b.lower <= b.upper && b.lower < f64::INFINITY && b.upper > f64::NEG_INFINITY
}

impl Problem {
    /// Check dimensions, CSC structure, finite coefficients, bounds, upper
    /// triangular storage of P, and the parameters and layout of cone blocks.
    /// Convexity and the geometry of opaque cones remain the caller's responsibility.
    /// Presolve and conic export assume valid data and skip this scan.
    pub fn validate(&self) -> Result<(), ProblemError> {
        use ProblemError::{Dimension, Objective};
        let n = self.variable_count();
        if self.a.columns() != n || self.a.rows() != self.row_count() {
            return Err(Dimension(
                "A must have one row per constraint and one column per variable",
            ));
        }
        if !self.variable_bounds.is_empty() && self.variable_bounds.len() != n {
            return Err(Dimension(
                "expected empty bounds or one interval per variable",
            ));
        }
        validate_matrix("A", &self.a)?;
        if let Some(p) = &self.p {
            if p.rows() != n || p.columns() != n {
                return Err(Dimension("P must have one row and column per variable"));
            }
            validate_matrix("P", p)?;
            if (0..n).any(|j| p.as_ref().column(j).any(|(i, _)| i > j)) {
                return Err(Objective("P has entries below the diagonal"));
            }
        }
        if !self.c0.is_finite() || self.c.iter().any(|v| !v.is_finite()) {
            return Err(Objective("c and c0 must be finite"));
        }
        if let Some(index) = self.variable_bounds.iter().position(|&b| !valid_bounds(b)) {
            return Err(ProblemError::Bounds {
                kind: "variable",
                index,
            });
        }

        let mut counts = vec![0; self.cones.len()];
        let mut previous = None;
        for (index, &row) in self.rows.iter().enumerate() {
            match row {
                Constraint::Linear(b) => {
                    if !valid_bounds(b) {
                        return Err(ProblemError::Bounds { kind: "row", index });
                    }
                    previous = None;
                }
                Constraint::Cone { block, rhs } => {
                    let invalid = |reason| ProblemError::Cone { block, reason };
                    let count = counts
                        .get_mut(block)
                        .ok_or_else(|| invalid("is out of range"))?;
                    if !rhs.is_finite() {
                        return Err(invalid("has a nonfinite right-hand side"));
                    }
                    if *count != 0 && previous != Some(block) {
                        return Err(invalid("must occupy consecutive rows"));
                    }
                    *count += 1;
                    previous = Some(block);
                }
            }
        }
        for (block, (&cone, count)) in self.cones.iter().zip(counts).enumerate() {
            let invalid = |reason| ProblemError::Cone { block, reason };
            match cone {
                Cone::Power { alpha } if !(0.0 < alpha && alpha < 1.0) => {
                    return Err(invalid(
                        "requires a power exponent strictly between zero and one",
                    ));
                }
                Cone::RotatedSecondOrder(0 | 1) => {
                    return Err(invalid("requires two head coordinates"));
                }
                Cone::PositiveSemidefinite { order }
                    if order.checked_mul(order.saturating_add(1)).is_none() =>
                {
                    return Err(invalid("has an overflowing PSD dimension"));
                }
                _ => {}
            }
            if count == 0 || count != cone.dimension() {
                return Err(invalid(
                    "must have one row per coordinate and positive dimension",
                ));
            }
        }
        Ok(())
    }
}
