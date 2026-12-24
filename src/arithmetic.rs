//! Roundoff checks for reductions that require exact identities.

/// The rounded product and its exact rounding error.
fn product(a: f64, b: f64) -> Option<(f64, f64)> {
    let product = a * b;
    if a == 0.0 || b == 0.0 {
        return Some((0.0, 0.0));
    }
    // Below this conservative threshold the product's rounding residual could
    // underflow, defeating the FMA exactness check. Skip such transformations.
    (product.is_finite() && product.abs() >= f64::MIN_POSITIVE * 18_014_398_509_481_984.0)
        .then(|| (product, a.mul_add(b, -product)))
}

pub(crate) fn exact_product(a: f64, b: f64) -> Option<f64> {
    let (value, error) = product(a, b)?;
    (error == 0.0).then_some(value)
}

pub(crate) fn equal_products(a: f64, b: f64, c: f64, d: f64) -> bool {
    product(a, b).is_some_and(|p| Some(p) == product(c, d))
}

pub(crate) fn exact_difference(a: f64, b: f64) -> Option<f64> {
    let value = a - b;
    let bv = a - value;
    let av = value + bv;
    let error = (a - av) + (bv - b);
    (value.is_finite() && bv.is_finite() && av.is_finite() && error == 0.0).then_some(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn arithmetic_checks_reject_rounding_and_underflow() {
        assert_eq!(exact_product(0.5, 3.), Some(1.5));
        assert_eq!(exact_product(0.1, 3.), None);
        assert_eq!(exact_product(1e-300, 1e-100), None);
        assert_eq!(exact_product(f64::MAX, 2.), None);
        assert_eq!(exact_difference(2., 1.), Some(1.));
        assert_eq!(exact_difference(1., 1e-20), None);
    }
}
