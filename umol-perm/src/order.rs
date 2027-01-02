//! Group order representation: exact `u128` when representable without loss,
//! otherwise scientific notation (`mantissa × 10^exponent`).

use std::fmt::{self, Display, Formatter};

/// Size of a finite group, stored as an exact `u128` when representable without
/// loss and otherwise retained in scientific notation (`mantissa × 10^exponent`).
///
/// Exact multiplication via [`Self::multiply`] preserves exact integers through
/// `u128::MAX` (including `34!`) and transitions once to normalized scientific
/// notation with `mantissa ∈ [1.0, 10.0)` on overflow.
///
/// [`Self::from_scientific`] promotes floating-point scientific inputs to
/// [`Self::Exact`] only when the `f64` representation proves the integer
/// exactly (`<= 2^53`).
///
/// # Semantic properties
///
/// - `GroupOrder::Exact(n).exact_value() == Some(n)` for every `n: u128`.
/// - `GroupOrder::from_scientific(n as f64, 0) == GroupOrder::Exact(n)` for
///   every integer `n <= 2^53`.
/// - For every positive finite `order` (and `Exact(0)`), `order.multiply(1) == order`;
///   for every finite `order`, `order.multiply(0) == GroupOrder::Exact(0)`.
/// - Exact products through `u128::MAX` agree with exact `u128` multiplication
///   (commutative and associative).
/// - Overflowing products of positive finite orders produce normalized
///   `Scientific { mantissa, exponent }` with `1.0 <= mantissa < 10.0` matching
///   the exact product to `f64` precision.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GroupOrder {
    Exact(u128),
    Scientific { mantissa: f64, exponent: i32 },
}

impl GroupOrder {
    /// Construct from `mantissa × 10^exponent`, promoting to [`Self::Exact`]
    /// only when the floating-point representation proves the integer exactly.
    pub fn from_scientific(mantissa: f64, exponent: i32) -> Self {
        match exact_scientific_value(mantissa, exponent) {
            Some(value) => Self::Exact(value),
            None => Self::Scientific { mantissa, exponent },
        }
    }

    /// The exact group order when it can be recovered without loss.
    pub fn exact_value(self) -> Option<u128> {
        match self {
            Self::Exact(value) => Some(value),
            Self::Scientific { mantissa, exponent } => exact_scientific_value(mantissa, exponent),
        }
    }

    /// Multiply this order by `factor`, remaining [`Self::Exact`] while the
    /// product fits in `u128` and transitioning to normalized
    /// [`Self::Scientific`] (`mantissa ∈ [1.0, 10.0)`) on overflow.
    ///
    /// # Semantic properties
    ///
    /// - `order.multiply(1) == order` for every positive finite `order` (and `Exact(0)`).
    /// - `order.multiply(0) == GroupOrder::Exact(0)` for every finite `order`.
    /// - Exact products through `u128::MAX` agree with exact integer
    ///   multiplication.
    pub fn multiply(self, factor: u128) -> Self {
        match self {
            Self::Exact(value) => match value.checked_mul(factor) {
                Some(product) => Self::Exact(product),
                None => {
                    let (m1, e1) = u128_to_normalized_scientific(value);
                    let (m2, e2) = u128_to_normalized_scientific(factor);
                    normalize_scientific(m1 * m2, i64::from(e1) + i64::from(e2))
                }
            },
            Self::Scientific { mantissa, exponent } => {
                if !mantissa.is_finite() {
                    return Self::Scientific {
                        mantissa: mantissa * factor as f64,
                        exponent,
                    };
                }
                if factor == 0 || mantissa == 0.0 {
                    return Self::Exact(0);
                }
                if factor == 1 {
                    return self;
                }
                let Self::Scientific {
                    mantissa: m1,
                    exponent: e1,
                } = normalize_scientific(mantissa, i64::from(exponent))
                else {
                    return Self::Exact(0);
                };
                if !m1.is_finite() {
                    return Self::Scientific {
                        mantissa: m1,
                        exponent: e1,
                    };
                }
                let (m2, e2) = u128_to_normalized_scientific(factor);
                normalize_scientific(m1 * m2, i64::from(e1) + i64::from(e2))
            }
        }
    }
}

impl Display for GroupOrder {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exact(value) => Display::fmt(value, formatter),
            Self::Scientific { mantissa, exponent } => {
                write!(formatter, "{mantissa}e{exponent}")
            }
        }
    }
}

fn exact_scientific_value(mantissa: f64, exponent: i32) -> Option<u128> {
    const MAX_EXACT_F64_INTEGER: f64 = 9_007_199_254_740_992.0;
    const EXACT_INTEGER_ROUNDING_ULPS: f64 = 2.0;

    let exponent = u32::try_from(exponent).ok()?;
    let factor = 10_u128.checked_pow(exponent)?;
    let value = mantissa * factor as f64;
    let rounded = value.round();
    let rounding_tolerance = value.abs().max(1.0) * f64::EPSILON * EXACT_INTEGER_ROUNDING_ULPS;
    if !value.is_finite()
        || !(0.0..=MAX_EXACT_F64_INTEGER).contains(&value)
        || (value - rounded).abs() > rounding_tolerance
    {
        return None;
    }
    let exact = rounded as u128;
    (exact as f64 == rounded).then_some(exact)
}

fn u128_to_normalized_scientific(value: u128) -> (f64, i32) {
    debug_assert!(value > 0);
    let mut exponent = value.ilog10() as i32;
    let mut mantissa = (value as f64) / 10_f64.powi(exponent);
    if mantissa >= 10.0 {
        mantissa /= 10.0;
        exponent += 1;
    } else if mantissa < 1.0 {
        mantissa *= 10.0;
        exponent -= 1;
    }
    (mantissa, exponent)
}

fn normalize_scientific(mantissa: f64, mut exponent: i64) -> GroupOrder {
    if !mantissa.is_finite() {
        return GroupOrder::Scientific {
            mantissa,
            exponent: exponent.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32,
        };
    }
    if mantissa == 0.0 {
        return GroupOrder::Exact(0);
    }
    let sign = mantissa.signum();
    let mut abs = mantissa.abs();
    while abs >= 10.0 {
        abs /= 10.0;
        exponent += 1;
    }
    while abs < 1.0 {
        abs *= 10.0;
        exponent -= 1;
    }
    if let Ok(exponent) = i32::try_from(exponent) {
        GroupOrder::Scientific {
            mantissa: sign * abs,
            exponent,
        }
    } else if exponent > 0 {
        GroupOrder::Scientific {
            mantissa: sign * f64::INFINITY,
            exponent: i32::MAX,
        }
    } else {
        GroupOrder::Exact(0)
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::GroupOrder;

    #[rstest]
    #[case::integer(8.0, 0, GroupOrder::Exact(8))]
    #[case::positive_exponent(130.7674368, 10, GroupOrder::Exact(1_307_674_368_000))]
    #[case::max_exact_f64_integer(9_007_199_254_740_992.0, 0, GroupOrder::Exact(1 << 53))]
    #[case::above_exact_f64_integer(
        9_007_199_254_740_994.0,
        0,
        GroupOrder::Scientific { mantissa: 9_007_199_254_740_994.0, exponent: 0 }
    )]
    #[case::negative_exponent(
        1.5,
        -1,
        GroupOrder::Scientific { mantissa: 1.5, exponent: -1 }
    )]
    #[case::fractional(
        1.5,
        0,
        GroupOrder::Scientific { mantissa: 1.5, exponent: 0 }
    )]
    #[case::overflow(
        1.0,
        39,
        GroupOrder::Scientific { mantissa: 1.0, exponent: 39 }
    )]
    #[case::non_finite(
        f64::INFINITY,
        0,
        GroupOrder::Scientific { mantissa: f64::INFINITY, exponent: 0 }
    )]
    fn test_group_order_from_scientific(
        #[case] mantissa: f64,
        #[case] exponent: i32,
        #[case] expected: GroupOrder,
    ) {
        assert_eq!(GroupOrder::from_scientific(mantissa, exponent), expected);
    }

    #[rstest]
    #[case::exact(GroupOrder::Exact(12), Some(12))]
    #[case::exact_above_f64_limit(GroupOrder::Exact(u128::MAX), Some(u128::MAX))]
    #[case::recoverable(
        GroupOrder::Scientific { mantissa: 2.5, exponent: 2 },
        Some(250)
    )]
    #[case::fractional(
        GroupOrder::Scientific { mantissa: 2.5, exponent: 0 },
        None
    )]
    #[case::large_scientific(
        GroupOrder::Scientific { mantissa: 1.0333147966386145, exponent: 40 },
        None
    )]
    fn test_group_order_exact_value(#[case] order: GroupOrder, #[case] expected: Option<u128>) {
        assert_eq!(order.exact_value(), expected);
    }

    #[rstest]
    #[case::exact_product(GroupOrder::Exact(6), 4, GroupOrder::Exact(24))]
    #[case::exact_by_zero(GroupOrder::Exact(48), 0, GroupOrder::Exact(0))]
    #[case::scientific_by_zero(
        GroupOrder::Scientific { mantissa: 1.5, exponent: 50 },
        0,
        GroupOrder::Exact(0)
    )]
    #[case::scientific_zero_mantissa(
        GroupOrder::Scientific { mantissa: 0.0, exponent: 50 },
        7,
        GroupOrder::Exact(0)
    )]
    #[case::scientific_by_one(
        GroupOrder::Scientific { mantissa: 1.5, exponent: 50 },
        1,
        GroupOrder::Scientific { mantissa: 1.5, exponent: 50 }
    )]
    #[case::scientific_normalizes(
        GroupOrder::Scientific { mantissa: 5.0, exponent: 40 },
        4,
        GroupOrder::Scientific { mantissa: 2.0, exponent: 41 }
    )]
    #[case::infinity_by_positive(
        GroupOrder::Scientific { mantissa: f64::INFINITY, exponent: 10 },
        3,
        GroupOrder::Scientific { mantissa: f64::INFINITY, exponent: 10 }
    )]
    fn test_group_order_multiply(
        #[case] order: GroupOrder,
        #[case] factor: u128,
        #[case] expected: GroupOrder,
    ) {
        assert_eq!(order.multiply(factor), expected);
    }

    #[rstest]
    #[case::nan_by_two(f64::NAN, 2)]
    #[case::infinity_by_zero(f64::INFINITY, 0)]
    fn test_group_order_multiply_nan(#[case] mantissa: f64, #[case] factor: u128) {
        let result = GroupOrder::Scientific {
            mantissa,
            exponent: 0,
        }
        .multiply(factor);
        assert!(matches!(
            result,
            GroupOrder::Scientific { mantissa, exponent: 0 } if mantissa.is_nan()
        ));
    }

    #[rstest]
    #[case::factorial_34_exact(34, Some(295_232_799_039_604_140_847_618_609_643_520_000_000))]
    #[case::factorial_35_overflow(35, None)]
    #[case::factorial_1000_large(1000, None)]
    fn test_group_order_multiply_factorial_boundary(
        #[case] n: u128,
        #[case] expected_exact: Option<u128>,
    ) {
        let order = (2..=n).fold(GroupOrder::Exact(1), GroupOrder::multiply);
        assert_eq!(order.exact_value(), expected_exact);
        match n {
            34 => assert_eq!(order, GroupOrder::Exact(expected_exact.unwrap())),
            35 => match order {
                GroupOrder::Scientific { mantissa, exponent } => {
                    assert_eq!(exponent, 40);
                    assert!((1.0..10.0).contains(&mantissa));
                    assert!((mantissa - 1.033_314_796_638_614_5).abs() < 1e-12);
                }
                GroupOrder::Exact(_) => panic!("35! overflows u128"),
            },
            1000 => match order {
                GroupOrder::Scientific { mantissa, exponent } => {
                    assert_eq!(exponent, 2567);
                    assert!((1.0..10.0).contains(&mantissa));
                    assert!((mantissa - 4.023_872_600_770_938).abs() < 1e-10);
                }
                GroupOrder::Exact(_) => panic!("1000! overflows u128"),
            },
            _ => unreachable!(),
        }
    }

    #[rstest]
    #[case::exact(GroupOrder::Exact(12), "12")]
    #[case::scientific(
        GroupOrder::Scientific { mantissa: 1.25, exponent: 20 },
        "1.25e20"
    )]
    fn test_group_order_display(#[case] order: GroupOrder, #[case] expected: &str) {
        assert_eq!(order.to_string(), expected);
    }
}
