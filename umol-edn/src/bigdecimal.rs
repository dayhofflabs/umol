//! Owned EDN arbitrary-precision decimal wrapper.
//!
//! Under the `serde` feature, `Serialize` emits `1.5M` syntax via the
//! `BIGDECIMAL_TOKEN` newtype-struct trick when routed through
//! `EdnSerializer`; non-EDN serializers see the value as a decimal string.
//! `Deserialize` via the EDN tree path accepts only `Edn::BigDecimal`.

use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};

use bigdecimal::BigDecimal;
use num_bigint::Sign;

/// An EDN number with an `M` suffix, backed by a [`BigDecimal`].
///
/// # Semantic properties
///
/// Equality and ordering use the numeric value. Equal values hash alike
/// even when their stored scales differ.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EdnBigDecimal(BigDecimal);

impl EdnBigDecimal {
    /// Wrap a decimal without changing its scale.
    pub fn new(bd: BigDecimal) -> Self {
        Self(bd)
    }

    /// Extract the decimal with its stored scale.
    pub fn into_inner(self) -> BigDecimal {
        self.0
    }

    /// Borrow the decimal with its stored scale.
    pub fn as_inner(&self) -> &BigDecimal {
        &self.0
    }
}

impl Hash for EdnBigDecimal {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let (coefficient, scale) = self.0.as_bigint_and_scale();
        let sign = coefficient.sign();
        sign.hash(state);
        if sign == Sign::NoSign {
            return;
        }
        let digits = coefficient.magnitude().to_radix_le(10);
        let trailing_zeros = digits.iter().take_while(|&&digit| digit == 0).count();
        digits[trailing_zeros..].hash(state);
        (i128::from(scale) - trailing_zeros as i128).hash(state);
    }
}

impl PartialOrd for EdnBigDecimal {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnBigDecimal {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.cmp(&other.0)
    }
}

impl fmt::Display for EdnBigDecimal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;
    use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
    #[cfg(feature = "serde")]
    use std::str::FromStr;

    #[cfg(feature = "serde")]
    use bigdecimal::BigDecimal;
    use rstest::rstest;

    use super::EdnBigDecimal;
    #[cfg(feature = "serde")]
    use crate::serde::{from_str, to_string};
    #[cfg(feature = "serde")]
    use crate::{DeError, EdnError};

    #[rstest]
    #[case::fraction("1.0", "1.00")]
    #[case::trailing_zeros("1.00", "1.000")]
    #[case::negative("-3700", "-37e2")]
    #[case::zero("0", "0.000")]
    #[case::large(
        "123456789012345678901234567890123456789000",
        "123456789012345678901234567890123456789e3"
    )]
    fn test_edn_big_decimal_hash(#[case] left: &str, #[case] right: &str) {
        let left = EdnBigDecimal::new(left.parse().unwrap());
        let right = EdnBigDecimal::new(right.parse().unwrap());
        let hasher = BuildHasherDefault::<DefaultHasher>::default();
        assert_eq!(left, right);
        assert_eq!(hasher.hash_one(&left), hasher.hash_one(&right));
    }

    #[rstest]
    #[case::equal("1.0", "100e-2", Ordering::Equal)]
    #[case::zero("0e7", "-0.0", Ordering::Equal)]
    #[case::fraction("1e-12", "1e-11", Ordering::Less)]
    #[case::negative("-1e-2", "-1e-1", Ordering::Greater)]
    fn test_edn_big_decimal_cmp(#[case] left: &str, #[case] right: &str, #[case] order: Ordering) {
        let left = EdnBigDecimal::new(left.parse().unwrap());
        let right = EdnBigDecimal::new(right.parse().unwrap());
        assert_eq!(left.cmp(&right), order);
        assert_eq!(left.partial_cmp(&right), Some(order));
        assert_eq!(left == right, order == Ordering::Equal);
    }

    #[cfg(feature = "serde")]
    #[rstest]
    #[case::pi("3.14159265358979323846", "3.14159265358979323846M")]
    #[case::negative("-1.5", "-1.5M")]
    fn test_edn_big_decimal_serialize(#[case] input: &str, #[case] expected: &str) {
        let d = EdnBigDecimal::new(BigDecimal::from_str(input).unwrap());
        assert_eq!(to_string(&d).unwrap(), expected);
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_decimal_serialize_json() {
        let d = EdnBigDecimal::new(BigDecimal::from_str("1.5").unwrap());
        let json = serde_json::to_string(&d).unwrap();
        assert_eq!(json, "\"1.5\"");
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_decimal_deserialize() {
        let d: EdnBigDecimal = from_str("3.14M").unwrap();
        assert_eq!(*d.as_inner(), BigDecimal::from_str("3.14").unwrap());
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_decimal_deserialize_error() {
        assert_eq!(
            from_str::<EdnBigDecimal>("3.14"),
            Err(EdnError::De(DeError::TypeMismatch {
                expected: "bigdecimal",
                got: "float",
                path: vec![]
            }))
        );
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_decimal_serialize_roundtrip() {
        let d = EdnBigDecimal::new(BigDecimal::from_str("999999.999999").unwrap());
        let edn = to_string(&d).unwrap();
        let parsed: EdnBigDecimal = from_str(&edn).unwrap();
        assert_eq!(parsed, d);
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_decimal_serialize_in_struct() {
        #[derive(::serde::Serialize, ::serde::Deserialize, Debug, PartialEq)]
        struct Wrapper {
            ratio: EdnBigDecimal,
        }
        let w = Wrapper {
            ratio: EdnBigDecimal::new(BigDecimal::from_str("0.333333333333").unwrap()),
        };
        let edn = to_string(&w).unwrap();
        assert_eq!(edn, "{:ratio 0.333333333333M}");
        let parsed: Wrapper = from_str(&edn).unwrap();
        assert_eq!(parsed, w);
    }
}
