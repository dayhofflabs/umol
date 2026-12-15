//! Owned EDN arbitrary-precision integer wrapper for use in struct fields.
//!
//! `EdnBigInt` is a thin newtype around [`num_bigint::BigInt`] that opts into
//! EDN bigint syntax (`123N`) when serialized via the EDN serde layer, and
//! accepts only `Edn::BigInt` on the deserialization side. Non-EDN
//! serializers see the integer as a decimal string (JSON has no
//! arbitrary-precision integer literal).

#[cfg(feature = "serde")]
use std::fmt;
use std::ops::{Deref, DerefMut};
use std::str::FromStr;

#[cfg(feature = "serde")]
use ::serde::de::{Deserialize, Deserializer, Error as SerdeDeError, Visitor};
#[cfg(feature = "serde")]
use ::serde::ser::{Serialize, Serializer};
use num_bigint::BigInt;

#[cfg(feature = "serde")]
use super::BIGINT_TOKEN;
use crate::edn::Edn;
use crate::error::DeError;
use crate::traits::{FromEdn, ToEdn};

/// An arbitrary-precision integer that reads only [`Edn::BigInt`] values.
/// Native conversion to `num_bigint::BigInt` also accepts [`Edn::Int`].
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct EdnBigInt(pub BigInt);

impl EdnBigInt {
    /// Wrap an integer for EDN output with the `N` suffix.
    pub fn new(value: BigInt) -> Self {
        Self(value)
    }

    /// Extract the arbitrary-precision integer.
    pub fn into_inner(self) -> BigInt {
        self.0
    }
}

impl Deref for EdnBigInt {
    type Target = BigInt;
    fn deref(&self) -> &BigInt {
        &self.0
    }
}

impl DerefMut for EdnBigInt {
    fn deref_mut(&mut self) -> &mut BigInt {
        &mut self.0
    }
}

impl From<BigInt> for EdnBigInt {
    fn from(v: BigInt) -> Self {
        Self(v)
    }
}

impl FromStr for EdnBigInt {
    type Err = <BigInt as FromStr>::Err;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        BigInt::from_str(s).map(Self)
    }
}

impl<'de> FromEdn<'de> for EdnBigInt {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::BigInt(n) => Ok(Self(n.clone())),
            other => Err(DeError::TypeMismatch {
                expected: "bigint",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }
}

impl ToEdn for EdnBigInt {
    fn to_edn(&self) -> Edn<'static> {
        Edn::BigInt(self.0.clone())
    }
}

#[cfg(feature = "serde")]
impl Serialize for EdnBigInt {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_newtype_struct(BIGINT_TOKEN, &self.0.to_string())
    }
}

#[cfg(feature = "serde")]
struct BigIntVisitor;

#[cfg(feature = "serde")]
impl<'de> Visitor<'de> for BigIntVisitor {
    type Value = EdnBigInt;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an EDN bigint (decimal string)")
    }

    fn visit_str<E: SerdeDeError>(self, v: &str) -> Result<EdnBigInt, E> {
        BigInt::from_str(v)
            .map(EdnBigInt)
            .map_err(|e| E::custom(format!("invalid bigint {v:?}: {e}")))
    }

    fn visit_string<E: SerdeDeError>(self, v: String) -> Result<EdnBigInt, E> {
        self.visit_str(&v)
    }

    fn visit_borrowed_str<E: SerdeDeError>(self, v: &'de str) -> Result<EdnBigInt, E> {
        self.visit_str(v)
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(
        self,
        deserializer: D,
    ) -> Result<EdnBigInt, D::Error> {
        String::deserialize(deserializer).and_then(|s| self.visit_string(s))
    }
}

#[cfg(feature = "serde")]
impl<'de> Deserialize<'de> for EdnBigInt {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_newtype_struct(BIGINT_TOKEN, BigIntVisitor)
    }
}

#[cfg(test)]
mod tests {
    #[cfg(feature = "serde")]
    use std::str::FromStr;

    use num_bigint::BigInt;
    use rstest::rstest;

    use super::EdnBigInt;
    #[cfg(feature = "serde")]
    use crate::serde::{from_str, to_string};
    use crate::{read_string, DeError, Edn, EdnError, FromEdn, ToEdn};

    #[rstest]
    #[case::negative("-17", -17)]
    #[case::large("123456789012345678901234567890", 123456789012345678901234567890)]
    fn test_edn_big_int_from_str(#[case] input: &str, #[case] expected: i128) {
        let mut integer = input.parse::<EdnBigInt>().unwrap();
        assert_eq!(*integer, BigInt::from(expected));
        *integer += 1;
        assert_eq!(integer.into_inner(), BigInt::from(expected + 1));
    }

    #[rstest]
    #[case::empty("")]
    #[case::suffix("17N")]
    #[case::fraction("1.5")]
    fn test_edn_big_int_from_str_error(#[case] input: &str) {
        let error = input.parse::<BigInt>().unwrap_err();
        assert_eq!(input.parse::<EdnBigInt>(), Err(error));
    }

    #[rstest]
    fn test_edn_big_int_from_edn() {
        let input = "123456789012345678901234567890N";
        let edn = read_string(input).unwrap();
        let integer = EdnBigInt::from(BigInt::from(123456789012345678901234567890i128));
        assert_eq!(EdnBigInt::from_edn(&edn).unwrap(), integer);
        assert_eq!(EdnBigInt::from_edn_str(input).unwrap(), integer);
    }

    #[rstest]
    fn test_edn_big_int_from_edn_error() {
        let error = DeError::TypeMismatch {
            expected: "bigint",
            got: "int",
            path: vec![],
        };
        assert_eq!(EdnBigInt::from_edn(&Edn::Int(17)), Err(error.clone()));
        assert_eq!(EdnBigInt::from_edn_str("17"), Err(EdnError::De(error)));
    }

    #[rstest]
    fn test_edn_big_int_to_edn() {
        let n = EdnBigInt::new(BigInt::from(17));
        assert_eq!(n.to_edn(), Edn::BigInt(BigInt::from(17)));
    }

    #[cfg(feature = "serde")]
    #[rstest]
    #[case::large_positive("123456789012345678901234567890", "123456789012345678901234567890N")]
    #[case::negative("-17", "-17N")]
    #[case::zero("0", "0N")]
    fn test_edn_big_int_serialize(#[case] input: &str, #[case] expected: &str) {
        let n = EdnBigInt::new(BigInt::from_str(input).unwrap());
        assert_eq!(to_string(&n).unwrap(), expected);
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_int_serialize_json() {
        let n = EdnBigInt::new(BigInt::from(17));
        let json = serde_json::to_string(&n).unwrap();
        assert_eq!(json, "\"17\"");
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_int_deserialize() {
        let n: EdnBigInt = from_str("123456789012345678901234567890N").unwrap();
        assert_eq!(
            n.0,
            BigInt::from_str("123456789012345678901234567890").unwrap()
        );
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_int_deserialize_error() {
        assert_eq!(
            from_str::<EdnBigInt>("17"),
            Err(EdnError::De(DeError::TypeMismatch {
                expected: "bigint",
                got: "int",
                path: vec![]
            }))
        );
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_int_serialize_roundtrip() {
        let n = EdnBigInt::new(BigInt::from_str("999999999999999999999").unwrap());
        let edn = to_string(&n).unwrap();
        let parsed: EdnBigInt = from_str(&edn).unwrap();
        assert_eq!(parsed, n);
    }

    #[cfg(feature = "serde")]
    #[rstest]
    fn test_edn_big_int_serialize_in_struct() {
        #[derive(::serde::Serialize, ::serde::Deserialize, Debug, PartialEq)]
        struct Wrapper {
            count: EdnBigInt,
        }
        let w = Wrapper {
            count: EdnBigInt::new(BigInt::from_str("99999999999999999999").unwrap()),
        };
        let edn = to_string(&w).unwrap();
        assert_eq!(edn, "{:count 99999999999999999999N}");
        let parsed: Wrapper = from_str(&edn).unwrap();
        assert_eq!(parsed, w);
    }
}
