//! Owned, serde-friendly EDN value.
//!
//! [`DynEdn`] is an owned wrapper around [`Edn<'static>`] that carries the
//! full variant information of the internal EDN data model across the serde
//! boundary. Unlike `Edn<'a>`, which is borrow-parameterized to support
//! zero-copy parsing, `DynEdn` has no lifetime and can be stored in struct
//! fields, sent across threads, and used as a dynamic-typed escape hatch
//! inside otherwise-typed deserialize paths.
//!
//! The EDN data model has variants (keyword, symbol, list, set, tagged,
//! bigint, bigdecimal) that do not correspond to serde's primitive set.
//! Under the `serde` feature, `DynEdn` round-trips them losslessly through
//! the EDN serializer/deserializer while still producing sensible fallbacks
//! when the payload travels over a foreign format such as JSON or YAML.
//!
//! # Serialize
//!
//! The `Serialize` impl walks the inner `Edn` tree and, for each variant,
//! dispatches through the existing wrapper token (`KEYWORD_TOKEN`,
//! `SYMBOL_TOKEN`, `LIST_TOKEN`, `SET_TOKEN`, `TAGGED_TOKEN`,
//! `BIGINT_TOKEN`, `BIGDECIMAL_TOKEN`). Non-EDN serializers ignore the
//! tokens and see an ordinary string / sequence / tuple / map.
//!
//! # Deserialize
//!
//! The `Deserialize` impl calls `deserialize_newtype_struct(VALUE_TOKEN,
//! ValueVisitor)`. `EdnDeserializer` recognizes `VALUE_TOKEN` and, for
//! EDN-specific variants, hands a `ValueCarrier` deserializer to
//! `visit_newtype_struct`. The carrier presents itself through
//! `visit_enum` with variant name = token and payload = inner value,
//! which is the only visit method not used by any standard format when
//! responding to `deserialize_any`. Non-EDN deserializers default to
//! `visit_newtype_struct(self)`, and `ValueVisitor::visit_newtype_struct`
//! falls back to `deserialize_any(self)` so foreign formats degrade to
//! the lossy mapping (keyword/symbol → `Str`, list/set → `Vector`,
//! tagged → tuple).

#[cfg(feature = "serde")]
use std::borrow::Cow;
use std::fmt;
use std::str::FromStr;

#[cfg(feature = "serde")]
use ::serde::de::{self, Deserializer, EnumAccess, MapAccess, SeqAccess, VariantAccess, Visitor};
#[cfg(feature = "serde")]
use ::serde::ser::{Serialize, SerializeMap, SerializeSeq, SerializeTupleStruct, Serializer};
#[cfg(feature = "serde")]
use ::serde::Deserialize;

#[cfg(all(feature = "serde", feature = "bignum"))]
use super::{BIGDECIMAL_TOKEN, BIGINT_TOKEN};
#[cfg(feature = "serde")]
use super::{KEYWORD_TOKEN, LIST_TOKEN, SET_TOKEN, SYMBOL_TOKEN, TAGGED_TOKEN, VALUE_TOKEN};
#[cfg(all(feature = "serde", feature = "bignum"))]
use crate::bigdecimal::EdnBigDecimal;
#[cfg(feature = "serde")]
use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::config::ParseConfig;
use crate::edn::Edn;
#[cfg(feature = "serde")]
use crate::edn::{EdnKeyword, EdnSymbol};
use crate::error::{DeError, EdnError};
use crate::traits::{FromEdn, ToEdn};
use crate::{read_string_with, EdnStreamDeserializer};

/// Owned EDN value. A lossless mirror of [`Edn<'static>`] for use where a
/// fully owned, lifetime-free value is required.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DynEdn(Edn<'static>);

impl DynEdn {
    /// Wrap an already-owned `Edn<'static>` value.
    pub fn new(edn: Edn<'static>) -> Self {
        Self(edn)
    }

    /// Parse an EDN string into a `DynEdn` using the default config.
    ///
    /// User tags require a namespace by default. To accept unqualified
    /// user tags, enable [`ParseConfig::allow_unqualified_user_tags`] and use
    /// [`DynEdn::parse_with`].
    pub fn parse(input: &str) -> Result<Self, EdnError> {
        Self::parse_with(input, &ParseConfig::default())
    }

    /// Parse an EDN string into a `DynEdn` using the supplied config.
    pub fn parse_with(input: &str, config: &ParseConfig) -> Result<Self, EdnError> {
        Ok(Self(read_string_with(input, config)?.into_owned()))
    }

    /// Borrow the inner `Edn<'static>`.
    pub fn as_edn(&self) -> &Edn<'static> {
        &self.0
    }

    /// Unwrap into the inner `Edn<'static>`.
    pub fn into_edn(self) -> Edn<'static> {
        self.0
    }
}

impl From<Edn<'static>> for DynEdn {
    fn from(edn: Edn<'static>) -> Self {
        Self(edn)
    }
}

impl From<&Edn<'_>> for DynEdn {
    fn from(edn: &Edn<'_>) -> Self {
        Self(edn.to_edn())
    }
}

impl From<DynEdn> for Edn<'static> {
    fn from(v: DynEdn) -> Self {
        v.0
    }
}

impl fmt::Display for DynEdn {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl FromStr for DynEdn {
    type Err = EdnError;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s)
    }
}

impl<'de> FromEdn<'de> for DynEdn {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Ok(Self::from(edn))
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(Self(stream.read_value()?.into_owned()))
    }
}

impl ToEdn for DynEdn {
    fn to_edn(&self) -> Edn<'static> {
        self.0.clone()
    }
}

#[cfg(feature = "serde")]
impl Serialize for DynEdn {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        EdnRef(&self.0).serialize(serializer)
    }
}

/// Borrowing helper that serializes any `&Edn` through the same
/// variant-preserving token dispatch used by `DynEdn`.
#[cfg(feature = "serde")]
struct EdnRef<'a>(&'a Edn<'a>);

#[cfg(feature = "serde")]
impl<'a> Serialize for EdnRef<'a> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.0 {
            Edn::Nil => serializer.serialize_unit(),
            Edn::Bool(b) => serializer.serialize_bool(*b),
            Edn::Int(i) => serializer.serialize_i64(*i),
            Edn::Float(f) => serializer.serialize_f64(*f),
            Edn::Char(c) => serializer.serialize_char(*c),
            Edn::Str(s) => serializer.serialize_str(s),
            Edn::Keyword(k) => serializer.serialize_newtype_struct(KEYWORD_TOKEN, k.as_str()),
            Edn::Symbol(s) => serializer.serialize_newtype_struct(SYMBOL_TOKEN, s.as_str()),
            Edn::Vector(v) => {
                let mut seq = serializer.serialize_seq(Some(v.len()))?;
                for item in v.iter() {
                    seq.serialize_element(&EdnRef(item))?;
                }
                seq.end()
            }
            Edn::List(v) => serializer.serialize_newtype_struct(LIST_TOKEN, &ListPayload(v)),
            Edn::Set(s) => serializer.serialize_newtype_struct(SET_TOKEN, &SetPayload(s)),
            Edn::Map(m) => {
                let mut map = serializer.serialize_map(Some(m.len()))?;
                for (k, v) in m.iter() {
                    map.serialize_entry(&EdnRef(k), &EdnRef(v))?;
                }
                map.end()
            }
            Edn::Tagged(tag, inner) => {
                let mut ts = serializer.serialize_tuple_struct(TAGGED_TOKEN, 2)?;
                ts.serialize_field(tag.as_ref())?;
                ts.serialize_field(&EdnRef(inner))?;
                ts.end()
            }
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => serializer.serialize_newtype_struct(BIGINT_TOKEN, &n.to_string()),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => {
                serializer.serialize_newtype_struct(BIGDECIMAL_TOKEN, &d.as_inner().to_string())
            }
        }
    }
}

#[cfg(feature = "serde")]
struct ListPayload<'a>(&'a EdnSeq<'a>);

#[cfg(feature = "serde")]
impl<'a> Serialize for ListPayload<'a> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut seq = serializer.serialize_seq(Some(self.0.len()))?;
        for item in self.0.iter() {
            seq.serialize_element(&EdnRef(item))?;
        }
        seq.end()
    }
}

#[cfg(feature = "serde")]
struct SetPayload<'a>(&'a EdnSet<'a>);

#[cfg(feature = "serde")]
impl<'a> Serialize for SetPayload<'a> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut seq = serializer.serialize_seq(Some(self.0.len()))?;
        for item in self.0.iter() {
            seq.serialize_element(&EdnRef(item))?;
        }
        seq.end()
    }
}

#[cfg(feature = "serde")]
impl<'de> Deserialize<'de> for DynEdn {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_newtype_struct(VALUE_TOKEN, ValueVisitor)
    }
}

#[cfg(feature = "serde")]
struct ValueVisitor;

#[cfg(feature = "serde")]
impl<'de> Visitor<'de> for ValueVisitor {
    type Value = DynEdn;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("any EDN value")
    }

    fn visit_unit<E: de::Error>(self) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Nil))
    }

    fn visit_none<E: de::Error>(self) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Nil))
    }

    fn visit_some<D: Deserializer<'de>>(self, deserializer: D) -> Result<DynEdn, D::Error> {
        DynEdn::deserialize(deserializer)
    }

    fn visit_bool<E: de::Error>(self, v: bool) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Bool(v)))
    }

    fn visit_i64<E: de::Error>(self, v: i64) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Int(v)))
    }

    fn visit_i128<E: de::Error>(self, v: i128) -> Result<DynEdn, E> {
        i64::try_from(v)
            .map(|i| DynEdn(Edn::Int(i)))
            .map_err(|_| E::custom(format!("i128 {v} out of range for Edn::Int")))
    }

    fn visit_u64<E: de::Error>(self, v: u64) -> Result<DynEdn, E> {
        i64::try_from(v)
            .map(|i| DynEdn(Edn::Int(i)))
            .map_err(|_| E::custom(format!("u64 {v} out of range for Edn::Int")))
    }

    fn visit_u128<E: de::Error>(self, v: u128) -> Result<DynEdn, E> {
        i64::try_from(v)
            .map(|i| DynEdn(Edn::Int(i)))
            .map_err(|_| E::custom(format!("u128 {v} out of range for Edn::Int")))
    }

    fn visit_f64<E: de::Error>(self, v: f64) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Float(v)))
    }

    fn visit_char<E: de::Error>(self, v: char) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Char(v)))
    }

    fn visit_str<E: de::Error>(self, v: &str) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Str(Cow::Owned(v.to_string()))))
    }

    fn visit_borrowed_str<E: de::Error>(self, v: &'de str) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Str(Cow::Owned(v.to_string()))))
    }

    fn visit_string<E: de::Error>(self, v: String) -> Result<DynEdn, E> {
        Ok(DynEdn(Edn::Str(Cow::Owned(v))))
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<DynEdn, A::Error> {
        let mut items: Vec<Edn<'static>> = Vec::with_capacity(seq.size_hint().unwrap_or(0));
        while let Some(element) = seq.next_element::<DynEdn>()? {
            items.push(element.0);
        }
        Ok(DynEdn(Edn::Vector(EdnSeq::from(items))))
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<DynEdn, A::Error> {
        let mut out: EdnMap<'static> = EdnMap::with_capacity(map.size_hint().unwrap_or(0));
        while let Some((k, v)) = map.next_entry::<DynEdn, DynEdn>()? {
            out.insert(k.0, v.0);
        }
        Ok(DynEdn(Edn::Map(out)))
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(
        self,
        deserializer: D,
    ) -> Result<DynEdn, D::Error> {
        deserializer.deserialize_any(self)
    }

    fn visit_enum<A: EnumAccess<'de>>(self, access: A) -> Result<DynEdn, A::Error> {
        let (variant, payload): (String, A::Variant) = access.variant()?;
        match variant.as_str() {
            KEYWORD_TOKEN => {
                let s: String = payload.newtype_variant()?;
                Ok(DynEdn(Edn::Keyword(EdnKeyword::owned(s))))
            }
            SYMBOL_TOKEN => {
                let s: String = payload.newtype_variant()?;
                Ok(DynEdn(Edn::Symbol(EdnSymbol::owned(s))))
            }
            LIST_TOKEN => {
                let items: Vec<DynEdn> = payload.newtype_variant()?;
                let owned: Vec<Edn<'static>> = items.into_iter().map(|v| v.0).collect();
                Ok(DynEdn(Edn::List(EdnSeq::from(owned))))
            }
            SET_TOKEN => {
                let items: Vec<DynEdn> = payload.newtype_variant()?;
                let set = items.into_iter().map(|item| item.0).collect();
                Ok(DynEdn(Edn::Set(set)))
            }
            TAGGED_TOKEN => {
                let (tag, inner): (String, DynEdn) = payload.newtype_variant()?;
                Ok(DynEdn(Edn::Tagged(Cow::Owned(tag), Box::new(inner.0))))
            }
            #[cfg(feature = "bignum")]
            BIGINT_TOKEN => {
                let s: String = payload.newtype_variant()?;
                let n = num_bigint::BigInt::from_str(&s).map_err(|e| {
                    <A::Error as de::Error>::custom(format!("invalid bigint {s:?}: {e}"))
                })?;
                Ok(DynEdn(Edn::BigInt(n)))
            }
            #[cfg(feature = "bignum")]
            BIGDECIMAL_TOKEN => {
                let s: String = payload.newtype_variant()?;
                let d = bigdecimal::BigDecimal::from_str(&s).map_err(|e| {
                    <A::Error as de::Error>::custom(format!("invalid bigdecimal {s:?}: {e}"))
                })?;
                Ok(DynEdn(Edn::BigDecimal(EdnBigDecimal::new(d))))
            }
            other => Err(<A::Error as de::Error>::custom(format!(
                "unexpected Value carrier variant: {other}"
            ))),
        }
    }
}

#[cfg(test)]
mod tests;
