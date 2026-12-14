//! Serde `Deserializer` for `Edn` values.

use std::borrow::Cow;
use std::fmt::{self, Write};
use std::marker::PhantomData;
#[cfg(feature = "bignum")]
use std::str::FromStr;

use ::serde::de::{
    self, Deserialize, DeserializeSeed, EnumAccess, MapAccess, SeqAccess, VariantAccess, Visitor,
};
use ::serde::Deserializer;
#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
use hashbrown::hash_map::IntoIter as HashMapIntoIter;

#[cfg(feature = "bignum")]
use super::{BIGDECIMAL_TOKEN, BIGINT_TOKEN};
use super::{KEYWORD_TOKEN, LIST_TOKEN, SET_TOKEN, SYMBOL_TOKEN, TAGGED_TOKEN, VALUE_TOKEN};
#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::config::ParseConfig;
use crate::edn::{Edn, EdnKeyword, EdnSymbol};
use crate::error::{DeError, EdnError};
use crate::{read_string, read_string_with, Reader};

/// Read one complete form into an [`Edn`] tree and deserialize it into `T`.
///
/// A visitor can borrow unescaped strings from the input. Decoding escapes
/// produces an owned string. For direct cursor reads see [`crate::FromEdn`].
///
/// # Errors
///
/// Returns [`EdnError::Parse`] if [`read_string`] fails or [`EdnError::De`]
/// if `T` rejects the value.
pub fn from_str<'a, T: Deserialize<'a>>(s: &'a str) -> Result<T, EdnError> {
    from_value(read_string(s)?)
}

/// Deserialize a Rust value from an EDN string using a custom config.
///
/// Unqualified user tags such as `#Variant` require
/// [`ParseConfig::allow_unqualified_user_tags`] even with a registered reader.
///
/// # Errors
///
/// Returns a reading error from [`read_string_with`] or a conversion error
/// from [`from_value`].
pub fn from_str_with<'a, T: Deserialize<'a>>(
    s: &'a str,
    config: &ParseConfig,
) -> Result<T, EdnError> {
    let edn = read_string_with(s, config)?;
    from_value(edn)
}

/// Helper for serde visitors: visit a borrowed-or-owned string from `Cow`.
fn visit_cow_str<'de, V: Visitor<'de>>(visitor: V, s: Cow<'de, str>) -> Result<V::Value, EdnError> {
    match s {
        Cow::Borrowed(b) => visitor.visit_borrowed_str(b),
        Cow::Owned(o) => visitor.visit_string(o),
    }
}

/// Consume a tree and deserialize it into `T`. Borrowed data can still
/// refer to the original input.
///
/// # Errors
///
/// Returns [`EdnError::De`] if the target cannot deserialize the value.
pub fn from_value<'a, T: Deserialize<'a>>(val: Edn<'a>) -> Result<T, EdnError> {
    T::deserialize(EdnDeserializer(val))
}

/// Clone the supplied tree or subtree, then call [`from_value`].
///
/// # Errors
///
/// Returns the conversion error from [`from_value`].
pub fn from_value_ref<'a, T: Deserialize<'a>>(val: &Edn<'a>) -> Result<T, EdnError> {
    from_value(val.clone())
}

/// Deserialize successive top-level forms from a string, one tree at a time.
///
/// A conversion error consumes a complete form, so iteration can continue
/// with the next one. A parse error is yielded once and ends iteration.
pub struct StreamDeserializer<'a, T> {
    reader: Reader<'a>,
    _marker: PhantomData<T>,
}

impl<'a, T> StreamDeserializer<'a, T> {
    /// Start at the first form with the default [`ParseConfig`].
    pub fn new(input: &'a str) -> Self {
        Self {
            reader: Reader::new(input),
            _marker: PhantomData,
        }
    }

    /// Read successive forms with the supplied map and tag policies.
    pub fn with_config(input: &'a str, config: ParseConfig) -> Self {
        Self {
            reader: Reader::with_config(input, config),
            _marker: PhantomData,
        }
    }
}

impl<'a, T: Deserialize<'a>> Iterator for StreamDeserializer<'a, T> {
    type Item = Result<T, EdnError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.reader
            .next()
            .map(|result| result.and_then(|edn| T::deserialize(EdnDeserializer(edn))))
    }
}

/// A Serde deserializer that consumes an [`Edn`] tree.
///
/// Floating-point targets accept `Int` and `Float`. Conversion can round,
/// and a finite `f64` can overflow to infinity when cast to `f32`.
///
/// For struct fields, keywords and symbols supply their names and strings
/// supply their contents. Other keys use their EDN display. If formatting
/// fails, deserialization returns [`DeError::Unsupported`] before field selection.
pub struct EdnDeserializer<'de>(pub Edn<'de>);

impl<'de> de::Deserializer<'de> for EdnDeserializer<'de> {
    type Error = EdnError;

    fn deserialize_any<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Nil => visitor.visit_unit(),
            Edn::Bool(b) => visitor.visit_bool(b),
            Edn::Int(i) => visitor.visit_i64(i),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => {
                let mut s = n.to_string();
                s.push('N');
                visitor.visit_string(s)
            }
            Edn::Float(f) => visitor.visit_f64(f),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => {
                let mut s = d.to_string();
                s.push('M');
                visitor.visit_string(s)
            }
            Edn::Char(c) => visitor.visit_char(c),
            Edn::Str(s) => match s {
                Cow::Borrowed(b) => visitor.visit_borrowed_str(b),
                Cow::Owned(o) => visitor.visit_string(o),
            },
            Edn::Keyword(k) => visit_cow_str(visitor, k.into_cow()),
            Edn::Symbol(s) => visit_cow_str(visitor, s.into_cow()),
            Edn::List(v) | Edn::Vector(v) => visitor.visit_seq(EdnSeqAccess(v.into_iter())),
            Edn::Map(m) => visitor.visit_map(EdnMapAccess::new(m)),
            Edn::Set(s) => visitor.visit_seq(EdnSeqAccess(s.into_iter())),
            Edn::Tagged(_tag, inner) => EdnDeserializer(*inner).deserialize_any(visitor),
        }
    }

    fn deserialize_option<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match &self.0 {
            Edn::Nil => visitor.visit_none(),
            _ => visitor.visit_some(self),
        }
    }

    fn deserialize_newtype_struct<V: Visitor<'de>>(
        self,
        name: &'static str,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        match name {
            KEYWORD_TOKEN => match self.0 {
                Edn::Keyword(key) => visit_cow_str(visitor, key.into_cow()),
                Edn::Str(text) => visit_cow_str(visitor, text),
                other => Err(DeError::TypeMismatch {
                    expected: "keyword or string",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            SYMBOL_TOKEN => match self.0 {
                Edn::Symbol(s) => visit_cow_str(visitor, s.into_cow()),
                other => Err(DeError::TypeMismatch {
                    expected: "symbol",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            SET_TOKEN => match self.0 {
                Edn::Set(s) => visitor.visit_seq(EdnSeqAccess(s.into_iter())),
                other => Err(DeError::TypeMismatch {
                    expected: "set",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            LIST_TOKEN => match self.0 {
                Edn::List(v) => visitor.visit_seq(EdnSeqAccess(v.into_iter())),
                other => Err(DeError::TypeMismatch {
                    expected: "list",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            #[cfg(feature = "bignum")]
            BIGINT_TOKEN => match self.0 {
                Edn::BigInt(n) => visitor.visit_string(n.to_string()),
                other => Err(DeError::TypeMismatch {
                    expected: "bigint",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            #[cfg(feature = "bignum")]
            BIGDECIMAL_TOKEN => match self.0 {
                Edn::BigDecimal(d) => visitor.visit_string(d.as_inner().to_string()),
                other => Err(DeError::TypeMismatch {
                    expected: "bigdecimal",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            },
            VALUE_TOKEN => match self.0 {
                Edn::Keyword(k) => {
                    let carrier = ValueCarrier::new(KEYWORD_TOKEN, ValuePayload::Str(k.into_cow()));
                    visitor.visit_newtype_struct(carrier)
                }
                Edn::Symbol(s) => {
                    let carrier = ValueCarrier::new(SYMBOL_TOKEN, ValuePayload::Str(s.into_cow()));
                    visitor.visit_newtype_struct(carrier)
                }
                Edn::List(v) => {
                    let carrier = ValueCarrier::new(LIST_TOKEN, ValuePayload::List(v));
                    visitor.visit_newtype_struct(carrier)
                }
                Edn::Set(s) => {
                    let carrier = ValueCarrier::new(SET_TOKEN, ValuePayload::Set(s));
                    visitor.visit_newtype_struct(carrier)
                }
                Edn::Tagged(tag, inner) => {
                    let carrier =
                        ValueCarrier::new(TAGGED_TOKEN, ValuePayload::Tagged(tag, *inner));
                    visitor.visit_newtype_struct(carrier)
                }
                #[cfg(feature = "bignum")]
                Edn::BigInt(n) => {
                    let carrier = ValueCarrier::new(
                        BIGINT_TOKEN,
                        ValuePayload::Str(Cow::Owned(n.to_string())),
                    );
                    visitor.visit_newtype_struct(carrier)
                }
                #[cfg(feature = "bignum")]
                Edn::BigDecimal(d) => {
                    let carrier = ValueCarrier::new(
                        BIGDECIMAL_TOKEN,
                        ValuePayload::Str(Cow::Owned(d.as_inner().to_string())),
                    );
                    visitor.visit_newtype_struct(carrier)
                }
                other => EdnDeserializer(other).deserialize_any(visitor),
            },
            _ => visitor.visit_newtype_struct(self),
        }
    }

    fn deserialize_enum<V: Visitor<'de>>(
        self,
        name: &'static str,
        _variants: &'static [&'static str],
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Keyword(k) => {
                visitor.visit_enum(de::value::StrDeserializer::<Self::Error>::new(k.as_str()))
            }
            Edn::Symbol(s) => {
                visitor.visit_enum(de::value::StrDeserializer::<Self::Error>::new(s.as_str()))
            }
            Edn::Str(ref s) => {
                visitor.visit_enum(de::value::StrDeserializer::<Self::Error>::new(s))
            }
            Edn::Map(map) => {
                if map.len() != 1 {
                    return Err(DeError::Custom(format!(
                        "expected single-key map for {name} variant, got {} keys",
                        map.len()
                    ))
                    .into());
                }
                let (key, value) = map.into_iter().next().unwrap();
                let Edn::Keyword(key) = key else {
                    return Err(DeError::TypeMismatch {
                        expected: "keyword",
                        got: key.kind(),
                        path: Vec::new(),
                    }
                    .into());
                };
                visitor.visit_enum(EdnEnumAccess {
                    name: key.into_cow(),
                    variant: EdnVariantAccess::Map(value),
                })
            }
            Edn::Tagged(tag, inner) => visitor.visit_enum(EdnEnumAccess {
                name: tag,
                variant: EdnVariantAccess::Tagged(*inner),
            }),
            other => EdnDeserializer(other).deserialize_any(visitor),
        }
    }

    fn deserialize_map<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Map(m) => visitor.visit_map(EdnMapAccess::new(m)),
            Edn::Nil => visitor.visit_map(EdnMapAccess::new(EdnMap::new())),
            other => Err(DeError::TypeMismatch {
                expected: "map",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        _fields: &'static [&'static str],
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        self.deserialize_map(visitor)
    }

    fn deserialize_unit_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        self.deserialize_unit(visitor)
    }

    fn deserialize_tuple<V: Visitor<'de>>(
        self,
        len: usize,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        let actual = match self.0 {
            Edn::Vector(ref items) | Edn::List(ref items) => items.len(),
            Edn::Set(ref items) => items.len(),
            Edn::Tagged(_, inner) => {
                return EdnDeserializer(*inner).deserialize_tuple(len, visitor)
            }
            _ => return self.deserialize_seq(visitor),
        };
        if actual != len {
            return Err(de::Error::invalid_length(actual, &visitor));
        }
        self.deserialize_seq(visitor)
    }

    fn deserialize_tuple_struct<V: Visitor<'de>>(
        self,
        name: &'static str,
        len: usize,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        if name == TAGGED_TOKEN {
            return match self.0 {
                Edn::Tagged(tag, inner) => visitor.visit_seq(EdnTaggedSeqAccess {
                    tag: Some(tag),
                    inner: Some(*inner),
                }),
                other => Err(DeError::TypeMismatch {
                    expected: "tagged",
                    got: other.kind(),
                    path: Vec::new(),
                }
                .into()),
            };
        }
        self.deserialize_tuple(len, visitor)
    }

    fn deserialize_i8<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = i8::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "i8",
                    path: Vec::new(),
                })?;
                visitor.visit_i8(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_i16<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = i16::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "i16",
                    path: Vec::new(),
                })?;
                visitor.visit_i16(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_i32<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = i32::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "i32",
                    path: Vec::new(),
                })?;
                visitor.visit_i32(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_u8<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = u8::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "u8",
                    path: Vec::new(),
                })?;
                visitor.visit_u8(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_u16<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = u16::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "u16",
                    path: Vec::new(),
                })?;
                visitor.visit_u16(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_u32<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = u32::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "u32",
                    path: Vec::new(),
                })?;
                visitor.visit_u32(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_u64<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Int(i) => {
                let v = u64::try_from(i).map_err(|_| DeError::OutOfRange {
                    value: i.to_string(),
                    target: "u64",
                    path: Vec::new(),
                })?;
                visitor.visit_u64(v)
            }
            other => Err(DeError::TypeMismatch {
                expected: "integer",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_f32<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Float(f) => visitor.visit_f32(f as f32),
            Edn::Int(i) => visitor.visit_f32(i as f32),
            other => Err(DeError::TypeMismatch {
                expected: "number",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_f64<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Float(f) => visitor.visit_f64(f),
            Edn::Int(i) => visitor.visit_f64(i as f64),
            other => Err(DeError::TypeMismatch {
                expected: "number",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn deserialize_string<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        self.deserialize_str(visitor)
    }

    fn deserialize_identifier<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        match self.0 {
            Edn::Keyword(k) => visit_cow_str(visitor, k.into_cow()),
            Edn::Symbol(s) => visit_cow_str(visitor, s.into_cow()),
            Edn::Str(s) => visit_cow_str(visitor, s),
            other => {
                let mut name = String::new();
                write!(name, "{other}").map_err(|_| DeError::Unsupported("unprintable map key"))?;
                visitor.visit_string(name)
            }
        }
    }

    fn deserialize_bytes<V: Visitor<'de>>(self, _visitor: V) -> Result<V::Value, Self::Error> {
        Err(DeError::Unsupported("bytes").into())
    }

    fn deserialize_byte_buf<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        self.deserialize_bytes(visitor)
    }

    ::serde::forward_to_deserialize_any! {
        bool i64 char str unit ignored_any seq
    }
}

struct EdnSeqAccess<I>(I);

impl<'de, I: ExactSizeIterator<Item = Edn<'de>>> SeqAccess<'de> for EdnSeqAccess<I> {
    type Error = EdnError;

    fn next_element_seed<T: DeserializeSeed<'de>>(
        &mut self,
        seed: T,
    ) -> Result<Option<T::Value>, Self::Error> {
        match self.0.next() {
            Some(edn) => seed.deserialize(EdnDeserializer(edn)).map(Some),
            None => Ok(None),
        }
    }

    fn size_hint(&self) -> Option<usize> {
        Some(self.0.len())
    }
}

/// Two-step `SeqAccess` that yields the tag string, then the inner value of
/// an `Edn::Tagged`. Used to deserialize `EdnTagged<T>` via the
/// `serialize_tuple_struct(TAGGED_TOKEN, 2)` protocol.
struct EdnTaggedSeqAccess<'de> {
    tag: Option<Cow<'de, str>>,
    inner: Option<Edn<'de>>,
}

impl<'de> SeqAccess<'de> for EdnTaggedSeqAccess<'de> {
    type Error = EdnError;

    fn next_element_seed<T: DeserializeSeed<'de>>(
        &mut self,
        seed: T,
    ) -> Result<Option<T::Value>, Self::Error> {
        if let Some(tag) = self.tag.take() {
            return seed.deserialize(EdnDeserializer(Edn::Str(tag))).map(Some);
        }
        if let Some(inner) = self.inner.take() {
            return seed.deserialize(EdnDeserializer(inner)).map(Some);
        }
        Ok(None)
    }

    fn size_hint(&self) -> Option<usize> {
        Some(self.tag.is_some() as usize + self.inner.is_some() as usize)
    }
}

struct EdnMapAccess<'de> {
    iter: HashMapIntoIter<Edn<'de>, Edn<'de>>,
    pending_value: Option<Edn<'de>>,
}

impl<'de> EdnMapAccess<'de> {
    fn new(map: EdnMap<'de>) -> Self {
        Self {
            iter: map.into_iter(),
            pending_value: None,
        }
    }
}

impl<'de> MapAccess<'de> for EdnMapAccess<'de> {
    type Error = EdnError;

    fn next_key_seed<K: DeserializeSeed<'de>>(
        &mut self,
        seed: K,
    ) -> Result<Option<K::Value>, Self::Error> {
        match self.iter.next() {
            Some((k, v)) => {
                self.pending_value = Some(v);
                seed.deserialize(EdnDeserializer(k)).map(Some)
            }
            None => Ok(None),
        }
    }

    fn next_value_seed<V: DeserializeSeed<'de>>(
        &mut self,
        seed: V,
    ) -> Result<V::Value, Self::Error> {
        let v = self.pending_value.take().ok_or_else(|| {
            DeError::Custom("next_value_seed called without preceding next_key_seed".into())
        })?;
        seed.deserialize(EdnDeserializer(v))
    }

    fn size_hint(&self) -> Option<usize> {
        Some(self.iter.len())
    }
}

struct EdnEnumAccess<'de> {
    name: Cow<'de, str>,
    variant: EdnVariantAccess<'de>,
}

impl<'de> EnumAccess<'de> for EdnEnumAccess<'de> {
    type Error = EdnError;
    type Variant = EdnVariantAccess<'de>;

    fn variant_seed<V: DeserializeSeed<'de>>(
        self,
        seed: V,
    ) -> Result<(V::Value, Self::Variant), Self::Error> {
        let name = seed.deserialize(de::value::StrDeserializer::<EdnError>::new(&self.name))?;
        Ok((name, self.variant))
    }
}

enum EdnVariantAccess<'de> {
    Map(Edn<'de>),
    Tagged(Edn<'de>),
}

impl<'de> VariantAccess<'de> for EdnVariantAccess<'de> {
    type Error = EdnError;

    fn unit_variant(self) -> Result<(), Self::Error> {
        match self {
            Self::Map(Edn::Nil) | Self::Tagged(Edn::Nil) => Ok(()),
            Self::Map(other) | Self::Tagged(other) => Err(DeError::TypeMismatch {
                expected: "nil",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn newtype_variant_seed<T: DeserializeSeed<'de>>(
        self,
        seed: T,
    ) -> Result<T::Value, Self::Error> {
        match self {
            Self::Map(value) | Self::Tagged(value) => seed.deserialize(EdnDeserializer(value)),
        }
    }

    fn tuple_variant<V: Visitor<'de>>(
        self,
        len: usize,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        match self {
            Self::Map(value @ Edn::Vector(_)) | Self::Tagged(value) => {
                EdnDeserializer(value).deserialize_tuple(len, visitor)
            }
            Self::Map(other) => Err(DeError::TypeMismatch {
                expected: "vector",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
        }
    }

    fn struct_variant<V: Visitor<'de>>(
        self,
        _fields: &'static [&'static str],
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        match self {
            Self::Map(Edn::Map(fields)) => visitor.visit_map(EdnMapAccess::new(fields)),
            Self::Map(other) => Err(DeError::TypeMismatch {
                expected: "map",
                got: other.kind(),
                path: Vec::new(),
            }
            .into()),
            Self::Tagged(value) => EdnDeserializer(value).deserialize_map(visitor),
        }
    }
}

/// Payload variants carried from `EdnDeserializer` to `ValueVisitor` for
/// EDN-specific variants that do not map onto serde's primitive set.
enum ValuePayload<'de> {
    Str(Cow<'de, str>),
    List(EdnSeq<'de>),
    Set(EdnSet<'de>),
    Tagged(Cow<'de, str>, Edn<'de>),
}

struct ValueCarrier<'de> {
    variant: &'static str,
    payload: ValuePayload<'de>,
}

impl<'de> ValueCarrier<'de> {
    fn new(variant: &'static str, payload: ValuePayload<'de>) -> Self {
        Self { variant, payload }
    }
}

impl<'de> Deserializer<'de> for ValueCarrier<'de> {
    type Error = EdnError;

    fn deserialize_any<V: Visitor<'de>>(self, visitor: V) -> Result<V::Value, Self::Error> {
        visitor.visit_enum(ValueCarrierEnumAccess {
            variant: self.variant,
            payload: self.payload,
        })
    }

    ::serde::forward_to_deserialize_any! {
        bool i8 i16 i32 i64 i128 u8 u16 u32 u64 u128 f32 f64 char str string
        bytes byte_buf option unit unit_struct newtype_struct seq tuple
        tuple_struct map struct enum identifier ignored_any
    }
}

struct ValueCarrierEnumAccess<'de> {
    variant: &'static str,
    payload: ValuePayload<'de>,
}

impl<'de> EnumAccess<'de> for ValueCarrierEnumAccess<'de> {
    type Error = EdnError;
    type Variant = ValueCarrierVariantAccess<'de>;

    fn variant_seed<V: DeserializeSeed<'de>>(
        self,
        seed: V,
    ) -> Result<(V::Value, Self::Variant), Self::Error> {
        let variant_name =
            seed.deserialize(de::value::StrDeserializer::<EdnError>::new(self.variant))?;
        Ok((
            variant_name,
            ValueCarrierVariantAccess {
                payload: self.payload,
            },
        ))
    }
}

struct ValueCarrierVariantAccess<'de> {
    payload: ValuePayload<'de>,
}

impl<'de> VariantAccess<'de> for ValueCarrierVariantAccess<'de> {
    type Error = EdnError;

    fn unit_variant(self) -> Result<(), Self::Error> {
        Err(DeError::Unsupported("Value carrier does not support unit variants").into())
    }

    fn newtype_variant_seed<T: DeserializeSeed<'de>>(
        self,
        seed: T,
    ) -> Result<T::Value, Self::Error> {
        match self.payload {
            ValuePayload::Str(s) => seed.deserialize(EdnDeserializer(Edn::Str(s))),
            ValuePayload::List(v) => seed.deserialize(EdnDeserializer(Edn::Vector(v))),
            ValuePayload::Set(s) => seed.deserialize(EdnDeserializer(Edn::Set(s))),
            ValuePayload::Tagged(tag, inner) => {
                let items = vec![Edn::Str(tag), inner];
                seed.deserialize(EdnDeserializer(Edn::Vector(EdnSeq::from(items))))
            }
        }
    }

    fn tuple_variant<V: Visitor<'de>>(
        self,
        _len: usize,
        _visitor: V,
    ) -> Result<V::Value, Self::Error> {
        Err(DeError::Unsupported("Value carrier does not support tuple variants").into())
    }

    fn struct_variant<V: Visitor<'de>>(
        self,
        _fields: &'static [&'static str],
        _visitor: V,
    ) -> Result<V::Value, Self::Error> {
        Err(DeError::Unsupported("Value carrier does not support struct variants").into())
    }
}

struct EdnKeywordVisitor;

impl<'de> Visitor<'de> for EdnKeywordVisitor {
    type Value = EdnKeyword<'static>;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an EDN keyword or a string")
    }

    fn visit_str<E: de::Error>(self, value: &str) -> Result<Self::Value, E> {
        Ok(EdnKeyword::owned(value.to_owned()))
    }

    fn visit_string<E: de::Error>(self, value: String) -> Result<Self::Value, E> {
        Ok(EdnKeyword::owned(value))
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(
        self,
        deserializer: D,
    ) -> Result<Self::Value, D::Error> {
        String::deserialize(deserializer).map(EdnKeyword::owned)
    }
}

impl<'de> Deserialize<'de> for EdnKeyword<'static> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_newtype_struct(KEYWORD_TOKEN, EdnKeywordVisitor)
    }
}

struct EdnSymbolVisitor;

impl<'de> Visitor<'de> for EdnSymbolVisitor {
    type Value = EdnSymbol<'static>;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an EDN symbol")
    }

    fn visit_str<E: de::Error>(self, v: &str) -> Result<EdnSymbol<'static>, E> {
        Ok(EdnSymbol::owned(v.to_string()))
    }

    fn visit_string<E: de::Error>(self, v: String) -> Result<EdnSymbol<'static>, E> {
        Ok(EdnSymbol::owned(v))
    }

    fn visit_borrowed_str<E: de::Error>(self, v: &'de str) -> Result<EdnSymbol<'static>, E> {
        Ok(EdnSymbol::owned(v.to_string()))
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(
        self,
        deserializer: D,
    ) -> Result<EdnSymbol<'static>, D::Error> {
        String::deserialize(deserializer).map(EdnSymbol::owned)
    }
}

impl<'de> Deserialize<'de> for EdnSymbol<'static> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_newtype_struct(SYMBOL_TOKEN, EdnSymbolVisitor)
    }
}

#[cfg(feature = "bignum")]
struct BigDecimalVisitor;

#[cfg(feature = "bignum")]
impl<'de> Visitor<'de> for BigDecimalVisitor {
    type Value = EdnBigDecimal;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an EDN bigdecimal (decimal string)")
    }

    fn visit_str<E: de::Error>(self, v: &str) -> Result<EdnBigDecimal, E> {
        BigDecimal::from_str(v)
            .map(EdnBigDecimal::new)
            .map_err(|e| E::custom(format!("invalid bigdecimal {v:?}: {e}")))
    }

    fn visit_string<E: de::Error>(self, v: String) -> Result<EdnBigDecimal, E> {
        self.visit_str(&v)
    }

    fn visit_borrowed_str<E: de::Error>(self, v: &'de str) -> Result<EdnBigDecimal, E> {
        self.visit_str(v)
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(
        self,
        deserializer: D,
    ) -> Result<EdnBigDecimal, D::Error> {
        String::deserialize(deserializer).and_then(|s| self.visit_string(s))
    }
}

#[cfg(feature = "bignum")]
impl<'de> Deserialize<'de> for EdnBigDecimal {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_newtype_struct(BIGDECIMAL_TOKEN, BigDecimalVisitor)
    }
}

impl de::Error for EdnError {
    fn custom<T: fmt::Display>(msg: T) -> Self {
        EdnError::De(DeError::Custom(msg.to_string()))
    }
}

#[cfg(test)]
mod tests;
