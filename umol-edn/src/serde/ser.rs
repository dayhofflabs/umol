//! Serde output writes compact text directly or builds a tree for layout.
use std::borrow::Cow;
use std::fmt;
#[cfg(feature = "bignum")]
use std::str::FromStr;

use ::serde::ser::{
    self, SerializeMap, SerializeSeq, SerializeStruct, SerializeStructVariant, SerializeTuple,
    SerializeTupleStruct, SerializeTupleVariant,
};
use ::serde::{Serialize, Serializer};
#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
use memchr::{memchr2, memchr3};

#[cfg(feature = "bignum")]
use super::{BIGDECIMAL_TOKEN, BIGINT_TOKEN};
use super::{KEYWORD_TOKEN, LIST_TOKEN, SET_TOKEN, SYMBOL_TOKEN, TAGGED_TOKEN};
#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::edn::{Edn, EdnKeyword, EdnSymbol};
use crate::error::{EdnError, SerError};
use crate::format::{format_char, FormatConfig};

fn integer_from_u64(value: u64) -> Result<i64, EdnError> {
    i64::try_from(value).map_err(|_| {
        SerError::OutOfRange {
            value: value.to_string(),
            target: "i64",
        }
        .into()
    })
}

/// Serialize a value to a compact EDN string.
///
/// A space separates adjacent collection members, including after a
/// character literal such as `\[`. This writes directly to a string in
/// serialization order, without collecting a tree.
///
/// # Errors
///
/// Returns [`EdnError::Ser`] for nonfinite floats, `u64` values above
/// `i64::MAX`, unsupported representations such as bytes, or an error
/// reported by the value's `Serialize` implementation.
pub fn to_string<T: Serialize>(value: &T) -> Result<String, EdnError> {
    let mut ser = EdnSerializer::new();
    value.serialize(&mut ser)?;
    Ok(ser.into_string())
}

/// Serialize a value into an `Edn<'static>` tree.
///
/// Structs and struct variants use borrowed keywords for static field names.
/// Equal keys or set members can merge during [collection conversion](crate::serde).
///
/// # Errors
///
/// Returns [`EdnError::Ser`] for values that cannot be serialized to EDN,
/// including the [compact writer's errors](to_string).
///
/// # Panics
///
/// Panics if a custom `Serialize` implementation writes a map value
/// without first supplying its key.
pub fn to_value<T: Serialize>(value: &T) -> Result<Edn<'static>, EdnError> {
    let mut ser = EdnTreeSerializer {
        keyword_mode: false,
        symbol_mode: false,
        set_mode: false,
        list_mode: false,
        #[cfg(feature = "bignum")]
        bigint_mode: false,
        #[cfg(feature = "bignum")]
        bigdec_mode: false,
    };
    value.serialize(&mut ser)
}

/// Build a tree with [`to_value`] and render it using the default [`FormatConfig`].
///
/// # Errors
///
/// Propagates [`to_value`] errors, including [`SerError::UnsupportedFloat`].
///
/// # Panics
///
/// A custom map serializer must pair each value with a key as in [`to_value`].
pub fn to_string_pretty<T: Serialize>(value: &T) -> Result<String, EdnError> {
    to_string_with(value, &FormatConfig::default())
}

/// Serialize a value to an EDN string formatted with `fmt`. Builds an
/// `Edn<'static>` and lays it out with [`Edn::to_string_with`], so the
/// formatter's width and compaction settings apply uniformly.
///
/// # Assumes
///
/// Supply [`FormatConfig`] separators that keep adjacent tokens distinct.
///
/// # Errors
///
/// Propagates [`to_value`] errors, including [`SerError::UnsupportedFloat`].
///
/// # Panics
///
/// A custom map serializer must pair each value with a key as in [`to_value`].
pub fn to_string_with<T: Serialize>(value: &T, fmt: &FormatConfig) -> Result<String, EdnError> {
    let edn = to_value(value)?;
    Ok(edn.to_string_with(fmt))
}

/// Serializer that writes compact EDN into a `String`.
///
/// # Assumes
///
/// For one EDN value, perform one successful top-level serialization per
/// buffer. Repeated calls append without separators. Writing `1` then `2`
/// gives `12`. [`Self::into_string`] also returns partial output after errors.
///
/// # Panics
///
/// Ending a sequence, tuple or tuple struct without opening one panics.
pub struct EdnSerializer {
    output: String,
    /// Byte after the latest opening delimiter. Closing even an empty
    /// nested container advances the output past this position.
    content_start: usize,
    keyword_mode: bool,
    symbol_mode: bool,
    set_mode: bool,
    list_mode: bool,
    /// When set, the next `serialize_str` writes the inner string raw and
    /// appends `'N'` (EDN bigint suffix).
    #[cfg(feature = "bignum")]
    bigint_mode: bool,
    /// When set, the next `serialize_str` writes the inner string raw and
    /// appends `'M'` (EDN bigdecimal suffix).
    #[cfg(feature = "bignum")]
    bigdec_mode: bool,
    /// Tracks the active state of a tagged tuple-struct (`#tag value`) being
    /// serialized via `serialize_tuple_struct(TAGGED_TOKEN, 2)`.
    tagged_state: TaggedState,
    /// Closing delimiters for sequences, tuples and tuple structs.
    /// Tagged tuple structs use `'\0'` for no closing delimiter.
    close_stack: Vec<char>,
}

/// Position within a tagged tuple-struct serialization.
#[derive(Clone, Copy, PartialEq, Eq)]
enum TaggedState {
    None,
    ExpectingTag,
    ExpectingValue,
}

impl EdnSerializer {
    /// Create a compact serializer with an empty output buffer.
    pub fn new() -> Self {
        Self {
            output: String::new(),
            content_start: 0,
            keyword_mode: false,
            symbol_mode: false,
            set_mode: false,
            list_mode: false,
            #[cfg(feature = "bignum")]
            bigint_mode: false,
            #[cfg(feature = "bignum")]
            bigdec_mode: false,
            tagged_state: TaggedState::None,
            close_stack: Vec::new(),
        }
    }

    /// Consume the serializer and return its output without copying it.
    ///
    /// After a serialization error the string can contain partial EDN.
    pub fn into_string(self) -> String {
        self.output
    }

    fn start_container(&mut self, opening: &str) {
        self.output.push_str(opening);
        self.content_start = self.output.len();
    }

    fn write_separator(&mut self) {
        if self.output.len() != self.content_start {
            self.output.push(' ');
        }
    }

    fn start_variant(&mut self, name: &str) {
        self.output += "{:";
        self.output += name;
        self.output.push(' ');
    }
}

impl Default for EdnSerializer {
    fn default() -> Self {
        Self::new()
    }
}

fn write_escaped_str(out: &mut String, s: &str) {
    let bytes = s.as_bytes();
    if memchr3(b'\n', b'\r', b'\t', bytes).is_none() && memchr2(b'"', b'\\', bytes).is_none() {
        out.reserve(s.len() + 2);
        out.push('"');
        out.push_str(s);
        out.push('"');
        return;
    }
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            _ => out.push(c),
        }
    }
    out.push('"');
}

impl Serializer for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;
    type SerializeSeq = Self;
    type SerializeTuple = Self;
    type SerializeTupleStruct = Self;
    type SerializeTupleVariant = Self;
    type SerializeMap = Self;
    type SerializeStruct = Self;
    type SerializeStructVariant = Self;

    fn serialize_bool(self, v: bool) -> Result<(), Self::Error> {
        self.output += if v { "true" } else { "false" };
        Ok(())
    }

    fn serialize_i8(self, v: i8) -> Result<(), Self::Error> {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i16(self, v: i16) -> Result<(), Self::Error> {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i32(self, v: i32) -> Result<(), Self::Error> {
        self.serialize_i64(i64::from(v))
    }
    fn serialize_i64(self, v: i64) -> Result<(), Self::Error> {
        let mut buf = itoa::Buffer::new();
        self.output.push_str(buf.format(v));
        Ok(())
    }

    fn serialize_u8(self, v: u8) -> Result<(), Self::Error> {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u16(self, v: u16) -> Result<(), Self::Error> {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u32(self, v: u32) -> Result<(), Self::Error> {
        self.serialize_u64(u64::from(v))
    }
    fn serialize_u64(self, v: u64) -> Result<(), Self::Error> {
        self.serialize_i64(integer_from_u64(v)?)
    }

    fn serialize_f32(self, v: f32) -> Result<(), Self::Error> {
        self.serialize_f64(f64::from(v))
    }
    fn serialize_f64(self, v: f64) -> Result<(), Self::Error> {
        if v.is_nan() || v.is_infinite() {
            return Err(SerError::UnsupportedFloat("NaN or Infinity").into());
        }
        let mut buf = zmij::Buffer::new();
        let s = buf.format_finite(v);
        self.output.push_str(s);
        if !s.contains('.') && !s.contains('e') && !s.contains('E') {
            self.output.push_str(".0");
        }
        Ok(())
    }

    fn serialize_char(self, v: char) -> Result<(), Self::Error> {
        format_char(&mut self.output, v).unwrap();
        Ok(())
    }

    fn serialize_str(self, v: &str) -> Result<(), Self::Error> {
        if self.keyword_mode {
            self.keyword_mode = false;
            self.output.push(':');
            self.output += v;
        } else if self.symbol_mode {
            self.symbol_mode = false;
            self.output += v;
        } else {
            #[cfg(feature = "bignum")]
            if self.bigint_mode {
                self.bigint_mode = false;
                self.output += v;
                self.output.push('N');
                return Ok(());
            }
            #[cfg(feature = "bignum")]
            if self.bigdec_mode {
                self.bigdec_mode = false;
                self.output += v;
                self.output.push('M');
                return Ok(());
            }
            write_escaped_str(&mut self.output, v);
        }
        Ok(())
    }

    fn serialize_bytes(self, _v: &[u8]) -> Result<(), Self::Error> {
        Err(SerError::Unsupported("bytes").into())
    }

    fn serialize_none(self) -> Result<(), Self::Error> {
        self.output += "nil";
        Ok(())
    }

    fn serialize_some<T: ?Sized + Serialize>(self, value: &T) -> Result<(), Self::Error> {
        value.serialize(self)
    }

    fn serialize_unit(self) -> Result<(), Self::Error> {
        self.output += "nil";
        Ok(())
    }

    fn serialize_unit_struct(self, _name: &'static str) -> Result<(), Self::Error> {
        self.serialize_unit()
    }

    fn serialize_unit_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
    ) -> Result<(), Self::Error> {
        self.output.push(':');
        self.output += variant;
        Ok(())
    }

    fn serialize_newtype_struct<T: ?Sized + Serialize>(
        self,
        name: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        #[cfg(feature = "bignum")]
        {
            if name == BIGINT_TOKEN {
                self.bigint_mode = true;
                let result = value.serialize(&mut *self);
                self.bigint_mode = false;
                return result;
            }
            if name == BIGDECIMAL_TOKEN {
                self.bigdec_mode = true;
                let result = value.serialize(&mut *self);
                self.bigdec_mode = false;
                return result;
            }
        }
        match name {
            KEYWORD_TOKEN => {
                self.keyword_mode = true;
                let result = value.serialize(&mut *self);
                self.keyword_mode = false;
                result
            }
            SYMBOL_TOKEN => {
                self.symbol_mode = true;
                let result = value.serialize(&mut *self);
                self.symbol_mode = false;
                result
            }
            SET_TOKEN => {
                self.set_mode = true;
                let result = value.serialize(&mut *self);
                self.set_mode = false;
                result
            }
            LIST_TOKEN => {
                self.list_mode = true;
                let result = value.serialize(&mut *self);
                self.list_mode = false;
                result
            }
            _ => value.serialize(self),
        }
    }

    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        self.start_variant(variant);
        value.serialize(&mut *self)?;
        self.output.push('}');
        Ok(())
    }

    fn serialize_seq(self, _len: Option<usize>) -> Result<Self::SerializeSeq, Self::Error> {
        if self.set_mode {
            self.set_mode = false;
            self.start_container("#{");
            self.close_stack.push('}');
        } else if self.list_mode {
            self.list_mode = false;
            self.start_container("(");
            self.close_stack.push(')');
        } else {
            self.start_container("[");
            self.close_stack.push(']');
        }
        Ok(self)
    }

    fn serialize_tuple(self, _len: usize) -> Result<Self::SerializeTuple, Self::Error> {
        self.start_container("[");
        self.close_stack.push(']');
        Ok(self)
    }

    fn serialize_tuple_struct(
        self,
        name: &'static str,
        len: usize,
    ) -> Result<Self::SerializeTupleStruct, Self::Error> {
        if name == TAGGED_TOKEN {
            self.output.push('#');
            self.tagged_state = TaggedState::ExpectingTag;
            self.close_stack.push('\0');
            Ok(self)
        } else {
            self.serialize_tuple(len)
        }
    }

    fn serialize_tuple_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        _len: usize,
    ) -> Result<Self::SerializeTupleVariant, Self::Error> {
        self.start_variant(variant);
        self.start_container("[");
        Ok(self)
    }

    fn serialize_map(self, _len: Option<usize>) -> Result<Self::SerializeMap, Self::Error> {
        self.start_container("{");
        Ok(self)
    }

    fn serialize_struct(
        self,
        _name: &'static str,
        len: usize,
    ) -> Result<Self::SerializeStruct, Self::Error> {
        self.serialize_map(Some(len))
    }

    fn serialize_struct_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        _len: usize,
    ) -> Result<Self::SerializeStructVariant, Self::Error> {
        self.start_variant(variant);
        self.start_container("{");
        Ok(self)
    }
}

impl SerializeSeq for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        self.write_separator();
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        let close = self
            .close_stack
            .pop()
            .expect("SerializeSeq::end without matching open");
        self.output.push(close);
        Ok(())
    }
}

impl SerializeTuple for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        self.write_separator();
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        let close = self
            .close_stack
            .pop()
            .expect("SerializeTuple::end without matching open");
        self.output.push(close);
        Ok(())
    }
}

impl SerializeTupleStruct for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        match self.tagged_state {
            TaggedState::ExpectingTag => {
                self.symbol_mode = true;
                value.serialize(&mut **self)?;
                self.symbol_mode = false;
                self.output.push(' ');
                self.tagged_state = TaggedState::ExpectingValue;
                Ok(())
            }
            TaggedState::ExpectingValue => {
                let result = value.serialize(&mut **self);
                self.tagged_state = TaggedState::None;
                result
            }
            TaggedState::None => {
                self.write_separator();
                value.serialize(&mut **self)
            }
        }
    }

    fn end(self) -> Result<(), Self::Error> {
        let close = self
            .close_stack
            .pop()
            .expect("SerializeTupleStruct::end without matching open");
        if close != '\0' {
            self.output.push(close);
        }
        Ok(())
    }
}

impl SerializeTupleVariant for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        self.write_separator();
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        self.output += "]}";
        Ok(())
    }
}

impl SerializeMap for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_key<T: ?Sized + Serialize>(&mut self, key: &T) -> Result<(), Self::Error> {
        self.write_separator();
        key.serialize(&mut **self)
    }

    fn serialize_value<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        self.output.push(' ');
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        self.output.push('}');
        Ok(())
    }
}

impl SerializeStruct for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        key: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        self.write_separator();
        self.output.push(':');
        self.output += key;
        self.output.push(' ');
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        self.output.push('}');
        Ok(())
    }
}

impl SerializeStructVariant for &mut EdnSerializer {
    type Ok = ();
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        key: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        self.write_separator();
        self.output.push(':');
        self.output += key;
        self.output.push(' ');
        value.serialize(&mut **self)
    }

    fn end(self) -> Result<(), Self::Error> {
        self.output += "}}";
        Ok(())
    }
}

/// Serializer that materializes a value as an `Edn<'static>` so the size-aware
/// formatter can lay it out. Used by `to_value`, `to_string_pretty`, and
/// `to_string_with`.
struct EdnTreeSerializer {
    keyword_mode: bool,
    symbol_mode: bool,
    set_mode: bool,
    list_mode: bool,
    #[cfg(feature = "bignum")]
    bigint_mode: bool,
    #[cfg(feature = "bignum")]
    bigdec_mode: bool,
}

/// Sequence shape requested by the next `serialize_seq` call. Driven by the
/// wrapper-token modes set on `EdnTreeSerializer`.
#[derive(Clone, Copy)]
enum SeqKind {
    Vector,
    Set,
    List,
    /// Tagged tuple struct: first element is the tag (serialized as a
    /// symbol), second is the inner value. Produces `Edn::Tagged`.
    Tagged,
}

fn nan_or_inf_error() -> EdnError {
    SerError::UnsupportedFloat("NaN or Infinity").into()
}

fn variant_map(variant: &'static str, value: Edn<'static>) -> Edn<'static> {
    Edn::Map([(Edn::keyword(variant), value)].into_iter().collect())
}

impl<'a> Serializer for &'a mut EdnTreeSerializer {
    type Ok = Edn<'static>;
    type Error = EdnError;
    type SerializeSeq = TreeSeqSerializer<'a>;
    type SerializeTuple = TreeSeqSerializer<'a>;
    type SerializeTupleStruct = TreeSeqSerializer<'a>;
    type SerializeTupleVariant = TreeVariantSeqSerializer<'a>;
    type SerializeMap = TreeMapSerializer<'a>;
    type SerializeStruct = TreeStructSerializer<'a>;
    type SerializeStructVariant = TreeVariantStructSerializer<'a>;

    fn serialize_bool(self, v: bool) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Bool(v))
    }

    fn serialize_i8(self, v: i8) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_i16(self, v: i16) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_i32(self, v: i32) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_i64(self, v: i64) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(v))
    }

    fn serialize_u8(self, v: u8) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_u16(self, v: u16) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_u32(self, v: u32) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Int(i64::from(v)))
    }
    fn serialize_u64(self, v: u64) -> Result<Self::Ok, Self::Error> {
        integer_from_u64(v).map(Edn::Int)
    }

    fn serialize_f32(self, v: f32) -> Result<Self::Ok, Self::Error> {
        self.serialize_f64(f64::from(v))
    }
    fn serialize_f64(self, v: f64) -> Result<Self::Ok, Self::Error> {
        if v.is_nan() || v.is_infinite() {
            return Err(nan_or_inf_error());
        }
        Ok(Edn::Float(v))
    }

    fn serialize_char(self, v: char) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Char(v))
    }

    fn serialize_str(self, v: &str) -> Result<Self::Ok, Self::Error> {
        if self.keyword_mode {
            self.keyword_mode = false;
            return Ok(Edn::Keyword(EdnKeyword::owned(v.to_string())));
        }
        if self.symbol_mode {
            self.symbol_mode = false;
            return Ok(Edn::Symbol(EdnSymbol::owned(v.to_string())));
        }
        #[cfg(feature = "bignum")]
        if self.bigint_mode {
            self.bigint_mode = false;
            return num_bigint::BigInt::from_str(v)
                .map(Edn::BigInt)
                .map_err(|e| SerError::Custom(format!("invalid bigint {v:?}: {e}")).into());
        }
        #[cfg(feature = "bignum")]
        if self.bigdec_mode {
            self.bigdec_mode = false;
            return BigDecimal::from_str(v)
                .map(|d| Edn::BigDecimal(EdnBigDecimal::new(d)))
                .map_err(|e| SerError::Custom(format!("invalid bigdecimal {v:?}: {e}")).into());
        }
        Ok(Edn::Str(Cow::Owned(v.to_string())))
    }

    fn serialize_bytes(self, _v: &[u8]) -> Result<Self::Ok, Self::Error> {
        Err(SerError::Unsupported("bytes").into())
    }

    fn serialize_none(self) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Nil)
    }

    fn serialize_some<T: ?Sized + Serialize>(self, value: &T) -> Result<Self::Ok, Self::Error> {
        value.serialize(self)
    }

    fn serialize_unit(self) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Nil)
    }

    fn serialize_unit_struct(self, _name: &'static str) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Nil)
    }

    fn serialize_unit_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
    ) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::keyword(variant))
    }

    fn serialize_newtype_struct<T: ?Sized + Serialize>(
        self,
        name: &'static str,
        value: &T,
    ) -> Result<Self::Ok, Self::Error> {
        #[cfg(feature = "bignum")]
        {
            if name == BIGINT_TOKEN {
                self.bigint_mode = true;
                let result = value.serialize(&mut *self);
                self.bigint_mode = false;
                return result;
            }
            if name == BIGDECIMAL_TOKEN {
                self.bigdec_mode = true;
                let result = value.serialize(&mut *self);
                self.bigdec_mode = false;
                return result;
            }
        }
        match name {
            KEYWORD_TOKEN => {
                self.keyword_mode = true;
                let result = value.serialize(&mut *self);
                self.keyword_mode = false;
                result
            }
            SYMBOL_TOKEN => {
                self.symbol_mode = true;
                let result = value.serialize(&mut *self);
                self.symbol_mode = false;
                result
            }
            SET_TOKEN => {
                self.set_mode = true;
                let result = value.serialize(&mut *self);
                self.set_mode = false;
                result
            }
            LIST_TOKEN => {
                self.list_mode = true;
                let result = value.serialize(&mut *self);
                self.list_mode = false;
                result
            }
            _ => value.serialize(self),
        }
    }

    fn serialize_newtype_variant<T: ?Sized + Serialize>(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        value: &T,
    ) -> Result<Self::Ok, Self::Error> {
        Ok(variant_map(variant, value.serialize(self)?))
    }

    fn serialize_seq(self, len: Option<usize>) -> Result<Self::SerializeSeq, Self::Error> {
        let kind = if self.set_mode {
            self.set_mode = false;
            SeqKind::Set
        } else if self.list_mode {
            self.list_mode = false;
            SeqKind::List
        } else {
            SeqKind::Vector
        };
        Ok(TreeSeqSerializer {
            ser: self,
            items: Vec::with_capacity(len.unwrap_or(0)),
            kind,
        })
    }

    fn serialize_tuple(self, len: usize) -> Result<Self::SerializeTuple, Self::Error> {
        Ok(TreeSeqSerializer {
            ser: self,
            items: Vec::with_capacity(len),
            kind: SeqKind::Vector,
        })
    }

    fn serialize_tuple_struct(
        self,
        name: &'static str,
        len: usize,
    ) -> Result<Self::SerializeTupleStruct, Self::Error> {
        let kind = if name == TAGGED_TOKEN {
            SeqKind::Tagged
        } else {
            SeqKind::Vector
        };
        Ok(TreeSeqSerializer {
            ser: self,
            items: Vec::with_capacity(len),
            kind,
        })
    }

    fn serialize_tuple_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        len: usize,
    ) -> Result<Self::SerializeTupleVariant, Self::Error> {
        Ok(TreeVariantSeqSerializer {
            ser: self,
            variant,
            items: Vec::with_capacity(len),
        })
    }

    fn serialize_map(self, len: Option<usize>) -> Result<Self::SerializeMap, Self::Error> {
        Ok(TreeMapSerializer {
            ser: self,
            map: EdnMap::with_capacity(len.unwrap_or(0)),
            next_key: None,
        })
    }

    fn serialize_struct(
        self,
        _name: &'static str,
        len: usize,
    ) -> Result<Self::SerializeStruct, Self::Error> {
        Ok(TreeStructSerializer {
            ser: self,
            map: EdnMap::with_capacity(len),
        })
    }

    fn serialize_struct_variant(
        self,
        _name: &'static str,
        _variant_index: u32,
        variant: &'static str,
        len: usize,
    ) -> Result<Self::SerializeStructVariant, Self::Error> {
        Ok(TreeVariantStructSerializer {
            ser: self,
            variant,
            map: EdnMap::with_capacity(len),
        })
    }
}

struct TreeSeqSerializer<'a> {
    ser: &'a mut EdnTreeSerializer,
    items: Vec<Edn<'static>>,
    kind: SeqKind,
}

impl TreeSeqSerializer<'_> {
    fn finish(self) -> Result<Edn<'static>, EdnError> {
        match self.kind {
            SeqKind::Vector => Ok(Edn::Vector(EdnSeq::from(self.items))),
            SeqKind::List => Ok(Edn::List(EdnSeq::from(self.items))),
            SeqKind::Set => {
                let mut set = EdnSet::new();
                for item in self.items {
                    set.insert(item);
                }
                Ok(Edn::Set(set))
            }
            SeqKind::Tagged => {
                let mut iter = self.items.into_iter();
                let tag = match iter.next() {
                    Some(Edn::Symbol(s)) => s.into_cow().into_owned(),
                    Some(other) => {
                        return Err(SerError::Custom(format!(
                            "tagged literal tag must be a symbol, got {other:?}"
                        ))
                        .into());
                    }
                    None => {
                        return Err(
                            SerError::Custom("tagged literal missing tag".to_string()).into()
                        );
                    }
                };
                let inner = iter
                    .next()
                    .ok_or_else(|| SerError::Custom("tagged literal missing value".to_string()))?;
                Ok(Edn::Tagged(Cow::Owned(tag), Box::new(inner)))
            }
        }
    }
}

impl SerializeSeq for TreeSeqSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        let v = value.serialize(&mut *self.ser)?;
        self.items.push(v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        self.finish()
    }
}

impl SerializeTuple for TreeSeqSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_element<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        let v = value.serialize(&mut *self.ser)?;
        self.items.push(v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        self.finish()
    }
}

impl SerializeTupleStruct for TreeSeqSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        if matches!(self.kind, SeqKind::Tagged) && self.items.is_empty() {
            self.ser.symbol_mode = true;
            let v = value.serialize(&mut *self.ser)?;
            self.ser.symbol_mode = false;
            self.items.push(v);
        } else {
            let v = value.serialize(&mut *self.ser)?;
            self.items.push(v);
        }
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        self.finish()
    }
}

struct TreeVariantSeqSerializer<'a> {
    ser: &'a mut EdnTreeSerializer,
    variant: &'static str,
    items: Vec<Edn<'static>>,
}

impl SerializeTupleVariant for TreeVariantSeqSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        let v = value.serialize(&mut *self.ser)?;
        self.items.push(v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        Ok(variant_map(self.variant, Edn::Vector(self.items.into())))
    }
}

struct TreeMapSerializer<'a> {
    ser: &'a mut EdnTreeSerializer,
    map: EdnMap<'static>,
    next_key: Option<Edn<'static>>,
}

impl SerializeMap for TreeMapSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_key<T: ?Sized + Serialize>(&mut self, key: &T) -> Result<(), Self::Error> {
        self.next_key = Some(key.serialize(&mut *self.ser)?);
        Ok(())
    }

    fn serialize_value<T: ?Sized + Serialize>(&mut self, value: &T) -> Result<(), Self::Error> {
        let key = self
            .next_key
            .take()
            .expect("serialize_value called without serialize_key");
        let v = value.serialize(&mut *self.ser)?;
        self.map.insert(key, v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Map(self.map))
    }
}

struct TreeStructSerializer<'a> {
    ser: &'a mut EdnTreeSerializer,
    map: EdnMap<'static>,
}

impl SerializeStruct for TreeStructSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        key: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        let v = value.serialize(&mut *self.ser)?;
        self.map.insert(Edn::keyword(key), v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        Ok(Edn::Map(self.map))
    }
}

struct TreeVariantStructSerializer<'a> {
    ser: &'a mut EdnTreeSerializer,
    variant: &'static str,
    map: EdnMap<'static>,
}

impl SerializeStructVariant for TreeVariantStructSerializer<'_> {
    type Ok = Edn<'static>;
    type Error = EdnError;

    fn serialize_field<T: ?Sized + Serialize>(
        &mut self,
        key: &'static str,
        value: &T,
    ) -> Result<(), Self::Error> {
        let v = value.serialize(&mut *self.ser)?;
        self.map.insert(Edn::keyword(key), v);
        Ok(())
    }

    fn end(self) -> Result<Self::Ok, Self::Error> {
        Ok(variant_map(self.variant, Edn::Map(self.map)))
    }
}

impl Serialize for EdnKeyword<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_newtype_struct(KEYWORD_TOKEN, self.as_str())
    }
}

impl Serialize for EdnSymbol<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_newtype_struct(SYMBOL_TOKEN, self.as_str())
    }
}

#[cfg(feature = "bignum")]
impl Serialize for EdnBigDecimal {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_newtype_struct(BIGDECIMAL_TOKEN, &self.as_inner().to_string())
    }
}

impl ser::Error for EdnError {
    fn custom<T: fmt::Display>(msg: T) -> Self {
        EdnError::Ser(SerError::Custom(msg.to_string()))
    }
}

#[cfg(test)]
mod tests;
