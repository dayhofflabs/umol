//! Serde `Serializer` for EDN. The compact path writes directly to a `String`;
//! the tree path builds an `Edn<'static>` so the size-aware formatter can lay
//! it out.
use std::borrow::Cow;
#[cfg(feature = "bignum")]
use std::str::FromStr;

use ::serde::ser::{
    SerializeMap, SerializeSeq, SerializeStruct, SerializeStructVariant, SerializeTuple,
    SerializeTupleStruct, SerializeTupleVariant,
};
use ::serde::{Serialize, Serializer};
#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
use memchr::{memchr2, memchr3};

use crate::collections::{EdnMap, EdnSeq};
#[cfg(feature = "bignum")]
use crate::edn::EdnBigDecimal;
use crate::edn::{Edn, EdnKeyword};
use crate::error::{EdnError, SerError};
use crate::format::{format_char, FormatConfig};
#[cfg(feature = "bignum")]
use crate::serde::{BIGDECIMAL_TOKEN, BIGINT_TOKEN};
use crate::serde::{KEYWORD_TOKEN, LIST_TOKEN, SET_TOKEN, SYMBOL_TOKEN, TAGGED_TOKEN};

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
/// character literal such as `\[`.
pub fn to_string<T: Serialize>(value: &T) -> Result<String, EdnError> {
    let mut ser = EdnSerializer::new();
    value.serialize(&mut ser)?;
    Ok(ser.into_string())
}

/// Serialize a value into an `Edn<'static>` tree.
///
/// Structs and struct variants use borrowed keywords for static field names.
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

/// Serialize a value to a pretty-printed EDN string with default formatting.
pub fn to_string_pretty<T: Serialize>(value: &T) -> Result<String, EdnError> {
    to_string_with(value, &FormatConfig::default())
}

/// Serialize a value to an EDN string formatted with `fmt`. Builds an
/// `Edn<'static>` and lays it out with [`Edn::to_string_with`], so the
/// formatter's width and compaction settings apply uniformly.
pub fn to_string_with<T: Serialize>(value: &T, fmt: &FormatConfig) -> Result<String, EdnError> {
    let edn = to_value(value)?;
    Ok(edn.to_string_with(fmt))
}

/// Serializer that writes compact EDN into a `String`.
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
pub struct EdnTreeSerializer {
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
            return Ok(Edn::Symbol(crate::edn::EdnSymbol::owned(v.to_string())));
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

pub struct TreeSeqSerializer<'a> {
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
                let mut set = crate::collections::EdnSet::new();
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

pub struct TreeVariantSeqSerializer<'a> {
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

pub struct TreeMapSerializer<'a> {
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

pub struct TreeStructSerializer<'a> {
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

pub struct TreeVariantStructSerializer<'a> {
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

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::collections::{BTreeMap, HashMap};

    use ::serde::{Deserialize, Serialize, Serializer};
    use rstest::rstest;

    use crate::de::{from_str, from_value};
    use crate::edn::{Edn, EdnKeyword};
    use crate::ser::{
        to_string, to_string_pretty, to_string_with, to_value, EdnSerializer, EdnTreeSerializer,
    };
    use crate::serde::{DynEdn, EdnTagged};
    use crate::{read_string, FormatConfig};

    #[rstest]
    #[case::true_val(true, "true")]
    #[case::false_val(false, "false")]
    fn test_serialize_bool(#[case] input: bool, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::positive(12i64, "12")]
    #[case::negative(-1i64, "-1")]
    #[case::zero(0i64, "0")]
    fn test_serialize_i64(#[case] input: i64, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::positive(12u64, "12")]
    #[case::zero(0u64, "0")]
    fn test_serialize_u64(#[case] input: u64, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::fractional(2.5f64, "2.5")]
    #[case::one(1.0f64, "1.0")]
    #[case::integer_like(12.0f64, "12.0")]
    fn test_serialize_f64(#[case] input: f64, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::nan(f64::NAN)]
    #[case::inf(f64::INFINITY)]
    #[case::neg_inf(f64::NEG_INFINITY)]
    fn test_serialize_f64_error(#[case] input: f64) {
        assert!(to_string(&input).is_err());
    }

    #[rstest]
    #[case::plain("hello", r#""hello""#)]
    #[case::quotes("with \"quotes\"", r#""with \"quotes\"""#)]
    #[case::newline("line\nbreak", r#""line\nbreak""#)]
    #[case::tab("tab\there", r#""tab\there""#)]
    #[case::carriage_return("a\rb", r#""a\rb""#)]
    #[case::backslash(r"a\b", r#""a\\b""#)]
    fn test_serialize_string(#[case] input: &str, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[test]
    fn test_serialize_none() {
        assert_eq!(to_string(&None::<i64>).unwrap(), "nil");
    }

    #[test]
    fn test_serialize_some() {
        assert_eq!(to_string(&Some(12i64)).unwrap(), "12");
    }

    #[test]
    fn test_serialize_unit() {
        assert_eq!(to_string(&()).unwrap(), "nil");
    }

    #[test]
    fn test_serialize_vec() {
        assert_eq!(to_string(&vec![1, 2, 3]).unwrap(), "[1 2 3]");
    }

    #[test]
    fn test_serialize_empty_vec() {
        assert_eq!(to_string(&Vec::<i64>::new()).unwrap(), "[]");
    }

    #[test]
    fn test_serialize_tuple() {
        assert_eq!(to_string(&(1, 2, 3)).unwrap(), "[1 2 3]");
    }

    #[rstest]
    #[case::vector(r"[\[ 1 \( x \{ :k]")]
    #[case::list(r"(\[ x \( :k \{ 1)")]
    #[case::tagged(r"[#ex/char \[ x]")]
    #[case::nested(r"[[] 1 {} x () :k #{\{} 2]")]
    fn test_to_string_sequence(#[case] input: &str) {
        let value = DynEdn::parse(input).unwrap();
        let text = to_string(&value).unwrap();
        assert_eq!(text, input);
        assert_eq!(&read_string(&text).unwrap(), value.as_edn());
    }

    #[derive(Serialize)]
    struct Run {
        ch: char,
        count: u8,
    }

    #[derive(Serialize)]
    struct CharCount(char, u8);

    #[derive(Serialize)]
    enum Token {
        Pair(char, u8),
        Run { ch: char, count: u8 },
    }

    #[rstest]
    #[case::tuple(('[', 1, '(', Color::Red, '{', 3), r"[\[ 1 \( :red \{ 3]")]
    #[case::strings((1, "", "phenol", "λ🙂", false), r#"[1 "" "phenol" "λ🙂" false]"#)]
    #[case::escapes(("a", "é\t\r\n\\\"例", "b"), r#"["a" "é\t\r\n\\\"例" "b"]"#)]
    #[case::controls((true, "a\0\x08\x0cb", 2), "[true \"a\0\x08\x0cb\" 2]")]
    #[case::string_map(BTreeMap::from([("λ", "a\nb")]), r#"{"λ" "a\nb"}"#)]
    #[case::tuple_struct(CharCount('(', 2), r"[\( 2]")]
    #[case::tuple_variant(Token::Pair('[', 3), r"{:Pair [\[ 3]}")]
    #[case::map(BTreeMap::from([(1, '{'), (2, 'x')]), r"{1 \{ 2 \x}")]
    #[case::keyword_map(
        BTreeMap::from([(EdnKeyword::new("a"), '{'), (EdnKeyword::new("b"), 'x')]),
        r"{:a \{ :b \x}"
    )]
    #[case::record(Run { ch: '{', count: 4 }, r"{:ch \{ :count 4}")]
    #[case::struct_variant(Token::Run { ch: '{', count: 5 }, r"{:Run {:ch \{ :count 5}}")]
    fn test_to_string_separator<T: Serialize>(#[case] value: T, #[case] expected: &str) {
        let text = to_string(&value).unwrap();
        assert_eq!(text, expected);
        assert_eq!(read_string(&text).unwrap(), to_value(&value).unwrap());
    }

    #[derive(Serialize)]
    struct Point {
        x: f64,
        y: f64,
    }

    #[test]
    fn test_serialize_struct() {
        let p = Point { x: 1.0, y: 2.0 };
        assert_eq!(to_string(&p).unwrap(), "{:x 1.0 :y 2.0}");
    }

    #[derive(Serialize)]
    #[serde(rename_all = "lowercase")]
    enum Color {
        Red,
        Green,
        Blue,
    }

    #[rstest]
    #[case::red(Color::Red, ":red")]
    #[case::green(Color::Green, ":green")]
    #[case::blue(Color::Blue, ":blue")]
    fn test_serialize_unit_variant(#[case] input: Color, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[derive(Debug, Deserialize, PartialEq, Serialize)]
    enum Shape {
        Empty,
        Circle(f64),
        Pair(i64, i64),
        Rect {
            w: f64,
            h: f64,
        },
        #[serde(rename = "geom/Group")]
        Group(Vec<Shape>),
    }

    #[rstest]
    #[case::unit(Shape::Empty, ":Empty", ":Empty")]
    #[case::newtype(Shape::Circle(5.0), "{:Circle 5.0}", "{:Circle 5.0}")]
    #[case::tuple(Shape::Pair(1, 2), "{:Pair [1 2]}", "{:Pair [1 2]}")]
    #[case::named(
        Shape::Rect { w: 3.0, h: 4.0 },
        "{:Rect {:w 3.0 :h 4.0}}",
        "{:Rect {:h 4.0 :w 3.0}}"
    )]
    #[case::renamed(
        Shape::Group(vec![Shape::Pair(3, 5), Shape::Circle(2.5), Shape::Empty]),
        "{:geom/Group [{:Pair [3 5]} {:Circle 2.5} :Empty]}",
        "{:geom/Group [{:Pair [3 5]} {:Circle 2.5} :Empty]}"
    )]
    fn test_to_string_variant_roundtrip(
        #[case] value: Shape,
        #[case] compact: &str,
        #[case] pretty: &str,
    ) {
        let text = to_string(&value).unwrap();
        let formatted = to_string_pretty(&value).unwrap();
        let tree = to_value(&value).unwrap();
        assert_eq!(text, compact);
        assert_eq!(formatted, pretty);
        assert_eq!(tree, read_string(compact).unwrap());
        assert_eq!(from_str::<Shape>(&text).unwrap(), value);
        assert_eq!(from_str::<Shape>(&formatted).unwrap(), value);
        assert_eq!(from_value::<Shape>(tree).unwrap(), value);
    }

    #[derive(Serialize)]
    struct Nested {
        point: Point,
        label: String,
    }

    #[test]
    fn test_serialize_nested() {
        let n = Nested {
            point: Point { x: 3.0, y: 4.0 },
            label: "origin".into(),
        };
        assert_eq!(
            to_string(&n).unwrap(),
            r#"{:point {:x 3.0 :y 4.0} :label "origin"}"#,
        );
    }

    #[test]
    fn test_serialize_newtype_struct() {
        #[derive(Serialize)]
        struct Wrapper(i64);
        assert_eq!(to_string(&Wrapper(12)).unwrap(), "12");
    }

    #[test]
    fn test_serialize_map() {
        let mut m = HashMap::new();
        m.insert("a", 1);
        m.insert("b", 2);
        let s = to_string(&m).unwrap();
        assert!(s == r#"{"a" 1 "b" 2}"# || s == r#"{"b" 2 "a" 1}"#);
    }

    #[rstest]
    #[case::positive(7i8, "7")]
    #[case::negative(-1i8, "-1")]
    fn test_serialize_i8(#[case] input: i8, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::positive(300i16, "300")]
    #[case::negative(-300i16, "-300")]
    fn test_serialize_i16(#[case] input: i16, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::large(100000i32, "100000")]
    fn test_serialize_i32(#[case] input: i32, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::small(7u8, "7")]
    #[case::max(255u8, "255")]
    fn test_serialize_u8(#[case] input: u8, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::large(1000u16, "1000")]
    fn test_serialize_u16(#[case] input: u16, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[rstest]
    #[case::large(100000u32, "100000")]
    fn test_serialize_u32(#[case] input: u32, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[test]
    fn test_serialize_f32() {
        let s = to_string(&2.5f32).unwrap();
        assert!(s.starts_with("2.5"));
    }

    #[rstest]
    #[case::ascii('a', "\\a")]
    #[case::newline('\n', "\\newline")]
    #[case::return_char('\r', "\\return")]
    #[case::space(' ', "\\space")]
    #[case::tab('\t', "\\tab")]
    #[case::letter('x', "\\x")]
    #[case::control('\x01', "\\u0001")]
    #[case::del('\x7F', "\\u007F")]
    fn test_serialize_char(#[case] input: char, #[case] expected: &str) {
        assert_eq!(to_string(&input).unwrap(), expected);
    }

    #[test]
    fn test_serialize_bytes_error() {
        use ::serde::Serializer;
        let mut ser = EdnSerializer::new();
        assert!((&mut ser).serialize_bytes(b"data").is_err());
    }

    #[test]
    fn test_serialize_unit_struct() {
        #[derive(Serialize)]
        struct Marker;
        assert_eq!(to_string(&Marker).unwrap(), "nil");
    }

    #[test]
    fn test_serialize_tuple_struct() {
        #[derive(Serialize)]
        struct Pair(i64, i64);
        assert_eq!(to_string(&Pair(3, 4)).unwrap(), "[3 4]");
    }

    #[test]
    fn test_to_value_primitives() {
        assert_eq!(to_value(&true).unwrap(), Edn::Bool(true));
        assert_eq!(to_value(&12i64).unwrap(), Edn::Int(12));
        assert_eq!(to_value(&1.5f64).unwrap(), Edn::Float(1.5));
        assert_eq!(to_value(&None::<i64>).unwrap(), Edn::Nil);
    }

    #[rstest]
    fn test_to_value_struct() {
        let p = Point { x: 1.0, y: 2.0 };
        let edn = to_value(&p).unwrap();
        assert_eq!(edn, read_string("{:x 1.0 :y 2.0}").unwrap());
        for key in edn.as_map().unwrap().keys() {
            let name = key.as_keyword().unwrap().clone().into_cow();
            assert!(matches!(name, Cow::Borrowed("x" | "y")));
        }
    }

    #[test]
    fn test_to_value_keyword_newtype() {
        let kw = EdnKeyword::new("foo");
        let edn = to_value(&kw).unwrap();
        assert_eq!(edn.as_keyword().unwrap().as_str(), "foo");
    }

    #[test]
    fn test_to_value_unit_variant_is_keyword() {
        let edn = to_value(&Color::Red).unwrap();
        assert_eq!(edn.as_keyword().unwrap().as_str(), "red");
    }

    #[rstest]
    fn test_to_string_pretty_struct() {
        let p = Point { x: 1.0, y: 2.0 };
        assert_eq!(to_string_pretty(&p).unwrap(), "{:x 1.0 :y 2.0}");
    }

    #[rstest]
    fn test_to_string_pretty_tag() {
        let values = [EdnTagged::new("ex/ab'", 1)];
        assert_eq!(to_string_pretty(&values).unwrap(), "[#ex/ab' 1]");
        let fmt = FormatConfig {
            line_width: None,
            ..Default::default()
        };
        assert_eq!(to_string_with(&values, &fmt).unwrap(), "[\n  #ex/ab' 1]");
    }

    #[test]
    fn test_to_string_pretty_short_nested_inline() {
        let n = Nested {
            point: Point { x: 3.0, y: 4.0 },
            label: "origin".into(),
        };
        assert_eq!(
            to_string_pretty(&n).unwrap(),
            r#"{:label "origin" :point {:x 3.0 :y 4.0}}"#,
        );
    }

    #[test]
    fn test_to_string_pretty_short_keyword_vec_inline() {
        let v = vec![EdnKeyword::new("a"), EdnKeyword::new("b")];
        assert_eq!(to_string_pretty(&v).unwrap(), "[:a :b]");
    }

    #[test]
    fn test_to_string_pretty_long_vec_wraps() {
        let v: Vec<i64> = (0..50).collect();
        let s = to_string_pretty(&v).unwrap();
        assert!(s.contains('\n'));
    }

    #[rstest]
    fn test_to_string_with_nested() {
        let values = [Point { x: 1.0, y: 2.0 }];
        let fmt = FormatConfig {
            commas: true,
            compact_maps: false,
            ..Default::default()
        };
        assert_eq!(
            to_string_with(&values, &fmt).unwrap(),
            "[\n  {\n    :x 1.0,\n    :y 2.0}]"
        );
    }

    #[rstest]
    fn test_to_string_with_narrow() {
        #[derive(Serialize)]
        struct Molecule {
            atoms: Vec<String>,
            bonds: Vec<(String, String, String)>,
        }

        let mol = Molecule {
            atoms: vec!["C".into(), "O".into(), "H".into()],
            bonds: vec![("0".into(), "1".into(), "single".into())],
        };
        let fmt = FormatConfig {
            line_width: Some(30),
            ..Default::default()
        };
        assert_eq!(
            to_string_with(&mol, &fmt).unwrap(),
            "{\n  :atoms [\"C\" \"O\" \"H\"]\n  :bonds [[\"0\" \"1\" \"single\"]]}"
        );
    }

    /// Pretty-printing serde values must converge with parsing the compact form
    /// and re-formatting the resulting `Edn` tree. This guards against the two
    /// pretty-print paths drifting apart.
    #[test]
    fn test_pretty_path_matches_parse_then_format() {
        #[derive(Serialize)]
        struct Mol {
            atoms: Vec<String>,
            bonds: Vec<(i64, i64, String)>,
            charge: i64,
        }
        let mol = Mol {
            atoms: vec!["C".into(), "O".into(), "H".into()],
            bonds: vec![(0, 1, "single".into()), (1, 2, "double".into())],
            charge: -1,
        };
        let fmt = FormatConfig {
            line_width: Some(30),
            ..Default::default()
        };

        let via_tree = to_string_with(&mol, &fmt).unwrap();

        let compact = to_string(&mol).unwrap();
        let parsed = read_string(&compact).unwrap();
        let via_parse = parsed.to_string_with(&fmt);

        assert_eq!(via_tree, via_parse);
    }

    #[rstest]
    #[case::nan(f64::NAN)]
    #[case::inf(f64::INFINITY)]
    #[case::neg_inf(f64::NEG_INFINITY)]
    fn test_to_value_f64_error(#[case] input: f64) {
        assert!(to_value(&input).is_err());
    }

    #[test]
    fn test_to_value_bytes_error() {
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
        assert!((&mut ser).serialize_bytes(b"data").is_err());
    }

    #[test]
    fn test_to_value_map() {
        let mut m = HashMap::new();
        m.insert("a", 1);
        let edn = to_value(&m).unwrap();
        assert!(edn.is_map());
    }

    #[test]
    fn test_to_value_none() {
        let edn = to_value(&None::<i64>).unwrap();
        assert_eq!(edn, Edn::Nil);
    }

    #[test]
    fn test_to_value_unit_struct() {
        #[derive(Serialize)]
        struct Marker;
        let edn = to_value(&Marker).unwrap();
        assert_eq!(edn, Edn::Nil);
    }

    #[test]
    fn test_to_value_char() {
        let edn = to_value(&'z').unwrap();
        assert_eq!(edn, Edn::Char('z'));
    }

    #[test]
    fn test_to_value_string() {
        let edn = to_value(&"hello").unwrap();
        assert!(edn.is_str());
    }

    #[test]
    fn test_to_value_small_signed_ints() {
        assert_eq!(to_value(&7i8).unwrap(), Edn::Int(7));
        assert_eq!(to_value(&300i16).unwrap(), Edn::Int(300));
        assert_eq!(to_value(&100_000i32).unwrap(), Edn::Int(100_000));
    }

    #[test]
    fn test_to_value_small_unsigned_ints() {
        assert_eq!(to_value(&7u8).unwrap(), Edn::Int(7));
        assert_eq!(to_value(&1000u16).unwrap(), Edn::Int(1000));
        assert_eq!(to_value(&100_000u32).unwrap(), Edn::Int(100_000));
    }

    #[test]
    fn test_to_value_f32() {
        let edn = to_value(&2.5f32).unwrap();
        assert!(matches!(edn, Edn::Float(_)));
    }

    #[test]
    fn test_to_value_tuple() {
        let edn = to_value(&(1i64, 2i64)).unwrap();
        assert!(edn.is_vector());
    }

    #[test]
    fn test_to_value_tuple_struct() {
        #[derive(Serialize)]
        struct Pair(i64, i64);
        let edn = to_value(&Pair(3, 4)).unwrap();
        assert!(edn.is_vector());
    }

    #[test]
    fn test_to_value_newtype_struct() {
        #[derive(Serialize)]
        struct Wrapper(i64);
        let edn = to_value(&Wrapper(12)).unwrap();
        assert_eq!(edn, Edn::Int(12));
    }

    #[test]
    fn test_to_value_some() {
        let edn = to_value(&Some(5i64)).unwrap();
        assert_eq!(edn, Edn::Int(5));
    }

    #[test]
    fn test_to_value_seq() {
        let edn = to_value(&vec![1i64, 2, 3]).unwrap();
        assert!(edn.is_vector());
        assert_eq!(edn.as_vector().unwrap().len(), 3);
    }

    #[test]
    fn test_to_value_symbol() {
        use crate::edn::EdnSymbol;
        let sym = EdnSymbol::new("my-sym");
        let edn = to_value(&sym).unwrap();
        assert_eq!(edn.as_symbol().unwrap().as_str(), "my-sym");
    }

    #[test]
    fn test_to_string_with_custom_width() {
        let v: Vec<i64> = (0..50).collect();
        let fmt = FormatConfig {
            line_width: Some(20),
            ..Default::default()
        };
        let s = to_string_with(&v, &fmt).unwrap();
        assert!(s.contains('\n'));
    }

    #[test]
    fn test_serialize_compact_set() {
        use crate::set::EdnHashSet;
        let s: EdnHashSet<i64> = [1, 2, 3].into_iter().collect();
        let out = to_string(&s).unwrap();
        assert!(out.starts_with("#{"));
        assert!(out.ends_with('}'));
    }

    #[test]
    fn test_serialize_compact_list() {
        use crate::list::EdnList;
        let l = EdnList(vec![1i64, 2, 3]);
        let out = to_string(&l).unwrap();
        assert!(out.starts_with('('));
        assert!(out.ends_with(')'));
    }

    #[rstest]
    fn test_to_string_tagged() {
        let tagged = EdnTagged::new("myns/thing", vec![1i64, 2]);
        assert_eq!(to_string(&tagged).unwrap(), "#myns/thing [1 2]");
    }

    #[test]
    fn test_to_value_set() {
        use crate::set::EdnHashSet;
        let s: EdnHashSet<i64> = [1, 2].into_iter().collect();
        let edn = to_value(&s).unwrap();
        assert!(edn.is_set());
    }

    #[test]
    fn test_to_value_list() {
        use crate::list::EdnList;
        let l = EdnList(vec![1i64, 2]);
        let edn = to_value(&l).unwrap();
        assert!(matches!(edn, Edn::List(_)));
    }

    #[rstest]
    fn test_to_value_tagged() {
        let tagged = EdnTagged::new("myns/thing", 7i64);
        assert_eq!(
            to_value(&tagged).unwrap(),
            Edn::Tagged("myns/thing".into(), Box::new(Edn::Int(7)))
        );
    }
}
