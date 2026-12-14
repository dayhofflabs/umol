//! Core EDN value type, Keyword, Symbol.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::convert::identity;
use std::hash::{Hash, Hasher};
use std::ops::{Deref, Index};
use std::str::FromStr;
use std::{fmt, iter};

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
use hashbrown::Equivalent;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;

#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::collections::{EdnKeyRef, EdnMap, EdnSeq, EdnSet};
use crate::error::EdnError;
use crate::read_string;
use crate::tags::TagKey;

/// A keyword value (`:name` or `:ns/name`).
#[derive(Clone, Debug, Eq)]
pub struct EdnKeyword<'a>(Cow<'a, str>);

impl<'a> EdnKeyword<'a> {
    pub fn new(name: &'a str) -> Self {
        EdnKeyword(Cow::Borrowed(name))
    }

    pub fn owned(name: String) -> Self {
        EdnKeyword(Cow::Owned(name))
    }

    pub fn namespaced(ns: &str, name: &str) -> Self {
        EdnKeyword(Cow::Owned(format!("{ns}/{name}")))
    }

    pub fn name(&self) -> &str {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => &self.0[pos + 1..],
            _ => &self.0,
        }
    }

    pub fn namespace(&self) -> Option<&str> {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => Some(&self.0[..pos]),
            _ => None,
        }
    }

    pub fn as_str(&self) -> &str {
        &self.0
    }

    pub fn into_cow(self) -> Cow<'a, str> {
        self.0
    }

    pub fn into_owned(self) -> EdnKeyword<'static> {
        EdnKeyword(Cow::Owned(self.0.into_owned()))
    }
}

impl PartialEq for EdnKeyword<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

impl PartialOrd for EdnKeyword<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnKeyword<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.cmp(&other.0)
    }
}

impl Hash for EdnKeyword<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash(state);
    }
}

impl fmt::Display for EdnKeyword<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, ":{}", self.0)
    }
}

impl Deref for EdnKeyword<'_> {
    type Target = str;
    fn deref(&self) -> &str {
        &self.0
    }
}

impl AsRef<str> for EdnKeyword<'_> {
    fn as_ref(&self) -> &str {
        &self.0
    }
}

impl From<String> for EdnKeyword<'static> {
    fn from(s: String) -> Self {
        EdnKeyword(Cow::Owned(s))
    }
}

impl<'a> From<&'a str> for EdnKeyword<'a> {
    fn from(s: &'a str) -> Self {
        EdnKeyword(Cow::Borrowed(s))
    }
}

/// A symbol value (`name` or `ns/name`).
#[derive(Clone, Debug, Eq)]
pub struct EdnSymbol<'a>(Cow<'a, str>);

impl<'a> EdnSymbol<'a> {
    pub fn new(name: &'a str) -> Self {
        EdnSymbol(Cow::Borrowed(name))
    }

    pub fn owned(name: String) -> Self {
        EdnSymbol(Cow::Owned(name))
    }

    pub fn namespaced(ns: &str, name: &str) -> Self {
        EdnSymbol(Cow::Owned(format!("{ns}/{name}")))
    }

    pub fn name(&self) -> &str {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => &self.0[pos + 1..],
            _ => &self.0,
        }
    }

    pub fn namespace(&self) -> Option<&str> {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => Some(&self.0[..pos]),
            _ => None,
        }
    }

    pub fn as_str(&self) -> &str {
        &self.0
    }

    pub fn into_cow(self) -> Cow<'a, str> {
        self.0
    }

    pub fn into_owned(self) -> EdnSymbol<'static> {
        EdnSymbol(Cow::Owned(self.0.into_owned()))
    }
}

impl PartialEq for EdnSymbol<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

impl PartialOrd for EdnSymbol<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnSymbol<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.cmp(&other.0)
    }
}

impl Hash for EdnSymbol<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash(state);
    }
}

impl fmt::Display for EdnSymbol<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl Deref for EdnSymbol<'_> {
    type Target = str;
    fn deref(&self) -> &str {
        &self.0
    }
}

impl AsRef<str> for EdnSymbol<'_> {
    fn as_ref(&self) -> &str {
        &self.0
    }
}

impl From<String> for EdnSymbol<'static> {
    fn from(s: String) -> Self {
        EdnSymbol(Cow::Owned(s))
    }
}

impl<'a> From<&'a str> for EdnSymbol<'a> {
    fn from(s: &'a str) -> Self {
        EdnSymbol(Cow::Borrowed(s))
    }
}

/// Discriminant for cross-variant comparison. List and Vector share the same
/// ordinal: the EDN spec defines sequence equality across container types.
fn variant_ord(v: &Edn<'_>) -> u8 {
    match v {
        Edn::Nil => 0,
        Edn::Bool(_) => 1,
        Edn::Int(_) => 2,
        #[cfg(feature = "bignum")]
        Edn::BigInt(_) => 3,
        Edn::Float(_) => 4,
        #[cfg(feature = "bignum")]
        Edn::BigDecimal(_) => 5,
        Edn::Char(_) => 6,
        Edn::Str(_) => 7,
        Edn::Keyword(_) => 8,
        Edn::Symbol(_) => 9,
        Edn::List(_) | Edn::Vector(_) => 10,
        Edn::Map(_) => 11,
        Edn::Set(_) => 12,
        Edn::Tagged(_, _) => 13,
    }
}

/// An EDN value.
///
/// # Semantic properties
///
/// Tagged values retain their payloads. For equal tags, valid `#inst` strings
/// compare by timestamp with `jiff`, and valid `#uuid` strings compare by
/// UUID with `uuid`. All other payloads compare as EDN values. For a given
/// tag, valid interpreted values sort before malformed payloads constructed
/// in Rust. Hashing and borrowed lookup use the same equality rules.
#[derive(Clone, Debug, Default)]
pub enum Edn<'a> {
    #[default]
    Nil,
    Bool(bool),
    Int(i64),
    #[cfg(feature = "bignum")]
    BigInt(BigInt),
    Float(f64),
    #[cfg(feature = "bignum")]
    BigDecimal(EdnBigDecimal),
    Char(char),
    Str(Cow<'a, str>),
    Keyword(EdnKeyword<'a>),
    Symbol(EdnSymbol<'a>),
    List(EdnSeq<'a>),
    Vector(EdnSeq<'a>),
    Map(EdnMap<'a>),
    Set(EdnSet<'a>),
    Tagged(Cow<'a, str>, Box<Edn<'a>>),
}

impl FromStr for Edn<'static> {
    type Err = EdnError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        read_string(s).map(Edn::into_owned)
    }
}

impl<'a> Edn<'a> {
    pub fn keyword(name: &'a str) -> Self {
        Edn::Keyword(EdnKeyword::new(name))
    }

    pub fn symbol(name: &'a str) -> Self {
        Edn::Symbol(EdnSymbol::new(name))
    }

    pub fn string(s: &'a str) -> Self {
        Edn::Str(Cow::Borrowed(s))
    }

    pub fn is_nil(&self) -> bool {
        matches!(self, Edn::Nil)
    }

    pub fn is_bool(&self) -> bool {
        matches!(self, Edn::Bool(_))
    }

    pub fn is_int(&self) -> bool {
        matches!(self, Edn::Int(_))
    }

    pub fn is_float(&self) -> bool {
        matches!(self, Edn::Float(_))
    }

    #[cfg(feature = "bignum")]
    pub fn is_bigint(&self) -> bool {
        matches!(self, Edn::BigInt(_))
    }

    #[cfg(feature = "bignum")]
    pub fn is_bigdecimal(&self) -> bool {
        matches!(self, Edn::BigDecimal(_))
    }

    pub fn is_char(&self) -> bool {
        matches!(self, Edn::Char(_))
    }

    pub fn is_str(&self) -> bool {
        matches!(self, Edn::Str(_))
    }

    pub fn is_keyword(&self) -> bool {
        matches!(self, Edn::Keyword(_))
    }

    pub fn is_symbol(&self) -> bool {
        matches!(self, Edn::Symbol(_))
    }

    pub fn is_list(&self) -> bool {
        matches!(self, Edn::List(_))
    }

    pub fn is_vector(&self) -> bool {
        matches!(self, Edn::Vector(_))
    }

    pub fn is_map(&self) -> bool {
        matches!(self, Edn::Map(_))
    }

    pub fn is_set(&self) -> bool {
        matches!(self, Edn::Set(_))
    }

    pub fn is_tagged(&self) -> bool {
        matches!(self, Edn::Tagged(_, _))
    }

    /// Short discriminator string for the variant. Used by `FromEdn` impls
    /// in `TypeMismatch` error messages.
    pub fn kind(&self) -> &'static str {
        match self {
            Edn::Nil => "nil",
            Edn::Bool(_) => "bool",
            Edn::Int(_) => "int",
            #[cfg(feature = "bignum")]
            Edn::BigInt(_) => "bigint",
            Edn::Float(_) => "float",
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(_) => "bigdecimal",
            Edn::Char(_) => "char",
            Edn::Str(_) => "string",
            Edn::Keyword(_) => "keyword",
            Edn::Symbol(_) => "symbol",
            Edn::List(_) => "list",
            Edn::Vector(_) => "vector",
            Edn::Map(_) => "map",
            Edn::Set(_) => "set",
            Edn::Tagged(_, _) => "tagged",
        }
    }

    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Edn::Bool(b) => Some(*b),
            _ => None,
        }
    }

    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Edn::Int(n) => Some(*n),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Edn::Float(f) => Some(*f),
            Edn::Int(n) => Some(*n as f64),
            _ => None,
        }
    }

    #[cfg(feature = "bignum")]
    pub fn as_bigint(&self) -> Option<&BigInt> {
        match self {
            Edn::BigInt(n) => Some(n),
            _ => None,
        }
    }

    #[cfg(feature = "bignum")]
    pub fn as_bigdecimal(&self) -> Option<&BigDecimal> {
        match self {
            Edn::BigDecimal(d) => Some(d.as_inner()),
            _ => None,
        }
    }

    pub fn as_char(&self) -> Option<char> {
        match self {
            Edn::Char(c) => Some(*c),
            _ => None,
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Edn::Str(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_keyword(&self) -> Option<&EdnKeyword<'a>> {
        match self {
            Edn::Keyword(k) => Some(k),
            _ => None,
        }
    }

    pub fn as_symbol(&self) -> Option<&EdnSymbol<'a>> {
        match self {
            Edn::Symbol(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_list(&self) -> Option<&[Edn<'a>]> {
        match self {
            Edn::List(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_vector(&self) -> Option<&[Edn<'a>]> {
        match self {
            Edn::Vector(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_map(&self) -> Option<&EdnMap<'a>> {
        match self {
            Edn::Map(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_set(&self) -> Option<&EdnSet<'a>> {
        match self {
            Edn::Set(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_u8(&self) -> Option<u8> {
        self.as_i64().and_then(|n| u8::try_from(n).ok())
    }

    pub fn as_u16(&self) -> Option<u16> {
        self.as_i64().and_then(|n| u16::try_from(n).ok())
    }

    pub fn as_u32(&self) -> Option<u32> {
        self.as_i64().and_then(|n| u32::try_from(n).ok())
    }

    pub fn as_u64(&self) -> Option<u64> {
        self.as_i64().and_then(|n| u64::try_from(n).ok())
    }

    pub fn as_i8(&self) -> Option<i8> {
        self.as_i64().and_then(|n| i8::try_from(n).ok())
    }

    pub fn as_i16(&self) -> Option<i16> {
        self.as_i64().and_then(|n| i16::try_from(n).ok())
    }

    pub fn as_i32(&self) -> Option<i32> {
        self.as_i64().and_then(|n| i32::try_from(n).ok())
    }

    /// Look up a keyword in a map by its string name.
    pub fn get_keyword(&self, key: &str) -> Option<&Edn<'a>> {
        match self {
            Edn::Map(m) => m.get_ref(EdnKeyRef::keyword(key)),
            _ => None,
        }
    }

    /// Iterate over elements of a vector, list, or set.
    pub fn iter(&self) -> Box<dyn Iterator<Item = &Edn<'a>> + '_> {
        match self {
            Edn::Vector(v) | Edn::List(v) => Box::new(v.iter()),
            Edn::Set(s) => Box::new(s.iter()),
            _ => Box::new(iter::empty()),
        }
    }

    /// Materialize any borrowed data, returning `Edn<'static>`.
    pub fn into_owned(self) -> Edn<'static> {
        match self {
            Edn::Nil => Edn::Nil,
            Edn::Bool(b) => Edn::Bool(b),
            Edn::Int(n) => Edn::Int(n),
            Edn::Float(f) => Edn::Float(f),
            Edn::Char(c) => Edn::Char(c),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => Edn::BigInt(n),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => Edn::BigDecimal(d),
            Edn::Str(s) => Edn::Str(Cow::Owned(s.into_owned())),
            Edn::Keyword(k) => Edn::Keyword(k.into_owned()),
            Edn::Symbol(s) => Edn::Symbol(s.into_owned()),
            Edn::List(v) => Edn::List(v.into_owned()),
            Edn::Vector(v) => Edn::Vector(v.into_owned()),
            Edn::Map(m) => Edn::Map(m.into_owned()),
            Edn::Set(s) => Edn::Set(s.into_owned()),
            Edn::Tagged(tag, inner) => {
                Edn::Tagged(Cow::Owned(tag.into_owned()), Box::new(inner.into_owned()))
            }
        }
    }
}

// Manual PartialEq: use f64::total_cmp for Float
impl PartialEq for Edn<'_> {
    fn eq(&self, other: &Self) -> bool {
        if variant_ord(self) != variant_ord(other) {
            return false;
        }
        match (self, other) {
            (Edn::Nil, Edn::Nil) => true,
            (Edn::Bool(a), Edn::Bool(b)) => a == b,
            (Edn::Int(a), Edn::Int(b)) => a == b,
            #[cfg(feature = "bignum")]
            (Edn::BigInt(a), Edn::BigInt(b)) => a == b,
            (Edn::Float(a), Edn::Float(b)) => a.to_bits() == b.to_bits(),
            #[cfg(feature = "bignum")]
            (Edn::BigDecimal(a), Edn::BigDecimal(b)) => a == b,
            (Edn::Char(a), Edn::Char(b)) => a == b,
            (Edn::Str(a), Edn::Str(b)) => a == b,
            (Edn::Keyword(a), Edn::Keyword(b)) => a == b,
            (Edn::Symbol(a), Edn::Symbol(b)) => a == b,
            (Edn::List(a) | Edn::Vector(a), Edn::List(b) | Edn::Vector(b)) => a == b,
            (Edn::Map(a), Edn::Map(b)) => a == b,
            (Edn::Set(a), Edn::Set(b)) => a == b,
            (Edn::Tagged(tag, payload), Edn::Tagged(..)) => {
                EdnKeyRef::Tagged(tag, payload).equivalent(other)
            }
            _ => {
                debug_assert!(false, "variant_ord should prevent cross-variant pairing");
                false
            }
        }
    }
}

impl Eq for Edn<'_> {}

impl PartialOrd for Edn<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Edn<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        let d = variant_ord(self).cmp(&variant_ord(other));
        if d != Ordering::Equal {
            return d;
        }
        match (self, other) {
            (Edn::Nil, Edn::Nil) => Ordering::Equal,
            (Edn::Bool(a), Edn::Bool(b)) => a.cmp(b),
            (Edn::Int(a), Edn::Int(b)) => a.cmp(b),
            #[cfg(feature = "bignum")]
            (Edn::BigInt(a), Edn::BigInt(b)) => a.cmp(b),
            (Edn::Float(a), Edn::Float(b)) => a.total_cmp(b),
            #[cfg(feature = "bignum")]
            (Edn::BigDecimal(a), Edn::BigDecimal(b)) => a.cmp(b),
            (Edn::Char(a), Edn::Char(b)) => a.cmp(b),
            (Edn::Str(a), Edn::Str(b)) => a.cmp(b),
            (Edn::Keyword(a), Edn::Keyword(b)) => a.cmp(b),
            (Edn::Symbol(a), Edn::Symbol(b)) => a.cmp(b),
            (Edn::List(a) | Edn::Vector(a), Edn::List(b) | Edn::Vector(b)) => a.cmp(b),
            (Edn::Map(a), Edn::Map(b)) => a.cmp(b),
            (Edn::Set(a), Edn::Set(b)) => a.cmp(b),
            (Edn::Tagged(ta, va), Edn::Tagged(tb, vb)) => ta
                .cmp(tb)
                .then_with(|| TagKey::new(ta, va, identity).cmp(&TagKey::new(tb, vb, identity))),
            _ => {
                debug_assert!(false, "variant_ord should prevent cross-variant pairing");
                Ordering::Equal
            }
        }
    }
}

impl Hash for Edn<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        variant_ord(self).hash(state);
        match self {
            Edn::Nil => {}
            Edn::Bool(b) => b.hash(state),
            Edn::Int(n) => n.hash(state),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => n.hash(state),
            Edn::Float(f) => f.to_bits().hash(state),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => d.hash(state),
            Edn::Char(c) => c.hash(state),
            Edn::Str(s) => s.hash(state),
            Edn::Keyword(k) => k.hash(state),
            Edn::Symbol(s) => s.hash(state),
            Edn::List(v) | Edn::Vector(v) => v.hash(state),
            Edn::Map(m) => m.hash(state),
            Edn::Set(s) => s.hash(state),
            Edn::Tagged(tag, inner) => {
                tag.hash(state);
                TagKey::new(tag, inner, identity).hash(state);
            }
        }
    }
}

/// Sentinel used as the fallback return value for infallible indexing.
///
/// Has `'static` lifetime so `&EDN_NIL` coerces to `&Edn<'a>` for any `'a`.
const EDN_NIL: Edn<'static> = Edn::Nil;

/// Look up a value in a map by string key. Tries keyword `:key` first, then string `"key"`.
/// Returns `&Edn::Nil` for missing keys or non-map values.
impl<'a> Index<&str> for Edn<'a> {
    type Output = Edn<'a>;

    fn index(&self, key: &str) -> &Edn<'a> {
        let Edn::Map(m) = self else { return &EDN_NIL };
        if let Some(v) = m.get_ref(EdnKeyRef::Keyword(key)) {
            return v;
        }
        m.get_ref(EdnKeyRef::Str(key)).unwrap_or(&EDN_NIL)
    }
}

/// Look up an element in a vector or list by position.
/// Returns `&Edn::Nil` for out-of-bounds indices or non-sequence values.
impl<'a> Index<usize> for Edn<'a> {
    type Output = Edn<'a>;

    fn index(&self, i: usize) -> &Edn<'a> {
        match self {
            Edn::Vector(v) | Edn::List(v) => v.get(i).unwrap_or(&EDN_NIL),
            _ => &EDN_NIL,
        }
    }
}

#[cfg(test)]
mod tests;
