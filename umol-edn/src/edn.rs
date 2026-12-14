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

/// A keyword (`:name` or `:ns/name`). Constructors take the spelling
/// without `:` and preserve it without validation or normalization.
#[derive(Clone, Debug, Eq)]
pub struct EdnKeyword<'a>(Cow<'a, str>);

impl<'a> EdnKeyword<'a> {
    /// Borrow the full keyword name, including any namespace.
    pub fn new(name: &'a str) -> Self {
        EdnKeyword(Cow::Borrowed(name))
    }

    /// Take ownership of the full keyword name.
    pub fn owned(name: String) -> Self {
        EdnKeyword(Cow::Owned(name))
    }

    /// Join the namespace and local name as `ns/name`.
    pub fn namespaced(ns: &str, name: &str) -> Self {
        EdnKeyword(Cow::Owned(format!("{ns}/{name}")))
    }

    /// Return the local name, or the full name if unqualified.
    pub fn name(&self) -> &str {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => &self.0[pos + 1..],
            _ => &self.0,
        }
    }

    /// Return the namespace, or `None` for an unqualified keyword.
    pub fn namespace(&self) -> Option<&str> {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => Some(&self.0[..pos]),
            _ => None,
        }
    }

    /// Borrow the full name without `:`.
    pub fn as_str(&self) -> &str {
        &self.0
    }

    /// Extract the full name, retaining its borrowed or owned storage.
    pub fn into_cow(self) -> Cow<'a, str> {
        self.0
    }

    /// Return a keyword independent of the source, copying only a borrowed name.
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

/// A symbol (`name`, `ns/name` or `/`). Constructors preserve the supplied
/// spelling without validation or normalization.
#[derive(Clone, Debug, Eq)]
pub struct EdnSymbol<'a>(Cow<'a, str>);

impl<'a> EdnSymbol<'a> {
    /// Borrow the full symbol name, including any namespace.
    pub fn new(name: &'a str) -> Self {
        EdnSymbol(Cow::Borrowed(name))
    }

    /// Take ownership of the full symbol name.
    pub fn owned(name: String) -> Self {
        EdnSymbol(Cow::Owned(name))
    }

    /// Join the namespace and local name as `ns/name`.
    pub fn namespaced(ns: &str, name: &str) -> Self {
        EdnSymbol(Cow::Owned(format!("{ns}/{name}")))
    }

    /// Return the local name, or the full name if unqualified. The symbol `/` names itself.
    pub fn name(&self) -> &str {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => &self.0[pos + 1..],
            _ => &self.0,
        }
    }

    /// Return the namespace, or `None` for an unqualified symbol.
    pub fn namespace(&self) -> Option<&str> {
        match self.0.rfind('/') {
            Some(pos) if pos > 0 => Some(&self.0[..pos]),
            _ => None,
        }
    }

    /// Borrow the full name.
    pub fn as_str(&self) -> &str {
        &self.0
    }

    /// Extract the full name, retaining its borrowed or owned storage.
    pub fn into_cow(self) -> Cow<'a, str> {
        self.0
    }

    /// Return a symbol independent of the source, copying only a borrowed name.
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

/// A tree of EDN values. Names and strings can borrow from the input.
/// Collection storage and decoded escapes are owned by the tree.
///
/// String indexing tries a keyword key first, then a string. Integer
/// indexing selects a list or vector element. Both yield `nil` on a miss.
/// Use [`Self::get_keyword`] to distinguish a missing keyword from `nil`.
///
/// # Assumes
///
/// For a text round trip, construct names and payloads that the intended
/// reader accepts with the same meaning. For example, `Edn::symbol("true")`
/// prints as the boolean `true`. Direct construction skips reader checks.
///
/// # Panics
///
/// `Display` returns [`fmt::Error`] for a nonfinite float or a malformed
/// tag name anywhere in the tree. Calling `to_string()` then panics.
///
/// # Semantic properties
///
/// Lists and vectors with the same elements in order compare equal. Numeric
/// variants are distinct. Floats compare by bit pattern for equality, so
/// `-0.0` and `0.0` are distinct keys. Names compare by exact spelling.
///
/// Reading `#inst` requires `jiff` and reading `#uuid` requires `uuid`.
/// The reader preserves the original spelling. For matching tags, valid
/// payloads compare by timestamp or UUID, so equivalent spellings can
/// collide as map keys or set members.
///
/// Direct construction and writing require neither feature. Without the
/// corresponding feature, payloads compare as EDN values. With it, valid
/// payloads sort before malformed ones of the same tag. Malformed payloads
/// and user tag payloads compare structurally. Hashing and borrowed lookup
/// follow the same rules.
#[derive(Clone, Debug, Default)]
pub enum Edn<'a> {
    #[default]
    /// The literal `nil`, also the default value.
    Nil,
    /// The literal `true` or `false`.
    Bool(bool),
    /// A signed 64-bit integer.
    Int(i64),
    #[cfg(feature = "bignum")]
    /// An arbitrary-precision integer, printed with the `N` suffix.
    BigInt(BigInt),
    /// A double-precision float. Text input requires a finite value.
    Float(f64),
    #[cfg(feature = "bignum")]
    /// An arbitrary-precision decimal, printed with the `M` suffix.
    BigDecimal(EdnBigDecimal),
    /// A single Unicode scalar value.
    Char(char),
    /// A string with escapes decoded.
    Str(Cow<'a, str>),
    /// A keyword, printed with a leading `:`.
    Keyword(EdnKeyword<'a>),
    /// A symbol, printed without quotes.
    Symbol(EdnSymbol<'a>),
    /// An ordered sequence printed in parentheses.
    List(EdnSeq<'a>),
    /// An ordered sequence printed in square brackets.
    Vector(EdnSeq<'a>),
    /// Key-value pairs with distinct keys.
    Map(EdnMap<'a>),
    /// Distinct members in unspecified order.
    Set(EdnSet<'a>),
    /// A tag name without `#` and its payload.
    Tagged(Cow<'a, str>, Box<Edn<'a>>),
}

/// Parse one complete form with [`read_string`] and own its data.
///
/// # Errors
///
/// Returns the reading error from [`read_string`].
impl FromStr for Edn<'static> {
    type Err = EdnError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        read_string(s).map(Edn::into_owned)
    }
}

impl<'a> Edn<'a> {
    /// Borrow a keyword name without the leading `:`.
    pub fn keyword(name: &'a str) -> Self {
        Edn::Keyword(EdnKeyword::new(name))
    }

    /// Borrow a symbol name verbatim.
    pub fn symbol(name: &'a str) -> Self {
        Edn::Symbol(EdnSymbol::new(name))
    }

    /// Borrow the contents of a string without interpreting escapes.
    pub fn string(s: &'a str) -> Self {
        Edn::Str(Cow::Borrowed(s))
    }

    /// Whether this value is [`Self::Nil`].
    pub fn is_nil(&self) -> bool {
        matches!(self, Edn::Nil)
    }

    /// Whether this value is [`Self::Bool`].
    pub fn is_bool(&self) -> bool {
        matches!(self, Edn::Bool(_))
    }

    /// Whether this value is [`Self::Int`].
    pub fn is_int(&self) -> bool {
        matches!(self, Edn::Int(_))
    }

    /// Whether this value is [`Self::Float`].
    pub fn is_float(&self) -> bool {
        matches!(self, Edn::Float(_))
    }

    #[cfg(feature = "bignum")]
    /// Whether this value is [`Self::BigInt`].
    pub fn is_bigint(&self) -> bool {
        matches!(self, Edn::BigInt(_))
    }

    #[cfg(feature = "bignum")]
    /// Whether this value is [`Self::BigDecimal`].
    pub fn is_bigdecimal(&self) -> bool {
        matches!(self, Edn::BigDecimal(_))
    }

    /// Whether this value is [`Self::Char`].
    pub fn is_char(&self) -> bool {
        matches!(self, Edn::Char(_))
    }

    /// Whether this value is [`Self::Str`].
    pub fn is_str(&self) -> bool {
        matches!(self, Edn::Str(_))
    }

    /// Whether this value is [`Self::Keyword`].
    pub fn is_keyword(&self) -> bool {
        matches!(self, Edn::Keyword(_))
    }

    /// Whether this value is [`Self::Symbol`].
    pub fn is_symbol(&self) -> bool {
        matches!(self, Edn::Symbol(_))
    }

    /// Whether this value is [`Self::List`].
    pub fn is_list(&self) -> bool {
        matches!(self, Edn::List(_))
    }

    /// Whether this value is [`Self::Vector`].
    pub fn is_vector(&self) -> bool {
        matches!(self, Edn::Vector(_))
    }

    /// Whether this value is [`Self::Map`].
    pub fn is_map(&self) -> bool {
        matches!(self, Edn::Map(_))
    }

    /// Whether this value is [`Self::Set`].
    pub fn is_set(&self) -> bool {
        matches!(self, Edn::Set(_))
    }

    /// Whether this value is [`Self::Tagged`].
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

    /// Return the boolean, or `None` for other variants.
    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Edn::Bool(b) => Some(*b),
            _ => None,
        }
    }

    /// Return the `Int` value, or `None` for other variants.
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Edn::Int(n) => Some(*n),
            _ => None,
        }
    }

    /// Return a float or cast an [`Int`](Self::Int) to `f64`, which can round
    /// large integers. Return `None` for other variants. Native [`crate::FromEdn`]
    /// conversion to `f64` accepts only [`Self::Float`].
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Edn::Float(f) => Some(*f),
            Edn::Int(n) => Some(*n as f64),
            _ => None,
        }
    }

    #[cfg(feature = "bignum")]
    /// Return the arbitrary-precision integer, or `None` for other variants.
    pub fn as_bigint(&self) -> Option<&BigInt> {
        match self {
            Edn::BigInt(n) => Some(n),
            _ => None,
        }
    }

    #[cfg(feature = "bignum")]
    /// Return the decimal with its stored scale, or `None` for other variants.
    pub fn as_bigdecimal(&self) -> Option<&BigDecimal> {
        match self {
            Edn::BigDecimal(d) => Some(d.as_inner()),
            _ => None,
        }
    }

    /// Return the character, or `None` for other variants.
    pub fn as_char(&self) -> Option<char> {
        match self {
            Edn::Char(c) => Some(*c),
            _ => None,
        }
    }

    /// Return the string contents, or `None` for other variants.
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Edn::Str(s) => Some(s),
            _ => None,
        }
    }

    /// Return the keyword, or `None` for other variants.
    pub fn as_keyword(&self) -> Option<&EdnKeyword<'a>> {
        match self {
            Edn::Keyword(k) => Some(k),
            _ => None,
        }
    }

    /// Return the symbol, or `None` for other variants.
    pub fn as_symbol(&self) -> Option<&EdnSymbol<'a>> {
        match self {
            Edn::Symbol(s) => Some(s),
            _ => None,
        }
    }

    /// Return the elements of a list, or `None` for other variants.
    pub fn as_list(&self) -> Option<&[Edn<'a>]> {
        match self {
            Edn::List(v) => Some(v),
            _ => None,
        }
    }

    /// Return the elements of a vector, or `None` for other variants.
    pub fn as_vector(&self) -> Option<&[Edn<'a>]> {
        match self {
            Edn::Vector(v) => Some(v),
            _ => None,
        }
    }

    /// Return the map, or `None` for other variants.
    pub fn as_map(&self) -> Option<&EdnMap<'a>> {
        match self {
            Edn::Map(m) => Some(m),
            _ => None,
        }
    }

    /// Return the set, or `None` for other variants.
    pub fn as_set(&self) -> Option<&EdnSet<'a>> {
        match self {
            Edn::Set(s) => Some(s),
            _ => None,
        }
    }

    /// Return an `Int` that fits in `u8`, or `None` otherwise.
    pub fn as_u8(&self) -> Option<u8> {
        self.as_i64().and_then(|n| u8::try_from(n).ok())
    }

    /// Return an `Int` that fits in `u16`, or `None` otherwise.
    pub fn as_u16(&self) -> Option<u16> {
        self.as_i64().and_then(|n| u16::try_from(n).ok())
    }

    /// Return an `Int` that fits in `u32`, or `None` otherwise.
    pub fn as_u32(&self) -> Option<u32> {
        self.as_i64().and_then(|n| u32::try_from(n).ok())
    }

    /// Return an `Int` that fits in `u64`, or `None` otherwise.
    pub fn as_u64(&self) -> Option<u64> {
        self.as_i64().and_then(|n| u64::try_from(n).ok())
    }

    /// Return an `Int` that fits in `i8`, or `None` otherwise.
    pub fn as_i8(&self) -> Option<i8> {
        self.as_i64().and_then(|n| i8::try_from(n).ok())
    }

    /// Return an `Int` that fits in `i16`, or `None` otherwise.
    pub fn as_i16(&self) -> Option<i16> {
        self.as_i64().and_then(|n| i16::try_from(n).ok())
    }

    /// Return an `Int` that fits in `i32`, or `None` otherwise.
    pub fn as_i32(&self) -> Option<i32> {
        self.as_i64().and_then(|n| i32::try_from(n).ok())
    }

    /// Look up a keyword by name without `:`. Return `None` for an absent
    /// key or a value other than a map.
    pub fn get_keyword(&self, key: &str) -> Option<&Edn<'a>> {
        match self {
            Edn::Map(m) => m.get_ref(EdnKeyRef::keyword(key)),
            _ => None,
        }
    }

    /// Iterate over list or vector elements in order, or set members in
    /// unspecified order. Other variants yield an empty iterator.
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
