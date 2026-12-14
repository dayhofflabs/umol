//! EDN collection newtypes: EdnMap, EdnSet, EdnSeq, and the EdnMapHelper reader.

use std::cmp::Ordering;
use std::convert::identity;
use std::fmt::Write;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::ops::Deref;
use std::slice::Iter as SliceIter;
use std::vec::IntoIter as VecIntoIter;

use hashbrown::hash_map::{IntoIter as HashMapIntoIter, Iter as HashMapIter};
use hashbrown::hash_set::{IntoIter as HashSetIntoIter, Iter as HashSetIter};
use hashbrown::{HashMap, HashSet};

#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::edn::Edn;
use crate::error::DeError;
use crate::tags::TagKey;
use crate::traits::FromEdn;

/// Borrowed key representation for looking up values in [`EdnMap`] and [`EdnSet`]
/// without constructing an owned [`Edn`] or matching its lifetime parameter.
/// Lookup follows [`Edn`] equality, including equality between lists and vectors.
pub enum EdnKeyRef<'k> {
    /// The literal `nil`.
    Nil,
    /// A boolean.
    Bool(bool),
    /// A signed 64-bit integer.
    Int(i64),
    /// A float matched by its bit pattern.
    Float(f64),
    /// A Unicode scalar value.
    Char(char),
    /// String contents.
    Str(&'k str),
    /// A full keyword name without `:`.
    Keyword(&'k str),
    /// A full symbol name.
    Symbol(&'k str),
    /// List elements in order.
    List(&'k [Edn<'k>]),
    /// Vector elements in order.
    Vector(&'k [Edn<'k>]),
    /// A map matched by its entries.
    Map(&'k EdnMap<'k>),
    /// A set matched by its members.
    Set(&'k EdnSet<'k>),
    /// A tag name without `#` and the payload.
    Tagged(&'k str, &'k Edn<'k>),
    #[cfg(feature = "bignum")]
    /// An arbitrary-precision integer.
    BigInt(&'k num_bigint::BigInt),
    #[cfg(feature = "bignum")]
    /// A decimal matched by numeric value.
    BigDecimal(&'k EdnBigDecimal),
}

impl<'k> EdnKeyRef<'k> {
    /// Use the full keyword name without `:` as a key.
    pub fn keyword(s: &'k str) -> Self {
        Self::Keyword(s)
    }

    /// Use the full symbol name as a key.
    pub fn symbol(s: &'k str) -> Self {
        Self::Symbol(s)
    }

    /// Use the string contents as a key, distinct from a keyword or symbol.
    pub fn str_(s: &'k str) -> Self {
        Self::Str(s)
    }
}

impl<'k> From<&'k Edn<'k>> for EdnKeyRef<'k> {
    fn from(edn: &'k Edn<'k>) -> Self {
        match edn {
            Edn::Nil => Self::Nil,
            Edn::Bool(b) => Self::Bool(*b),
            Edn::Int(n) => Self::Int(*n),
            Edn::Float(f) => Self::Float(*f),
            Edn::Char(c) => Self::Char(*c),
            Edn::Str(s) => Self::Str(s),
            Edn::Keyword(k) => Self::Keyword(k.as_str()),
            Edn::Symbol(s) => Self::Symbol(s.as_str()),
            Edn::List(v) => Self::List(v),
            Edn::Vector(v) => Self::Vector(v),
            Edn::Map(m) => Self::Map(m),
            Edn::Set(s) => Self::Set(s),
            Edn::Tagged(tag, inner) => Self::Tagged(tag, inner),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => Self::BigInt(n),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => Self::BigDecimal(d),
        }
    }
}

/// Discriminant byte, must match `variant_ord` in `edn.rs` exactly.
fn key_ref_variant_ord(k: &EdnKeyRef<'_>) -> u8 {
    match k {
        EdnKeyRef::Nil => 0,
        EdnKeyRef::Bool(_) => 1,
        EdnKeyRef::Int(_) => 2,
        #[cfg(feature = "bignum")]
        EdnKeyRef::BigInt(_) => 3,
        EdnKeyRef::Float(_) => 4,
        #[cfg(feature = "bignum")]
        EdnKeyRef::BigDecimal(_) => 5,
        EdnKeyRef::Char(_) => 6,
        EdnKeyRef::Str(_) => 7,
        EdnKeyRef::Keyword(_) => 8,
        EdnKeyRef::Symbol(_) => 9,
        EdnKeyRef::List(_) | EdnKeyRef::Vector(_) => 10,
        EdnKeyRef::Map(_) => 11,
        EdnKeyRef::Set(_) => 12,
        EdnKeyRef::Tagged(_, _) => 13,
    }
}

impl Hash for EdnKeyRef<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        key_ref_variant_ord(self).hash(state);
        match self {
            Self::Nil => {}
            Self::Bool(b) => b.hash(state),
            Self::Int(n) => n.hash(state),
            #[cfg(feature = "bignum")]
            Self::BigInt(n) => n.hash(state),
            Self::Float(f) => f.to_bits().hash(state),
            #[cfg(feature = "bignum")]
            Self::BigDecimal(d) => d.hash(state),
            Self::Char(c) => c.hash(state),
            Self::Str(s) => s.hash(state),
            Self::Keyword(s) => s.hash(state),
            Self::Symbol(s) => s.hash(state),
            Self::List(v) | Self::Vector(v) => {
                v.len().hash(state);
                for item in *v {
                    item.hash(state);
                }
            }
            Self::Map(m) => m.hash(state),
            Self::Set(s) => s.hash(state),
            Self::Tagged(tag, inner) => {
                tag.hash(state);
                TagKey::new(tag, inner, identity).hash(state);
            }
        }
    }
}

impl hashbrown::Equivalent<Edn<'_>> for EdnKeyRef<'_> {
    fn equivalent(&self, other: &Edn<'_>) -> bool {
        match (self, other) {
            (Self::Nil, Edn::Nil) => true,
            (Self::Bool(a), Edn::Bool(b)) => a == b,
            (Self::Int(a), Edn::Int(b)) => a == b,
            #[cfg(feature = "bignum")]
            (Self::BigInt(a), Edn::BigInt(b)) => *a == b,
            (Self::Float(a), Edn::Float(b)) => a.to_bits() == b.to_bits(),
            #[cfg(feature = "bignum")]
            (Self::BigDecimal(a), Edn::BigDecimal(b)) => *a == b,
            (Self::Char(a), Edn::Char(b)) => a == b,
            (Self::Str(a), Edn::Str(b)) => *a == &**b,
            (Self::Keyword(a), Edn::Keyword(b)) => *a == b.as_str(),
            (Self::Symbol(a), Edn::Symbol(b)) => *a == b.as_str(),
            (Self::List(a) | Self::Vector(a), Edn::List(b) | Edn::Vector(b)) => *a == &**b,
            (Self::Map(a), Edn::Map(b)) => *a == b,
            (Self::Set(a), Edn::Set(b)) => *a == b,
            (Self::Tagged(ta, va), Edn::Tagged(tb, vb)) => {
                *ta == tb.as_ref()
                    && (matches!((*va, vb.as_ref()), (Edn::Str(a), Edn::Str(b)) if a == b)
                        || TagKey::new(ta, va, identity) == TagKey::new(tb, vb, identity))
            }
            _ => false,
        }
    }
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum EdnSortKey<'a> {
    Scalar(&'a Edn<'a>),
    Sequence(Vec<Self>),
    Map(Vec<(Self, Self)>),
    Set(Vec<Self>),
    Tagged(&'a str, TagKey<Box<Self>>),
}

impl<'a> EdnSortKey<'a> {
    fn new(value: &'a Edn<'a>) -> Self {
        match value {
            Edn::List(items) | Edn::Vector(items) => {
                Self::Sequence(items.iter().map(Self::new).collect())
            }
            Edn::Map(map) => Self::from_map(map),
            Edn::Set(set) => Self::from_set(set),
            Edn::Tagged(tag, value) => {
                Self::Tagged(tag, TagKey::new(tag, value, |v| Box::new(Self::new(v))))
            }
            Edn::Nil
            | Edn::Bool(_)
            | Edn::Int(_)
            | Edn::Float(_)
            | Edn::Char(_)
            | Edn::Str(_)
            | Edn::Keyword(_)
            | Edn::Symbol(_) => Self::Scalar(value),
            #[cfg(feature = "bignum")]
            Edn::BigInt(_) | Edn::BigDecimal(_) => Self::Scalar(value),
        }
    }

    fn from_map(map: &'a EdnMap<'a>) -> Self {
        let mut entries: Vec<_> = map
            .iter()
            .map(|(key, value)| (Self::new(key), Self::new(value)))
            .collect();
        entries.sort();
        Self::Map(entries)
    }

    fn from_set(set: &'a EdnSet<'a>) -> Self {
        let mut items: Vec<_> = set.iter().map(Self::new).collect();
        items.sort();
        Self::Set(items)
    }
}

pub(crate) fn sort_by_edn<'a, T>(items: &mut [T], key: impl Fn(&T) -> &'a Edn<'a>) {
    #[cfg(any(feature = "jiff", feature = "uuid"))]
    if items.iter().any(|item| {
        matches!(key(item), Edn::Tagged(tag, _) if
            (cfg!(feature = "jiff") && tag == "inst") || (cfg!(feature = "uuid") && tag == "uuid"))
    }) {
        items.sort_by_cached_key(|item| EdnSortKey::new(key(item)));
        return;
    }
    items.sort_by_key(key);
}

/// An unordered map of EDN values.
///
/// # Semantic properties
///
/// Equality and hashing ignore entry order. Ordering compares key-sorted entries
/// lexicographically, comparing each key before its value.
#[derive(Clone, Debug)]
pub struct EdnMap<'a>(HashMap<Edn<'a>, Edn<'a>>);

impl<'a> EdnMap<'a> {
    /// Create an empty map.
    pub fn new() -> Self {
        Self(HashMap::new())
    }

    /// Create an empty map with room for at least `cap` entries.
    ///
    /// # Panics
    ///
    /// Panics if the requested capacity overflows the allocation size.
    pub fn with_capacity(cap: usize) -> Self {
        Self(HashMap::with_capacity(cap))
    }

    /// Insert a pair and return `None` for a new key. For an equal key,
    /// retain the stored key and return its previous value.
    pub fn insert(&mut self, key: Edn<'a>, value: Edn<'a>) -> Option<Edn<'a>> {
        self.0.insert(key, value)
    }

    /// Remove the entry and return its value, or `None` if the key is absent.
    pub fn remove(&mut self, key: &Edn<'a>) -> Option<Edn<'a>> {
        self.0.remove(key)
    }

    /// Borrow the value for `key`, or return `None` if absent.
    pub fn get(&self, key: &Edn<'a>) -> Option<&Edn<'a>> {
        self.0.get(key)
    }

    /// Whether the map contains a key equal to `key`.
    pub fn contains_key(&self, key: &Edn<'a>) -> bool {
        self.0.contains_key(key)
    }

    /// Look up a borrowed key, returning `None` if absent.
    pub fn get_ref(&self, key: EdnKeyRef<'_>) -> Option<&Edn<'a>> {
        self.0.get(&key)
    }

    /// Look up a keyword name without `:`, returning `None` if absent.
    pub fn get_keyword(&self, name: &str) -> Option<&Edn<'a>> {
        self.get_ref(EdnKeyRef::Keyword(name))
    }

    /// Look up a string key, returning `None` if absent.
    pub fn get_str(&self, key: &str) -> Option<&Edn<'a>> {
        self.get_ref(EdnKeyRef::Str(key))
    }

    /// Whether the borrowed key matches an entry.
    pub fn contains_ref(&self, key: EdnKeyRef<'_>) -> bool {
        self.0.contains_key(&key)
    }

    /// Return the number of entries.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the map has no entries.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Borrow key-value pairs in unspecified order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&Edn<'a>, &Edn<'a>)> {
        self.0.iter()
    }

    /// Borrow keys in unspecified order.
    pub fn keys(&self) -> impl ExactSizeIterator<Item = &Edn<'a>> {
        self.0.keys()
    }

    /// Borrow values in unspecified order.
    pub fn values(&self) -> impl ExactSizeIterator<Item = &Edn<'a>> {
        self.0.values()
    }

    /// Own all borrowed data in the keys and values.
    pub fn into_owned(self) -> EdnMap<'static> {
        EdnMap(
            self.0
                .into_iter()
                .map(|(k, v)| (k.into_owned(), v.into_owned()))
                .collect(),
        )
    }
}

impl Default for EdnMap<'_> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> IntoIterator for EdnMap<'a> {
    type Item = (Edn<'a>, Edn<'a>);
    type IntoIter = HashMapIntoIter<Edn<'a>, Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl<'a, 'b> IntoIterator for &'b EdnMap<'a> {
    type Item = (&'b Edn<'a>, &'b Edn<'a>);
    type IntoIter = HashMapIter<'b, Edn<'a>, Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.iter()
    }
}

impl<'a> FromIterator<(Edn<'a>, Edn<'a>)> for EdnMap<'a> {
    fn from_iter<T: IntoIterator<Item = (Edn<'a>, Edn<'a>)>>(iter: T) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl PartialEq for EdnMap<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0.len() == other.0.len() && self.0.iter().all(|(k, v)| other.0.get(k) == Some(v))
    }
}

impl Eq for EdnMap<'_> {}

impl PartialOrd for EdnMap<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnMap<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.len() == 1 && other.len() == 1 {
            return self.iter().cmp(other.iter());
        }
        if self.keys().chain(other.keys()).any(|key| {
            matches!(
                key,
                Edn::List(_) | Edn::Vector(_) | Edn::Map(_) | Edn::Set(_) | Edn::Tagged(_, _)
            )
        }) {
            EdnSortKey::from_map(self).cmp(&EdnSortKey::from_map(other))
        } else {
            let mut a: Vec<_> = self.0.iter().collect();
            let mut b: Vec<_> = other.0.iter().collect();
            a.sort_by_key(|(key, _)| *key);
            b.sort_by_key(|(key, _)| *key);
            a.cmp(&b)
        }
    }
}

impl Hash for EdnMap<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_usize(self.0.len());
        // Order-independent hash: XOR individual pair hashes.
        let mut combined = 0u64;
        for (k, v) in &self.0 {
            let mut pair_hasher = DefaultHasher::new();
            k.hash(&mut pair_hasher);
            v.hash(&mut pair_hasher);
            combined ^= pair_hasher.finish();
        }
        combined.hash(state);
    }
}

/// Read keyword fields from an EDN map.
///
/// A lookup marks a present keyword as read before converting its value.
/// Propagate field errors separately. [`Self::finalize`] checks only for
/// unread keys, including non-keywords. Drop the helper to allow extra entries.
///
/// [`Self::with_path`] sets the path for [`DeError::MissingField`] and
/// [`DeError::UnknownField`]. Field conversions supply their own paths.
pub struct EdnMapHelper<'m, 'de: 'm> {
    map: &'m EdnMap<'de>,
    path: Vec<String>,
    consumed: HashSet<&'m Edn<'de>>,
}

impl<'m, 'de: 'm> EdnMapHelper<'m, 'de> {
    /// Create a helper rooted at `<root>` (empty path).
    pub fn new(map: &'m EdnMap<'de>) -> Self {
        Self::with_path(map, Vec::new())
    }

    /// Create a helper with an explicit path prefix for nested error messages.
    pub fn with_path(map: &'m EdnMap<'de>, path: Vec<String>) -> Self {
        Self {
            map,
            path,
            consumed: HashSet::new(),
        }
    }

    /// Read a required field by keyword name without `:`.
    ///
    /// # Errors
    ///
    /// Returns [`DeError::MissingField`] for an absent key. A present
    /// field propagates any error from [`FromEdn::from_edn`] unchanged.
    pub fn required<T: FromEdn<'de>>(&mut self, key: &str) -> Result<T, DeError> {
        self.optional(key)?.ok_or_else(|| DeError::MissingField {
            key: key.to_string(),
            path: self.path.clone(),
        })
    }

    /// Read a field by keyword name without `:`. Only an absent key gives
    /// `Ok(None)`. A present `nil` goes through the field conversion.
    ///
    /// # Errors
    ///
    /// Propagates any error from [`FromEdn::from_edn`] unchanged.
    pub fn optional<T: FromEdn<'de>>(&mut self, key: &str) -> Result<Option<T>, DeError> {
        let Some((key, value)) = self.map.0.get_key_value(&EdnKeyRef::keyword(key)) else {
            return Ok(None);
        };
        self.consumed.insert(key);
        T::from_edn(value).map(Some)
    }

    /// Check that every map key was read.
    ///
    /// # Errors
    ///
    /// Returns [`DeError::UnknownField`] for any unread key. Keywords use
    /// their names. Other keys use their EDN display or `<unprintable>`
    /// if formatting fails.
    pub fn finalize(self) -> Result<(), DeError> {
        if self.consumed.len() == self.map.len() {
            return Ok(());
        }
        if let Some(key) = self.map.keys().find(|key| !self.consumed.contains(key)) {
            let mut name = String::new();
            if let Edn::Keyword(keyword) = key {
                name.push_str(keyword.as_str());
            } else if write!(name, "{key}").is_err() {
                name = "<unprintable>".into();
            }
            return Err(DeError::UnknownField {
                key: name,
                path: self.path,
            });
        }
        Ok(())
    }
}

/// An unordered set of EDN values.
///
/// # Semantic properties
///
/// Equality and hashing ignore element order. Ordering compares sorted elements
/// lexicographically.
#[derive(Clone, Debug)]
pub struct EdnSet<'a>(HashSet<Edn<'a>>);

impl<'a> EdnSet<'a> {
    /// Create an empty set.
    pub fn new() -> Self {
        Self(HashSet::new())
    }

    /// Insert a new member. Return `false` and retain the original member on equality.
    pub fn insert(&mut self, value: Edn<'a>) -> bool {
        self.0.insert(value)
    }

    /// Whether the set contains a member equal to `value`.
    pub fn contains(&self, value: &Edn<'a>) -> bool {
        self.0.contains(value)
    }

    /// Whether the borrowed key matches a member.
    pub fn contains_ref(&self, value: EdnKeyRef<'_>) -> bool {
        self.0.contains(&value)
    }

    /// Return the number of members.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the set has no members.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Borrow members in unspecified order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &Edn<'a>> {
        self.0.iter()
    }

    /// Own all borrowed data in the members.
    pub fn into_owned(self) -> EdnSet<'static> {
        EdnSet(self.0.into_iter().map(Edn::into_owned).collect())
    }
}

impl Default for EdnSet<'_> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> IntoIterator for EdnSet<'a> {
    type Item = Edn<'a>;
    type IntoIter = HashSetIntoIter<Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl<'a, 'b> IntoIterator for &'b EdnSet<'a> {
    type Item = &'b Edn<'a>;
    type IntoIter = HashSetIter<'b, Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.iter()
    }
}

impl<'a> FromIterator<Edn<'a>> for EdnSet<'a> {
    fn from_iter<T: IntoIterator<Item = Edn<'a>>>(iter: T) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl PartialEq for EdnSet<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.0.len() == other.0.len() && self.0.iter().all(|v| other.0.contains(v))
    }
}

impl Eq for EdnSet<'_> {}

impl PartialOrd for EdnSet<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnSet<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.len() == 1 && other.len() == 1 {
            return self.iter().cmp(other.iter());
        }
        if self.iter().chain(other.iter()).any(|value| {
            matches!(
                value,
                Edn::List(_) | Edn::Vector(_) | Edn::Map(_) | Edn::Set(_) | Edn::Tagged(_, _)
            )
        }) {
            EdnSortKey::from_set(self).cmp(&EdnSortKey::from_set(other))
        } else {
            let mut a: Vec<_> = self.0.iter().collect();
            let mut b: Vec<_> = other.0.iter().collect();
            a.sort();
            b.sort();
            a.cmp(&b)
        }
    }
}

impl Hash for EdnSet<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_usize(self.0.len());
        let mut combined = 0u64;
        for v in &self.0 {
            let mut item_hasher = DefaultHasher::new();
            v.hash(&mut item_hasher);
            combined ^= item_hasher.finish();
        }
        combined.hash(state);
    }
}

/// An ordered sequence of EDN values (backing both lists and vectors).
#[derive(Clone, Debug)]
pub struct EdnSeq<'a>(Vec<Edn<'a>>);

impl<'a> EdnSeq<'a> {
    /// Create an empty sequence.
    pub fn new() -> Self {
        Self(Default::default())
    }

    /// Append a value to the sequence.
    pub fn push(&mut self, value: Edn<'a>) {
        self.0.push(value);
    }

    /// Return the number of elements.
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the sequence has no elements.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Own all borrowed data in the elements, preserving their order.
    pub fn into_owned(self) -> EdnSeq<'static> {
        EdnSeq(self.0.into_iter().map(Edn::into_owned).collect())
    }
}

impl Default for EdnSeq<'_> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> Deref for EdnSeq<'a> {
    type Target = [Edn<'a>];
    fn deref(&self) -> &[Edn<'a>] {
        &self.0
    }
}

impl<'a> From<Vec<Edn<'a>>> for EdnSeq<'a> {
    fn from(v: Vec<Edn<'a>>) -> Self {
        Self(v)
    }
}

impl<'a> FromIterator<Edn<'a>> for EdnSeq<'a> {
    fn from_iter<T: IntoIterator<Item = Edn<'a>>>(iter: T) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl<'a> IntoIterator for EdnSeq<'a> {
    type Item = Edn<'a>;
    type IntoIter = VecIntoIter<Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl<'a, 'b> IntoIterator for &'b EdnSeq<'a> {
    type Item = &'b Edn<'a>;
    type IntoIter = SliceIter<'b, Edn<'a>>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.iter()
    }
}

impl PartialEq for EdnSeq<'_> {
    fn eq(&self, other: &Self) -> bool {
        **self == **other
    }
}

impl Eq for EdnSeq<'_> {}

impl PartialOrd for EdnSeq<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdnSeq<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.iter().cmp(other.iter())
    }
}

impl Hash for EdnSeq<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.len().hash(state);
        for item in &self.0 {
            item.hash(state);
        }
    }
}

#[cfg(test)]
mod tests;
