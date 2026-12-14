//! Conversion traits between Rust types and [`Edn`] values.
//!
//! [`FromEdn`] builds a Rust value from a parsed [`Edn`] tree, and [`ToEdn`]
//! turns a Rust value into an [`Edn`] tree. Together they are the primary
//! deserialization and serialization API for umol-edn and support the full
//! EDN data model — keywords, symbols, sets, tagged literals, and
//! arbitrary-precision numbers.
//!
//! ## The two traits
//!
//! - [`FromEdn`] takes a borrowed `&Edn<'de>` and produces a value. It
//!   carries a `'de` lifetime parameter so implementations can borrow
//!   string and key references from the source buffer when zero-copy is
//!   wanted.
//! - [`ToEdn`] takes `&self` and produces an owned `Edn<'static>`.
//!
//! ## Parsing from a string
//!
//! [`FromEdn::from_edn_str`] reads one complete input. [`FromEdn::from_edn_stream`]
//! reads one value from a shared cursor. Its default converts a parsed tree.
//! Specializations can read fields directly, borrowing from the original input.
//!
//! ## Lifetimes
//!
//! `'de` is the lifetime of the source the implementation is allowed to
//! borrow from. A type that borrows string slices declares
//! `MyType<'a>: FromEdn<'a>`. A type that always owns its strings is
//! `MyType: for<'de> FromEdn<'de>`.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::hash::Hash;

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;

#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::edn::{Edn, EdnKeyword, EdnSymbol};
use crate::error::{DeError, EdnError, ParseError};
use crate::EdnStreamDeserializer;

// Variant discriminator strings come from `Edn::kind()`.

/// Build `Self` from an EDN value.
///
/// # Implementing
///
/// Implement [`Self::from_edn`] to support all three entry points.
/// Override [`Self::from_edn_stream`] to read directly from a cursor,
/// including when nested in a derived record. A `from_edn_str` override
/// applies only to whole inputs. Successful conversions must agree on
/// well-formed input. Diagnostics and the order of failures can differ.
///
/// Native sequences accept vectors and lists. Arrays and tuples require
/// the exact length. Tuple implementations cover arities one through eight.
///
/// Map and set conversions can silently merge keys or members. Choose a
/// target type that keeps them distinct to preserve all entries. For
/// example, a derived unit enum can read `:a` and `"a"` as the same key.
/// There is no guarantee which map value survives.
///
/// # Lifetime
///
/// The `'de` parameter is the lifetime of the data the implementation may
/// borrow from. Owned types (`String` fields, no borrowing) implement
/// `FromEdn` for any `'de`, typically expressed as
/// `impl<'de> FromEdn<'de> for MyType`. Borrowing types
/// (`Cow<'a, str>` fields, `&'a str` fields) parameterize on `'de`:
/// `impl<'de> FromEdn<'de> for MyType<'de>`.
pub trait FromEdn<'de>: Sized {
    /// Build a value by walking a parsed EDN tree.
    ///
    /// # Errors
    ///
    /// Returns a conversion error for incompatible input.
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError>;

    /// Read one value, leaving the following form or delimiter to the caller.
    ///
    /// The default reads a tree for that value and calls [`Self::from_edn`].
    /// An override shares the caller's input lifetime, position and nesting depth.
    ///
    /// # Errors
    ///
    /// Returns a parse or conversion error. A failure may leave the cursor
    /// inside the value.
    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        let value = stream.read_value()?;
        Ok(Self::from_edn(&value)?)
    }

    /// Read one complete EDN input using [`Self::from_edn_stream`].
    ///
    /// Overrides must consume the whole input on success. Report offsets
    /// relative to `input`. For a subslice, [`EdnError::shift_offset`] can
    /// translate errors back to the original positions.
    ///
    /// # Errors
    ///
    /// Returns a reading or conversion error as soon as it is detected.
    /// After successful conversion, rejects any trailing input other
    /// than separators, comments and readable discards.
    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        let mut stream = EdnStreamDeserializer::new(input);
        let value = Self::from_edn_stream(&mut stream)?;
        stream.expect_eof()?;
        Ok(value)
    }
}

/// Convert `&self` into an owned EDN value.
///
/// # Ownership
///
/// `to_edn` returns `Edn<'static>` — a fully owned tree with no
/// borrows. This allows callers to delegate through temporaries
/// (e.g. converting through a temporary and then calling `to_edn()`) without lifetime issues.
///
/// Tuples of one through eight elements produce vectors. To preserve every
/// map entry or set member, choose conversions that keep distinct keys and
/// members distinct under EDN equality. For example, `None::<Option<u8>>`
/// and `Some(None)` both encode as `nil`. Insertion can silently merge
/// members or replace a map entry without specifying which value survives.
///
/// # Panics
///
/// Native `usize` output must fit in `i64`. Larger values panic even with
/// the `bignum` feature enabled.
pub trait ToEdn {
    /// Produce a fully owned `Edn` value representing `self`.
    fn to_edn(&self) -> Edn<'static>;
}

impl<'de> FromEdn<'de> for bool {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Bool(b) => Ok(*b),
            other => Err(DeError::TypeMismatch {
                expected: "bool",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        match stream.read_symbol()? {
            "true" => Ok(true),
            "false" => Ok(false),
            name => Err(DeError::TypeMismatch {
                expected: "bool",
                got: if name == "nil" { "nil" } else { "symbol" },
                path: Vec::new(),
            }
            .into()),
        }
    }
}

impl ToEdn for bool {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Bool(*self)
    }
}

/// FromEdn/ToEdn for integer types that round-trip through `i64`.
///
/// `u64`, `i128` and `u128` have no native implementation. Input must
/// fit the target type. Unsigned targets also reject negative integers.
/// On output `usize` must fit in `i64`.
macro_rules! impl_int {
    ($($t:ty),* $(,)?) => {
        $(
            impl<'de> FromEdn<'de> for $t {
                fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
                    match edn {
                        Edn::Int(n) => <$t>::try_from(*n).map_err(|_| {
                            DeError::OutOfRange {
                                value: n.to_string(),
                                target: stringify!($t),
                                path: Vec::new(),
                            }
                        }),
                        other => Err(DeError::TypeMismatch {
                            expected: "int",
                            got: other.kind(),
                            path: Vec::new(),
                        }),
                    }
                }

                fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
                    let n = stream.read_i64()?;
                    Self::try_from(n).map_err(|_| DeError::OutOfRange {
                        value: n.to_string(),
                        target: stringify!($t),
                        path: Vec::new(),
                    }.into())
                }
            }

            impl ToEdn for $t {
                fn to_edn(&self) -> Edn<'static> {
                    Edn::Int(i64::try_from(*self).unwrap_or_else(|_| {
                        panic!("{} value {} exceeds i64::MAX", stringify!($t), self)
                    }))
                }
            }
        )*
    };
}

impl_int!(i8, i16, i32, i64, isize, u8, u16, u32, usize);

impl<'de> FromEdn<'de> for f64 {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Float(f) => Ok(*f),
            other => Err(DeError::TypeMismatch {
                expected: "float",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_f64()?)
    }
}

impl ToEdn for f64 {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Float(*self)
    }
}

impl<'de> FromEdn<'de> for f32 {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Float(f) => Ok(*f as f32),
            other => Err(DeError::TypeMismatch {
                expected: "float",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_f64()? as f32)
    }
}

impl ToEdn for f32 {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Float(f64::from(*self))
    }
}

impl<'de> FromEdn<'de> for char {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Char(c) => Ok(*c),
            other => Err(DeError::TypeMismatch {
                expected: "char",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_char()?)
    }
}

impl ToEdn for char {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Char(*self)
    }
}

impl<'de> FromEdn<'de> for String {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Str(s) => Ok(s.to_string()),
            other => Err(DeError::TypeMismatch {
                expected: "string",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_string()?.into_owned())
    }
}

impl ToEdn for String {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Str(Cow::Owned(self.clone()))
    }
}

impl ToEdn for str {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Str(Cow::Owned(self.to_owned()))
    }
}

/// `Cow<'de, str>` preserves zero-copy borrowing when the source string
/// itself was borrowed from the parsed buffer.
impl<'de> FromEdn<'de> for Cow<'de, str> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Str(s) => Ok(s.clone()),
            other => Err(DeError::TypeMismatch {
                expected: "string",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_string()?)
    }
}

impl<'a> ToEdn for Cow<'a, str> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Str(Cow::Owned(self.as_ref().to_owned()))
    }
}

impl<'de, T: FromEdn<'de>> FromEdn<'de> for Option<T> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Nil => Ok(None),
            other => T::from_edn(other).map(Some),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        if stream.try_consume_nil()? {
            Ok(None)
        } else {
            T::from_edn_stream(stream).map(Some)
        }
    }
}

impl<T: ToEdn> ToEdn for Option<T> {
    fn to_edn(&self) -> Edn<'static> {
        match self {
            Some(t) => t.to_edn(),
            None => Edn::Nil,
        }
    }
}

fn read_sequence_start(stream: &mut EdnStreamDeserializer<'_>) -> Result<u8, ParseError> {
    if stream.try_consume_byte(b'[')? {
        Ok(b']')
    } else {
        stream.consume_byte(b'(')?;
        Ok(b')')
    }
}

impl<'de, T: FromEdn<'de>> FromEdn<'de> for Vec<T> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let seq = match edn {
            Edn::Vector(s) | Edn::List(s) => s,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "vector",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        seq.iter().map(T::from_edn).collect()
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        let end = read_sequence_start(stream)?;
        let mut values = Vec::new();
        while !stream.try_consume_byte(end)? {
            values.push(T::from_edn_stream(stream)?);
        }
        Ok(values)
    }
}

impl<T: ToEdn> ToEdn for Vec<T> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Vector(EdnSeq::from(
            self.iter().map(ToEdn::to_edn).collect::<Vec<_>>(),
        ))
    }
}

impl<'de, T: FromEdn<'de>, const N: usize> FromEdn<'de> for [T; N] {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let seq = match edn {
            Edn::Vector(s) | Edn::List(s) => s,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "vector",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        if seq.len() != N {
            return Err(DeError::OutOfRange {
                value: seq.len().to_string(),
                target: "fixed-length array",
                path: Vec::new(),
            });
        }
        let parsed: Vec<T> = seq.iter().map(T::from_edn).collect::<Result<_, _>>()?;
        Ok(parsed.try_into().unwrap_or_else(|_| unreachable!()))
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        let end = read_sequence_start(stream)?;
        let mut values = Vec::with_capacity(N);
        for _ in 0..N {
            if stream.try_consume_byte(end)? {
                return Err(DeError::OutOfRange {
                    value: values.len().to_string(),
                    target: "fixed-length array",
                    path: Vec::new(),
                }
                .into());
            }
            values.push(T::from_edn_stream(stream)?);
        }
        stream.consume_byte(end)?;
        Ok(values.try_into().unwrap_or_else(|_| unreachable!()))
    }
}

impl<T: ToEdn, const N: usize> ToEdn for [T; N] {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Vector(EdnSeq::from(
            self.iter().map(ToEdn::to_edn).collect::<Vec<_>>(),
        ))
    }
}

/// Tuple impls up to arity 8
macro_rules! impl_tuple {
    ($($n:tt $t:ident),+) => {
        impl<'de, $($t: FromEdn<'de>),+> FromEdn<'de> for ($($t,)+) {
            fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
                let seq = match edn {
                    Edn::Vector(s) | Edn::List(s) => s,
                    other => {
                        return Err(DeError::TypeMismatch {
                            expected: "vector",
                            got: other.kind(),
                            path: Vec::new(),
                        });
                    }
                };
                const ARITY: usize = [$($n),+].len();
                if seq.len() != ARITY {
                    return Err(DeError::OutOfRange {
                        value: seq.len().to_string(),
                        target: "tuple arity",
                        path: Vec::new(),
                    });
                }
                Ok(($($t::from_edn(&seq[$n])?,)+))
            }

            fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
                let end = read_sequence_start(stream)?;
                let value = ($($t::from_edn_stream(stream)?,)+);
                stream.consume_byte(end)?;
                Ok(value)
            }
        }

        impl<$($t: ToEdn),+> ToEdn for ($($t,)+) {
            fn to_edn(&self) -> Edn<'static> {
                Edn::Vector(EdnSeq::from(vec![$(self.$n.to_edn()),+]))
            }
        }
    };
}

impl_tuple!(0 A);
impl_tuple!(0 A, 1 B);
impl_tuple!(0 A, 1 B, 2 C);
impl_tuple!(0 A, 1 B, 2 C, 3 D);
impl_tuple!(0 A, 1 B, 2 C, 3 D, 4 E);
impl_tuple!(0 A, 1 B, 2 C, 3 D, 4 E, 5 F);
impl_tuple!(0 A, 1 B, 2 C, 3 D, 4 E, 5 F, 6 G);
impl_tuple!(0 A, 1 B, 2 C, 3 D, 4 E, 5 F, 6 G, 7 H);

impl<'de, K, V> FromEdn<'de> for HashMap<K, V>
where
    K: FromEdn<'de> + Eq + Hash,
    V: FromEdn<'de>,
{
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let map = match edn {
            Edn::Map(m) => m,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "map",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        map.iter()
            .map(|(k, v)| Ok((K::from_edn(k)?, V::from_edn(v)?)))
            .collect()
    }
}

impl<K, V> ToEdn for HashMap<K, V>
where
    K: ToEdn,
    V: ToEdn,
{
    fn to_edn(&self) -> Edn<'static> {
        let mut m = EdnMap::with_capacity(self.len());
        for (k, v) in self {
            m.insert(k.to_edn(), v.to_edn());
        }
        Edn::Map(m)
    }
}

impl<'de, K, V> FromEdn<'de> for BTreeMap<K, V>
where
    K: FromEdn<'de> + Ord,
    V: FromEdn<'de>,
{
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let map = match edn {
            Edn::Map(m) => m,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "map",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        map.iter()
            .map(|(k, v)| Ok((K::from_edn(k)?, V::from_edn(v)?)))
            .collect()
    }
}

impl<K, V> ToEdn for BTreeMap<K, V>
where
    K: ToEdn,
    V: ToEdn,
{
    fn to_edn(&self) -> Edn<'static> {
        let mut m = EdnMap::with_capacity(self.len());
        for (k, v) in self {
            m.insert(k.to_edn(), v.to_edn());
        }
        Edn::Map(m)
    }
}

impl<'de, T> FromEdn<'de> for HashSet<T>
where
    T: FromEdn<'de> + Eq + Hash,
{
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let set = match edn {
            Edn::Set(s) => s,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "set",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        set.iter().map(T::from_edn).collect()
    }
}

impl<T: ToEdn> ToEdn for HashSet<T> {
    fn to_edn(&self) -> Edn<'static> {
        let mut s = EdnSet::new();
        for item in self {
            s.insert(item.to_edn());
        }
        Edn::Set(s)
    }
}

impl<'de, T> FromEdn<'de> for BTreeSet<T>
where
    T: FromEdn<'de> + Ord,
{
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let set = match edn {
            Edn::Set(s) => s,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "set",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        set.iter().map(T::from_edn).collect()
    }
}

impl<T: ToEdn> ToEdn for BTreeSet<T> {
    fn to_edn(&self) -> Edn<'static> {
        let mut s = EdnSet::new();
        for item in self {
            s.insert(item.to_edn());
        }
        Edn::Set(s)
    }
}

#[cfg(feature = "indexmap")]
impl<'de, K, V> FromEdn<'de> for indexmap::IndexMap<K, V>
where
    K: FromEdn<'de> + Eq + Hash,
    V: FromEdn<'de>,
{
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let map = match edn {
            Edn::Map(m) => m,
            other => {
                return Err(DeError::TypeMismatch {
                    expected: "map",
                    got: other.kind(),
                    path: Vec::new(),
                });
            }
        };
        map.iter()
            .map(|(k, v)| Ok((K::from_edn(k)?, V::from_edn(v)?)))
            .collect()
    }
}

#[cfg(feature = "indexmap")]
impl<K, V> ToEdn for indexmap::IndexMap<K, V>
where
    K: ToEdn,
    V: ToEdn,
{
    fn to_edn(&self) -> Edn<'static> {
        let mut m = EdnMap::with_capacity(self.len());
        for (k, v) in self {
            m.insert(k.to_edn(), v.to_edn());
        }
        Edn::Map(m)
    }
}

impl<'de> FromEdn<'de> for Edn<'de> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Ok(edn.clone())
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(stream.read_value()?)
    }
}

/// Copy an EDN tree into owned storage.
///
/// # Semantic properties
///
/// The copy is equal to the source and preserves the variant at every node,
/// including the distinction between lists and vectors.
impl<'a> ToEdn for Edn<'a> {
    fn to_edn(&self) -> Edn<'static> {
        match self {
            Edn::Nil => Edn::Nil,
            Edn::Bool(b) => Edn::Bool(*b),
            Edn::Int(n) => Edn::Int(*n),
            Edn::Float(f) => Edn::Float(*f),
            Edn::Char(c) => Edn::Char(*c),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => n.to_edn(),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => d.to_edn(),
            Edn::Str(s) => s.to_edn(),
            Edn::Keyword(k) => k.to_edn(),
            Edn::Symbol(s) => s.to_edn(),
            Edn::List(items) => Edn::List(items.iter().map(ToEdn::to_edn).collect()),
            Edn::Vector(items) => items.to_edn(),
            Edn::Map(map) => map.to_edn(),
            Edn::Set(set) => set.to_edn(),
            Edn::Tagged(tag, value) => Edn::Tagged(
                Cow::Owned(tag.as_ref().to_owned()),
                Box::new(value.to_edn()),
            ),
        }
    }
}

impl<'de> FromEdn<'de> for EdnKeyword<'static> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Keyword(k) => Ok(k.clone().into_owned()),
            other => Err(DeError::TypeMismatch {
                expected: "keyword",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        Ok(Self::owned(stream.read_keyword_name()?.to_owned()))
    }
}

impl<'a> ToEdn for EdnKeyword<'a> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Keyword(self.clone().into_owned())
    }
}

impl<'de> FromEdn<'de> for EdnSymbol<'static> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Symbol(s) => Ok(s.clone().into_owned()),
            other => Err(DeError::TypeMismatch {
                expected: "symbol",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        let symbol = stream.read_symbol()?;
        let got = match symbol {
            "nil" => "nil",
            "true" | "false" => "bool",
            _ => return Ok(Self::owned(symbol.to_owned())),
        };
        Err(DeError::TypeMismatch {
            expected: "symbol",
            got,
            path: Vec::new(),
        }
        .into())
    }
}

impl<'a> ToEdn for EdnSymbol<'a> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Symbol(self.clone().into_owned())
    }
}

fn type_mismatch(expected: &'static str, value: &Edn<'_>) -> DeError {
    DeError::TypeMismatch {
        expected,
        got: value.kind(),
        path: Vec::new(),
    }
}

impl<'de> FromEdn<'de> for EdnMap<'de> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Map(m) => Ok(m.clone()),
            other => Err(type_mismatch("map", other)),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        match stream.read_value()? {
            Edn::Map(map) => Ok(map),
            other => Err(type_mismatch("map", &other).into()),
        }
    }
}

impl<'a> ToEdn for EdnMap<'a> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Map(self.iter().map(|(k, v)| (k.to_edn(), v.to_edn())).collect())
    }
}

impl<'de> FromEdn<'de> for EdnSet<'de> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Set(s) => Ok(s.clone()),
            other => Err(type_mismatch("set", other)),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        match stream.read_value()? {
            Edn::Set(set) => Ok(set),
            other => Err(type_mismatch("set", &other).into()),
        }
    }
}

impl<'a> ToEdn for EdnSet<'a> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Set(self.iter().map(ToEdn::to_edn).collect())
    }
}

/// Read either a list or a vector into an ordered sequence.
///
/// # Semantic properties
///
/// [`EdnSeq::to_edn`] writes a vector for either input, preserving element order.
/// Use [`Edn`] to retain the original sequence kind.
impl<'de> FromEdn<'de> for EdnSeq<'de> {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::Vector(s) | Edn::List(s) => Ok(s.clone()),
            other => Err(type_mismatch("vector", other)),
        }
    }

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        match stream.read_value()? {
            Edn::Vector(items) | Edn::List(items) => Ok(items),
            other => Err(type_mismatch("vector", &other).into()),
        }
    }
}

impl<'a> ToEdn for EdnSeq<'a> {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Vector(self.iter().map(ToEdn::to_edn).collect())
    }
}

#[cfg(feature = "bignum")]
impl<'de> FromEdn<'de> for BigInt {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::BigInt(n) => Ok(n.clone()),
            Edn::Int(n) => Ok(BigInt::from(*n)),
            other => Err(DeError::TypeMismatch {
                expected: "bigint",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }
}

#[cfg(feature = "bignum")]
impl ToEdn for BigInt {
    fn to_edn(&self) -> Edn<'static> {
        Edn::BigInt(self.clone())
    }
}

#[cfg(feature = "bignum")]
impl<'de> FromEdn<'de> for BigDecimal {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::BigDecimal(d) => Ok(d.as_inner().clone()),
            other => Err(DeError::TypeMismatch {
                expected: "bigdecimal",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }
}

#[cfg(feature = "bignum")]
impl ToEdn for BigDecimal {
    fn to_edn(&self) -> Edn<'static> {
        Edn::BigDecimal(EdnBigDecimal::new(self.clone()))
    }
}

#[cfg(feature = "bignum")]
impl<'de> FromEdn<'de> for EdnBigDecimal {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        match edn {
            Edn::BigDecimal(d) => Ok(d.clone()),
            other => Err(DeError::TypeMismatch {
                expected: "bigdecimal",
                got: other.kind(),
                path: Vec::new(),
            }),
        }
    }
}

#[cfg(feature = "bignum")]
impl ToEdn for EdnBigDecimal {
    fn to_edn(&self) -> Edn<'static> {
        Edn::BigDecimal(self.clone())
    }
}

#[cfg(test)]
mod tests;
