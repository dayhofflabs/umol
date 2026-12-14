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

use crate::collections::{EdnMap, EdnSeq, EdnSet};
#[cfg(feature = "bignum")]
use crate::edn::EdnBigDecimal;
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
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::{read_all, read_string};

    #[rstest]
    #[case::bool_true(true)]
    #[case::bool_false(false)]
    fn test_bool_roundtrip(#[case] v: bool) {
        let e = v.to_edn();
        assert_eq!(bool::from_edn(&e).unwrap(), v);
    }

    #[rstest]
    #[case::zero(0i32)]
    #[case::pos(1234i32)]
    #[case::neg(-77i32)]
    fn test_i32_roundtrip(#[case] v: i32) {
        let e = v.to_edn();
        assert_eq!(i32::from_edn(&e).unwrap(), v);
    }

    #[rstest]
    #[case::pos(1.618f64)]
    #[case::neg(-1.5f64)]
    #[case::zero(0.0f64)]
    fn test_f64_roundtrip(#[case] v: f64) {
        let e = v.to_edn();
        assert_eq!(f64::from_edn(&e).unwrap(), v);
    }

    #[rstest]
    #[case::ascii('z')]
    #[case::unicode('λ')]
    fn test_char_roundtrip(#[case] v: char) {
        let e = v.to_edn();
        assert_eq!(char::from_edn(&e).unwrap(), v);
    }

    #[test]
    fn test_string_roundtrip() {
        let s = "carbon".to_string();
        let e = s.to_edn();
        assert_eq!(String::from_edn(&e).unwrap(), s);
    }

    #[test]
    fn test_cow_str_borrows_from_source() {
        let edn = Edn::Str(Cow::Borrowed("oxygen"));
        let cow = <Cow<'_, str>>::from_edn(&edn).unwrap();
        assert!(matches!(cow, Cow::Borrowed("oxygen")));
    }

    #[test]
    fn test_bool_from_edn_error() {
        let edn = Edn::Int(1);
        let err = bool::from_edn(&edn).unwrap_err();
        assert!(matches!(
            err,
            DeError::TypeMismatch {
                expected: "bool",
                got: "int",
                ..
            }
        ));
    }

    #[test]
    fn test_i32_from_edn_error_out_of_range() {
        let edn = Edn::Int(i64::MAX);
        let err = i32::from_edn(&edn).unwrap_err();
        assert!(matches!(err, DeError::OutOfRange { target: "i32", .. }));
    }

    #[test]
    fn test_vec_roundtrip() {
        let v = vec![1i32, 2, 3];
        let e = v.to_edn();
        assert_eq!(Vec::<i32>::from_edn(&e).unwrap(), v);
    }

    #[test]
    fn test_vec_accepts_list_and_vector() {
        let vector = Edn::Vector(EdnSeq::from(vec![Edn::Int(1), Edn::Int(2)]));
        let list = Edn::List(EdnSeq::from(vec![Edn::Int(1), Edn::Int(2)]));
        assert_eq!(Vec::<i32>::from_edn(&vector).unwrap(), vec![1, 2]);
        assert_eq!(Vec::<i32>::from_edn(&list).unwrap(), vec![1, 2]);
    }

    #[rstest]
    #[case::list("(1 #_ 2 3):end")]
    #[case::vector("[1 #_ 2 3]:end")]
    fn test_vec_from_edn_stream(#[case] input: &str) {
        let mut stream = EdnStreamDeserializer::new(input);
        assert_eq!(Vec::<i64>::from_edn_stream(&mut stream), Ok(vec![1, 3]));
        assert_eq!(stream.read_keyword_name(), Ok("end"));
    }

    #[rstest]
    #[case::some(Some(7))]
    #[case::none(None)]
    fn test_option_roundtrip(#[case] v: Option<i32>) {
        let e = v.to_edn();
        assert_eq!(<Option<i32>>::from_edn(&e).unwrap(), v);
    }

    #[test]
    fn test_array_fixed_length() {
        let arr = [1i32, 2, 3];
        let e = arr.to_edn();
        assert_eq!(<[i32; 3]>::from_edn(&e).unwrap(), arr);
    }

    #[rstest]
    #[case::list("(1 3 #_ 5):end")]
    #[case::vector("[1 3 #_ 5]:end")]
    fn test_array_from_edn_stream(#[case] input: &str) {
        let mut stream = EdnStreamDeserializer::new(input);
        assert_eq!(<[i64; 2]>::from_edn_stream(&mut stream), Ok([1, 3]));
        assert_eq!(stream.read_keyword_name(), Ok("end"));
    }

    #[rstest]
    #[case::short(Edn::List(vec![Edn::Nil].into()), "1")]
    #[case::long(Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()), "3")]
    fn test_array_from_edn_length(#[case] edn: Edn<'_>, #[case] length: &str) {
        assert_eq!(
            <[i32; 2]>::from_edn(&edn),
            Err(DeError::OutOfRange {
                value: length.to_owned(),
                target: "fixed-length array",
                path: Vec::new(),
            })
        );
    }

    #[test]
    fn test_tuple3_roundtrip() {
        let t = (1.0f64, 2.0f64, 3.0f64);
        let e = t.to_edn();
        assert_eq!(<(f64, f64, f64)>::from_edn(&e).unwrap(), t);
    }

    #[test]
    fn test_btreemap_roundtrip() {
        let mut m = BTreeMap::new();
        m.insert("a".to_string(), 1i32);
        m.insert("b".to_string(), 2i32);
        let e = m.to_edn();
        assert_eq!(<BTreeMap<String, i32>>::from_edn(&e).unwrap(), m);
    }

    #[test]
    fn test_btreeset_roundtrip() {
        let mut s = BTreeSet::new();
        s.insert(1i32);
        s.insert(2i32);
        let e = s.to_edn();
        assert_eq!(<BTreeSet<i32>>::from_edn(&e).unwrap(), s);
    }

    #[test]
    fn test_edn_passthrough() {
        let edn = Edn::Vector(EdnSeq::from(vec![
            Edn::Keyword(EdnKeyword::new("atoms")),
            Edn::Int(2),
        ]));
        let parsed = <Edn<'_>>::from_edn(&edn).unwrap();
        assert_eq!(parsed, edn);
    }

    #[test]
    fn test_keyword_roundtrip() {
        let k = EdnKeyword::new("atoms");
        let e = k.to_edn();
        assert_eq!(EdnKeyword::from_edn(&e).unwrap(), k);
    }

    #[test]
    fn test_from_edn_str_default() {
        let v: Vec<i32> = Vec::<i32>::from_edn_str("[1 2 3]").unwrap();
        assert_eq!(v, vec![1, 2, 3]);
    }

    #[test]
    fn test_from_edn_str_error() {
        let err = Vec::<i32>::from_edn_str("[1 2").unwrap_err();
        assert!(matches!(err, EdnError::Parse(_)));
    }

    #[rstest]
    #[case::int_as_bool(Edn::Int(1), "bool")]
    #[case::str_as_bool(Edn::Str(Cow::Borrowed("x")), "bool")]
    fn test_bool_from_edn_type_mismatch(#[case] edn: Edn, #[case] expected: &str) {
        let err = bool::from_edn(&edn).unwrap_err();
        assert!(matches!(err, DeError::TypeMismatch { expected: e, .. } if e == expected));
    }

    #[rstest]
    #[case::bool_as_int(Edn::Bool(true))]
    #[case::str_as_int(Edn::Str(Cow::Borrowed("3")))]
    #[case::float_as_int(Edn::Float(1.0))]
    fn test_int_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(i32::from_edn(&edn).is_err());
        assert!(i64::from_edn(&edn).is_err());
        assert!(u8::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::bool(Edn::Bool(true))]
    #[case::int(Edn::Int(1))]
    #[case::str(Edn::Str(Cow::Borrowed("1.0")))]
    fn test_f64_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(f64::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::bool(Edn::Bool(true))]
    #[case::int(Edn::Int(1))]
    fn test_f32_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(f32::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(65))]
    #[case::str(Edn::Str(Cow::Borrowed("a")))]
    fn test_char_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(char::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::bool(Edn::Bool(true))]
    fn test_string_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(String::from_edn(&edn).is_err());
        assert!(<Cow<'_, str>>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::str(Edn::Str(Cow::Borrowed("a")))]
    fn test_vec_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(Vec::<i32>::from_edn(&edn).is_err());
    }

    #[test]
    fn test_array_from_edn_type_mismatch() {
        assert!(<[i32; 2]>::from_edn(&Edn::Int(1)).is_err());
    }

    #[test]
    fn test_tuple_from_edn_type_mismatch() {
        assert!(<(i32, i32)>::from_edn(&Edn::Int(1)).is_err());
    }

    #[rstest]
    #[case::too_few(1)]
    #[case::too_many(3)]
    fn test_tuple2_from_edn_wrong_arity(#[case] len: usize) {
        let items: Vec<Edn> = (0..len as i64).map(Edn::Int).collect();
        let edn = Edn::Vector(EdnSeq::from(items));
        assert!(<(i32, i32)>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
    fn test_hashmap_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(HashMap::<String, i32>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
    fn test_btreemap_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(BTreeMap::<String, i32>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
    fn test_hashset_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(HashSet::<i32>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
    fn test_btreeset_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(BTreeSet::<i32>::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::str(Edn::Str(Cow::Borrowed("kw")))]
    fn test_keyword_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(EdnKeyword::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int(Edn::Int(1))]
    #[case::str(Edn::Str(Cow::Borrowed("sym")))]
    fn test_symbol_from_edn_type_mismatch(#[case] edn: Edn) {
        assert!(EdnSymbol::from_edn(&edn).is_err());
    }

    #[rstest]
    #[case::int("1", "int")]
    #[case::vector("[]", "vector")]
    fn test_edn_map_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
        let edn = read_string(input).unwrap();
        let error = DeError::TypeMismatch {
            expected: "map",
            got,
            path: Vec::new(),
        };
        assert_eq!(EdnMap::from_edn(&edn), Err(error.clone()));
        assert_eq!(EdnMap::from_edn_str(input), Err(EdnError::De(error)));
    }

    #[rstest]
    #[case::int("1", "int")]
    #[case::vector("[]", "vector")]
    fn test_edn_set_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
        let edn = read_string(input).unwrap();
        let error = DeError::TypeMismatch {
            expected: "set",
            got,
            path: Vec::new(),
        };
        assert_eq!(EdnSet::from_edn(&edn), Err(error.clone()));
        assert_eq!(EdnSet::from_edn_str(input), Err(EdnError::De(error)));
    }

    #[rstest]
    #[case::int("1", "int")]
    #[case::map("{}", "map")]
    fn test_edn_seq_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
        let edn = read_string(input).unwrap();
        let error = DeError::TypeMismatch {
            expected: "vector",
            got,
            path: Vec::new(),
        };
        assert_eq!(EdnSeq::from_edn(&edn), Err(error.clone()));
        assert_eq!(EdnSeq::from_edn_str(input), Err(EdnError::De(error)));
    }

    #[rstest]
    #[case::i8_over(Edn::Int(200), "i8")]
    #[case::i16_over(Edn::Int(100_000), "i16")]
    #[case::u8_over(Edn::Int(300), "u8")]
    #[case::u16_over(Edn::Int(100_000), "u16")]
    #[case::u32_over(Edn::Int(i64::MAX), "u32")]
    #[case::u8_neg(Edn::Int(-1), "u8")]
    fn test_int_from_edn_out_of_range(#[case] edn: Edn, #[case] target: &str) {
        match target {
            "i8" => assert!(i8::from_edn(&edn).is_err()),
            "i16" => assert!(i16::from_edn(&edn).is_err()),
            "u8" => assert!(u8::from_edn(&edn).is_err()),
            "u16" => assert!(u16::from_edn(&edn).is_err()),
            "u32" => assert!(u32::from_edn(&edn).is_err()),
            _ => unreachable!(),
        }
    }

    #[test]
    fn test_symbol_roundtrip() {
        let s = EdnSymbol::new("foo/bar");
        let e = s.to_edn();
        assert_eq!(EdnSymbol::from_edn(&e).unwrap(), s);
    }

    #[test]
    fn test_str_to_edn() {
        let e = "hello".to_edn();
        assert_eq!(e, Edn::Str(Cow::Owned("hello".to_owned())));
    }

    #[test]
    fn test_cow_str_to_edn() {
        let cow: Cow<'_, str> = Cow::Borrowed("test");
        let e = cow.to_edn();
        assert_eq!(e, Edn::Str(Cow::Owned("test".to_owned())));
    }

    #[test]
    fn test_hashmap_roundtrip() {
        let mut m = HashMap::new();
        m.insert("x".to_string(), 10i32);
        let e = m.to_edn();
        assert_eq!(HashMap::<String, i32>::from_edn(&e).unwrap(), m);
    }

    #[test]
    fn test_hashset_roundtrip() {
        let mut s = HashSet::new();
        s.insert(5i32);
        s.insert(10i32);
        let e = s.to_edn();
        assert_eq!(HashSet::<i32>::from_edn(&e).unwrap(), s);
    }

    #[rstest]
    #[case::list(r#"("λ" "a\nb"):end"#)]
    #[case::vector(r#"["λ" "a\nb"]:end"#)]
    fn test_edn_seq_from_edn_stream(#[case] input: &str) {
        let mut stream = EdnStreamDeserializer::new(input);
        let seq = EdnSeq::from_edn_stream(&mut stream).unwrap();
        let [Edn::Str(Cow::Borrowed(name)), Edn::Str(Cow::Owned(text))] = seq.as_ref() else {
            panic!("expected a borrowed name and a decoded string");
        };
        assert_eq!(*name, "λ");
        assert_eq!(name.as_ptr(), input[2..].as_ptr());
        assert_eq!(text, "a\nb");
        assert_eq!(stream.read_keyword_name(), Ok("end"));
    }

    #[rstest]
    #[case::list("(1)", &[Edn::Int(1)])]
    #[case::vector("[1 2]", &[Edn::Int(1), Edn::Int(2)])]
    fn test_edn_seq_roundtrip(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
        let tree = read_string(input).unwrap();
        for seq in [
            EdnSeq::from_edn(&tree).unwrap(),
            EdnSeq::from_edn_str(input).unwrap(),
        ] {
            let Edn::Vector(items) = seq.to_edn() else {
                panic!("expected a vector");
            };
            assert_eq!(items.as_ref(), expected);
        }
    }

    #[rstest]
    fn test_edn_map_roundtrip() {
        let mut stream = EdnStreamDeserializer::new(r#"{:a "a\nb"}:end"#);
        let map = EdnMap::from_edn_stream(&mut stream).unwrap();
        assert_eq!(map.get_keyword("a"), Some(&Edn::string("a\nb")));
        assert_eq!(stream.read_keyword_name(), Ok("end"));
        let expected = EdnMap::from_iter([(Edn::keyword("a"), Edn::string("a\nb"))]);
        assert_eq!(EdnMap::from_edn(&map.to_edn()), Ok(expected));
    }

    #[rstest]
    fn test_edn_set_roundtrip() {
        let mut stream = EdnStreamDeserializer::new(r#"#{"a" (1)}:end"#);
        let set = EdnSet::from_edn_stream(&mut stream).unwrap();
        assert!(set.contains(&Edn::Vector(vec![Edn::Int(1)].into())));
        assert_eq!(stream.read_keyword_name(), Ok("end"));
        let expected = EdnSet::from_iter([Edn::string("a"), Edn::List(vec![Edn::Int(1)].into())]);
        assert_eq!(EdnSet::from_edn(&set.to_edn()), Ok(expected));
    }

    #[test]
    fn test_edn_passthrough_to_edn() {
        let edn = Edn::Int(7);
        let owned = edn.to_edn();
        assert_eq!(owned, Edn::Int(7));
    }

    #[cfg(feature = "bignum")]
    #[rstest]
    #[case::integer("9223372036854775808N")]
    #[case::decimal("1.00M")]
    fn test_edn_to_edn_bignum(#[case] input: &str) {
        let copied = read_string(input).unwrap().to_edn();
        assert_eq!(copied.to_string(), input);
    }

    #[test]
    fn test_option_some_wraps_nil() {
        let edn = Edn::Nil;
        assert_eq!(<Option<i32>>::from_edn(&edn).unwrap(), None);
    }

    #[test]
    fn test_option_none_to_edn() {
        assert_eq!(None::<i32>.to_edn(), Edn::Nil);
    }

    #[test]
    fn test_f32_roundtrip() {
        let v = 2.5f32;
        let e = v.to_edn();
        let back = f32::from_edn(&e).unwrap();
        assert!((back - v).abs() < 1e-6);
    }

    #[test]
    fn test_tuple2_roundtrip() {
        let t = (1i32, 2i32);
        let e = t.to_edn();
        assert_eq!(<(i32, i32)>::from_edn(&e).unwrap(), t);
    }

    #[test]
    fn test_tuple4_roundtrip() {
        let t = (1i32, 2i32, 3i32, 4i32);
        let e = t.to_edn();
        assert_eq!(<(i32, i32, i32, i32)>::from_edn(&e).unwrap(), t);
    }

    #[test]
    fn test_array_to_edn() {
        let arr = [10i32, 20];
        let e = arr.to_edn();
        assert_eq!(Vec::<i32>::from_edn(&e).unwrap(), vec![10, 20]);
    }

    #[test]
    fn test_vec_to_edn_empty() {
        let v: Vec<i32> = vec![];
        let e = v.to_edn();
        assert!(matches!(e, Edn::Vector(s) if s.is_empty()));
    }

    #[test]
    fn test_btreeset_to_edn() {
        let mut s = BTreeSet::new();
        s.insert(3i32);
        let e = s.to_edn();
        assert!(matches!(e, Edn::Set(_)));
    }

    #[test]
    fn test_hashset_to_edn() {
        let mut s = HashSet::new();
        s.insert(3i32);
        let e = s.to_edn();
        assert!(matches!(e, Edn::Set(_)));
    }

    #[rstest]
    #[case::list("(1) (2 3 4 5 6) :end")]
    #[case::vector("[1] [2 3 4 5 6] :end")]
    fn test_tuple_from_edn_stream(#[case] input: &str) {
        let mut stream = EdnStreamDeserializer::new(input);
        let one = <(i64,)>::from_edn_stream(&mut stream).unwrap();
        let five = <(i64, i64, i64, i64, i64)>::from_edn_stream(&mut stream).unwrap();
        assert_eq!(one, (1,));
        assert_eq!(five, (2, 3, 4, 5, 6));
        let forms = read_all(input).unwrap();
        assert_eq!(<(i64,)>::from_edn(&forms[0]), Ok(one));
        assert_eq!(<(i64, i64, i64, i64, i64)>::from_edn(&forms[1]), Ok(five));
        assert_eq!(stream.read_keyword_name(), Ok("end"));
        let Edn::Vector(single) = one.to_edn() else {
            panic!("expected vector")
        };
        assert_eq!(single.as_ref(), &[Edn::Int(1)]);
        let Edn::Vector(many) = five.to_edn() else {
            panic!("expected vector")
        };
        assert_eq!(
            many.as_ref(),
            &[
                Edn::Int(2),
                Edn::Int(3),
                Edn::Int(4),
                Edn::Int(5),
                Edn::Int(6)
            ]
        );
    }

    #[rstest]
    #[case::long("[1 2]", ParseError::UnexpectedToken { offset: 3, found: '2' })]
    #[case::short("()", ParseError::InvalidNumber { offset: 1 })]
    fn test_tuple1_from_edn_str_error(#[case] input: &str, #[case] error: ParseError) {
        assert_eq!(<(i64,)>::from_edn_str(input), Err(error.into()));
    }

    #[rstest]
    #[case::long("[1 2 3 4 5 6]", ParseError::UnexpectedToken { offset: 11, found: '6' })]
    #[case::short("(1 2 3 4)", ParseError::InvalidNumber { offset: 8 })]
    fn test_tuple5_from_edn_str_error(#[case] input: &str, #[case] error: ParseError) {
        assert_eq!(
            <(i64, i64, i64, i64, i64)>::from_edn_str(input),
            Err(error.into())
        );
    }

    #[rstest]
    fn test_tuple_from_edn_stream_nested() {
        let input = r#"(false 3.0 -1e-3 \λ :app/id [nil nilx] (2 3) "é")"#;
        let mut de = EdnStreamDeserializer::new(input);
        let value = <(
            bool,
            f32,
            f64,
            char,
            EdnKeyword,
            Vec<Option<EdnSymbol>>,
            [u8; 2],
            Cow<str>,
        )>::from_edn_stream(&mut de)
        .unwrap();
        assert_eq!(
            value,
            (
                false,
                3.0,
                -0.001,
                'λ',
                EdnKeyword::new("app/id"),
                vec![None, Some(EdnSymbol::new("nilx"))],
                [2, 3],
                Cow::Borrowed("é")
            )
        );
        assert!(matches!(value.7, Cow::Borrowed("é")));
        de.expect_eof().unwrap();
    }
}
