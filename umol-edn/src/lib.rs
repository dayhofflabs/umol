//! EDN (Extensible Data Notation) reader, writer, and Rust type bindings.
//!
//! # Data flow
//!
//! ```text
//! EDN text ── read_string ──▶ Edn tree ── FromEdn ──▶ Rust value
//! Rust value ── ToEdn ──────▶ Edn tree ── to_string_with ──▶ EDN text
//! ```
//!
//! [`FromEdn`] / [`ToEdn`] are the primary conversion traits and cover
//! the full EDN data model: keywords, symbols, lists, sets, tagged literals,
//! and arbitrary-precision numbers. [`FormatConfig`] drives the
//! pretty-printer.
//!
//! [`FromEdn::from_edn_stream`] reads one value from a shared cursor.
//! Native derives and common scalar and sequence types read directly.
//! The default implementation converts one parsed tree.
//!
//! # Choosing the right entry point
//!
//! ## Parsing (EDN text → Rust)
//!
//! | Function | Input | Output | Notes |
//! |---|---|---|---|
//! | [`read_string`] | `&str` | `Edn<'a>` | Zero-copy tree; borrows from input |
//! | [`read_string_with`] | `&str`, [`ParseConfig`] | `Edn<'a>` | Custom tag readers, dup-key policy |
//! | [`read_all`] | `&str` | `Vec<Edn<'a>>` | Multiple top-level forms |
//! | [`read_all_with`] | `&str`, [`ParseConfig`] | `Vec<Edn<'a>>` | Multiple forms + config |
//! | `T::from_edn(&edn)` | `&Edn` | `T` | Tree → typed value via [`FromEdn`] |
//! | `T::from_edn_stream(&mut stream)` | `&mut EdnStreamDeserializer` | `T` | One value |
//! | `T::from_edn_str(s)` | `&str` | `T` | One complete input |
//! | [`serde::from_str`] | `&str` | `T: Deserialize` | serde path (requires `serde` feature) |
//! | [`serde::from_value`] | `Edn` (owned) | `T: Deserialize` | serde path from tree |
//! | [`serde::from_value_ref`] | `&Edn` | `T: Deserialize` | serde path, borrows tree |
//!
//! ## Output (Rust → EDN text)
//!
//! | Function | Input | Output | Notes |
//! |---|---|---|---|
//! | `val.to_edn()` | `&T` | `Edn<'_>` | Tree via [`ToEdn`], borrows from value |
//! | `edn.to_string()` | `&Edn` | `String` | Compact one-line format |
//! | `edn.to_string_with(cfg)` | `&Edn`, [`FormatConfig`] | `String` | Pretty-printed |
//! | [`serde::to_string`] | `&T: Serialize` | `String` | serde path (requires `serde` feature) |
//! | [`serde::to_string_pretty`] | `&T: Serialize` | `String` | serde path, default pretty config |
//! | [`serde::to_string_with`] | `&T`, [`FormatConfig`] | `String` | serde path + custom format |
//! | [`serde::to_value`] | `&T: Serialize` | `Edn<'static>` | serde → owned tree |
//!
//! # Type families
//!
//! **Core types** — always available, no feature flags:
//!
//! - [`Edn<'a>`](Edn) — parsed value tree. Borrows string data from the
//!   input buffer via `'a`. Call [`Edn::into_owned`] to get an `Edn<'static>`
//!   when the tree must outlive the source.
//! - [`EdnKeyword<'a>`](EdnKeyword), [`EdnSymbol<'a>`](EdnSymbol) — EDN `:keyword`
//!   and `symbol` values.
//! - [`EdnMap<'a>`](EdnMap), [`EdnSet<'a>`](EdnSet),
//!   [`EdnSeq<'a>`](EdnSeq) — map, set, and ordered-sequence containers.
//! - [`EdnKeyRef`] — borrow-friendly lookup key for maps and sets without
//!   allocating an `Edn` node.
//! - [`FromEdn`], [`ToEdn`] — conversion traits.
//! - [`ParseConfig`], [`FormatConfig`] — reader and writer configuration.
//! - [`Reader`] — streaming pull parser.
//! - [`EdnMapHelper`] — keyword-keyed map reader with required/optional
//!   field tracking and unknown-key detection.
//! - [`EdnStreamDeserializer`] — byte-level streaming parser for fused
//!   `FromEdn::from_edn_stream` overrides.
//!
//! **[`serde`] module** — wrapper types and serde-feature functions:
//!
//! Wrapper types ([`EdnKeyword`], [`EdnSymbol`], [`serde::EdnList`],
//! [`serde::EdnSet`], [`serde::EdnTagged`],
//! [`serde::DynEdn`]) carry EDN-only constructs through any serialization
//! format. Through the EDN serializer they preserve full fidelity; through
//! JSON or other formats they degrade to the closest equivalent.
//!
//! With the `serde` feature enabled, the module also re-exports
//! [`serde::from_str`], [`serde::to_string`], [`serde::EdnDeserializer`],
//! [`serde::EdnSerializer`], and related functions.
//!
//! # Lifetimes
//!
//! `Edn<'a>` borrows string data from the input buffer. This avoids
//! allocation for the common parse-inspect-discard pattern:
//!
//! ```rust
//! # use umol_edn::{read_string, Edn};
//! let input = r#"{:name "water" :atoms ["H" "H" "O"]}"#;
//! let edn = read_string(input).unwrap();
//! // `edn` borrows from `input` — no heap copies for string values.
//! ```
//!
//! When the tree must outlive the input, call [`Edn::into_owned`] to get
//! an `Edn<'static>`.
//!
//! For [`FromEdn`] implementations: types that own all their data implement
//! `FromEdn<'de>` for any `'de`. Types that borrow strings tie `'de` to
//! their own lifetime. See the [`FromEdn`] trait docs for details.
//!
//! # Features
//!
//! | Feature | Adds |
//! |---|---|
//! | `serde` | [`serde::from_str`], [`serde::to_string`], [`serde::EdnDeserializer`], [`serde::EdnSerializer`] |
//! | `bignum` | `Edn::BigInt`, `Edn::BigDecimal`, [`serde::EdnBigInt`], [`serde::EdnBigDecimal`] |
//! | `jiff` | Read `#inst`, compare by timestamp and convert `jiff::Timestamp` with `inst_to_edn` |
//! | `uuid` | Read `#uuid`, compare by UUID and convert `uuid::Uuid` with `uuid_to_edn` |
//! | `macros` | `#[derive(FromEdn, ToEdn)]`, `edn!` literal macro, field/container attributes |
//!
//! If you rename `umol-edn` in Cargo.toml, `edn!` and both derives use the
//! new name automatically. For example, a dependency named `edn` lets you
//! write `use edn::{edn, FromEdn, ToEdn};`.
//!
//! # Derive attributes
//!
//! The `macros` feature enables `#[derive(FromEdn)]` and `#[derive(ToEdn)]`.
//! The derives support types without generic parameters. Implement the
//! traits directly for types with lifetime, type or const parameters.
//!
//! ## Container attributes (`#[edn(...)]` on the type)
//!
//! | Attribute | Derives | Effect |
//! |---|---|---|
//! | `transparent` | Both | Single-field struct delegates to inner type |
//! | `deny_unknown_fields` | `FromEdn` | Error on unrecognized map keys |
//! | `default` | `FromEdn` | Default missing named fields on structs and enum variants |
//!
//! ## Field attributes (`#[edn(...)]` on a field)
//!
//! Both derives check field and variant names at compile time. Use a valid
//! keyword name without the leading colon, such as `#[edn(rename = "app/é")]`.
//! Within a struct or named variant, keys must be distinct after renaming or
//! kebab-case conversion. Only `skip` exempts a field.
//!
//! | Attribute | Derives | Effect |
//! |---|---|---|
//! | `rename = "key"` | Both | Override the EDN keyword for this field |
//! | `default` | `FromEdn` | Use `Default::default()` when key is missing |
//! | `skip` | Both | Omit the key or tuple position and use `Default::default()` on input |
//! | `skip_if = "path"` | `ToEdn` | Omit the field when `path(&field)` is true. The predicate may share the field's name. |
//!
//! A newtype variant with its only field skipped uses the unit spelling.
//! A transparent wrapper with its field skipped writes `nil` and consumes
//! one ignored input form.
//!
//! ## Variant attributes (`#[edn(...)]` on an enum variant)
//!
//! Each variant must have a distinct EDN name. For a unit variant named
//! `DarkBlue`, `FromEdn` accepts `:dark-blue`, `"dark-blue"` and
//! `{:dark-blue nil}`. `ToEdn` always writes `:dark-blue`.
//!
//! | Attribute | Derives | Effect |
//! |---|---|---|
//! | `rename = "key"` | Both | Override the variant's kebab-case name |
//!
//! # ParseConfig / FormatConfig
//!
//! [`read_string`], [`read_all`] and [`Reader`] reject duplicate map keys
//! and set members by default.
//! [`DuplicateKeyPolicy::LastWins`] applies only to maps.
//! [`ParseConfig`] also controls custom tag readers and whether user tags
//! may omit a namespace. Reading `#inst` requires `jiff` and reading
//! `#uuid` requires `uuid`. A missing feature produces [`ParseError::UnsupportedFeature`]
//! before the reader processes the payload. With the feature enabled,
//! the reader validates the string before calling a custom reader.
//! Skipping, slicing, direct construction and writing work with either
//! feature disabled. [`FormatConfig`] controls indentation, line width
//! and map key sorting.
//!
//! ```rust
//! # use umol_edn::{read_string_with, ParseConfig, DuplicateKeyPolicy};
//! let mut cfg = ParseConfig::default();
//! cfg.duplicate_keys = DuplicateKeyPolicy::LastWins;
//! let edn = read_string_with(r#"{:a 1 :a 2}"#, &cfg).unwrap();
//! ```

#[cfg(feature = "bignum")]
pub(crate) mod bigdecimal;
#[cfg(feature = "bignum")]
pub(crate) mod bigint;
pub(crate) mod collections;
pub(crate) mod config;
mod display;
pub(crate) mod dyn_edn;
pub(crate) mod edn;
pub(crate) mod error;
pub(crate) mod formatter;
pub(crate) mod list;
pub(crate) mod parser;
pub(crate) mod reader;
pub(crate) mod set;
pub(crate) mod streaming;
pub(crate) mod tagged;
pub(crate) mod tags;
pub(crate) mod traits;

#[cfg(feature = "serde")]
pub(crate) mod de;
#[cfg(feature = "serde")]
pub(crate) mod ser;

pub use collections::{EdnKeyRef, EdnMap, EdnMapHelper, EdnSeq, EdnSet};
pub use config::{DuplicateKeyPolicy, ParseConfig, TagFn, TagReaders};
pub use edn::{Edn, EdnKeyword, EdnSymbol};
pub use error::{DeError, EdnError, ParseError, SerError};
pub use formatter::FormatConfig;
pub use reader::{read_all, read_all_with, read_string, read_string_with, Reader};
pub use streaming::EdnStreamDeserializer;
#[cfg(feature = "jiff")]
pub use tags::inst_to_edn;
#[cfg(feature = "uuid")]
pub use tags::uuid_to_edn;
pub use traits::{FromEdn, ToEdn};
#[cfg(feature = "macros")]
/// Exactly one value must survive all discards. Joint punctuation such as
/// `...` and `>=` forms a single symbol. Commas separate ambiguous tokens.
///
/// ```rust
/// use umol_edn::{edn, Edn};
/// assert_eq!(edn!(1 #_ 2), Edn::Int(1));
/// assert_eq!(edn!(first-name), Edn::symbol("first-name"));
/// assert_eq!(edn!("[1 2]"), Edn::string("[1 2]"));
/// ```
///
/// A second value, an incomplete discard or an invalid name fails to compile.
///
/// ```compile_fail
/// use umol_edn::edn;
/// let _ = edn!(1 2);
/// ```
///
/// ```compile_fail
/// use umol_edn::edn;
/// let _ = edn!(1 #_);
/// ```
///
/// ```compile_fail
/// use umol_edn::edn;
/// let _ = edn!(:0);
/// ```
///
/// Construction panics on duplicate keys or members. Rust normalizes
/// `Å` and `Å` to the same identifier. Lists and vectors with equal
/// elements also collide. Use [`read_string`] for exact name spellings.
pub use umol_edn_macros::edn;
#[cfg(feature = "macros")]
pub use umol_edn_macros::{FromEdn, ToEdn};

pub mod serde;
