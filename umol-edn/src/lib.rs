#![cfg_attr(docsrs, feature(doc_cfg))]

//! Read, convert and write EDN (Extensible Data Notation).
//!
//! The [crate specification](https://github.com/dayhofflabs/umol/blob/0e30add06aca805c11c3c2b092fdd120c37e03d6/umol-edn/spec/edn-spec.md)
//! describes the supported grammar, extensions, equality rules and reader limits.
//!
//! # Choosing a reader
//!
//! | Goal | Entry point | What it builds |
//! | --- | --- | --- |
//! | Inspect one form | [`read_string`] or [`read_string_with`] | One [`Edn`] tree |
//! | Read several forms | [`Reader`], [`read_all`] or [`read_all_with`] | One tree at a time or a vector of trees |
//! | Convert an existing tree | [`FromEdn::from_edn`] | A Rust value, borrowing from the input where supported |
//! | Convert one complete input | [`FromEdn::from_edn_str`] | A Rust value via the type's cursor reader |
//! | Read part of an input | [`FromEdn::from_edn_stream`] or [`EdnStreamDeserializer`] | One value or a slice, leaving the cursor at the next boundary |
//! | Use an existing `Deserialize` implementation | `serde::from_str` or `serde::EdnStreamDeserializer` | A tree per form, then the Rust value |
//!
//! A tree can borrow names and unescaped strings. Escapes require decoding
//! into owned text and collections have their own storage. [`Edn::into_owned`]
//! detaches the tree from the input.
//!
//! ```rust
//! use std::borrow::Cow;
//! use umol_edn::{read_string, Edn};
//!
//! let row = read_string(r#"{:city "Lyon" :address "Rue du Port\nLyon"}"#).unwrap();
//! assert!(matches!(row["city"], Edn::Str(Cow::Borrowed("Lyon"))));
//! assert!(matches!(row["address"], Edn::Str(Cow::Owned(_))));
//! ```
//!
//! # Native conversion
//!
//! The default [`FromEdn::from_edn_stream`] builds a tree for one value.
//! Native derives, common scalars and sequences read directly. Each nested
//! type chooses its own implementation. The cursor can also skip a form
//! after checking just its [readability](EdnStreamDeserializer::read_value_slice).
//!
//! ```rust
//! use umol_edn::{EdnStreamDeserializer, FromEdn};
//!
//! let mut input = EdnStreamDeserializer::new("[7 9] :end");
//! let pair = <(i64, i64)>::from_edn_stream(&mut input).unwrap();
//! assert_eq!(pair, (7, 9));
//! assert_eq!(input.read_keyword_name().unwrap(), "end");
//! input.expect_eof().unwrap();
//! ```
//!
//! [`ToEdn::to_edn`] returns an `Edn<'static>` tree that can outlive the
//! receiver. It copies dynamic strings and can borrow static names.
//! Use `to_string()` for compact output with sorted maps and sets or
//! [`Edn::to_string_with`] for configurable layout. For values constructed
//! directly, see [`Edn`] for the requirements on names, payloads and floats.
//!
//! # Serde
//!
//! The [`serde`] module provides wrappers such as [`serde::DynEdn`] in every
//! build. The `serde` feature adds Serde conversions. `serde::from_value`
//! consumes a tree and `serde::from_value_ref` clones it. `serde::to_string`
//! writes compact EDN directly. `serde::to_string_pretty` and
//! `serde::to_string_with` build a tree with `serde::to_value` before layout.
//! Other formats can lose EDN type distinctions or reject a value, for
//! example a map with a vector key in JSON.
//!
//! # Features
//!
//! No optional features are enabled by default.
//!
//! | Feature | Adds |
//! | --- | --- |
//! | `macros` | Native derives and the `edn!` literal constructor |
//! | `serde` | Serde traits, adapters and conversion functions in [`serde`] |
//! | `indexmap` | Native `IndexMap` conversions. [`EdnMap`] still has unspecified iteration order. |
//! | `bignum` | `N` integers, `M` decimals, integer promotion beyond `i64` and the corresponding wrappers |
//! | `jiff` | Read `#inst`, compare by timestamp and convert `jiff::Timestamp` with `inst_to_edn` |
//! | `uuid` | Read `#uuid`, compare by UUID and convert `uuid::Uuid` with `uuid_to_edn` |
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
//! ```rust
//! # #[cfg(feature = "macros")]
//! # {
//! use umol_edn::{FromEdn, ToEdn};
//!
//! #[derive(FromEdn, ToEdn)]
//! struct City {
//!     city_name: String,
//!     population: Option<u32>,
//! }
//!
//! let city = City::from_edn_str(r#"{:city-name "Lyon"}"#).unwrap();
//! assert_eq!(city.population, None);
//! assert_eq!(city.to_edn().to_string(), r#"{:city-name "Lyon"}"#);
//! # }
//! ```
//!
//! ## Container attributes (`#[edn(...)]` on the type)
//!
//! | Attribute | Derives | Effect |
//! |---|---|---|
//! | `transparent` | Both | Single-field struct delegates to inner type |
//! | `deny_unknown_fields` | `FromEdn` | Reject unrecognized map keys on a named struct |
//! | `default` | `FromEdn` | Default missing named fields on structs and enum variants |
//!
//! `transparent` requires a single named or tuple field. For `FromEdn` it
//! cannot be combined with other container attributes.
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
//! A missing named `Option<T>` field becomes `None`. A present value,
//! including `nil`, is read as `T`. On output `None` omits the field unless
//! `skip_if` supplies a predicate, in which case that predicate decides.
//! A newtype variant with its only field skipped uses the unit spelling.
//! A transparent wrapper with its field skipped writes `nil` and consumes
//! one ignored input form.
//!
//! ## Variant attributes (`#[edn(...)]` on an enum variant)
//!
//! Each variant must have a distinct EDN name. For a unit variant named
//! `DarkBlue`, `FromEdn` accepts `:dark-blue`, `"dark-blue"` and
//! `{:dark-blue nil}`. `ToEdn` always writes `:dark-blue`. Data variants use
//! a single-entry map such as `{:count 3}`, `{:point [3 5]}` or
//! `{:size {:width 3 :height 5}}`.
//!
//! | Attribute | Derives | Effect |
//! |---|---|---|
//! | `rename = "key"` | Both | Override the variant's kebab-case name |
//!
//! # Reader settings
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
//! feature disabled. For equality of directly constructed tags, see [`Edn`].
//!
//! ```rust
//! # use umol_edn::{read_string_with, ParseConfig, DuplicateKeyPolicy};
//! let mut cfg = ParseConfig::default();
//! cfg.duplicate_keys = DuplicateKeyPolicy::LastWins;
//! let edn = read_string_with("{:a 1 :a 2}", &cfg).unwrap();
//! assert_eq!(edn["a"].as_i64(), Some(2));
//! ```

#[cfg(feature = "bignum")]
mod bigdecimal;
mod collections;
mod config;
mod edn;
mod error;
mod format;
mod parser;
mod tags;
mod traits;

pub use collections::{EdnKeyRef, EdnMap, EdnMapHelper, EdnSeq, EdnSet};
pub use config::{DuplicateKeyPolicy, ParseConfig, TagFn, TagReaders};
pub use edn::{Edn, EdnKeyword, EdnSymbol};
pub use error::{DeError, EdnError, ParseError, SerError};
pub use format::FormatConfig;
pub use parser::tree::{read_all, read_all_with, read_string, read_string_with, Reader};
pub use parser::EdnStreamDeserializer;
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
/// Implement [`FromEdn`](trait@FromEdn) to read a struct or enum from an EDN tree or cursor.
///
/// # Field names
///
/// Read a map by giving each field a distinct keyword name.
///
/// ```rust
/// use umol_edn::FromEdn;
///
/// #[derive(FromEdn)]
/// struct Range {
///     start: i64,
///     #[edn(rename = "end")]
///     stop: i64,
/// }
///
/// let range = Range::from_edn_str("{:start 2 :end 5}").unwrap();
/// assert_eq!((range.start, range.stop), (2, 5));
/// ```
///
/// Omit the leading colon in a rename.
///
/// ```compile_fail
/// use umol_edn::FromEdn;
///
/// #[derive(FromEdn)]
/// struct Range {
///     start: i64,
///     #[edn(rename = ":end")]
///     stop: i64,
/// }
/// ```
///
/// Here both fields would read `:start`.
///
/// ```compile_fail
/// use umol_edn::FromEdn;
///
/// #[derive(FromEdn)]
/// struct Range {
///     start: i64,
///     #[edn(rename = "start")]
///     stop: i64,
/// }
/// ```
///
/// # Transparent wrappers
///
/// A transparent wrapper reads its field directly.
///
/// ```rust
/// use umol_edn::FromEdn;
///
/// #[derive(FromEdn)]
/// #[edn(transparent)]
/// struct Count { value: i64 }
///
/// assert_eq!(Count::from_edn_str("8").unwrap().value, 8);
/// ```
///
/// The container attribute `default` supplies missing fields when reading
/// a map. It cannot be combined with `transparent`.
///
/// ```compile_fail
/// use umol_edn::FromEdn;
///
/// #[derive(FromEdn)]
/// #[edn(transparent, default)]
/// struct Count { value: i64 }
/// ```
///
/// # Supported types and attributes
pub use umol_edn_macros::FromEdn;
#[cfg(feature = "macros")]
/// Implement [`ToEdn`](trait@ToEdn) to write a struct or enum as an [`Edn`] value.
///
/// # Variant names
///
/// Write each unit variant as a distinct keyword. A rename can include
/// a namespace.
///
/// ```rust
/// use umol_edn::{Edn, ToEdn};
///
/// #[derive(ToEdn)]
/// enum Color {
///     Red,
///     #[edn(rename = "paint/crimson")]
///     Crimson,
/// }
///
/// assert_eq!(Color::Red.to_edn(), Edn::keyword("red"));
/// assert_eq!(Color::Crimson.to_edn(), Edn::keyword("paint/crimson"));
/// ```
///
/// The name after the slash cannot start with a digit.
///
/// ```compile_fail
/// use umol_edn::ToEdn;
///
/// #[derive(ToEdn)]
/// enum Color {
///     Red,
///     #[edn(rename = "paint/1")]
///     Crimson,
/// }
/// ```
///
/// Here both variants would write `:red`.
///
/// ```compile_fail
/// use umol_edn::ToEdn;
///
/// #[derive(ToEdn)]
/// enum Color {
///     Red,
///     #[edn(rename = "red")]
///     Crimson,
/// }
/// ```
///
/// # Supported types and attributes
pub use umol_edn_macros::ToEdn;

pub mod serde;
