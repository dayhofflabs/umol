//! Serde integration for EDN.
//!
//! This module contains everything that requires the `serde` feature:
//! serialization/deserialization functions, the EDN serde adapters, and
//! wrapper types that carry EDN-only constructs (keyword, symbol, list,
//! set, tagged literal, bignum) through any serialization format.
//!
//! # Collection conversion
//!
//! Callers must keep distinct map keys and `EdnSet` members distinct under
//! EDN equality for lossless output. For example, `None::<Option<u8>>` and
//! `Some(None)` both encode as `nil`. Compact output may contain duplicate
//! keys or members such as `{nil 1 nil 2}` or `#{nil nil}`. The default
//! reader rejects these forms. Tree and pretty output can silently replace
//! entries or merge members. Use valid, distinct keyword names for fields
//! and variants without the leading `:`. The writer uses names verbatim.
//!
//! Tuples, tuple structs, tuple variants and arrays require exactly their
//! declared length. Lists and vectors preserve positions. Sets have
//! unspecified iteration order. In a single-entry map, a tuple variant
//! requires a vector. Tagged variants also accept lists and sets.
//!
//! `EdnKeyword` accepts EDN keywords and strings. Callers supplying strings
//! are responsible for valid keyword spelling.

// -- Wrapper types (available even without the `serde` feature) -----------

#[cfg(feature = "bignum")]
pub use crate::bigdecimal::EdnBigDecimal;
#[cfg(feature = "bignum")]
pub use crate::bigint::EdnBigInt;
// -- Functions and adapters (require the `serde` feature) -----------------
#[cfg(feature = "serde")]
pub use crate::de::{
    from_str, from_str_with, from_value, from_value_ref, EdnDeserializer,
    StreamDeserializer as EdnStreamDeserializer,
};
pub use crate::dyn_edn::DynEdn;
#[cfg(feature = "serde")]
pub use crate::formatter::{to_string_pretty, to_string_with};
pub use crate::list::EdnList;
#[cfg(feature = "serde")]
pub use crate::ser::{to_string, to_value, EdnSerializer};
pub use crate::set::EdnHashSet as EdnSet;
pub use crate::tagged::EdnTagged;

#[cfg(feature = "serde")]
pub(crate) const KEYWORD_TOKEN: &str = "$edn::keyword";
#[cfg(feature = "serde")]
pub(crate) const SYMBOL_TOKEN: &str = "$edn::symbol";
#[cfg(feature = "serde")]
pub(crate) const LIST_TOKEN: &str = "$edn::list";
#[cfg(feature = "serde")]
pub(crate) const SET_TOKEN: &str = "$edn::set";
#[cfg(feature = "serde")]
pub(crate) const TAGGED_TOKEN: &str = "$edn::tagged";
#[cfg(feature = "serde")]
pub(crate) const VALUE_TOKEN: &str = "$edn::value";
#[cfg(all(feature = "serde", feature = "bignum"))]
pub(crate) const BIGINT_TOKEN: &str = "$edn::bigint";
#[cfg(all(feature = "serde", feature = "bignum"))]
pub(crate) const BIGDECIMAL_TOKEN: &str = "$edn::bigdecimal";
