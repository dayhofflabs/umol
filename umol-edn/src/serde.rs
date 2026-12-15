//! EDN wrappers and Serde adapters.
//!
//! [`DynEdn`], [`EdnList`], [`EdnSet`] and [`EdnTagged`] support native EDN
//! conversions in every build. The `bignum` feature adds `EdnBigInt` and
//! `EdnBigDecimal`. Enable `serde` for Serde trait implementations, adapters
//! and conversion functions. The Serde reader builds one tree per form.
//! Compact output writes directly to a string. Pretty output lays out a tree.
//!
//! With other serializers, EDN wrappers can lose type information or fail
//! if the format cannot represent the value. For example, `serde_json` can
//! write a keyword as a string but rejects the vector key in `{[1] 2}`.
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

#[cfg(feature = "bignum")]
mod bigint;
#[cfg(feature = "serde")]
mod de;
mod dyn_edn;
mod list;
#[cfg(feature = "serde")]
mod ser;
mod set;
mod tagged;

#[cfg(feature = "bignum")]
pub use bigint::EdnBigInt;
#[cfg(feature = "serde")]
pub use de::{
    from_str, from_str_with, from_value, from_value_ref, EdnDeserializer,
    StreamDeserializer as EdnStreamDeserializer,
};
pub use dyn_edn::DynEdn;
pub use list::EdnList;
#[cfg(feature = "serde")]
pub use ser::{to_string, to_string_pretty, to_string_with, to_value, EdnSerializer};
pub use set::EdnHashSet as EdnSet;
pub use tagged::EdnTagged;

#[cfg(feature = "bignum")]
pub use crate::bigdecimal::EdnBigDecimal;

#[cfg(feature = "serde")]
const KEYWORD_TOKEN: &str = "$edn::keyword";
#[cfg(feature = "serde")]
const SYMBOL_TOKEN: &str = "$edn::symbol";
#[cfg(feature = "serde")]
const LIST_TOKEN: &str = "$edn::list";
#[cfg(feature = "serde")]
const SET_TOKEN: &str = "$edn::set";
#[cfg(feature = "serde")]
const TAGGED_TOKEN: &str = "$edn::tagged";
#[cfg(feature = "serde")]
const VALUE_TOKEN: &str = "$edn::value";
#[cfg(all(feature = "serde", feature = "bignum"))]
const BIGINT_TOKEN: &str = "$edn::bigint";
#[cfg(all(feature = "serde", feature = "bignum"))]
const BIGDECIMAL_TOKEN: &str = "$edn::bigdecimal";
