//! Parity test matrix: variant × wrapper × ser/de path.
//!
//! For each EDN-specific wrapper (`EdnKeyword`, `EdnSymbol`, `EdnList`,
//! `EdnSet`, `EdnTagged`, `EdnBigInt`, `EdnBigDecimal`, `DynEdn`), this
//! suite verifies four cells:
//!
//! 1. Native `ToEdn`/`FromEdn` round-trip.
//! 2. Serde `to_string` / `from_str` round-trip over EDN.
//! 3. Serde `to_string` / `from_str` when the wrapper is a field on a
//!    normal struct (composition with the struct map dispatch).
//! 4. JSON fallback shape — the wrapper must degrade predictably when
//!    the serializer is not EDN-aware.
//!
//! Composition cases cover `EdnTagged<T>` alongside and around enum variants,
//! plus `#[serde(default)]`, `#[serde(rename)]` and `#[serde(flatten)]`.

#![cfg(feature = "serde")]

use std::borrow::Cow;
use std::collections::HashMap;

use rstest::rstest;
use serde::{Deserialize, Serialize};
use umol_edn::serde::{
    from_str, from_str_with, from_value, to_string, to_string_pretty, to_string_with, to_value,
    DynEdn, EdnList, EdnSerializer, EdnSet, EdnTagged,
};
use umol_edn::{
    read_string, DeError, Edn, EdnError, EdnKeyword, EdnSymbol, FormatConfig, FromEdn, ParseConfig,
    SerError, ToEdn,
};

/// Permit unqualified user tags in `EdnTagged<T>` and `DynEdn`.
fn from_str_permissive<'a, T: serde::Deserialize<'a>>(s: &'a str) -> T {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    from_str_with(s, &config).unwrap()
}

#[cfg(feature = "bignum")]
use umol_edn::serde::{EdnBigDecimal, EdnBigInt};

#[test]
fn test_parity_keyword_native_roundtrip() {
    let k = EdnKeyword::new("foo");
    let edn = k.to_edn();
    let back = EdnKeyword::from_edn(&edn).unwrap();
    assert_eq!(k, back);
}

#[test]
fn test_parity_keyword_serde_edn_roundtrip() {
    let k = EdnKeyword::new("foo");
    let s = to_string(&k).unwrap();
    assert_eq!(s, ":foo");
    let back: EdnKeyword = from_str(&s).unwrap();
    assert_eq!(k, back);
}

#[test]
fn test_parity_keyword_in_struct() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        tag: EdnKeyword<'static>,
    }
    let v = S {
        tag: EdnKeyword::new("active"),
    };
    let s = to_string(&v).unwrap();
    assert_eq!(s, "{:tag :active}");
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_keyword_json_fallback_is_string() {
    let k = EdnKeyword::new("foo");
    let j = serde_json::to_string(&k).unwrap();
    assert_eq!(j, "\"foo\"");
    let back: EdnKeyword = serde_json::from_str(&j).unwrap();
    assert_eq!(back, k);
}

#[test]
fn test_parity_keyword_native_rejects_string() {
    let edn = Edn::Str(Cow::Borrowed("not a keyword"));
    assert!(EdnKeyword::from_edn(&edn).is_err());
}

#[test]
fn test_parity_keyword_serde_accepts_string_for_json_interop() {
    let kw: EdnKeyword = from_str(r#""bar""#).unwrap();
    assert_eq!(kw.as_str(), "bar");
}

#[test]
fn test_parity_symbol_native_roundtrip() {
    let s = EdnSymbol::new("sym");
    let edn = s.to_edn();
    let back = EdnSymbol::from_edn(&edn).unwrap();
    assert_eq!(s, back);
}

#[test]
fn test_parity_symbol_serde_edn_roundtrip() {
    let s = EdnSymbol::new("sym");
    let ser = to_string(&s).unwrap();
    assert_eq!(ser, "sym");
    let back: EdnSymbol = from_str(&ser).unwrap();
    assert_eq!(s, back);
}

#[test]
fn test_parity_symbol_json_fallback_is_string() {
    let s = EdnSymbol::new("sym");
    let j = serde_json::to_string(&s).unwrap();
    assert_eq!(j, "\"sym\"");
}

#[test]
fn test_parity_symbol_rejects_keyword() {
    let result: Result<EdnSymbol, _> = from_str(":foo");
    assert!(result.is_err());
}

#[test]
fn test_parity_list_native_roundtrip() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let edn = l.to_edn();
    let back = EdnList::<i64>::from_edn(&edn).unwrap();
    assert_eq!(l, back);
}

#[test]
fn test_parity_list_serde_edn_roundtrip() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let s = to_string(&l).unwrap();
    assert_eq!(s, "(1 2 3)");
    let back: EdnList<i64> = from_str(&s).unwrap();
    assert_eq!(l, back);
}

#[test]
fn test_parity_list_rejects_vector() {
    let result: Result<EdnList<i64>, _> = from_str("[1 2 3]");
    assert!(result.is_err());
}

#[test]
fn test_parity_list_in_struct() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        items: EdnList<String>,
    }
    let v = S {
        items: vec!["a".into(), "b".into()].into(),
    };
    let s = to_string(&v).unwrap();
    assert_eq!(s, "{:items (\"a\" \"b\")}");
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_list_json_fallback_is_array() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let j = serde_json::to_string(&l).unwrap();
    assert_eq!(j, "[1,2,3]");
    let back: EdnList<i64> = serde_json::from_str(&j).unwrap();
    assert_eq!(l, back);
}

#[test]
fn test_parity_set_native_roundtrip() {
    let s: EdnSet<i64> = [1i64, 2, 3].into_iter().collect();
    let edn = s.to_edn();
    let back = EdnSet::<i64>::from_edn(&edn).unwrap();
    assert_eq!(s, back);
}

#[test]
fn test_parity_set_serde_edn_roundtrip() {
    let s: EdnSet<i64> = [1i64, 2, 3].into_iter().collect();
    let ser = to_string(&s).unwrap();
    assert!(ser.starts_with("#{") && ser.ends_with('}'));
    let back: EdnSet<i64> = from_str(&ser).unwrap();
    assert_eq!(s, back);
}

#[test]
fn test_parity_set_rejects_vector() {
    let result: Result<EdnSet<i64>, _> = from_str("[1 2 3]");
    assert!(result.is_err());
}

#[test]
fn test_parity_set_json_fallback_is_array() {
    let s: EdnSet<i64> = [7i64].into_iter().collect();
    let j = serde_json::to_string(&s).unwrap();
    assert_eq!(j, "[7]");
}

#[test]
fn test_parity_tagged_native_roundtrip() {
    let t = EdnTagged::new("score".to_string(), 17i64);
    let edn = t.to_edn();
    let back = EdnTagged::<i64>::from_edn(&edn).unwrap();
    assert_eq!(t, back);
}

#[test]
fn test_parity_tagged_serde_edn_roundtrip() {
    let t = EdnTagged::new("score".to_string(), 17i64);
    let s = to_string(&t).unwrap();
    assert_eq!(s, "#score 17");
    let back: EdnTagged<i64> = from_str_permissive(&s);
    assert_eq!(t, back);
}

#[rstest]
fn test_to_string_tagged_struct() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        marker: EdnTagged<String>,
    }
    let v = S {
        marker: EdnTagged::new("app/time", "2026-04-08T00:00:00Z".to_string()),
    };
    let s = to_string(&v).unwrap();
    assert_eq!(s, r#"{:marker #app/time "2026-04-08T00:00:00Z"}"#);
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_tagged_json_fallback_is_tuple() {
    let t = EdnTagged::new("score".to_string(), 17i64);
    let j = serde_json::to_string(&t).unwrap();
    assert_eq!(j, "[\"score\",17]");
    let back: EdnTagged<i64> = serde_json::from_str(&j).unwrap();
    assert_eq!(back, t);
}

#[derive(Serialize, Deserialize, PartialEq, Debug)]
enum Event {
    Click(i64),
    Key(String),
}

#[derive(Serialize, Deserialize, PartialEq, Debug)]
struct MixedTagged {
    dynamic: EdnTagged<String>,
    event: Event,
}

#[rstest]
#[case::id(
    MixedTagged {
        dynamic: EdnTagged::new("app/id", "550e8400-e29b-41d4-a716-446655440000".to_string()),
        event: Event::Click(17),
    },
    r#"{:dynamic #app/id "550e8400-e29b-41d4-a716-446655440000" :event {:Click 17}}"#
)]
#[case::user(
    MixedTagged {
        dynamic: EdnTagged::new("app/version", "v4".to_string()),
        event: Event::Key("Enter".into()),
    },
    r#"{:dynamic #app/version "v4" :event {:Key "Enter"}}"#
)]
fn test_to_string_mixed_tagged(#[case] value: MixedTagged, #[case] expected: &str) {
    let compact = to_string(&value).unwrap();
    let pretty = to_string_pretty(&value).unwrap();
    let tree = to_value(&value).unwrap();
    assert_eq!(compact, expected);
    assert_eq!(pretty, expected);
    assert_eq!(tree, read_string(expected).unwrap());
    assert_eq!(from_str::<MixedTagged>(&compact).unwrap(), value);
    assert_eq!(from_value::<MixedTagged>(tree).unwrap(), value);
}

#[rstest]
fn test_to_string_tagged_variant() {
    let value = EdnTagged::new("app/event", Event::Click(17));
    let expected = "#app/event {:Click 17}";
    assert_eq!(to_string(&value).unwrap(), expected);
    assert_eq!(to_string_pretty(&value).unwrap(), expected);
    let fmt = FormatConfig {
        line_width: None,
        ..Default::default()
    };
    assert_eq!(
        to_string_with(&value, &fmt).unwrap(),
        "#app/event {\n  :Click 17}"
    );
    assert_eq!(to_value(&value).unwrap(), read_string(expected).unwrap());
    assert_eq!(from_str::<EdnTagged<Event>>(expected).unwrap(), value);
    let dynamic = from_str::<DynEdn>(expected).unwrap();
    assert_eq!(to_string(&dynamic).unwrap(), expected);
    assert_eq!(to_value(&dynamic).unwrap(), read_string(expected).unwrap());
}

#[cfg(feature = "bignum")]
#[test]
fn test_parity_bigint_native_roundtrip() {
    use std::str::FromStr;
    let n = EdnBigInt(num_bigint::BigInt::from_str("12345678901234567890").unwrap());
    let edn = n.to_edn();
    let back = EdnBigInt::from_edn(&edn).unwrap();
    assert_eq!(n, back);
}

#[cfg(feature = "bignum")]
#[test]
fn test_parity_bigint_serde_edn_roundtrip() {
    use std::str::FromStr;
    let n = EdnBigInt(num_bigint::BigInt::from_str("12345678901234567890").unwrap());
    let s = to_string(&n).unwrap();
    assert_eq!(s, "12345678901234567890N");
    let back: EdnBigInt = from_str(&s).unwrap();
    assert_eq!(n, back);
}

#[cfg(feature = "bignum")]
#[test]
fn test_parity_bigint_json_fallback_is_string() {
    use std::str::FromStr;
    let n = EdnBigInt(num_bigint::BigInt::from_str("17").unwrap());
    let j = serde_json::to_string(&n).unwrap();
    assert_eq!(j, "\"17\"");
    let back: EdnBigInt = serde_json::from_str(&j).unwrap();
    assert_eq!(back, n);
}

#[cfg(feature = "bignum")]
#[test]
fn test_parity_bigdecimal_serde_edn_roundtrip() {
    use std::str::FromStr;

    use bigdecimal::BigDecimal;
    let d = EdnBigDecimal::new(BigDecimal::from_str("3.14159").unwrap());
    let s = to_string(&d).unwrap();
    assert_eq!(s, "3.14159M");
    let back: EdnBigDecimal = from_str(&s).unwrap();
    assert_eq!(d, back);
}

#[rstest]
#[case::nil("nil")]
#[case::bool("true")]
#[case::keyword(":kw")]
#[case::symbol("sym")]
#[case::vector("[1 2 3]")]
#[case::list("(1 2 3)")]
#[case::set("#{1 2}")]
#[case::map(r#"{:name "salt" :count 2}"#)]
#[case::tagged(r#"#app/time "2026-04-08T00:00:00Z""#)]
fn test_from_str_dyn_edn_roundtrip(#[case] input: &str) {
    let v: DynEdn = from_str(input).unwrap();
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[test]
fn test_parity_value_as_field() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        meta: DynEdn,
    }
    let v = S {
        meta: DynEdn::parse("(1 :two [3 4])").unwrap(),
    };
    let s = to_string(&v).unwrap();
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_serde_default_on_wrapper() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        name: String,
        #[serde(default)]
        kind: Option<EdnKeyword<'static>>,
    }
    let v: S = from_str(r#"{:name "x"}"#).unwrap();
    assert_eq!(
        v,
        S {
            name: "x".into(),
            kind: None
        }
    );
    let v = S {
        name: "x".into(),
        kind: Some(EdnKeyword::new("active")),
    };
    let s = to_string(&v).unwrap();
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_serde_rename_on_wrapper() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        #[serde(rename = "type")]
        kind: EdnKeyword<'static>,
    }
    let v = S {
        kind: EdnKeyword::new("molecule"),
    };
    let s = to_string(&v).unwrap();
    assert_eq!(s, "{:type :molecule}");
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_serde_flatten_over_wrapper_field() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct Inner {
        kind: EdnKeyword<'static>,
        count: i64,
    }
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct Outer {
        name: String,
        #[serde(flatten)]
        inner: Inner,
    }
    let v = Outer {
        name: "salt".into(),
        inner: Inner {
            kind: EdnKeyword::new("mineral"),
            count: 2,
        },
    };
    let s = to_string(&v).unwrap();
    let back: Outer = from_str(&s).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_parity_multiple_wrappers_in_one_struct() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        name: EdnKeyword<'static>,
        aliases: EdnList<String>,
        ids: EdnSet<i64>,
        extra: DynEdn,
    }
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    let v = S {
        name: EdnKeyword::new("salt"),
        aliases: vec!["NaCl".into(), "halite".into()].into(),
        ids: [1i64, 2, 3].into_iter().collect(),
        extra: DynEdn::parse_with("#custom {:k 1}", &config).unwrap(),
    };
    let s = to_string(&v).unwrap();
    let back: S = from_str_permissive(&s);
    assert_eq!(v, back);
}

#[test]
fn test_parity_hashmap_string_to_wrapper() {
    let mut m: HashMap<String, EdnKeyword> = HashMap::new();
    m.insert("mode".into(), EdnKeyword::new("strict"));
    m.insert("role".into(), EdnKeyword::new("admin"));
    let s = to_string(&m).unwrap();
    let back: HashMap<String, EdnKeyword> = from_str(&s).unwrap();
    assert_eq!(m, back);
}

#[rstest]
#[case::unit("nil", Edn::Nil)]
#[case::bool_true("true", Edn::Bool(true))]
#[case::bool_false("false", Edn::Bool(false))]
#[case::int("-7", Edn::Int(-7))]
#[case::float("2.5", Edn::Float(2.5))]
#[case::str(r#""abc""#, Edn::Str(Cow::Borrowed("abc")))]
fn test_parity_primitive_edn_roundtrip(#[case] input: &str, #[case] expected: Edn<'static>) {
    let v: DynEdn = from_str(input).unwrap();
    assert_eq!(v.as_edn(), &expected);
}

#[rstest]
#[case::symbol("a", "symbol")]
#[case::character(r"\a", "char")]
#[case::tagged("#app/key :a", "tagged")]
#[cfg_attr(feature = "bignum", case::integer("12N", "bigint"))]
#[cfg_attr(feature = "bignum", case::decimal("3.0M", "bigdecimal"))]
fn test_edn_keyword_deserialize_error(#[case] input: &str, #[case] got: &'static str) {
    assert_eq!(
        from_str::<EdnKeyword>(input),
        Err(EdnError::De(DeError::TypeMismatch {
            expected: "keyword or string",
            got,
            path: Vec::new(),
        }))
    );
}

#[rstest]
fn test_edn_serializer_into_string() {
    let mut serializer = EdnSerializer::new();
    let value = (EdnKeyword::new("app/data"), [1, 3]);
    value.serialize(&mut serializer).unwrap();
    assert_eq!(serializer.into_string(), to_string(&value).unwrap());
}

#[rstest]
fn test_edn_serializer_into_string_error() {
    let mut serializer = EdnSerializer::new();
    let error = (1, u64::MAX).serialize(&mut serializer).unwrap_err();
    assert_eq!(
        error,
        EdnError::Ser(SerError::OutOfRange {
            value: u64::MAX.to_string(),
            target: "i64",
        })
    );
    let _ = serializer.into_string();
}

#[rstest]
fn test_serde_to_string_u64() {
    let value = i64::MAX as u64;
    assert_eq!(to_string(&value), Ok(value.to_string()));
    assert_eq!(to_string_pretty(&value), Ok(value.to_string()));
    assert_eq!(to_value(&value), Ok(Edn::Int(i64::MAX)));
}

#[rstest]
#[case::successor(i64::MAX as u64 + 1)]
#[case::max(u64::MAX)]
fn test_serde_to_string_u64_error(#[case] value: u64) {
    let error = EdnError::Ser(SerError::OutOfRange {
        value: value.to_string(),
        target: "i64",
    });
    assert_eq!(to_string(&value), Err(error.clone()));
    assert_eq!(to_string_pretty(&value), Err(error.clone()));
    assert_eq!(to_value(&value), Err(error));
}

#[cfg(feature = "bignum")]
#[rstest]
fn test_serde_to_string_bigint() {
    let value = EdnBigInt(u64::MAX.into());
    let text = format!("{}N", u64::MAX);
    assert_eq!(to_string(&value).unwrap(), text);
    assert_eq!(to_string_pretty(&value).unwrap(), text);
    assert_eq!(to_value(&value), Ok(Edn::BigInt(u64::MAX.into())));
}

#[derive(Debug, PartialEq, Deserialize)]
struct Pair(i64, i64);

#[derive(Debug, PartialEq, Deserialize)]
enum Point {
    #[serde(rename = "app/Pair")]
    Pair(i64, i64),
}

#[rstest]
#[case::vector("[1 2]")]
#[case::list("(1 2)")]
#[case::set("#{1 2}")]
fn test_serde_from_str_positional(#[case] input: &str) {
    let (a, b) = from_str::<(i64, i64)>(input).unwrap();
    let Pair(c, d) = from_str(input).unwrap();
    let mut values = [[a, b], from_str::<[i64; 2]>(input).unwrap(), [c, d]];
    for pair in &mut values {
        if input.starts_with('#') {
            pair.sort();
        }
        assert_eq!(*pair, [1, 2]);
    }
}

#[rstest]
#[case::short_vector("[1]", 1)]
#[case::long_vector("[1 2 3]", 3)]
#[case::short_list("(1)", 1)]
#[case::long_list("(1 2 3)", 3)]
#[case::short_set("#{1}", 1)]
#[case::long_set("#{1 2 3}", 3)]
#[case::tagged("#app/coords [1 2 3]", 3)]
fn test_serde_from_str_positional_length(#[case] input: &str, #[case] len: usize) {
    for error in [
        from_str::<(i64, i64)>(input).unwrap_err(),
        from_str::<Pair>(input).unwrap_err(),
        from_str::<[i64; 2]>(input).unwrap_err(),
    ] {
        assert!(
            matches!(error, EdnError::De(DeError::Custom(ref message))
            if message.starts_with(&format!("invalid length {len},"))),
            "{error}"
        );
    }
}

#[rstest]
#[case::map("{:app/Pair [1 2]}")]
#[case::tagged("#app/Pair [1 2]")]
#[case::list("#app/Pair (1 2)")]
#[case::set("#app/Pair #{1 2}")]
fn test_serde_from_str_tuple_variant(#[case] input: &str) {
    let Point::Pair(a, b) = from_str(input).unwrap();
    if input.contains("#{") {
        assert!(matches!((a, b), (1, 2) | (2, 1)));
    } else {
        assert_eq!((a, b), (1, 2));
    }
}

#[rstest]
#[case::short_map("{:app/Pair [1]}", 1)]
#[case::long_map("{:app/Pair [1 2 3]}", 3)]
#[case::short_tagged("#app/Pair [1]", 1)]
#[case::long_tagged("#app/Pair [1 2 3]", 3)]
#[case::list("#app/Pair (1 2 3)", 3)]
#[case::set("#app/Pair #{1}", 1)]
fn test_serde_from_str_tuple_variant_length(#[case] input: &str, #[case] len: usize) {
    let error = from_str::<Point>(input).unwrap_err();
    assert!(
        matches!(error, EdnError::De(DeError::Custom(ref message))
        if message.starts_with(&format!("invalid length {len},"))),
        "{error}"
    );
}
