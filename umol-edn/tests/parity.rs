//! Native conversions and Serde round trips for keywords, symbols, lists,
//! sets, tagged values and, with bignum, integers and decimals.
//! DynEdn exercises nested Serde values. Selected wrappers also cover
//! struct fields, enum variants, JSON output and Serde field attributes.

#![cfg(feature = "serde")]

use std::borrow::Cow;
use std::collections::HashMap;

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;
use rstest::rstest;
use serde::{Deserialize, Serialize};
use umol_edn::serde::{
    from_str, from_str_with, from_value, to_string, to_string_pretty, to_string_with, to_value,
    DynEdn, EdnList, EdnSerializer, EdnSet, EdnTagged,
};
#[cfg(feature = "bignum")]
use umol_edn::serde::{EdnBigDecimal, EdnBigInt};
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

#[rstest]
fn test_edn_keyword_to_edn_roundtrip() {
    let k = EdnKeyword::new("foo");
    let edn = k.to_edn();
    let back = EdnKeyword::from_edn(&edn).unwrap();
    assert_eq!(k, back);
}

#[rstest]
fn test_edn_keyword_serialize_roundtrip() {
    let k = EdnKeyword::new("foo");
    let s = to_string(&k).unwrap();
    assert_eq!(s, ":foo");
    let back: EdnKeyword = from_str(&s).unwrap();
    assert_eq!(k, back);
}

#[rstest]
fn test_to_string_keyword_struct() {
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

#[rstest]
fn test_edn_keyword_serialize_json() {
    let k = EdnKeyword::new("foo");
    let j = serde_json::to_string(&k).unwrap();
    assert_eq!(j, "\"foo\"");
    let back: EdnKeyword = serde_json::from_str(&j).unwrap();
    assert_eq!(back, k);
}

#[rstest]
fn test_edn_keyword_from_edn_error() {
    let edn = Edn::Str(Cow::Borrowed("not a keyword"));
    assert_eq!(
        EdnKeyword::from_edn(&edn),
        Err(DeError::TypeMismatch {
            expected: "keyword",
            got: "string",
            path: vec![]
        })
    );
}

#[rstest]
fn test_edn_keyword_deserialize_string() {
    let kw: EdnKeyword = from_str(r#""bar""#).unwrap();
    assert_eq!(kw.as_str(), "bar");
}

#[rstest]
fn test_edn_symbol_to_edn_roundtrip() {
    let s = EdnSymbol::new("sym");
    let edn = s.to_edn();
    let back = EdnSymbol::from_edn(&edn).unwrap();
    assert_eq!(s, back);
}

#[rstest]
fn test_edn_symbol_serialize_roundtrip() {
    let s = EdnSymbol::new("sym");
    let ser = to_string(&s).unwrap();
    assert_eq!(ser, "sym");
    let back: EdnSymbol = from_str(&ser).unwrap();
    assert_eq!(s, back);
}

#[rstest]
fn test_edn_symbol_serialize_json() {
    let s = EdnSymbol::new("sym");
    let j = serde_json::to_string(&s).unwrap();
    assert_eq!(j, "\"sym\"");
}

#[rstest]
fn test_edn_symbol_deserialize_error() {
    assert_eq!(
        from_str::<EdnSymbol>(":foo"),
        Err(EdnError::De(DeError::TypeMismatch {
            expected: "symbol",
            got: "keyword",
            path: vec![]
        }))
    );
}

#[rstest]
fn test_edn_list_to_edn_roundtrip() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let edn = l.to_edn();
    assert_eq!(
        edn.as_list().unwrap(),
        &[Edn::Int(1), Edn::Int(2), Edn::Int(3)]
    );
    let back = EdnList::<i64>::from_edn(&edn).unwrap();
    assert_eq!(l, back);
}

#[rstest]
fn test_edn_list_serialize_roundtrip() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let s = to_string(&l).unwrap();
    assert_eq!(s, "(1 2 3)");
    let back: EdnList<i64> = from_str(&s).unwrap();
    assert_eq!(l, back);
}

#[rstest]
fn test_edn_list_deserialize_error() {
    assert_eq!(
        from_str::<EdnList<i64>>("[1 2 3]"),
        Err(EdnError::De(DeError::TypeMismatch {
            expected: "list",
            got: "vector",
            path: vec![]
        }))
    );
}

#[rstest]
fn test_to_string_list_struct() {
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

#[rstest]
fn test_edn_list_serialize_json() {
    let l: EdnList<i64> = vec![1, 2, 3].into();
    let j = serde_json::to_string(&l).unwrap();
    assert_eq!(j, "[1,2,3]");
    let back: EdnList<i64> = serde_json::from_str(&j).unwrap();
    assert_eq!(l, back);
}

#[rstest]
fn test_edn_set_to_edn_roundtrip() {
    let s: EdnSet<i64> = [1i64, 2, 3].into_iter().collect();
    let edn = s.to_edn();
    let back = EdnSet::<i64>::from_edn(&edn).unwrap();
    assert_eq!(s, back);
}

#[rstest]
fn test_edn_set_serialize_roundtrip() {
    let s: EdnSet<i64> = [1i64, 2, 3].into_iter().collect();
    let ser = to_string(&s).unwrap();
    assert!(ser.starts_with("#{") && ser.ends_with('}'));
    let back: EdnSet<i64> = from_str(&ser).unwrap();
    assert_eq!(s, back);
}

#[rstest]
fn test_edn_set_deserialize_error() {
    assert_eq!(
        from_str::<EdnSet<i64>>("[1 2 3]"),
        Err(EdnError::De(DeError::TypeMismatch {
            expected: "set",
            got: "vector",
            path: vec![]
        }))
    );
}

#[rstest]
fn test_edn_set_serialize_json() {
    let s: EdnSet<i64> = [7i64].into_iter().collect();
    let j = serde_json::to_string(&s).unwrap();
    assert_eq!(j, "[7]");
}

#[rstest]
fn test_edn_tagged_to_edn_roundtrip() {
    let t = EdnTagged::new("score".to_string(), 17i64);
    let edn = t.to_edn();
    let back = EdnTagged::<i64>::from_edn(&edn).unwrap();
    assert_eq!(t, back);
}

#[rstest]
fn test_edn_tagged_serialize_roundtrip() {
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

#[rstest]
fn test_edn_tagged_serialize_json() {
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
#[rstest]
fn test_edn_big_int_to_edn_roundtrip() {
    let integer = BigInt::from(12345678901234567890u64);
    let value = EdnBigInt::new(integer.clone());
    let tree = value.to_edn();
    assert_eq!(tree, Edn::BigInt(integer));
    assert_eq!(EdnBigInt::from_edn(&tree).unwrap(), value);
    let text = to_string(&value).unwrap();
    assert_eq!(text, "12345678901234567890N");
    assert_eq!(from_str::<EdnBigInt>(&text).unwrap(), value);
}

#[cfg(feature = "bignum")]
#[rstest]
fn test_edn_big_int_serialize_json() {
    let value = EdnBigInt::new(BigInt::from(17));
    let json = serde_json::to_string(&value).unwrap();
    assert_eq!(json, "\"17\"");
    assert_eq!(serde_json::from_str::<EdnBigInt>(&json).unwrap(), value);
}

#[cfg(feature = "bignum")]
#[rstest]
fn test_edn_big_decimal_to_edn_roundtrip() {
    let value = EdnBigDecimal::new(BigDecimal::new(314159.into(), 5));
    let tree = value.to_edn();
    assert_eq!(tree, Edn::BigDecimal(value.clone()));
    assert_eq!(EdnBigDecimal::from_edn(&tree).unwrap(), value);
    let text = to_string(&value).unwrap();
    assert_eq!(text, "3.14159M");
    assert_eq!(from_str::<EdnBigDecimal>(&text).unwrap(), value);
}

#[rstest]
#[case::nil("nil")]
#[case::bool("true")]
#[case::keyword(":kw")]
#[case::symbol("sym")]
#[case::set("#{1 2}")]
#[case::map(r#"{:name "salt" :count 2}"#)]
#[case::tagged(r#"#app/time "2026-04-08T00:00:00Z""#)]
fn test_from_str_dyn_edn_roundtrip(#[case] input: &str) {
    let v: DynEdn = from_str(input).unwrap();
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[rstest]
#[case::empty("()", "[]", &[])]
#[case::integers("(1 2 3)", "[1 2 3]", &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_dyn_edn_deserialize_sequence(
    #[case] list: &str,
    #[case] vector: &str,
    #[case] expected: &[Edn<'_>],
) {
    let parsed_list = from_str::<DynEdn>(list).unwrap();
    let parsed_vector = from_str::<DynEdn>(vector).unwrap();
    let list_text = to_string(&parsed_list).unwrap();
    let vector_text = to_string(&parsed_vector).unwrap();
    assert_eq!(list_text, list);
    assert_eq!(vector_text, vector);
    for value in [parsed_list, from_str(&list_text).unwrap()] {
        assert_eq!(value.as_edn().as_list().unwrap(), expected);
    }
    for value in [parsed_vector, from_str(&vector_text).unwrap()] {
        assert_eq!(value.as_edn().as_vector().unwrap(), expected);
    }
}

#[rstest]
fn test_to_string_dyn_edn_field() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct S {
        meta: DynEdn,
    }
    let v = S {
        meta: DynEdn::parse("(1 :two [3 4])").unwrap(),
    };
    let s = to_string(&v).unwrap();
    assert_eq!(s, "{:meta (1 :two [3 4])}");
    let back: S = from_str(&s).unwrap();
    assert_eq!(v, back);
    let [Edn::Int(1), Edn::Keyword(key), Edn::Vector(pair)] = back.meta.as_edn().as_list().unwrap()
    else {
        panic!("expected an integer, a keyword and a vector");
    };
    assert_eq!(key.as_str(), "two");
    assert_eq!(pair.as_ref(), &[Edn::Int(3), Edn::Int(4)]);
}

#[rstest]
fn test_from_str_default() {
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

#[rstest]
fn test_to_string_rename() {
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

#[rstest]
fn test_to_string_flatten() {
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

#[rstest]
fn test_to_string_wrappers() {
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

#[rstest]
fn test_to_string_hash_map() {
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
fn test_from_str_primitive(#[case] input: &str, #[case] expected: Edn<'static>) {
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
