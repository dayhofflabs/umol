use std::borrow::Cow;

#[cfg(feature = "serde")]
use ::serde::de::value::{Error as SerdeValueError, I64Deserializer};
#[cfg(feature = "serde")]
use ::serde::de::{IntoDeserializer, Visitor};
#[cfg(feature = "serde")]
use ::serde::{Deserialize, Serialize};
use rstest::rstest;

use super::DynEdn;
#[cfg(feature = "serde")]
use super::ValueVisitor;
#[cfg(feature = "serde")]
use crate::serde::{from_str, to_string, to_value};
use crate::{read_string, Edn, EdnStreamDeserializer, FromEdn, ParseConfig, ToEdn};
#[cfg(feature = "serde")]
use crate::{EdnKeyword, EdnSeq};

#[rstest]
#[case::nil("nil", Edn::Nil)]
#[case::boolean("true", Edn::Bool(true))]
#[case::integer("7", Edn::Int(7))]
fn test_dyn_edn_parse(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(DynEdn::parse(input).unwrap().as_edn(), &expected);
}

#[rstest]
fn test_dyn_edn_parse_roundtrip() {
    let input = "{:name \"salt\" :atoms [:Na :Cl]}";
    let v = DynEdn::parse(input).unwrap();
    let s = v.to_string();
    let v2 = DynEdn::parse(&s).unwrap();
    let atoms = v2
        .as_edn()
        .get_keyword("atoms")
        .unwrap()
        .as_vector()
        .unwrap();
    assert_eq!(atoms, &[Edn::keyword("Na"), Edn::keyword("Cl")]);
    assert_eq!(v, v2);
}

#[rstest]
fn test_dyn_edn_parse_tagged() {
    let v = DynEdn::parse(r#"#app/time "2026-04-08T00:00:00Z""#).unwrap();
    let Edn::Tagged(tag, inner) = v.as_edn() else {
        panic!("expected tagged, got {:?}", v.as_edn());
    };
    assert_eq!(tag.as_ref(), "app/time");
    assert_eq!(
        inner.as_ref(),
        &Edn::Str(Cow::Borrowed("2026-04-08T00:00:00Z"))
    );
}

#[rstest]
fn test_dyn_edn_from_edn() {
    let values = {
        let input = String::from(r#"#app/note ("λ" "a\nb")"#);
        let tree = read_string(&input).unwrap();
        [
            DynEdn::from(&tree),
            DynEdn::from_edn(&tree).unwrap(),
            DynEdn::from_edn_str(&input).unwrap(),
        ]
    };
    for value in values {
        let Edn::Tagged(Cow::Owned(tag), payload) = value.as_edn() else {
            panic!("expected an owned tag");
        };
        assert_eq!(tag, "app/note");
        let Edn::List(items) = payload.as_ref() else {
            panic!("expected a list");
        };
        let [Edn::Str(Cow::Owned(name)), Edn::Str(Cow::Owned(text))] = items.as_ref() else {
            panic!("expected owned strings");
        };
        assert_eq!(name, "λ");
        assert_eq!(text, "a\nb");
    }
}

#[rstest]
fn test_dyn_edn_from_edn_stream() {
    let mut stream = EdnStreamDeserializer::new("#_ [0] [1 2 3]:end");
    let value = DynEdn::from_edn_stream(&mut stream).unwrap();
    let Edn::Vector(items) = value.to_edn() else {
        panic!("expected a vector");
    };
    assert_eq!(items.as_ref(), &[Edn::Int(1), Edn::Int(2), Edn::Int(3)]);
    assert_eq!(stream.read_keyword_name(), Ok("end"));
}

#[rstest]
fn test_dyn_edn_fmt() {
    let v = DynEdn::parse(":foo").unwrap();
    assert_eq!(v.to_string(), ":foo");
}

#[rstest]
fn test_dyn_edn_from_str() {
    let v: DynEdn = "(1 2 3)".parse().unwrap();
    assert_eq!(
        v.as_edn().as_list().unwrap(),
        &[Edn::Int(1), Edn::Int(2), Edn::Int(3)]
    );
}

#[cfg(feature = "serde")]
#[rstest]
#[case::nil("nil", Edn::Nil)]
#[case::bool_true("true", Edn::Bool(true))]
#[case::bool_false("false", Edn::Bool(false))]
#[case::positive_int("7", Edn::Int(7))]
#[case::negative_int("-3", Edn::Int(-3))]
#[case::float("2.5", Edn::Float(2.5))]
#[case::string(r#""hi""#, Edn::Str(Cow::Borrowed("hi")))]
#[case::char(r#"\a"#, Edn::Char('a'))]
fn test_dyn_edn_deserialize_primitives(#[case] input: &str, #[case] expected: Edn<'static>) {
    let v: DynEdn = from_str(input).unwrap();
    assert_eq!(v.as_edn(), &expected);
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
#[case::keyword(":name/foo", Edn::keyword("name/foo"))]
#[case::symbol("sym", Edn::symbol("sym"))]
#[case::hyphen("my-sym", Edn::symbol("my-sym"))]
fn test_dyn_edn_deserialize_identifier(#[case] input: &str, #[case] expected: Edn<'_>) {
    let value = from_str::<DynEdn>(input).unwrap();
    assert_eq!(value.as_edn(), &expected);
    let text = to_string(&value).unwrap();
    assert_eq!(text, input);
    assert_eq!(from_str::<DynEdn>(&text).unwrap(), value);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_sequence() {
    let items = [Edn::Int(1), Edn::Int(2), Edn::Int(3)];
    let list = DynEdn::new(Edn::List(items.clone().into_iter().collect()));
    let vector = DynEdn::new(Edn::Vector(items.clone().into_iter().collect()));
    assert_eq!(to_value(&list).unwrap().as_list().unwrap(), items);
    assert_eq!(to_value(&vector).unwrap().as_vector().unwrap(), items);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_set() {
    let v: DynEdn = from_str("#{1 2 3}").unwrap();
    assert!(matches!(v.as_edn(), Edn::Set(_)));
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert!(matches!(v2.as_edn(), Edn::Set(_)));
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
#[case::empty("#{}")]
#[case::nested("#{#app/steps #{(3 1)}}")]
fn test_dyn_edn_deserialize_set(#[case] input: &str) {
    let value = from_str::<DynEdn>(input).unwrap();
    assert_eq!(value.as_edn(), &read_string(input).unwrap());
    assert_eq!(to_string(&value).unwrap(), input);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_map() {
    let v: DynEdn = from_str("{:a 1 :b 2}").unwrap();
    assert!(matches!(v.as_edn(), Edn::Map(_)));
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_from_str_tagged() {
    let v: DynEdn = from_str(r#"#app/time "2026-04-08T00:00:00Z""#).unwrap();
    let Edn::Tagged(tag, inner) = v.as_edn() else {
        panic!("expected tagged, got {:?}", v.as_edn());
    };
    assert_eq!(tag.as_ref(), "app/time");
    assert_eq!(
        inner.as_ref(),
        &Edn::Str(Cow::Borrowed("2026-04-08T00:00:00Z"))
    );
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_nested() {
    let input = r#"{:name "salt" :atoms [:Na :Cl] :count 2}"#;
    let v: DynEdn = from_str(input).unwrap();
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_in_struct() {
    #[derive(Serialize, Deserialize, PartialEq, Debug)]
    struct Wrapper {
        name: String,
        data: DynEdn,
    }
    let input = r#"{:name "thing" :data (1 :two 3)}"#;
    let w: Wrapper = from_str(input).unwrap();
    assert_eq!(w.name, "thing");
    assert_eq!(
        w.data.as_edn().as_list().unwrap(),
        &[Edn::Int(1), Edn::keyword("two"), Edn::Int(3)]
    );
    let s = to_string(&w).unwrap();
    assert_eq!(s, input);
    let w2: Wrapper = from_str(&s).unwrap();
    assert_eq!(w, w2);
}

#[cfg(all(feature = "serde", feature = "bignum"))]
#[rstest]
fn test_dyn_edn_serialize_big_int() {
    let v: DynEdn = from_str("123456789012345678901234567890N").unwrap();
    assert!(matches!(v.as_edn(), Edn::BigInt(_)));
    let s = to_string(&v).unwrap();
    assert_eq!(s, "123456789012345678901234567890N");
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(all(feature = "serde", feature = "bignum"))]
#[rstest]
fn test_dyn_edn_serialize_big_decimal() {
    let v: DynEdn = from_str("3.14159265358979323846M").unwrap();
    assert!(matches!(v.as_edn(), Edn::BigDecimal(_)));
    let s = to_string(&v).unwrap();
    let v2: DynEdn = from_str(&s).unwrap();
    assert_eq!(v, v2);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_json() {
    let v = DynEdn(Edn::Int(17));
    let json = serde_json::to_string(&v).unwrap();
    assert_eq!(json, "17");
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    assert_eq!(back, v);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_json_keyword() {
    let v = DynEdn(Edn::Keyword(EdnKeyword::owned("foo".to_string())));
    let json = serde_json::to_string(&v).unwrap();
    assert_eq!(json, "\"foo\"");
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    assert_eq!(back.as_edn(), &Edn::Str(Cow::Owned("foo".to_string())));
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_json_list() {
    let v = DynEdn(Edn::List(EdnSeq::from(vec![Edn::Int(1), Edn::Int(2)])));
    let json = serde_json::to_string(&v).unwrap();
    assert_eq!(json, "[1,2]");
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    assert_eq!(
        back.as_edn().as_vector().unwrap(),
        &[Edn::Int(1), Edn::Int(2)]
    );
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_json_map() {
    let v: DynEdn = from_str(r#"{"a" 1 "b" 2}"#).unwrap();
    let json = serde_json::to_string(&v).unwrap();
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    assert_eq!(v, back);
}

#[test]
fn test_dyn_edn_default() {
    assert_eq!(DynEdn::default(), DynEdn(Edn::Nil));
}

#[test]
fn test_dyn_edn_new() {
    let v = DynEdn::new(Edn::Int(5));
    assert_eq!(v.as_edn(), &Edn::Int(5));
}

#[test]
fn test_dyn_edn_from_borrowed_edn() {
    let edn = Edn::Str(Cow::Borrowed("hello"));
    let v = DynEdn::from(&edn);
    assert_eq!(v.as_edn(), &Edn::Str(Cow::Owned("hello".to_string())));
}

#[test]
fn test_dyn_edn_into_edn() {
    let v = DynEdn(Edn::Int(8));
    assert_eq!(v.into_edn(), Edn::Int(8));
}

#[test]
fn test_dyn_edn_into_conversion() {
    let v = DynEdn(Edn::Bool(true));
    let edn: Edn<'static> = v.into();
    assert_eq!(edn, Edn::Bool(true));
}

#[test]
fn test_dyn_edn_parse_error() {
    assert!(DynEdn::parse("[unclosed").is_err());
}

#[test]
fn test_dyn_edn_from_str_error() {
    assert!("[unclosed".parse::<DynEdn>().is_err());
}

#[test]
fn test_dyn_edn_parse_with() {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    let v = DynEdn::parse_with("#custom [1 2 3]", &config).unwrap();
    assert!(matches!(v.as_edn(), Edn::Tagged(_, _)));
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_null() {
    let v: DynEdn = serde_json::from_str("null").unwrap();
    assert_eq!(v.as_edn(), &Edn::Nil);
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_bool() {
    let v: DynEdn = serde_json::from_str("true").unwrap();
    assert_eq!(v.as_edn(), &Edn::Bool(true));
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_float() {
    let v: DynEdn = serde_json::from_str("2.5").unwrap();
    assert_eq!(v.as_edn(), &Edn::Float(2.5));
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_u64_overflow() {
    let result: Result<DynEdn, _> = serde_json::from_str("9223372036854775808");
    assert!(result.is_err());
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_escaped_string() {
    let v: DynEdn = serde_json::from_str(r#""line\none""#).unwrap();
    assert_eq!(v.as_edn(), &Edn::Str(Cow::Owned("line\none".to_string())));
}

#[cfg(feature = "serde")]
#[test]
fn test_dyn_edn_json_nested() {
    let v: DynEdn = serde_json::from_str(r#"[1, [2, 3], {"a": true}]"#).unwrap();
    assert!(matches!(v.as_edn(), Edn::Vector(_)));
    if let Edn::Vector(items) = v.as_edn() {
        assert_eq!(items.len(), 3);
        assert!(matches!(&items[1], Edn::Vector(_)));
        assert!(matches!(&items[2], Edn::Map(_)));
    }
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_json_set() {
    let v: DynEdn = from_str("#{1 2 3}").unwrap();
    let json = serde_json::to_string(&v).unwrap();
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    let mut items = back.as_edn().as_vector().unwrap().to_vec();
    items.sort();
    assert_eq!(items, [Edn::Int(1), Edn::Int(2), Edn::Int(3)]);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_dyn_edn_serialize_tagged_json() {
    let v: DynEdn = from_str(r#"#app/time "2026-04-08T00:00:00Z""#).unwrap();
    let json = serde_json::to_string(&v).unwrap();
    assert_eq!(json, r#"["app/time","2026-04-08T00:00:00Z"]"#);
    let back: DynEdn = serde_json::from_str(&json).unwrap();
    let Edn::Vector(items) = back.as_edn() else {
        panic!("expected a vector");
    };
    assert_eq!(
        &items[..],
        [Edn::string("app/time"), Edn::string("2026-04-08T00:00:00Z")]
    );
}

#[test]
fn test_dyn_edn_from_owned_edn() {
    let edn = Edn::Int(5);
    let v: DynEdn = edn.into();
    assert_eq!(v.as_edn(), &Edn::Int(5));
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_i128() {
    let v = ValueVisitor.visit_i128::<SerdeValueError>(42).unwrap();
    assert_eq!(v.as_edn(), &Edn::Int(42));
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_i128_overflow() {
    assert!(ValueVisitor
        .visit_i128::<SerdeValueError>(i128::MAX)
        .is_err());
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_u128() {
    let v = ValueVisitor.visit_u128::<SerdeValueError>(42).unwrap();
    assert_eq!(v.as_edn(), &Edn::Int(42));
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_u128_overflow() {
    assert!(ValueVisitor
        .visit_u128::<SerdeValueError>(u128::MAX)
        .is_err());
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_string() {
    let v = ValueVisitor
        .visit_string::<SerdeValueError>("owned".to_string())
        .unwrap();
    assert_eq!(v.as_edn(), &Edn::Str(Cow::Owned("owned".to_string())));
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_none() {
    let v = ValueVisitor.visit_none::<SerdeValueError>().unwrap();
    assert_eq!(v.as_edn(), &Edn::Nil);
}

#[cfg(feature = "serde")]
#[test]
fn test_value_visitor_visit_some() {
    let deser: I64Deserializer<SerdeValueError> = 7i64.into_deserializer();
    let v = ValueVisitor.visit_some(deser).unwrap();
    assert_eq!(v.as_edn(), &Edn::Int(7));
}
