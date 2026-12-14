use std::borrow::Cow;

use pretty_assertions::assert_eq;
use rstest::rstest;
use winnow::error::{ErrMode, Needed};

use super::unwrap_err;
use crate::collections::{EdnMap, EdnSet};
use crate::config::{DuplicateKeyPolicy, ParseConfig};
use crate::edn::{Edn, EdnKeyword};
use crate::error::{EdnError, ParseError};
use crate::{read_all, read_string, read_string_with, Reader};

#[rstest]
#[case::nil("nil", Edn::Nil)]
#[case::true_val("true", Edn::Bool(true))]
#[case::false_val("false", Edn::Bool(false))]
fn test_read_string_literals(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input).unwrap(), expected);
}

#[rstest]
#[case::zero("0", 0)]
#[case::positive("12", 12)]
#[case::negative("-1", -1)]
#[case::plus_sign("+5", 5)]
#[case::max("9223372036854775807", i64::MAX)]
#[case::min("-9223372036854775808", i64::MIN)]
fn test_read_string_int(#[case] input: &str, #[case] expected: i64) {
    assert_eq!(read_string(input).unwrap(), Edn::Int(expected));
}

#[rstest]
#[case::one("1.0", 1.0)]
#[case::negative("-2.5", -2.5)]
#[case::exponent("1e10", 1e10)]
#[case::negative_exponent("1.5e-3", 1.5e-3)]
#[case::upper_e("1E10", 1e10)]
fn test_read_string_float(#[case] input: &str, #[case] expected: f64) {
    assert_eq!(read_string(input).unwrap(), Edn::Float(expected));
}

#[rstest]
#[case::nan("##NaN")]
#[case::inf("##Inf")]
#[case::neg_inf("##-Inf")]
#[case::huge_exponent("8E1313")]
#[case::overflow("1e999")]
#[case::neg_overflow("-1e999")]
fn test_read_string_error_special_float(#[case] input: &str) {
    assert!(read_string(input).is_err());
}

#[rstest]
#[case::empty(r#""""#, "")]
#[case::simple(r#""hello""#, "hello")]
#[case::with_space(r#""hello world""#, "hello world")]
#[case::newline(r#""line\nbreak""#, "line\nbreak")]
#[case::tab(r#""tab\there""#, "tab\there")]
#[case::quote(r#""quote\"here""#, "quote\"here")]
#[case::backslash(r#""back\\slash""#, "back\\slash")]
#[case::carriage_return(r#""cr\rhere""#, "cr\rhere")]
#[case::accent("\"é\"", "é")]
#[case::greek("\"α\"", "α")]
#[case::cjk("\"世界\"", "世界")]
#[case::mixed_unicode("\"hello é world\"", "hello é world")]
fn test_read_string_str(#[case] input: &str, #[case] expected: &str) {
    assert_eq!(
        read_string(input).unwrap(),
        Edn::Str(Cow::Owned(expected.to_string()))
    );
}

#[rstest]
#[case::lowercase("\\a", 'a')]
#[case::uppercase("\\Z", 'Z')]
#[case::newline("\\newline", '\n')]
#[case::return_char("\\return", '\r')]
#[case::space("\\space", ' ')]
#[case::tab("\\tab", '\t')]
#[case::unicode_escape("\\u0041", 'A')]
fn test_read_string_char(#[case] input: &str, #[case] expected: char) {
    assert_eq!(read_string(input).unwrap(), Edn::Char(expected));
}

#[rstest]
#[case::bare(":foo", "foo")]
#[case::namespaced(":ns/name", "ns/name")]
#[case::dotted_ns(":a.b/c", "a.b/c")]
fn test_read_string_keyword(#[case] input: &str, #[case] expected_name: &str) {
    let val = read_string(input).unwrap();
    match &val {
        Edn::Keyword(k) => assert_eq!(k.as_str(), expected_name),
        other => panic!("expected EdnKeyword, got {other:?}"),
    }
}

#[test]
fn test_keyword_namespace() {
    let k = EdnKeyword::new("ns/name");
    assert_eq!(k.namespace(), Some("ns"));
    assert_eq!(k.name(), "name");

    let k2 = EdnKeyword::new("bare");
    assert_eq!(k2.namespace(), None);
    assert_eq!(k2.name(), "bare");
}

#[rstest]
#[case::bare("foo", "foo")]
#[case::namespaced("ns/name", "ns/name")]
#[case::dotted_ns("my.ns/sym", "my.ns/sym")]
fn test_read_string_symbol(#[case] input: &str, #[case] expected_name: &str) {
    let val = read_string(input).unwrap();
    match &val {
        Edn::Symbol(s) => assert_eq!(s.as_str(), expected_name),
        other => panic!("expected EdnSymbol, got {other:?}"),
    }
}

#[rstest]
#[case::empty("()", &[])]
#[case::three_ints("(1 2 3)", &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
#[case::mixed("(nil true)", &[Edn::Nil, Edn::Bool(true)])]
fn test_read_string_list(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
    let Edn::List(items) = read_string(input).unwrap() else {
        panic!("expected list");
    };
    assert_eq!(items.as_ref(), expected);
}

#[rstest]
#[case::empty("[]", &[])]
#[case::three_ints("[1 2 3]", &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_read_string_vector(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
    let Edn::Vector(items) = read_string(input).unwrap() else {
        panic!("expected vector");
    };
    assert_eq!(items.as_ref(), expected);
}

#[test]
fn test_read_string_map() {
    let val = read_string("{:a 1 :b 2}").unwrap();
    let mut expected = EdnMap::new();
    expected.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(1));
    expected.insert(Edn::Keyword(EdnKeyword::new("b")), Edn::Int(2));
    assert_eq!(val, Edn::Map(expected));
}

#[test]
fn test_read_string_empty_map() {
    assert_eq!(read_string("{}").unwrap(), Edn::Map(EdnMap::new()));
}

#[test]
fn test_read_string_set() {
    let val = read_string("#{1 2 3}").unwrap();
    let mut expected = EdnSet::new();
    expected.insert(Edn::Int(1));
    expected.insert(Edn::Int(2));
    expected.insert(Edn::Int(3));
    assert_eq!(val, Edn::Set(expected));
}

#[test]
fn test_read_string_empty_set() {
    assert_eq!(read_string("#{}").unwrap(), Edn::Set(EdnSet::new()));
}

#[rstest]
fn test_read_string_nested() {
    let value = read_string("{:items [1 (2 3)] :flag true}").unwrap();
    let map = value.as_map().unwrap();
    assert_eq!(map.len(), 2);
    assert_eq!(map.get_keyword("flag"), Some(&Edn::Bool(true)));
    let items = map.get_keyword("items").unwrap().as_vector().unwrap();
    let [Edn::Int(1), Edn::List(pair)] = items else {
        panic!("expected an integer and a list");
    };
    assert_eq!(pair.as_ref(), &[Edn::Int(2), Edn::Int(3)]);
}

#[test]
fn test_read_string_tagged() {
    let val = read_string("#myapp/Person {:name \"Alice\"}").unwrap();
    match val {
        Edn::Tagged(tag, inner) => {
            assert_eq!(tag, "myapp/Person");
            assert!(inner.is_map());
        }
        other => panic!("expected Tagged, got {other:?}"),
    }
}

#[rstest]
#[case::leading("; comment\n12", Edn::Int(12))]
#[case::trailing("12 ; trailing", Edn::Int(12))]
fn test_read_string_comment(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input).unwrap(), expected);
}

#[rstest]
#[case::top_level("#_ foo 12", Edn::Int(12))]
#[case::in_vector("[1 #_ 2 3]", Edn::Vector(vec![Edn::Int(1), Edn::Int(3)].into()))]
#[case::in_set("#{1 #_ 1 2}", Edn::Set(EdnSet::from_iter([Edn::Int(1), Edn::Int(2)])))]
#[case::in_map("{:a 1 #_ :a}", Edn::Map(EdnMap::from_iter([(Edn::keyword("a"), Edn::Int(1))])))]
#[case::duplicate_map("#_ {:a 1 :a 2} 3", Edn::Int(3))]
#[case::duplicate_set("#_ #{1 1} 2", Edn::Int(2))]
fn test_read_string_discard(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input).unwrap(), expected);
}

#[rstest]
#[case::list("(#_)", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: ')' }))]
#[case::vector("[#_]", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: ']' }))]
#[case::map("{#_}", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: '}' }))]
#[case::set("#{#_}", EdnError::Parse(ParseError::UnexpectedToken { offset: 4, found: '}' }))]
fn test_read_string_discard_error(#[case] input: &str, #[case] expected: EdnError) {
    assert_eq!(read_string(input).unwrap_err(), expected);
}

#[rstest]
#[case::spaces("  12  ", Edn::Int(12))]
#[case::tab_newline("\t12\n", Edn::Int(12))]
#[case::commas(",12,", Edn::Int(12))]
#[case::commas_in_vector("[1,,2,,3]", Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()))]
fn test_read_string_whitespace(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input).unwrap(), expected);
}

#[rstest]
#[case::empty("", EdnError::Parse(ParseError::UnexpectedEof { offset: 0 }))]
#[case::whitespace_only("   ", EdnError::Parse(ParseError::UnexpectedEof { offset: 3 }))]
fn test_read_string_error_empty(#[case] input: &str, #[case] expected: EdnError) {
    assert_eq!(read_string(input).unwrap_err(), expected);
}

#[test]
fn test_read_string_error_trailing() {
    assert_eq!(
        read_string("12 43").unwrap_err(),
        EdnError::Parse(ParseError::TrailingContent { offset: 3 }),
    );
}

#[rstest]
#[case::key("{:a 1 :a 2}", ParseError::DuplicateKey { offset: 6 })]
#[case::sequence_key("{(1) 2 [1] 3}", ParseError::DuplicateKey { offset: 7 })]
#[case::member("#{1 1}", ParseError::DuplicateSetMember { offset: 4 })]
#[case::sequence_member("#{(1) [1]}", ParseError::DuplicateSetMember { offset: 6 })]
#[case::maps("#{{:a 2 :b 3} {:b 3 :a 2}}", ParseError::DuplicateSetMember { offset: 14 })]
fn test_read_string_duplicate_error(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(read_string(input), Err(EdnError::Parse(error)));
}

#[rstest]
#[case::set("#{1 1.0}", Edn::Set(EdnSet::from_iter([Edn::Int(1), Edn::Float(1.0)])))]
#[case::map("{1 :a 1.0 :b}", Edn::Map(EdnMap::from_iter([
    (Edn::Int(1), Edn::keyword("a")), (Edn::Float(1.0), Edn::keyword("b")),
])))]
fn test_read_string_numeric_types(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input), Ok(expected));
}

#[rstest]
#[case::backspace(r#""\b""#)]
#[case::formfeed(r#""\f""#)]
#[case::ascii(r#""\u0041""#)]
#[case::accent(r#""\u00e9""#)]
#[case::bad_letter(r#""\q""#)]
#[case::bad_unicode(r#""\u000G""#)]
fn test_read_string_escape_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidEscape { offset: 1 }))
    );
}

#[rstest]
#[case::multi_char(r"\abc", EdnError::Parse(ParseError::InvalidCharLiteral { offset: 1 }))]
fn test_read_string_error_invalid_char_literal(#[case] input: &str, #[case] expected: EdnError) {
    assert_eq!(read_string(input).unwrap_err(), expected);
}

#[test]
fn test_read_string_error_unexpected_token() {
    let err = read_string("##xyz").unwrap_err();
    assert!(
        matches!(
            err,
            EdnError::Parse(ParseError::UnexpectedToken { .. })
                | EdnError::Parse(ParseError::InvalidSymbol { .. })
        ),
        "expected error for ##xyz, got {err:?}"
    );
}

#[cfg(not(feature = "bignum"))]
#[rstest]
#[case::bigint("12N", EdnError::Parse(ParseError::UnsupportedFeature { offset: 0, feature: "bignum" }))]
#[case::bigdecimal("12M", EdnError::Parse(ParseError::UnsupportedFeature { offset: 0, feature: "bignum" }))]
fn test_read_string_error_unsupported_feature(#[case] input: &str, #[case] expected: EdnError) {
    assert_eq!(read_string(input).unwrap_err(), expected);
}

#[test]
fn test_read_string_error_unclosed_string() {
    let err = read_string(r#""hello"#).unwrap_err();
    assert!(
        matches!(err, EdnError::Parse(ParseError::UnexpectedEof { .. })),
        "expected UnexpectedEof, got {err:?}"
    );
}

#[test]
fn test_read_string_error_unclosed_vector() {
    let err = read_string("[1 2").unwrap_err();
    assert!(
        matches!(err, EdnError::Parse(ParseError::UnexpectedEof { .. })),
        "expected UnexpectedEof, got {err:?}"
    );
}

#[test]
fn test_read_string_duplicate_key_last_wins() {
    let config = ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    };
    let val = read_string_with("{:a 1 :a 2}", &config).unwrap();
    let mut expected = EdnMap::new();
    expected.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(2));
    assert_eq!(val, Edn::Map(expected));
}

#[cfg(not(feature = "bignum"))]
#[test]
fn test_read_string_error_integer_overflow() {
    let err = read_string("99999999999999999999").unwrap_err();
    assert!(
        matches!(
            err,
            EdnError::Parse(ParseError::InvalidNumber { offset: 0 })
        ),
        "expected InvalidNumber, got {err:?}"
    );
}

#[test]
fn test_read_all() {
    let values = read_all("1 2 3").unwrap();
    assert_eq!(values, vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)]);
}

#[test]
fn test_read_all_empty() {
    let values = read_all("").unwrap();
    assert!(values.is_empty());
}

#[test]
fn test_read_all_mixed() {
    let values = read_all(":a [1 2] nil").unwrap();
    assert_eq!(values.len(), 3);
    assert!(values[0].is_keyword());
    assert!(values[1].is_vector());
    assert!(values[2].is_nil());
}

#[test]
fn test_reader_iterator() {
    let reader = Reader::new("1 :foo [3]");
    let values: Result<Vec<_>, _> = reader.collect();
    let values = values.unwrap();
    assert_eq!(values.len(), 3);
    assert_eq!(values[0], Edn::Int(1));
    assert!(values[1].is_keyword());
    assert!(values[2].is_vector());
}

#[test]
fn test_reader_empty() {
    let reader = Reader::new("");
    let values: Vec<_> = reader.collect();
    assert!(values.is_empty());
}

#[rstest]
#[case::nil("nil")]
#[case::true_val("true")]
#[case::false_val("false")]
#[case::positive_int("12")]
#[case::negative_int("-1")]
#[case::float("1.5")]
#[case::keyword(":keyword")]
#[case::namespaced_keyword(":ns/name")]
#[case::symbol("symbol")]
#[case::empty_list("()")]
#[case::list("(1 2 3)")]
#[case::empty_vector("[]")]
#[case::vector("[1 2 3]")]
#[case::empty_map("{}")]
#[case::char("\\a")]
#[case::newline("\\newline")]
#[case::space("\\space")]
fn test_roundtrip(#[case] input: &str) {
    let val = read_string(input).unwrap();
    let formatted = val.to_string();
    let reparsed = read_string(&formatted).unwrap();
    assert_eq!(val, reparsed);
}

#[test]
fn test_roundtrip_string() {
    let val = read_string(r#""hello\nworld""#).unwrap();
    let formatted = val.to_string();
    let reparsed = read_string(&formatted).unwrap();
    assert_eq!(val, reparsed);
}

#[test]
fn test_roundtrip_map() {
    let val = read_string("{:a 1, :b 2}").unwrap();
    let formatted = val.to_string();
    let reparsed = read_string(&formatted).unwrap();
    assert_eq!(val, reparsed);
}

#[test]
fn test_roundtrip_set() {
    let val = read_string("#{1 2 3}").unwrap();
    let formatted = val.to_string();
    let reparsed = read_string(&formatted).unwrap();
    assert_eq!(val, reparsed);
}

#[test]
fn test_edn_get() {
    let val = read_string("{:name \"Alice\" :age 30}").unwrap();
    assert_eq!(val.get_keyword("name").unwrap().as_str(), Some("Alice"));
    assert_eq!(val.get_keyword("age").unwrap().as_i64(), Some(30));
    assert!(val.get_keyword("missing").is_none());
}

#[test]
fn test_edn_numeric_narrowing() {
    let val = Edn::Int(12);
    assert_eq!(val.as_u8(), Some(12));
    assert_eq!(val.as_u16(), Some(12));
    assert_eq!(val.as_u32(), Some(12));
    assert_eq!(val.as_i32(), Some(12));

    let val_neg = Edn::Int(-1);
    assert_eq!(val_neg.as_u8(), None);
    assert_eq!(val_neg.as_i8(), Some(-1));
}

#[test]
fn test_edn_iter() {
    let val = read_string("[1 2 3]").unwrap();
    let items: Vec<_> = val.iter().collect();
    assert_eq!(items.len(), 3);
}

#[rstest]
#[case::single_digit(":0")]
#[case::digit_one(":1")]
#[case::multi_digit(":123")]
fn test_read_string_error_digit_keywords(#[case] input: &str) {
    assert!(read_string(input).is_err());
}

#[test]
fn test_read_string_error_formfeed_backspace() {
    assert!(read_string("\\formfeed").is_err());
    assert!(read_string("\\backspace").is_err());
}

#[rstest]
#[case::incomplete(ErrMode::Incomplete(Needed::Unknown), ParseError::UnexpectedEof { offset: 9 })]
#[case::cut(ErrMode::Cut(ParseError::InvalidEscape { offset: 5 }), ParseError::InvalidEscape { offset: 5 })]
#[case::backtrack(ErrMode::Backtrack(ParseError::InvalidNumber { offset: 2 }), ParseError::InvalidNumber { offset: 2 })]
fn test_unwrap_err(#[case] error: ErrMode<ParseError>, #[case] expected: ParseError) {
    assert_eq!(unwrap_err(error, 9), expected);
}
