//! EDN conformance for the tree reader and, when enabled, Serde.
//! The whitespace and character cases also exercise the native cursor directly.

#[path = "conformance/boundaries.rs"]
mod boundaries;

use std::borrow::Cow;
use std::collections::HashMap;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::sync::Arc;

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;
use rstest::{fixture, rstest};
#[cfg(feature = "serde")]
use umol_edn::serde::{self, DynEdn};
use umol_edn::{
    read_all, read_string, read_string_with, DuplicateKeyPolicy, Edn, EdnError, EdnMap, EdnSet,
    EdnStreamDeserializer, ParseConfig, ParseError,
};

#[rstest]
#[case::space(" ")]
#[case::tab("\t")]
#[case::newline("\n")]
#[case::vertical_tab("\u{000B}")]
#[case::formfeed("\u{000C}")]
#[case::carriage_return("\r")]
#[case::comma(",")]
#[case::next_line("\u{0085}")]
#[case::nonbreaking_space("\u{00A0}")]
#[case::ogham_space("\u{1680}")]
#[case::en_quad("\u{2000}")]
#[case::em_quad("\u{2001}")]
#[case::en_space("\u{2002}")]
#[case::em_space("\u{2003}")]
#[case::three_per_em_space("\u{2004}")]
#[case::four_per_em_space("\u{2005}")]
#[case::six_per_em_space("\u{2006}")]
#[case::figure_space("\u{2007}")]
#[case::punctuation_space("\u{2008}")]
#[case::thin_space("\u{2009}")]
#[case::hair_space("\u{200A}")]
#[case::line_separator("\u{2028}")]
#[case::paragraph_separator("\u{2029}")]
#[case::narrow_nonbreaking_space("\u{202F}")]
#[case::medium_mathematical_space("\u{205F}")]
#[case::ideographic_space("\u{3000}")]
#[case::mixed(" \t\n\r,\u{000C}\u{2009}")]
fn test_read_string_whitespace(#[case] whitespace: &str) {
    let input = format!("{whitespace}[1{whitespace}2]{whitespace}");
    let tree = read_string(&input).unwrap();
    assert_eq!(tree.as_vector().unwrap(), &[Edn::Int(1), Edn::Int(2)]);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<Vec<i64>>(&input).unwrap(), vec![1, 2]);

    let mut reader = EdnStreamDeserializer::new(&input);
    reader.consume_byte(b'[').unwrap();
    assert_eq!(reader.read_i64().unwrap(), 1);
    assert_eq!(reader.read_i64().unwrap(), 2);
    reader.consume_byte(b']').unwrap();
    reader.expect_eof().unwrap();
}

#[rstest]
#[case::zero_width_space('\u{200B}')]
#[case::bom('\u{FEFF}')]
#[case::file_separator('\u{001C}')]
fn test_read_string_whitespace_error(#[case] c: char) {
    let input = format!("1{c}");
    let expected = ParseError::InvalidNumber { offset: 0 };
    assert_eq!(
        read_string(&input).unwrap_err(),
        EdnError::Parse(expected.clone())
    );
    let mut reader = EdnStreamDeserializer::new(&input);
    assert_eq!(reader.read_i64(), Err(expected));
}

#[rstest]
#[case::commas("[1, 2, 3]", &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
#[case::hash("[a#b]", &[Edn::symbol("a#b")])]
#[case::character(r"[\a 1]", &[Edn::Char('a'), Edn::Int(1)])]
#[case::comment("[1 ; comment\n 2]", &[Edn::Int(1), Edn::Int(2)])]
fn test_read_string_vector(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
    let tree = read_string(input).unwrap();
    assert_eq!(tree.as_vector().unwrap(), expected);
}

#[rstest]
fn test_read_string_delimiters() {
    let tree = read_string("[1[2]]").unwrap();
    let [Edn::Int(1), Edn::Vector(inner)] = tree.as_vector().unwrap() else {
        panic!("expected an integer and a vector");
    };
    assert_eq!(inner.as_ref(), &[Edn::Int(2)]);
}

#[rstest]
fn test_read_all_delimiters() {
    let forms = read_all("[1]2").unwrap();
    let [Edn::Vector(inner), Edn::Int(2)] = forms.as_slice() else {
        panic!("expected a vector and an integer");
    };
    assert_eq!(inner.as_ref(), &[Edn::Int(1)]);
}

#[rstest]
#[case::nil("nil", Edn::Nil)]
#[case::true_val("true", Edn::Bool(true))]
#[case::false_val("false", Edn::Bool(false))]
fn test_read_string_literals(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input).unwrap(), expected);
}

#[cfg(feature = "serde")]
#[rstest]
fn test_serde_from_str_option() {
    assert_eq!(serde::from_str::<Option<i64>>("nil").unwrap(), None);
}

#[cfg(feature = "serde")]
#[rstest]
#[case::true_val("true", true)]
#[case::false_val("false", false)]
fn test_serde_from_str_bool(#[case] input: &str, #[case] expected: bool) {
    assert_eq!(serde::from_str::<bool>(input).unwrap(), expected);
}

#[rstest]
#[case::empty(r#""""#, "")]
#[case::simple(r#""hello""#, "hello")]
#[case::newline(r#""line\nbreak""#, "line\nbreak")]
#[case::tab(r#""tab\there""#, "tab\there")]
#[case::carriage_return(r#""cr\rhere""#, "cr\rhere")]
#[case::backslash(r#""slash\\here""#, "slash\\here")]
#[case::quote(r#""quote\"here""#, "quote\"here")]
#[case::literal_backslash(r#""\\u00e9""#, r"\u00e9")]
#[case::accent(r#""é""#, "é")]
fn test_read_string_escapes(#[case] input: &str, #[case] expected: &str) {
    assert_eq!(read_string(input).unwrap(), Edn::string(expected));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<String>(input).unwrap(), expected);
}

#[rstest]
#[case::formfeed("\u{000C}")]
#[case::unicode_whitespace("\u{0085}\u{00A0}\u{2009}\u{2028}\u{3000}")]
#[case::comma(",")]
fn test_read_string_quoted_whitespace(#[case] contents: &str) {
    let input = format!("\"{contents}\"");
    assert_eq!(
        read_string(&input).unwrap(),
        Edn::Str(Cow::Borrowed(contents))
    );
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<String>(&input).unwrap(), contents);
    let mut reader = EdnStreamDeserializer::new(&input);
    assert_eq!(reader.read_string().unwrap(), contents);
    reader.expect_eof().unwrap();
}

#[rstest]
#[case::backspace(r#""\b""#)]
#[case::formfeed(r#""\f""#)]
#[case::octal(r#""\101""#)]
#[case::backslash_x(r#""\x""#)]
#[case::backslash_a(r#""\a""#)]
#[case::backslash_v(r#""\v""#)]
#[case::ascii(r#""\u0041""#)]
#[case::accent(r#""\u00e9""#)]
#[case::signed(r#""\u+041""#)]
#[case::high_surrogate(r#""\uD800""#)]
#[case::low_surrogate(r#""\uDFFF""#)]
#[case::invalid_hex(r#""\u00GG""#)]
#[case::too_short(r#""\u41""#)]
#[case::multibyte("\"\\u2\0`\u{07a0}")]
fn test_read_string_escape_error(#[case] input: &str) {
    let error = EdnError::Parse(ParseError::InvalidEscape { offset: 1 });
    assert_eq!(read_string(input).unwrap_err(), error);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<String>(input), Err(error));
}

#[rstest]
#[case::unterminated(r#""hello"#)]
#[case::escape_at_eof(r#""é\"#)]
fn test_read_string_quoted_eof(#[case] input: &str) {
    let error = EdnError::Parse(ParseError::UnexpectedEof {
        offset: input.len(),
    });
    assert_eq!(read_string(input).unwrap_err(), error);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<String>(input), Err(error));
}

#[rstest]
#[case::lowercase(r"\a", 'a')]
#[case::uppercase(r"\Z", 'Z')]
#[case::punctuation(r"\!", '!')]
#[case::newline(r"\newline", '\n')]
#[case::return_char(r"\return", '\r')]
#[case::space(r"\space", ' ')]
#[case::tab(r"\tab", '\t')]
#[case::unicode_ascii(r"\u0041", 'A')]
#[case::unicode_alpha(r"\u03B1", '\u{03B1}')]
#[case::unicode_formfeed(r"\u000C", '\u{000C}')]
#[case::unicode_comma(r"\u002C", ',')]
#[case::unicode_thin_space(r"\u2009", '\u{2009}')]
fn test_read_string_char(#[case] input: &str, #[case] expected: char) {
    assert_eq!(read_string(input).unwrap(), Edn::Char(expected));
}

#[rstest]
#[case::formfeed(r"\formfeed")]
#[case::backspace(r"\backspace")]
#[case::backslash_space(r"\ ")]
#[case::multi_char(r"\abc")]
#[case::invalid_hex(r"\u00GG")]
#[case::surrogate(r"\uD800")]
fn test_read_string_char_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidCharLiteral {
            offset: 1
        }))
    );
}

#[rstest]
#[case::space("\\ ")]
#[case::tab("\\\t")]
#[case::formfeed("\\\u{000C}")]
#[case::comma("\\,")]
#[case::nonbreaking_space("\\\u{00A0}")]
#[case::thin_space("\\\u{2009}")]
#[case::line_separator("\\\u{2028}")]
fn test_read_string_character_whitespace_error(#[case] input: &str) {
    let expected = ParseError::InvalidCharLiteral { offset: 1 };
    assert_eq!(
        read_string(input).unwrap_err(),
        EdnError::Parse(expected.clone())
    );
    #[cfg(feature = "serde")]
    assert_eq!(
        serde::from_str::<char>(input).unwrap_err(),
        EdnError::Parse(expected.clone())
    );
    let mut reader = EdnStreamDeserializer::new(input);
    assert_eq!(reader.read_value_slice().unwrap_err(), expected);
}

#[rstest]
#[case::bare("foo")]
#[case::namespaced("ns/name")]
#[case::dotted_ns("my.ns/sym")]
#[case::interior("foo+bar-baz#qux:quux")]
#[case::hash("foo#bar")]
#[case::nil_capitalized("Nil")]
#[case::true_upper("TRUE")]
#[case::false_capitalized("False")]
#[case::slash("/")]
#[case::dot(".")]
#[case::star("*")]
#[case::bang("!")]
#[case::underscore("_")]
#[case::question("?")]
#[case::dollar("$")]
#[case::percent("%")]
#[case::ampersand("&")]
#[case::equals("=")]
#[case::less_than("<")]
#[case::greater_than(">")]
#[case::plus("+a")]
#[case::minus("-a")]
#[case::dot_prefix(".a")]
#[case::qualified_underscore("foo/_bar")]
#[case::qualified("foo/bar")]
fn test_read_string_symbol(#[case] input: &str) {
    assert_eq!(read_string(input).unwrap(), Edn::symbol(input));
}

#[rstest]
#[case::empty_name("ns/")]
#[case::empty_prefix("/name")]
#[case::double_slash("a/b/c")]
#[case::digit_after_slash("foo/1bar")]
#[case::hash_after_slash("foo/#bar")]
#[case::colon_after_slash("foo/:bar")]
fn test_read_string_symbol_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidSymbol { offset: 0 }))
    );
}

#[rstest]
#[case::simple(":foo", "foo")]
#[case::single_char(":a", "a")]
#[case::namespaced(":ns/name", "ns/name")]
#[case::dotted_ns(":my.ns/foo", "my.ns/foo")]
#[case::dot(":.foo", ".foo")]
#[case::plus(":+foo", "+foo")]
#[case::minus(":-foo", "-foo")]
#[case::hash(":foo/bar#baz", "foo/bar#baz")]
#[case::colon(":foo/bar:baz", "foo/bar:baz")]
#[case::qualified_dot(":foo/.bar", "foo/.bar")]
#[case::qualified_plus(":foo/+bar", "foo/+bar")]
#[case::qualified_minus(":foo/-bar", "foo/-bar")]
fn test_read_string_keyword(#[case] input: &str, #[case] name: &str) {
    assert_eq!(read_string(input).unwrap(), Edn::keyword(name));
}

#[cfg(feature = "serde")]
#[rstest]
#[case::bare(":foo", "foo")]
#[case::namespaced(":ns/name", "ns/name")]
fn test_serde_from_str_keyword(#[case] input: &str, #[case] expected: &str) {
    assert_eq!(serde::from_str::<String>(input).unwrap(), expected);
}

#[rstest]
#[case::single_digit(":0", '0')]
#[case::digit_prefix(":0foo", '0')]
#[case::hash(":#foo", '#')]
#[case::namespace(":0/foo", '0')]
#[case::double_colon("::foo", ':')]
#[case::bare_slash(":/", '/')]
#[case::slash_prefix(":/foo", '/')]
#[case::bare_colon(": ", ' ')]
fn test_read_string_keyword_start_error(#[case] input: &str, #[case] found: char) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::UnexpectedToken {
            offset: 1,
            found
        }))
    );
}

#[rstest]
#[case::digit(":foo/0bar")]
#[case::hash(":foo/#bar")]
#[case::colon(":foo/:bar")]
fn test_read_string_keyword_name_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidSymbol { offset: 1 }))
    );
}

#[rstest]
#[case::zero("0", 0)]
#[case::negative_zero("-0", 0)]
#[case::positive_zero("+0", 0)]
#[case::positive("1", 1)]
#[case::negative("-1", -1)]
#[case::plus_sign("+1", 1)]
#[case::max("9223372036854775807", i64::MAX)]
#[case::min("-9223372036854775808", i64::MIN)]
fn test_read_string_integer(#[case] input: &str, #[case] expected: i64) {
    assert_eq!(read_string(input).unwrap(), Edn::Int(expected));
}

#[cfg(feature = "serde")]
#[rstest]
#[case::zero("0", 0i64)]
#[case::positive("1", 1)]
#[case::negative("-1", -1)]
#[case::plus_sign("+5", 5)]
fn test_serde_from_str_integer(#[case] input: &str, #[case] expected: i64) {
    assert_eq!(serde::from_str::<i64>(input).unwrap(), expected);
}

#[rstest]
#[case::leading_zeros("007")]
#[case::double_zero("00")]
#[case::integer_suffix_on_float("3.14N")]
#[case::huge_exponent("8E1313")]
#[case::overflow("1e999")]
#[case::negative_overflow("-1e999")]
#[cfg_attr(not(feature = "bignum"), case::integer_overflow("9223372036854775808"))]
fn test_read_string_number_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidNumber { offset: 0 }))
    );
}

#[cfg(not(feature = "bignum"))]
#[rstest]
#[case::positive("17N")]
#[case::zero("0N")]
#[case::decimal("3.14M")]
fn test_read_string_bignum_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::UnsupportedFeature {
            feature: "bignum",
            offset: 0
        }))
    );
}

#[rstest]
#[case::one("1.0", 1.0)]
#[case::negative("-2.5", -2.5)]
#[case::lower_e("1e10", 1e10)]
#[case::upper_e("1E10", 1e10)]
#[case::neg_exponent("1e-10", 1e-10)]
#[case::pos_exponent("1e+10", 1e10)]
#[case::fractional_exp("1.5e3", 1.5e3)]
#[case::fractional_neg_exp("1.5E-3", 1.5e-3)]
#[case::plus_sign("+1.0", 1.0)]
#[case::negative_zero("-0.0", -0.0)]
fn test_read_string_float(#[case] input: &str, #[case] expected: f64) {
    let Edn::Float(value) = read_string(input).unwrap() else {
        panic!("expected float");
    };
    assert_eq!(value.to_bits(), expected.to_bits());
}

#[cfg(feature = "serde")]
#[rstest]
#[case::one("1.0", 1.0)]
#[case::negative("-2.5", -2.5)]
#[case::exponent("1e10", 1e10)]
fn test_serde_from_str_float(#[case] input: &str, #[case] expected: f64) {
    assert_eq!(serde::from_str::<f64>(input).unwrap(), expected);
}

#[rstest]
#[case::nan("##NaN")]
#[case::inf("##Inf")]
#[case::negative_inf("##-Inf")]
fn test_read_string_float_error(#[case] input: &str) {
    let error = EdnError::Parse(ParseError::UnexpectedToken {
        offset: 1,
        found: '#',
    });
    assert_eq!(read_string(input).unwrap_err(), error);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<f64>(input), Err(error));
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::positive("17N", 17)]
#[case::zero("0N", 0)]
#[case::negative("-1N", -1)]
#[case::plus_sign("+7N", 7)]
#[case::large("99999999999999999999999999999N", 99999999999999999999999999999)]
#[case::positive_overflow("9223372036854775808", 9223372036854775808)]
#[case::negative_overflow("-9223372036854775809", -9223372036854775809)]
fn test_read_string_big_int(#[case] input: &str, #[case] expected: i128) {
    assert_eq!(
        read_string(input).unwrap(),
        Edn::BigInt(BigInt::from(expected))
    );
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::fraction("3.14M", 314, 2)]
#[case::zero("0.0M", 0, 1)]
#[case::negative("-1.5M", -15, 1)]
#[case::integer("17M", 17, 0)]
fn test_read_string_big_decimal(#[case] input: &str, #[case] coefficient: i64, #[case] scale: i64) {
    let Edn::BigDecimal(decimal) = read_string(input).unwrap() else {
        panic!("expected decimal");
    };
    assert_eq!(
        decimal.into_inner(),
        BigDecimal::new(coefficient.into(), scale)
    );
}

#[rstest]
#[case::empty("()", "[]", &[])]
#[case::integers("(1 2 3)", "[1 2 3]", &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_read_string_sequence(
    #[case] list: &str,
    #[case] vector: &str,
    #[case] expected: &[Edn<'_>],
) {
    let list = read_string(list).unwrap();
    let vector = read_string(vector).unwrap();
    assert_eq!(list.as_list().unwrap(), expected);
    assert_eq!(vector.as_vector().unwrap(), expected);
    assert_eq!(list, vector);
}

#[cfg(feature = "serde")]
#[rstest]
#[case::integers("[1 2 3]", vec![1, 2, 3])]
#[case::commas("[1, 2, 3]", vec![1, 2, 3])]
#[case::tagged("#my/tag [1 2 3]", vec![1, 2, 3])]
#[case::skip_middle("[1 #_ 2 3]", vec![1, 3])]
#[case::nested_discard("[#_ #_ 1 2 3]", vec![3])]
fn test_serde_from_str_vector(#[case] input: &str, #[case] expected: Vec<i64>) {
    assert_eq!(serde::from_str::<Vec<i64>>(input).unwrap(), expected);
}

#[rstest]
fn test_read_string_nested() {
    let tree = read_string("[[1 2] (3 4)]").unwrap();
    let [Edn::Vector(vector), Edn::List(list)] = tree.as_vector().unwrap() else {
        panic!("expected a vector and a list");
    };
    assert_eq!(vector.as_ref(), &[Edn::Int(1), Edn::Int(2)]);
    assert_eq!(list.as_ref(), &[Edn::Int(3), Edn::Int(4)]);
}

#[rstest]
fn test_read_string_map() {
    let input = "{:a 1 :b 2}";
    let expected = EdnMap::from_iter([
        (Edn::keyword("a"), Edn::Int(1)),
        (Edn::keyword("b"), Edn::Int(2)),
    ]);
    assert_eq!(read_string(input).unwrap(), Edn::Map(expected));
    #[cfg(feature = "serde")]
    {
        let map = serde::from_str::<HashMap<String, i64>>(input).unwrap();
        assert_eq!(map, HashMap::from([("a".into(), 1), ("b".into(), 2)]));
    }
}

#[rstest]
fn test_read_string_map_error() {
    assert!(matches!(
        read_string("{:a 1 :b}"),
        Err(EdnError::Parse(ParseError::UnexpectedToken {
            found: '}',
            ..
        }))
    ));
}

#[fixture]
fn last_wins() -> ParseConfig {
    ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    }
}

#[rstest]
#[case::keyword("{:a 1 :a 2}", 6, "{:a 2}")]
#[case::sequence("{(1) 1 [1] 2}", 7, "{(1) 2}")]
fn test_read_string_with_duplicate_key(
    #[case] input: &str,
    #[case] offset: usize,
    #[case] expected: &str,
    last_wins: ParseConfig,
) {
    let error = EdnError::Parse(ParseError::DuplicateKey { offset });
    assert_eq!(read_string(input).unwrap_err(), error);
    let map = read_string_with(input, &last_wins).unwrap();
    assert_eq!(map.to_string(), expected);
    #[cfg(feature = "serde")]
    {
        assert_eq!(serde::from_str::<DynEdn>(input), Err(error));
        let value = serde::from_str_with::<DynEdn>(input, &last_wins).unwrap();
        assert_eq!(value.to_string(), expected);
    }
}

#[rstest]
fn test_read_string_map_keys() {
    let tree = read_string(r#"{[1 2] :pair "key" :str}"#).unwrap();
    let map = tree.as_map().unwrap();
    assert_eq!(map.len(), 2);
    assert_eq!(map.get_str("key"), Some(&Edn::keyword("str")));
    let key = map.keys().find_map(Edn::as_vector).unwrap();
    assert_eq!(key, &[Edn::Int(1), Edn::Int(2)]);
    let query = Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into());
    assert_eq!(map.get(&query), Some(&Edn::keyword("pair")));
}

#[rstest]
#[case::empty("#{}", EdnSet::new())]
#[case::integers("#{1 2 3}", EdnSet::from_iter([Edn::Int(1), Edn::Int(2), Edn::Int(3)]))]
fn test_read_string_set(#[case] input: &str, #[case] expected: EdnSet<'_>) {
    assert_eq!(read_string(input).unwrap(), Edn::Set(expected));
}

#[rstest]
#[case::repeat("#{1 1 2}", 4)]
#[case::nested("#{#{1 2} #{2 1}}", 9)]
fn test_read_string_duplicate_set_member(
    #[case] input: &str,
    #[case] offset: usize,
    last_wins: ParseConfig,
) {
    let expected = EdnError::Parse(ParseError::DuplicateSetMember { offset });
    let error = read_string(input).unwrap_err();
    assert_eq!(error, expected);
    assert_eq!(
        error.to_string(),
        format!("duplicate set member at byte {offset}")
    );
    assert_eq!(read_string_with(input, &last_wins).unwrap_err(), expected);
    #[cfg(feature = "serde")]
    {
        assert_eq!(serde::from_str::<DynEdn>(input).unwrap_err(), expected);
        assert_eq!(
            serde::from_str_with::<DynEdn>(input, &last_wins),
            Err(expected)
        );
    }
}

#[rstest]
fn test_read_string_tag() {
    let result = read_string(r#"#myapp/Person {:name "Alice"}"#).unwrap();
    let inner = EdnMap::from_iter([(Edn::keyword("name"), Edn::string("Alice"))]);
    assert_eq!(
        result,
        Edn::Tagged("myapp/Person".into(), Box::new(Edn::Map(inner)))
    );
}

#[rstest]
#[case::scalar("#foo 1", "foo")]
#[case::collection("#bar [1 2]", "bar")]
fn test_read_string_tag_error(#[case] input: &str, #[case] tag: &str) {
    let error = EdnError::Parse(ParseError::InvalidTag {
        offset: 1,
        tag: tag.into(),
    });
    assert_eq!(read_string(input).unwrap_err(), error);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<i64>(input), Err(error));
}

#[fixture]
fn unqualified_tags() -> ParseConfig {
    ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    }
}

#[cfg(feature = "serde")]
#[rstest]
fn test_serde_from_str_with_unqualified_tag(unqualified_tags: ParseConfig) {
    assert_eq!(
        serde::from_str_with::<i64>("#foo 1", &unqualified_tags).unwrap(),
        1
    );
}

#[rstest]
#[case::unqualified("#tag")]
#[case::qualified("#myapp/Person")]
fn test_read_string_with_tag_payload_error(#[case] input: &str, unqualified_tags: ParseConfig) {
    assert!(matches!(read_string(input), Err(EdnError::Parse(_))));
    assert!(matches!(
        read_string_with(input, &unqualified_tags),
        Err(EdnError::Parse(ParseError::UnexpectedEof { .. }))
    ));
}

#[rstest]
#[case::one(r#"#app/lookup "one""#, 1)]
#[case::two(r#"#app/lookup "two""#, 2)]
#[case::other(r#"#app/lookup "other""#, -1)]
fn test_read_string_with_registry(#[case] input: &str, #[case] expected: i64) {
    let registry: HashMap<_, _> = [("one", 1), ("two", 2)].into_iter().collect();
    let mut config = ParseConfig::default();
    config.tag_readers.insert(
        "app/lookup",
        Arc::new(move |edn| match edn {
            Edn::Str(s) => Ok(Edn::Int(registry.get(s.as_ref()).copied().unwrap_or(-1))),
            _ => Err(ParseError::InvalidTag {
                offset: 0,
                tag: "app/lookup".into(),
            }),
        }),
    );
    assert_eq!(read_string_with(input, &config), Ok(Edn::Int(expected)));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str_with::<i64>(input, &config), Ok(expected));
}

#[rstest]
#[case::leading("; comment\n1")]
#[case::trailing("1 ; trailing")]
#[case::multiple("; full line comment\n; another\n1")]
fn test_read_string_comments(#[case] input: &str) {
    assert_eq!(read_string(input).unwrap(), Edn::Int(1));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<i64>(input).unwrap(), 1);
}

#[rstest]
#[case::skip_middle("[1 #_ 2 3]", &[Edn::Int(1), Edn::Int(3)])]
#[case::nested_discard("[#_ #_ 1 2 3]", &[Edn::Int(3)])]
#[case::discard_tagged("[#_ #my/tag \"2024\" 1]", &[Edn::Int(1)])]
#[case::equal_members("[#_ #{(1) [1]} 7]", &[Edn::Int(7)])]
fn test_read_string_discard(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
    let tree = read_string(input).unwrap();
    assert_eq!(tree.as_vector().unwrap(), expected);
}

#[rstest]
#[case::value("{:a #_ :skip 1}")]
#[case::key("{#_ :skip :a 1}")]
fn test_read_string_map_discard(#[case] input: &str) {
    let expected = EdnMap::from_iter([(Edn::keyword("a"), Edn::Int(1))]);
    assert_eq!(read_string(input).unwrap(), Edn::Map(expected));
}

#[rstest]
#[case::bare_discard("#_")]
#[case::discard_only("#_ 1")]
fn test_read_string_discard_error(#[case] input: &str) {
    assert!(matches!(
        read_string(input),
        Err(EdnError::Parse(ParseError::UnexpectedEof { .. }))
    ));
}

#[rstest]
#[case::empty(vec![])]
#[case::one(vec![Edn::Int(1)])]
#[case::three_ints(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_edn_hash_sequence(#[case] items: Vec<Edn<'static>>) {
    let list = Edn::List(items.clone().into());
    let vector = Edn::Vector(items.into());
    assert_eq!(list, vector);
    let hasher = BuildHasherDefault::<DefaultHasher>::default();
    assert_eq!(hasher.hash_one(&list), hasher.hash_one(&vector));
}

#[rstest]
#[case::numbers(Edn::Int(1), Edn::Float(1.0), false)]
#[case::elements(Edn::List(vec![Edn::Int(1)].into()), Edn::Vector(vec![Edn::Int(2)].into()), false)]
#[case::tagged(
    Edn::Tagged("my/tag".into(), Box::new(Edn::Int(1))),
    Edn::Tagged("my/tag".into(), Box::new(Edn::Int(1))),
    true,
)]
#[case::tag(
    Edn::Tagged("my/tag".into(), Box::new(Edn::Int(1))),
    Edn::Tagged("my/other".into(), Box::new(Edn::Int(1))),
    false,
)]
#[case::payload(
    Edn::Tagged("my/tag".into(), Box::new(Edn::Int(1))),
    Edn::Tagged("my/tag".into(), Box::new(Edn::Int(2))),
    false,
)]
fn test_edn_eq(#[case] left: Edn<'_>, #[case] right: Edn<'_>, #[case] expected: bool) {
    assert_eq!(left == right, expected);
}

#[rstest]
#[case::nil("nil")]
#[case::true_val("true")]
#[case::false_val("false")]
#[case::zero("0")]
#[case::negative_int("-1")]
#[case::max_int("9223372036854775807")]
#[case::float("1.0")]
#[case::negative_float("-3.14")]
#[case::scientific("1.5e3")]
#[case::string(r#""hello""#)]
#[case::string_escape(r#""line\nbreak""#)]
#[case::char(r"\a")]
#[case::newline(r"\newline")]
#[case::space(r"\space")]
#[case::keyword(":foo")]
#[case::namespaced_keyword(":ns/name")]
#[case::symbol("my-sym")]
#[case::slash("/")]
#[case::empty_list("()")]
#[case::list("(1 2 3)")]
#[case::empty_vector("[]")]
#[case::vector("[1 2 3]")]
#[case::empty_map("{}")]
#[case::map("{:a 1}")]
#[case::empty_set("#{}")]
#[case::set("#{1 2 3}")]
#[case::tagged("#my/tag value")]
#[case::accent("\"é\"")]
#[case::greek("\"α\"")]
#[case::cjk("\"世界\"")]
#[cfg_attr(feature = "bignum", case::bigint("17N"))]
#[cfg_attr(feature = "bignum", case::bigdecimal("3.14M"))]
#[cfg_attr(feature = "bignum", case::large_bigint("99999999999999999999N"))]
#[cfg_attr(feature = "bignum", case::small_bigdecimal("-0.001M"))]
fn test_read_string_roundtrip(#[case] input: &str) {
    let parsed = read_string(input).unwrap();
    let rendered = parsed.to_string();
    let reparsed = read_string(&rendered).unwrap();
    assert_eq!(parsed, reparsed);
}

#[rstest]
#[case::set_with_nil(Edn::Set(EdnSet::from_iter([Edn::Nil, Edn::Str(Cow::Owned("wbgpo?j".into()))])))]
#[case::list_with_accent(Edn::List(vec![Edn::Str(Cow::Owned("é".into()))].into()))]
fn test_edn_fmt_roundtrip(#[case] edn: Edn<'static>) {
    let rendered = edn.to_string();
    let reparsed = read_string(&rendered).unwrap();
    assert_eq!(edn, reparsed);
}

#[rstest]
fn test_read_string_trailing_content() {
    let error = EdnError::Parse(ParseError::TrailingContent { offset: 2 });
    assert_eq!(read_string("1 2").unwrap_err(), error);
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<i64>("1 2"), Err(error));
}

#[rstest]
#[case::empty("")]
#[case::whitespace("   ")]
#[case::vector("[1 2")]
#[case::map("{:a 1")]
#[case::list("(1 2")]
#[case::set("#{1 2")]
fn test_read_string_eof(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::UnexpectedEof {
            offset: input.len(),
        }))
    );
}

#[rstest]
fn test_read_string_depth() {
    let depth = 100;
    let input = "[".repeat(depth) + &"]".repeat(depth);
    let tree = read_string(&input).unwrap();
    let mut current = &tree;
    for _ in 1..depth {
        let [child] = current.as_vector().unwrap() else {
            panic!("expected one nested vector");
        };
        current = child;
    }
    assert_eq!(current.as_vector().unwrap(), &[]);
}

#[rstest]
#[case::malformed_discard("#_(#!V(\0\0\0\0\u{00ff}##")]
#[case::unterminated_string("#_\"\\")]
fn test_read_all_discard_error(#[case] input: &str) {
    assert!(matches!(read_all(input), Err(EdnError::Parse(_))));
    #[cfg(feature = "serde")]
    assert!(matches!(
        serde::from_str::<Vec<i64>>(input),
        Err(EdnError::Parse(_))
    ));
}
