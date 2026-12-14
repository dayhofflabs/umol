use std::borrow::Cow;

use rstest::rstest;

use crate::{DeError, Edn, EdnError, EdnStreamDeserializer, ParseError};

#[test]
fn test_edn_stream_deserializer_position() {
    let mut d = EdnStreamDeserializer::new("abc");
    assert_eq!(d.position(), 0);
    d.consume_byte(b'a').unwrap();
    assert_eq!(d.position(), 1);
}

#[rstest]
#[case::empty("", true)]
#[case::whitespace_only("  \t\n", true)]
#[case::comment_only("; comment\n", true)]
#[case::discard_form("#_ 123", true)]
#[case::trailing_atom("x", false)]
#[case::trailing_after_ws("  x", false)]
fn test_edn_stream_deserializer_expect_eof(#[case] input: &str, #[case] ok: bool) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.expect_eof().is_ok(), ok);
}

#[rstest]
#[case::odd_map(
    "{}#_{O}",
    ParseError::UnexpectedToken {
        offset: 6,
        found: '}'
    }
)]
#[case::unterminated_vector("{}#_[1", ParseError::UnexpectedEof { offset: 6 })]
#[case::invalid_escape("{}#_\"\\q\"", ParseError::InvalidEscape { offset: 5 })]
fn test_edn_stream_deserializer_expect_eof_error(
    #[case] input: &str,
    #[case] expected: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    d.read_skip_value().unwrap();
    assert_eq!(d.expect_eof(), Err(expected));
}

#[rstest]
#[case::first_byte("abc", Some(b'a'))]
#[case::skips_spaces("  x", Some(b'x'))]
#[case::skips_commas(",, y", Some(b'y'))]
#[case::skips_comment("; comment\nz", Some(b'z'))]
#[case::empty_none("", None)]
#[case::ws_only_none("  ", None)]
fn test_edn_stream_deserializer_peek_byte(#[case] input: &str, #[case] expected: Option<u8>) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.peek_byte().unwrap(), expected);
}

#[test]
fn test_edn_stream_deserializer_consume_byte() {
    let mut d = EdnStreamDeserializer::new("  [1]");
    d.consume_byte(b'[').unwrap();
    assert_eq!(d.position(), 3);
}

#[rstest]
#[case::wrong_byte("x")]
#[case::eof("")]
fn test_edn_stream_deserializer_consume_byte_error(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert!(d.consume_byte(b'[').is_err());
}

#[rstest]
#[case::matches("[x", b'[', true, 1)]
#[case::no_match("x", b'[', false, 0)]
#[case::skips_ws("  ]", b']', true, 3)]
fn test_edn_stream_deserializer_try_consume_byte(
    #[case] input: &str,
    #[case] expected: u8,
    #[case] matched: bool,
    #[case] pos: usize,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.try_consume_byte(expected).unwrap(), matched);
    assert_eq!(d.position(), pos);
}

#[rstest]
#[case::simple(":foo", "foo")]
#[case::with_ws("  :bar", "bar")]
#[case::namespaced(":ns/name", "ns/name")]
#[case::digit_suffix(":a01", "a01")]
#[case::namespaced_digit_suffix(":ns0/name1", "ns0/name1")]
fn test_edn_stream_deserializer_read_keyword_name(#[case] input: &str, #[case] expected: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_keyword_name().unwrap(), expected);
}

#[rstest]
#[case::not_keyword("foo", ParseError::UnexpectedToken { offset: 0, found: 'f' })]
#[case::unicode_symbol(" λ", ParseError::UnexpectedToken { offset: 1, found: 'λ' })]
#[case::bare_slash(":/", ParseError::UnexpectedToken { offset: 1, found: '/' })]
#[case::leading_slash(":/foo", ParseError::UnexpectedToken { offset: 1, found: '/' })]
#[case::single_digit(":0", ParseError::UnexpectedToken { offset: 1, found: '0' })]
#[case::leading_zero(":01", ParseError::UnexpectedToken { offset: 1, found: '0' })]
#[case::digit_prefix(":9abc", ParseError::UnexpectedToken { offset: 1, found: '9' })]
#[case::digit_namespace(":1/name", ParseError::UnexpectedToken { offset: 1, found: '1' })]
#[case::digit_name(":ns/1", ParseError::InvalidSymbol { offset: 1 })]
#[case::with_ws(" , :01", ParseError::UnexpectedToken { offset: 4, found: '0' })]
fn test_edn_stream_deserializer_read_keyword_name_error(
    #[case] input: &str,
    #[case] expected: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_keyword_name(), Err(expected));
}

#[rstest]
#[case::simple(r#""hello""#, "hello")]
#[case::with_ws(r#"  "world""#, "world")]
#[case::empty(r#""""#, "")]
fn test_edn_stream_deserializer_read_string(#[case] input: &str, #[case] expected: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_string().unwrap().as_ref(), expected);
}

#[rstest]
#[case::tab(r#""a\tb""#, "a\tb")]
#[case::newline(r#""a\nb""#, "a\nb")]
#[case::carriage_return(r#""a\rb""#, "a\rb")]
#[case::backslash(r#""a\\b""#, "a\\b")]
#[case::quote(r#""a\"b""#, "a\"b")]
#[case::literal_backslash(r#""a\\u0041b""#, r"a\u0041b")]
fn test_edn_stream_deserializer_read_string_escapes(#[case] input: &str, #[case] expected: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert!(matches!(d.read_string(), Ok(Cow::Owned(s)) if s == expected));
}

#[rstest]
#[case::not_string("foo", ParseError::UnexpectedToken { offset: 0, found: 'f' })]
#[case::unterminated(r#""abc"#, ParseError::UnexpectedEof { offset: 4 })]
#[case::multibyte("  \"é", ParseError::UnexpectedEof { offset: 5 })]
#[case::bad_escape(r#""a\qb""#, ParseError::InvalidEscape { offset: 2 })]
#[case::unicode(r#""a\u0041b""#, ParseError::InvalidEscape { offset: 2 })]
#[case::signed(r#""\u+041""#, ParseError::InvalidEscape { offset: 1 })]
#[case::truncated_unicode(r#""a\u00""#, ParseError::InvalidEscape { offset: 2 })]
#[case::escape_at_eof(r#""abc\"#, ParseError::UnexpectedEof { offset: 5 })]
fn test_edn_stream_deserializer_read_string_error(
    #[case] input: &str,
    #[case] expected: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_string(), Err(expected));
}

#[rstest]
#[case::string(r#""hello""#, "hello")]
#[case::numeric_string(r#""01""#, "01")]
#[case::keyword(":foo", "foo")]
fn test_edn_stream_deserializer_read_string_or_keyword(
    #[case] input: &str,
    #[case] expected: &str,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_string_or_keyword().unwrap().as_ref(), expected);
}

#[rstest]
#[case::eof("", ParseError::UnexpectedEof { offset: 0 })]
#[case::number("123", ParseError::UnexpectedToken { offset: 0, found: '1' })]
#[case::unicode_symbol(" 例", ParseError::UnexpectedToken { offset: 1, found: '例' })]
#[case::leading_zero(":01", ParseError::UnexpectedToken { offset: 1, found: '0' })]
#[case::digit_namespace(":1/name", ParseError::UnexpectedToken { offset: 1, found: '1' })]
fn test_edn_stream_deserializer_read_string_or_keyword_error(
    #[case] input: &str,
    #[case] expected: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_string_or_keyword(), Err(expected));
}

#[rstest]
#[case::zero("0", 0)]
#[case::positive("123", 123)]
#[case::negative("-7", -7)]
#[case::plus_sign("+5", 5)]
#[case::with_ws("  99", 99)]
fn test_edn_stream_deserializer_read_i64(#[case] input: &str, #[case] expected: i64) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_i64().unwrap(), expected);
}

#[rstest]
#[case::positive("\u{2002}+")]
#[case::negative(";c\r-")]
fn test_edn_stream_deserializer_read_i64_error(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(
        d.read_i64(),
        Err(ParseError::UnexpectedEof {
            offset: input.len()
        })
    );
}

#[rstest]
#[case::plain(r#"["é" 5]"#, 5)]
#[case::discard("[#_ 1 ;x\r\n \"é\" 5]", 15)]
fn test_edn_stream_deserializer_read_value(#[case] input: &str, #[case] end: usize) {
    let mut de = EdnStreamDeserializer::new(input);
    de.consume_byte(b'[').unwrap();
    let value = de.read_value().unwrap();
    assert_eq!(de.position(), end);
    assert_eq!(de.read_value(), Ok(Edn::Int(5)));
    de.consume_byte(b']').unwrap();
    de.expect_eof().unwrap();
    let Edn::Str(Cow::Borrowed(text)) = value else {
        panic!("expected a borrowed string");
    };
    assert_eq!(text, "é");
    assert_eq!(text.as_ptr(), input[end - 3..].as_ptr());
}

#[rstest]
#[case::discard("[#_ 1", ParseError::UnexpectedEof { offset: 5 })]
#[case::map("[{:a 1 :a 2}]", ParseError::DuplicateKey { offset: 7 })]
#[case::string("[;é\r\"\\q\"]", ParseError::InvalidEscape { offset: 6 })]
fn test_edn_stream_deserializer_read_value_error(#[case] input: &str, #[case] error: ParseError) {
    let mut de = EdnStreamDeserializer::new(input);
    de.consume_byte(b'[').unwrap();
    assert_eq!(de.read_value(), Err(error));
}

#[rstest]
#[case::number("123")]
#[case::boolean("true")]
#[case::string(r#""hello""#)]
#[case::vector("[1 2 3]")]
#[case::list("(1 2)")]
#[case::map("{:a 1}")]
#[case::set("#{1 2}")]
#[case::discard("#_ foo bar")]
#[case::char(r#"\c"#)]
#[case::keyword(":keyword")]
fn test_edn_stream_deserializer_read_skip_value(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    d.read_skip_value().unwrap();
}

#[test]
fn test_edn_stream_deserializer_read_skip_value_nested() {
    let mut d = EdnStreamDeserializer::new("[{:a [1 2]} #{3}]");
    d.read_skip_value().unwrap();
    assert!(d.expect_eof().is_ok());
}

#[rstest]
#[case::eof("", ParseError::UnexpectedEof { offset: 0 })]
#[case::unterminated_vector("[1 2", ParseError::UnexpectedEof { offset: 4 })]
#[case::unterminated_string(r#""abc"#, ParseError::UnexpectedEof { offset: 4 })]
#[case::unexpected_close(
    ")",
    ParseError::UnexpectedToken {
        offset: 0,
        found: ')'
    }
)]
#[case::missing_payload("#tag", ParseError::UnexpectedEof { offset: 4 })]
fn test_edn_stream_deserializer_read_skip_value_error(
    #[case] input: &str,
    #[case] expected: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_skip_value(), Err(expected));
}

#[rstest]
fn test_edn_stream_deserializer_read_skip_value_utf8() {
    let mut d = EdnStreamDeserializer::new("é 1");
    d.consume_byte(0xc3).unwrap();
    assert_eq!(d.peek_byte(), Ok(Some(0xa9)));
    assert_eq!(d.read_i64(), Err(ParseError::InvalidUtf8 { offset: 1 }));
    assert_eq!(
        d.read_keyword_name(),
        Err(ParseError::InvalidUtf8 { offset: 1 })
    );
    assert_eq!(d.read_value(), Err(ParseError::InvalidUtf8 { offset: 1 }));
    assert_eq!(
        d.read_skip_value(),
        Err(ParseError::InvalidUtf8 { offset: 1 })
    );
    d.consume_byte(0xa9).unwrap();
    assert_eq!(d.read_value_slice(), Ok("1"));
}

#[rstest]
#[case::number("123 rest", "123")]
#[case::vector("[1 2] rest", "[1 2]")]
#[case::boolean("  true rest", "true")]
#[case::string(r#""hi" rest"#, r#""hi""#)]
fn test_edn_stream_deserializer_read_value_slice(#[case] input: &str, #[case] expected: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_value_slice().unwrap(), expected);
}

#[rstest]
fn test_edn_stream_deserializer_read_subgrammar() {
    let mut d = EdnStreamDeserializer::new(r#""123", "\"""#);
    assert_eq!(d.read_subgrammar::<i64>("quantity"), Ok(123));
    assert_eq!(d.read_subgrammar::<char>("character"), Ok('"'));
    d.expect_eof().unwrap();
}

#[rstest]
#[case::bare(r#""not_a_number""#, "@0")]
#[case::trailing(r#""oops" extra"#, "@0")]
#[case::discard_tail(r#""oops" #_ ["#, "@0")]
#[case::spaces(r#"   "oops""#, "@3")]
#[case::unicode("\u{2003},\u{a0}\"nope\"", "@6")]
#[case::comment(";é\r\n \"oops\"", "@6")]
#[case::discard(r#"#_ "é" , "oops""#, "@10")]
#[case::nested_discards(r#"#_ #_ 1 2 "nope""#, "@10")]
#[case::escaped(r#", "1\"2""#, "@2")]
fn test_edn_stream_deserializer_read_subgrammar_error(#[case] input: &str, #[case] path: &str) {
    let error = EdnError::De(DeError::Subgrammar {
        grammar: "quantity",
        message: "invalid digit found in string".into(),
        path: vec![path.into()],
    });
    let mut single = EdnStreamDeserializer::new(input);
    let mut all = EdnStreamDeserializer::new(input);
    assert_eq!(
        single.read_subgrammar::<i64>("quantity"),
        Err(error.clone())
    );
    assert_eq!(all.read_subgrammar_all::<i64>("quantity"), Err(error));
}

#[rstest]
fn test_edn_stream_deserializer_read_subgrammar_field() {
    let mut d = EdnStreamDeserializer::new(r#"{:qty "oops"}"#);
    d.consume_byte(b'{').unwrap();
    assert_eq!(d.read_keyword_name().unwrap(), "qty");
    assert_eq!(
        d.read_subgrammar::<i64>("quantity"),
        Err(EdnError::De(DeError::Subgrammar {
            grammar: "quantity",
            message: "invalid digit found in string".into(),
            path: vec!["@6".into()],
        }))
    );
    d.consume_byte(b'}').unwrap();
    d.expect_eof().unwrap();
}

#[rstest]
#[case::keyword(" #_ 1 :3", ParseError::UnexpectedToken { offset: 7, found: '3' })]
#[case::escape(r#"#_ 0 "\q""#, ParseError::InvalidEscape { offset: 6 })]
#[case::discard_only(r#"#_ "é""#, ParseError::UnexpectedEof { offset: 7 })]
fn test_edn_stream_deserializer_read_subgrammar_parse_error(
    #[case] input: &str,
    #[case] error: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(
        d.read_subgrammar::<i64>("quantity"),
        Err(EdnError::Parse(error))
    );
}

#[rstest]
#[case::bare(r#""3""#)]
#[case::discards(r#"#_ 1, "3" #_ 2"#)]
fn test_edn_stream_deserializer_read_subgrammar_all(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(d.read_subgrammar_all::<i64>("quantity"), Ok(3));
    assert_eq!(d.position(), input.len());
}

#[rstest]
#[case::integer("7", "int")]
#[case::keyword("#_ 7 :qty", "keyword")]
#[case::list("(3) #_ [5]", "list")]
#[case::map("{:qty 3}", "map")]
fn test_edn_stream_deserializer_read_subgrammar_type(
    #[case] input: &str,
    #[case] got: &'static str,
) {
    let expected = EdnError::De(DeError::TypeMismatch {
        expected: "string",
        got,
        path: vec![],
    });
    let mut single = EdnStreamDeserializer::new(input);
    assert_eq!(
        single.read_subgrammar::<i64>("quantity"),
        Err(expected.clone())
    );
    single.expect_eof().unwrap();
    let mut all = EdnStreamDeserializer::new(input);
    assert_eq!(all.read_subgrammar_all::<i64>("quantity"), Err(expected));
}

#[rstest]
#[case::integer("7 8")]
#[case::discard("7 #_ [")]
fn test_edn_stream_deserializer_read_subgrammar_all_type(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(
        d.read_subgrammar_all::<i64>("quantity"),
        Err(EdnError::De(DeError::TypeMismatch {
            expected: "string",
            got: "int",
            path: vec![]
        }))
    );
    assert_eq!(d.position(), 1);
}

#[rstest]
#[case::invalid_number("07", ParseError::InvalidNumber { offset: 0 })]
#[case::invalid_map("{:x}", ParseError::UnexpectedToken { offset: 3, found: '}' })]
#[case::trailing(r#""5" extra"#, ParseError::TrailingContent { offset: 4 })]
#[case::escape(r#""\q" extra"#, ParseError::InvalidEscape { offset: 1 })]
#[case::discarded_string(r#""5" #_ "é" extra"#, ParseError::TrailingContent { offset: 12 })]
#[case::dangling_discard(r#""5" #_"#, ParseError::UnexpectedEof { offset: 6 })]
fn test_edn_stream_deserializer_read_subgrammar_all_error(
    #[case] input: &str,
    #[case] error: ParseError,
) {
    let mut d = EdnStreamDeserializer::new(input);
    assert_eq!(
        d.read_subgrammar_all::<i64>("quantity"),
        Err(EdnError::Parse(error))
    );
}

#[test]
fn test_edn_stream_deserializer_skip_comment() {
    let mut d = EdnStreamDeserializer::new("; comment\n123");
    assert_eq!(d.read_i64().unwrap(), 123);
}

#[test]
fn test_edn_stream_deserializer_skip_discard() {
    let mut d = EdnStreamDeserializer::new("#_ [ignored] 7");
    assert_eq!(d.read_i64().unwrap(), 7);
}

#[test]
fn test_edn_stream_deserializer_skip_nested_discard() {
    let mut d = EdnStreamDeserializer::new("#_ #_ a b 9");
    assert_eq!(d.read_i64().unwrap(), 9);
}

#[rstest]
#[case::escapes(r#""a\"b\\u0041c" 5"#)]
fn test_edn_stream_deserializer_read_skip_value_string(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    d.read_skip_value().unwrap();
    assert_eq!(d.read_i64().unwrap(), 5);
}

#[rstest]
#[case::decimal("3.14")]
#[case::exponent("1e2")]
#[case::letters("abc")]
#[case::bare_sign("+")]
#[case::leading_zeros("00123")]
fn test_edn_stream_deserializer_read_i64_not_i64(#[case] input: &str) {
    let mut d = EdnStreamDeserializer::new(input);
    assert!(d.read_i64().is_err());
}

#[test]
fn test_edn_stream_deserializer_sequential_reads() {
    let mut d = EdnStreamDeserializer::new("{:name \"water\" :charge -1}");
    d.consume_byte(b'{').unwrap();
    assert_eq!(d.read_keyword_name().unwrap(), "name");
    assert_eq!(d.read_string().unwrap().as_ref(), "water");
    assert_eq!(d.read_keyword_name().unwrap(), "charge");
    assert_eq!(d.read_i64().unwrap(), -1);
    d.consume_byte(b'}').unwrap();
    d.expect_eof().unwrap();
}
