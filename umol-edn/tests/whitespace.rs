//! EDN token separators at form boundaries and inside literals.

use std::borrow::Cow;

use rstest::{fixture, rstest};
#[cfg(feature = "serde")]
use umol_edn::serde;
use umol_edn::{
    read_all, read_string, Edn, EdnError, EdnMap, EdnSet, EdnStreamDeserializer, FormatConfig,
    ParseError, Reader,
};

#[fixture]
fn separators() -> [char; 26] {
    [
        '\t', '\n', '\u{000B}', '\u{000C}', '\r', ' ', ',', '\u{0085}', '\u{00A0}', '\u{1680}',
        '\u{2000}', '\u{2001}', '\u{2002}', '\u{2003}', '\u{2004}', '\u{2005}', '\u{2006}',
        '\u{2007}', '\u{2008}', '\u{2009}', '\u{200A}', '\u{2028}', '\u{2029}', '\u{202F}',
        '\u{205F}', '\u{3000}',
    ]
}

#[rstest]
#[case::list(&["(", "f", "x", ")"], Edn::List(vec![Edn::symbol("f"), Edn::symbol("x")].into()))]
#[case::numbers(&["[", "+0E-01", "-8", r"\λ", "]"], Edn::Vector(vec![
    Edn::Float(0.0), Edn::Int(-8), Edn::Char('λ'),
].into()))]
#[case::vector(&["[", r"\a", r"\space", r"\u002C", "]"], Edn::Vector(vec![
    Edn::Char('a'), Edn::Char(' '), Edn::Char(','),
].into()))]
#[case::map(&["{", ":x", "1", ":y", "2", "}"], Edn::Map(EdnMap::from_iter([
    (Edn::keyword("x"), Edn::Int(1)), (Edn::keyword("y"), Edn::Int(2)),
])))]
#[case::set(&["#{", ":a", ":b", "}"], Edn::Set(EdnSet::from_iter([
    Edn::keyword("a"), Edn::keyword("b"),
])))]
#[case::tag(&["#ex/id", "7"], Edn::Tagged("ex/id".into(), Box::new(Edn::Int(7))))]
#[case::discard(&["[", "1", "#_", "2", "3", "]"], Edn::Vector(vec![Edn::Int(1), Edn::Int(3)].into()))]
fn test_read_string_whitespace(
    separators: [char; 26],
    #[case] tokens: &[&str],
    #[case] expected: Edn<'_>,
) {
    for sep in separators {
        let form = tokens.join(&sep.to_string());
        let input = format!("{sep}{form}{sep}");
        let value = read_string(&input).unwrap();
        assert_eq!(value.kind(), expected.kind(), "{input:?}");
        assert_eq!(value, expected, "{input:?}");
        let mut stream = EdnStreamDeserializer::new(&input);
        assert_eq!(stream.read_value_slice().unwrap(), form);
        stream.expect_eof().unwrap();
    }
}

#[rstest]
#[case::plain("")]
#[case::cr(";é\r")]
#[case::lf(";é\n")]
#[case::crlf(";é\r\n")]
#[case::nested("#_ #_ [1] {:x 2}")]
#[case::instant(r#"#_ #inst "2025-01-02T03:04:05Z""#)]
fn test_edn_stream_deserializer_read_value_separators(
    separators: [char; 26],
    #[case] ignored: &str,
) {
    for sep in separators {
        let gap = if ignored.is_empty() {
            sep.to_string()
        } else {
            format!("{sep}{ignored}{sep}")
        };
        let input = format!(r#"[7{gap}:λ{gap}"a\nb"{gap}(3)]"#);
        let nested = Edn::List(vec![Edn::Int(3)].into());
        let items = [
            Edn::Int(7),
            Edn::keyword("λ"),
            Edn::string("a\nb"),
            nested.clone(),
        ];
        let Edn::Vector(values) = read_string(&input).unwrap() else {
            panic!("expected a vector for {input:?}");
        };
        assert_eq!(values.as_ref(), items.as_slice(), "{input:?}");

        let mut stream = EdnStreamDeserializer::new(&input);
        stream.consume_byte(b'[').unwrap();
        assert_eq!(stream.read_i64(), Ok(7));
        assert_eq!(stream.try_consume_byte(b']'), Ok(false));
        assert_eq!(stream.position(), 2 + gap.len(), "{input:?}");
        assert_eq!(stream.read_keyword_name(), Ok("λ"));
        let before = stream.position();
        assert_eq!(stream.peek_byte(), Ok(Some(b'"')));
        assert_eq!(stream.position(), before + gap.len());
        assert_eq!(stream.read_string().unwrap(), "a\nb");
        let value = stream.read_value().unwrap();
        assert_eq!(value.kind(), nested.kind());
        assert_eq!(value, nested);
        assert_eq!(stream.position(), input.len() - 1);
        stream.consume_byte(b']').unwrap();
        stream.expect_eof().unwrap();
    }
}

#[rstest]
fn test_read_string_contents(separators: [char; 26]) {
    for sep in separators {
        let contents = format!("{sep}a{sep}b{sep}");
        let input = format!(r#"{sep}"{contents}"{sep}"#);
        let Edn::Str(Cow::Borrowed(text)) = read_string(&input).unwrap() else {
            panic!("expected a borrowed string for {input:?}");
        };
        assert_eq!(text, contents);
        let mut stream = EdnStreamDeserializer::new(&input);
        let Cow::Borrowed(text) = stream.read_string().unwrap() else {
            panic!("expected a borrowed string for {input:?}");
        };
        assert_eq!(text, contents);
        stream.expect_eof().unwrap();

        let printed = match sep {
            '\t' => r"\t".to_owned(),
            '\n' => r"\n".to_owned(),
            '\r' => r"\r".to_owned(),
            _ => sep.to_string(),
        };
        let expected = format!(r#""{printed}a{printed}b{printed}""#);
        let value = Edn::string(&contents);
        assert_eq!(value.to_string(), expected);
        assert_eq!(value.to_string_with(&FormatConfig::default()), expected);
        assert_eq!(read_string(&expected).unwrap(), value);
        #[cfg(feature = "serde")]
        {
            assert_eq!(serde::to_string(&contents).unwrap(), expected);
            assert_eq!(serde::to_string_pretty(&contents).unwrap(), expected);
            assert_eq!(serde::from_str::<String>(&expected).unwrap(), contents);
        }
    }
}

#[rstest]
fn test_read_string_character_whitespace(separators: [char; 26]) {
    for sep in separators {
        let escaped = format!(r"\u{:04X}", sep as u32);
        let expected = match sep {
            '\t' => r"\tab",
            '\n' => r"\newline",
            '\r' => r"\return",
            ' ' => r"\space",
            _ => escaped.as_str(),
        };
        let value = Edn::Char(sep);
        assert_eq!(read_string(&escaped).unwrap(), value);
        assert_eq!(read_string(expected).unwrap(), value);
        assert_eq!(value.to_string(), expected);
        assert_eq!(value.to_string_with(&FormatConfig::default()), expected);
        #[cfg(feature = "serde")]
        {
            assert_eq!(serde::to_string(&sep).unwrap(), expected);
            assert_eq!(serde::to_string_pretty(&sep).unwrap(), expected);
            assert_eq!(serde::from_str::<char>(expected).unwrap(), sep);
        }
    }
}

#[rstest]
fn test_read_string_character_whitespace_error(separators: [char; 26]) {
    for sep in separators {
        let literal = format!(r"\{sep}");
        let error = ParseError::InvalidCharLiteral { offset: 1 };
        assert_eq!(
            read_string(&literal),
            Err(EdnError::Parse(error.clone())),
            "{sep:?}"
        );
        let mut stream = EdnStreamDeserializer::new(&literal);
        assert_eq!(stream.read_skip_value(), Err(error), "{sep:?}");
    }
}

#[rstest]
#[case::file_separator('\u{001C}')]
#[case::zero_width_space('\u{200B}')]
#[case::bom('\u{FEFF}')]
fn test_read_string_whitespace_error(#[case] c: char) {
    let input = format!("[{c}]");
    let error = ParseError::UnexpectedToken {
        offset: 1,
        found: c,
    };
    assert_eq!(read_string(&format!(r"\{c}")).unwrap(), Edn::Char(c));
    assert_eq!(read_string(&input), Err(EdnError::Parse(error.clone())));
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_value_slice(), Err(error));
}

#[rstest]
#[case::string("  \"é")]
#[case::escape("  \"é\\")]
#[case::character("  \\")]
#[case::dispatch("  #")]
#[case::keyword("\u{2003}:")]
fn test_read_string_eof(#[case] input: &str) {
    let eof = ParseError::UnexpectedEof {
        offset: input.len(),
    };
    assert_eq!(read_string(input), Err(EdnError::Parse(eof.clone())));
    assert_eq!(read_all(input), Err(EdnError::Parse(eof.clone())));
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.read_skip_value(), Err(eof));
}

#[rstest]
#[case::missing_value("\"é\" #_", ParseError::UnexpectedEof { offset: 7 })]
#[case::unclosed_vector("\"é\" #_ [", ParseError::UnexpectedEof { offset: 9 })]
#[case::escape("\"é\" #_ \"\\q\"", ParseError::InvalidEscape { offset: 9 })]
#[case::unicode_escape(r#""é" #_ "\u0041""#, ParseError::InvalidEscape { offset: 9 })]
#[case::exponent("\"é\" #_ 1e+ 7", ParseError::InvalidNumber { offset: 8 })]
#[case::unpaired("\"é\" #_ {:a #_ 1} 7", ParseError::UnexpectedToken { offset: 16, found: '}' })]
#[case::mismatched("\"é\" #_ [(1]]", ParseError::UnexpectedToken { offset: 11, found: ']' })]
fn test_read_string_discard_error(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(read_all(input), Err(expected.clone()));
    let mut reader = Reader::new(input);
    assert_eq!(reader.next(), Some(Ok(Edn::string("é"))));
    assert_eq!(reader.next(), Some(Err(expected)));
    assert_eq!(reader.next(), None);
    let mut stream = EdnStreamDeserializer::new(input);
    stream.read_skip_value().unwrap();
    assert_eq!(stream.expect_eof(), Err(error));
}

#[rstest]
fn test_read_all_whitespace(separators: [char; 26]) {
    for sep in separators {
        let input = format!("{sep}:start{sep}#ex/id{sep}7{sep}end{sep}");
        let expected = [
            Edn::keyword("start"),
            Edn::Tagged("ex/id".into(), Box::new(Edn::Int(7))),
            Edn::symbol("end"),
        ];
        assert_eq!(read_all(&input).unwrap(), expected, "{input:?}");
        let values = Reader::new(&input).collect::<Result<Vec<_>, _>>().unwrap();
        assert_eq!(values, expected, "{input:?}");
        #[cfg(feature = "serde")]
        {
            let values = serde::EdnStreamDeserializer::<serde::DynEdn>::new(&input)
                .map(|item| item.map(serde::DynEdn::into_edn))
                .collect::<Result<Vec<_>, _>>()
                .unwrap();
            assert_eq!(values, expected, "{input:?}");
        }

        let mut stream = EdnStreamDeserializer::new(&input);
        assert_eq!(stream.read_keyword_name().unwrap(), "start");
        stream.read_skip_value().unwrap();
        assert_eq!(stream.read_value_slice().unwrap(), "end");
        assert_eq!(stream.peek_byte(), Ok(None));
        stream.expect_eof().unwrap();
        assert_eq!(stream.position(), input.len());
    }
}

#[rstest]
#[case::cr("1;é\r2", 5)]
#[case::lf("1;é\n2", 5)]
#[case::crlf("1;é\r\n2", 6)]
#[case::after_unicode("1;c\u{85}\u{2028}\u{2029}\r2", 12)]
fn test_read_all_comments(#[case] input: &str, #[case] offset: usize) {
    let trailing = ParseError::TrailingContent { offset };
    assert_eq!(read_string(input), Err(EdnError::Parse(trailing.clone())));
    let expected = [Edn::Int(1), Edn::Int(2)];
    assert_eq!(read_all(input).unwrap(), expected);
    assert_eq!(
        Reader::new(input).collect::<Result<Vec<_>, _>>().unwrap(),
        expected
    );
    #[cfg(feature = "serde")]
    assert_eq!(
        serde::EdnStreamDeserializer::<i64>::new(input)
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        [1, 2]
    );

    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.read_i64(), Ok(1));
    assert_eq!(stream.expect_eof(), Err(trailing));
    assert_eq!(stream.peek_byte(), Ok(Some(b'2')));
    assert_eq!(stream.position(), offset);
    assert_eq!(stream.read_i64(), Ok(2));
    stream.expect_eof().unwrap();
}

#[rstest]
fn test_reader_next_whitespace(separators: [char; 26]) {
    for sep in separators {
        let input = sep.to_string();
        assert_eq!(read_all(&input).unwrap(), []);
        assert_eq!(Reader::new(&input).next(), None, "{sep:?}");
        #[cfg(feature = "serde")]
        assert_eq!(
            serde::EdnStreamDeserializer::<i64>::new(&input).next(),
            None,
            "{sep:?}"
        );
        let mut stream = EdnStreamDeserializer::new(&input);
        assert_eq!(stream.peek_byte(), Ok(None), "{sep:?}");
        assert_eq!(stream.position(), input.len());
    }
}

#[rstest]
#[case::empty("")]
#[case::comment("; only")]
#[case::multiple(",; é\r;other\n;tail\r\n\u{3000}")]
#[case::discard("#_ 3 ;tail")]
fn test_reader_next_empty(#[case] input: &str) {
    let eof = ParseError::UnexpectedEof {
        offset: input.len(),
    };
    assert_eq!(read_string(input), Err(EdnError::Parse(eof.clone())));
    assert_eq!(read_all(input).unwrap(), []);
    assert_eq!(Reader::new(input).next(), None);
    #[cfg(feature = "serde")]
    assert_eq!(serde::EdnStreamDeserializer::<i64>::new(input).next(), None);

    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.peek_byte(), Ok(None));
    assert_eq!(stream.position(), input.len());
    assert_eq!(stream.expect_eof(), Ok(()));
    assert_eq!(stream.read_skip_value(), Err(eof));
}

#[rstest]
#[case::eof("1;tail")]
#[case::cr("1;tail\r")]
#[case::lf("1;tail\n")]
#[case::crlf("1;tail\r\n")]
#[case::nel("1;c\u{85}2")]
#[case::line_separator("1;c\u{2028}2")]
#[case::paragraph_separator("1;c\u{2029}2")]
#[case::leading_and_trailing(";before\r1 ;after")]
#[case::discard("1 #_ 2 ;tail")]
#[case::duplicate("1 #_ #{1 1}")]
fn test_reader_next_comments(#[case] input: &str) {
    assert_eq!(read_string(input), Ok(Edn::Int(1)));
    assert_eq!(read_all(input).unwrap(), [Edn::Int(1)]);
    let mut reader = Reader::new(input);
    assert_eq!(reader.next(), Some(Ok(Edn::Int(1))));
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut iter = serde::EdnStreamDeserializer::<i64>::new(input);
        assert_eq!(iter.next(), Some(Ok(1)));
        assert_eq!(iter.next(), None);
    }
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.read_value_slice(), Ok("1"));
    stream.expect_eof().unwrap();
    assert_eq!(stream.position(), input.len());
}

#[rstest]
#[case::unexpected_token("\"é\" ;c\r ] 3", ParseError::UnexpectedToken { offset: 9, found: ']' })]
#[case::unterminated("\"é\"\u{3000}[", ParseError::UnexpectedEof { offset: 8 })]
#[case::escape(r#""é" "λ\t\u00E9""#, ParseError::InvalidEscape { offset: 10 })]
#[case::missing_payload("\"é\" #ex/id ;tail", ParseError::UnexpectedEof { offset: 17 })]
#[case::duplicate("\"é\" {:a 1 :a 2}", ParseError::DuplicateKey { offset: 11 })]
#[case::duplicate_member("\"é\" #{:λ,#_ :λ ;c\r\n\u{2003}:λ}", ParseError::DuplicateSetMember { offset: 25 })]
fn test_reader_next_error(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_all(input), Err(expected.clone()));
    let mut reader = Reader::new(input);
    assert_eq!(reader.next(), Some(Ok(Edn::string("é"))));
    assert_eq!(reader.next(), Some(Err(expected.clone())));
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut iter = serde::EdnStreamDeserializer::<String>::new(input);
        assert_eq!(iter.next(), Some(Ok("é".to_owned())));
        assert_eq!(iter.next(), Some(Err(expected)));
        assert_eq!(iter.next(), None);
    }
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.read_value_slice(), Ok("\"é\""));
    assert_eq!(stream.read_value(), Err(error));
}

#[rstest]
#[case::duplicate_key("{:a 1 :a 2}")]
#[case::duplicate_member("#{:λ,#_ :λ ;c\r\n\u{2003}:λ}")]
#[case::equal_members("#{(1) [1]}")]
#[case::tag("#inst 7")]
#[case::integer("1N")]
#[case::decimal("-3.5M")]
#[case::overflow("1e500")]
#[case::nested(r#"[{:a "a\tb" :a #unknown #_ 1 #{2 2}}]"#)]
fn test_edn_stream_deserializer_read_value_slice_readable(#[case] form: &str) {
    let input = format!(";é\r\n{form} 7");
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_value_slice(), Ok(form));
    assert_eq!(stream.position(), 5 + form.len());
    assert_eq!(stream.read_i64(), Ok(7));
    let mut stream = EdnStreamDeserializer::new(&input);
    stream.read_skip_value().unwrap();
    assert_eq!(stream.position(), 5 + form.len());
    assert_eq!(stream.read_i64(), Ok(7));
    let discarded = format!("#_ {input}");
    assert_eq!(read_string(&discarded), Ok(Edn::Int(7)));
    assert_eq!(EdnStreamDeserializer::new(&discarded).read_i64(), Ok(7));
}
