//! EDN token separators at form boundaries and inside literals.

use std::borrow::Cow;

use rstest::{fixture, rstest};
use umol_edn::{
    read_all, read_string, Edn, EdnError, EdnMap, EdnSet, EdnStreamDeserializer, ParseError, Reader,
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
    }
}

#[rstest]
fn test_read_string_character_whitespace(separators: [char; 26]) {
    for sep in separators {
        let escaped = format!(r"\u{:04X}", sep as u32);
        assert_eq!(read_string(&escaped).unwrap(), Edn::Char(sep));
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
fn test_read_all_whitespace(separators: [char; 26]) {
    for sep in separators {
        let input = format!("{sep}:start{sep}#ex/id{sep}7{sep}end");
        let expected = [
            Edn::keyword("start"),
            Edn::Tagged("ex/id".into(), Box::new(Edn::Int(7))),
            Edn::symbol("end"),
        ];
        assert_eq!(read_all(&input).unwrap(), expected, "{input:?}");
        let values = Reader::new(&input).collect::<Result<Vec<_>, _>>().unwrap();
        assert_eq!(values, expected, "{input:?}");

        let mut stream = EdnStreamDeserializer::new(&input);
        assert_eq!(stream.read_keyword_name().unwrap(), "start");
        stream.read_skip_value().unwrap();
        assert_eq!(stream.read_value_slice().unwrap(), "end");
        stream.expect_eof().unwrap();
    }
}
