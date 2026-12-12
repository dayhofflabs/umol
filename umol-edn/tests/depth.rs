//! A form may have at most 128 open collections, tags and discards.

use std::sync::Arc;

use rstest::rstest;
#[cfg(feature = "serde")]
use umol_edn::serde;
use umol_edn::{
    read_all, read_all_with, read_string, read_string_with, Edn, EdnError, EdnStreamDeserializer,
    ParseConfig, ParseError, Reader,
};

#[rstest]
#[case::list("(", ")")]
#[case::vector("[", "]")]
#[case::map("{:n ", "}")]
#[case::set("#{", "}")]
#[case::tag("#ex/a ", "")]
fn test_read_string_depth(#[case] open: &str, #[case] close: &str) {
    let input = format!("{}1{}", open.repeat(128), close.repeat(128));
    assert_eq!(read_string(&input).unwrap().to_string(), input);
    let values = read_all(&input).unwrap();
    assert_eq!(values.len(), 1);
    assert_eq!(values[0].to_string(), input);
    let mut reader = Reader::new(&input);
    assert_eq!(reader.next().unwrap().unwrap().to_string(), input);
    assert_eq!(reader.next(), None);
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_value_slice(), Ok(input.as_str()));
    stream.expect_eof().unwrap();
}

#[rstest]
#[case::list("(", ")", 128)]
#[case::vector("[", "]", 128)]
#[case::map("{:n ", "}", 512)]
#[case::set("#{", "}", 256)]
#[case::tag("#ex/a ", "", 768)]
#[case::discard("#_ ", " 1", 384)]
fn test_read_string_depth_error(#[case] open: &str, #[case] close: &str, #[case] offset: usize) {
    let input = format!("{}1{}", open.repeat(129), close.repeat(129));
    let error = ParseError::RecursionLimit { offset };
    let expected = EdnError::Parse(error.clone());
    let actual = read_string(&input).unwrap_err();
    assert_eq!(actual, expected);
    assert_eq!(
        actual.to_string(),
        format!("recursion limit exceeded at byte {offset}")
    );
    assert_eq!(read_all(&input), Err(expected.clone()));
    let mut reader = Reader::new(&input);
    assert_eq!(reader.next(), Some(Err(expected.clone())));
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut iter = serde::EdnStreamDeserializer::<serde::DynEdn>::new(&input);
        assert_eq!(iter.next(), Some(Err(expected)));
        assert_eq!(iter.next(), None);
    }
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_skip_value(),
        Err(error.clone())
    );
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_value_slice(),
        Err(error)
    );
}

#[rstest]
fn test_read_string_mixed_depth() {
    let value = format!("{}1{}", "[".repeat(123), "]".repeat(123));
    let input = format!("#_ (#ex/t {{:a #{{{value}}}}}) 7");
    assert_eq!(read_string(&input), Ok(Edn::Int(7)));
    assert_eq!(read_all(&input).unwrap(), [Edn::Int(7)]);
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_value_slice(), Ok("7"));
    stream.expect_eof().unwrap();
}

#[rstest]
#[case::mixed("#_ (#ex/t {:a #{", "}}) 7", 124, 139)]
#[case::discarded_vectors("[#_ ", " 2]", 129, 130)]
fn test_read_string_mixed_depth_error(
    #[case] prefix: &str,
    #[case] suffix: &str,
    #[case] vectors: usize,
    #[case] offset: usize,
) {
    let input = format!(
        "{prefix}{}1{}{suffix}",
        "[".repeat(vectors),
        "]".repeat(vectors)
    );
    let error = ParseError::RecursionLimit { offset };
    assert_eq!(read_string(&input), Err(EdnError::Parse(error.clone())));
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_skip_value(),
        Err(error.clone())
    );
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_value_slice(),
        Err(error)
    );
}

#[rstest]
fn test_read_string_discards() {
    let input = format!("{}{}7", "#_ ".repeat(128), "1 ".repeat(128));
    assert_eq!(read_string(&input), Ok(Edn::Int(7)));
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.peek_byte(), Ok(Some(b'7')));
    assert_eq!(stream.read_value_slice(), Ok("7"));
    stream.expect_eof().unwrap();
}

#[rstest]
fn test_read_string_siblings() {
    let discards = "#_ 1 ".repeat(10_000);
    let input = format!(
        "{}{}2 {}{}",
        "[".repeat(127),
        discards,
        discards,
        "]".repeat(127)
    );
    let expected = format!("{}2{}", "[".repeat(127), "]".repeat(127));
    assert_eq!(read_string(&input).unwrap().to_string(), expected);
    let mut stream = EdnStreamDeserializer::new(&input);
    for _ in 0..127 {
        stream.consume_byte(b'[').unwrap();
    }
    assert_eq!(stream.read_i64(), Ok(2));
    for _ in 0..127 {
        assert_eq!(stream.try_consume_byte(b']'), Ok(true));
    }
    stream.expect_eof().unwrap();
}

#[rstest]
fn test_read_all_depth() {
    let source = format!("{}0{}", "[".repeat(127), "]".repeat(127));
    let input = format!("\"é\" #_ {source} #_ {source}");
    assert_eq!(read_string(&input), Ok(Edn::string("é")));
    assert_eq!(read_all(&input).unwrap(), [Edn::string("é")]);
    let mut reader = Reader::new(&input);
    assert_eq!(reader.next(), Some(Ok(Edn::string("é"))));
    assert_eq!(reader.next(), None);
    let mut stream = EdnStreamDeserializer::new(&input);
    stream.read_skip_value().unwrap();
    stream.expect_eof().unwrap();
    assert_eq!(stream.position(), input.len());
}

#[rstest]
fn test_read_all_depth_error() {
    let source = format!("{}0{}", "[".repeat(128), "]".repeat(128));
    let input = format!("\"é\" #_ {source}");
    let error = ParseError::RecursionLimit { offset: 135 };
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_string(&input), Err(expected.clone()));
    assert_eq!(read_all(&input), Err(expected.clone()));
    let mut reader = Reader::new(&input);
    assert_eq!(reader.next(), Some(Ok(Edn::string("é"))));
    assert_eq!(reader.next(), Some(Err(expected.clone())));
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut iter = serde::EdnStreamDeserializer::<String>::new(&input);
        assert_eq!(iter.next(), Some(Ok("é".to_owned())));
        assert_eq!(iter.next(), Some(Err(expected)));
        assert_eq!(iter.next(), None);
    }
    let mut stream = EdnStreamDeserializer::new(&input);
    stream.read_skip_value().unwrap();
    assert_eq!(stream.expect_eof(), Err(error));
}

#[rstest]
fn test_reader_with_config_depth() {
    let mut config = ParseConfig::default();
    config
        .tag_readers
        .insert("ex/id", Arc::new(|value| Ok(value)));
    let tags = "#ex/id ".repeat(128);
    let first = format!("{tags}3");
    let input = format!("{first} {tags}#ex/id 4");
    let error = EdnError::Parse(ParseError::RecursionLimit {
        offset: first.len() + 1 + tags.len(),
    });
    assert_eq!(read_string_with(&first, &config), Ok(Edn::Int(3)));
    assert_eq!(read_all_with(&input, &config), Err(error.clone()));
    let mut reader = Reader::with_config(&input, config);
    assert_eq!(reader.next(), Some(Ok(Edn::Int(3))));
    assert_eq!(reader.next(), Some(Err(error)));
    assert_eq!(reader.next(), None);
}

#[rstest]
#[case::list("(1)", "(1)")]
#[case::vector("[1]", "[1]")]
#[case::map("{:n 1}", "{:n 1}")]
#[case::set("#{1}", "#{1}")]
#[case::tag("#ex/t 1", "#ex/t 1")]
#[case::discard("#_ 1 2", "2")]
fn test_edn_stream_deserializer_read_value_slice_depth(
    #[case] value: &str,
    #[case] expected: &str,
) {
    let input = format!("{}{value} {value}{}", "[".repeat(127), "]".repeat(127));
    let retained = format!(
        "{}{expected} {expected}{}",
        "[".repeat(127),
        "]".repeat(127)
    );
    assert_eq!(read_string(&input).unwrap().to_string(), retained);
    let mut stream = EdnStreamDeserializer::new(&input);
    for _ in 0..127 {
        assert_eq!(stream.try_consume_byte(b'['), Ok(true));
    }
    assert_eq!(stream.read_skip_value(), Ok(()));
    assert_eq!(stream.read_value_slice(), Ok(expected));
    for _ in 0..127 {
        stream.consume_byte(b']').unwrap();
    }
    stream.expect_eof().unwrap();
}

#[rstest]
#[case::list("(1)")]
#[case::vector("[1]")]
#[case::map("{:n 1}")]
#[case::set("#{1}")]
#[case::tag("#ex/t 1")]
#[case::discard("#_ 1 2")]
fn test_edn_stream_deserializer_read_value_slice_error(#[case] value: &str) {
    let input = format!("{}{value}{}", "[".repeat(128), "]".repeat(128));
    let error = ParseError::RecursionLimit { offset: 128 };
    assert_eq!(read_string(&input), Err(EdnError::Parse(error.clone())));
    let mut stream = EdnStreamDeserializer::new(&input);
    for _ in 0..128 {
        stream.consume_byte(b'[').unwrap();
    }
    assert_eq!(stream.read_skip_value(), Err(error.clone()));
    assert_eq!(stream.read_value_slice(), Err(error));
    assert_eq!(stream.position(), 128);
}

#[rstest]
#[case::list("(", b')')]
#[case::vector("[", b']')]
#[case::map("{", b'}')]
#[case::set("#{", b'}')]
fn test_edn_stream_deserializer_consume_byte_depth(#[case] open: &str, #[case] close: u8) {
    let pair = format!("{open}{}", close as char);
    let input = format!("{}{}{}", "[".repeat(127), pair.repeat(256), "]".repeat(127));
    let mut stream = EdnStreamDeserializer::new(&input);
    for _ in 0..127 {
        stream.consume_byte(b'[').unwrap();
    }
    for _ in 0..128 {
        assert_eq!(stream.try_consume_byte(b'}'), Ok(false));
        for byte in open.bytes() {
            stream.consume_byte(byte).unwrap();
        }
        assert_eq!(stream.try_consume_byte(close), Ok(true));
        for byte in open.bytes() {
            assert_eq!(stream.try_consume_byte(byte), Ok(true));
        }
        stream.consume_byte(close).unwrap();
    }
    for _ in 0..127 {
        stream.consume_byte(b']').unwrap();
    }
    stream.expect_eof().unwrap();
}

#[rstest]
#[case::list("(")]
#[case::vector("[")]
#[case::map("{")]
#[case::set("#{")]
fn test_edn_stream_deserializer_consume_byte_error(#[case] opener: &str) {
    let input = format!("{}\u{2003}{opener}", "[".repeat(128));
    let open = opener.as_bytes()[0];
    let mut stream = EdnStreamDeserializer::new(&input);
    for _ in 0..128 {
        assert_eq!(stream.try_consume_byte(b'['), Ok(true));
    }
    assert_eq!(stream.peek_byte(), Ok(Some(open)));
    assert_eq!(stream.try_consume_byte(b']'), Ok(false));
    let error = ParseError::RecursionLimit { offset: 131 };
    assert_eq!(stream.try_consume_byte(open), Err(error.clone()));
    assert_eq!(stream.consume_byte(open), Err(error));
    assert_eq!(stream.position(), 131);
}
