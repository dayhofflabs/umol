//! Check the source boundaries and interpretation of the shared EDN seeds.

use std::fs;
use std::path::PathBuf;

use rstest::rstest;
use umol_edn::{
    read_all, read_string_with, DuplicateKeyPolicy, EdnError, EdnStreamDeserializer, ParseConfig,
    ParseError,
};

#[rstest]
#[case::tag(include_str!("../seeds/unqualified_tag.edn"), "#foo 1")]
#[case::last_wins(include_str!("../seeds/duplicate_key.edn"), "{(1) 2}")]
fn test_read_string_with_seeds(#[case] input: &str, #[case] expected: &str) {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    };
    assert_eq!(
        read_string_with(input, &config).unwrap().to_string(),
        expected
    );
}

#[rstest]
fn test_read_all_seeds(#[files("seeds/*.edn")] path: PathBuf) {
    let input = fs::read_to_string(&path).unwrap();
    let values = read_all(&input);
    let check_values = |expected: &[&str]| {
        let forms = values
            .as_ref()
            .unwrap()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>();
        assert_eq!(forms, expected);
    };
    let parse_error = || match &values {
        Err(EdnError::Parse(error)) => error,
        other => panic!("expected a parse error, got {other:?}"),
    };
    match path.file_stem().unwrap().to_str().unwrap() {
        "adjacent" => check_values(&["2", r#""é""#, r"\]", "(2)", ":k#", "{}"]),
        "attached_discard" => check_values(&["λ#_", "[]", "2"]),
        "comment" => check_values(&[r"\space", ":k"]),
        "datalog" | "escapes" => check_values(&[&input]),
        "discard" => check_values(&["[3]"]),
        "ignored" => check_values(&[]),
        "bignum" if cfg!(feature = "bignum") => check_values(&["[3N 3M 9223372036854775808N]"]),
        "bignum" => assert!(matches!(
            parse_error(),
            ParseError::UnsupportedFeature {
                feature: "bignum",
                ..
            }
        )),
        "inst" | "invalid_inst" if !cfg!(feature = "jiff") => assert!(matches!(
            parse_error(),
            ParseError::UnsupportedFeature {
                feature: "jiff",
                ..
            }
        )),
        "uuid" | "invalid_uuid" if !cfg!(feature = "uuid") => assert!(matches!(
            parse_error(),
            ParseError::UnsupportedFeature {
                feature: "uuid",
                ..
            }
        )),
        "inst" | "uuid" => check_values(&[&input]),
        "invalid_inst" => assert!(matches!(parse_error(), ParseError::InvalidInst { .. })),
        "invalid_uuid" => assert!(matches!(parse_error(), ParseError::InvalidUuid { .. })),
        "duplicate_key" => assert!(matches!(parse_error(), ParseError::DuplicateKey { .. })),
        "duplicate_member" => assert!(matches!(
            parse_error(),
            ParseError::DuplicateSetMember { .. }
        )),
        "unqualified_tag" => assert!(matches!(parse_error(), ParseError::InvalidTag { .. })),
        "invalid_char" => assert!(matches!(
            parse_error(),
            ParseError::InvalidCharLiteral { .. }
        )),
        "invalid_number" | "invalid_discard" => {
            assert!(matches!(parse_error(), ParseError::InvalidNumber { .. }))
        }
        name => panic!("missing expected result for seed {name}"),
    }
}

#[rstest]
fn test_edn_stream_deserializer_read_value_slice_seeds(#[files("seeds/*.edn")] path: PathBuf) {
    let input = fs::read_to_string(&path).unwrap();
    let mut cursor = EdnStreamDeserializer::new(&input);
    let name = path.file_stem().unwrap().to_str().unwrap();
    let forms: &[&str] = match name {
        "adjacent" => &["2", r#""é""#, r"\]", "(2)", ":k#", "{}"],
        "attached_discard" => &["λ#_", "[]", "2"],
        "comment" => &[r"\space", ":k"],
        "duplicate_member" => &["#{(1) [1]}", "[:pt [3 4]]"],
        "ignored" => &[],
        "invalid_char" => {
            assert!(matches!(
                cursor.read_value_slice(),
                Err(ParseError::InvalidCharLiteral { .. })
            ));
            return;
        }
        "invalid_discard" | "invalid_number" => {
            if name == "invalid_discard" {
                assert_eq!(cursor.read_value_slice(), Ok(r#""é""#));
            }
            assert!(matches!(
                cursor.read_value_slice(),
                Err(ParseError::InvalidNumber { .. })
            ));
            return;
        }
        _ => &[&input],
    };
    for form in forms {
        assert_eq!(cursor.read_value_slice(), Ok(*form));
    }
    cursor.expect_eof().unwrap();
}
