//! Property tests for EDN readers, values and writers.
//!
//! Whitespace insertion preserves the value at token boundaries. The vector
//! uses one run around arbitrary integers. The map varies each run independently
//! and checks that the same characters inside a string remain data.
//! The round-trip and ordering properties include Unicode identifiers and
//! qualified names. The keyword readers also receive arbitrary strings.
//! Repeating a displayed value as a map key or set member must locate the
//! second occurrence after any EDN separator.
//! Copying a generated tree with ToEdn preserves its value and its printed
//! form, which distinguishes lists from vectors even in nested collections.
//! With Jiff, timestamps across its range exercise the UTC year limit and
//! round-trip through EDN text to the same instant.

#[path = "property/cursor.rs"]
mod cursor;
#[path = "property/edn.rs"]
mod edn;
#[path = "property/native.rs"]
mod native;
#[path = "property/strategy.rs"]
mod strategy;

#[cfg(feature = "jiff")]
use jiff::Timestamp;
use proptest::prelude::*;
use strategy::{edn_strategy, symbol_name_strategy};
#[cfg(feature = "jiff")]
use umol_edn::serde::EdnTagged;
#[cfg(feature = "jiff")]
use umol_edn::{inst_to_edn, FromEdn};
use umol_edn::{read_string, Edn, EdnError, EdnMap, EdnStreamDeserializer, ParseError, ToEdn};

const WHITESPACE: &str =
    r"[\u0009-\u000D ,\u0085\u00A0\u1680\u2000-\u200A\u2028\u2029\u202F\u205F\u3000]{1,12}";

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[cfg(feature = "jiff")]
    #[test]
    fn test_inst_to_edn_roundtrip(
        nanos in Timestamp::MIN.as_nanosecond()..=Timestamp::MAX.as_nanosecond(),
    ) {
        let timestamp = Timestamp::from_nanosecond(nanos).unwrap();
        let first = "0000-01-01T00:00:00Z".parse::<Timestamp>().unwrap();
        let value = inst_to_edn(&timestamp);
        prop_assert_eq!(value.is_some(), timestamp >= first);
        if let Some(value) = value {
            let tagged = EdnTagged::<String>::from_edn_str(&value.to_string()).unwrap();
            prop_assert_eq!(tagged.tag, "inst");
            prop_assert!(tagged.value.ends_with('Z'));
            prop_assert_eq!(tagged.value.parse::<Timestamp>().unwrap(), timestamp);
        }
    }

    /// Inserting EDN whitespace between tokens preserves values in both reader paths.
    #[test]
    fn test_read_string_whitespace(
        first in any::<i64>(),
        second in any::<i64>(),
        whitespace in WHITESPACE,
    ) {
        let input = format!("{whitespace}[{first}{whitespace}{second}]{whitespace}");
        let value = read_string(&input).unwrap();
        prop_assert_eq!(value.as_vector().unwrap(), [Edn::Int(first), Edn::Int(second)]);
        let mut reader = EdnStreamDeserializer::new(&input);
        reader.consume_byte(b'[').unwrap();
        prop_assert_eq!(reader.read_i64().unwrap(), first);
        prop_assert_eq!(reader.read_i64().unwrap(), second);
        reader.consume_byte(b']').unwrap();
        reader.expect_eof().unwrap();
    }

    #[test]
    fn test_read_string_map_whitespace(runs in prop::array::uniform7(WHITESPACE)) {
        let [open, key, contents, between, tag, payload, close] = runs;
        let tagged = format!(r"#ex/mark{payload}\space");
        let input = format!(r#"{{{open}:text{key}"{contents}"{between}:mark{tag}{tagged}{close}}}"#);
        let expected = Edn::Map(EdnMap::from_iter([
            (Edn::keyword("text"), Edn::string(&contents)),
            (Edn::keyword("mark"), Edn::Tagged("ex/mark".into(), Box::new(Edn::Char(' ')))),
        ]));
        prop_assert_eq!(read_string(&input).unwrap(), expected);

        let mut reader = EdnStreamDeserializer::new(&input);
        reader.consume_byte(b'{').unwrap();
        prop_assert_eq!(reader.read_keyword_name().unwrap(), "text");
        prop_assert_eq!(reader.read_string().unwrap(), contents);
        prop_assert_eq!(reader.read_keyword_name().unwrap(), "mark");
        prop_assert_eq!(reader.read_value_slice().unwrap(), tagged);
        reader.consume_byte(b'}').unwrap();
        reader.expect_eof().unwrap();
    }

    /// Keyword readers accept the same complete input and preserve the same name as tree parsing.
    #[test]
    fn test_edn_stream_deserializer_read_keyword_name_parity(
        name in prop_oneof![
            symbol_name_strategy(),
            "[0-9][a-zA-Z0-9/_-]{0,20}",
            any::<String>(),
        ],
    ) {
        let input = format!(":{name}");
        let tree = read_string(&input).ok().and_then(|value| match value {
            Edn::Keyword(keyword) => Some(keyword.as_str().to_owned()),
            _ => None,
        });
        let mut reader = EdnStreamDeserializer::new(&input);
        let keyword = reader.read_keyword_name()
            .and_then(|name| reader.expect_eof().map(|()| name))
            .ok();
        let mut reader = EdnStreamDeserializer::new(&input);
        let string_or_keyword = reader.read_string_or_keyword()
            .and_then(|name| reader.expect_eof().map(|()| name.into_owned()))
            .ok();
        prop_assert_eq!(keyword, tree.as_deref());
        prop_assert_eq!(&string_or_keyword, &tree);
    }

    #[test]
    fn test_edn_to_edn(edn in edn_strategy()) {
        let copy = edn.to_edn();
        prop_assert_eq!(&copy, &edn);
        prop_assert_eq!(copy.to_string(), edn.to_string());
    }

    #[test]
    fn test_edn_fmt_roundtrip(edn in edn_strategy()) {
        let displayed = edn.to_string();
        let reparsed = read_string(&displayed)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, displayed)))?;
        prop_assert_eq!(edn, reparsed);
    }

    #[test]
    fn test_read_string_duplicates(value in edn_strategy(), sep in WHITESPACE) {
        let text = value.to_string();
        let set = format!("#{{{text}{sep}{text}}}");
        let map = format!("{{{text} 1{sep}{text} 2}}");
        prop_assert_eq!(
            read_string(&set),
            Err(EdnError::Parse(ParseError::DuplicateSetMember { offset: 2 + text.len() + sep.len() }))
        );
        prop_assert_eq!(
            read_string(&map),
            Err(EdnError::Parse(ParseError::DuplicateKey { offset: 3 + text.len() + sep.len() }))
        );
    }

    #[test]
    fn test_edn_fmt_readability(edn in edn_strategy()) {
        let displayed = edn.to_string();
        read_string(&displayed)
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, displayed)))?;
    }

    #[test]
    fn test_edn_fmt_stability(edn in edn_strategy()) {
        let d1 = edn.to_string();
        let p1 = read_string(&d1)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, d1)))?;
        let d2 = p1.to_string();
        let p2 = read_string(&d2)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, d2)))?;
        prop_assert_eq!(p1, p2);
        prop_assert_eq!(d1, d2);
    }
}
