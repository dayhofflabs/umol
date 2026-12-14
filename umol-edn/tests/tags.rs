//! Tag validation, dispatch and discard in the tree, native stream and serde readers.

use std::borrow::Cow;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use hashbrown::Equivalent;
#[cfg(feature = "jiff")]
use jiff::Timestamp;
use rstest::{fixture, rstest};
#[cfg(feature = "jiff")]
use umol_edn::inst_to_edn;
#[cfg(feature = "serde")]
use umol_edn::serde;
use umol_edn::serde::{DynEdn, EdnTagged};
#[cfg(feature = "uuid")]
use umol_edn::uuid_to_edn;
use umol_edn::{
    read_all, read_all_with, read_string, read_string_with, DuplicateKeyPolicy, Edn, EdnError,
    EdnKeyRef, EdnMap, EdnSet, EdnStreamDeserializer, FormatConfig, FromEdn, ParseConfig,
    ParseError, Reader, TagFn, TagReaders,
};
#[cfg(feature = "uuid")]
use uuid::Uuid;

#[rstest]
#[case::inst("inst")]
#[case::uuid("uuid")]
#[case::user("app/id")]
fn test_tag_readers_get(#[case] tag: &str) {
    let mut readers = TagReaders::default();
    assert!(readers.get(tag).is_none());
    assert!(TagReaders::empty().get(tag).is_none());
    let first: TagFn = Arc::new(|_| Ok(Edn::Nil));
    let second: TagFn = Arc::new(|_| Ok(Edn::Bool(true)));
    readers.insert(tag, first.clone());
    assert!(Arc::ptr_eq(readers.get(tag).unwrap(), &first));
    readers.insert(tag, second.clone());
    assert!(Arc::ptr_eq(readers.get(tag).unwrap(), &second));
}

#[fixture]
fn empty() -> ParseConfig {
    ParseConfig {
        tag_readers: TagReaders::empty(),
        ..Default::default()
    }
}

#[fixture]
fn overrides() -> ParseConfig {
    let mut config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    for tag in ["inst", "uuid", "app/text"] {
        config.tag_readers.insert(
            tag,
            Arc::new(move |_| panic!("unexpected reader for #{tag}")),
        );
    }
    config
}

#[rstest]
#[case::edn("1985-04-12T23:20:50.52Z")]
#[case::utc("2024-01-01T00:00:00Z")]
#[case::lowercase("2024-02-29t07:08:09z")]
#[case::unknown_offset("2026-02-01T00:00:00-00:00")]
#[case::east("2026-02-01T03:04:05.123456789+05:30")]
#[case::west("2026-02-01T03:04:05.100-03:30")]
#[case::leap_second("2016-12-31T23:59:60.250Z")]
#[case::first_year("0000-01-01T00:00:00+23:59")]
#[case::last_year("9999-12-31T00:00:00+23:59")]
#[case::west_limit("2026-02-01T00:00:00-23:59")]
fn test_read_string_inst(#[case] text: &str, empty: ParseConfig) {
    assert_tagged_string("inst", text, &empty);
}

#[rstest]
#[case::lower("f81d4fae-7dec-11d0-a765-00a0c91e6bf6")]
#[case::upper("F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6")]
#[case::mixed("f81D4FAe-7dEc-11d0-a765-00a0C91E6bF6")]
#[case::nil("00000000-0000-0000-0000-000000000000")]
#[case::max("ffffffff-ffff-ffff-ffff-ffffffffffff")]
fn test_read_string_uuid(#[case] text: &str, empty: ParseConfig) {
    assert_tagged_string("uuid", text, &empty);
}

fn assert_tagged_string(name: &str, text: &str, empty: &ParseConfig) {
    let input = format!(r#"#{name} "{text}""#);
    let value = read_string(&input).unwrap();
    let Edn::Tagged(tag, payload) = &value else {
        panic!("expected a tagged value for {input}");
    };
    assert!(matches!(tag, Cow::Borrowed(s) if *s == name));
    assert!(matches!(&**payload, Edn::Str(Cow::Borrowed(s)) if *s == text));
    assert_eq!(value.to_string(), input);
    assert_eq!(read_string_with(&input, empty).unwrap().to_string(), input);
    let mut config = empty.clone();
    config
        .tag_readers
        .insert(name, Arc::new(|payload| Ok(payload)));
    let payload = read_string_with(&input, &config).unwrap();
    assert!(matches!(payload, Edn::Str(Cow::Borrowed(s)) if s == text));
    let expected = EdnTagged::new(name, text.to_owned());
    assert_eq!(
        EdnTagged::<String>::from_edn_str(&input),
        Ok(expected.clone())
    );
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_value_slice(),
        Ok(input.as_str())
    );
    assert_eq!(EdnStreamDeserializer::new(&input).read_skip_value(), Ok(()));
    #[cfg(feature = "serde")]
    {
        let tagged = serde::from_str::<EdnTagged<String>>(&input).unwrap();
        assert_eq!(tagged, expected);
        assert_eq!(serde::to_string(&tagged).unwrap(), input);
    }
}

#[rstest]
#[case::not_a_date("not-a-date")]
#[case::date("2024-01-01")]
#[case::calendar("2023-02-29T00:00:00Z")]
#[case::timestamp_range("9999-12-31T23:59:59Z")]
#[case::hour("2026-02-01T24:00:00Z")]
#[case::minute("2026-02-01T00:60:00Z")]
#[case::second("2026-02-01T00:00:61Z")]
#[case::signed_year("+002026-02-01T00:00:00Z")]
#[case::negative_year("-000001-12-31T23:59:59Z")]
#[case::compact_date("20260201T00:00:00Z")]
#[case::compact_time("2026-02-01T000000Z")]
#[case::space("2026-02-01 00:00:00Z")]
#[case::minutes_only("2026-02-01T00:00Z")]
#[case::comma("2026-02-01T00:00:00,5Z")]
#[case::empty_fraction("2026-02-01T00:00:00.Z")]
#[case::precision("2026-02-01T00:00:00.0000000001Z")]
#[case::trailing_zero("2026-02-01T00:00:00.1234567890Z")]
#[case::missing_offset("2026-02-01T00:00:00")]
#[case::hours_only("2026-02-01T00:00:00+01")]
#[case::compact_offset("2026-02-01T00:00:00+0100")]
#[case::offset_seconds("2026-02-01T00:00:00+01:00:00")]
#[case::offset_hours("2026-02-01T00:00:00+24:00")]
#[case::negative_offset_hours("2026-02-01T00:00:00.1-25:00")]
#[case::offset_minutes("2026-02-01T00:00:00-00:60")]
#[case::annotation("2026-02-01T00:00:00Z[UTC]")]
#[case::calendar_annotation("2026-02-01T00:00:00+01:00[u-ca=iso8601]")]
#[case::multibyte("2026-02-01T00:00:00.λZ")]
fn test_read_string_inst_format(#[case] text: &str, empty: ParseConfig, overrides: ParseConfig) {
    assert_tag_format("inst", text, cfg!(feature = "jiff"), &empty, &overrides);
}

#[rstest]
#[case::other("not-a-uuid")]
#[case::compact("f81d4fae7dec11d0a76500a0c91e6bf6")]
#[case::braced("{f81d4fae-7dec-11d0-a765-00a0c91e6bf6}")]
#[case::urn("urn:uuid:f81d4fae-7dec-11d0-a765-00a0c91e6bf6")]
#[case::groups("f81d4fa-e7dec-11d0-a765-00a0c91e6bf6")]
#[case::hex("f81d4fae-7dec-11d0-a765-00a0c91e6bfg")]
#[case::multibyte("f81d4fae-7dec-11d0-a765-00a0c91e6bé")]
#[case::space(" f81d4fae-7dec-11d0-a765-00a0c91e6bf6")]
fn test_read_string_uuid_format(#[case] text: &str, empty: ParseConfig, overrides: ParseConfig) {
    assert_tag_format("uuid", text, cfg!(feature = "uuid"), &empty, &overrides);
}

fn assert_tag_format(
    tag: &str,
    text: &str,
    validate: bool,
    empty: &ParseConfig,
    overrides: &ParseConfig,
) {
    if !validate {
        assert_tagged_string(tag, text, empty);
        return;
    }
    let input = format!(r#"#{tag} "{text}""#);
    let EdnError::Parse(parse) = read_string(&input).unwrap_err() else {
        panic!("expected a parse error for {input}");
    };
    let reason = match (&parse, tag) {
        (ParseError::InvalidInst { offset: 6, reason }, "inst")
        | (ParseError::InvalidUuid { offset: 6, reason }, "uuid") => reason,
        _ => panic!("unexpected error for {input}: {parse}"),
    };
    assert!(reason.contains(text));
    let error = EdnError::Parse(parse.clone());
    assert_eq!(read_string_with(&input, empty), Err(error.clone()));
    assert_eq!(read_string_with(&input, overrides), Err(error.clone()));
    assert_eq!(EdnStreamDeserializer::new(&input).read_value(), Err(parse));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<EdnTagged<String>>(&input), Err(error));
}

#[rstest]
#[case::inst("#inst 7", ParseError::InvalidInst {
    offset: 6, reason: "expected string after #inst".into(),
})]
#[case::uuid("#uuid false", ParseError::InvalidUuid {
    offset: 6, reason: "expected string after #uuid".into(),
})]
#[case::inst_separators("[λ #inst #_ :drop, ;skip\r\n 7]", ParseError::InvalidInst {
    offset: 28, reason: "expected string after #inst".into(),
})]
#[case::inst_tag("#inst #app/text 7", ParseError::InvalidInst {
    offset: 6, reason: "expected string after #inst".into(),
})]
#[case::uuid_tag("#uuid #app/text 7", ParseError::InvalidUuid {
    offset: 6, reason: "expected string after #uuid".into(),
})]
#[case::inst_missing(" #inst #_ 1 ;x\r\n", ParseError::UnexpectedEof { offset: 16 })]
#[case::uuid_missing("#uuid", ParseError::UnexpectedEof { offset: 5 })]
#[case::escape(r#"#uuid "é\q""#, ParseError::InvalidEscape { offset: 9 })]
#[case::quote("#inst \"oops", ParseError::UnexpectedEof { offset: 11 })]
fn test_read_string_payload_error(
    #[case] input: &str,
    #[case] error: ParseError,
    empty: ParseConfig,
    overrides: ParseConfig,
) {
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(read_string_with(input, &empty), Err(expected.clone()));
    assert_eq!(read_string_with(input, &overrides), Err(expected.clone()));
    assert_eq!(
        EdnTagged::<String>::from_edn_str(input),
        Err(expected.clone())
    );
    assert_eq!(DynEdn::parse_with(input, &overrides), Err(expected.clone()));
    #[cfg(feature = "serde")]
    assert_eq!(
        serde::from_str_with::<DynEdn>(input, &overrides),
        Err(expected)
    );
    assert_eq!(
        EdnStreamDeserializer::new(input).read_value(),
        Err(error.clone())
    );
    if matches!(
        error,
        ParseError::InvalidInst { .. } | ParseError::InvalidUuid { .. }
    ) {
        assert_eq!(
            EdnStreamDeserializer::new(input).read_value_slice(),
            Ok(input)
        );
    } else {
        assert_eq!(
            EdnStreamDeserializer::new(input).read_value_slice(),
            Err(error)
        );
    }
}

#[rstest]
#[case::inst("\"é\" #inst #_ 1 ;x\r\n 7", ParseError::InvalidInst {
    offset: 21, reason: "expected string after #inst".into(),
})]
#[case::uuid("\"é\" [#uuid , false]", ParseError::InvalidUuid {
    offset: 14, reason: "expected string after #uuid".into(),
})]
#[cfg_attr(feature = "jiff", case::inst_format("\"é\" #inst #_ 1 ;x\r\n \"bad\"", ParseError::InvalidInst {
    offset: 21, reason: "\"bad\": expected an RFC 3339 timestamp".into(),
}))]
#[cfg_attr(feature = "uuid", case::uuid_format("\"é\" [#uuid , \"bad\"]", ParseError::InvalidUuid {
    offset: 14, reason: "\"bad\": expected a hyphenated UUID".into(),
}))]
fn test_read_all_payload_error(
    #[case] input: &str,
    #[case] error: ParseError,
    overrides: ParseConfig,
) {
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_all(input), Err(expected.clone()));
    assert_eq!(read_all_with(input, &overrides), Err(expected.clone()));
    let mut reader = Reader::with_config(input, overrides.clone());
    assert_eq!(reader.next(), Some(Ok(Edn::string("é"))));
    assert_eq!(reader.next(), Some(Err(expected.clone())));
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut values = serde::EdnStreamDeserializer::<String>::with_config(input, overrides);
        assert_eq!(values.next(), Some(Ok("é".to_owned())));
        assert_eq!(values.next(), Some(Err(expected)));
        assert_eq!(values.next(), None);
    }
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(stream.read_string().unwrap(), "é");
    assert_eq!(stream.read_value(), Err(error));
    let mut stream = EdnStreamDeserializer::new(input);
    stream.read_skip_value().unwrap();
    assert_eq!(stream.read_skip_value(), Ok(()));
    assert_eq!(stream.position(), input.len());
}

#[rstest]
#[case::inst(
    "inst",
    "#inst #_ 7, \"2026-02-01T01:00:00.100+01:00\"",
    "2026-02-01T01:00:00.100+01:00"
)]
#[case::uuid(
    "uuid",
    "#uuid\"f81D4FAe-7dEc-11d0-a765-00a0C91E6bF6\"",
    "f81D4FAe-7dEc-11d0-a765-00a0C91E6bF6"
)]
#[cfg_attr(
    not(feature = "jiff"),
    case::inst_escape("inst", r#"#inst "a\nb""#, "a\nb")
)]
#[cfg_attr(
    not(feature = "uuid"),
    case::uuid_escape("uuid", r#"#uuid "a\tb""#, "a\tb")
)]
fn test_read_string_with_builtin(
    #[case] tag: &str,
    #[case] input: &str,
    #[case] expected: &'static str,
) {
    let mut config = ParseConfig::default();
    config.tag_readers.insert(
        tag,
        Arc::new(move |payload| {
            assert_eq!(payload, Edn::string(expected));
            Ok(Edn::Bool(true))
        }),
    );
    assert_eq!(read_string_with(input, &config), Ok(Edn::Bool(true)));
}

#[fixture]
fn double() -> TagFn {
    Arc::new(|value| match value {
        Edn::Int(n) => Ok(Edn::Int(n * 2)),
        _ => panic!("expected an integer"),
    })
}

#[rstest]
#[case::qualified("#calc/double 5", 10)]
#[case::nested("#calc/double #calc/double 5", 20)]
#[case::qualified_inst("#app/inst 5", 10)]
#[case::qualified_uuid("#app/uuid 5", 10)]
fn test_read_string_with_reader(#[case] input: &str, #[case] expected: i64, double: TagFn) {
    let mut config = ParseConfig::default();
    for tag in ["calc/double", "app/inst", "app/uuid"] {
        config.tag_readers.insert(tag, double.clone());
    }
    assert_eq!(read_string_with(input, &config), Ok(Edn::Int(expected)));
}

#[rstest]
#[case::unqualified("#double 5", 1)]
#[case::nested("[#double 5]", 2)]
fn test_read_string_with_namespace(#[case] input: &str, #[case] offset: usize) {
    let mut config = ParseConfig::default();
    let error = EdnError::Parse(ParseError::InvalidTag {
        offset,
        tag: "double".into(),
    });
    assert_eq!(read_string_with(input, &config), Err(error.clone()));
    config
        .tag_readers
        .insert("double", Arc::new(|_| panic!("unexpected reader")));
    assert_eq!(read_string_with(input, &config), Err(error.clone()));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str_with::<i64>(input, &config), Err(error));
}

#[rstest]
#[case::unqualified("#_ [#double 5] 9", Edn::Int(9))]
#[case::user("#_ #app/text 5 9", Edn::Int(9))]
#[case::inst("#_ #inst 7 :ok", Edn::keyword("ok"))]
#[case::uuid("#_ {é [#uuid #_ 3 nil]} true", Edn::Bool(true))]
#[case::uuid_format(r#"#_ [#uuid , "bad"] 7"#, Edn::Int(7))]
fn test_read_string_with_discarded_tag(
    #[case] input: &str,
    #[case] expected: Edn<'_>,
    mut overrides: ParseConfig,
) {
    overrides.allow_unqualified_user_tags = false;
    overrides
        .tag_readers
        .insert("double", Arc::new(|_| panic!("unexpected reader")));
    assert_eq!(read_string_with(input, &overrides), Ok(expected));
}

#[rstest]
#[case::qualified(false)]
#[case::permissive(true)]
fn test_read_string_with_qualified_tag(#[case] allow_unqualified_user_tags: bool, double: TagFn) {
    let mut config = ParseConfig {
        allow_unqualified_user_tags,
        ..Default::default()
    };
    let input = "#calc/double 5";
    assert_eq!(
        read_string_with(input, &config),
        Ok(Edn::Tagged("calc/double".into(), Box::new(Edn::Int(5))))
    );
    config.tag_readers.insert("calc/double", double);
    assert_eq!(read_string_with(input, &config), Ok(Edn::Int(10)));
}

#[rstest]
fn test_read_string_with_unqualified_tag(double: TagFn) {
    let mut config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    assert_eq!(
        read_string_with("#double 5", &config),
        Ok(Edn::Tagged("double".into(), Box::new(Edn::Int(5))))
    );
    config.tag_readers.insert("double", double);
    assert_eq!(read_string_with("#double 5", &config), Ok(Edn::Int(10)));
}

#[rstest]
#[case::custom("app/strict", "#app/strict 1")]
#[case::builtin("inst", r#"#inst "2024-01-01T00:00:00Z""#)]
fn test_read_string_with_reader_error(#[case] tag: &str, #[case] input: &str) {
    let mut config = ParseConfig::default();
    let error = ParseError::TagReaderFailed {
        offset: 1,
        tag: tag.into(),
        message: "unknown entry".into(),
    };
    let failure = error.clone();
    config
        .tag_readers
        .insert(tag, Arc::new(move |_| Err(failure.clone())));
    assert_eq!(
        read_string_with(input, &config),
        Err(EdnError::Parse(error))
    );
}

#[rstest]
#[case::permissive("#_ #double {:n 1 :n 2} #double 5")]
fn test_read_string_with_discard_config(#[case] input: &str, double: TagFn) {
    let mut config = ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        tag_readers: TagReaders::empty(),
        allow_unqualified_user_tags: true,
    };
    config.tag_readers.insert("double", double);
    assert_eq!(read_string_with(input, &config), Ok(Edn::Int(10)));
}

#[rstest]
#[case::inst(
    r#"#inst "2026-02-01T00:00:00Z""#,
    r#"#inst "2026-02-01T01:00:00+01:00""#,
    cfg!(feature = "jiff"),
)]
#[case::uuid(
    r#"#uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6""#,
    r#"#uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6""#,
    cfg!(feature = "uuid"),
)]
fn test_read_string_with_duplicates(#[case] a: &str, #[case] b: &str, #[case] duplicate: bool) {
    let input = format!("{{{a} 1 {b} 2}}");
    let set = format!("#{{{a} {b}}}");
    let config = ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    };
    let map = read_string_with(&input, &config).unwrap();
    if duplicate {
        assert_eq!(
            read_string(&input),
            Err(EdnError::Parse(ParseError::DuplicateKey {
                offset: a.len() + 4
            }))
        );
        assert_eq!(map.to_string(), format!("{{{a} 2}}"));
        let error = EdnError::Parse(ParseError::DuplicateSetMember {
            offset: a.len() + 3,
        });
        assert_eq!(read_string(&set), Err(error.clone()));
        assert_eq!(read_string_with(&set, &config), Err(error));
    } else {
        assert_eq!(map.to_string(), input);
        assert_eq!(read_string(&input), Ok(map));
        assert_eq!(read_string(&set).unwrap().to_string(), set);
    }
}

#[rstest]
#[case::tag("#{4 #app/double 2}", 4)]
#[case::integer("#{#app/double 2 4}", 16)]
fn test_read_string_with_duplicate_set_member(
    #[case] input: &str,
    #[case] offset: usize,
    double: TagFn,
) {
    let mut config = ParseConfig::default();
    config.tag_readers.insert("app/double", double);
    assert_eq!(
        read_string_with(input, &config),
        Err(EdnError::Parse(ParseError::DuplicateSetMember { offset }))
    );
}

#[rstest]
#[case::direct("#_ #app/id 1 #app/id 7")]
#[case::nested("#_ [#app/id 1 (#app/id 2) {#app/id 3 #{#app/id 4}}] #app/id 7")]
#[case::tags("#_ #app/id #app/id 1 #app/id 7")]
#[case::discards("#_ #_ #app/id 1 #app/id 2 #app/id 7")]
#[case::payload("#app/id #_ #app/id 1 7")]
#[case::trailing("#app/id 7 #_ #app/id 1")]
#[case::builtins(
    r#"#_ [#inst "2024-01-01T00:00:00Z" #uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6"] #app/id 7"#
)]
fn test_read_string_with_discard(#[case] input: &str) {
    let calls = Arc::new(AtomicUsize::new(0));
    let count = calls.clone();
    let reader: TagFn = Arc::new(move |value| {
        count.fetch_add(1, Ordering::Relaxed);
        Ok(value)
    });
    let mut config = ParseConfig::default();
    for tag in ["app/id", "inst", "uuid"] {
        config.tag_readers.insert(tag, reader.clone());
    }
    assert_eq!(read_string_with(input, &config), Ok(Edn::Int(7)));
    assert_eq!(calls.load(Ordering::Relaxed), 1);
}

#[rstest]
#[case::inst(
    r#"#inst "2026-02-01T00:00:00Z""#,
    r#"#inst "2026-02-01T01:00:00+01:00""#,
    cfg!(feature = "jiff"),
)]
#[case::leap(
    r#"#inst "2016-12-31T23:59:60.250Z""#,
    r#"#inst "2016-12-31T23:59:59.25Z""#,
    cfg!(feature = "jiff"),
)]
#[case::nanos(
    r#"#inst "2026-02-01T00:00:00Z""#,
    r#"#inst "2026-02-01T00:00:00.000000001Z""#,
    false
)]
#[case::uuid(
    r#"#uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6""#,
    r#"#uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6""#,
    cfg!(feature = "uuid"),
)]
#[case::user(
    r#"#app/inst "2026-02-01T00:00:00Z""#,
    r#"#app/inst "2026-02-01T01:00:00+01:00""#,
    false
)]
#[case::map(
    r#"{#inst "2026-02-01T00:00:00Z" 1}"#,
    r#"{#inst "2026-02-01T01:00:00+01:00" 1}"#,
    cfg!(feature = "jiff"),
)]
#[case::set(
    r#"#{#app/id {1 [#uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6"]}}"#,
    r#"#{#app/id {1 (#uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6")}}"#,
    cfg!(feature = "uuid"),
)]
fn test_edn_eq_tagged(#[case] a: &str, #[case] b: &str, #[case] equal: bool) {
    let left = read_string(a).unwrap();
    let right = read_string(b).unwrap();
    let key = EdnKeyRef::from(&right);
    let hasher = BuildHasherDefault::<DefaultHasher>::default();
    assert_eq!(left == right, equal);
    assert_eq!(left.cmp(&right).is_eq(), equal);
    assert_eq!(key.equivalent(&left), equal);
    assert_eq!(hasher.hash_one(&right), hasher.hash_one(&key));
    if equal {
        assert_eq!(hasher.hash_one(&left), hasher.hash_one(&key));
    }

    let mut map = EdnMap::new();
    let mut set = EdnSet::new();
    map.insert(left.clone(), Edn::Int(5));
    set.insert(left.clone());
    assert_eq!(map.get_ref(key), equal.then_some(&Edn::Int(5)));
    assert_eq!(set.contains_ref(EdnKeyRef::from(&right)), equal);
    assert_eq!(
        map.insert(right.clone(), Edn::Int(7)),
        equal.then_some(Edn::Int(5))
    );
    assert_eq!(set.insert(right.clone()), !equal);

    let owned = DynEdn::from(&right);
    assert_eq!(DynEdn::from(&left) == owned, equal);
    assert_eq!(owned.to_string(), b);
    assert_eq!(left.to_string(), a);
}

#[rstest]
#[case::inst(
    "inst",
    "2026-02-01T00:00:00Z",
    "2026-02-01T00:00Z",
    "2026-02-01T01:00:00+01:00",
    cfg!(feature = "jiff"),
)]
#[case::uuid(
    "uuid",
    "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6",
    "F81d4fae7dec11d0a76500a0c91e6bf6",
    "f81d4fae-7dec-11d0-a765-00a0c91e6bf6",
    cfg!(feature = "uuid"),
)]
fn test_edn_cmp_tagged(
    #[case] tag: &str,
    #[case] a: &str,
    #[case] malformed: &str,
    #[case] b: &str,
    #[case] interpreted: bool,
) {
    let [left, middle, right] =
        [a, malformed, b].map(|s| Edn::Tagged(tag.into(), Box::new(Edn::string(s))));
    assert!(left < middle);
    if interpreted {
        assert_eq!(left, right);
        assert!(right < middle);
    } else {
        assert!(middle < right);
    }
    let number = Edn::Tagged(tag.into(), Box::new(Edn::Int(1)));
    assert_ne!(left, number);
    assert!(number < middle);
    assert_eq!(middle, middle.clone().into_owned());
    assert_eq!(number, number.clone().into_owned());
}

#[rstest]
#[case::inst(
    r#"#inst "2025-12-31T23:30:00Z""#,
    r#"#inst "2026-01-01T00:00:00+02:00""#,
    cfg!(feature = "jiff"),
)]
#[case::uuid(
    r#"#uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6""#,
    r#"#uuid "a81d4fae-7dec-11d0-a765-00a0c91e6bf6""#,
    cfg!(feature = "uuid"),
)]
fn test_edn_to_string_with_tagged(#[case] a: &str, #[case] b: &str, #[case] reverse: bool) {
    let (first, second) = if reverse { (b, a) } else { (a, b) };
    let config = FormatConfig {
        line_width: Some(256),
        ..Default::default()
    };
    for expected in [
        format!("{{{first} 1 {second} 2}}"),
        format!("#{{{first} {second}}}"),
        format!("{{:k 3 #app/id [5] 4 {first} 1 {second} 2}}"),
        format!("#{{[5] #app/id 7 {first} {second}}}"),
    ] {
        let value = read_string(&expected).unwrap();
        assert_eq!(value.to_string(), expected);
        assert_eq!(value.to_string_with(&config), expected);
    }
}

#[cfg(feature = "jiff")]
#[rstest]
#[case::utc("2024-06-15T08:30:00+00:00", "2024-06-15T08:30:00Z")]
#[case::offset(
    "2026-02-01T00:00:00.123456789+01:00",
    "2026-01-31T23:00:00.123456789Z"
)]
#[case::leap_second("2016-12-31T23:59:60.250Z", "2016-12-31T23:59:59.25Z")]
#[case::year_zero("0000-01-01T00:00:00Z", "0000-01-01T00:00:00Z")]
#[case::last_year("9999-12-31T00:00:00+23:59", "9999-12-30T00:01:00Z")]
fn test_inst_to_edn(#[case] input: &str, #[case] utc: &str) {
    let timestamp: Timestamp = input.parse().unwrap();
    let value = inst_to_edn(&timestamp).unwrap();
    let printed = value.to_string();
    assert_eq!(printed, format!(r#"#inst "{utc}""#));
    assert_eq!(read_string(&printed).unwrap(), value);
}

#[cfg(feature = "jiff")]
#[rstest]
#[case::earliest(Timestamp::MIN)]
#[case::before_year_zero("0000-01-01T00:59:59.999999999+01:00".parse().unwrap())]
fn test_inst_to_edn_range(#[case] timestamp: Timestamp) {
    assert_eq!(inst_to_edn(&timestamp), None);
}

#[cfg(feature = "uuid")]
#[rstest]
#[case::uuid("f81d4fae-7dec-11d0-a765-00a0c91e6bf6")]
fn test_uuid_to_edn_roundtrip(#[case] text: &str) {
    let id = Uuid::parse_str(text).unwrap();
    let value = uuid_to_edn(&id);
    let printed = value.to_string();
    assert_eq!(printed, format!(r#"#uuid "{text}""#));
    assert_eq!(read_string(&printed).unwrap(), value);
}
