//! Built-in tag payloads in the tree, native stream and serde readers.

use std::borrow::Cow;

#[cfg(feature = "jiff")]
use jiff::Timestamp;
use rstest::rstest;
#[cfg(feature = "serde")]
use umol_edn::serde::{self, EdnTagged};
#[cfg(feature = "jiff")]
use umol_edn::{inst_to_edn, EdnError, ParseError};
use umol_edn::{read_string, Edn, EdnStreamDeserializer};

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
fn test_read_string_inst(#[case] text: &str) {
    let input = format!(r#"#inst "{text}""#);
    let value = read_string(&input).unwrap();
    let Edn::Tagged(tag, payload) = &value else {
        panic!("expected a tagged value for {input}");
    };
    assert_eq!(tag, "inst");
    assert!(matches!(&**payload, Edn::Str(Cow::Borrowed(s)) if *s == text));
    assert_eq!(value.to_string(), input);
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_value_slice(),
        Ok(input.as_str())
    );
    #[cfg(feature = "serde")]
    {
        let tagged = serde::from_str::<EdnTagged<String>>(&input).unwrap();
        assert_eq!(tagged, EdnTagged::new("inst", text.to_owned()));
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
fn test_read_string_inst_format(#[case] text: &str) {
    let input = format!(r#"#inst "{text}""#);
    #[cfg(feature = "jiff")]
    {
        let error = read_string(&input).unwrap_err();
        let EdnError::Parse(parse @ ParseError::InvalidInst { .. }) = &error else {
            panic!("expected InvalidInst for {input}, got {error}");
        };
        assert_eq!(
            EdnStreamDeserializer::new(&input).read_skip_value(),
            Err(parse.clone())
        );
        #[cfg(feature = "serde")]
        assert_eq!(serde::from_str::<EdnTagged<String>>(&input), Err(error));
    }
    #[cfg(not(feature = "jiff"))]
    {
        let value = read_string(&input).unwrap();
        assert_eq!(
            value,
            Edn::Tagged("inst".into(), Box::new(Edn::string(text)))
        );
        assert_eq!(value.to_string(), input);
        assert_eq!(EdnStreamDeserializer::new(&input).read_skip_value(), Ok(()));
        #[cfg(feature = "serde")]
        assert_eq!(
            serde::from_str::<EdnTagged<String>>(&input).unwrap(),
            EdnTagged::new("inst", text.to_owned())
        );
    }
}

#[cfg(feature = "jiff")]
#[rstest]
#[case::number("#inst 123")]
fn test_read_string_inst_payload_error(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(EdnError::Parse(ParseError::InvalidInst {
            reason: "expected string after #inst".into(),
        }))
    );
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
