//! Built-in tag readers and conversion functions for `#inst` and `#uuid`.

#[cfg(any(feature = "jiff", feature = "uuid"))]
use std::borrow::Cow;

#[cfg(feature = "jiff")]
use jiff::Timestamp;
#[cfg(feature = "uuid")]
use uuid::Uuid;

#[cfg(any(feature = "jiff", feature = "uuid"))]
use crate::edn::Edn;
#[cfg(any(feature = "jiff", feature = "uuid"))]
use crate::error::ParseError;

#[cfg(feature = "jiff")]
fn parse_inst(text: &str) -> Result<Timestamp, ParseError> {
    let invalid_format = || ParseError::InvalidInst {
        reason: format!("\"{text}\": expected an RFC 3339 timestamp"),
    };
    // Jiff also accepts compact fields, optional seconds, wider offsets and annotations.
    let local = match text.as_bytes() {
        [local @ .., b'Z' | b'z'] => local,
        [local @ .., b'+' | b'-', b'0' | b'1', _, b':', _, _]
        | [local @ .., b'+' | b'-', b'2', b'0'..=b'3', b':', _, _] => local,
        _ => return Err(invalid_format()),
    };
    if local.len() < 19
        || local[4] != b'-'
        || local[7] != b'-'
        || !matches!(local[10], b'T' | b't')
        || local[13] != b':'
        || local[16] != b':'
        || (local.len() > 19 && local[19] != b'.')
    {
        return Err(invalid_format());
    }
    text.parse().map_err(|e| ParseError::InvalidInst {
        reason: format!("\"{text}\": {e}"),
    })
}

/// Check the instant and preserve its original spelling.
#[cfg(feature = "jiff")]
pub(crate) fn read_inst(val: Edn) -> Result<Edn, ParseError> {
    let Edn::Str(text) = &val else {
        return Err(ParseError::InvalidInst {
            reason: "expected string after #inst".into(),
        });
    };
    parse_inst(text)?;
    Ok(Edn::Tagged(Cow::Borrowed("inst"), Box::new(val)))
}

/// Build an owned `#inst` value in UTC from a Jiff timestamp.
///
/// Returns `None` if the UTC year falls outside the four-digit range
/// `0000` through `9999` required by RFC 3339.
///
/// # Semantic properties
///
/// Parsing the returned string payload as a [`Timestamp`] recovers the
/// original instant with nanosecond precision.
///
/// # Examples
///
/// ```
/// use jiff::Timestamp;
/// use umol_edn::inst_to_edn;
///
/// let time: Timestamp = "1985-04-12T18:20:50.52-05:00".parse().unwrap();
/// let value = inst_to_edn(&time).unwrap();
/// assert_eq!(value.to_string(), r#"#inst "1985-04-12T23:20:50.52Z""#);
/// ```
#[cfg(feature = "jiff")]
pub fn inst_to_edn(timestamp: &Timestamp) -> Option<Edn<'static>> {
    let text = timestamp.to_string();
    if text.starts_with('-') {
        return None;
    }
    Some(Edn::Tagged(
        Cow::Borrowed("inst"),
        Box::new(Edn::Str(Cow::Owned(text))),
    ))
}

/// Parse-time reader: validates the string after `#uuid` is a valid UUID.
#[cfg(feature = "uuid")]
pub(crate) fn read_uuid(val: Edn) -> Result<Edn, ParseError> {
    match &val {
        Edn::Str(s) => {
            Uuid::parse_str(s).map_err(|e| ParseError::InvalidUuid {
                reason: format!("\"{s}\": {e}"),
            })?;
            Ok(Edn::Tagged(Cow::Borrowed("uuid"), Box::new(val)))
        }
        _ => Err(ParseError::InvalidUuid {
            reason: "expected string after #uuid".into(),
        }),
    }
}

/// Build an `Edn::Tagged("uuid", ...)` from a uuid::Uuid.
#[cfg(feature = "uuid")]
pub fn uuid_to_edn(id: &uuid::Uuid) -> Edn<'static> {
    Edn::Tagged(
        Cow::Borrowed("uuid"),
        Box::new(Edn::Str(Cow::Owned(id.to_string()))),
    )
}
