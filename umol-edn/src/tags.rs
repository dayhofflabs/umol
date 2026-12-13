//! Built-in tag validation and conversion for `#inst` and `#uuid`.

#[cfg(any(feature = "jiff", feature = "uuid"))]
use std::borrow::Cow;

#[cfg(feature = "jiff")]
use jiff::Timestamp;
#[cfg(feature = "uuid")]
use uuid::{fmt::Hyphenated, Uuid};

use crate::edn::Edn;
#[cfg(feature = "jiff")]
use crate::error::ParseError;

#[derive(PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum TagKey<T> {
    #[cfg(feature = "jiff")]
    Inst(Timestamp),
    #[cfg(feature = "uuid")]
    Uuid(Uuid),
    Other(T),
}

impl<T> TagKey<T> {
    pub(crate) fn new<'a>(
        tag: &str,
        payload: &'a Edn<'a>,
        other: impl FnOnce(&'a Edn<'a>) -> T,
    ) -> Self {
        let key = match (tag, payload) {
            #[cfg(feature = "jiff")]
            ("inst", Edn::Str(text)) if is_inst_format(text) => text.parse().ok().map(Self::Inst),
            #[cfg(feature = "uuid")]
            ("uuid", Edn::Str(text)) if text.len() == Hyphenated::LENGTH => {
                Uuid::parse_str(text).ok().map(Self::Uuid)
            }
            _ => None,
        };
        key.unwrap_or_else(|| Self::Other(other(payload)))
    }
}

#[cfg(feature = "jiff")]
fn is_inst_format(text: &str) -> bool {
    // Jiff also accepts compact fields, optional seconds, wider offsets and annotations.
    let local = match text.as_bytes() {
        [local @ .., b'Z' | b'z'] => local,
        [local @ .., b'+' | b'-', b'0' | b'1', _, b':', _, _]
        | [local @ .., b'+' | b'-', b'2', b'0'..=b'3', b':', _, _] => local,
        _ => return false,
    };
    local.len() >= 19
        && local[4] == b'-'
        && local[7] == b'-'
        && matches!(local[10], b'T' | b't')
        && local[13] == b':'
        && local[16] == b':'
        && (local.len() == 19 || local[19] == b'.')
}

#[cfg(feature = "jiff")]
pub(crate) fn parse_inst(text: &str, offset: usize) -> Result<Timestamp, ParseError> {
    if !is_inst_format(text) {
        return Err(ParseError::InvalidInst {
            offset,
            reason: format!("\"{text}\": expected an RFC 3339 timestamp"),
        });
    }
    text.parse().map_err(|e| ParseError::InvalidInst {
        offset,
        reason: format!("\"{text}\": {e}"),
    })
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

/// Build an `Edn::Tagged("uuid", ...)` from a uuid::Uuid.
#[cfg(feature = "uuid")]
pub fn uuid_to_edn(id: &Uuid) -> Edn<'static> {
    Edn::Tagged(
        Cow::Borrowed("uuid"),
        Box::new(Edn::Str(Cow::Owned(id.to_string()))),
    )
}
