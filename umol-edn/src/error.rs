//! Errors for reading, converting and serializing EDN.

use std::fmt;

use thiserror::Error;

/// A failure to read, convert or serialize an EDN value.
///
/// The requested operation determines the error category. For example,
/// [`read_i64`](crate::EdnStreamDeserializer::read_i64) rejects `true` with
/// [`ParseError::InvalidNumber`]. Converting a parsed `true` to `i64`
/// with [`crate::FromEdn::from_edn`] gives [`DeError::TypeMismatch`].
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum EdnError {
    /// Reading text failed.
    #[error(transparent)]
    Parse(#[from] ParseError),
    /// Converting a value to the target type failed.
    #[error(transparent)]
    De(#[from] DeError),
    /// Serializing through Serde failed.
    #[error(transparent)]
    Ser(#[from] SerError),
}

impl EdnError {
    /// Translate an error from a subslice to its enclosing input.
    ///
    /// Pass the starting byte of the subslice as `by`. The method adds it
    /// to a parse error's offset or to `@<byte>` locations in a
    /// [`DeError::Subgrammar`] path. Other components and errors are unchanged.
    ///
    /// # Panics
    ///
    /// With overflow checks enabled, panics if a shifted offset exceeds `usize::MAX`.
    #[must_use]
    pub fn shift_offset(mut self, by: usize) -> Self {
        match &mut self {
            Self::Parse(
                ParseError::UnexpectedEof { offset }
                | ParseError::UnexpectedToken { offset, .. }
                | ParseError::InvalidNumber { offset }
                | ParseError::InvalidEscape { offset }
                | ParseError::InvalidCharLiteral { offset }
                | ParseError::InvalidSymbol { offset }
                | ParseError::DuplicateKey { offset }
                | ParseError::DuplicateSetMember { offset }
                | ParseError::InvalidTag { offset, .. }
                | ParseError::InvalidInst { offset, .. }
                | ParseError::InvalidUuid { offset, .. }
                | ParseError::TrailingContent { offset }
                | ParseError::UnsupportedFeature { offset, .. }
                | ParseError::RecursionLimit { offset }
                | ParseError::InvalidUtf8 { offset }
                | ParseError::TagReaderFailed { offset, .. },
            ) => *offset += by,
            Self::De(DeError::Subgrammar { path, .. }) => {
                for segment in path {
                    if let Some(offset) = segment
                        .strip_prefix('@')
                        .and_then(|s| s.parse::<usize>().ok())
                    {
                        *segment = format!("@{}", offset + by);
                    }
                }
            }
            Self::De(_) | Self::Ser(_) => {}
        }
        self
    }
}

/// Failure of a requested read, including syntax, nesting, reader policy,
/// feature availability and the token type required by a cursor method.
///
/// Offsets count UTF-8 bytes from zero in the original input. A tag callback
/// supplies its own offset, which the reader passes through unchanged.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ParseError {
    /// The input ended before the requested read was complete.
    #[error("unexpected end of input at byte {offset}")]
    UnexpectedEof {
        /// Byte just past the end of the input.
        offset: usize,
    },
    /// An unexpected character appeared at the cursor.
    #[error("unexpected token '{found}' at byte {offset}")]
    UnexpectedToken {
        /// Position of the unexpected character.
        offset: usize,
        /// Character at that position.
        found: char,
    },
    /// The token cannot be read as the requested number.
    #[error("invalid number at byte {offset}")]
    InvalidNumber {
        /// Start of the token.
        offset: usize,
    },
    /// A string contains an unknown escape.
    #[error("invalid escape sequence at byte {offset}")]
    InvalidEscape {
        /// Position of the backslash.
        offset: usize,
    },
    /// A character literal has an invalid spelling or scalar value.
    #[error("invalid character literal at byte {offset}")]
    InvalidCharLiteral {
        /// Position just after the backslash.
        offset: usize,
    },
    /// A symbol, keyword or tag name has invalid syntax.
    #[error("invalid symbol at byte {offset}")]
    InvalidSymbol {
        /// Start of the name, excluding a leading `:` or `#` prefix.
        offset: usize,
    },
    /// A map key occurred more than once.
    #[error("duplicate map key at byte {offset}")]
    DuplicateKey {
        /// Start of the repeated key.
        offset: usize,
    },
    /// A set member occurred more than once.
    #[error("duplicate set member at byte {offset}")]
    DuplicateSetMember {
        /// Start of the repeated member.
        offset: usize,
    },
    /// The configured reader disallows this tag.
    #[error("invalid tag '{tag}' at byte {offset}")]
    InvalidTag {
        /// Start of the tag name.
        offset: usize,
        /// Name without `#`.
        tag: String,
    },
    /// The `#inst` payload is not an accepted timestamp string.
    #[error("invalid #inst at byte {offset}: {reason}")]
    InvalidInst {
        /// Start of the payload.
        offset: usize,
        /// Reason the timestamp was rejected.
        reason: String,
    },
    /// The `#uuid` payload is not a hyphenated UUID string.
    #[error("invalid #uuid at byte {offset}: {reason}")]
    InvalidUuid {
        /// Start of the payload.
        offset: usize,
        /// Reason the UUID was rejected.
        reason: String,
    },
    /// Input remains after a complete value.
    #[error("trailing content at byte {offset}")]
    TrailingContent {
        /// First remaining byte after separators, comments and discards.
        offset: usize,
    },
    /// Reading this form requires a disabled Cargo feature.
    #[error("unsupported feature '{feature}' at byte {offset}")]
    UnsupportedFeature {
        /// Start of the number or tag name.
        offset: usize,
        /// Feature required to read the value.
        feature: &'static str,
    },
    /// Opening another form would exceed the nesting limit.
    #[error("recursion limit exceeded at byte {offset}")]
    RecursionLimit {
        /// First byte of the opening delimiter, tag or discard.
        offset: usize,
    },
    /// A byte operation left the cursor inside a UTF-8 code point.
    #[error("invalid UTF-8 at byte {offset}")]
    InvalidUtf8 {
        /// Cursor position at the failed text read.
        offset: usize,
    },
    /// A registered tag reader reported an error.
    #[error("tag reader '{tag}' failed at byte {offset}: {message}")]
    TagReaderFailed {
        /// Position supplied by the callback.
        offset: usize,
        /// Tag identified by the callback.
        tag: String,
        /// Callback diagnostic.
        message: String,
    },
}

/// Failure to convert a tree or a value at a native cursor into a Rust type.
///
/// For example, reading `256` as `u8` fails with [`Self::OutOfRange`] even
/// when the cursor reads the integer directly. A path contains the location
/// supplied by the conversion. Field, type and range errors display an
/// empty path as `<root>`. Subgrammar errors carry the path separately.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum DeError {
    /// A required field is absent.
    #[error("missing required field '{key}' at {}", fmt_path(path))]
    MissingField {
        /// Expected keyword name without `:`.
        key: String,
        /// Path to the containing record.
        path: Vec<String>,
    },
    /// The record does not accept this key.
    #[error("unknown field '{key}' at {}", fmt_path(path))]
    UnknownField {
        /// Keyword name or description of the unrecognized key.
        key: String,
        /// Path to the containing record.
        path: Vec<String>,
    },
    /// The EDN value has the wrong type for this conversion.
    #[error("type mismatch at {}: expected {expected}, got {got}", fmt_path(path))]
    TypeMismatch {
        /// Expected input type.
        expected: &'static str,
        /// Type encountered by the reader.
        got: &'static str,
        /// Path to the value.
        path: Vec<String>,
    },
    /// The destination cannot represent the value.
    #[error("value '{value}' out of range for {target} at {}", fmt_path(path))]
    OutOfRange {
        /// Source value as text.
        value: String,
        /// Requested Rust type.
        target: &'static str,
        /// Path to the value.
        path: Vec<String>,
    },
    /// The requested conversion is unsupported.
    #[error("unsupported: {0}")]
    Unsupported(&'static str),
    /// A domain-specific subgrammar embedded in a string or tagged literal
    /// failed to parse or validate.
    #[error("{grammar}: {message}")]
    Subgrammar {
        /// Name of the embedded grammar.
        grammar: &'static str,
        /// Diagnostic from the embedded reader.
        message: String,
        /// Location, which can include an `@<byte>` source offset.
        path: Vec<String>,
    },
    /// A diagnostic supplied by the conversion implementation.
    #[error("{0}")]
    Custom(String),
}

impl DeError {
    /// Capture a grammar name and its displayed error with an empty path.
    pub fn subgrammar(grammar: &'static str, err: impl fmt::Display) -> Self {
        Self::Subgrammar {
            grammar,
            message: err.to_string(),
            path: Vec::new(),
        }
    }
}

/// Failure to serialize a Rust value through Serde. Native [`crate::ToEdn`]
/// returns its tree directly.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SerError {
    /// A nonfinite float cannot be written as EDN.
    #[error("EDN cannot represent {0}")]
    UnsupportedFloat(&'static str),
    /// The requested serialization is unsupported.
    #[error("unsupported: {0}")]
    Unsupported(&'static str),
    /// The requested EDN representation cannot hold the value.
    #[error("value '{value}' out of range for {target}")]
    OutOfRange {
        /// Source value as text.
        value: String,
        /// Target representation, such as `i64`.
        target: &'static str,
    },
    /// A diagnostic supplied by the serialization implementation.
    #[error("{0}")]
    Custom(String),
}

/// Format a `path` slice as a dotted EDN access path for error messages.
/// Empty path renders as `<root>`.
fn fmt_path(path: &[String]) -> String {
    if path.is_empty() {
        "<root>".to_string()
    } else {
        path.join("")
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::{DeError, EdnError, ParseError, SerError};

    #[rstest]
    #[case::eof(
        EdnError::Parse(ParseError::UnexpectedEof { offset: 0 }),
        EdnError::Parse(ParseError::UnexpectedEof { offset: 6 }),
    )]
    #[case::token(
        EdnError::Parse(ParseError::UnexpectedToken { offset: 2, found: 'λ' }),
        EdnError::Parse(ParseError::UnexpectedToken { offset: 8, found: 'λ' }),
    )]
    #[case::escape(
        EdnError::Parse(ParseError::InvalidEscape { offset: 1 }),
        EdnError::Parse(ParseError::InvalidEscape { offset: 7 }),
    )]
    #[case::duplicate_key(
        EdnError::Parse(ParseError::DuplicateKey { offset: 6 }),
        EdnError::Parse(ParseError::DuplicateKey { offset: 12 }),
    )]
    #[case::duplicate_member(
        EdnError::Parse(ParseError::DuplicateSetMember { offset: 5 }),
        EdnError::Parse(ParseError::DuplicateSetMember { offset: 11 }),
    )]
    #[case::subgrammar(
        EdnError::De(DeError::Subgrammar {
            grammar: "quantity", message: "invalid".into(),
            path: vec![":qty".into(), "@3".into(), "@name".into()],
        }),
        EdnError::De(DeError::Subgrammar {
            grammar: "quantity", message: "invalid".into(),
            path: vec![":qty".into(), "@9".into(), "@name".into()],
        }),
    )]
    fn test_edn_error_shift_offset(#[case] error: EdnError, #[case] expected: EdnError) {
        let prefix = "[:λ, ";
        assert_eq!(error.clone().shift_offset(prefix.len()), expected);
        assert_eq!(error.shift_offset(2).shift_offset(4), expected);
    }

    #[rstest]
    #[case::no_position(EdnError::De(DeError::subgrammar("quantity", "invalid")))]
    #[case::field(EdnError::De(DeError::MissingField { key: "n".into(), path: vec!["@3".into()] }))]
    #[case::serialization(EdnError::Ser(SerError::Unsupported("value")))]
    fn test_edn_error_shift_offset_identity(#[case] error: EdnError) {
        assert_eq!(error.clone().shift_offset(6), error);
    }
}
