//! Shared EDN grammar, form boundaries and reader state.

use std::borrow::Cow;
use std::panic::AssertUnwindSafe;
use std::sync::OnceLock;

use memchr::memchr2;
use unicode_properties::{GeneralCategory, UnicodeGeneralCategory};

use crate::config::ParseConfig;
use crate::error::ParseError;

mod cursor;
pub mod tree;

/// A cursor over UTF-8 input for native [conversions](crate::FromEdn).
///
/// Reads skip leading whitespace, commas, comments and discards. A malformed
/// discard can therefore fail even a peek. Collections, tags and discards
/// share a limit of 128 open forms, including skipped and sliced forms.
///
/// # Assumes
///
/// When consuming individual bytes, pair delimiters yourself. The cursor
/// counts nesting levels but accepts `[` followed by `)`. Stay on UTF-8
/// boundaries for text reads. Read tagged forms as a whole with
/// [`Self::read_value`], [`Self::read_value_slice`] or [`Self::read_skip_value`].
pub struct EdnStreamDeserializer<'de> {
    input: &'de str,
    pos: usize,
    context: AssertUnwindSafe<ParseContext<'static>>,
}

fn default_config() -> &'static ParseConfig {
    static CONFIG: OnceLock<ParseConfig> = OnceLock::new();
    CONFIG.get_or_init(ParseConfig::default)
}

const MAX_DEPTH: u16 = 128;

#[derive(Clone, Copy)]
struct ParseContext<'c> {
    config: &'c ParseConfig,
    depth: u16,
}

impl<'c> ParseContext<'c> {
    fn new(config: &'c ParseConfig) -> Self {
        Self { config, depth: 0 }
    }

    fn enter_scope(&mut self, offset: usize) -> Result<(), ParseError> {
        if self.depth == MAX_DEPTH {
            return Err(ParseError::RecursionLimit { offset });
        }
        self.depth += 1;
        Ok(())
    }

    fn leave_scope(&mut self) {
        // The byte reader can consume a closing delimiter in isolation.
        self.depth = self.depth.saturating_sub(1);
    }
}

/// Check if an ASCII byte is whitespace.
#[inline(always)]
fn is_ws_byte(b: u8) -> bool {
    matches!(b, b' ' | b'\t'..=b'\r' | b',')
}

pub(crate) fn is_ws(c: char) -> bool {
    c.is_whitespace() || c == ','
}

#[inline]
fn skip_ws_and_comments(input: &str) -> &str {
    let bytes = input.as_bytes();
    let mut pos = 0;
    while let Some(&b) = bytes.get(pos) {
        match b {
            b';' => {
                let comment = &bytes[pos..];
                pos += memchr2(b'\r', b'\n', comment).unwrap_or(comment.len());
            }
            _ if is_ws_byte(b) => pos += 1,
            _ if !b.is_ascii() => {
                let c = input[pos..].chars().next().unwrap();
                if !is_ws(c) {
                    break;
                }
                pos += c.len_utf8();
            }
            _ => break,
        }
    }
    &input[pos..]
}

/// Length of the leading separators, comments and complete discards.
#[inline]
fn skip_ignored(
    input: &str,
    offset: usize,
    context: ParseContext<'_>,
) -> Result<usize, ParseError> {
    let mut pos = 0;
    loop {
        let rest = skip_ws_and_comments(&input[pos..]);
        pos = input.len() - rest.len();
        let Some(operand) = rest.strip_prefix("#_") else {
            return Ok(pos);
        };
        let mut discard = context;
        discard.enter_scope(offset + pos)?;
        pos += 2 + skip_operand(operand, offset + pos + 2, discard)?;
    }
}

fn skip_operand(
    input: &str,
    offset: usize,
    context: ParseContext<'_>,
) -> Result<usize, ParseError> {
    let pos = skip_ignored(input, offset, context)?;
    Ok(pos + skip_form(&input[pos..], offset + pos, context)?)
}

/// Length of one readable form, starting at its first byte.
fn skip_form(
    input: &str,
    offset: usize,
    mut context: ParseContext<'_>,
) -> Result<usize, ParseError> {
    let first = *input
        .as_bytes()
        .first()
        .ok_or(ParseError::UnexpectedEof { offset })?;
    let (mut pos, close) = match first {
        b'(' => (1, b')'),
        b'[' => (1, b']'),
        b'{' => (1, b'}'),
        b'#' if input.starts_with("#{") => (2, b'}'),
        b'#' => {
            context.enter_scope(offset)?;
            let tag = scan_identifier(&input[1..], offset + 1, IdentifierKind::Tag)?;
            let pos = 1 + tag.len();
            return Ok(pos + skip_operand(&input[pos..], offset + pos, context)?);
        }
        b':' => {
            return Ok(1 + scan_identifier(&input[1..], offset + 1, IdentifierKind::Keyword)?.len())
        }
        b'"' => return scan_string_len(input, offset, None),
        b'\\' => return scan_char(input, offset).map(|(_, len)| len),
        b'0'..=b'9' => return Ok(scan_number_token(input, offset)?.len()),
        b'+' | b'-' if input.as_bytes().get(1).is_some_and(u8::is_ascii_digit) => {
            return Ok(scan_number_token(input, offset)?.len())
        }
        _ => return Ok(scan_identifier(input, offset, IdentifierKind::Symbol)?.len()),
    };
    context.enter_scope(offset)?;
    loop {
        pos += skip_ignored(&input[pos..], offset + pos, context)?;
        if input.as_bytes().get(pos) == Some(&close) {
            return Ok(pos + 1);
        }
        pos += skip_form(&input[pos..], offset + pos, context)?;
        if first == b'{' {
            pos += skip_operand(&input[pos..], offset + pos, context)?;
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum IdentifierKind {
    Symbol,
    Keyword,
    Tag,
}

/// Scan a name starting at `offset`, after any `:` or `#` prefix.
#[inline]
fn scan_identifier(input: &str, offset: usize, kind: IdentifierKind) -> Result<&str, ParseError> {
    if input.is_empty() {
        return Err(ParseError::UnexpectedEof { offset });
    }
    if kind == IdentifierKind::Symbol && input.starts_with('/') {
        return if is_token_boundary(&input[1..]) {
            Ok(&input[..1])
        } else {
            Err(ParseError::InvalidSymbol { offset })
        };
    }

    let mut component_start = 0;
    let mut number_allowed = false;
    for (pos, c) in input.char_indices() {
        let initial = pos == component_start;
        let valid = match c {
            'a'..='z' | 'A'..='Z' => true,
            '0'..='9' => number_allowed,
            '.' | '*' | '+' | '!' | '-' | '_' | '?' | '$' | '%' | '&' | '=' | '<' | '>' => {
                pos != 0 || kind != IdentifierKind::Tag
            }
            '#' | ':' => !initial,
            '/' if !initial && component_start == 0 => {
                component_start = pos + 1;
                number_allowed = false;
                continue;
            }
            _ if c.is_ascii() => false,
            _ => match c.general_category() {
                GeneralCategory::UppercaseLetter
                | GeneralCategory::LowercaseLetter
                | GeneralCategory::TitlecaseLetter
                | GeneralCategory::ModifierLetter
                | GeneralCategory::OtherLetter => true,
                GeneralCategory::DecimalNumber
                | GeneralCategory::LetterNumber
                | GeneralCategory::OtherNumber => number_allowed,
                GeneralCategory::NonspacingMark | GeneralCategory::SpacingMark => !initial,
                _ => false,
            },
        };
        if !valid {
            if pos == 0 {
                return Err(ParseError::UnexpectedToken { offset, found: c });
            }
            if !initial && is_token_boundary(&input[pos..]) {
                return Ok(&input[..pos]);
            }
            return Err(ParseError::InvalidSymbol { offset });
        }
        number_allowed = !initial || !matches!(c, '+' | '-' | '.');
    }
    if component_start == input.len() {
        return Err(ParseError::InvalidSymbol { offset });
    }
    Ok(input)
}

pub(crate) fn is_valid_tag(s: &str) -> bool {
    scan_identifier(s, 0, IdentifierKind::Tag).is_ok_and(|tag| tag.len() == s.len())
}

#[inline]
fn is_token_boundary(rest: &str) -> bool {
    match rest.as_bytes().first() {
        None | Some(b'(' | b')' | b'[' | b']' | b'{' | b'}' | b'"' | b'\\' | b';') => true,
        Some(&b) if b.is_ascii() => is_ws_byte(b),
        Some(_) => is_ws(rest.chars().next().unwrap()),
    }
}

/// Borrow one complete number, including its optional suffix.
#[inline]
fn scan_number(input: &str, offset: usize) -> Result<&str, ParseError> {
    let token = scan_number_token(input, offset)?;
    #[cfg(not(feature = "bignum"))]
    if token.ends_with(['N', 'M']) {
        return Err(ParseError::UnsupportedFeature {
            offset,
            feature: "bignum",
        });
    }
    Ok(token)
}

#[inline]
fn scan_number_token(input: &str, offset: usize) -> Result<&str, ParseError> {
    let bytes = input.as_bytes();
    let invalid = || ParseError::InvalidNumber { offset };
    let digits = |mut pos: usize| {
        let start = pos;
        while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
            pos += 1;
        }
        (pos > start).then_some(pos).ok_or_else(invalid)
    };

    let start = usize::from(matches!(bytes.first(), Some(b'+' | b'-')));
    if start == bytes.len() {
        return Err(ParseError::UnexpectedEof {
            offset: offset + start,
        });
    }
    let integer_end = digits(start)?;
    if integer_end - start > 1 && bytes[start] == b'0' {
        return Err(invalid());
    }
    if is_token_boundary(&input[integer_end..]) {
        return Ok(&input[..integer_end]);
    }

    let mut pos = integer_end;
    if bytes.get(pos) == Some(&b'.') {
        pos = digits(pos + 1)?;
    }
    if matches!(bytes.get(pos), Some(b'e' | b'E')) {
        pos += 1;
        if matches!(bytes.get(pos), Some(b'+' | b'-')) {
            pos += 1;
        }
        pos = digits(pos)?;
    }
    if bytes.get(pos) == Some(&b'N') && pos != integer_end {
        return Err(invalid());
    }
    let suffix = matches!(bytes.get(pos), Some(b'N' | b'M'));
    pos += usize::from(suffix);
    if !is_token_boundary(&input[pos..]) {
        return Err(invalid());
    }
    Ok(&input[..pos])
}

fn parse_float(token: &str, offset: usize) -> Result<f64, ParseError> {
    token
        .parse::<f64>()
        .ok()
        .filter(|f| f.is_finite())
        .ok_or(ParseError::InvalidNumber { offset })
}

/// Decode a string from the opening quote identified by dispatch.
/// The byte length includes both quotes.
#[inline]
fn scan_string(input: &str, offset: usize) -> Result<(Cow<'_, str>, usize), ParseError> {
    let mut decoded = String::new();
    let len = scan_string_len(input, offset, Some(&mut decoded))?;
    let value = if decoded.is_empty() {
        Cow::Borrowed(&input[1..len - 1])
    } else {
        Cow::Owned(decoded)
    };
    Ok((value, len))
}

/// Start at the opening quote identified by dispatch, even when skipping the string.
#[inline]
fn scan_string_len(
    input: &str,
    offset: usize,
    mut decoded: Option<&mut String>,
) -> Result<usize, ParseError> {
    debug_assert!(input.starts_with('"'));
    let bytes = input.as_bytes();
    let eof = || ParseError::UnexpectedEof {
        offset: offset + input.len(),
    };
    let next_delimiter = |start: usize| {
        memchr2(b'"', b'\\', &bytes[start..])
            .map(|n| start + n)
            .ok_or_else(eof)
    };
    let first = next_delimiter(1)?;
    if bytes[first] == b'"' {
        return Ok(first + 1);
    }

    let mut backslash = first;
    loop {
        let escaped = match bytes.get(backslash + 1).ok_or_else(eof)? {
            b't' => '\t',
            b'r' => '\r',
            b'n' => '\n',
            b'\\' => '\\',
            b'"' => '"',
            _ => {
                return Err(ParseError::InvalidEscape {
                    offset: offset + backslash,
                })
            }
        };
        let start = backslash + 2;
        let end = next_delimiter(start)?;
        if let Some(decoded) = decoded.as_deref_mut() {
            let span = &input[start..end];
            if backslash == first {
                let prefix = &input[1..first];
                // Estimate capacity up to the next quote, which may itself be escaped.
                let tail = memchr::memchr(b'"', &bytes[end..]).unwrap_or(0);
                decoded.reserve(prefix.len() + 1 + span.len() + tail);
                decoded.push_str(prefix);
            }
            decoded.push(escaped);
            decoded.push_str(span);
        }
        if bytes[end] == b'"' {
            return Ok(end + 1);
        }
        backslash = end;
    }
}

/// Scan a character from the backslash identified by dispatch.
fn scan_char(input: &str, offset: usize) -> Result<(char, usize), ParseError> {
    let s = &input[1..];
    let offset = offset + 1;
    let invalid = || ParseError::InvalidCharLiteral { offset };
    let first = s
        .chars()
        .next()
        .ok_or(ParseError::UnexpectedEof { offset })?;
    if is_ws(first) {
        return Err(invalid());
    }
    if is_token_boundary(&s[first.len_utf8()..]) {
        return Ok((first, 1 + first.len_utf8()));
    }

    let (ch, len) = if first == 'u' {
        let hex = s
            .get(1..5)
            .filter(|s| s.bytes().all(|b| b.is_ascii_hexdigit()))
            .ok_or_else(invalid)?;
        let cp = u32::from_str_radix(hex, 16).map_err(|_| invalid())?;
        (char::from_u32(cp).ok_or_else(invalid)?, 5)
    } else {
        const NAMED: &[(&str, char)] = &[
            ("newline", '\n'),
            ("return", '\r'),
            ("space", ' '),
            ("tab", '\t'),
        ];
        let &(name, ch) = NAMED
            .iter()
            .find(|(name, _)| s.starts_with(name))
            .ok_or_else(invalid)?;
        (ch, name.len())
    };
    if !is_token_boundary(&s[len..]) {
        return Err(invalid());
    }
    Ok((ch, len + 1))
}
