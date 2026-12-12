//! Streaming EDN reader.
//!
//! `EdnStreamDeserializer` exposes byte-level primitives for fused
//! `FromEdn::from_edn_str` overrides. It is a low-level primitive used by
//! the `umol-edn-macros` derive output and by hand-written hot-path
//! parsers; it is not a serde Deserializer.

use std::borrow::Cow;
use std::fmt;
use std::panic::AssertUnwindSafe;
use std::str::{from_utf8, FromStr};

use crate::error::{DeError, EdnError, ParseError};
use crate::parser::{
    is_symbol_char, is_symbol_start, parse_next, skip_ws_and_comments, validate_symbol,
    ParseContext,
};
use crate::reader::default_config;

/// A byte-level reader for EDN input. Consumed collection delimiters count
/// toward the same nesting limit as discarded, skipped and sliced forms.
/// Read tagged forms as whole values with [`Self::read_value_slice`] or
/// [`Self::read_skip_value`].
pub struct EdnStreamDeserializer<'de> {
    input: &'de str,
    pos: usize,
    context: AssertUnwindSafe<ParseContext<'static>>,
    scratch: Vec<u8>,
}

impl<'de> EdnStreamDeserializer<'de> {
    pub fn new(input: &'de str) -> Self {
        Self {
            input,
            pos: 0,
            // The shared default registry contains only stateless built-in readers.
            context: AssertUnwindSafe(ParseContext::new(default_config())),
            scratch: Vec::new(),
        }
    }

    pub fn expect_eof(&mut self) -> Result<(), ParseError> {
        self.skip_ws()?;
        if self.pos < self.input.len() {
            Err(ParseError::TrailingContent { offset: self.pos })
        } else {
            Ok(())
        }
    }

    #[inline]
    fn peek(&self) -> Option<u8> {
        self.input.as_bytes().get(self.pos).copied()
    }

    fn next_byte(&mut self) -> Result<u8, ParseError> {
        match self.input.as_bytes().get(self.pos) {
            Some(&b) => {
                self.pos += 1;
                Ok(b)
            }
            None => Err(ParseError::UnexpectedEof { offset: self.pos }),
        }
    }

    #[inline]
    fn skip_ws(&mut self) -> Result<(), ParseError> {
        while let Some(input) = self.input.get(self.pos..) {
            let rest = skip_ws_and_comments(input);
            self.pos = self.input.len() - rest.len();
            if !rest.starts_with("#_") {
                break;
            }
            let mut discard = *self.context;
            discard.enter_scope(self.pos)?;
            self.pos += 2;
            self.skip_value(discard)?;
        }
        Ok(())
    }

    #[inline]
    fn parse_keyword_name(&mut self) -> Result<Cow<'de, str>, ParseError> {
        debug_assert_eq!(self.input.as_bytes()[self.pos], b':');
        self.pos += 1;

        // :/ and :/foo are not legal keywords per the EDN spec.
        if self.input.as_bytes().get(self.pos) == Some(&b'/') {
            return Err(ParseError::UnexpectedToken {
                offset: self.pos,
                found: '/',
            });
        }
        self.parse_symbol_str().map(Cow::Borrowed)
    }

    #[inline]
    fn parse_symbol_str(&mut self) -> Result<&'de str, ParseError> {
        let start = self.pos;
        let bytes = self.input.as_bytes();
        if self.pos >= bytes.len() {
            return Err(ParseError::UnexpectedEof { offset: start });
        }
        let first = bytes[self.pos] as char;
        if !is_symbol_start(first) {
            return Err(ParseError::UnexpectedToken {
                offset: start,
                found: first,
            });
        }
        self.pos += 1;
        while self.pos < bytes.len() && is_symbol_char(bytes[self.pos] as char) {
            self.pos += 1;
        }
        let s = &self.input[start..self.pos];
        validate_symbol(s, start)?;
        Ok(s)
    }

    fn parse_number_i64(&mut self) -> Result<i64, ParseError> {
        let s = self.scan_number_str()?;
        s.parse::<i64>().map_err(|_| ParseError::InvalidNumber {
            offset: self.pos - s.len(),
        })
    }

    fn scan_number_str(&mut self) -> Result<&'de str, ParseError> {
        let start = self.pos;
        let bytes = self.input.as_bytes();
        // optional sign
        if self.pos < bytes.len() && matches!(bytes[self.pos], b'+' | b'-') {
            self.pos += 1;
        }
        // digits
        if self.pos >= bytes.len() {
            return Err(ParseError::UnexpectedEof { offset: self.pos });
        }
        if !bytes[self.pos].is_ascii_digit() {
            return Err(ParseError::InvalidNumber { offset: start });
        }
        let digit_start = self.pos;
        while self.pos < bytes.len() && bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let digit_len = self.pos - digit_start;
        let has_dot = self.pos < bytes.len() && bytes[self.pos] == b'.';
        if digit_len > 1 && bytes[digit_start] == b'0' && !has_dot {
            return Err(ParseError::InvalidNumber { offset: start });
        }
        // optional .digits
        if has_dot {
            self.pos += 1;
            while self.pos < bytes.len() && bytes[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
        }
        // optional exponent
        if self.pos < bytes.len() && matches!(bytes[self.pos], b'e' | b'E') {
            self.pos += 1;
            if self.pos < bytes.len() && matches!(bytes[self.pos], b'+' | b'-') {
                self.pos += 1;
            }
            while self.pos < bytes.len() && bytes[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
        }
        // bignum suffix — reject without feature, leave for caller with feature
        if self.pos < bytes.len() && matches!(bytes[self.pos], b'N' | b'M') {
            #[cfg(not(feature = "bignum"))]
            return Err(ParseError::UnsupportedFeature {
                offset: start,
                feature: "bignum",
            });
        }
        Ok(&self.input[start..self.pos])
    }

    fn parse_string(&mut self) -> Result<Cow<'de, str>, ParseError> {
        match self.peek() {
            Some(b'"') => self.pos += 1,
            other => return Err(unexpected_or_eof(self.pos, other)),
        }
        let start = self.pos;
        let bytes = self.input.as_bytes();

        // Fast path: scan for closing quote with no escapes.
        if let Some(end) = memchr::memchr2(b'"', b'\\', &bytes[self.pos..]) {
            if bytes[self.pos + end] == b'"' {
                let s = &self.input[self.pos..self.pos + end];
                self.pos += end + 1;
                return Ok(Cow::Borrowed(s));
            }
        }

        // Slow path: has escapes.
        self.scratch.clear();
        // Copy bytes before the first backslash.
        if let Some(bs) = memchr::memchr(b'\\', &bytes[self.pos..]) {
            self.scratch
                .extend_from_slice(&bytes[self.pos..self.pos + bs]);
            self.pos += bs;
        }
        loop {
            if self.pos >= bytes.len() {
                return Err(ParseError::UnexpectedEof { offset: self.pos });
            }
            match bytes[self.pos] {
                b'"' => {
                    self.pos += 1;
                    let s = from_utf8(&self.scratch)
                        .map_err(|_| ParseError::InvalidUtf8 { offset: start })?;
                    return Ok(Cow::Owned(s.to_string()));
                }
                b'\\' => {
                    let esc_offset = self.pos;
                    self.pos += 1;
                    let esc = self.next_byte()?;
                    match esc {
                        b't' => self.scratch.push(b'\t'),
                        b'r' => self.scratch.push(b'\r'),
                        b'n' => self.scratch.push(b'\n'),
                        b'\\' => self.scratch.push(b'\\'),
                        b'"' => self.scratch.push(b'"'),
                        b'u' => {
                            if self.pos + 4 > bytes.len() {
                                return Err(ParseError::InvalidEscape { offset: esc_offset });
                            }
                            let hex = from_utf8(&bytes[self.pos..self.pos + 4])
                                .map_err(|_| ParseError::InvalidEscape { offset: esc_offset })?;
                            let cp = u32::from_str_radix(hex, 16)
                                .map_err(|_| ParseError::InvalidEscape { offset: esc_offset })?;
                            let ch = char::from_u32(cp)
                                .ok_or(ParseError::InvalidEscape { offset: esc_offset })?;
                            self.pos += 4;
                            let mut buf = [0u8; 4];
                            let encoded = ch.encode_utf8(&mut buf);
                            self.scratch.extend_from_slice(encoded.as_bytes());
                        }
                        _ => return Err(ParseError::InvalidEscape { offset: esc_offset }),
                    }
                    // Batch copy until next " or \.
                    if let Some(span) = memchr::memchr2(b'"', b'\\', &bytes[self.pos..]) {
                        self.scratch
                            .extend_from_slice(&bytes[self.pos..self.pos + span]);
                        self.pos += span;
                    } else {
                        self.scratch.extend_from_slice(&bytes[self.pos..]);
                        self.pos = bytes.len();
                    }
                }
                other => {
                    self.scratch.push(other);
                    self.pos += 1;
                }
            }
        }
    }

    fn skip_value(&mut self, context: ParseContext<'_>) -> Result<(), ParseError> {
        if !self.input.is_char_boundary(self.pos) {
            return Err(ParseError::InvalidUtf8 { offset: self.pos });
        }
        parse_next(self.input, &mut self.pos, context)?.ok_or(ParseError::UnexpectedEof {
            offset: self.input.len(),
        })?;
        Ok(())
    }
}

impl<'de> EdnStreamDeserializer<'de> {
    /// Current byte offset into the input.
    #[inline]
    pub fn position(&self) -> usize {
        self.pos
    }

    /// Skip whitespace and return the next byte without consuming.
    #[inline]
    pub fn peek_byte(&mut self) -> Result<Option<u8>, ParseError> {
        self.skip_ws()?;
        Ok(self.peek())
    }

    /// Skip whitespace and consume `expected`. Errors if it does not match.
    #[inline]
    pub fn consume_byte(&mut self, expected: u8) -> Result<(), ParseError> {
        if self.try_consume_byte(expected)? {
            Ok(())
        } else {
            Err(unexpected_or_eof(self.pos, self.peek()))
        }
    }

    /// Skip whitespace; consume `expected` if present, returning whether it matched.
    #[inline]
    pub fn try_consume_byte(&mut self, expected: u8) -> Result<bool, ParseError> {
        self.skip_ws()?;
        if self.peek() != Some(expected) {
            return Ok(false);
        }
        match expected {
            b'#' if self.input.as_bytes().get(self.pos + 1) == Some(&b'{') => {
                // Check the set at '#'. The following '{' commits the level.
                let mut set = *self.context;
                set.enter_scope(self.pos)?;
            }
            b'(' | b'[' | b'{' => self.context.enter_scope(self.pos)?,
            b')' | b']' | b'}' => self.context.leave_scope(),
            _ => {}
        }
        self.pos += 1;
        Ok(true)
    }

    /// Read a keyword (`:foo`) at the current position; returns its name without `:`.
    pub fn read_keyword_name(&mut self) -> Result<Cow<'de, str>, ParseError> {
        self.skip_ws()?;
        if self.peek() != Some(b':') {
            return Err(unexpected_or_eof(self.pos, self.peek()));
        }
        self.parse_keyword_name()
    }

    /// Read a string literal at the current position.
    pub fn read_string(&mut self) -> Result<Cow<'de, str>, ParseError> {
        self.skip_ws()?;
        self.parse_string()
    }

    /// Read either a string literal or a keyword name (DSL convention for atom names).
    pub fn read_string_or_keyword(&mut self) -> Result<Cow<'de, str>, ParseError> {
        if self.peek_byte()? == Some(b':') {
            self.parse_keyword_name()
        } else {
            self.parse_string()
        }
    }

    /// Read a signed 64-bit integer.
    pub fn read_i64(&mut self) -> Result<i64, ParseError> {
        self.skip_ws()?;
        self.parse_number_i64()
    }

    /// Skip an arbitrary EDN value at the current position.
    pub fn read_skip_value(&mut self) -> Result<(), ParseError> {
        self.skip_value(*self.context)
    }

    /// Return the source slice spanning one EDN value at the current position.
    /// Whitespace is skipped before measuring; the returned slice contains the
    /// raw EDN form of one value (atom, list, vector, map, set, or tagged).
    pub fn read_value_slice(&mut self) -> Result<&'de str, ParseError> {
        self.skip_ws()?;
        let start = self.pos;
        self.skip_value(*self.context)?;
        Ok(&self.input[start..self.pos])
    }

    /// Read a string token and parse its contents via `FromStr`.
    ///
    /// A `FromStr` failure produces `DeError::Subgrammar` with the byte offset
    /// of the opening quote in the EDN input as the path element `@<offset>`.
    pub fn read_subgrammar<T: FromStr>(&mut self, grammar: &'static str) -> Result<T, EdnError>
    where
        T::Err: fmt::Display,
    {
        self.skip_ws()?;
        let offset = self.position();
        let s = self.parse_string()?;
        s.parse::<T>().map_err(|e| {
            DeError::Subgrammar {
                grammar,
                message: e.to_string(),
                path: vec![format!("@{offset}")],
            }
            .into()
        })
    }

    /// Like [`read_subgrammar`], but requires the string to be the only
    /// value in the input: reads the string token, parses its contents via
    /// `FromStr`, and then requires EOF. Use this to implement
    /// `FromEdn::from_edn_str` on a wrapper type whose EDN form is a single
    /// string literal handed to another grammar.
    ///
    /// [`read_subgrammar`]: Self::read_subgrammar
    pub fn read_subgrammar_all<T: FromStr>(&mut self, grammar: &'static str) -> Result<T, EdnError>
    where
        T::Err: fmt::Display,
    {
        let out = self.read_subgrammar::<T>(grammar)?;
        self.expect_eof()?;
        Ok(out)
    }
}

fn unexpected_or_eof(offset: usize, b: Option<u8>) -> ParseError {
    match b {
        Some(b) => ParseError::UnexpectedToken {
            offset,
            found: b as char,
        },
        None => ParseError::UnexpectedEof { offset },
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;

    #[test]
    fn test_edn_stream_deserializer_position() {
        let mut d = EdnStreamDeserializer::new("abc");
        assert_eq!(d.position(), 0);
        d.consume_byte(b'a').unwrap();
        assert_eq!(d.position(), 1);
    }

    #[rstest]
    #[case::empty("", true)]
    #[case::whitespace_only("  \t\n", true)]
    #[case::comment_only("; comment\n", true)]
    #[case::discard_form("#_ 123", true)]
    #[case::trailing_atom("x", false)]
    #[case::trailing_after_ws("  x", false)]
    fn test_edn_stream_deserializer_expect_eof(#[case] input: &str, #[case] ok: bool) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.expect_eof().is_ok(), ok);
    }

    #[rstest]
    #[case::odd_map(
        "{}#_{O}",
        ParseError::UnexpectedToken {
            offset: 6,
            found: '}'
        }
    )]
    #[case::unterminated_vector("{}#_[1", ParseError::UnexpectedEof { offset: 6 })]
    #[case::invalid_escape("{}#_\"\\q\"", ParseError::InvalidEscape { offset: 5 })]
    fn test_edn_stream_deserializer_expect_eof_error(
        #[case] input: &str,
        #[case] expected: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        d.read_skip_value().unwrap();
        assert_eq!(d.expect_eof(), Err(expected));
    }

    #[rstest]
    #[case::first_byte("abc", Some(b'a'))]
    #[case::skips_spaces("  x", Some(b'x'))]
    #[case::skips_commas(",, y", Some(b'y'))]
    #[case::skips_comment("; comment\nz", Some(b'z'))]
    #[case::empty_none("", None)]
    #[case::ws_only_none("  ", None)]
    fn test_edn_stream_deserializer_peek_byte(#[case] input: &str, #[case] expected: Option<u8>) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.peek_byte().unwrap(), expected);
    }

    #[test]
    fn test_edn_stream_deserializer_consume_byte() {
        let mut d = EdnStreamDeserializer::new("  [1]");
        d.consume_byte(b'[').unwrap();
        assert_eq!(d.position(), 3);
    }

    #[rstest]
    #[case::wrong_byte("x")]
    #[case::eof("")]
    fn test_edn_stream_deserializer_consume_byte_error(#[case] input: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert!(d.consume_byte(b'[').is_err());
    }

    #[rstest]
    #[case::matches("[x", b'[', true, 1)]
    #[case::no_match("x", b'[', false, 0)]
    #[case::skips_ws("  ]", b']', true, 3)]
    fn test_edn_stream_deserializer_try_consume_byte(
        #[case] input: &str,
        #[case] expected: u8,
        #[case] matched: bool,
        #[case] pos: usize,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.try_consume_byte(expected).unwrap(), matched);
        assert_eq!(d.position(), pos);
    }

    #[rstest]
    #[case::simple(":foo", "foo")]
    #[case::with_ws("  :bar", "bar")]
    #[case::namespaced(":ns/name", "ns/name")]
    #[case::digit_suffix(":a01", "a01")]
    #[case::namespaced_digit_suffix(":ns0/name1", "ns0/name1")]
    fn test_edn_stream_deserializer_read_keyword_name(#[case] input: &str, #[case] expected: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_keyword_name().unwrap().as_ref(), expected);
    }

    #[rstest]
    #[case::not_keyword("foo", ParseError::UnexpectedToken { offset: 0, found: 'f' })]
    #[case::leading_slash(":/foo", ParseError::UnexpectedToken { offset: 1, found: '/' })]
    #[case::single_digit(":0", ParseError::UnexpectedToken { offset: 1, found: '0' })]
    #[case::leading_zero(":01", ParseError::UnexpectedToken { offset: 1, found: '0' })]
    #[case::digit_prefix(":9abc", ParseError::UnexpectedToken { offset: 1, found: '9' })]
    #[case::digit_namespace(":1/name", ParseError::UnexpectedToken { offset: 1, found: '1' })]
    #[case::digit_name(":ns/1", ParseError::InvalidSymbol { offset: 1 })]
    #[case::with_ws(" , :01", ParseError::UnexpectedToken { offset: 4, found: '0' })]
    fn test_edn_stream_deserializer_read_keyword_name_error(
        #[case] input: &str,
        #[case] expected: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_keyword_name(), Err(expected));
    }

    #[rstest]
    #[case::simple(r#""hello""#, "hello")]
    #[case::with_ws(r#"  "world""#, "world")]
    #[case::empty(r#""""#, "")]
    fn test_edn_stream_deserializer_read_string(#[case] input: &str, #[case] expected: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_string().unwrap().as_ref(), expected);
    }

    #[rstest]
    #[case::tab(r#""a\tb""#, "a\tb")]
    #[case::newline(r#""a\nb""#, "a\nb")]
    #[case::carriage_return(r#""a\rb""#, "a\rb")]
    #[case::backslash(r#""a\\b""#, "a\\b")]
    #[case::quote(r#""a\"b""#, "a\"b")]
    #[case::unicode(r#""a\u0041b""#, "aAb")]
    fn test_edn_stream_deserializer_read_string_escapes(
        #[case] input: &str,
        #[case] expected: &str,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_string().unwrap().as_ref(), expected);
    }

    #[rstest]
    #[case::not_string("foo", ParseError::UnexpectedToken { offset: 0, found: 'f' })]
    #[case::unterminated(r#""abc"#, ParseError::UnexpectedEof { offset: 4 })]
    #[case::multibyte("  \"é", ParseError::UnexpectedEof { offset: 5 })]
    #[case::bad_escape(r#""a\qb""#, ParseError::InvalidEscape { offset: 2 })]
    #[case::truncated_unicode(r#""a\u00""#, ParseError::InvalidEscape { offset: 2 })]
    #[case::escape_at_eof(r#""abc\"#, ParseError::UnexpectedEof { offset: 5 })]
    fn test_edn_stream_deserializer_read_string_error(
        #[case] input: &str,
        #[case] expected: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_string(), Err(expected));
    }

    #[rstest]
    #[case::string(r#""hello""#, "hello")]
    #[case::numeric_string(r#""01""#, "01")]
    #[case::keyword(":foo", "foo")]
    fn test_edn_stream_deserializer_read_string_or_keyword(
        #[case] input: &str,
        #[case] expected: &str,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_string_or_keyword().unwrap().as_ref(), expected);
    }

    #[rstest]
    #[case::eof("", ParseError::UnexpectedEof { offset: 0 })]
    #[case::number("123", ParseError::UnexpectedToken { offset: 0, found: '1' })]
    #[case::leading_zero(":01", ParseError::UnexpectedToken { offset: 1, found: '0' })]
    #[case::digit_namespace(":1/name", ParseError::UnexpectedToken { offset: 1, found: '1' })]
    fn test_edn_stream_deserializer_read_string_or_keyword_error(
        #[case] input: &str,
        #[case] expected: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_string_or_keyword(), Err(expected));
    }

    #[rstest]
    #[case::zero("0", 0)]
    #[case::positive("123", 123)]
    #[case::negative("-7", -7)]
    #[case::plus_sign("+5", 5)]
    #[case::with_ws("  99", 99)]
    fn test_edn_stream_deserializer_read_i64(#[case] input: &str, #[case] expected: i64) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_i64().unwrap(), expected);
    }

    #[rstest]
    #[case::positive("\u{2002}+")]
    #[case::negative(";c\r-")]
    fn test_edn_stream_deserializer_read_i64_error(#[case] input: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(
            d.read_i64(),
            Err(ParseError::UnexpectedEof {
                offset: input.len()
            })
        );
    }

    #[rstest]
    #[case::number("123")]
    #[case::boolean("true")]
    #[case::string(r#""hello""#)]
    #[case::vector("[1 2 3]")]
    #[case::list("(1 2)")]
    #[case::map("{:a 1}")]
    #[case::set("#{1 2}")]
    #[case::discard("#_ foo bar")]
    #[case::char(r#"\c"#)]
    #[case::keyword(":keyword")]
    fn test_edn_stream_deserializer_read_skip_value(#[case] input: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        d.read_skip_value().unwrap();
    }

    #[test]
    fn test_edn_stream_deserializer_read_skip_value_nested() {
        let mut d = EdnStreamDeserializer::new("[{:a [1 2]} #{3}]");
        d.read_skip_value().unwrap();
        assert!(d.expect_eof().is_ok());
    }

    #[rstest]
    #[case::eof("", ParseError::UnexpectedEof { offset: 0 })]
    #[case::unterminated_vector("[1 2", ParseError::UnexpectedEof { offset: 4 })]
    #[case::unterminated_string(r#""abc"#, ParseError::UnexpectedEof { offset: 4 })]
    #[case::unexpected_close(
        ")",
        ParseError::UnexpectedToken {
            offset: 0,
            found: ')'
        }
    )]
    #[case::unknown_tag(
        "#tag value",
        ParseError::InvalidTag {
            offset: 1,
            tag: "tag".to_string()
        }
    )]
    fn test_edn_stream_deserializer_read_skip_value_error(
        #[case] input: &str,
        #[case] expected: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_skip_value(), Err(expected));
    }

    #[rstest]
    fn test_edn_stream_deserializer_read_skip_value_utf8() {
        let mut d = EdnStreamDeserializer::new("é 1");
        d.consume_byte(0xc3).unwrap();
        assert_eq!(d.peek_byte(), Ok(Some(0xa9)));
        assert_eq!(
            d.read_skip_value(),
            Err(ParseError::InvalidUtf8 { offset: 1 })
        );
        d.consume_byte(0xa9).unwrap();
        assert_eq!(d.read_value_slice(), Ok("1"));
    }

    #[rstest]
    #[case::number("123 rest", "123")]
    #[case::vector("[1 2] rest", "[1 2]")]
    #[case::boolean("  true rest", "true")]
    #[case::string(r#""hi" rest"#, r#""hi""#)]
    fn test_edn_stream_deserializer_read_value_slice(#[case] input: &str, #[case] expected: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_value_slice().unwrap(), expected);
    }

    #[rstest]
    fn test_edn_stream_deserializer_read_subgrammar() {
        let mut d = EdnStreamDeserializer::new(r#""123", "\"""#);
        assert_eq!(d.read_subgrammar::<i64>("quantity"), Ok(123));
        assert_eq!(d.read_subgrammar::<char>("character"), Ok('"'));
        d.expect_eof().unwrap();
    }

    #[rstest]
    #[case::bare(r#""not_a_number""#, "@0")]
    #[case::spaces(r#"   "oops""#, "@3")]
    #[case::unicode("\u{2003},\u{a0}\"nope\"", "@6")]
    #[case::comment(";é\r\n \"oops\"", "@6")]
    #[case::discard(r#"#_ "é" , "oops""#, "@10")]
    #[case::nested_discards(r#"#_ #_ 1 2 "nope""#, "@10")]
    #[case::escaped(r#", "1\"2""#, "@2")]
    fn test_edn_stream_deserializer_read_subgrammar_error(#[case] input: &str, #[case] path: &str) {
        let error = EdnError::De(DeError::Subgrammar {
            grammar: "quantity",
            message: "invalid digit found in string".into(),
            path: vec![path.into()],
        });
        let mut single = EdnStreamDeserializer::new(input);
        let mut all = EdnStreamDeserializer::new(input);
        assert_eq!(
            single.read_subgrammar::<i64>("quantity"),
            Err(error.clone())
        );
        assert_eq!(all.read_subgrammar_all::<i64>("quantity"), Err(error));
    }

    #[rstest]
    fn test_edn_stream_deserializer_read_subgrammar_field() {
        let mut d = EdnStreamDeserializer::new(r#"{:qty "oops"}"#);
        d.consume_byte(b'{').unwrap();
        assert_eq!(d.read_keyword_name().unwrap(), "qty");
        assert_eq!(
            d.read_subgrammar::<i64>("quantity"),
            Err(EdnError::De(DeError::Subgrammar {
                grammar: "quantity",
                message: "invalid digit found in string".into(),
                path: vec!["@6".into()],
            }))
        );
        d.consume_byte(b'}').unwrap();
        d.expect_eof().unwrap();
    }

    #[rstest]
    #[case::not_string(r#" #_ 1 :qty"#, ParseError::UnexpectedToken { offset: 6, found: ':' })]
    #[case::escape(r#"#_ 0 "\q""#, ParseError::InvalidEscape { offset: 6 })]
    #[case::discard_only(r#"#_ "é""#, ParseError::UnexpectedEof { offset: 7 })]
    fn test_edn_stream_deserializer_read_subgrammar_parse_error(
        #[case] input: &str,
        #[case] error: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(
            d.read_subgrammar::<i64>("quantity"),
            Err(EdnError::Parse(error))
        );
    }

    #[rstest]
    #[case::bare(r#""3""#)]
    #[case::discards(r#"#_ 1, "3" #_ 2"#)]
    fn test_edn_stream_deserializer_read_subgrammar_all(#[case] input: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(d.read_subgrammar_all::<i64>("quantity"), Ok(3));
        assert_eq!(d.position(), input.len());
    }

    #[rstest]
    #[case::trailing(r#""5" extra"#, ParseError::TrailingContent { offset: 4 })]
    #[case::discarded_string(r#""5" #_ "é" extra"#, ParseError::TrailingContent { offset: 12 })]
    #[case::dangling_discard(r#""5" #_"#, ParseError::UnexpectedEof { offset: 6 })]
    fn test_edn_stream_deserializer_read_subgrammar_all_error(
        #[case] input: &str,
        #[case] error: ParseError,
    ) {
        let mut d = EdnStreamDeserializer::new(input);
        assert_eq!(
            d.read_subgrammar_all::<i64>("quantity"),
            Err(EdnError::Parse(error))
        );
    }

    #[test]
    fn test_edn_stream_deserializer_skip_comment() {
        let mut d = EdnStreamDeserializer::new("; comment\n123");
        assert_eq!(d.read_i64().unwrap(), 123);
    }

    #[test]
    fn test_edn_stream_deserializer_skip_discard() {
        let mut d = EdnStreamDeserializer::new("#_ [ignored] 7");
        assert_eq!(d.read_i64().unwrap(), 7);
    }

    #[test]
    fn test_edn_stream_deserializer_skip_nested_discard() {
        let mut d = EdnStreamDeserializer::new("#_ #_ a b 9");
        assert_eq!(d.read_i64().unwrap(), 9);
    }

    #[test]
    fn test_edn_stream_deserializer_skip_string_with_escapes() {
        let mut d = EdnStreamDeserializer::new(r#""a\"b\u0041c" 5"#);
        d.read_skip_value().unwrap();
        assert_eq!(d.read_i64().unwrap(), 5);
    }

    #[rstest]
    #[case::decimal("3.14")]
    #[case::exponent("1e2")]
    #[case::letters("abc")]
    #[case::bare_sign("+")]
    #[case::leading_zeros("00123")]
    fn test_edn_stream_deserializer_read_i64_not_i64(#[case] input: &str) {
        let mut d = EdnStreamDeserializer::new(input);
        assert!(d.read_i64().is_err());
    }

    #[test]
    fn test_edn_stream_deserializer_sequential_reads() {
        let mut d = EdnStreamDeserializer::new("{:name \"water\" :charge -1}");
        d.consume_byte(b'{').unwrap();
        assert_eq!(d.read_keyword_name().unwrap().as_ref(), "name");
        assert_eq!(d.read_string().unwrap().as_ref(), "water");
        assert_eq!(d.read_keyword_name().unwrap().as_ref(), "charge");
        assert_eq!(d.read_i64().unwrap(), -1);
        d.consume_byte(b'}').unwrap();
        d.expect_eof().unwrap();
    }
}
