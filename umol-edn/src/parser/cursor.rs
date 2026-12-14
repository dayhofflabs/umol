//! Direct EDN reads for native conversions.

use std::borrow::Cow;
use std::fmt;
use std::panic::AssertUnwindSafe;
use std::str::FromStr;

use super::{
    default_config, is_token_boundary, parse_float, scan_char, scan_identifier, scan_number,
    scan_string, skip_form, skip_ignored, EdnStreamDeserializer, IdentifierKind, ParseContext,
};
use crate::error::{DeError, EdnError, ParseError};

impl<'de> EdnStreamDeserializer<'de> {
    pub fn new(input: &'de str) -> Self {
        Self {
            input,
            pos: 0,
            // The shared default registry contains no user callbacks.
            context: AssertUnwindSafe(ParseContext::new(default_config())),
        }
    }

    pub fn expect_eof(&mut self) -> Result<(), ParseError> {
        self.skip_ws_and_discards()?;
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

    #[inline]
    fn skip_ws_and_discards(&mut self) -> Result<(), ParseError> {
        if let Some(input) = self.input.get(self.pos..) {
            self.pos += skip_ignored(input, self.pos, *self.context)?;
        }
        Ok(())
    }

    #[inline]
    fn parse_keyword_name(&mut self) -> Result<&'de str, ParseError> {
        debug_assert_eq!(self.input.as_bytes()[self.pos], b':');
        let offset = self.pos + 1;
        let name = scan_identifier(&self.input[offset..], offset, IdentifierKind::Keyword)?;
        self.pos = offset + name.len();
        Ok(name)
    }

    fn parse_string(&mut self) -> Result<Cow<'de, str>, ParseError> {
        let (value, len) = scan_string(&self.input[self.pos..], self.pos)?;
        self.pos += len;
        Ok(value)
    }

    pub(crate) fn try_consume_nil(&mut self) -> Result<bool, ParseError> {
        if self.peek_byte()? == Some(b'n')
            && self.input[self.pos..]
                .strip_prefix("nil")
                .is_some_and(is_token_boundary)
        {
            self.pos += 3;
            return Ok(true);
        }
        Ok(false)
    }

    pub(crate) fn read_symbol(&mut self) -> Result<&'de str, ParseError> {
        self.skip_ws_and_discards()?;
        let rest = self
            .input
            .get(self.pos..)
            .ok_or(ParseError::InvalidUtf8 { offset: self.pos })?;
        let name = scan_identifier(rest, self.pos, IdentifierKind::Symbol)?;
        self.pos += name.len();
        Ok(name)
    }

    pub(crate) fn read_char(&mut self) -> Result<char, ParseError> {
        if self.peek_byte()? != Some(b'\\') {
            return Err(unexpected_or_eof(self.input, self.pos));
        }
        let (value, len) = scan_char(&self.input[self.pos..], self.pos)?;
        self.pos += len;
        Ok(value)
    }

    pub(crate) fn read_f64(&mut self) -> Result<f64, ParseError> {
        self.skip_ws_and_discards()?;
        let offset = self.pos;
        let rest = self
            .input
            .get(offset..)
            .ok_or(ParseError::InvalidUtf8 { offset })?;
        let token = scan_number(rest, offset)?;
        if memchr::memchr3(b'.', b'e', b'E', token.as_bytes()).is_none() {
            return Err(ParseError::InvalidNumber { offset });
        }
        let value = parse_float(token, offset)?;
        self.pos += token.len();
        Ok(value)
    }

    /// Current byte offset into the input.
    #[inline]
    pub fn position(&self) -> usize {
        self.pos
    }

    /// Advance past whitespace, comments and discards, leaving the next byte unread.
    /// At the end of the input, return `None`.
    ///
    /// # Errors
    ///
    /// Returns a parse error if a discard is unreadable or exceeds the nesting limit.
    #[inline]
    pub fn peek_byte(&mut self) -> Result<Option<u8>, ParseError> {
        self.skip_ws_and_discards()?;
        Ok(self.peek())
    }

    /// Advance past whitespace, comments and discards, then consume `expected`.
    ///
    /// # Errors
    ///
    /// Returns an error if [`Self::try_consume_byte`] fails or the byte is absent.
    #[inline]
    pub fn consume_byte(&mut self, expected: u8) -> Result<(), ParseError> {
        if self.try_consume_byte(expected)? {
            Ok(())
        } else {
            Err(unexpected_or_eof(self.input, self.pos))
        }
    }

    /// Consume `expected` if present and return whether it matched.
    ///
    /// Even on a mismatch the cursor advances past whitespace, comments and discards.
    /// The cursor counts nesting levels. The caller pairs opening and closing delimiters.
    ///
    /// # Errors
    ///
    /// Returns a parse error for an unreadable discard or excessive nesting.
    #[inline]
    pub fn try_consume_byte(&mut self, expected: u8) -> Result<bool, ParseError> {
        self.skip_ws_and_discards()?;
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

    /// Borrow the full keyword name, including any namespace, without `:`.
    ///
    /// # Errors
    ///
    /// Returns a parse error for a missing or malformed keyword or invalid discard.
    #[inline]
    pub fn read_keyword_name(&mut self) -> Result<&'de str, ParseError> {
        if self.peek() != Some(b':') && self.peek_byte()? != Some(b':') {
            return Err(unexpected_or_eof(self.input, self.pos));
        }
        self.parse_keyword_name()
    }

    /// Read a string literal at the current position.
    #[inline]
    pub fn read_string(&mut self) -> Result<Cow<'de, str>, ParseError> {
        if self.peek_byte()? != Some(b'"') {
            return Err(unexpected_or_eof(self.input, self.pos));
        }
        self.parse_string()
    }

    /// Read either a string literal or a keyword name (DSL convention for atom names).
    pub fn read_string_or_keyword(&mut self) -> Result<Cow<'de, str>, ParseError> {
        match self.peek_byte()? {
            Some(b':') => self.parse_keyword_name().map(Cow::Borrowed),
            Some(b'"') => self.parse_string(),
            _ => Err(unexpected_or_eof(self.input, self.pos)),
        }
    }

    /// Read an unsuffixed integer in the signed 64-bit range.
    #[inline]
    pub fn read_i64(&mut self) -> Result<i64, ParseError> {
        self.skip_ws_and_discards()?;
        let offset = self.pos;
        let rest = self
            .input
            .get(offset..)
            .ok_or(ParseError::InvalidUtf8 { offset })?;
        let token = scan_number(rest, offset)?;
        let value = token
            .parse()
            .map_err(|_| ParseError::InvalidNumber { offset })?;
        self.pos += token.len();
        Ok(value)
    }

    /// Skip one readable form without constructing a value. Checks syntax
    /// and nesting, but skips conversions, tag resolution and duplicate checks.
    pub fn read_skip_value(&mut self) -> Result<(), ParseError> {
        self.read_value_slice().map(|_| ())
    }

    /// Borrow the source of one readable form after leading separators,
    /// comments and discards. Applies the same checks as [`Self::read_skip_value`].
    pub fn read_value_slice(&mut self) -> Result<&'de str, ParseError> {
        self.skip_ws_and_discards()?;
        let start = self.pos;
        let input = self
            .input
            .get(start..)
            .ok_or(ParseError::InvalidUtf8 { offset: start })?;
        self.pos += skip_form(input, start, *self.context)?;
        Ok(&self.input[start..self.pos])
    }

    /// Read one EDN string and parse its contents via `FromStr`.
    ///
    /// A valid non-string is consumed and gives [`DeError::TypeMismatch`].
    /// A `FromStr` failure produces `DeError::Subgrammar` with the byte offset
    /// of the opening quote in the EDN input as the path element `@<offset>`.
    pub fn read_subgrammar<T: FromStr>(&mut self, grammar: &'static str) -> Result<T, EdnError>
    where
        T::Err: fmt::Display,
    {
        if self.peek() != Some(b'"') && self.peek_byte()? != Some(b'"') {
            return Err(DeError::TypeMismatch {
                expected: "string",
                got: self.read_value()?.kind(),
                path: Vec::new(),
            }
            .into());
        }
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

    /// Parse one EDN string with [`Self::read_subgrammar`] and check for EOF.
    ///
    /// # Errors
    ///
    /// Returns the first reading or conversion error. After successful
    /// conversion, trailing forms and malformed discards are errors.
    pub fn read_subgrammar_all<T: FromStr>(&mut self, grammar: &'static str) -> Result<T, EdnError>
    where
        T::Err: fmt::Display,
    {
        let value = self.read_subgrammar(grammar)?;
        self.expect_eof()?;
        Ok(value)
    }
}

fn unexpected_or_eof(input: &str, offset: usize) -> ParseError {
    let Some(rest) = input.get(offset..) else {
        return ParseError::InvalidUtf8 { offset };
    };
    match rest.chars().next() {
        Some(found) => ParseError::UnexpectedToken { offset, found },
        None => ParseError::UnexpectedEof { offset },
    }
}

#[cfg(test)]
mod tests;
