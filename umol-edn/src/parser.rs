//  Winnow-based EDN parser.

use std::borrow::Cow;

use memchr::memchr2;
use unicode_properties::{GeneralCategory, UnicodeGeneralCategory};
#[cfg(feature = "uuid")]
use uuid::{fmt::Hyphenated, Uuid};
use winnow::error::ErrMode;
use winnow::stream::{Location, Stream};
use winnow::{LocatingSlice, Parser};

use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::config::{DuplicateKeyPolicy, ParseConfig};
#[cfg(feature = "bignum")]
use crate::edn::EdnBigDecimal;
use crate::edn::{Edn, EdnKeyword, EdnSymbol};
use crate::error::{unwrap_err, ParseError};
#[cfg(feature = "jiff")]
use crate::tags::parse_inst;

type Input<'a> = LocatingSlice<&'a str>;
type E = ErrMode<ParseError>;
type PResult<T> = Result<T, E>;

const MAX_DEPTH: u16 = 128;

#[derive(Clone, Copy)]
pub(crate) struct ParseContext<'c> {
    config: &'c ParseConfig,
    depth: u16,
}

impl<'c> ParseContext<'c> {
    pub(crate) fn new(config: &'c ParseConfig) -> Self {
        Self { config, depth: 0 }
    }

    pub(crate) fn enter_scope(&mut self, offset: usize) -> Result<(), ParseError> {
        if self.depth == MAX_DEPTH {
            return Err(ParseError::RecursionLimit { offset });
        }
        self.depth += 1;
        Ok(())
    }

    pub(crate) fn leave_scope(&mut self) {
        // The byte reader can consume a closing delimiter in isolation.
        self.depth = self.depth.saturating_sub(1);
    }
}

/// Get the remaining input as a `&str`.
#[inline(always)]
fn rest<'a>(input: &Input<'a>) -> &'a str {
    input.as_ref()
}

/// Peek at the next byte without consuming.
#[inline(always)]
fn peek_byte(input: &Input) -> Option<u8> {
    input.as_ref().as_bytes().first().copied()
}

/// Check if an ASCII byte is whitespace.
#[inline(always)]
fn is_ws_byte(b: u8) -> bool {
    matches!(b, b' ' | b'\t'..=b'\r' | b',')
}

/// Read one form at a byte position. Only a clean end of input yields None.
pub(crate) fn parse_next<'a>(
    input: &'a str,
    pos: &mut usize,
    context: ParseContext<'_>,
) -> Result<Option<Edn<'a>>, ParseError> {
    let mut located = LocatingSlice::new(input);
    located.next_slice(*pos);
    skip_ws_and_discards(&mut located, context).map_err(|e| unwrap_err(e, input.len()))?;
    let value = if rest(&located).is_empty() {
        None
    } else {
        Some(edn_value_dispatch(&mut located, context).map_err(|e| unwrap_err(e, input.len()))?)
    };
    *pos = located.current_token_start();
    Ok(value)
}

/// Parse a single EDN value, rejecting trailing non-whitespace content.
pub fn parse_value_strict<'a>(input: &'a str, config: &ParseConfig) -> Result<Edn<'a>, ParseError> {
    let context = ParseContext::new(config);
    let mut located = LocatingSlice::new(input);
    let val = edn_value(context)
        .parse_next(&mut located)
        .map_err(|e| unwrap_err(e, input.len()))?;
    skip_ws_and_discards(&mut located, context).map_err(|e| unwrap_err(e, input.len()))?;
    if !rest(&located).is_empty() {
        return Err(ParseError::TrailingContent {
            offset: located.current_token_start(),
        });
    }
    Ok(val)
}

/// Parse all EDN values from the input.
pub fn parse_all<'a>(input: &'a str, config: &ParseConfig) -> Result<Vec<Edn<'a>>, ParseError> {
    let context = ParseContext::new(config);
    let mut pos = 0;
    let mut values = Vec::new();
    while let Some(val) = parse_next(input, &mut pos, context)? {
        values.push(val);
    }
    Ok(values)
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

fn skip_ws_and_discards(input: &mut Input<'_>, context: ParseContext<'_>) -> PResult<()> {
    let len =
        skip_ignored(rest(input), input.current_token_start(), context).map_err(ErrMode::Cut)?;
    input.next_slice(len);
    Ok(())
}

/// Length of the leading separators, comments and complete discards.
#[inline]
pub(crate) fn skip_ignored(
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
pub(crate) fn skip_form(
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

fn edn_value<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        skip_ws_and_discards(input, context)?;
        edn_value_dispatch(input, context)
    }
}

/// Dispatch after skipping whitespace, comments and discards.
#[inline(always)]
fn edn_value_dispatch<'a>(input: &mut Input<'a>, context: ParseContext<'_>) -> PResult<Edn<'a>> {
    let offset = input.current_token_start();
    let b = peek_byte(input).ok_or(ErrMode::Backtrack(ParseError::UnexpectedEof { offset }))?;
    let nested = || -> PResult<_> {
        let mut child = context;
        child.enter_scope(offset).map_err(ErrMode::Cut)?;
        Ok(child)
    };
    match b {
        b'(' => edn_list(nested()?).parse_next(input),
        b'[' => edn_vector(nested()?).parse_next(input),
        b'{' => edn_map(nested()?).parse_next(input),
        b'#' => edn_dispatch(nested()?).parse_next(input),
        b':' => edn_keyword(input),
        b'"' => edn_string(input).map(Edn::Str),
        b'\\' => {
            let (ch, len) = scan_char(rest(input), offset).map_err(ErrMode::Cut)?;
            input.next_slice(len);
            Ok(Edn::Char(ch))
        }
        b'+' | b'-' => edn_number_or_symbol().parse_next(input),
        b'0'..=b'9' => edn_number(input),
        _ => edn_symbol_or_literal(input),
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum IdentifierKind {
    Symbol,
    Keyword,
    Tag,
}

/// Scan a name starting at `offset`, after any `:` or `#` prefix.
#[inline]
pub(crate) fn scan_identifier(
    input: &str,
    offset: usize,
    kind: IdentifierKind,
) -> Result<&str, ParseError> {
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

#[inline]
fn edn_identifier<'a>(input: &mut Input<'a>, kind: IdentifierKind) -> PResult<&'a str> {
    let name =
        scan_identifier(rest(input), input.current_token_start(), kind).map_err(ErrMode::Cut)?;
    Ok(input.next_slice(name.len()))
}

#[inline]
fn edn_symbol_or_literal<'a>(input: &mut Input<'a>) -> PResult<Edn<'a>> {
    let s = edn_identifier(input, IdentifierKind::Symbol)?;
    match s {
        "nil" => Ok(Edn::Nil),
        "true" => Ok(Edn::Bool(true)),
        "false" => Ok(Edn::Bool(false)),
        _ => Ok(Edn::Symbol(EdnSymbol::new(s))),
    }
}

#[inline]
fn edn_keyword<'a>(input: &mut Input<'a>) -> PResult<Edn<'a>> {
    let _ = ':'.parse_next(input)?;
    let s = edn_identifier(input, IdentifierKind::Keyword)?;
    Ok(Edn::Keyword(EdnKeyword::new(s)))
}

#[inline]
pub(crate) fn is_token_boundary(rest: &str) -> bool {
    match rest.as_bytes().first() {
        None | Some(b'(' | b')' | b'[' | b']' | b'{' | b'}' | b'"' | b'\\' | b';') => true,
        Some(&b) if b.is_ascii() => is_ws_byte(b),
        Some(_) => is_ws(rest.chars().next().unwrap()),
    }
}

/// Borrow one complete number, including its optional suffix.
#[inline]
pub(crate) fn scan_number(input: &str, offset: usize) -> Result<&str, ParseError> {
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

#[inline]
fn edn_number<'a>(input: &mut Input<'a>) -> PResult<Edn<'a>> {
    let offset = input.current_token_start();
    let num_str = scan_number(rest(input), offset).map_err(ErrMode::Cut)?;
    input.next_slice(num_str.len());
    let invalid = || ErrMode::Cut(ParseError::InvalidNumber { offset });

    #[cfg(feature = "bignum")]
    {
        if let Some(s) = num_str.strip_suffix('N') {
            return s.parse().map(Edn::BigInt).map_err(|_| invalid());
        }
        if let Some(s) = num_str.strip_suffix('M') {
            let d = s.parse().map_err(|_| invalid())?;
            return Ok(Edn::BigDecimal(EdnBigDecimal::new(d)));
        }
    }

    if memchr::memchr3(b'.', b'e', b'E', num_str.as_bytes()).is_some() {
        parse_float(num_str, offset)
            .map(Edn::Float)
            .map_err(ErrMode::Cut)
    } else {
        match num_str.parse::<i64>() {
            Ok(n) => Ok(Edn::Int(n)),
            #[cfg(feature = "bignum")]
            Err(_) => num_str.parse().map(Edn::BigInt).map_err(|_| invalid()),
            #[cfg(not(feature = "bignum"))]
            Err(_) => Err(invalid()),
        }
    }
}

pub(crate) fn parse_float(token: &str, offset: usize) -> Result<f64, ParseError> {
    token
        .parse::<f64>()
        .ok()
        .filter(|f| f.is_finite())
        .ok_or(ParseError::InvalidNumber { offset })
}

fn edn_number_or_symbol<'a>() -> impl Parser<Input<'a>, Edn<'a>, E> {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let second = input.as_ref().as_bytes().get(1).copied();
        if matches!(second, Some(b'0'..=b'9')) {
            edn_number(input)
        } else {
            edn_symbol_or_literal(input)
        }
    }
}

/// Return the decoded string and the byte length of its spelling, including both quotes.
#[inline]
pub(crate) fn scan_string(input: &str, offset: usize) -> Result<(Cow<'_, str>, usize), ParseError> {
    let mut decoded = String::new();
    let len = scan_string_len(input, offset, Some(&mut decoded))?;
    let value = if decoded.is_empty() {
        Cow::Borrowed(&input[1..len - 1])
    } else {
        Cow::Owned(decoded)
    };
    Ok((value, len))
}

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

fn edn_string<'a>(input: &mut Input<'a>) -> PResult<Cow<'a, str>> {
    let (value, len) =
        scan_string(rest(input), input.current_token_start()).map_err(ErrMode::Cut)?;
    input.next_slice(len);
    Ok(value)
}

/// Scan a character starting at its backslash.
pub(crate) fn scan_char(input: &str, offset: usize) -> Result<(char, usize), ParseError> {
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

fn edn_list<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let _ = '('.parse_next(input)?;
        let mut items = EdnSeq::new();
        loop {
            skip_ws_and_discards(input, context)?;
            match peek_byte(input) {
                None => {
                    return Err(ErrMode::Cut(ParseError::UnexpectedEof {
                        offset: input.current_token_start(),
                    }))
                }
                Some(b')') => {
                    let _ = ')'.parse_next(input)?;
                    return Ok(Edn::List(items));
                }
                _ => items.push(edn_value_dispatch(input, context)?),
            }
        }
    }
}

fn edn_vector<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let _ = '['.parse_next(input)?;
        let mut items = EdnSeq::new();
        loop {
            skip_ws_and_discards(input, context)?;
            match peek_byte(input) {
                None => {
                    return Err(ErrMode::Cut(ParseError::UnexpectedEof {
                        offset: input.current_token_start(),
                    }))
                }
                Some(b']') => {
                    let _ = ']'.parse_next(input)?;
                    return Ok(Edn::Vector(items));
                }
                _ => items.push(edn_value_dispatch(input, context)?),
            }
        }
    }
}

fn edn_map<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let _ = '{'.parse_next(input)?;
        let mut map = EdnMap::new();
        loop {
            skip_ws_and_discards(input, context)?;
            match peek_byte(input) {
                None => {
                    return Err(ErrMode::Cut(ParseError::UnexpectedEof {
                        offset: input.current_token_start(),
                    }))
                }
                Some(b'}') => {
                    let _ = '}'.parse_next(input)?;
                    return Ok(Edn::Map(map));
                }
                _ => {
                    let key_offset = input.current_token_start();
                    let key = edn_value_dispatch(input, context)?;
                    skip_ws_and_discards(input, context)?;
                    let val = edn_value_dispatch(input, context)?;
                    if map.insert(key, val).is_some()
                        && context.config.duplicate_keys == DuplicateKeyPolicy::Error
                    {
                        return Err(ErrMode::Cut(ParseError::DuplicateKey {
                            offset: key_offset,
                        }));
                    }
                }
            }
        }
    }
}

fn edn_set<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let _ = '{'.parse_next(input)?;
        let mut set = EdnSet::new();
        loop {
            skip_ws_and_discards(input, context)?;
            match peek_byte(input) {
                None => {
                    return Err(ErrMode::Cut(ParseError::UnexpectedEof {
                        offset: input.current_token_start(),
                    }))
                }
                Some(b'}') => {
                    let _ = '}'.parse_next(input)?;
                    return Ok(Edn::Set(set));
                }
                _ => {
                    let offset = input.current_token_start();
                    if !set.insert(edn_value_dispatch(input, context)?) {
                        return Err(ErrMode::Cut(ParseError::DuplicateSetMember { offset }));
                    }
                }
            }
        }
    }
}

fn edn_builtin_payload<'a>(input: &mut Input<'a>, tag: &str) -> PResult<Edn<'a>> {
    let offset = input.current_token_start();
    match peek_byte(input) {
        Some(b'"') => {}
        None => return Err(ErrMode::Cut(ParseError::UnexpectedEof { offset })),
        _ => {
            let reason = format!("expected string after #{tag}");
            return Err(ErrMode::Cut(match tag {
                "inst" => ParseError::InvalidInst { offset, reason },
                _ => ParseError::InvalidUuid { offset, reason },
            }));
        }
    }
    let text = edn_string(input)?;
    #[cfg(feature = "jiff")]
    if tag == "inst" {
        parse_inst(&text, offset).map_err(ErrMode::Cut)?;
    }
    #[cfg(feature = "uuid")]
    if tag == "uuid" {
        if text.len() != Hyphenated::LENGTH {
            return Err(ErrMode::Cut(ParseError::InvalidUuid {
                offset,
                reason: format!("\"{text}\": expected a hyphenated UUID"),
            }));
        }
        Uuid::parse_str(&text).map_err(|e| {
            ErrMode::Cut(ParseError::InvalidUuid {
                offset,
                reason: format!("\"{text}\": {e}"),
            })
        })?;
    }
    Ok(Edn::Str(text))
}

fn edn_dispatch<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        let _ = '#'.parse_next(input)?;
        if peek_byte(input) == Some(b'{') {
            return edn_set(context).parse_next(input);
        }
        let offset = input.current_token_start();
        let tag = edn_identifier(input, IdentifierKind::Tag)?;
        let payload = match tag {
            "inst" if !cfg!(feature = "jiff") => {
                return Err(ErrMode::Cut(ParseError::UnsupportedFeature {
                    offset,
                    feature: "jiff",
                }))
            }
            "uuid" if !cfg!(feature = "uuid") => {
                return Err(ErrMode::Cut(ParseError::UnsupportedFeature {
                    offset,
                    feature: "uuid",
                }))
            }
            "inst" | "uuid" => {
                skip_ws_and_discards(input, context)?;
                edn_builtin_payload(input, tag)?
            }
            _ if context.config.allow_unqualified_user_tags || tag.contains('/') => {
                edn_value(context).parse_next(input)?
            }
            _ => {
                return Err(ErrMode::Cut(ParseError::InvalidTag {
                    offset,
                    tag: tag.to_string(),
                }))
            }
        };

        match context.config.tag_readers.get(tag) {
            Some(reader) => reader(payload).map_err(ErrMode::Cut),
            None => Ok(Edn::Tagged(Cow::Borrowed(tag), Box::new(payload))),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use crate::collections::{EdnMap, EdnSet};
    use crate::config::{DuplicateKeyPolicy, ParseConfig};
    use crate::edn::{Edn, EdnKeyword};
    use crate::error::{EdnError, ParseError};
    use crate::reader::{read_all, read_string, read_string_with, Reader};

    #[rstest]
    #[case::nil("nil", Edn::Nil)]
    #[case::true_val("true", Edn::Bool(true))]
    #[case::false_val("false", Edn::Bool(false))]
    fn test_read_string_literals(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[rstest]
    #[case::zero("0", 0)]
    #[case::positive("12", 12)]
    #[case::negative("-1", -1)]
    #[case::plus_sign("+5", 5)]
    #[case::max("9223372036854775807", i64::MAX)]
    #[case::min("-9223372036854775808", i64::MIN)]
    fn test_read_string_int(#[case] input: &str, #[case] expected: i64) {
        assert_eq!(read_string(input).unwrap(), Edn::Int(expected));
    }

    #[rstest]
    #[case::one("1.0", 1.0)]
    #[case::negative("-2.5", -2.5)]
    #[case::exponent("1e10", 1e10)]
    #[case::negative_exponent("1.5e-3", 1.5e-3)]
    #[case::upper_e("1E10", 1e10)]
    fn test_read_string_float(#[case] input: &str, #[case] expected: f64) {
        assert_eq!(read_string(input).unwrap(), Edn::Float(expected));
    }

    #[rstest]
    #[case::nan("##NaN")]
    #[case::inf("##Inf")]
    #[case::neg_inf("##-Inf")]
    #[case::huge_exponent("8E1313")]
    #[case::overflow("1e999")]
    #[case::neg_overflow("-1e999")]
    fn test_read_string_error_special_float(#[case] input: &str) {
        assert!(read_string(input).is_err());
    }

    #[rstest]
    #[case::empty(r#""""#, "")]
    #[case::simple(r#""hello""#, "hello")]
    #[case::with_space(r#""hello world""#, "hello world")]
    #[case::newline(r#""line\nbreak""#, "line\nbreak")]
    #[case::tab(r#""tab\there""#, "tab\there")]
    #[case::quote(r#""quote\"here""#, "quote\"here")]
    #[case::backslash(r#""back\\slash""#, "back\\slash")]
    #[case::carriage_return(r#""cr\rhere""#, "cr\rhere")]
    #[case::accent("\"é\"", "é")]
    #[case::greek("\"α\"", "α")]
    #[case::cjk("\"世界\"", "世界")]
    #[case::mixed_unicode("\"hello é world\"", "hello é world")]
    fn test_read_string_str(#[case] input: &str, #[case] expected: &str) {
        assert_eq!(
            read_string(input).unwrap(),
            Edn::Str(Cow::Owned(expected.to_string()))
        );
    }

    #[rstest]
    #[case::lowercase("\\a", 'a')]
    #[case::uppercase("\\Z", 'Z')]
    #[case::newline("\\newline", '\n')]
    #[case::return_char("\\return", '\r')]
    #[case::space("\\space", ' ')]
    #[case::tab("\\tab", '\t')]
    #[case::unicode_escape("\\u0041", 'A')]
    fn test_read_string_char(#[case] input: &str, #[case] expected: char) {
        assert_eq!(read_string(input).unwrap(), Edn::Char(expected));
    }

    #[rstest]
    #[case::bare(":foo", "foo")]
    #[case::namespaced(":ns/name", "ns/name")]
    #[case::dotted_ns(":a.b/c", "a.b/c")]
    fn test_read_string_keyword(#[case] input: &str, #[case] expected_name: &str) {
        let val = read_string(input).unwrap();
        match &val {
            Edn::Keyword(k) => assert_eq!(k.as_str(), expected_name),
            other => panic!("expected EdnKeyword, got {other:?}"),
        }
    }

    #[test]
    fn test_keyword_namespace() {
        let k = EdnKeyword::new("ns/name");
        assert_eq!(k.namespace(), Some("ns"));
        assert_eq!(k.name(), "name");

        let k2 = EdnKeyword::new("bare");
        assert_eq!(k2.namespace(), None);
        assert_eq!(k2.name(), "bare");
    }

    #[rstest]
    #[case::bare("foo", "foo")]
    #[case::namespaced("ns/name", "ns/name")]
    #[case::dotted_ns("my.ns/sym", "my.ns/sym")]
    fn test_read_string_symbol(#[case] input: &str, #[case] expected_name: &str) {
        let val = read_string(input).unwrap();
        match &val {
            Edn::Symbol(s) => assert_eq!(s.as_str(), expected_name),
            other => panic!("expected EdnSymbol, got {other:?}"),
        }
    }

    #[rstest]
    #[case::empty("()", Edn::List(vec![].into()))]
    #[case::three_ints("(1 2 3)", Edn::List(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()))]
    #[case::mixed("(nil true)", Edn::List(vec![Edn::Nil, Edn::Bool(true)].into()))]
    fn test_read_string_list(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[rstest]
    #[case::empty("[]", Edn::Vector(vec![].into()))]
    #[case::three_ints("[1 2 3]", Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()))]
    fn test_read_string_vector(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[test]
    fn test_read_string_map() {
        let val = read_string("{:a 1 :b 2}").unwrap();
        let mut expected = EdnMap::new();
        expected.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(1));
        expected.insert(Edn::Keyword(EdnKeyword::new("b")), Edn::Int(2));
        assert_eq!(val, Edn::Map(expected));
    }

    #[test]
    fn test_read_string_empty_map() {
        assert_eq!(read_string("{}").unwrap(), Edn::Map(EdnMap::new()));
    }

    #[test]
    fn test_read_string_set() {
        let val = read_string("#{1 2 3}").unwrap();
        let mut expected = EdnSet::new();
        expected.insert(Edn::Int(1));
        expected.insert(Edn::Int(2));
        expected.insert(Edn::Int(3));
        assert_eq!(val, Edn::Set(expected));
    }

    #[test]
    fn test_read_string_empty_set() {
        assert_eq!(read_string("#{}").unwrap(), Edn::Set(EdnSet::new()));
    }

    #[test]
    fn test_read_string_nested() {
        let val = read_string("{:items [1 (2 3)] :flag true}").unwrap();
        let mut expected = EdnMap::new();
        expected.insert(
            Edn::Keyword(EdnKeyword::new("items")),
            Edn::Vector(
                vec![
                    Edn::Int(1),
                    Edn::List(vec![Edn::Int(2), Edn::Int(3)].into()),
                ]
                .into(),
            ),
        );
        expected.insert(Edn::Keyword(EdnKeyword::new("flag")), Edn::Bool(true));
        assert_eq!(val, Edn::Map(expected));
    }

    #[test]
    fn test_read_string_tagged() {
        let val = read_string("#myapp/Person {:name \"Alice\"}").unwrap();
        match val {
            Edn::Tagged(tag, inner) => {
                assert_eq!(tag, "myapp/Person");
                assert!(inner.is_map());
            }
            other => panic!("expected Tagged, got {other:?}"),
        }
    }

    #[rstest]
    #[case::leading("; comment\n12", Edn::Int(12))]
    #[case::trailing("12 ; trailing", Edn::Int(12))]
    fn test_read_string_comment(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[rstest]
    #[case::top_level("#_ foo 12", Edn::Int(12))]
    #[case::in_vector("[1 #_ 2 3]", Edn::Vector(vec![Edn::Int(1), Edn::Int(3)].into()))]
    #[case::in_set("#{1 #_ 1 2}", Edn::Set(EdnSet::from_iter([Edn::Int(1), Edn::Int(2)])))]
    #[case::in_map("{:a 1 #_ :a}", Edn::Map(EdnMap::from_iter([(Edn::keyword("a"), Edn::Int(1))])))]
    #[case::duplicate_map("#_ {:a 1 :a 2} 3", Edn::Int(3))]
    #[case::duplicate_set("#_ #{1 1} 2", Edn::Int(2))]
    fn test_read_string_discard(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[rstest]
    #[case::list("(#_)", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: ')' }))]
    #[case::vector("[#_]", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: ']' }))]
    #[case::map("{#_}", EdnError::Parse(ParseError::UnexpectedToken { offset: 3, found: '}' }))]
    #[case::set("#{#_}", EdnError::Parse(ParseError::UnexpectedToken { offset: 4, found: '}' }))]
    fn test_read_string_discard_error(#[case] input: &str, #[case] expected: EdnError) {
        assert_eq!(read_string(input).unwrap_err(), expected);
    }

    #[rstest]
    #[case::spaces("  12  ", Edn::Int(12))]
    #[case::tab_newline("\t12\n", Edn::Int(12))]
    #[case::commas(",12,", Edn::Int(12))]
    #[case::commas_in_vector("[1,,2,,3]", Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()))]
    fn test_read_string_whitespace(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input).unwrap(), expected);
    }

    #[rstest]
    #[case::empty("", EdnError::Parse(ParseError::UnexpectedEof { offset: 0 }))]
    #[case::whitespace_only("   ", EdnError::Parse(ParseError::UnexpectedEof { offset: 3 }))]
    fn test_read_string_error_empty(#[case] input: &str, #[case] expected: EdnError) {
        assert_eq!(read_string(input).unwrap_err(), expected);
    }

    #[test]
    fn test_read_string_error_trailing() {
        assert_eq!(
            read_string("12 43").unwrap_err(),
            EdnError::Parse(ParseError::TrailingContent { offset: 3 }),
        );
    }

    #[rstest]
    #[case::key("{:a 1 :a 2}", ParseError::DuplicateKey { offset: 6 })]
    #[case::sequence_key("{(1) 2 [1] 3}", ParseError::DuplicateKey { offset: 7 })]
    #[case::member("#{1 1}", ParseError::DuplicateSetMember { offset: 4 })]
    #[case::sequence_member("#{(1) [1]}", ParseError::DuplicateSetMember { offset: 6 })]
    #[case::maps("#{{:a 2 :b 3} {:b 3 :a 2}}", ParseError::DuplicateSetMember { offset: 14 })]
    fn test_read_string_duplicate_error(#[case] input: &str, #[case] error: ParseError) {
        assert_eq!(read_string(input), Err(EdnError::Parse(error)));
    }

    #[rstest]
    #[case::set("#{1 1.0}", Edn::Set(EdnSet::from_iter([Edn::Int(1), Edn::Float(1.0)])))]
    #[case::map("{1 :a 1.0 :b}", Edn::Map(EdnMap::from_iter([
        (Edn::Int(1), Edn::keyword("a")), (Edn::Float(1.0), Edn::keyword("b")),
    ])))]
    fn test_read_string_numeric_types(#[case] input: &str, #[case] expected: Edn<'_>) {
        assert_eq!(read_string(input), Ok(expected));
    }

    #[rstest]
    #[case::backspace(r#""\b""#)]
    #[case::formfeed(r#""\f""#)]
    #[case::ascii(r#""\u0041""#)]
    #[case::accent(r#""\u00e9""#)]
    #[case::bad_letter(r#""\q""#)]
    #[case::bad_unicode(r#""\u000G""#)]
    fn test_read_string_escape_error(#[case] input: &str) {
        assert_eq!(
            read_string(input),
            Err(EdnError::Parse(ParseError::InvalidEscape { offset: 1 }))
        );
    }

    #[rstest]
    #[case::multi_char(r"\abc", EdnError::Parse(ParseError::InvalidCharLiteral { offset: 1 }))]
    fn test_read_string_error_invalid_char_literal(
        #[case] input: &str,
        #[case] expected: EdnError,
    ) {
        assert_eq!(read_string(input).unwrap_err(), expected);
    }

    #[test]
    fn test_read_string_error_unexpected_token() {
        let err = read_string("##xyz").unwrap_err();
        assert!(
            matches!(
                err,
                EdnError::Parse(ParseError::UnexpectedToken { .. })
                    | EdnError::Parse(ParseError::InvalidSymbol { .. })
            ),
            "expected error for ##xyz, got {err:?}"
        );
    }

    #[cfg(not(feature = "bignum"))]
    #[rstest]
    #[case::bigint("12N", EdnError::Parse(ParseError::UnsupportedFeature { offset: 0, feature: "bignum" }))]
    #[case::bigdecimal("12M", EdnError::Parse(ParseError::UnsupportedFeature { offset: 0, feature: "bignum" }))]
    fn test_read_string_error_unsupported_feature(#[case] input: &str, #[case] expected: EdnError) {
        assert_eq!(read_string(input).unwrap_err(), expected);
    }

    #[test]
    fn test_read_string_error_unclosed_string() {
        let err = read_string(r#""hello"#).unwrap_err();
        assert!(
            matches!(err, EdnError::Parse(ParseError::UnexpectedEof { .. })),
            "expected UnexpectedEof, got {err:?}"
        );
    }

    #[test]
    fn test_read_string_error_unclosed_vector() {
        let err = read_string("[1 2").unwrap_err();
        assert!(
            matches!(err, EdnError::Parse(ParseError::UnexpectedEof { .. })),
            "expected UnexpectedEof, got {err:?}"
        );
    }

    #[test]
    fn test_read_string_duplicate_key_last_wins() {
        let config = ParseConfig {
            duplicate_keys: DuplicateKeyPolicy::LastWins,
            ..Default::default()
        };
        let val = read_string_with("{:a 1 :a 2}", &config).unwrap();
        let mut expected = EdnMap::new();
        expected.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(2));
        assert_eq!(val, Edn::Map(expected));
    }

    #[cfg(not(feature = "bignum"))]
    #[test]
    fn test_read_string_error_integer_overflow() {
        let err = read_string("99999999999999999999").unwrap_err();
        assert!(
            matches!(
                err,
                EdnError::Parse(ParseError::InvalidNumber { offset: 0 })
            ),
            "expected InvalidNumber, got {err:?}"
        );
    }

    #[test]
    fn test_read_all() {
        let values = read_all("1 2 3").unwrap();
        assert_eq!(values, vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)]);
    }

    #[test]
    fn test_read_all_empty() {
        let values = read_all("").unwrap();
        assert!(values.is_empty());
    }

    #[test]
    fn test_read_all_mixed() {
        let values = read_all(":a [1 2] nil").unwrap();
        assert_eq!(values.len(), 3);
        assert!(values[0].is_keyword());
        assert!(values[1].is_vector());
        assert!(values[2].is_nil());
    }

    #[test]
    fn test_reader_iterator() {
        let reader = Reader::new("1 :foo [3]");
        let values: Result<Vec<_>, _> = reader.collect();
        let values = values.unwrap();
        assert_eq!(values.len(), 3);
        assert_eq!(values[0], Edn::Int(1));
        assert!(values[1].is_keyword());
        assert!(values[2].is_vector());
    }

    #[test]
    fn test_reader_empty() {
        let reader = Reader::new("");
        let values: Vec<_> = reader.collect();
        assert!(values.is_empty());
    }

    #[rstest]
    #[case::nil("nil")]
    #[case::true_val("true")]
    #[case::false_val("false")]
    #[case::positive_int("12")]
    #[case::negative_int("-1")]
    #[case::float("1.5")]
    #[case::keyword(":keyword")]
    #[case::namespaced_keyword(":ns/name")]
    #[case::symbol("symbol")]
    #[case::empty_list("()")]
    #[case::list("(1 2 3)")]
    #[case::empty_vector("[]")]
    #[case::vector("[1 2 3]")]
    #[case::empty_map("{}")]
    #[case::char("\\a")]
    #[case::newline("\\newline")]
    #[case::space("\\space")]
    fn test_roundtrip(#[case] input: &str) {
        let val = read_string(input).unwrap();
        let formatted = val.to_string();
        let reparsed = read_string(&formatted).unwrap();
        assert_eq!(val, reparsed);
    }

    #[test]
    fn test_roundtrip_string() {
        let val = read_string(r#""hello\nworld""#).unwrap();
        let formatted = val.to_string();
        let reparsed = read_string(&formatted).unwrap();
        assert_eq!(val, reparsed);
    }

    #[test]
    fn test_roundtrip_map() {
        let val = read_string("{:a 1, :b 2}").unwrap();
        let formatted = val.to_string();
        let reparsed = read_string(&formatted).unwrap();
        assert_eq!(val, reparsed);
    }

    #[test]
    fn test_roundtrip_set() {
        let val = read_string("#{1 2 3}").unwrap();
        let formatted = val.to_string();
        let reparsed = read_string(&formatted).unwrap();
        assert_eq!(val, reparsed);
    }

    #[test]
    fn test_edn_get() {
        let val = read_string("{:name \"Alice\" :age 30}").unwrap();
        assert_eq!(val.get_keyword("name").unwrap().as_str(), Some("Alice"));
        assert_eq!(val.get_keyword("age").unwrap().as_i64(), Some(30));
        assert!(val.get_keyword("missing").is_none());
    }

    #[test]
    fn test_edn_numeric_narrowing() {
        let val = Edn::Int(12);
        assert_eq!(val.as_u8(), Some(12));
        assert_eq!(val.as_u16(), Some(12));
        assert_eq!(val.as_u32(), Some(12));
        assert_eq!(val.as_i32(), Some(12));

        let val_neg = Edn::Int(-1);
        assert_eq!(val_neg.as_u8(), None);
        assert_eq!(val_neg.as_i8(), Some(-1));
    }

    #[test]
    fn test_edn_iter() {
        let val = read_string("[1 2 3]").unwrap();
        let items: Vec<_> = val.iter().collect();
        assert_eq!(items.len(), 3);
    }

    #[rstest]
    #[case::single_digit(":0")]
    #[case::digit_one(":1")]
    #[case::multi_digit(":123")]
    fn test_read_string_error_digit_keywords(#[case] input: &str) {
        assert!(read_string(input).is_err());
    }

    #[test]
    fn test_read_string_error_formfeed_backspace() {
        assert!(read_string("\\formfeed").is_err());
        assert!(read_string("\\backspace").is_err());
    }
}
