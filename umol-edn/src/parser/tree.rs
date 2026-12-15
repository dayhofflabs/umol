//! Read EDN values and collections into a tree.

use std::borrow::Cow;

#[cfg(feature = "uuid")]
use uuid::{fmt::Hyphenated, Uuid};
use winnow::error::{ErrMode, ParserError};
use winnow::stream::{Location, Stream};
use winnow::{LocatingSlice, Parser};

use super::{
    default_config, parse_float, scan_char, scan_identifier, scan_number, scan_string,
    skip_ignored, EdnStreamDeserializer, IdentifierKind, ParseContext,
};
#[cfg(feature = "bignum")]
use crate::bigdecimal::EdnBigDecimal;
use crate::collections::{EdnMap, EdnSeq, EdnSet};
use crate::config::{DuplicateKeyPolicy, ParseConfig};
use crate::edn::{Edn, EdnKeyword, EdnSymbol};
use crate::error::{EdnError, ParseError};
#[cfg(feature = "jiff")]
use crate::tags::parse_inst;

type Input<'a> = LocatingSlice<&'a str>;
type E = ErrMode<ParseError>;
type PResult<T> = Result<T, E>;

/// Parse one complete EDN value with the default [`ParseConfig`].
///
/// Names and unescaped strings borrow from `input`. Escaped strings and
/// collection storage belong to the returned [`Edn`] tree.
///
/// # Errors
///
/// Returns [`EdnError::Parse`] for missing or trailing values and for
/// [reading errors](ParseError), including duplicate keys and set members.
pub fn read_string<'a>(input: &'a str) -> Result<Edn<'a>, EdnError> {
    read_string_with(input, default_config())
}

/// Parse one complete value with the supplied map and tag policies.
///
/// # Errors
///
/// Returns [`EdnError::Parse`] for missing or trailing values, a failed
/// read under `config` or an error returned by a tag reader.
pub fn read_string_with<'a>(input: &'a str, config: &ParseConfig) -> Result<Edn<'a>, EdnError> {
    let context = ParseContext::new(config);
    let mut located = LocatingSlice::new(input);
    let val = edn_value(context)
        .parse_next(&mut located)
        .map_err(|e| unwrap_err(e, input.len()))?;
    skip_ws_and_discards(&mut located, context).map_err(|e| unwrap_err(e, input.len()))?;
    if !rest(&located).is_empty() {
        return Err(ParseError::TrailingContent {
            offset: located.current_token_start(),
        }
        .into());
    }
    Ok(val)
}

/// Collect all top-level values in order. Empty input yields an empty vector.
/// Use [`Reader`] to process one tree at a time.
///
/// # Errors
///
/// Returns [`EdnError::Parse`] on the first [reading error](ParseError).
pub fn read_all<'a>(input: &'a str) -> Result<Vec<Edn<'a>>, EdnError> {
    read_all_with(input, default_config())
}

/// Collect all top-level values using the supplied map and tag policies.
///
/// # Errors
///
/// Returns [`EdnError::Parse`] on the first reading or tag reader error.
pub fn read_all_with<'a>(input: &'a str, config: &ParseConfig) -> Result<Vec<Edn<'a>>, EdnError> {
    let context = ParseContext::new(config);
    let mut pos = 0;
    let mut values = Vec::new();
    while let Some(val) = parse_next(input, &mut pos, context)? {
        values.push(val);
    }
    Ok(values)
}

/// An iterator that builds one [`Edn`] tree per top-level form.
///
/// A parse error is reported once and ends iteration. Parser offsets count
/// bytes from the start of the original input. Tag readers supply their own
/// offsets.
pub struct Reader<'a> {
    input: &'a str,
    pos: usize,
    config: ParseConfig,
}

impl<'a> Reader<'a> {
    /// Iterate from the start of `input` with the default [`ParseConfig`].
    pub fn new(input: &'a str) -> Self {
        Self::with_config(input, ParseConfig::default())
    }

    /// Iterate from the start of `input` with the supplied map and tag policies.
    pub fn with_config(input: &'a str, config: ParseConfig) -> Self {
        Reader {
            input,
            pos: 0,
            config,
        }
    }
}

impl<'a> Iterator for Reader<'a> {
    type Item = Result<Edn<'a>, EdnError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.pos == self.input.len() {
            return None;
        }
        match parse_next(self.input, &mut self.pos, ParseContext::new(&self.config)) {
            Ok(value) => value.map(Ok),
            Err(e) => {
                self.pos = self.input.len();
                Some(Err(e.into()))
            }
        }
    }
}

impl<'de> EdnStreamDeserializer<'de> {
    /// Build one [`Edn`] tree after leading separators, comments and discards.
    /// The result can borrow from the input. Enclosing collections count toward
    /// the [cursor's depth limit](EdnStreamDeserializer).
    ///
    /// # Establishes
    ///
    /// The next form or closing delimiter remains unread.
    ///
    /// # Errors
    ///
    /// Returns [`ParseError::UnexpectedEof`] if no value remains. Other
    /// [parse errors](ParseError) use byte offsets in the original input.
    pub fn read_value(&mut self) -> Result<Edn<'de>, ParseError> {
        if !self.input.is_char_boundary(self.pos) {
            return Err(ParseError::InvalidUtf8 { offset: self.pos });
        }
        parse_next(self.input, &mut self.pos, *self.context)?.ok_or(ParseError::UnexpectedEof {
            offset: self.input.len(),
        })
    }
}

/// Read one form at a byte position. Only a clean end of input yields None.
fn parse_next<'a>(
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

impl<'a> ParserError<LocatingSlice<&'a str>> for ParseError {
    type Inner = Self;

    fn from_input(input: &LocatingSlice<&'a str>) -> Self {
        let offset = input.current_token_start();
        match input.as_ref().chars().next() {
            Some(c) => ParseError::UnexpectedToken { offset, found: c },
            None => ParseError::UnexpectedEof { offset },
        }
    }

    fn into_inner(self) -> Result<Self::Inner, Self> {
        Ok(self)
    }
}

/// Extract `ParseError` from `ErrMode<ParseError>`.
fn unwrap_err(e: ErrMode<ParseError>, input_len: usize) -> ParseError {
    match e {
        ErrMode::Backtrack(e) | ErrMode::Cut(e) => e,
        ErrMode::Incomplete(_) => ParseError::UnexpectedEof { offset: input_len },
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

fn skip_ws_and_discards(input: &mut Input<'_>, context: ParseContext<'_>) -> PResult<()> {
    let len =
        skip_ignored(rest(input), input.current_token_start(), context).map_err(ErrMode::Cut)?;
    input.next_slice(len);
    Ok(())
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
    input.next_slice(1);
    let s = edn_identifier(input, IdentifierKind::Keyword)?;
    Ok(Edn::Keyword(EdnKeyword::new(s)))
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

fn edn_string<'a>(input: &mut Input<'a>) -> PResult<Cow<'a, str>> {
    let (value, len) =
        scan_string(rest(input), input.current_token_start()).map_err(ErrMode::Cut)?;
    input.next_slice(len);
    Ok(value)
}

fn edn_list<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        input.next_slice(1);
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
                    input.next_slice(1);
                    return Ok(Edn::List(items));
                }
                _ => items.push(edn_value_dispatch(input, context)?),
            }
        }
    }
}

fn edn_vector<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        input.next_slice(1);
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
                    input.next_slice(1);
                    return Ok(Edn::Vector(items));
                }
                _ => items.push(edn_value_dispatch(input, context)?),
            }
        }
    }
}

fn edn_map<'a>(context: ParseContext<'_>) -> impl Parser<Input<'a>, Edn<'a>, E> + '_ {
    move |input: &mut Input<'a>| -> PResult<Edn<'a>> {
        input.next_slice(1);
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
                    input.next_slice(1);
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
        input.next_slice(1);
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
                    input.next_slice(1);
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
        input.next_slice(1);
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
mod tests;
