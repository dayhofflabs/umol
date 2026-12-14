//! Compact and configured formatting of [`Edn`] values.

use std::fmt::{self, Display, Write};
use std::iter::from_fn;

use itoa::Buffer as ItoaBuffer;
use memchr::{memchr2, memchr2_iter, memchr3, memchr3_iter};
use zmij::Buffer as ZmijBuffer;

use crate::collections::{sort_by_edn, EdnMap, EdnSet};
use crate::edn::Edn;
use crate::parser::{is_valid_tag, is_ws};

impl Display for Edn<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Edn::Nil => write!(f, "nil"),
            Edn::Bool(true) => write!(f, "true"),
            Edn::Bool(false) => write!(f, "false"),
            Edn::Int(n) => f.write_str(ItoaBuffer::new().format(*n)),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => write!(f, "{n}N"),
            Edn::Float(v) => format_float(f, *v),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => write!(f, "{d}M"),
            Edn::Char(c) => format_char(f, *c),
            Edn::Str(s) => format_string(f, s),
            Edn::Keyword(k) => write!(f, "{k}"),
            Edn::Symbol(s) => write!(f, "{s}"),
            Edn::List(items) => format_seq(f, "(", ")", items.iter()),
            Edn::Vector(items) => format_seq(f, "[", "]", items.iter()),
            Edn::Map(m) if m.len() > 1 => format_map(f, sorted_entries(m)),
            Edn::Map(m) => format_map(f, m.iter()),
            Edn::Set(s) if s.len() > 1 => format_seq(f, "#{", "}", sorted_members(s)),
            Edn::Set(s) => format_seq(f, "#{", "}", s.iter()),
            Edn::Tagged(tag, inner) => {
                if !is_valid_tag(tag) {
                    return Err(fmt::Error);
                }
                write!(f, "#{tag} {inner}")
            }
        }
    }
}

fn format_float(f: &mut fmt::Formatter<'_>, v: f64) -> fmt::Result {
    if v.is_nan() || !v.is_finite() {
        return Err(fmt::Error);
    }
    let mut buf = ZmijBuffer::new();
    f.write_str(buf.format_finite(v))
}

#[inline]
pub(crate) fn format_char(out: &mut impl Write, c: char) -> fmt::Result {
    match c {
        '\n' => out.write_str("\\newline"),
        '\r' => out.write_str("\\return"),
        ' ' => out.write_str("\\space"),
        '\t' => out.write_str("\\tab"),
        c if (c as u32) < 0x20 || c == '\u{7F}' || is_ws(c) => {
            write!(out, "\\u{:04X}", c as u32)
        }
        _ => {
            out.write_char('\\')?;
            out.write_char(c)
        }
    }
}

fn format_string(f: &mut fmt::Formatter<'_>, s: &str) -> fmt::Result {
    let bytes = s.as_bytes();
    let mut quotes = memchr2_iter(b'"', b'\\', bytes).peekable();
    let mut controls = memchr3_iter(b'\n', b'\r', b'\t', bytes).peekable();
    let escapes = from_fn(|| match (quotes.peek(), controls.peek()) {
        (Some(i), Some(j)) if i < j => quotes.next(),
        (_, Some(_)) => controls.next(),
        _ => quotes.next(),
    });

    f.write_str("\"")?;
    let mut start = 0;
    for pos in escapes {
        if start < pos {
            f.write_str(&s[start..pos])?;
        }
        f.write_str(match bytes[pos] {
            b'"' => "\\\"",
            b'\\' => "\\\\",
            b'\n' => "\\n",
            b'\r' => "\\r",
            b'\t' => "\\t",
            _ => unreachable!(),
        })?;
        start = pos + 1;
    }
    if start < s.len() {
        f.write_str(&s[start..])?;
    }
    f.write_str("\"")
}

fn format_seq<'a>(
    f: &mut fmt::Formatter<'_>,
    open: &str,
    close: &str,
    items: impl Iterator<Item = &'a Edn<'a>>,
) -> fmt::Result {
    write!(f, "{open}")?;
    for (i, item) in items.enumerate() {
        if i > 0 {
            write!(f, " ")?;
        }
        write!(f, "{item}")?;
    }
    write!(f, "{close}")
}

fn format_map<'a>(
    f: &mut fmt::Formatter<'_>,
    entries: impl Iterator<Item = (&'a Edn<'a>, &'a Edn<'a>)>,
) -> fmt::Result {
    f.write_str("{")?;
    for (i, (key, value)) in entries.enumerate() {
        if i > 0 {
            f.write_str(" ")?;
        }
        write!(f, "{key} {value}")?;
    }
    f.write_str("}")
}

fn sorted_entries<'a>(map: &'a EdnMap<'a>) -> impl Iterator<Item = (&'a Edn<'a>, &'a Edn<'a>)> {
    let mut entries: Vec<_> = map.iter().collect();
    sort_by_edn(&mut entries, |(key, _)| *key);
    entries.into_iter()
}

fn sorted_members<'a>(set: &'a EdnSet<'a>) -> impl Iterator<Item = &'a Edn<'a>> {
    let mut members: Vec<_> = set.iter().collect();
    sort_by_edn(&mut members, |item| *item);
    members.into_iter()
}

/// Layout settings for [`Edn::to_string_with`] and Serde's pretty printer.
///
/// The default uses two spaces per level, LF, an 80-byte target and sorted
/// maps and sets. Short collections fit on one line.
///
/// # Assumes
///
/// Writers copy `newline` and `indent` verbatim. Use EDN whitespace that
/// separates adjacent forms. With both strings empty and `line_width` set
/// to `None`, `[1 2]` prints as `[12]`.
#[derive(Clone, Debug)]
pub struct FormatConfig {
    /// Indent string per nesting level.
    pub indent: String,
    /// Line separator, typically `"\n"` or `"\r\n"`.
    pub newline: String,
    /// Target line width in UTF-8 bytes, including indentation. `None` expands nonempty collections.
    pub line_width: Option<usize>,
    /// Insert commas between map entries.
    pub commas: bool,
    /// Allow single-line maps when they fit within `line_width`.
    pub compact_maps: bool,
    /// Allow single-line lists/vectors when they fit within `line_width`.
    pub compact_seqs: bool,
    /// Allow single-line sets when they fit within `line_width`.
    pub compact_sets: bool,
    /// Sort map keys before output.
    pub sort_maps: bool,
    /// Sort set elements before output.
    pub sort_sets: bool,
}

impl Default for FormatConfig {
    fn default() -> Self {
        Self {
            indent: "  ".to_string(),
            newline: "\n".to_string(),
            line_width: Some(80),
            commas: false,
            compact_maps: true,
            compact_seqs: true,
            compact_sets: true,
            sort_maps: true,
            sort_sets: true,
        }
    }
}

impl<'a> Edn<'a> {
    /// Render this tree with the supplied [`FormatConfig`]. Tag names are
    /// written verbatim, including in compact collections.
    ///
    /// # Panics
    ///
    /// Panics if the tree contains a nonfinite float.
    pub fn to_string_with(&self, fmt: &FormatConfig) -> String {
        let mut formatter = Formatter {
            config: fmt,
            out: String::new(),
            line_start: 0,
        };
        formatter.write_edn(self, 0, false);
        formatter.out
    }
}

struct Formatter<'a> {
    config: &'a FormatConfig,
    out: String,
    line_start: usize,
}

impl Formatter<'_> {
    fn write_edn(&mut self, edn: &Edn<'_>, depth: usize, parent_compact: bool) {
        let compact = || parent_compact || self.fits_compact(edn);
        match edn {
            Edn::List(items) => self.write_seq("(", ")", items.iter(), depth, compact()),
            Edn::Vector(items) => self.write_seq("[", "]", items.iter(), depth, compact()),
            Edn::Map(m) if self.config.sort_maps && m.len() > 1 => {
                self.write_map(sorted_entries(m), depth, compact())
            }
            Edn::Map(m) => self.write_map(m.iter(), depth, compact()),
            Edn::Set(s) if self.config.sort_sets && s.len() > 1 => {
                self.write_seq("#{", "}", sorted_members(s), depth, compact())
            }
            Edn::Set(s) => self.write_seq("#{", "}", s.iter(), depth, compact()),
            Edn::Tagged(tag, inner) => {
                self.out.push('#');
                self.out.push_str(tag);
                self.out.push(' ');
                self.write_edn(inner, depth, parent_compact);
            }
            scalar => write!(self.out, "{scalar}").unwrap(),
        }
    }

    fn fits_compact(&self, edn: &Edn<'_>) -> bool {
        let used = self.out.len() - self.line_start;
        let Some(limit) = self
            .config
            .line_width
            .and_then(|width| width.checked_sub(used))
        else {
            return false;
        };
        compact_len(edn, self.config, limit).is_some_and(|len| len <= limit)
    }

    fn write_separator(&mut self, index: usize, depth: usize, compact: bool) {
        if compact {
            if index > 0 {
                self.out.push(' ');
            }
        } else {
            self.out.push_str(&self.config.newline);
            self.line_start = self.out.len();
            for _ in 0..depth {
                self.out.push_str(&self.config.indent);
            }
        }
    }

    fn write_seq<'a>(
        &mut self,
        open: &str,
        close: &str,
        items: impl Iterator<Item = &'a Edn<'a>>,
        depth: usize,
        compact: bool,
    ) {
        self.out.push_str(open);
        for (i, item) in items.enumerate() {
            self.write_separator(i, depth + 1, compact);
            self.write_edn(item, depth + 1, compact);
        }
        self.out.push_str(close);
    }

    fn write_map<'a>(
        &mut self,
        entries: impl Iterator<Item = (&'a Edn<'a>, &'a Edn<'a>)>,
        depth: usize,
        compact: bool,
    ) {
        self.out.push('{');
        for (i, (key, value)) in entries.enumerate() {
            if i > 0 && self.config.commas {
                self.out.push(',');
            }
            self.write_separator(i, depth + 1, compact);
            self.write_edn(key, depth + 1, compact);
            self.out.push(' ');
            self.write_edn(value, depth + 1, compact);
        }
        self.out.push('}');
    }
}

/// Compute the byte length of a single-line rendering. A collection that
/// requires expansion returns `None`. Measurement may stop early above
/// `limit`, so callers must still compare a returned length with the limit.
fn compact_len(edn: &Edn<'_>, fmt: &FormatConfig, limit: usize) -> Option<usize> {
    match edn {
        Edn::Nil => Some(3),
        Edn::Bool(true) => Some(4),
        Edn::Bool(false) => Some(5),
        Edn::Int(n) => Some(itoa_len(*n)),
        #[cfg(feature = "bignum")]
        Edn::BigInt(n) => Some(bignum_display_len(n) + 1),
        Edn::Float(v) => Some(format_float_len(*v)),
        #[cfg(feature = "bignum")]
        Edn::BigDecimal(d) => Some(bignum_display_len(d.as_inner()) + 1),
        Edn::Char(c) => Some(display_char_len(*c)),
        Edn::Str(s) => Some(display_string_len(s)),
        Edn::Keyword(k) => Some(1 + k.as_str().len()), // :name
        Edn::Symbol(s) => Some(s.as_str().len()),
        Edn::List(items) | Edn::Vector(items) if fmt.compact_seqs || items.is_empty() => {
            seq_compact_len(items.iter(), 2, fmt, limit)
        }
        Edn::Map(m) if fmt.compact_maps || m.is_empty() => map_compact_len(m, fmt, limit),
        Edn::Set(s) if fmt.compact_sets || s.is_empty() => seq_compact_len(s.iter(), 3, fmt, limit),
        Edn::List(_) | Edn::Vector(_) | Edn::Map(_) | Edn::Set(_) => None,
        Edn::Tagged(tag, inner) => {
            let prefix = 1 + tag.len() + 1; // # + tag + space
            compact_len(inner, fmt, limit.checked_sub(prefix)?).map(|n| prefix + n)
        }
    }
}

fn itoa_len(n: i64) -> usize {
    let mut buf = ItoaBuffer::new();
    buf.format(n).len()
}

#[cfg(feature = "bignum")]
fn bignum_display_len(v: &impl Display) -> usize {
    struct Counter(usize);
    impl Write for Counter {
        fn write_str(&mut self, s: &str) -> fmt::Result {
            self.0 += s.len();
            Ok(())
        }
    }
    let mut c = Counter(0);
    write!(c, "{v}").unwrap();
    c.0
}

fn format_float_len(v: f64) -> usize {
    let mut buf = ZmijBuffer::new();
    buf.format_finite(v).len()
}

fn display_char_len(c: char) -> usize {
    match c {
        '\n' => 8,                                                // \newline
        '\r' => 7,                                                // \return
        ' ' => 6,                                                 // \space
        '\t' => 4,                                                // \tab
        c if (c as u32) < 0x20 || c == '\u{7F}' || is_ws(c) => 6, // \uNNNN
        _ => 1 + c.len_utf8(),                                    // \ + char
    }
}

fn display_string_len(s: &str) -> usize {
    let bytes = s.as_bytes();
    let len = bytes.len() + 2;
    if memchr3(b'\n', b'\r', b'\t', bytes).is_none() && memchr2(b'"', b'\\', bytes).is_none() {
        return len;
    }
    len + s
        .bytes()
        .filter(|b| matches!(b, b'"' | b'\\' | b'\n' | b'\r' | b'\t'))
        .count()
}

fn seq_compact_len<'a>(
    items: impl Iterator<Item = &'a Edn<'a>>,
    overhead: usize,
    fmt: &FormatConfig,
    limit: usize,
) -> Option<usize> {
    let mut total = overhead; // delimiters
    for (i, item) in items.enumerate() {
        if i > 0 {
            total += 1; // space
        }
        total += compact_len(item, fmt, limit.checked_sub(total)?)?;
        if total > limit {
            return None;
        }
    }
    Some(total)
}

fn map_compact_len(m: &EdnMap<'_>, fmt: &FormatConfig, limit: usize) -> Option<usize> {
    let mut total = 2usize; // { }
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            total += if fmt.commas { 2 } else { 1 };
        }
        total += compact_len(k, fmt, limit.checked_sub(total)?)?;
        total += 1; // space between key and value
        total += compact_len(v, fmt, limit.checked_sub(total)?)?;
        if total > limit {
            return None;
        }
    }
    Some(total)
}

#[cfg(test)]
mod tests;
