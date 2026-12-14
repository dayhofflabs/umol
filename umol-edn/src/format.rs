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
/// For *input* configuration (tag readers, duplicate key policy), see
/// [`crate::ParseConfig`].
#[derive(Clone, Debug)]
pub struct FormatConfig {
    /// Indent string per nesting level.
    pub indent: String,
    /// Newline string (`"\n"` or `"\r\n"`).
    pub newline: String,
    /// Target line width in UTF-8 bytes, including indentation. `None` always expands collections.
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
    /// Render this value to a string using `fmt` for layout.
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
mod tests {
    use std::borrow::Cow;
    use std::fmt::{self, Write};

    use rstest::rstest;

    use super::{compact_len, display_char_len, display_string_len, FormatConfig};
    use crate::collections::{EdnMap, EdnSet};
    use crate::edn::{Edn, EdnKeyword, EdnSymbol};
    use crate::{read_string, read_string_with, ParseConfig};

    #[rstest]
    #[case::nil(Edn::Nil, "nil")]
    #[case::bool_true(Edn::Bool(true), "true")]
    #[case::bool_false(Edn::Bool(false), "false")]
    #[case::positive_int(Edn::Int(12), "12")]
    #[case::negative_int(Edn::Int(-1), "-1")]
    #[case::zero(Edn::Int(0), "0")]
    #[case::min(Edn::Int(i64::MIN), "-9223372036854775808")]
    #[case::max(Edn::Int(i64::MAX), "9223372036854775807")]
    fn test_edn_fmt_scalar(#[case] edn: Edn<'_>, #[case] expected: &str) {
        assert_eq!(edn.to_string(), expected);
        assert_eq!(edn.to_string_with(&FormatConfig::default()), expected);
    }

    #[rstest]
    #[case::fractional(2.5, "2.5")]
    #[case::one(1.0, "1.0")]
    #[case::whole(12.0, "12.0")]
    #[case::negative(-0.5, "-0.5")]
    fn test_display_float(#[case] v: f64, #[case] expected: &str) {
        assert_eq!(Edn::Float(v).to_string(), expected);
    }

    #[rstest]
    #[case::lowercase('a', "\\a")]
    #[case::uppercase('Z', "\\Z")]
    #[case::newline('\n', "\\newline")]
    #[case::return_char('\r', "\\return")]
    #[case::space(' ', "\\space")]
    #[case::tab('\t', "\\tab")]
    #[case::formfeed('\u{000C}', "\\u000C")]
    #[case::backspace('\u{0008}', "\\u0008")]
    #[case::comma(',', "\\u002C")]
    #[case::next_line('\u{0085}', "\\u0085")]
    #[case::nonbreaking_space('\u{00A0}', "\\u00A0")]
    #[case::thin_space('\u{2009}', "\\u2009")]
    #[case::line_separator('\u{2028}', "\\u2028")]
    #[case::paragraph_separator('\u{2029}', "\\u2029")]
    #[case::ideographic_space('\u{3000}', "\\u3000")]
    fn test_display_char(#[case] c: char, #[case] expected: &str) {
        assert_eq!(Edn::Char(c).to_string(), expected);
        assert_eq!(read_string(expected).unwrap(), Edn::Char(c));
    }

    #[rstest]
    #[case::empty("", r#""""#)]
    #[case::simple("hello", r#""hello""#)]
    #[case::unicode("éλ例🙂", r#""éλ例🙂""#)]
    #[case::quotes("with \"quotes\"", r#""with \"quotes\"""#)]
    #[case::newline("line\nbreak", r#""line\nbreak""#)]
    #[case::carriage_return("a\rb", r#""a\rb""#)]
    #[case::tab("tab\there", r#""tab\there""#)]
    #[case::backslash("back\\slash", r#""back\\slash""#)]
    #[case::adjacent("\\\"\n\r\t", r#""\\\"\n\r\t""#)]
    #[case::interleaved("é\tλ\\例\n日\"🙂\rδ", r#""é\tλ\\例\n日\"🙂\rδ""#)]
    #[case::controls("\0\x08\x0b\x0c\x1f\x7f", "\"\0\x08\x0b\x0c\x1f\x7f\"")]
    fn test_edn_fmt_string(#[case] s: &str, #[case] expected: &str) {
        assert_eq!(Edn::string(s).to_string(), expected);
    }

    #[rstest]
    #[case::bare(EdnKeyword::new("foo"), ":foo")]
    #[case::namespaced(EdnKeyword::namespaced("ns", "bar"), ":ns/bar")]
    fn test_display_keyword(#[case] k: EdnKeyword<'_>, #[case] expected: &str) {
        assert_eq!(Edn::Keyword(k).to_string(), expected);
    }

    #[rstest]
    #[case::bare(EdnSymbol::new("foo"), "foo")]
    #[case::namespaced(EdnSymbol::namespaced("ns", "bar"), "ns/bar")]
    fn test_display_symbol(#[case] s: EdnSymbol<'_>, #[case] expected: &str) {
        assert_eq!(Edn::Symbol(s).to_string(), expected);
    }

    #[rstest]
    #[case::list(Edn::List(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()), "(1 2 3)")]
    #[case::empty_list(Edn::List(vec![].into()), "()")]
    #[case::vector(Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()), "[1 2 3]")]
    #[case::empty_vector(Edn::Vector(vec![].into()), "[]")]
    #[case::integers(
        Edn::Vector([i64::MIN, -1, 0, 12, i64::MAX].into_iter().map(Edn::Int).collect()),
        "[-9223372036854775808 -1 0 12 9223372036854775807]"
    )]
    fn test_edn_fmt_sequence(#[case] edn: Edn<'_>, #[case] expected: &str) {
        assert_eq!(edn.to_string(), expected);
        assert_eq!(edn.to_string_with(&FormatConfig::default()), expected);
    }

    #[rstest]
    #[case::empty_map("{}", "{}", "{}")]
    #[case::singleton_map("{:a 1}", "{:a 1}", "{\n  :a 1}")]
    #[case::map("{:b 2 :a 1}", "{:a 1 :b 2}", "{\n  :a 1\n  :b 2}")]
    #[case::empty_set("#{}", "#{}", "#{}")]
    #[case::singleton_set("#{1}", "#{1}", "#{\n  1}")]
    #[case::set("#{2 1}", "#{1 2}", "#{\n  1\n  2}")]
    #[case::nested(
        "{:k #{{:b 2 :a 1}}}",
        "{:k #{{:a 1 :b 2}}}",
        "{\n  :k #{\n    {\n      :a 1\n      :b 2}}}"
    )]
    fn test_edn_fmt_collections(
        #[case] input: &str,
        #[case] compact: &str,
        #[case] expanded: &str,
    ) {
        let value = read_string(input).unwrap();
        assert_eq!(value.to_string(), compact);
        assert_eq!(value.to_string_with(&FormatConfig::default()), compact);
        let fmt = FormatConfig {
            line_width: None,
            ..Default::default()
        };
        assert_eq!(value.to_string_with(&fmt), expanded);
    }

    #[rstest]
    #[case::map_keys(24, false)]
    #[case::set_elements(24, true)]
    fn test_display_nested_collections(#[case] depth: usize, #[case] in_set: bool) {
        let mut input = String::from("{0 1}");
        let mut expected = input.clone();
        for _ in 0..depth {
            input = format!("{{{{3 0}} 3 {{1 0}} 1 {input} 0 0 0}}");
            expected = format!("{{0 0 {expected} 0 {{1 0}} 1 {{3 0}} 3}}");
        }
        if in_set {
            input = format!("#{{{{3 0}} {input}}}");
            expected = format!("#{{{expected} {{3 0}}}}");
        }

        let value = read_string(&input).unwrap();
        assert_eq!(value.to_string(), expected);
        assert_eq!(read_string(&expected).unwrap(), value);
    }

    #[test]
    fn test_display_tagged() {
        let tagged = Edn::Tagged(
            Cow::Borrowed("inst"),
            Box::new(Edn::Str(Cow::Borrowed("2023-01-01"))),
        );
        assert_eq!(tagged.to_string(), r#"#inst "2023-01-01""#);
    }

    #[test]
    fn test_display_nested() {
        let inner = Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into());
        let outer = Edn::List(vec![Edn::Keyword(EdnKeyword::new("data")), inner].into());
        assert_eq!(outer.to_string(), "(:data [1 2])");
    }

    #[rstest]
    #[case::space_in_tag("my tag")]
    #[case::empty("")]
    #[case::numeric("123")]
    #[case::leading_slash("/bad")]
    #[case::slash("/")]
    #[case::punctuation("+ns/t")]
    #[case::number("Ⅳ/t")]
    #[case::name("ns/-٢")]
    #[case::apostrophe("ns/t'")]
    #[case::delimiter("my/tag[]")]
    fn test_edn_fmt_tag_error(#[case] tag: &str) {
        let tagged = Edn::Tagged(Cow::Borrowed(tag), Box::new(Edn::Nil));
        let mut buf = String::new();
        assert_eq!(write!(buf, "{tagged}"), Err(fmt::Error));
    }

    fn fmt_default() -> FormatConfig {
        FormatConfig::default()
    }

    fn fmt_narrow() -> FormatConfig {
        FormatConfig {
            line_width: Some(20),
            ..Default::default()
        }
    }

    #[rstest]
    #[case::nil(Edn::Nil, "nil")]
    #[case::int(Edn::Int(12), "12")]
    #[case::bool(Edn::Bool(true), "true")]
    #[case::string(Edn::Str(Cow::Borrowed("hello")), r#""hello""#)]
    fn test_formatter_atoms(#[case] edn: Edn<'_>, #[case] expected: &str) {
        assert_eq!(edn.to_string_with(&fmt_default()), expected);
    }

    #[test]
    fn test_formatter_short_vector_compact() {
        let v = Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into());
        assert_eq!(v.to_string_with(&fmt_default()), "[1 2 3]");
    }

    #[test]
    fn test_formatter_long_vector_multiline() {
        let items: Vec<Edn<'_>> = (0..20)
            .map(|i| Edn::Str(Cow::Owned(format!("item-{i}"))))
            .collect();
        let v = Edn::Vector(items.into());
        let result = v.to_string_with(&fmt_narrow());
        assert!(result.contains('\n'));
        assert!(result.starts_with('['));
        assert!(result.ends_with(']'));
    }

    #[test]
    fn test_formatter_short_map_compact() {
        let mut m = EdnMap::new();
        m.insert(Edn::keyword("a"), Edn::Int(1));
        let result = Edn::Map(m).to_string_with(&fmt_default());
        assert_eq!(result, "{:a 1}");
    }

    #[test]
    fn test_formatter_long_map_multiline() {
        let mut m = EdnMap::new();
        for i in 0..5 {
            m.insert(
                Edn::Keyword(EdnKeyword::owned(format!("key-{i}"))),
                Edn::Str(Cow::Owned(format!("value-{i}"))),
            );
        }
        let result = Edn::Map(m).to_string_with(&fmt_narrow());
        assert!(result.contains('\n'));
        assert!(result.starts_with('{'));
        assert!(result.ends_with('}'));
        let lines: Vec<&str> = result.lines().collect();
        assert_eq!(lines.len(), 6); // { + 5 entries on separate lines
    }

    #[test]
    fn test_formatter_nested_map() {
        let mut inner = EdnMap::new();
        inner.insert(Edn::keyword("x"), Edn::Int(1));
        inner.insert(Edn::keyword("y"), Edn::Int(2));
        let mut outer = EdnMap::new();
        outer.insert(Edn::keyword("point"), Edn::Map(inner));
        outer.insert(Edn::keyword("label"), Edn::Str(Cow::Borrowed("origin")));
        let result = Edn::Map(outer).to_string_with(&fmt_narrow());
        assert!(result.contains('\n'));
        assert!(result.contains(":point"));
        assert!(result.contains(":label"));
    }

    #[test]
    fn test_formatter_empty_collections() {
        assert_eq!(
            Edn::Vector(vec![].into()).to_string_with(&fmt_default()),
            "[]"
        );
        assert_eq!(
            Edn::List(vec![].into()).to_string_with(&fmt_default()),
            "()"
        );
        assert_eq!(Edn::Map(EdnMap::new()).to_string_with(&fmt_default()), "{}");
    }

    #[test]
    fn test_formatter_no_line_width() {
        let fmt = FormatConfig {
            line_width: None,
            ..Default::default()
        };
        let v = Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into());
        let result = v.to_string_with(&fmt);
        assert!(result.contains('\n'));
    }

    #[test]
    fn test_formatter_custom_indent() {
        let fmt = FormatConfig {
            indent: "    ".to_string(),
            line_width: Some(10),
            ..Default::default()
        };
        let v =
            Edn::Vector(vec![Edn::Int(100), Edn::Int(200), Edn::Int(300), Edn::Int(400)].into());
        let result = v.to_string_with(&fmt);
        assert!(result.contains("    "));
    }

    #[test]
    fn test_formatter_commas() {
        let mut m = EdnMap::new();
        m.insert(Edn::keyword("a"), Edn::Int(1));
        m.insert(Edn::keyword("b"), Edn::Int(2));
        let fmt = FormatConfig {
            commas: true,
            ..Default::default()
        };
        let result = Edn::Map(m).to_string_with(&fmt);
        assert_eq!(result, "{:a 1, :b 2}");
    }

    #[test]
    fn test_formatter_commas_multiline() {
        let mut m = EdnMap::new();
        for i in 0..5 {
            m.insert(
                Edn::Keyword(EdnKeyword::owned(format!("key-{i}"))),
                Edn::Str(Cow::Owned(format!("value-{i}"))),
            );
        }
        let fmt = FormatConfig {
            commas: true,
            line_width: Some(20),
            ..Default::default()
        };
        let result = Edn::Map(m).to_string_with(&fmt);
        assert!(result.contains(",\n"));
    }

    #[test]
    fn test_formatter_no_compact_seqs() {
        let fmt = FormatConfig {
            compact_seqs: false,
            ..Default::default()
        };
        let v = Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into());
        let result = v.to_string_with(&fmt);
        assert!(result.contains('\n'));
    }

    #[test]
    fn test_formatter_no_compact_maps() {
        let fmt = FormatConfig {
            compact_maps: false,
            ..Default::default()
        };
        let mut m = EdnMap::new();
        m.insert(Edn::keyword("a"), Edn::Int(1));
        let result = Edn::Map(m).to_string_with(&fmt);
        assert!(result.contains('\n'));
    }

    #[test]
    fn test_formatter_crlf() {
        let fmt = FormatConfig {
            newline: "\r\n".to_string(),
            line_width: None,
            ..Default::default()
        };
        let v = Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into());
        let result = v.to_string_with(&fmt);
        assert!(result.contains("\r\n"));
    }

    #[rstest]
    #[case::narrow_molecule("{:atoms [\"C\" \"O\"] :bonds [[0 1 :single]]}", 20, true)]
    #[case::wide_simple("{:a 1}", 80, false)]
    fn test_formatter_molecule_like(
        #[case] input: &str,
        #[case] width: usize,
        #[case] expect_multiline: bool,
    ) {
        let edn = read_string(input).unwrap();
        let fmt = FormatConfig {
            line_width: Some(width),
            ..Default::default()
        };
        let result = edn.to_string_with(&fmt);
        assert_eq!(result.contains('\n'), expect_multiline);
    }

    #[test]
    fn test_formatter_empty_set() {
        let s = Edn::Set(Default::default());
        assert_eq!(s.to_string_with(&fmt_default()), "#{}");
    }

    #[test]
    fn test_formatter_short_set_compact() {
        let edn = read_string("#{1 2 3}").unwrap();
        let result = edn.to_string_with(&fmt_default());
        assert!(!result.contains('\n'));
        assert!(result.starts_with("#{"));
        assert!(result.ends_with('}'));
    }

    #[test]
    fn test_formatter_long_set_multiline() {
        let items: Vec<Edn<'_>> = (0..15)
            .map(|i| Edn::Str(Cow::Owned(format!("item-{i}"))))
            .collect();
        let mut set = crate::collections::EdnSet::new();
        for item in items {
            set.insert(item);
        }
        let result = Edn::Set(set).to_string_with(&fmt_narrow());
        assert!(result.contains('\n'));
        assert!(result.starts_with("#{"));
        assert!(result.ends_with('}'));
    }

    #[test]
    fn test_formatter_no_compact_sets() {
        let fmt = FormatConfig {
            compact_sets: false,
            ..Default::default()
        };
        let edn = read_string("#{1 2}").unwrap();
        let result = edn.to_string_with(&fmt);
        assert!(result.contains('\n'));
    }

    #[rstest]
    #[case::map("{:a 1 :b 2}", true)]
    #[case::map_expanded("{:a 1 :b 2}", false)]
    #[case::set("#{1 2 3}", true)]
    #[case::set_expanded("#{1 2 3}", false)]
    fn test_edn_to_string_with_unsorted(#[case] input: &str, #[case] compact: bool) {
        let fmt = FormatConfig {
            sort_maps: false,
            sort_sets: false,
            line_width: compact.then_some(80),
            ..Default::default()
        };
        let edn = read_string(input).unwrap();
        let result = edn.to_string_with(&fmt);
        assert_eq!(result.contains('\n'), !compact);
        assert_eq!(read_string(&result).unwrap(), edn);
    }

    #[rstest]
    fn test_edn_to_string_with_nested_order() {
        let map = EdnMap::from_iter((0..8).map(|n| (Edn::Int(n), Edn::Int(-n))));
        let set = EdnSet::from_iter((0..8).map(Edn::Int));
        let entries = map
            .iter()
            .map(|(k, v)| format!("{k} {v}"))
            .collect::<Vec<_>>();
        let elements = set.iter().map(ToString::to_string).collect::<Vec<_>>();
        let expected = format!("[{{{}}} #{{{}}}]", entries.join(", "), elements.join(" "));
        let edn = Edn::Vector(vec![Edn::Map(map), Edn::Set(set)].into());
        let fmt = FormatConfig {
            sort_maps: false,
            sort_sets: false,
            commas: true,
            ..Default::default()
        };
        assert_eq!(edn.to_string_with(&fmt), expected);
    }

    #[rstest]
    #[case::map(
        "[{:b 2 :a 1}]",
        FormatConfig { commas: true, compact_maps: false, ..Default::default() },
        "[\n  {\n    :a 1,\n    :b 2}]"
    )]
    #[case::tagged_set(
        "{:k #app/set #{2 1}}",
        FormatConfig { compact_sets: false, ..Default::default() },
        "{\n  :k #app/set #{\n    1\n    2}}"
    )]
    #[case::sequences(
        "#{([1 2])}",
        FormatConfig { compact_seqs: false, ..Default::default() },
        "#{\n  (\n    [\n      1\n      2])}"
    )]
    #[case::map_key(
        "{[1 2] :v}",
        FormatConfig { compact_seqs: false, newline: "\r\n".into(), indent: "\t".into(), ..Default::default() },
        "{\r\n\t[\r\n\t\t1\r\n\t\t2] :v}"
    )]
    #[case::empty(
        "[{} #{}]",
        FormatConfig { compact_maps: false, compact_sets: false, ..Default::default() },
        "[{} #{}]"
    )]
    fn test_edn_to_string_with_nested(
        #[case] input: &str,
        #[case] fmt: FormatConfig,
        #[case] expected: &str,
    ) {
        let value = read_string(input).unwrap();
        assert_eq!(value.to_string_with(&fmt), expected);
    }

    #[rstest]
    #[case::spaces("[{:a 1 :b 2}]", false, 13, "[{:a 1 :b 2}]")]
    #[case::comma("[{:a 1 :b 2}]", true, 14, "[{:a 1, :b 2}]")]
    #[case::wrap("[{:a 1 :b 2}]", true, 13, "[\n  {\n    :a 1,\n    :b 2}]")]
    #[case::tag("[#app/m {:a 1 :b 2}]", true, 21, "[#app/m {:a 1, :b 2}]")]
    #[case::tag_wrap(
        "[#app/m {:a 1 :b 2}]",
        true,
        20,
        "[\n  #app/m {\n    :a 1,\n    :b 2}]"
    )]
    #[case::value("{:k [1 2] :z 3}", false, 10, "{\n  :k [1 2]\n  :z 3}")]
    #[case::value_wrap("{:k [1 2] :z 3}", false, 9, "{\n  :k [\n    1\n    2]\n  :z 3}")]
    #[case::unicode(r#"[["λ"]]"#, false, 8, r#"[["λ"]]"#)]
    #[case::unicode_wrap(r#"[["λ"]]"#, false, 7, "[\n  [\n    \"λ\"]]")]
    #[case::escaped(r#"[["é\t例"]]"#, false, 13, r#"[["é\t例"]]"#)]
    #[case::escaped_wrap(r#"[["é\t例"]]"#, false, 12, "[\n  [\n    \"é\\t例\"]]")]
    fn test_edn_to_string_with_width(
        #[case] input: &str,
        #[case] commas: bool,
        #[case] width: usize,
        #[case] expected: &str,
    ) {
        let fmt = FormatConfig {
            commas,
            line_width: Some(width),
            ..Default::default()
        };
        let value = read_string(input).unwrap();
        assert_eq!(value.to_string_with(&fmt), expected);
    }

    #[rstest]
    fn test_edn_to_string_with_tagged() {
        let input = r#"#app/time "2026-04-08T00:00:00Z""#;
        let edn = read_string(input).unwrap();
        assert_eq!(edn.to_string_with(&FormatConfig::default()), input);
    }

    #[test]
    fn test_formatter_tagged_nested_collection() {
        let config = ParseConfig {
            allow_unqualified_user_tags: true,
            ..Default::default()
        };
        let edn = read_string_with("#my/tag [1 2 3]", &config).unwrap();
        let result = edn.to_string_with(&fmt_default());
        assert!(result.starts_with("#my/tag "));
        assert!(result.contains("[1 2 3]"));
    }

    #[test]
    fn test_formatter_short_list_compact() {
        let edn = read_string("(1 2 3)").unwrap();
        let result = edn.to_string_with(&fmt_default());
        assert_eq!(result, "(1 2 3)");
    }

    #[test]
    fn test_formatter_long_list_multiline() {
        let items: Vec<Edn<'_>> = (0..15)
            .map(|i| Edn::Str(Cow::Owned(format!("item-{i}"))))
            .collect();
        let edn = Edn::List(items.into());
        let result = edn.to_string_with(&fmt_narrow());
        assert!(result.contains('\n'));
        assert!(result.starts_with('('));
        assert!(result.ends_with(')'));
    }

    #[rstest]
    #[case::newline_char('\n', 8)]
    #[case::return_char('\r', 7)]
    #[case::space_char(' ', 6)]
    #[case::tab_char('\t', 4)]
    #[case::ascii_char('a', 2)]
    #[case::control_char('\x01', 6)]
    #[case::comma(',', 6)]
    #[case::nonbreaking_space('\u{00A0}', 6)]
    #[case::thin_space('\u{2009}', 6)]
    #[case::ideographic_space('\u{3000}', 6)]
    fn test_formatter_display_char_len(#[case] c: char, #[case] expected: usize) {
        assert_eq!(display_char_len(c), expected);
    }

    #[rstest]
    #[case::plain("hello", 7)]
    #[case::with_newline("a\nb", 6)]
    #[case::with_quote("say\"hi", 9)]
    #[case::with_backslash("a\\b", 6)]
    #[case::with_tab("a\tb", 6)]
    #[case::with_return("a\rb", 6)]
    #[case::backspace("a\x08b", 5)]
    #[case::formfeed("a\x0cb", 5)]
    #[case::unicode("é\t例", 9)]
    #[case::empty("", 2)]
    #[case::adjacent("\\\"\n\r\t", 12)]
    #[case::interleaved("é\tλ\\例\n日\"🙂\rδ", 28)]
    #[case::short_plain("phenol", 8)]
    #[case::short_escaped("\\\"", 6)]
    #[case::plain_64(&"a".repeat(64), 66)]
    #[case::plain_4096(&"a".repeat(4096), 4098)]
    #[case::unicode_4096(&"λ".repeat(2048), 4098)]
    #[case::tab_4096(&format!("{}\t{}", "a".repeat(2048), "a".repeat(2047)), 4099)]
    #[case::lf_4096(&"abc\n".repeat(1024), 5122)]
    fn test_display_string_len(#[case] s: &str, #[case] expected: usize) {
        assert_eq!(display_string_len(s), expected);
        assert_eq!(Edn::string(s).to_string().len(), expected);
    }

    #[rstest]
    #[case::nil("nil", 100, Some(3))]
    #[case::nil_zero_limit("nil", 0, Some(3))]
    #[case::bool_true("true", 100, Some(4))]
    #[case::bool_false("false", 100, Some(5))]
    #[case::int("123", 100, Some(3))]
    #[case::float("1.5", 100, Some(3))]
    #[case::char_a("\\a", 100, Some(2))]
    #[case::string(r#""hi""#, 100, Some(4))]
    #[case::keyword(":foo", 100, Some(4))]
    #[case::symbol("bar", 100, Some(3))]
    #[case::tagged(r#"#app/time "2026-04-08T00:00:00Z""#, 100, Some(32))]
    #[case::set("#{1 2 3}", 100, Some(8))]
    #[case::limit("[1 2 3 4 5 6 7 8 9 10]", 5, None)]
    fn test_compact_len(
        #[case] input: &str,
        #[case] limit: usize,
        #[case] expected: Option<usize>,
    ) {
        let edn = read_string(input).unwrap();
        assert_eq!(compact_len(&edn, &FormatConfig::default(), limit), expected);
    }
}
