//! Display implementation for Edn values (compact EDN format).

use std::fmt;

use crate::collections::sort_by_edn;
use crate::edn::Edn;
use crate::parser::{is_ws, scan_identifier, IdentifierKind};

impl fmt::Display for Edn<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Edn::Nil => write!(f, "nil"),
            Edn::Bool(true) => write!(f, "true"),
            Edn::Bool(false) => write!(f, "false"),
            Edn::Int(n) => write!(f, "{n}"),
            #[cfg(feature = "bignum")]
            Edn::BigInt(n) => write!(f, "{n}N"),
            Edn::Float(v) => format_float(f, *v),
            #[cfg(feature = "bignum")]
            Edn::BigDecimal(d) => write!(f, "{d}M"),
            Edn::Char(c) => format_char(f, *c),
            Edn::Str(s) => format_string(f, s),
            Edn::Keyword(k) => write!(f, "{k}"),
            Edn::Symbol(s) => write!(f, "{s}"),
            Edn::List(items) => format_seq(f, "(", ")", items),
            Edn::Vector(items) => format_seq(f, "[", "]", items),
            Edn::Map(m) => {
                write!(f, "{{")?;
                let mut entries: Vec<_> = m.iter().collect();
                sort_by_edn(&mut entries, |(key, _)| *key);
                for (i, (k, v)) in entries.iter().enumerate() {
                    if i > 0 {
                        write!(f, " ")?;
                    }
                    write!(f, "{k} {v}")?;
                }
                write!(f, "}}")
            }
            Edn::Set(s) => {
                write!(f, "#{{")?;
                let mut elems: Vec<_> = s.iter().collect();
                sort_by_edn(&mut elems, |item| *item);
                for (i, v) in elems.iter().enumerate() {
                    if i > 0 {
                        write!(f, " ")?;
                    }
                    write!(f, "{v}")?;
                }
                write!(f, "}}")
            }
            Edn::Tagged(tag, inner) => {
                if !is_valid_tag(tag) {
                    return Err(fmt::Error);
                }
                write!(f, "#{tag} {inner}")
            }
        }
    }
}

fn is_valid_tag(s: &str) -> bool {
    scan_identifier(s, 0, IdentifierKind::Tag).is_ok_and(|tag| tag.len() == s.len())
}

fn format_float(f: &mut fmt::Formatter<'_>, v: f64) -> fmt::Result {
    if v.is_nan() || !v.is_finite() {
        return Err(fmt::Error);
    }
    let mut buf = zmij::Buffer::new();
    f.write_str(buf.format_finite(v))
}

#[inline]
pub(crate) fn format_char(out: &mut impl fmt::Write, c: char) -> fmt::Result {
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
    write!(f, "\"")?;
    for c in s.chars() {
        match c {
            '"' => write!(f, "\\\"")?,
            '\\' => write!(f, "\\\\")?,
            '\n' => write!(f, "\\n")?,
            '\r' => write!(f, "\\r")?,
            '\t' => write!(f, "\\t")?,
            _ => write!(f, "{c}")?,
        }
    }
    write!(f, "\"")
}

fn format_seq(
    f: &mut fmt::Formatter<'_>,
    open: &str,
    close: &str,
    items: &[Edn<'_>],
) -> fmt::Result {
    write!(f, "{open}")?;
    for (i, item) in items.iter().enumerate() {
        if i > 0 {
            write!(f, " ")?;
        }
        write!(f, "{item}")?;
    }
    write!(f, "{close}")
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::fmt::{self, Write};

    use rstest::rstest;

    use crate::collections::{EdnMap, EdnSet};
    use crate::edn::{Edn, EdnKeyword, EdnSymbol};
    use crate::reader::read_string;

    #[rstest]
    #[case::nil(Edn::Nil, "nil")]
    #[case::bool_true(Edn::Bool(true), "true")]
    #[case::bool_false(Edn::Bool(false), "false")]
    #[case::positive_int(Edn::Int(12), "12")]
    #[case::negative_int(Edn::Int(-1), "-1")]
    #[case::zero(Edn::Int(0), "0")]
    fn test_display_primitives(#[case] edn: Edn<'_>, #[case] expected: &str) {
        assert_eq!(edn.to_string(), expected);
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
    #[case::simple("hello", r#""hello""#)]
    #[case::quotes("with \"quotes\"", r#""with \"quotes\"""#)]
    #[case::newline("line\nbreak", r#""line\nbreak""#)]
    #[case::tab("tab\there", r#""tab\there""#)]
    #[case::backslash("back\\slash", r#""back\\slash""#)]
    fn test_display_string(#[case] s: &str, #[case] expected: &str) {
        assert_eq!(Edn::Str(Cow::Borrowed(s)).to_string(), expected);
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
    fn test_display_seq(#[case] edn: Edn<'_>, #[case] expected: &str) {
        assert_eq!(edn.to_string(), expected);
    }

    #[test]
    fn test_display_map() {
        let mut m = EdnMap::new();
        m.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(1));
        assert_eq!(Edn::Map(m).to_string(), "{:a 1}");
    }

    #[test]
    fn test_display_map_multi() {
        let mut m = EdnMap::new();
        m.insert(Edn::Keyword(EdnKeyword::new("a")), Edn::Int(1));
        m.insert(Edn::Keyword(EdnKeyword::new("b")), Edn::Int(2));
        let s = Edn::Map(m).to_string();
        assert!(s == "{:a 1 :b 2}" || s == "{:b 2 :a 1}");
    }

    #[test]
    fn test_display_map_empty() {
        assert_eq!(Edn::Map(EdnMap::new()).to_string(), "{}");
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
    fn test_display_set() {
        let mut s = EdnSet::new();
        s.insert(Edn::Int(1));
        s.insert(Edn::Int(2));
        let result = Edn::Set(s).to_string();
        assert!(result == "#{1 2}" || result == "#{2 1}");
    }

    #[test]
    fn test_display_set_empty() {
        assert_eq!(Edn::Set(EdnSet::new()).to_string(), "#{}");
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
}
