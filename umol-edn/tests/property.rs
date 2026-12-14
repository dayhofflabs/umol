//! Property-based tests for Edn.
//!
//! Whitespace insertion preserves the value at token boundaries. The vector
//! uses one run around arbitrary integers. The map varies each run independently
//! and checks that the same characters inside a string remain data.
//! The round-trip and ordering properties include Unicode identifiers and
//! qualified names. The keyword readers also receive arbitrary strings.
//! Repeating a displayed value as a map key or set member must locate the
//! second occurrence after any EDN separator.
//! Alongside independent values, equal keys built by reversing insertion
//! order or exchanging lists and vectors exercise hashing and lookup.
//! Copying a generated tree with ToEdn preserves its value and its printed
//! form, which distinguishes lists from vectors even in nested collections.
//! With Jiff, timestamps across its range exercise the UTC year limit and
//! round-trip through EDN text to the same instant. Equivalent offsets
//! preserve the hash and the order relative to a third instant.

#[path = "property/cursor.rs"]
mod cursor;
#[path = "property/native.rs"]
mod native;

use std::borrow::Cow;
use std::cmp::Ordering;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::iter;

#[cfg(feature = "jiff")]
use jiff::Timestamp;
use proptest::prelude::*;
#[cfg(feature = "jiff")]
use umol_edn::serde::EdnTagged;
#[cfg(feature = "jiff")]
use umol_edn::{inst_to_edn, FromEdn};
use umol_edn::{
    read_string, Edn, EdnError, EdnKeyRef, EdnKeyword, EdnMap, EdnSeq, EdnSet,
    EdnStreamDeserializer, EdnSymbol, ParseError, ToEdn,
};

const WHITESPACE: &str =
    r"[\u0009-\u000D ,\u0085\u00A0\u1680\u2000-\u200A\u2028\u2029\u202F\u205F\u3000]{1,12}";

const LETTERS: &str = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZλΔǅʰ例क𐐀";
const PUNCTUATION: &str = ".*+!-_?$%&=<>";
const NUMBERS: &str = "0123456789٢Ⅳ₂½";
const MARKS: &str = "\u{301}\u{93f}";

fn component_strategy(initials: &str) -> impl Strategy<Value = String> {
    let rest = format!("{LETTERS}{PUNCTUATION}#:{NUMBERS}{MARKS}");
    (
        prop::sample::select(initials.chars().collect::<Vec<_>>()),
        prop::collection::vec(prop::sample::select(rest.chars().collect::<Vec<_>>()), 0..6),
    )
        .prop_filter("no number after an initial sign or dot", |(first, rest)| {
            !matches!(first, '+' | '-' | '.') || rest.first().is_none_or(|c| !NUMBERS.contains(*c))
        })
        .prop_map(|(first, rest)| iter::once(first).chain(rest).collect())
}

fn symbol_name_strategy() -> impl Strategy<Value = String> {
    let initials = format!("{LETTERS}{PUNCTUATION}");
    prop_oneof![
        9 => component_strategy(&initials),
        1 => (component_strategy(&initials), component_strategy(&initials))
            .prop_map(|(ns, name)| format!("{ns}/{name}")),
    ]
}

fn tag_strategy() -> impl Strategy<Value = String> {
    (
        component_strategy(LETTERS),
        component_strategy(&format!("{LETTERS}{PUNCTUATION}")),
    )
        .prop_map(|(ns, name)| format!("{ns}/{name}"))
}

fn string_strategy() -> impl Strategy<Value = String> {
    prop_oneof![
        // ASCII without escape-worthy characters.
        "[ -~]{0,20}",
        // Strings containing characters that require escaping.
        prop::collection::vec(
            prop_oneof![
                Just('"'),
                Just('\\'),
                Just('\n'),
                Just('\r'),
                Just('\t'),
                (0x20u32..0x7Fu32).prop_filter_map("printable", char::from_u32),
            ],
            1..15,
        )
        .prop_map(|chars| chars.into_iter().collect::<String>()),
        // Non-ASCII Unicode strings.
        prop::collection::vec(
            prop_oneof![
                Just('\u{00E9}'),  // é
                Just('\u{03B1}'),  // α
                Just('\u{4E16}'),  // 世
                Just('\u{1F600}'), // 😀
                (0x80u32..0x800u32).prop_filter_map("valid", char::from_u32),
            ],
            1..10,
        )
        .prop_map(|chars| chars.into_iter().collect::<String>()),
    ]
}

fn edn_leaf() -> impl Strategy<Value = Edn<'static>> {
    prop_oneof![
        Just(Edn::Nil),
        any::<bool>().prop_map(Edn::Bool),
        any::<i64>().prop_map(Edn::Int),
        (-1e15f64..1e15f64).prop_map(Edn::Float),
        // Printable ASCII.
        (0x21u32..0x7Fu32)
            .prop_filter_map("valid char", char::from_u32)
            .prop_map(Edn::Char),
        // Named characters.
        prop::sample::select(&['\n', '\r', ' ', '\t'][..]).prop_map(Edn::Char),
        // All Unicode scalar values, including whitespace and supplementary characters.
        any::<char>().prop_map(Edn::Char),
        // Control chars rendered as \uXXXX.
        (1u32..0x20u32)
            .prop_filter_map("not named", |cp| {
                let c = char::from_u32(cp)?;
                if matches!(c, '\n' | '\r' | '\t') {
                    None
                } else {
                    Some(c)
                }
            })
            .prop_map(Edn::Char),
        string_strategy().prop_map(|s| Edn::Str(Cow::Owned(s))),
        symbol_name_strategy().prop_map(|s| Edn::Keyword(EdnKeyword::owned(s))),
        symbol_name_strategy()
            .prop_filter("not a reserved word", |s| {
                s != "nil" && s != "true" && s != "false"
            })
            .prop_map(|s| Edn::Symbol(EdnSymbol::owned(s))),
        // Lone slash symbol.
        Just(Edn::Symbol(EdnSymbol::owned("/".to_string()))),
    ]
}

fn edn_strategy() -> impl Strategy<Value = Edn<'static>> {
    edn_leaf().prop_recursive(
        4,  // depth
        64, // max nodes
        8,  // items per collection
        |inner| {
            prop_oneof![
                prop::collection::vec(inner.clone(), 0..8).prop_map(|v| Edn::List(EdnSeq::from(v))),
                prop::collection::vec(inner.clone(), 0..8)
                    .prop_map(|v| Edn::Vector(EdnSeq::from(v))),
                prop::collection::vec((inner.clone(), inner.clone()), 0..4).prop_map(|pairs| {
                    let mut m = EdnMap::with_capacity(pairs.len());
                    for (k, v) in pairs {
                        m.insert(k, v);
                    }
                    Edn::Map(m)
                }),
                prop::collection::vec(inner.clone(), 0..6).prop_map(|items| {
                    let mut s = EdnSet::new();
                    for item in items {
                        s.insert(item);
                    }
                    Edn::Set(s)
                }),
                (tag_strategy(), inner)
                    .prop_map(|(tag, val)| { Edn::Tagged(Cow::Owned(tag), Box::new(val)) }),
            ]
        },
    )
}

fn hash_of(v: &Edn<'_>) -> u64 {
    let mut h = DefaultHasher::new();
    v.hash(&mut h);
    h.finish()
}

// Compare collections recursively. Scalar and cross-kind comparisons delegate to Edn.
fn recursive_cmp(left: &Edn<'_>, right: &Edn<'_>) -> Ordering {
    match (left, right) {
        (Edn::List(a) | Edn::Vector(a), Edn::List(b) | Edn::Vector(b)) => {
            sequence_cmp(a.iter(), b.iter())
        }
        (Edn::Map(a), Edn::Map(b)) => {
            let mut a: Vec<_> = a.iter().collect();
            let mut b: Vec<_> = b.iter().collect();
            let compare = |a: &(&Edn<'_>, &Edn<'_>), b: &(&Edn<'_>, &Edn<'_>)| {
                recursive_cmp(a.0, b.0).then_with(|| recursive_cmp(a.1, b.1))
            };
            a.sort_by(compare);
            b.sort_by(compare);
            sequence_cmp(
                a.into_iter().flat_map(|(key, value)| [key, value]),
                b.into_iter().flat_map(|(key, value)| [key, value]),
            )
        }
        (Edn::Set(a), Edn::Set(b)) => {
            let mut a: Vec<_> = a.iter().collect();
            let mut b: Vec<_> = b.iter().collect();
            a.sort_by(|a, b| recursive_cmp(a, b));
            b.sort_by(|a, b| recursive_cmp(a, b));
            sequence_cmp(a, b)
        }
        (Edn::Tagged(a_tag, a), Edn::Tagged(b_tag, b)) => {
            a_tag.cmp(b_tag).then_with(|| recursive_cmp(a, b))
        }
        _ => left.cmp(right),
    }
}

fn sequence_cmp<'a>(
    left: impl IntoIterator<Item = &'a Edn<'a>>,
    right: impl IntoIterator<Item = &'a Edn<'a>>,
) -> Ordering {
    let mut left = left.into_iter();
    let mut right = right.into_iter();
    loop {
        match (left.next(), right.next()) {
            (Some(a), Some(b)) => match recursive_cmp(a, b) {
                Ordering::Equal => {}
                order => return order,
            },
            (Some(_), None) => return Ordering::Greater,
            (None, Some(_)) => return Ordering::Less,
            (None, None) => return Ordering::Equal,
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[cfg(feature = "jiff")]
    #[test]
    fn test_inst_to_edn_roundtrip(
        nanos in Timestamp::MIN.as_nanosecond()..=Timestamp::MAX.as_nanosecond(),
    ) {
        let timestamp = Timestamp::from_nanosecond(nanos).unwrap();
        let first = "0000-01-01T00:00:00Z".parse::<Timestamp>().unwrap();
        let value = inst_to_edn(&timestamp);
        prop_assert_eq!(value.is_some(), timestamp >= first);
        if let Some(value) = value {
            let tagged = EdnTagged::<String>::from_edn_str(&value.to_string()).unwrap();
            prop_assert_eq!(tagged.tag, "inst");
            prop_assert!(tagged.value.ends_with('Z'));
            prop_assert_eq!(tagged.value.parse::<Timestamp>().unwrap(), timestamp);
        }
    }

    /// Inserting EDN whitespace between tokens preserves values in both reader paths.
    #[test]
    fn test_read_string_whitespace(
        first in any::<i64>(),
        second in any::<i64>(),
        whitespace in WHITESPACE,
    ) {
        let input = format!("{whitespace}[{first}{whitespace}{second}]{whitespace}");
        let value = read_string(&input).unwrap();
        prop_assert_eq!(value.as_vector().unwrap(), [Edn::Int(first), Edn::Int(second)]);
        let mut reader = EdnStreamDeserializer::new(&input);
        reader.consume_byte(b'[').unwrap();
        prop_assert_eq!(reader.read_i64().unwrap(), first);
        prop_assert_eq!(reader.read_i64().unwrap(), second);
        reader.consume_byte(b']').unwrap();
        reader.expect_eof().unwrap();
    }

    #[test]
    fn test_read_string_map_whitespace(runs in prop::array::uniform7(WHITESPACE)) {
        let [open, key, contents, between, tag, payload, close] = runs;
        let tagged = format!(r"#ex/mark{payload}\space");
        let input = format!(r#"{{{open}:text{key}"{contents}"{between}:mark{tag}{tagged}{close}}}"#);
        let expected = Edn::Map(EdnMap::from_iter([
            (Edn::keyword("text"), Edn::string(&contents)),
            (Edn::keyword("mark"), Edn::Tagged("ex/mark".into(), Box::new(Edn::Char(' ')))),
        ]));
        prop_assert_eq!(read_string(&input).unwrap(), expected);

        let mut reader = EdnStreamDeserializer::new(&input);
        reader.consume_byte(b'{').unwrap();
        prop_assert_eq!(reader.read_keyword_name().unwrap(), "text");
        prop_assert_eq!(reader.read_string().unwrap(), contents);
        prop_assert_eq!(reader.read_keyword_name().unwrap(), "mark");
        prop_assert_eq!(reader.read_value_slice().unwrap(), tagged);
        reader.consume_byte(b'}').unwrap();
        reader.expect_eof().unwrap();
    }

    /// Keyword readers accept the same complete input and preserve the same name as tree parsing.
    #[test]
    fn test_edn_stream_deserializer_read_keyword_name_parity(
        name in prop_oneof![
            symbol_name_strategy(),
            "[0-9][a-zA-Z0-9/_-]{0,20}",
            any::<String>(),
        ],
    ) {
        let input = format!(":{name}");
        let tree = read_string(&input).ok().and_then(|value| match value {
            Edn::Keyword(keyword) => Some(keyword.as_str().to_owned()),
            _ => None,
        });
        let mut reader = EdnStreamDeserializer::new(&input);
        let keyword = reader.read_keyword_name()
            .and_then(|name| reader.expect_eof().map(|()| name))
            .ok();
        let mut reader = EdnStreamDeserializer::new(&input);
        let string_or_keyword = reader.read_string_or_keyword()
            .and_then(|name| reader.expect_eof().map(|()| name.into_owned()))
            .ok();
        prop_assert_eq!(keyword, tree.as_deref());
        prop_assert_eq!(&string_or_keyword, &tree);
    }

    #[test]
    fn test_edn_to_edn(edn in edn_strategy()) {
        let copy = edn.to_edn();
        prop_assert_eq!(&copy, &edn);
        prop_assert_eq!(copy.to_string(), edn.to_string());
    }

    #[test]
    fn test_edn_fmt_roundtrip(edn in edn_strategy()) {
        let displayed = edn.to_string();
        let reparsed = read_string(&displayed)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, displayed)))?;
        prop_assert_eq!(edn, reparsed);
    }

    #[test]
    fn test_read_string_duplicates(value in edn_strategy(), sep in WHITESPACE) {
        let text = value.to_string();
        let set = format!("#{{{text}{sep}{text}}}");
        let map = format!("{{{text} 1{sep}{text} 2}}");
        prop_assert_eq!(
            read_string(&set),
            Err(EdnError::Parse(ParseError::DuplicateSetMember { offset: 2 + text.len() + sep.len() }))
        );
        prop_assert_eq!(
            read_string(&map),
            Err(EdnError::Parse(ParseError::DuplicateKey { offset: 3 + text.len() + sep.len() }))
        );
    }

    #[test]
    fn test_edn_hash(a in edn_strategy(), b in edn_strategy()) {
        if a == b {
            prop_assert_eq!(hash_of(&a), hash_of(&b));
        }
    }

    #[test]
    fn test_edn_hash_collections(values in prop::collection::vec(edn_strategy(), 2..=4)) {
        // Indices keep the keys and members distinct even when values repeat.
        let entries = values.iter().enumerate().map(|(i, v)| (Edn::Int(i as i64), v.clone()));
        let map = Edn::Map(entries.clone().collect());
        let reversed_map = Edn::Map(entries.clone().rev().collect());
        let members = entries.map(|(i, v)| EdnSeq::from(vec![i, v]));
        let set = Edn::Set(members.clone().map(Edn::List).collect());
        let reversed_set = Edn::Set(members.rev().map(Edn::Vector).collect());
        let sequence = EdnSeq::from(values);

        for (key, query) in [
            (map, reversed_map),
            (set, reversed_set),
            (Edn::List(sequence.clone()), Edn::Vector(sequence)),
        ] {
            prop_assert_eq!(&key, &query);
            prop_assert_eq!(hash_of(&key), hash_of(&query));
            let mut index = EdnMap::new();
            index.insert(key, Edn::Int(7));
            prop_assert_eq!(index.get(&query), Some(&Edn::Int(7)));
            prop_assert_eq!(index.get_ref(EdnKeyRef::from(&query)), Some(&Edn::Int(7)));
        }
    }

    #[test]
    fn test_edn_eq_reflexivity(edn in edn_strategy()) {
        prop_assert!(edn == edn);
    }

    #[test]
    fn test_edn_cmp(a in edn_strategy(), b in edn_strategy()) {
        let order = a.cmp(&b);
        prop_assert_eq!(order, recursive_cmp(&a, &b));
        prop_assert_eq!(order, b.cmp(&a).reverse());
        prop_assert_eq!(order == Ordering::Equal, a == b);
    }

    #[cfg(feature = "jiff")]
    #[test]
    fn test_edn_cmp_inst(offset in 1u8..24, minute in 0u8..60, other in 0u8..60) {
        let forms = [
            format!(r#"#inst "2026-02-01T00:{minute:02}:00Z""#),
            format!(r#"#inst "2026-02-01T{offset:02}:{minute:02}:00+{offset:02}:00""#),
            format!(r#"#inst "2026-02-01T00:{other:02}:00Z""#),
        ];
        let [a, b, c] = forms.each_ref().map(|s| read_string(s).unwrap());
        prop_assert_eq!(&a, &b);
        prop_assert_eq!(hash_of(&a), hash_of(&b));
        prop_assert_eq!(a.cmp(&b), Ordering::Equal);
        prop_assert_eq!(a.cmp(&c), minute.cmp(&other));
        prop_assert_eq!(b.cmp(&c), minute.cmp(&other));
    }

    #[test]
    fn test_edn_cmp_transitivity(a in edn_strategy(), b in edn_strategy(), c in edn_strategy()) {
        if a <= b && b <= c {
            prop_assert!(a <= c);
        }
    }

    #[test]
    fn test_edn_fmt_readability(edn in edn_strategy()) {
        let displayed = edn.to_string();
        read_string(&displayed)
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, displayed)))?;
    }

    #[test]
    fn test_edn_fmt_stability(edn in edn_strategy()) {
        let d1 = edn.to_string();
        let p1 = read_string(&d1)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, d1)))?;
        let d2 = p1.to_string();
        let p2 = read_string(&d2)
            .map(|v| v.into_owned())
            .map_err(|e| TestCaseError::fail(format!("{}: {}", e, d2)))?;
        prop_assert_eq!(p1, p2);
        prop_assert_eq!(d1, d2);
    }
}
