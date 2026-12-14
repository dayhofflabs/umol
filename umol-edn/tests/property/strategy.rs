//! Generate readable EDN trees and identifier spellings for the reader,
//! writer and comparison properties. Only enabled built-in tags occur in
//! trees. Generated user tags always have a namespace.

use std::borrow::Cow;
use std::iter;

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
#[cfg(feature = "jiff")]
use jiff::Timestamp;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;
use proptest::num::f64::{NEGATIVE, NORMAL, POSITIVE, SUBNORMAL, ZERO};
use proptest::prelude::*;
use proptest::strategy::Union;
#[cfg(feature = "jiff")]
use umol_edn::inst_to_edn;
#[cfg(feature = "bignum")]
use umol_edn::serde::EdnBigDecimal;
#[cfg(feature = "uuid")]
use umol_edn::uuid_to_edn;
use umol_edn::{Edn, EdnKeyword, EdnMap, EdnSeq, EdnSet, EdnSymbol};
#[cfg(feature = "uuid")]
use uuid::Uuid;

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

pub(super) fn symbol_name_strategy() -> impl Strategy<Value = String> {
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
        // Printable ASCII.
        "[ -~]{0,20}",
        // Mix escape characters with printable ASCII and arbitrary Unicode.
        prop::collection::vec(
            prop_oneof![
                Just('"'),
                Just('\\'),
                Just('\n'),
                Just('\r'),
                Just('\t'),
                (0x20u32..0x7Fu32).prop_filter_map("printable", char::from_u32),
                any::<char>(),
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

#[cfg(feature = "bignum")]
fn big_integer_strategy() -> impl Strategy<Value = BigInt> {
    prop::collection::vec(any::<u8>(), 0..=32)
        .prop_map(|bytes| BigInt::from_signed_bytes_be(&bytes))
}

#[cfg(feature = "bignum")]
pub(super) fn decimal_strategy() -> impl Strategy<Value = BigDecimal> {
    (big_integer_strategy(), -32i64..=64)
        .prop_map(|(coefficient, scale)| BigDecimal::new(coefficient, scale))
}

#[cfg(feature = "jiff")]
fn inst_strategy() -> impl Strategy<Value = Edn<'static>> {
    let first = "0000-01-01T00:00:00Z".parse::<Timestamp>().unwrap();
    (first.as_nanosecond()..=Timestamp::MAX.as_nanosecond()).prop_map(|nanos| {
        let instant = Timestamp::from_nanosecond(nanos).unwrap();
        inst_to_edn(&instant).unwrap()
    })
}

fn edn_leaf() -> impl Strategy<Value = Edn<'static>> {
    let floats = prop_oneof![
        3 => POSITIVE | NEGATIVE | NORMAL | SUBNORMAL | ZERO,
        1 => -1e15f64..1e15f64,
    ];
    Union::new(vec![
        Just(Edn::Nil).boxed(),
        any::<bool>().prop_map(Edn::Bool).boxed(),
        any::<i64>().prop_map(Edn::Int).boxed(),
        floats.prop_map(Edn::Float).boxed(),
        #[cfg(feature = "bignum")]
        big_integer_strategy().prop_map(Edn::BigInt).boxed(),
        #[cfg(feature = "bignum")]
        decimal_strategy()
            .prop_map(|d| Edn::BigDecimal(EdnBigDecimal::new(d)))
            .boxed(),
        // Printable ASCII.
        (0x21u32..0x7Fu32)
            .prop_filter_map("valid char", char::from_u32)
            .prop_map(Edn::Char)
            .boxed(),
        // Named characters.
        prop::sample::select(&['\n', '\r', ' ', '\t'][..])
            .prop_map(Edn::Char)
            .boxed(),
        // All Unicode scalar values, including whitespace and supplementary characters.
        any::<char>().prop_map(Edn::Char).boxed(),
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
            .prop_map(Edn::Char)
            .boxed(),
        string_strategy()
            .prop_map(|s| Edn::Str(Cow::Owned(s)))
            .boxed(),
        symbol_name_strategy()
            .prop_map(|s| Edn::Keyword(EdnKeyword::owned(s)))
            .boxed(),
        symbol_name_strategy()
            .prop_filter("not a reserved word", |s| {
                s != "nil" && s != "true" && s != "false"
            })
            .prop_map(|s| Edn::Symbol(EdnSymbol::owned(s)))
            .boxed(),
        // Lone slash symbol.
        Just(Edn::Symbol(EdnSymbol::owned("/".to_string()))).boxed(),
        #[cfg(feature = "jiff")]
        inst_strategy().boxed(),
        #[cfg(feature = "uuid")]
        any::<u128>()
            .prop_map(|bits| uuid_to_edn(&Uuid::from_u128(bits)))
            .boxed(),
    ])
}

pub(super) fn edn_strategy() -> impl Strategy<Value = Edn<'static>> {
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
