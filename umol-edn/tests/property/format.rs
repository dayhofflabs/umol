//! Writers preserve the value and nested sequence variants of readable trees.
//! Display also gives stable text. Configured and Serde writers may emit map
//! entries and set members in different orders.

use proptest::prelude::*;
use proptest::test_runner::TestCaseResult;
#[cfg(feature = "serde")]
use umol_edn::serde::{self, DynEdn};
use umol_edn::{read_string, Edn, FormatConfig};

use super::strategy::edn_strategy;

// Equal trees have equal sequence lengths and one match for each key or member.
fn same_sequence_shape(left: &Edn<'_>, right: &Edn<'_>) -> bool {
    match (left, right) {
        (Edn::List(a), Edn::List(b)) | (Edn::Vector(a), Edn::Vector(b)) => a
            .iter()
            .zip(b.iter())
            .all(|(x, y)| same_sequence_shape(x, y)),
        (Edn::Map(a), Edn::Map(b)) => a.iter().all(|(key, value)| {
            b.iter().any(|(k, v)| {
                key == k && same_sequence_shape(key, k) && same_sequence_shape(value, v)
            })
        }),
        (Edn::Set(a), Edn::Set(b)) => a
            .iter()
            .all(|x| b.iter().any(|y| x == y && same_sequence_shape(x, y))),
        (Edn::Tagged(_, a), Edn::Tagged(_, b)) => same_sequence_shape(a, b),
        _ => left.kind() == right.kind(),
    }
}

fn assert_value_and_shape(expected: &Edn<'_>, actual: &Edn<'_>) -> TestCaseResult {
    prop_assert_eq!(actual, expected);
    prop_assert!(
        same_sequence_shape(expected, actual),
        "expected {:?}, got {:?}",
        expected,
        actual
    );
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[test]
    fn test_edn_fmt_roundtrip(edn in edn_strategy()) {
        let text = edn.to_string();
        let parsed = read_string(&text)?;
        assert_value_and_shape(&edn, &parsed)?;
        prop_assert_eq!(parsed.to_string(), text.as_str());
    }

    #[test]
    fn test_edn_to_string_with_roundtrip(
        edn in edn_strategy(),
        line_width in prop::option::of(0usize..=120),
        indent in prop::sample::select(vec!["", " ", "  ", "\t", "\u{2003}"]),
        newline in prop::sample::select(vec!["\r", "\n", "\r\n"]),
        [commas, compact_maps, compact_seqs, compact_sets, sort_maps, sort_sets] in any::<[bool; 6]>(),
    ) {
        let config = FormatConfig {
            indent: indent.into(),
            newline: newline.into(),
            line_width,
            commas,
            compact_maps,
            compact_seqs,
            compact_sets,
            sort_maps,
            sort_sets,
        };
        let text = edn.to_string_with(&config);
        assert_value_and_shape(&edn, &read_string(&text)?)?;
    }

    #[cfg(feature = "serde")]
    #[test]
    fn test_dyn_edn_serialize_roundtrip(edn in edn_strategy()) {
        let value = DynEdn::new(edn);
        let text = serde::to_string(&value)?;
        let from_text = serde::from_str::<DynEdn>(&text)?;
        assert_value_and_shape(value.as_edn(), from_text.as_edn())?;

        let tree = serde::to_value(&value)?;
        assert_value_and_shape(value.as_edn(), &tree)?;
        let from_tree = serde::from_value::<DynEdn>(tree)?;
        assert_value_and_shape(value.as_edn(), from_tree.as_edn())?;
    }
}
