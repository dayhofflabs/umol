//! Native readers recover the same Rust value from a tree, text or a shared cursor.
//! Build well-formed EDN alongside the expected nested sequences and derived values.
//! Read each form twice on one cursor, before another value and before a closer.

use std::fmt::Debug;

use proptest::prelude::*;
use proptest::test_runner::TestCaseResult;
use umol_edn::{read_string, EdnStreamDeserializer, FromEdn};

const GAPS: &[&str] = &[" ", ",", "\u{2009}", ";λ\r\n", " #_ [3] ", " #_ #_ 1 2 "];
const DELIMITERS: &[(char, char)] = &[('[', ']'), ('(', ')')];

fn assert_from_edn<T>(input: &str, expected: &T) -> TestCaseResult
where
    T: for<'de> FromEdn<'de> + Debug + PartialEq,
{
    let tree = read_string(input).unwrap();
    let from_tree = T::from_edn(&tree);
    let from_text = T::from_edn_str(input);
    prop_assert_eq!(from_tree.as_ref(), Ok(expected), "{:?}", input);
    prop_assert_eq!(from_text.as_ref(), Ok(expected), "{:?}", input);

    let text = format!("[{input} :next {input}]");
    let mut stream = EdnStreamDeserializer::new(&text);
    stream.consume_byte(b'[').unwrap();
    let first = T::from_edn_stream(&mut stream);
    prop_assert_eq!(first.as_ref(), Ok(expected), "{:?}", text);
    prop_assert_eq!(stream.read_keyword_name(), Ok("next"));
    let last = T::from_edn_stream(&mut stream);
    prop_assert_eq!(last.as_ref(), Ok(expected), "{:?}", text);
    prop_assert_eq!(stream.consume_byte(b']'), Ok(()));
    prop_assert_eq!(stream.expect_eof(), Ok(()));
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[test]
    fn test_vec_from_edn_stream(
        values in prop::collection::vec((any::<bool>(), prop::option::of(any::<[i64; 2]>())), 0..=6),
        delimiters in prop::array::uniform3(prop::sample::select(DELIMITERS)),
        gaps in prop::array::uniform3(prop::sample::select(GAPS)),
    ) {
        let [(start, end), (left, right), (open, close)] = delimiters;
        let [between, tuple, array] = gaps;
        let items = values.iter().map(|(flag, pair)| {
            let pair = match pair {
                Some([x, y]) => format!("{open}{x}{array}{y}{close}"),
                None => "nil".to_owned(),
            };
            format!("{left}{flag}{tuple}{pair}{right}")
        }).collect::<Vec<_>>();
        let input = format!("{start}{between}{}{between}{end}", items.join(between));
        assert_from_edn(&input, &values)?;
    }
}

#[cfg(feature = "macros")]
mod derives {
    use proptest::prelude::*;
    use umol_edn::FromEdn;

    use super::{assert_from_edn, GAPS};

    #[derive(Debug, PartialEq, FromEdn)]
    enum Value {
        Empty,
        Count(i64),
        Pair(i64, i64),
        Named { x: i64, y: i64 },
    }

    fn variant_strategy() -> impl Strategy<Value = (Value, String)> {
        prop_oneof![
            prop::sample::select(vec![":empty", r#""empty""#, "{:empty nil}"])
                .prop_map(|text| (Value::Empty, text.to_owned())),
            any::<i64>().prop_map(|n| (Value::Count(n), format!("{{:count {n}}}"))),
            (any::<i64>(), any::<i64>(), prop::sample::select(GAPS))
                .prop_map(|(x, y, gap)| (Value::Pair(x, y), format!("{{:pair [{x}{gap}{y}]}}"))),
            (any::<i64>(), any::<i64>(), prop::sample::select(GAPS)).prop_map(|(x, y, gap)| (
                Value::Named { x, y },
                format!("{{:named {{:y {y}{gap}:extra [1]{gap}:x {x}}}}}"),
            )),
        ]
    }

    #[derive(Debug, PartialEq, FromEdn)]
    struct Record {
        id: i64,
        value: Value,
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(1000))]

        #[test]
        fn test_value_from_edn_stream((value, input) in variant_strategy()) {
            assert_from_edn(&input, &value)?;
        }

        #[test]
        fn test_record_from_edn_stream(
            id in any::<i64>(),
            (value, text) in variant_strategy(),
            reverse in any::<bool>(),
            ignored in prop::option::of(prop::sample::select(vec![
                ":extra [3]", r#""id" 5"#, "[1] {:value #{2}}",
            ])),
            position in 0..=2usize,
            gap in prop::sample::select(GAPS),
        ) {
            let mut fields = vec![format!(":id{gap}{id}"), format!(":value{gap}{text}")];
            if reverse {
                fields.reverse();
            }
            if let Some(entry) = ignored {
                fields.insert(position, entry.to_owned());
            }
            let input = format!("{{{gap}{}{gap}}}", fields.join(gap));
            assert_from_edn(&input, &Record { id, value })?;
        }
    }
}
