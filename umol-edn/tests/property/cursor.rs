//! Slicing, skipping and discarding consume one readable form, even when
//! interpreting it would fail. The generated fragments give the expected
//! byte boundaries. Each malformed input differs from a readable one by a
//! single syntax error.

use proptest::prelude::*;
use umol_edn::{read_all, read_string, Edn, EdnError, EdnStreamDeserializer};

const GAPS: &[&str] = &[
    " ",
    ",",
    "\u{2003}",
    ";λ\r",
    ";] #_\n",
    ";λ\u{2028}β\r\n",
    " #_ #_ :a [1] ",
    " #_ #inst 7 ",
];

fn ignored_text_strategy() -> impl Strategy<Value = String> {
    prop::collection::vec(prop::sample::select(GAPS), 0..=3).prop_map(|gaps| gaps.concat())
}

fn readable_form_strategy() -> impl Strategy<Value = String> {
    let atom = prop_oneof![
        any::<i64>().prop_map(|n| n.to_string()),
        prop::sample::select(vec![
            "nil",
            "true",
            ":λ/x#y",
            "a:β",
            r"\]",
            r"\space",
            r#""é\n\";]""#,
            "9223372036854775808",
            "-1e500",
            "1N",
            "2.5M",
        ])
        .prop_map(str::to_owned),
    ];
    atom.prop_recursive(4, 32, 2, |form| {
        prop_oneof![
            (
                prop::sample::select(vec![('(', ')'), ('[', ']'), ('{', '}')]),
                form.clone(),
                prop::sample::select(GAPS),
                form.clone(),
            )
                .prop_map(|((open, close), a, gap, b)| format!("{open}{a}{gap}{b}{close}")),
            form.clone().prop_map(|item| format!("#{{{item} {item}}}")),
            (
                prop::sample::select(vec!["#app/value", "#uuid", "#inst"]),
                prop::sample::select(GAPS),
                form,
            )
                .prop_map(|(tag, gap, payload)| format!("{tag}{gap}{payload}")),
        ]
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[test]
    fn test_edn_stream_deserializer_read_skip_value(
        leading in ignored_text_strategy(),
        form in readable_form_strategy(),
        gap in prop::sample::select(GAPS),
        next in any::<i64>(),
    ) {
        let text = format!("[{leading}{form}{gap}{next}]");
        let mut stream = EdnStreamDeserializer::new(&text);
        stream.consume_byte(b'[').unwrap();
        prop_assert_eq!(stream.read_skip_value(), Ok(()));
        prop_assert_eq!(stream.position(), 1 + leading.len() + form.len());
        prop_assert_eq!(stream.read_i64(), Ok(next));
        prop_assert_eq!(stream.consume_byte(b']'), Ok(()));
    }

    #[test]
    fn test_edn_stream_deserializer_read_value_slice(
        leading in ignored_text_strategy(),
        form in readable_form_strategy(),
        gap in prop::sample::select(GAPS),
        next in any::<i64>(),
    ) {
        let text = format!("{leading}{form}{gap}{next}");
        let mut stream = EdnStreamDeserializer::new(&text);
        prop_assert_eq!(stream.read_value_slice(), Ok(form.as_str()));
        prop_assert_eq!(stream.position(), leading.len() + form.len());
        prop_assert_eq!(stream.read_i64(), Ok(next));
        prop_assert_eq!(stream.expect_eof(), Ok(()));
    }

    #[test]
    fn test_edn_stream_deserializer_read_value_slice_error(
        form in readable_form_strategy(),
        (prefix, suffix, fault) in prop::sample::select(vec![
            ("#app/id #_ ", " nil", ""),
            ("[", " #_ 1]", " #_]"),
            ("[", "]", ")"),
            ("{:x #_ ", " 1}", "}"),
            ("(", r#" "é\n")"#, r#" "é\q")"#),
            ("[", " 1e+2]", " 1e+]"),
        ]),
    ) {
        let valid = format!("{prefix}{form}{suffix}");
        let invalid = format!("{prefix}{form}{fault}");
        let valid_discard = format!("#_ {valid}");
        let invalid_discard = format!("#_ {invalid}");

        prop_assert_eq!(EdnStreamDeserializer::new(&valid).read_value_slice(), Ok(valid.as_str()));
        prop_assert!(EdnStreamDeserializer::new(&invalid).read_value_slice().is_err());
        prop_assert_eq!(EdnStreamDeserializer::new(&valid).read_skip_value(), Ok(()));
        prop_assert!(EdnStreamDeserializer::new(&invalid).read_skip_value().is_err());
        prop_assert_eq!(read_all(&valid_discard), Ok(vec![]));
        prop_assert!(matches!(read_all(&invalid_discard), Err(EdnError::Parse(_))));
    }

    #[test]
    fn test_read_string_discard(
        leading in ignored_text_strategy(),
        form in readable_form_strategy(),
        gap in prop::sample::select(GAPS),
        next in any::<i64>(),
    ) {
        let text = format!("#_ {leading}{form}{gap}{next}");
        prop_assert_eq!(read_string(&text), Ok(Edn::Int(next)));
        let mut stream = EdnStreamDeserializer::new(&text);
        prop_assert_eq!(stream.read_i64(), Ok(next));
        prop_assert_eq!(stream.expect_eof(), Ok(()));
    }
}
