//! Ordered pairs of EDN forms with and without a token boundary.

use rstest::{fixture, rstest};
use umol_edn::{read_all, Edn, EdnError, EdnMap, EdnSet, ParseError};

#[fixture]
fn forms() -> [(&'static str, Edn<'static>); 12] {
    [
        ("2", Edn::Int(2)),
        ("-3.5", Edn::Float(-3.5)),
        ("λ", Edn::symbol("λ")),
        (":k", Edn::keyword("k")),
        (r#""é""#, Edn::string("é")),
        (r"\]", Edn::Char(']')),
        (r"\space", Edn::Char(' ')),
        (r"\u03B1", Edn::Char('α')),
        ("(2)", Edn::List(vec![Edn::Int(2)].into())),
        (r"[\]]", Edn::Vector(vec![Edn::Char(']')].into())),
        (
            "{2 λ}",
            Edn::Map(EdnMap::from_iter([(Edn::Int(2), Edn::symbol("λ"))])),
        ),
        ("#{}", Edn::Set(EdnSet::new())),
    ]
}

#[rstest]
#[case::adjacent("")]
#[case::space(" ")]
#[case::comma(",")]
#[case::thin_space("\u{2009}")]
#[case::cr(";é\r")]
#[case::lf(";é\n")]
#[case::crlf(";é\r\n")]
#[case::discard(" #_[]")]
#[case::attached_discard("#_[]")]
#[case::nested_discard(" #_ #_ 1 {}")]
fn test_read_all_boundaries(forms: [(&str, Edn<'_>); 12], #[case] gap: &str) {
    for (left, first) in &forms {
        for (right, second) in &forms {
            let input = format!("{left}{gap}{right}");
            let actual = read_all(&input);
            let expected: &[Edn<'_>] = match (gap, *left, *right) {
                ("", "2", "2") => &[Edn::Int(22)],
                ("", "-3.5", "2") => &[Edn::Float(-3.52)],
                ("", "2" | "-3.5", "-3.5" | "λ" | ":k" | "#{}") | ("#_[]", "2" | "-3.5", _) => {
                    assert!(
                        matches!(
                            actual,
                            Err(EdnError::Parse(ParseError::InvalidNumber { .. }))
                        ),
                        "{input:?} gave {actual:?}"
                    );
                    continue;
                }
                ("", "λ", "2") => &[Edn::symbol("λ2")],
                ("", "λ", "-3.5") => &[Edn::symbol("λ-3.5")],
                ("", "λ", "λ") => &[Edn::symbol("λλ")],
                ("", "λ", ":k") => &[Edn::symbol("λ:k")],
                ("", "λ", "#{}") => &[Edn::symbol("λ#"), Edn::Map(EdnMap::new())],
                ("", ":k", "2") => &[Edn::keyword("k2")],
                ("", ":k", "-3.5") => &[Edn::keyword("k-3.5")],
                ("", ":k", "λ") => &[Edn::keyword("kλ")],
                ("", ":k", ":k") => &[Edn::keyword("k:k")],
                ("", ":k", "#{}") => &[Edn::keyword("k#"), Edn::Map(EdnMap::new())],
                ("#_[]", "λ", _) => &[
                    Edn::symbol("λ#_"),
                    Edn::Vector(vec![].into()),
                    second.clone(),
                ],
                ("#_[]", ":k", _) => &[
                    Edn::keyword("k#_"),
                    Edn::Vector(vec![].into()),
                    second.clone(),
                ],
                ("", r"\]" | r"\space" | r"\u03B1", "2" | "-3.5" | "λ" | ":k" | "#{}")
                | ("#_[]", r"\]" | r"\space" | r"\u03B1", _) => {
                    assert!(
                        matches!(
                            actual,
                            Err(EdnError::Parse(ParseError::InvalidCharLiteral { .. }))
                        ),
                        "{input:?} gave {actual:?}"
                    );
                    continue;
                }
                _ => &[first.clone(), second.clone()],
            };
            let values = actual.unwrap_or_else(|error| panic!("{input:?} gave {error}"));
            assert_eq!(values, expected, "{input:?}");
            for (value, token) in values.iter().zip(expected) {
                assert_eq!(value.kind(), token.kind(), "{input:?}");
            }
        }
    }
}
