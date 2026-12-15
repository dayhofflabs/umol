//! Derived readers accept EDN separators, comments and discards between tokens.

use rstest::{fixture, rstest};
use umol_edn::{read_string, FromEdn};

#[fixture]
fn gaps() -> impl Iterator<Item = String> {
    let separators: [char; 26] = [
        '\t', '\n', '\u{000B}', '\u{000C}', '\r', ' ', ',', '\u{0085}', '\u{00A0}', '\u{1680}',
        '\u{2000}', '\u{2001}', '\u{2002}', '\u{2003}', '\u{2004}', '\u{2005}', '\u{2006}',
        '\u{2007}', '\u{2008}', '\u{2009}', '\u{200A}', '\u{2028}', '\u{2029}', '\u{202F}',
        '\u{205F}', '\u{3000}',
    ];
    separators.into_iter().flat_map(|sep| {
        [
            sep.to_string(),
            format!("{sep};λ\r{sep}"),
            format!("{sep};λ\n{sep}"),
            format!("{sep};λ\r\n{sep}"),
            format!("{sep}#_ #_ 1 2{sep}"),
            format!(r#"{sep}#_ #inst "1985-04-12T23:20:50.52Z"{sep}"#),
        ]
    })
}

#[derive(Debug, PartialEq, FromEdn)]
struct Record {
    n: i64,
}

#[rstest]
#[case::scalar(":other 1")]
#[case::unicode(r#":λ "é""#)]
#[case::structured("[3] {:item #{7}}")]
fn test_record_from_edn_str_whitespace(gaps: impl Iterator<Item = String>, #[case] ignored: &str) {
    let expected = Record { n: 3 };
    for gap in gaps {
        let input = ["{", ignored, ":n", "3", "}"].join(&gap);
        let tree = read_string(&input).unwrap();
        assert_eq!(Record::from_edn(&tree).as_ref(), Ok(&expected), "{input:?}");
        assert_eq!(
            Record::from_edn_str(&input).as_ref(),
            Ok(&expected),
            "{input:?}"
        );
    }
}

#[derive(Debug, PartialEq, FromEdn)]
enum Value {
    Empty,
    Count(i64),
    Pair(i64, i64),
    Named { n: i64 },
}

#[rstest]
#[case::keyword(&[":empty"], Value::Empty)]
#[case::string(&[r#""empty""#], Value::Empty)]
#[case::map(&["{", ":empty", "nil", "}"], Value::Empty)]
#[case::newtype(&["{", ":count", "7", "}"], Value::Count(7))]
#[case::tuple(&["{", ":pair", "[", "3", "5", "]", "}"], Value::Pair(3, 5))]
#[case::named(&["{", ":named", "{", ":n", "3", "}", "}"], Value::Named { n: 3 })]
fn test_value_from_edn_str_whitespace(
    gaps: impl Iterator<Item = String>,
    #[case] tokens: &[&str],
    #[case] expected: Value,
) {
    for gap in gaps {
        let input = format!("{gap}{}{gap}", tokens.join(&gap));
        let tree = read_string(&input).unwrap();
        assert_eq!(Value::from_edn(&tree).as_ref(), Ok(&expected), "{input:?}");
        assert_eq!(
            Value::from_edn_str(&input).as_ref(),
            Ok(&expected),
            "{input:?}"
        );
    }
}
