//! Datalog data adapted from the [Datomic query and rule examples],
//! [pull patterns], [transactions], [DataScript queries] and [XTDB 1.x queries].
//!
//! [Datomic query and rule examples]: https://docs.datomic.com/query/query-data-reference.html
//! [pull patterns]: https://docs.datomic.com/query/query-pull.html
//! [transactions]: https://docs.datomic.com/transactions/transaction-data-reference.html
//! [DataScript queries]: https://github.com/tonsky/datascript/blob/master/test/datascript/test/query.cljc
//! [XTDB 1.x queries]: https://v1-docs.xtdb.com/language-reference/1.24.3/datalog-queries/

use std::borrow::Cow;

use rstest::{fixture, rstest};
#[cfg(feature = "serde")]
use umol_edn::serde::{self, DynEdn};
use umol_edn::Edn::{Int, List, Map, Set, Str, Tagged, Vector};
use umol_edn::{
    read_all, read_string, Edn, EdnMap, EdnSet, EdnStreamDeserializer, FormatConfig, Reader,
};
#[cfg(not(feature = "jiff"))]
use umol_edn::{EdnError, ParseError};

const RELATION: &str = r#"[:find ?e :where [?e :artist/name "The Beatles"]]"#;
const SCALAR: &str =
    "[:find (count ?e) . :in $ % :where (known ?e) (not-join [?e] [?e :artist/alias _])]";
const COLLECTION: &str = "[:find [?id ...] :in $ [?id ...] :where [?id :age _]]";
const TUPLE: &str =
    "[:find [?n ?a] :in $db [[?e ?a]] :where [$db ?e :person/name ?n] [(>= ?a 18)]]";
const PULL: &str = "[:find (pull ?e [* {:person/_parent ...}]) :where [?e :person/name _]]";
const RULES: &str = "[[(ancestor ?x ?y) [?x :parent ?y]]
 [(ancestor ?x ?y) [?x :parent ?z] (ancestor ?z ?y)]]";
const MAP_QUERY: &str = "{:find [?e] :in [$ ?attr ?value] :where [[?e ?attr ?value]]}";
const UNPREFIXED: &str = "{:find [n] :where [[p :last-name n]]}";
const AGGREGATE: &str = "{:find [(/ total (count e))] :where [[e :cost total]]}";
const TRANSACTION: &str = r#"[[:db/add "r" :artist/name "River"]]"#;
const RESULTS: &str = r#"#{[1 "A"] [2 "B"]}"#;
const INSTANT: &str =
    r#"[:find ?e :in $ :where [?e :event/start ?d] [(< ?d #inst "2020-12-31T00:00:00Z")]]"#;
const DATALOG: [&str; 12] = [
    RELATION,
    SCALAR,
    COLLECTION,
    TUPLE,
    PULL,
    RULES,
    MAP_QUERY,
    UNPREFIXED,
    AGGREGATE,
    TRANSACTION,
    RESULTS,
    INSTANT,
];

#[fixture]
fn datalog() -> &'static [&'static str] {
    if cfg!(feature = "jiff") {
        &DATALOG
    } else {
        &DATALOG[..11]
    }
}

// EDN equality treats lists and vectors as equal sequences.
fn assert_form(actual: &Edn<'_>, expected: &Edn<'_>) {
    match (actual, expected) {
        (List(a), List(b)) | (Vector(a), Vector(b)) => {
            assert_eq!(a.len(), b.len());
            for (item, expected) in a.iter().zip(b) {
                assert_form(item, expected);
            }
        }
        (Map(a), Map(b)) => {
            assert_eq!(a.len(), b.len());
            for (key, expected) in b {
                assert_form(a.get(key).unwrap(), expected);
            }
        }
        (Set(a), Set(b)) => {
            assert_eq!(a.len(), b.len());
            for expected in b {
                let row = a.iter().find(|row| *row == expected).unwrap();
                assert_form(row, expected);
            }
        }
        (Tagged(tag, payload), Tagged(expected_tag, expected_payload)) => {
            assert_eq!(tag, expected_tag);
            assert_form(payload, expected_payload);
        }
        (Str(a), Str(b)) => {
            assert_eq!(a, b);
            assert_eq!(matches!(a, Cow::Borrowed(_)), matches!(b, Cow::Borrowed(_)));
        }
        _ => {
            assert_eq!(actual.kind(), expected.kind());
            assert_eq!(actual, expected);
        }
    }
}

#[rstest]
#[case::relation(RELATION, Vector(vec![
    Edn::keyword("find"), Edn::symbol("?e"), Edn::keyword("where"),
    Vector(vec![Edn::symbol("?e"), Edn::keyword("artist/name"), Edn::string("The Beatles")].into()),
].into()))]
#[case::scalar(SCALAR, Vector(vec![
    Edn::keyword("find"),
    List(vec![Edn::symbol("count"), Edn::symbol("?e")].into()),
    Edn::symbol("."), Edn::keyword("in"), Edn::symbol("$"), Edn::symbol("%"),
    Edn::keyword("where"),
    List(vec![Edn::symbol("known"), Edn::symbol("?e")].into()),
    List(vec![
        Edn::symbol("not-join"),
        Vector(vec![Edn::symbol("?e")].into()),
        Vector(vec![Edn::symbol("?e"), Edn::keyword("artist/alias"), Edn::symbol("_")].into()),
    ].into()),
].into()))]
#[case::collection(COLLECTION, Vector(vec![
    Edn::keyword("find"), Vector(vec![Edn::symbol("?id"), Edn::symbol("...")].into()),
    Edn::keyword("in"), Edn::symbol("$"), Vector(vec![Edn::symbol("?id"), Edn::symbol("...")].into()),
    Edn::keyword("where"),
    Vector(vec![Edn::symbol("?id"), Edn::keyword("age"), Edn::symbol("_")].into()),
].into()))]
#[case::tuple(TUPLE, Vector(vec![
    Edn::keyword("find"), Vector(vec![Edn::symbol("?n"), Edn::symbol("?a")].into()),
    Edn::keyword("in"), Edn::symbol("$db"),
    Vector(vec![Vector(vec![Edn::symbol("?e"), Edn::symbol("?a")].into())].into()),
    Edn::keyword("where"),
    Vector(vec![
        Edn::symbol("$db"), Edn::symbol("?e"), Edn::keyword("person/name"), Edn::symbol("?n"),
    ].into()),
    Vector(vec![List(vec![Edn::symbol(">="), Edn::symbol("?a"), Int(18)].into())].into()),
].into()))]
#[case::pull(PULL, Vector(vec![
    Edn::keyword("find"),
    List(vec![
        Edn::symbol("pull"), Edn::symbol("?e"),
        Vector(vec![
            Edn::symbol("*"),
            Map(EdnMap::from_iter([(Edn::keyword("person/_parent"), Edn::symbol("..."))])),
        ].into()),
    ].into()),
    Edn::keyword("where"),
    Vector(vec![Edn::symbol("?e"), Edn::keyword("person/name"), Edn::symbol("_")].into()),
].into()))]
#[case::recursive_rules(RULES, Vector(vec![
    Vector(vec![
        List(vec![Edn::symbol("ancestor"), Edn::symbol("?x"), Edn::symbol("?y")].into()),
        Vector(vec![Edn::symbol("?x"), Edn::keyword("parent"), Edn::symbol("?y")].into()),
    ].into()),
    Vector(vec![
        List(vec![Edn::symbol("ancestor"), Edn::symbol("?x"), Edn::symbol("?y")].into()),
        Vector(vec![Edn::symbol("?x"), Edn::keyword("parent"), Edn::symbol("?z")].into()),
        List(vec![Edn::symbol("ancestor"), Edn::symbol("?z"), Edn::symbol("?y")].into()),
    ].into()),
].into()))]
#[case::map_query(MAP_QUERY, Map(EdnMap::from_iter([
    (Edn::keyword("find"), Vector(vec![Edn::symbol("?e")].into())),
    (Edn::keyword("in"), Vector(vec![
        Edn::symbol("$"), Edn::symbol("?attr"), Edn::symbol("?value"),
    ].into())),
    (Edn::keyword("where"), Vector(vec![
        Vector(vec![Edn::symbol("?e"), Edn::symbol("?attr"), Edn::symbol("?value")].into()),
    ].into())),
])))]
#[case::unprefixed(UNPREFIXED, Map(EdnMap::from_iter([
    (Edn::keyword("find"), Vector(vec![Edn::symbol("n")].into())),
    (Edn::keyword("where"), Vector(vec![
        Vector(vec![Edn::symbol("p"), Edn::keyword("last-name"), Edn::symbol("n")].into()),
    ].into())),
])))]
#[case::aggregate(AGGREGATE, Map(EdnMap::from_iter([
    (Edn::keyword("find"), Vector(vec![
        List(vec![
            Edn::symbol("/"), Edn::symbol("total"),
            List(vec![Edn::symbol("count"), Edn::symbol("e")].into()),
        ].into()),
    ].into())),
    (Edn::keyword("where"), Vector(vec![
        Vector(vec![Edn::symbol("e"), Edn::keyword("cost"), Edn::symbol("total")].into()),
    ].into())),
])))]
#[case::transaction(TRANSACTION, Vector(vec![
    Vector(vec![
        Edn::keyword("db/add"), Edn::string("r"), Edn::keyword("artist/name"), Edn::string("River"),
    ].into()),
].into()))]
#[case::results(RESULTS, Set(EdnSet::from_iter([
    Vector(vec![Int(1), Edn::string("A")].into()),
    Vector(vec![Int(2), Edn::string("B")].into()),
])))]
#[cfg_attr(feature = "jiff", case::instant(INSTANT, Vector(vec![
    Edn::keyword("find"), Edn::symbol("?e"), Edn::keyword("in"), Edn::symbol("$"),
    Edn::keyword("where"),
    Vector(vec![Edn::symbol("?e"), Edn::keyword("event/start"), Edn::symbol("?d")].into()),
    Vector(vec![List(vec![
        Edn::symbol("<"), Edn::symbol("?d"),
        Tagged("inst".into(), Box::new(Edn::string("2020-12-31T00:00:00Z"))),
    ].into())].into()),
].into())))]
fn test_read_string(#[case] input: &str, #[case] expected: Edn<'_>) {
    let value = read_string(input).unwrap();
    assert_form(&value, &expected);
    let pretty = value.to_string_with(&FormatConfig {
        line_width: None,
        ..Default::default()
    });
    for text in [value.to_string(), pretty] {
        assert_form(&read_string(&text).unwrap(), &expected);
    }
}

#[cfg(not(feature = "jiff"))]
#[rstest]
fn test_read_string_instant() {
    let error = EdnError::Parse(ParseError::UnsupportedFeature {
        offset: 52,
        feature: "jiff",
    });
    assert_eq!(read_string(INSTANT), Err(error.clone()));
    #[cfg(feature = "serde")]
    assert_eq!(serde::from_str::<DynEdn>(INSTANT), Err(error));
}

#[rstest]
fn test_read_all(datalog: &[&str]) {
    let input = datalog.join("\n");
    let all = read_all(&input).unwrap();
    let mut reader = Reader::new(&input);
    assert_eq!(all.len(), datalog.len());
    for (source, value) in datalog.iter().zip(all) {
        let expected = read_string(source).unwrap();
        assert_form(&value, &expected);
        assert_form(&reader.next().unwrap().unwrap(), &expected);
    }
    assert!(reader.next().is_none());
}

#[rstest]
fn test_edn_stream_deserializer_read_value_slice() {
    let mut stream = EdnStreamDeserializer::new(include_str!("../benches/datalog.edn"));
    for source in DATALOG {
        assert_eq!(stream.read_value_slice(), Ok(source));
    }
    stream.expect_eof().unwrap();
}

#[cfg(feature = "serde")]
#[rstest]
fn test_from_str(datalog: &[&str]) {
    let input = datalog.join("\n");
    let mut stream = serde::EdnStreamDeserializer::<DynEdn>::new(&input);
    for source in datalog {
        let expected = read_string(source).unwrap().into_owned();
        let value: DynEdn = serde::from_str(source).unwrap();
        assert_form(value.as_edn(), &expected);
        assert_form(stream.next().unwrap().unwrap().as_edn(), &expected);
        for text in [
            serde::to_string(&value).unwrap(),
            serde::to_string_pretty(&value).unwrap(),
        ] {
            assert_form(
                serde::from_str::<DynEdn>(&text).unwrap().as_edn(),
                &expected,
            );
        }
    }
    assert!(stream.next().is_none());
}
