//! Tests for the edn! proc macro.

use std::borrow::Cow;

use rstest::rstest;
use umol_edn::{edn, Edn, EdnMap, EdnSymbol};

#[test]
fn test_nil() {
    assert_eq!(edn!(nil), Edn::Nil);
}

#[rstest]
#[case::true_val(edn!(true), Edn::Bool(true))]
#[case::false_val(edn!(false), Edn::Bool(false))]
fn test_booleans(#[case] actual: Edn<'static>, #[case] expected: Edn<'static>) {
    assert_eq!(actual, expected);
}

#[rstest]
#[case::zero(edn!(0), Edn::Int(0))]
#[case::positive(edn!(1), Edn::Int(1))]
#[case::negative(edn!(-1), Edn::Int(-1))]
#[case::plus_sign(edn!(+5), Edn::Int(5))]
fn test_integers(#[case] actual: Edn<'static>, #[case] expected: Edn<'static>) {
    assert_eq!(actual, expected);
}

#[test]
fn test_float() {
    match edn!(2.5) {
        Edn::Float(v) => assert!((v - 2.5).abs() < f64::EPSILON),
        other => panic!("expected Float, got {other:?}"),
    }
}

#[test]
fn test_negative_float() {
    match edn!(-2.5) {
        Edn::Float(v) => assert!((v - (-2.5)).abs() < f64::EPSILON),
        other => panic!("expected Float, got {other:?}"),
    }
}

#[rstest]
#[case::plain(edn!("hello"), "hello")]
#[case::escaped(edn!("a\nb"), "a\nb")]
#[case::raw(edn!(r#"[:a "b"]"#), r#"[:a "b"]"#)]
fn test_edn_string(#[case] value: Edn<'static>, #[case] expected: &str) {
    let Edn::Str(Cow::Borrowed(text)) = value else {
        panic!("expected borrowed string");
    };
    assert_eq!(text, expected);
}

#[test]
fn test_keyword() {
    assert_eq!(edn!(:foo), Edn::keyword("foo"));
}

#[test]
fn test_keyword_namespaced() {
    assert_eq!(edn!(:ns/name), Edn::keyword("ns/name"));
}

#[test]
fn test_symbol() {
    assert_eq!(edn!(foo), Edn::Symbol(EdnSymbol::new("foo")));
}

#[test]
fn test_symbol_namespaced() {
    assert_eq!(edn!(ns / name), Edn::Symbol(EdnSymbol::new("ns/name")));
}

#[test]
fn test_slash_symbol() {
    assert_eq!(edn!(/), Edn::Symbol(EdnSymbol::new("/")));
}

#[test]
fn test_vector() {
    assert_eq!(
        edn!([1 2 3]),
        Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into())
    );
}

#[test]
fn test_list() {
    assert_eq!(
        edn!((1 2 3)),
        Edn::List(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into())
    );
}

#[test]
fn test_map() {
    let result = edn!({:a 1 :b 2});
    let mut expected = EdnMap::new();
    expected.insert(Edn::keyword("a"), Edn::Int(1));
    expected.insert(Edn::keyword("b"), Edn::Int(2));
    assert_eq!(result, Edn::Map(expected));
}

#[test]
fn test_set() {
    let result = edn!(#{1 2 3});
    if let Edn::Set(s) = result {
        assert_eq!(s.len(), 3);
    } else {
        panic!("expected Set");
    }
}

#[test]
fn test_nested() {
    let result = edn!({:items [1 2 3] :meta {:ok true}});
    assert!(result.is_map());
    assert_eq!(
        result
            .get_keyword("items")
            .unwrap()
            .as_vector()
            .unwrap()
            .len(),
        3
    );
}

#[rstest]
fn test_edn_tagged() {
    let Edn::Tagged(Cow::Borrowed(name), value) = edn!(#myapp/Person {:name "Alice"}) else {
        panic!("expected borrowed tag name");
    };
    assert_eq!(name, "myapp/Person");
    let fields = [(Edn::keyword("name"), Edn::string("Alice"))]
        .into_iter()
        .collect();
    assert_eq!(*value, Edn::Map(fields));
}

#[test]
fn test_discard() {
    assert_eq!(
        edn!([1 #_ 2 3]),
        Edn::Vector(vec![Edn::Int(1), Edn::Int(3)].into())
    );
}

#[test]
fn test_empty_collections() {
    assert_eq!(edn!([]), Edn::Vector(vec![].into()));
    assert_eq!(edn!(()), Edn::List(vec![].into()));
    assert_eq!(edn!({}), Edn::Map(EdnMap::new()));
}

#[rustfmt::skip]
#[rstest]
#[case::ellipsis(edn!([?id ...]), vec![Edn::symbol("?id"), Edn::symbol("...")])]
#[case::dots(edn!([. . .]), vec![Edn::symbol("."); 3])]
#[case::operators(edn!([>= > =]), vec![Edn::symbol(">="), Edn::symbol(">"), Edn::symbol("=")])]
#[case::namespace(edn!([ns / name]), vec![Edn::symbol("ns/name")])]
#[case::slash(edn!([a, /, b]), vec![Edn::symbol("a"), Edn::symbol("/"), Edn::symbol("b")])]
#[case::signs(edn!([+ 1 2 - 3]), vec![Edn::Int(1), Edn::Int(2), Edn::Int(-3)])]
#[case::explicit_plus(edn!([+, 1 2]), vec![Edn::symbol("+"), Edn::Int(1), Edn::Int(2)])]
#[case::hyphen(edn!([?e :artist/first-name ?name]), vec![Edn::symbol("?e"), Edn::keyword("artist/first-name"), Edn::symbol("?name")])]
#[case::joined(edn!([first -name]), vec![Edn::symbol("first-name")])]
#[case::separate(edn!([first, -name]), vec![Edn::symbol("first"), Edn::symbol("-name")])]
#[case::negative(edn!([:n -1]), vec![Edn::keyword("n"), Edn::Int(-1)])]
#[case::qualified_literal(edn!([nil/name]), vec![Edn::symbol("nil/name")])]
#[case::unicode(edn!([:app/é λ2]), vec![Edn::keyword("app/é"), Edn::symbol("λ2")])]
#[case::discards(edn!([#_ 1, 2 #_ 3]), vec![Edn::Int(2)])]
#[case::only_discards(edn!([#_ 1 #_ 2]), vec![])]
fn test_edn_vector(#[case] actual: Edn<'static>, #[case] expected: Vec<Edn<'static>>) {
    let Edn::Vector(items) = actual else {
        panic!("expected vector");
    };
    assert_eq!(items.as_ref(), expected.as_slice());
}

#[rstest]
fn test_edn_list() {
    let Edn::Vector(forms) = edn!([(>= ?a 18 #_ false)]) else {
        panic!("expected vector");
    };
    let [Edn::List(items)] = forms.as_ref() else {
        panic!("expected a single list");
    };
    assert_eq!(
        items.as_ref(),
        [Edn::symbol(">="), Edn::symbol("?a"), Edn::Int(18)]
    );
}

#[rstest]
#[case::trailing(edn!(1 #_ 2), Edn::Int(1))]
#[case::nested(edn!(#_ #_ 1 2 3), Edn::Int(3))]
#[case::map(edn!({:n #_ 1 2 #_ :n}), Edn::Map([(Edn::keyword("n"), Edn::Int(2))].into_iter().collect()))]
#[case::set(edn!(#{1 #_ 1 1.0 #_ 2}), Edn::Set([Edn::Int(1), Edn::Float(1.0)].into_iter().collect()))]
#[case::tag(edn!(#app/id #_ 1 2), Edn::Tagged("app/id".into(), Box::new(Edn::Int(2))))]
#[case::duplicate_map(edn!(#_ {:n 1 :n 2} 3), Edn::Int(3))]
#[case::duplicate_set(edn!(#_ #{(1) [1]} 3), Edn::Int(3))]
fn test_edn_discard(#[case] actual: Edn<'static>, #[case] expected: Edn<'static>) {
    assert_eq!(actual, expected);
}

#[rstest]
#[case::keyword(|| edn!({:x 1 :x 2}))]
#[case::normalized(|| edn!({:Å 1 :Å 2}))]
#[case::sequence(|| edn!({[1] 2 (1) 3}))]
#[case::tagged(|| edn!({#inst "s" 1 #inst "s" 2}))]
#[should_panic(expected = "duplicate EDN map key at entry 2")]
fn test_edn_macro_error_key(#[case] construct: fn() -> Edn<'static>) {
    construct();
}

#[rstest]
#[case::strings(|| edn!(#{"a" "\x61"}))]
#[case::float(|| edn!(#{1e0 1.0}))]
#[case::sequences(|| edn!(#{(1) [1]}))]
#[case::maps(|| edn!(#{{:a 1 :b [2]} {:b (2) :a 1}}))]
#[case::sets(|| edn!(#{#{1 2} #{2 1}}))]
#[should_panic(expected = "duplicate EDN set member at entry 2")]
fn test_edn_macro_error_member(#[case] construct: fn() -> Edn<'static>) {
    construct();
}

#[rstest]
#[should_panic(expected = "duplicate EDN map key at entry 3")]
fn test_edn_macro_error_forwarding() {
    macro_rules! with_key {
        ($($key:tt)*) => { edn!({:n 3 #_ :skip :m 2 $($key)* 1}) };
    }
    with_key!(:n);
}

#[rstest]
fn test_edn_forwarding() {
    macro_rules! with_key {
        ($($key:tt)*) => { edn!({:n 3 $($key)* 1}) };
    }
    let value = with_key!(#uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6");
    let id = Edn::Tagged(
        "uuid".into(),
        Box::new(Edn::string("f81d4fae-7dec-11d0-a765-00a0c91e6bf6")),
    );
    let entries = [(Edn::keyword("n"), Edn::Int(3)), (id, Edn::Int(1))]
        .into_iter()
        .collect();
    assert_eq!(value, Edn::Map(entries));
}

#[rstest]
#[cfg_attr(
    feature = "jiff",
    should_panic(expected = "duplicate EDN map key at entry 2")
)]
fn test_edn_instant_keys() {
    let value = edn!({
        #inst "2026-02-01T00:00:00Z" 1
        #inst "2026-02-01T01:00:00+01:00" 2
    });
    let utc = Edn::Tagged("inst".into(), Box::new(Edn::string("2026-02-01T00:00:00Z")));
    let offset = Edn::Tagged(
        "inst".into(),
        Box::new(Edn::string("2026-02-01T01:00:00+01:00")),
    );
    let map = value.as_map().unwrap();
    assert_eq!(map.get(&utc), Some(&Edn::Int(1)));
    assert_eq!(map.get(&offset), Some(&Edn::Int(2)));
}

#[rstest]
#[cfg_attr(
    feature = "uuid",
    should_panic(expected = "duplicate EDN set member at entry 2")
)]
fn test_edn_uuid_members() {
    let value = edn!(#{
        [#uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6"]
        (#uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6")
    });
    let Edn::Set(members) = value else {
        panic!("expected set")
    };
    for text in [
        "f81d4fae-7dec-11d0-a765-00a0c91e6bf6",
        "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6",
    ] {
        let id = Edn::Tagged("uuid".into(), Box::new(Edn::string(text)));
        assert!(members.contains(&Edn::Vector(vec![id].into())));
    }
}
