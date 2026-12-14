use std::borrow::Cow;
use std::cmp::Ordering;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::str::FromStr;

use rstest::rstest;

use super::{Edn, EdnKeyword, EdnSymbol};
use crate::{read_string, EdnMap, EdnSet};

fn hash_of(v: &Edn<'_>) -> u64 {
    let mut h = DefaultHasher::new();
    v.hash(&mut h);
    h.finish()
}

#[test]
fn test_edn_float_nan_payloads_distinguished() {
    // total_cmp follows IEEE 754 total ordering: distinct NaN payloads are not equal.
    // Hash uses to_bits, so Eq and Hash remain consistent.
    let nan1 = Edn::Float(f64::from_bits(0x7FF8_0000_0000_0001));
    let nan2 = Edn::Float(f64::from_bits(0x7FF8_0000_0000_0002));
    assert_ne!(nan1, nan2);
    assert_ne!(hash_of(&nan1), hash_of(&nan2));
}

#[test]
fn test_edn_float_canonical_nan_eq_hash() {
    let nan1 = Edn::Float(f64::NAN);
    let nan2 = Edn::Float(f64::NAN);
    assert_eq!(nan1, nan2);
    assert_eq!(hash_of(&nan1), hash_of(&nan2));
}

#[test]
fn test_edn_float_positive_negative_zero() {
    let pos = Edn::Float(0.0);
    let neg = Edn::Float(-0.0);
    assert_ne!(pos, neg);
    assert_ne!(hash_of(&pos), hash_of(&neg));
}

#[test]
fn test_edn_default() {
    assert_eq!(Edn::default(), Edn::Nil);
}

#[test]
fn test_edn_from_str() {
    let v: Edn<'static> = Edn::from_str("[1 2]").unwrap();
    assert!(v.is_vector());
    assert!(Edn::from_str("[invalid").is_err());
}

#[test]
fn test_symbol_owned() {
    let s = EdnSymbol::owned("foo".into());
    assert_eq!(s.as_str(), "foo");
}

#[test]
fn test_symbol_name_namespace() {
    let s = EdnSymbol::namespaced("ns", "bar");
    assert_eq!(s.name(), "bar");
    assert_eq!(s.namespace(), Some("ns"));

    let s = EdnSymbol::new("simple");
    assert_eq!(s.name(), "simple");
    assert_eq!(s.namespace(), None);
}

#[test]
fn test_symbol_into_owned() {
    let s = EdnSymbol::new("hello");
    let owned: EdnSymbol<'static> = s.into_owned();
    assert_eq!(owned.as_str(), "hello");
}

#[test]
fn test_symbol_ord() {
    let a = EdnSymbol::new("alpha");
    let b = EdnSymbol::new("beta");
    assert!(a < b);
    assert_eq!(a.partial_cmp(&b), Some(Ordering::Less));
}

#[test]
fn test_keyword_into_owned() {
    let k = EdnKeyword::new("key");
    let owned: EdnKeyword<'static> = k.into_owned();
    assert_eq!(owned.as_str(), "key");
}

#[test]
fn test_keyword_ord() {
    let a = EdnKeyword::new("alpha");
    let b = EdnKeyword::new("beta");
    assert!(a < b);
    assert_eq!(a.partial_cmp(&b), Some(Ordering::Less));
}

#[test]
fn test_edn_is_checks() {
    assert!(Edn::Nil.is_nil());
    assert!(Edn::Bool(true).is_bool());
    assert!(Edn::Int(1).is_int());
    assert!(Edn::Float(1.0).is_float());
    assert!(Edn::Char('x').is_char());
    assert!(Edn::Str(Cow::Borrowed("s")).is_str());
    assert!(Edn::Keyword(EdnKeyword::new("k")).is_keyword());
    assert!(Edn::Symbol(EdnSymbol::new("s")).is_symbol());
    assert!(Edn::List(vec![].into()).is_list());
    assert!(Edn::Vector(vec![].into()).is_vector());
    assert!(Edn::Map(EdnMap::new()).is_map());
    assert!(Edn::Set(EdnSet::new()).is_set());
    assert!(Edn::Tagged(Cow::Borrowed("t"), Box::new(Edn::Nil)).is_tagged());

    assert!(!Edn::Nil.is_bool());
    assert!(!Edn::Int(1).is_float());
}

#[test]
fn test_edn_as_bool() {
    assert_eq!(Edn::Bool(true).as_bool(), Some(true));
    assert_eq!(Edn::Nil.as_bool(), None);
}

#[test]
fn test_edn_as_i64() {
    assert_eq!(Edn::Int(7).as_i64(), Some(7));
    assert_eq!(Edn::Bool(true).as_i64(), None);
}

#[test]
fn test_edn_as_f64() {
    assert_eq!(Edn::Float(2.5).as_f64(), Some(2.5));
    assert_eq!(Edn::Int(5).as_f64(), Some(5.0));
    assert_eq!(Edn::Bool(true).as_f64(), None);
}

#[test]
fn test_edn_as_char() {
    assert_eq!(Edn::Char('z').as_char(), Some('z'));
    assert_eq!(Edn::Nil.as_char(), None);
}

#[test]
fn test_edn_as_str() {
    assert_eq!(Edn::Str(Cow::Borrowed("hi")).as_str(), Some("hi"));
    assert_eq!(Edn::Nil.as_str(), None);
}

#[test]
fn test_edn_as_keyword() {
    let k = Edn::Keyword(EdnKeyword::new("k"));
    assert!(k.as_keyword().is_some());
    assert!(Edn::Nil.as_keyword().is_none());
}

#[test]
fn test_edn_as_symbol() {
    let s = Edn::Symbol(EdnSymbol::new("s"));
    assert!(s.as_symbol().is_some());
    assert!(Edn::Nil.as_symbol().is_none());
}

#[test]
fn test_edn_as_list() {
    let l = Edn::List(vec![Edn::Int(1)].into());
    assert!(l.as_list().is_some());
    assert!(Edn::Nil.as_list().is_none());
}

#[test]
fn test_edn_as_vector() {
    let v = Edn::Vector(vec![Edn::Int(1)].into());
    assert!(v.as_vector().is_some());
    assert!(Edn::Nil.as_vector().is_none());
}

#[test]
fn test_edn_as_map() {
    let m = Edn::Map(EdnMap::new());
    assert!(m.as_map().is_some());
    assert!(Edn::Nil.as_map().is_none());
}

#[test]
fn test_edn_as_set() {
    let s = Edn::Set(EdnSet::new());
    assert!(s.as_set().is_some());
    assert!(Edn::Nil.as_set().is_none());
}

#[test]
fn test_edn_numeric_narrowing() {
    let v = Edn::Int(200);
    assert_eq!(v.as_u8(), Some(200));
    assert_eq!(v.as_u16(), Some(200));
    assert_eq!(v.as_u32(), Some(200));
    assert_eq!(v.as_u64(), Some(200));
    assert_eq!(v.as_i8(), None); // 200 out of range
    assert_eq!(v.as_i16(), Some(200));
    assert_eq!(v.as_i32(), Some(200));

    assert_eq!(Edn::Int(-1).as_u64(), None);
}

#[test]
fn test_edn_get_keyword_non_map() {
    assert!(Edn::Nil.get_keyword("x").is_none());
}

#[test]
fn test_edn_iter_set() {
    let mut s = EdnSet::new();
    s.insert(Edn::Int(1));
    s.insert(Edn::Int(2));
    let edn = Edn::Set(s);
    assert_eq!(edn.iter().count(), 2);
}

#[test]
fn test_edn_iter_non_collection() {
    assert_eq!(Edn::Int(5).iter().count(), 0);
}

#[test]
fn test_edn_into_owned() {
    let values: Vec<Edn<'_>> = vec![
        Edn::Nil,
        Edn::Bool(true),
        Edn::Int(7),
        Edn::Float(2.5),
        Edn::Char('x'),
        Edn::Str(Cow::Borrowed("hello")),
        Edn::Keyword(EdnKeyword::new("k")),
        Edn::Symbol(EdnSymbol::new("s")),
        Edn::List(vec![Edn::Int(1)].into()),
        Edn::Vector(vec![Edn::Int(2)].into()),
        Edn::Map(EdnMap::new()),
        Edn::Set(EdnSet::new()),
        Edn::Tagged(Cow::Borrowed("tag"), Box::new(Edn::Nil)),
    ];
    for v in values {
        let cloned = v.clone();
        let owned: Edn<'static> = v.into_owned();
        assert_eq!(owned, cloned);
    }
}

#[test]
fn test_edn_ord_cross_variant() {
    assert!(Edn::Nil < Edn::Bool(false));
    assert!(Edn::Bool(true) < Edn::Int(0));
    assert!(Edn::Int(0) < Edn::Float(0.0));
}

#[test]
fn test_edn_ord_same_variant() {
    assert!(Edn::Bool(false) < Edn::Bool(true));
    assert!(Edn::Int(1) < Edn::Int(2));
    assert!(Edn::Float(1.0) < Edn::Float(2.0));
    assert!(Edn::Char('a') < Edn::Char('b'));
    assert!(Edn::Str(Cow::Borrowed("a")) < Edn::Str(Cow::Borrowed("b")));
    assert!(Edn::Keyword(EdnKeyword::new("a")) < Edn::Keyword(EdnKeyword::new("b")));
    assert!(Edn::Symbol(EdnSymbol::new("a")) < Edn::Symbol(EdnSymbol::new("b")));
}

#[test]
fn test_edn_partial_ord() {
    assert_eq!(Edn::Int(1).partial_cmp(&Edn::Int(2)), Some(Ordering::Less));
}

#[test]
fn test_edn_ord_list_vector() {
    let l1 = Edn::List(vec![Edn::Int(1)].into());
    let l2 = Edn::List(vec![Edn::Int(2)].into());
    assert!(l1 < l2);

    let v1 = Edn::Vector(vec![Edn::Int(1)].into());
    let v2 = Edn::Vector(vec![Edn::Int(2)].into());
    assert!(v1 < v2);
}

#[test]
fn test_edn_ord_tagged() {
    let t1 = Edn::Tagged(Cow::Borrowed("a"), Box::new(Edn::Int(1)));
    let t2 = Edn::Tagged(Cow::Borrowed("b"), Box::new(Edn::Int(1)));
    assert!(t1 < t2);

    let t3 = Edn::Tagged(Cow::Borrowed("a"), Box::new(Edn::Int(2)));
    assert!(t1 < t3);
}

#[test]
fn test_edn_eq_cross_variant_false() {
    assert_ne!(Edn::Int(0), Edn::Float(0.0));
    assert_ne!(Edn::Nil, Edn::Bool(false));
    assert_ne!(
        Edn::Str(Cow::Borrowed("foo")),
        Edn::Keyword(EdnKeyword::new("foo"))
    );
}

#[test]
fn test_edn_eq_tagged() {
    let a = Edn::Tagged(Cow::Borrowed("t"), Box::new(Edn::Int(1)));
    let b = Edn::Tagged(Cow::Borrowed("t"), Box::new(Edn::Int(1)));
    let c = Edn::Tagged(Cow::Borrowed("t"), Box::new(Edn::Int(2)));
    assert_eq!(a, b);
    assert_ne!(a, c);
}

#[rstest]
#[case::map_keyword(r#"{:a 1}"#, "a", "1")]
#[case::map_string(r#"{"a" 1}"#, "a", "1")]
#[case::map_keyword_preferred_over_string(r#"{:a 1 "a" 2}"#, "a", "1")]
#[case::map_missing(r#"{:a 1}"#, "b", "nil")]
#[case::map_namespaced_unreachable(r#"{:ns/a 1}"#, "a", "nil")]
#[case::wrong_type_vector("[1 2 3]", "a", "nil")]
#[case::wrong_type_nil("nil", "a", "nil")]
fn test_edn_index_str(#[case] input: &str, #[case] key: &str, #[case] expected: &str) {
    let v = read_string(input).unwrap();
    assert_eq!(v[key].to_string(), expected);
}

#[rstest]
#[case::vector("[10 20 30]", 1, "20")]
#[case::list("(10 20 30)", 2, "30")]
#[case::vector_first("[10 20]", 0, "10")]
#[case::out_of_bounds("[10 20]", 5, "nil")]
#[case::wrong_type_map(r#"{:a 1}"#, 0, "nil")]
#[case::wrong_type_nil("nil", 0, "nil")]
fn test_edn_index_usize(#[case] input: &str, #[case] i: usize, #[case] expected: &str) {
    let v = read_string(input).unwrap();
    assert_eq!(v[i].to_string(), expected);
}

#[test]
fn test_edn_index_chained() {
    let v = read_string(r#"{:users [{:name "alice"} {:name "bob"}]}"#).unwrap();
    assert_eq!(v["users"][0]["name"].to_string(), r#""alice""#);
    assert_eq!(v["users"][1]["name"].to_string(), r#""bob""#);
    assert_eq!(v["users"][2]["name"].to_string(), "nil");
    assert_eq!(v["missing"]["deep"][0].to_string(), "nil");
}
