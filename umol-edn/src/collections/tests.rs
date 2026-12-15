use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt::Debug;
use std::hash::{DefaultHasher, Hash, Hasher};

use hashbrown::Equivalent;
use rstest::rstest;

use super::{EdnKeyRef, EdnMap, EdnMapHelper, EdnSeq, EdnSet};
use crate::{read_string, DeError, Edn, EdnKeyword, EdnSymbol};

fn hash_edn(v: &Edn<'_>) -> u64 {
    let mut h = DefaultHasher::new();
    v.hash(&mut h);
    h.finish()
}

fn hash_key_ref(v: &EdnKeyRef<'_>) -> u64 {
    let mut h = DefaultHasher::new();
    v.hash(&mut h);
    h.finish()
}

fn assert_exact_size<T>(mut iterator: impl ExactSizeIterator<Item = T>, expected: Vec<T>)
where
    T: Debug + PartialEq,
{
    assert_eq!(iterator.len(), expected.len());
    assert_eq!(iterator.size_hint(), (expected.len(), Some(expected.len())));
    while let Some(expected_item) = expected.get(expected.len() - iterator.len()) {
        let previous = iterator.len();
        assert_eq!(iterator.next().as_ref(), Some(expected_item));
        let remaining = iterator.len();
        assert_eq!(remaining, previous - 1);
        assert_eq!(iterator.size_hint(), (remaining, Some(remaining)));
    }
    assert_eq!(iterator.next(), None);
    assert_eq!(iterator.len(), 0);
    assert_eq!(iterator.size_hint(), (0, Some(0)));
}

#[rstest]
#[case::nil(Edn::Nil)]
#[case::bool_true(Edn::Bool(true))]
#[case::bool_false(Edn::Bool(false))]
#[case::int(Edn::Int(77))]
#[case::int_neg(Edn::Int(-1))]
#[case::float(Edn::Float(2.5))]
#[case::float_zero(Edn::Float(0.0))]
#[case::float_neg_zero(Edn::Float(-0.0))]
#[case::char(Edn::Char('x'))]
#[case::str(Edn::Str(Cow::Borrowed("hello")))]
#[case::keyword(Edn::Keyword(EdnKeyword::new("foo")))]
#[case::symbol(Edn::Symbol(EdnSymbol::new("bar")))]
#[case::list(Edn::List(EdnSeq::from(vec![Edn::Int(1), Edn::Int(2)])))]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Bool(true)])))]
#[case::tagged(Edn::Tagged(Cow::Borrowed("my/tag"), Box::new(Edn::Int(5))))]
fn test_edn_key_ref_hash_parity(#[case] edn: Edn<'_>) {
    let key_ref = EdnKeyRef::from(&edn);
    assert_eq!(hash_edn(&edn), hash_key_ref(&key_ref));
    assert!(key_ref.equivalent(&edn));
}

#[test]
fn test_edn_key_ref_hash_parity_map() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("a"), Edn::Int(1));
    let edn = Edn::Map(m);
    let key_ref = EdnKeyRef::from(&edn);
    assert_eq!(hash_edn(&edn), hash_key_ref(&key_ref));
    assert!(key_ref.equivalent(&edn));
}

#[test]
fn test_edn_key_ref_hash_parity_set() {
    let mut s = EdnSet::new();
    s.insert(Edn::Int(1));
    s.insert(Edn::Int(2));
    let edn = Edn::Set(s);
    let key_ref = EdnKeyRef::from(&edn);
    assert_eq!(hash_edn(&edn), hash_key_ref(&key_ref));
    assert!(key_ref.equivalent(&edn));
}

#[test]
fn test_edn_key_ref_nan_payload() {
    let nan1 = Edn::Float(f64::from_bits(0x7FF8_0000_0000_0001));
    let nan2 = Edn::Float(f64::from_bits(0x7FF8_0000_0000_0002));
    let ref1 = EdnKeyRef::from(&nan1);
    let ref2 = EdnKeyRef::from(&nan2);
    assert!(ref1.equivalent(&nan1));
    assert!(!ref1.equivalent(&nan2));
    assert_ne!(hash_key_ref(&ref1), hash_key_ref(&ref2));
}

#[test]
fn test_edn_key_ref_pos_neg_zero() {
    let pos = Edn::Float(0.0);
    let neg = Edn::Float(-0.0);
    let ref_pos = EdnKeyRef::from(&pos);
    let ref_neg = EdnKeyRef::from(&neg);
    assert!(ref_pos.equivalent(&pos));
    assert!(!ref_pos.equivalent(&neg));
    assert_ne!(hash_key_ref(&ref_pos), hash_key_ref(&ref_neg));
}

#[test]
fn test_edn_map_get_ref_cross_lifetime() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("name"), Edn::Str(Cow::Owned("Alice".into())));
    m.insert(Edn::Int(10), Edn::Bool(true));

    {
        let key = String::from("name");
        assert_eq!(
            m.get_ref(EdnKeyRef::keyword(&key)),
            Some(&Edn::Str(Cow::Owned("Alice".into())))
        );
    }
    assert_eq!(m.get_ref(EdnKeyRef::Int(10)), Some(&Edn::Bool(true)));
    assert!(m.get_ref(EdnKeyRef::keyword("missing")).is_none());
}

#[test]
fn test_edn_set_contains_ref_cross_lifetime() {
    let mut s = EdnSet::new();
    s.insert(Edn::keyword("x"));
    s.insert(Edn::Int(7));

    {
        let key = String::from("x");
        assert!(s.contains_ref(EdnKeyRef::keyword(&key)));
    }
    assert!(s.contains_ref(EdnKeyRef::Int(7)));
    assert!(!s.contains_ref(EdnKeyRef::keyword("y")));
}

#[rstest]
#[case::nil(Edn::Nil)]
#[case::bool(Edn::Bool(false))]
#[case::int(Edn::Int(99))]
#[case::float(Edn::Float(1.618))]
#[case::char(Edn::Char('z'))]
#[case::str(Edn::Str(Cow::Borrowed("test")))]
#[case::keyword(Edn::Keyword(EdnKeyword::new("k")))]
#[case::symbol(Edn::Symbol(EdnSymbol::new("s")))]
fn test_edn_map_get_ref_agrees_with_get(#[case] key: Edn<'static>) {
    let mut m = EdnMap::new();
    m.insert(key.clone(), Edn::Int(1));

    let key_ref = EdnKeyRef::from(&key);
    assert_eq!(m.get(&key), m.get_ref(key_ref));
}

#[rstest]
#[case::nil(Edn::Nil)]
#[case::bool(Edn::Bool(true))]
#[case::int(Edn::Int(0))]
#[case::float(Edn::Float(1.0))]
#[case::keyword(Edn::Keyword(EdnKeyword::new("k")))]
fn test_edn_set_contains_ref_agrees_with_contains(#[case] val: Edn<'static>) {
    let mut s = EdnSet::new();
    s.insert(val.clone());

    let key_ref = EdnKeyRef::from(&val);
    assert_eq!(s.contains(&val), s.contains_ref(key_ref));
}

#[test]
fn test_edn_key_ref_constructors() {
    let m = {
        let mut m = EdnMap::new();
        m.insert(Edn::keyword("a"), Edn::Int(1));
        m.insert(Edn::symbol("b"), Edn::Int(2));
        m.insert(Edn::string("c"), Edn::Int(3));
        m
    };

    assert_eq!(m.get_ref(EdnKeyRef::keyword("a")), Some(&Edn::Int(1)));
    assert_eq!(m.get_ref(EdnKeyRef::symbol("b")), Some(&Edn::Int(2)));
    assert_eq!(m.get_ref(EdnKeyRef::str_("c")), Some(&Edn::Int(3)));
}

#[test]
fn test_edn_key_ref_cross_variant_not_equivalent() {
    let int = Edn::Int(1);
    let float = Edn::Float(1.0);
    let ref_int = EdnKeyRef::from(&int);
    assert!(!ref_int.equivalent(&float));
}

#[test]
fn test_edn_map_remove() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("a"), Edn::Int(1));
    assert_eq!(m.remove(&Edn::keyword("a")), Some(Edn::Int(1)));
    assert_eq!(m.remove(&Edn::keyword("a")), None);
}

#[test]
fn test_edn_map_contains_ref() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("x"), Edn::Int(1));
    assert!(m.contains_ref(EdnKeyRef::keyword("x")));
    assert!(!m.contains_ref(EdnKeyRef::keyword("y")));
}

#[rstest]
fn test_edn_map_iter() {
    let empty = EdnMap::new();
    assert_exact_size(empty.iter(), vec![]);

    let mut m = EdnMap::new();
    m.insert(Edn::Int(1), Edn::Bool(true));
    assert_exact_size(m.iter(), vec![(&Edn::Int(1), &Edn::Bool(true))]);
}

#[rstest]
fn test_edn_map_keys() {
    let empty = EdnMap::new();
    assert_exact_size(empty.keys(), vec![]);

    let mut m = EdnMap::new();
    m.insert(Edn::Int(1), Edn::Bool(true));
    assert_exact_size(m.keys(), vec![&Edn::Int(1)]);
}

#[rstest]
fn test_edn_map_values() {
    let empty = EdnMap::new();
    assert_exact_size(empty.values(), vec![]);

    let mut m = EdnMap::new();
    m.insert(Edn::Int(1), Edn::Bool(true));
    assert_exact_size(m.values(), vec![&Edn::Bool(true)]);
}

#[test]
fn test_edn_map_into_owned() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("k"), Edn::Str(Cow::Borrowed("v")));
    let owned: EdnMap<'static> = m.into_owned();
    assert_eq!(owned.len(), 1);
}

#[test]
fn test_edn_map_default() {
    let m: EdnMap<'_> = EdnMap::default();
    assert!(m.is_empty());
}

#[test]
fn test_edn_map_ref_into_iter() {
    let mut m = EdnMap::new();
    m.insert(Edn::Int(1), Edn::Int(2));
    let count = (&m).into_iter().count();
    assert_eq!(count, 1);
}

#[test]
fn test_edn_map_from_iter() {
    let m: EdnMap<'_> = vec![
        (Edn::Int(1), Edn::Bool(true)),
        (Edn::Int(2), Edn::Bool(false)),
    ]
    .into_iter()
    .collect();
    assert_eq!(m.len(), 2);
}

#[rstest]
#[case::key("{1 10}", "{2 0}", Ordering::Less)]
#[case::value("{1 2}", "{1 3}", Ordering::Less)]
#[case::prefix("{1 2}", "{1 2 3 0}", Ordering::Less)]
#[case::empty("{}", "{0 0}", Ordering::Less)]
#[case::nested_key("{{1 2} 0}", "{{1 3} 0}", Ordering::Less)]
#[case::nested_value("{0 #{[1]}}", "{0 #{[2]}}", Ordering::Less)]
#[case::sequence_kind("{(1) #{2}}", "{[1] #{2}}", Ordering::Equal)]
#[case::tagged("{0 #ex/tag {:a [1]}}", "{0 #ex/tag {:a (2)}}", Ordering::Less)]
#[case::structured(
    "{[:k] [[1 2 3] [4 5 6]]}",
    "{(:k) [(1 2 3) [4 5 6]]}",
    Ordering::Equal
)]
fn test_edn_map_cmp(#[case] left: &str, #[case] right: &str, #[case] expected: Ordering) {
    let Edn::Map(left) = read_string(left).unwrap() else {
        unreachable!()
    };
    let Edn::Map(right) = read_string(right).unwrap() else {
        unreachable!()
    };
    assert_eq!(left.cmp(&right), expected);
    assert_eq!(left.partial_cmp(&right), Some(expected));
    assert_eq!(right.cmp(&left), expected.reverse());
}

#[rstest]
fn test_edn_set_is_empty() {
    let s = EdnSet::new();
    assert!(s.is_empty());
    let mut s2 = EdnSet::new();
    s2.insert(Edn::Int(1));
    assert!(!s2.is_empty());
}

#[rstest]
fn test_edn_set_iter() {
    let empty = EdnSet::new();
    assert_exact_size(empty.iter(), vec![]);

    let mut set = EdnSet::new();
    set.insert(Edn::Int(1));
    assert_exact_size(set.iter(), vec![&Edn::Int(1)]);
}

#[test]
fn test_edn_set_default() {
    let s: EdnSet<'_> = EdnSet::default();
    assert!(s.is_empty());
}

#[test]
fn test_edn_set_ref_into_iter() {
    let mut s = EdnSet::new();
    s.insert(Edn::Int(1));
    s.insert(Edn::Int(2));
    let count = (&s).into_iter().count();
    assert_eq!(count, 2);
}

#[test]
fn test_edn_set_from_iter() {
    let s: EdnSet<'_> = vec![Edn::Int(1), Edn::Int(2)].into_iter().collect();
    assert_eq!(s.len(), 2);
}

#[rstest]
#[case::scalar("#{1}", "#{2}", Ordering::Less)]
#[case::prefix("#{1}", "#{1 2}", Ordering::Less)]
#[case::empty("#{}", "#{0}", Ordering::Less)]
#[case::nested_map("#{{1 2}}", "#{{1 3}}", Ordering::Less)]
#[case::nested_set("#{#{1}}", "#{#{2}}", Ordering::Less)]
#[case::sequence_kind("#{(1)}", "#{[1]}", Ordering::Equal)]
fn test_edn_set_cmp(#[case] left: &str, #[case] right: &str, #[case] expected: Ordering) {
    let Edn::Set(left) = read_string(left).unwrap() else {
        unreachable!()
    };
    let Edn::Set(right) = read_string(right).unwrap() else {
        unreachable!()
    };
    assert_eq!(left.cmp(&right), expected);
    assert_eq!(left.partial_cmp(&right), Some(expected));
    assert_eq!(right.cmp(&left), expected.reverse());
}

#[test]
fn test_edn_seq_len_is_empty() {
    let s = EdnSeq::new();
    assert_eq!(s.len(), 0);
    assert!(s.is_empty());
    let mut s2 = EdnSeq::new();
    s2.push(Edn::Int(1));
    assert_eq!(s2.len(), 1);
    assert!(!s2.is_empty());
}

#[test]
fn test_edn_seq_default() {
    let s: EdnSeq<'_> = EdnSeq::default();
    assert!(s.is_empty());
}

#[test]
fn test_edn_seq_from_iter() {
    let s: EdnSeq<'_> = vec![Edn::Int(1), Edn::Int(2)].into_iter().collect();
    assert_eq!(s.len(), 2);
}

#[test]
fn test_edn_seq_ref_into_iter() {
    let s: EdnSeq<'_> = vec![Edn::Int(1)].into();
    let count = (&s).into_iter().count();
    assert_eq!(count, 1);
}

#[rstest]
fn test_edn_seq_partial_cmp() {
    let a: EdnSeq<'_> = vec![Edn::Int(1)].into();
    let b: EdnSeq<'_> = vec![Edn::Int(2)].into();
    assert_eq!(a.partial_cmp(&b), Some(Ordering::Less));
}

#[test]
fn test_edn_map_get_keyword() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("name"), Edn::Str(Cow::Borrowed("water")));
    m.insert(Edn::keyword("count"), Edn::Int(3));
    assert_eq!(
        m.get_keyword("name"),
        Some(&Edn::Str(Cow::Borrowed("water")))
    );
    assert_eq!(m.get_keyword("count"), Some(&Edn::Int(3)));
    assert_eq!(m.get_keyword("missing"), None);
}

#[test]
fn test_edn_map_get_str() {
    let mut m = EdnMap::new();
    m.insert(Edn::string("alpha"), Edn::Int(1));
    m.insert(Edn::string("beta"), Edn::Bool(true));
    assert_eq!(m.get_str("alpha"), Some(&Edn::Int(1)));
    assert_eq!(m.get_str("beta"), Some(&Edn::Bool(true)));
    assert_eq!(m.get_str("gamma"), None);
}

#[test]
fn test_edn_map_get_keyword_ignores_string_keys() {
    let mut m = EdnMap::new();
    m.insert(Edn::string("name"), Edn::Int(1));
    assert_eq!(m.get_keyword("name"), None);
}

#[test]
fn test_edn_map_get_str_ignores_keyword_keys() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("name"), Edn::Int(1));
    assert_eq!(m.get_str("name"), None);
}

#[test]
fn test_edn_map_helper_required_and_optional() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("name"), Edn::Str(Cow::Borrowed("water")));
    m.insert(Edn::keyword("count"), Edn::Int(2));
    let mut h = EdnMapHelper::new(&m);
    let name: String = h.required("name").unwrap();
    let count: i32 = h.required("count").unwrap();
    let charge: Option<i32> = h.optional("charge").unwrap();
    assert_eq!(name, "water");
    assert_eq!(count, 2);
    assert_eq!(charge, None);
    h.finalize().unwrap();
}

#[test]
fn test_edn_map_helper_missing_required() {
    let m = EdnMap::new();
    let mut h = EdnMapHelper::new(&m);
    let err = h.required::<String>("name").unwrap_err();
    assert!(matches!(err, DeError::MissingField { .. }));
}

#[rstest]
fn test_edn_map_helper_finalize_field_conversion() {
    let map = EdnMap::from_iter([(Edn::keyword("n"), Edn::Bool(false))]);
    let mut fields = EdnMapHelper::with_path(&map, vec![":row".into()]);
    assert_eq!(
        fields.optional::<i64>("n"),
        Err(DeError::TypeMismatch {
            expected: "int",
            got: "bool",
            path: vec![],
        })
    );
    assert_eq!(fields.finalize(), Ok(()));
}

#[rstest]
#[case::keyword(Edn::keyword("extra"), "extra")]
#[case::string(Edn::string("name"), r#""name""#)]
#[case::symbol(Edn::symbol("name"), "name")]
#[case::integer(Edn::Int(5), "5")]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(2)])), "[2]")]
#[case::nan(Edn::Float(f64::NAN), "<unprintable>")]
#[case::nested(
    Edn::Vector(vec![Edn::Int(2), Edn::Float(f64::INFINITY)].into()),
    "<unprintable>"
)]
#[case::tag(Edn::Tagged("ex/ab'".into(), Box::new(Edn::Nil)), "<unprintable>")]
fn test_edn_map_helper_finalize_error(#[case] key: Edn<'_>, #[case] expected: &str) {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("name"), Edn::string("water"));
    m.insert(key, Edn::Int(0));
    let mut h = EdnMapHelper::with_path(&m, vec![":row".into()]);
    assert_eq!(h.required::<String>("name").unwrap(), "water");
    assert_eq!(
        h.optional::<String>("name").unwrap().as_deref(),
        Some("water")
    );
    assert_eq!(
        h.finalize(),
        Err(DeError::UnknownField {
            key: expected.into(),
            path: vec![":row".into()],
        })
    );
}
