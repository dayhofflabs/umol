use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[cfg(feature = "bignum")]
use bigdecimal::BigDecimal;
#[cfg(feature = "indexmap")]
use indexmap::IndexMap;
#[cfg(feature = "bignum")]
use num_bigint::BigInt;
use rstest::rstest;

use super::{FromEdn, ToEdn};
#[cfg(feature = "bignum")]
use crate::serde::EdnBigDecimal;
use crate::{
    read_all, read_string, DeError, Edn, EdnError, EdnKeyword, EdnMap, EdnSeq, EdnSet,
    EdnStreamDeserializer, EdnSymbol, ParseError,
};

#[rstest]
#[case::bool_true(true)]
#[case::bool_false(false)]
fn test_bool_roundtrip(#[case] v: bool) {
    let e = v.to_edn();
    assert_eq!(bool::from_edn(&e).unwrap(), v);
}

#[rstest]
#[case::zero(0i32)]
#[case::pos(1234i32)]
#[case::neg(-77i32)]
fn test_i32_roundtrip(#[case] v: i32) {
    let e = v.to_edn();
    assert_eq!(i32::from_edn(&e).unwrap(), v);
}

#[rstest]
#[case::pos(1.618f64)]
#[case::neg(-1.5f64)]
#[case::zero(0.0f64)]
fn test_f64_roundtrip(#[case] v: f64) {
    let e = v.to_edn();
    assert_eq!(f64::from_edn(&e).unwrap(), v);
}

#[rstest]
#[case::ascii('z')]
#[case::unicode('λ')]
fn test_char_roundtrip(#[case] v: char) {
    let e = v.to_edn();
    assert_eq!(char::from_edn(&e).unwrap(), v);
}

#[test]
fn test_string_roundtrip() {
    let s = "carbon".to_string();
    let e = s.to_edn();
    assert_eq!(String::from_edn(&e).unwrap(), s);
}

#[test]
fn test_cow_str_borrows_from_source() {
    let edn = Edn::Str(Cow::Borrowed("oxygen"));
    let cow = <Cow<'_, str>>::from_edn(&edn).unwrap();
    assert!(matches!(cow, Cow::Borrowed("oxygen")));
}

#[test]
fn test_bool_from_edn_error() {
    let edn = Edn::Int(1);
    let err = bool::from_edn(&edn).unwrap_err();
    assert!(matches!(
        err,
        DeError::TypeMismatch {
            expected: "bool",
            got: "int",
            ..
        }
    ));
}

#[test]
fn test_i32_from_edn_error_out_of_range() {
    let edn = Edn::Int(i64::MAX);
    let err = i32::from_edn(&edn).unwrap_err();
    assert!(matches!(err, DeError::OutOfRange { target: "i32", .. }));
}

#[rstest]
#[case::empty(vec![], &[])]
#[case::integers(vec![1, 2, 3], &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_vec_to_edn(#[case] values: Vec<i32>, #[case] expected: &[Edn<'_>]) {
    let edn = values.to_edn();
    assert_eq!(edn.as_vector().unwrap(), expected);
    assert_eq!(Vec::<i32>::from_edn(&edn).unwrap(), values);
}

#[rstest]
#[case::vector(Edn::Vector(vec![Edn::Int(1), Edn::Int(2)].into()))]
#[case::list(Edn::List(vec![Edn::Int(1), Edn::Int(2)].into()))]
fn test_vec_from_edn(#[case] edn: Edn<'_>) {
    assert_eq!(Vec::<i32>::from_edn(&edn).unwrap(), vec![1, 2]);
}

#[rstest]
#[case::list("(1 #_ 2 3):end")]
#[case::vector("[1 #_ 2 3]:end")]
fn test_vec_from_edn_stream(#[case] input: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(Vec::<i64>::from_edn_stream(&mut stream), Ok(vec![1, 3]));
    assert_eq!(stream.read_keyword_name(), Ok("end"));
}

#[rstest]
#[case::some(Some(7))]
#[case::none(None)]
fn test_option_roundtrip(#[case] v: Option<i32>) {
    let e = v.to_edn();
    assert_eq!(<Option<i32>>::from_edn(&e).unwrap(), v);
}

#[test]
fn test_array_fixed_length() {
    let arr = [1i32, 2, 3];
    let e = arr.to_edn();
    assert_eq!(<[i32; 3]>::from_edn(&e).unwrap(), arr);
}

#[rstest]
#[case::list("(1 3 #_ 5):end")]
#[case::vector("[1 3 #_ 5]:end")]
fn test_array_from_edn_stream(#[case] input: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(<[i64; 2]>::from_edn_stream(&mut stream), Ok([1, 3]));
    assert_eq!(stream.read_keyword_name(), Ok("end"));
}

#[rstest]
#[case::short(Edn::List(vec![Edn::Nil].into()), "1")]
#[case::long(Edn::Vector(vec![Edn::Int(1), Edn::Int(2), Edn::Int(3)].into()), "3")]
fn test_array_from_edn_length(#[case] edn: Edn<'_>, #[case] length: &str) {
    assert_eq!(
        <[i32; 2]>::from_edn(&edn),
        Err(DeError::OutOfRange {
            value: length.to_owned(),
            target: "fixed-length array",
            path: Vec::new(),
        })
    );
}

#[test]
fn test_tuple3_roundtrip() {
    let t = (1.0f64, 2.0f64, 3.0f64);
    let e = t.to_edn();
    assert_eq!(<(f64, f64, f64)>::from_edn(&e).unwrap(), t);
}

#[test]
fn test_btreemap_roundtrip() {
    let mut m = BTreeMap::new();
    m.insert("a".to_string(), 1i32);
    m.insert("b".to_string(), 2i32);
    let e = m.to_edn();
    assert_eq!(<BTreeMap<String, i32>>::from_edn(&e).unwrap(), m);
}

#[test]
fn test_btreeset_roundtrip() {
    let mut s = BTreeSet::new();
    s.insert(1i32);
    s.insert(2i32);
    let e = s.to_edn();
    assert_eq!(<BTreeSet<i32>>::from_edn(&e).unwrap(), s);
}

#[test]
fn test_edn_passthrough() {
    let edn = Edn::Vector(EdnSeq::from(vec![
        Edn::Keyword(EdnKeyword::new("atoms")),
        Edn::Int(2),
    ]));
    let parsed = <Edn<'_>>::from_edn(&edn).unwrap();
    assert_eq!(parsed, edn);
}

#[test]
fn test_keyword_roundtrip() {
    let k = EdnKeyword::new("atoms");
    let e = k.to_edn();
    assert_eq!(EdnKeyword::from_edn(&e).unwrap(), k);
}

#[test]
fn test_from_edn_str_default() {
    let v: Vec<i32> = Vec::<i32>::from_edn_str("[1 2 3]").unwrap();
    assert_eq!(v, vec![1, 2, 3]);
}

#[test]
fn test_from_edn_str_error() {
    let err = Vec::<i32>::from_edn_str("[1 2").unwrap_err();
    assert!(matches!(err, EdnError::Parse(_)));
}

#[rstest]
#[case::int_as_bool(Edn::Int(1), "bool")]
#[case::str_as_bool(Edn::Str(Cow::Borrowed("x")), "bool")]
fn test_bool_from_edn_type_mismatch(#[case] edn: Edn, #[case] expected: &str) {
    let err = bool::from_edn(&edn).unwrap_err();
    assert!(matches!(err, DeError::TypeMismatch { expected: e, .. } if e == expected));
}

#[rstest]
#[case::bool_as_int(Edn::Bool(true))]
#[case::str_as_int(Edn::Str(Cow::Borrowed("3")))]
#[case::float_as_int(Edn::Float(1.0))]
fn test_int_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(i32::from_edn(&edn).is_err());
    assert!(i64::from_edn(&edn).is_err());
    assert!(u8::from_edn(&edn).is_err());
}

#[rstest]
#[case::bool(Edn::Bool(true))]
#[case::int(Edn::Int(1))]
#[case::str(Edn::Str(Cow::Borrowed("1.0")))]
fn test_f64_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(f64::from_edn(&edn).is_err());
}

#[rstest]
#[case::bool(Edn::Bool(true))]
#[case::int(Edn::Int(1))]
fn test_f32_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(f32::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(65))]
#[case::str(Edn::Str(Cow::Borrowed("a")))]
fn test_char_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(char::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::bool(Edn::Bool(true))]
fn test_string_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(String::from_edn(&edn).is_err());
    assert!(<Cow<'_, str>>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::str(Edn::Str(Cow::Borrowed("a")))]
fn test_vec_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(Vec::<i32>::from_edn(&edn).is_err());
}

#[test]
fn test_array_from_edn_type_mismatch() {
    assert!(<[i32; 2]>::from_edn(&Edn::Int(1)).is_err());
}

#[test]
fn test_tuple_from_edn_type_mismatch() {
    assert!(<(i32, i32)>::from_edn(&Edn::Int(1)).is_err());
}

#[rstest]
#[case::too_few(1)]
#[case::too_many(3)]
fn test_tuple2_from_edn_wrong_arity(#[case] len: usize) {
    let items: Vec<Edn> = (0..len as i64).map(Edn::Int).collect();
    let edn = Edn::Vector(EdnSeq::from(items));
    assert!(<(i32, i32)>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
fn test_hashmap_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(HashMap::<String, i32>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
fn test_btreemap_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(BTreeMap::<String, i32>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
fn test_hashset_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(HashSet::<i32>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::vector(Edn::Vector(EdnSeq::from(vec![Edn::Int(1)])))]
fn test_btreeset_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(BTreeSet::<i32>::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::str(Edn::Str(Cow::Borrowed("kw")))]
fn test_keyword_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(EdnKeyword::from_edn(&edn).is_err());
}

#[rstest]
#[case::int(Edn::Int(1))]
#[case::str(Edn::Str(Cow::Borrowed("sym")))]
fn test_symbol_from_edn_type_mismatch(#[case] edn: Edn) {
    assert!(EdnSymbol::from_edn(&edn).is_err());
}

#[rstest]
#[case::int("1", "int")]
#[case::vector("[]", "vector")]
fn test_edn_map_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
    let edn = read_string(input).unwrap();
    let error = DeError::TypeMismatch {
        expected: "map",
        got,
        path: Vec::new(),
    };
    assert_eq!(EdnMap::from_edn(&edn), Err(error.clone()));
    assert_eq!(EdnMap::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::int("1", "int")]
#[case::vector("[]", "vector")]
fn test_edn_set_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
    let edn = read_string(input).unwrap();
    let error = DeError::TypeMismatch {
        expected: "set",
        got,
        path: Vec::new(),
    };
    assert_eq!(EdnSet::from_edn(&edn), Err(error.clone()));
    assert_eq!(EdnSet::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::int("1", "int")]
#[case::map("{}", "map")]
fn test_edn_seq_from_edn_error(#[case] input: &str, #[case] got: &'static str) {
    let edn = read_string(input).unwrap();
    let error = DeError::TypeMismatch {
        expected: "vector",
        got,
        path: Vec::new(),
    };
    assert_eq!(EdnSeq::from_edn(&edn), Err(error.clone()));
    assert_eq!(EdnSeq::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::i8_over(Edn::Int(200), "i8")]
#[case::i16_over(Edn::Int(100_000), "i16")]
#[case::u8_over(Edn::Int(300), "u8")]
#[case::u16_over(Edn::Int(100_000), "u16")]
#[case::u32_over(Edn::Int(i64::MAX), "u32")]
#[case::u8_neg(Edn::Int(-1), "u8")]
fn test_int_from_edn_out_of_range(#[case] edn: Edn, #[case] target: &str) {
    match target {
        "i8" => assert!(i8::from_edn(&edn).is_err()),
        "i16" => assert!(i16::from_edn(&edn).is_err()),
        "u8" => assert!(u8::from_edn(&edn).is_err()),
        "u16" => assert!(u16::from_edn(&edn).is_err()),
        "u32" => assert!(u32::from_edn(&edn).is_err()),
        _ => unreachable!(),
    }
}

#[test]
fn test_symbol_roundtrip() {
    let s = EdnSymbol::new("foo/bar");
    let e = s.to_edn();
    assert_eq!(EdnSymbol::from_edn(&e).unwrap(), s);
}

#[test]
fn test_str_to_edn() {
    let e = "hello".to_edn();
    assert_eq!(e, Edn::Str(Cow::Owned("hello".to_owned())));
}

#[test]
fn test_cow_str_to_edn() {
    let cow: Cow<'_, str> = Cow::Borrowed("test");
    let e = cow.to_edn();
    assert_eq!(e, Edn::Str(Cow::Owned("test".to_owned())));
}

#[test]
fn test_hashmap_roundtrip() {
    let mut m = HashMap::new();
    m.insert("x".to_string(), 10i32);
    let e = m.to_edn();
    assert_eq!(HashMap::<String, i32>::from_edn(&e).unwrap(), m);
}

#[test]
fn test_hashset_roundtrip() {
    let mut s = HashSet::new();
    s.insert(5i32);
    s.insert(10i32);
    let e = s.to_edn();
    assert_eq!(HashSet::<i32>::from_edn(&e).unwrap(), s);
}

#[cfg(feature = "indexmap")]
#[rstest]
#[case::empty("{}", IndexMap::new())]
#[case::entries("{3 false 1 true}", IndexMap::from([(1, true), (3, false)]))]
fn test_index_map_from_edn(#[case] input: &str, #[case] entries: IndexMap<i64, bool>) {
    let tree = read_string(input).unwrap();
    assert_eq!(IndexMap::<i64, bool>::from_edn(&tree).unwrap(), entries);
    assert_eq!(IndexMap::<i64, bool>::from_edn_str(input).unwrap(), entries);
    assert_eq!(entries.to_edn(), tree);
}

#[cfg(feature = "indexmap")]
#[rstest]
#[case::container("[]", "map", "vector")]
#[case::key("{:x true}", "int", "keyword")]
#[case::value("{1 7}", "bool", "int")]
fn test_index_map_from_edn_error(
    #[case] input: &str,
    #[case] expected: &'static str,
    #[case] got: &'static str,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(
        IndexMap::<i64, bool>::from_edn(&tree),
        Err(DeError::TypeMismatch {
            expected,
            got,
            path: vec![]
        })
    );
}

#[rstest]
#[case::list(r#"("λ" "a\nb"):end"#)]
#[case::vector(r#"["λ" "a\nb"]:end"#)]
fn test_edn_seq_from_edn_stream(#[case] input: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    let seq = EdnSeq::from_edn_stream(&mut stream).unwrap();
    let [Edn::Str(Cow::Borrowed(name)), Edn::Str(Cow::Owned(text))] = seq.as_ref() else {
        panic!("expected a borrowed name and a decoded string");
    };
    assert_eq!(*name, "λ");
    assert_eq!(name.as_ptr(), input[2..].as_ptr());
    assert_eq!(text, "a\nb");
    assert_eq!(stream.read_keyword_name(), Ok("end"));
}

#[rstest]
#[case::list("(1)", &[Edn::Int(1)])]
#[case::vector("[1 2]", &[Edn::Int(1), Edn::Int(2)])]
fn test_edn_seq_roundtrip(#[case] input: &str, #[case] expected: &[Edn<'_>]) {
    let tree = read_string(input).unwrap();
    for seq in [
        EdnSeq::from_edn(&tree).unwrap(),
        EdnSeq::from_edn_str(input).unwrap(),
    ] {
        let Edn::Vector(items) = seq.to_edn() else {
            panic!("expected a vector");
        };
        assert_eq!(items.as_ref(), expected);
    }
}

#[rstest]
fn test_edn_map_roundtrip() {
    let mut stream = EdnStreamDeserializer::new(r#"{:a "a\nb"}:end"#);
    let map = EdnMap::from_edn_stream(&mut stream).unwrap();
    assert_eq!(map.get_keyword("a"), Some(&Edn::string("a\nb")));
    assert_eq!(stream.read_keyword_name(), Ok("end"));
    let expected = EdnMap::from_iter([(Edn::keyword("a"), Edn::string("a\nb"))]);
    assert_eq!(EdnMap::from_edn(&map.to_edn()), Ok(expected));
}

#[rstest]
fn test_edn_set_roundtrip() {
    let mut stream = EdnStreamDeserializer::new(r#"#{"a" (1)}:end"#);
    let set = EdnSet::from_edn_stream(&mut stream).unwrap();
    assert!(set.contains(&Edn::Vector(vec![Edn::Int(1)].into())));
    assert_eq!(stream.read_keyword_name(), Ok("end"));
    let expected = EdnSet::from_iter([Edn::string("a"), Edn::List(vec![Edn::Int(1)].into())]);
    assert_eq!(EdnSet::from_edn(&set.to_edn()), Ok(expected));
}

#[test]
fn test_edn_passthrough_to_edn() {
    let edn = Edn::Int(7);
    let owned = edn.to_edn();
    assert_eq!(owned, Edn::Int(7));
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::integer("9223372036854775808N")]
#[case::decimal("1.00M")]
fn test_edn_to_edn_bignum(#[case] input: &str) {
    let copied = read_string(input).unwrap().to_edn();
    assert_eq!(copied.to_string(), input);
}

#[test]
fn test_option_some_wraps_nil() {
    let edn = Edn::Nil;
    assert_eq!(<Option<i32>>::from_edn(&edn).unwrap(), None);
}

#[test]
fn test_option_none_to_edn() {
    assert_eq!(None::<i32>.to_edn(), Edn::Nil);
}

#[test]
fn test_f32_roundtrip() {
    let v = 2.5f32;
    let e = v.to_edn();
    let back = f32::from_edn(&e).unwrap();
    assert!((back - v).abs() < 1e-6);
}

#[test]
fn test_tuple2_roundtrip() {
    let t = (1i32, 2i32);
    let e = t.to_edn();
    assert_eq!(<(i32, i32)>::from_edn(&e).unwrap(), t);
}

#[test]
fn test_tuple4_roundtrip() {
    let t = (1i32, 2i32, 3i32, 4i32);
    let e = t.to_edn();
    assert_eq!(<(i32, i32, i32, i32)>::from_edn(&e).unwrap(), t);
}

#[rstest]
fn test_array_to_edn() {
    let edn = [10i32, 20].to_edn();
    assert_eq!(edn.as_vector().unwrap(), &[Edn::Int(10), Edn::Int(20)]);
    assert_eq!(Vec::<i32>::from_edn(&edn).unwrap(), vec![10, 20]);
}

#[test]
fn test_btreeset_to_edn() {
    let mut s = BTreeSet::new();
    s.insert(3i32);
    let e = s.to_edn();
    assert!(matches!(e, Edn::Set(_)));
}

#[test]
fn test_hashset_to_edn() {
    let mut s = HashSet::new();
    s.insert(3i32);
    let e = s.to_edn();
    assert!(matches!(e, Edn::Set(_)));
}

#[rstest]
#[case::list("(1) (2 3 4 5 6) :end")]
#[case::vector("[1] [2 3 4 5 6] :end")]
fn test_tuple_from_edn_stream(#[case] input: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    let one = <(i64,)>::from_edn_stream(&mut stream).unwrap();
    let five = <(i64, i64, i64, i64, i64)>::from_edn_stream(&mut stream).unwrap();
    assert_eq!(one, (1,));
    assert_eq!(five, (2, 3, 4, 5, 6));
    let forms = read_all(input).unwrap();
    assert_eq!(<(i64,)>::from_edn(&forms[0]), Ok(one));
    assert_eq!(<(i64, i64, i64, i64, i64)>::from_edn(&forms[1]), Ok(five));
    assert_eq!(stream.read_keyword_name(), Ok("end"));
    let Edn::Vector(single) = one.to_edn() else {
        panic!("expected vector")
    };
    assert_eq!(single.as_ref(), &[Edn::Int(1)]);
    let Edn::Vector(many) = five.to_edn() else {
        panic!("expected vector")
    };
    assert_eq!(
        many.as_ref(),
        &[
            Edn::Int(2),
            Edn::Int(3),
            Edn::Int(4),
            Edn::Int(5),
            Edn::Int(6)
        ]
    );
}

#[rstest]
#[case::long("[1 2]", ParseError::UnexpectedToken { offset: 3, found: '2' })]
#[case::short("()", ParseError::InvalidNumber { offset: 1 })]
fn test_tuple1_from_edn_str_error(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(<(i64,)>::from_edn_str(input), Err(error.into()));
}

#[rstest]
#[case::long("[1 2 3 4 5 6]", ParseError::UnexpectedToken { offset: 11, found: '6' })]
#[case::short("(1 2 3 4)", ParseError::InvalidNumber { offset: 8 })]
fn test_tuple5_from_edn_str_error(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(
        <(i64, i64, i64, i64, i64)>::from_edn_str(input),
        Err(error.into())
    );
}

#[rstest]
fn test_tuple_from_edn_stream_nested() {
    let input = r#"(false 3.0 -1e-3 \λ :app/id [nil nilx] (2 3) "é")"#;
    let mut de = EdnStreamDeserializer::new(input);
    let value = <(
        bool,
        f32,
        f64,
        char,
        EdnKeyword,
        Vec<Option<EdnSymbol>>,
        [u8; 2],
        Cow<str>,
    )>::from_edn_stream(&mut de)
    .unwrap();
    assert_eq!(
        value,
        (
            false,
            3.0,
            -0.001,
            'λ',
            EdnKeyword::new("app/id"),
            vec![None, Some(EdnSymbol::new("nilx"))],
            [2, 3],
            Cow::Borrowed("é")
        )
    );
    assert!(matches!(value.7, Cow::Borrowed("é")));
    de.expect_eof().unwrap();
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::integer("-17", -17)]
#[case::suffix("17N", 17)]
#[case::large("9223372036854775808N", 9223372036854775808)]
#[case::promoted("-9223372036854775809", -9223372036854775809)]
fn test_big_int_from_edn(#[case] input: &str, #[case] expected: i128) {
    let integer = BigInt::from(expected);
    let tree = read_string(input).unwrap();
    assert_eq!(BigInt::from_edn(&tree).unwrap(), integer);
    assert_eq!(BigInt::from_edn_str(input).unwrap(), integer);
    assert_eq!(integer.to_edn(), Edn::BigInt(integer));
}

#[cfg(feature = "bignum")]
#[rstest]
fn test_big_int_from_edn_error() {
    assert_eq!(
        BigInt::from_edn(&Edn::Float(1.0)),
        Err(DeError::TypeMismatch {
            expected: "bigint",
            got: "float",
            path: vec![]
        })
    );
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::integer("17M", 17, 0)]
#[case::fraction("-3.125M", -3125, 3)]
#[case::exponent("125e-7M", 125, 7)]
fn test_big_decimal_from_edn(#[case] input: &str, #[case] coefficient: i64, #[case] scale: i64) {
    let decimal = BigDecimal::new(coefficient.into(), scale);
    let wrapped = EdnBigDecimal::new(decimal.clone());
    let tree = Edn::BigDecimal(wrapped.clone());
    assert_eq!(BigDecimal::from_edn(&tree).unwrap(), decimal);
    assert_eq!(BigDecimal::from_edn_str(input).unwrap(), decimal);
    assert_eq!(decimal.to_edn(), tree);
    assert_eq!(EdnBigDecimal::from_edn(&tree).unwrap(), wrapped);
    assert_eq!(EdnBigDecimal::from_edn_str(input).unwrap(), wrapped);
    assert_eq!(wrapped.to_edn(), tree);
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::float(Edn::Float(3.125), "float")]
#[case::integer(Edn::Int(17), "int")]
fn test_big_decimal_from_edn_error(#[case] value: Edn<'_>, #[case] got: &'static str) {
    let error = DeError::TypeMismatch {
        expected: "bigdecimal",
        got,
        path: vec![],
    };
    assert_eq!(BigDecimal::from_edn(&value), Err(error.clone()));
    assert_eq!(EdnBigDecimal::from_edn(&value), Err(error));
}
