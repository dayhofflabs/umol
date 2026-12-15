use std::borrow::Cow;
use std::collections::HashMap;

use ::serde::de::{MapAccess, SeqAccess};
use ::serde::Deserialize;
use rstest::rstest;

use super::{
    from_str, from_str_with, from_value, from_value_ref, EdnDeserializer, EdnMapAccess,
    EdnSeqAccess, StreamDeserializer,
};
use crate::serde::{DynEdn, EdnTagged};
use crate::{
    read_string, DeError, DuplicateKeyPolicy, Edn, EdnError, EdnKeyword, EdnMap, EdnSet, EdnSymbol,
    ParseConfig, ParseError,
};

/// Permit unqualified variant tags such as `#Variant`.
fn from_str_permissive<'a, T: Deserialize<'a>>(s: &'a str) -> T {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    from_str_with(s, &config).unwrap()
}

#[rstest]
#[case::positive("12", 12i64)]
#[case::negative("-1", -1i64)]
#[case::zero("0", 0i64)]
fn test_deserialize_i64(#[case] input: &str, #[case] expected: i64) {
    assert_eq!(from_str::<i64>(input).unwrap(), expected);
}

#[rstest]
#[case::positive("12", 12u32)]
#[case::zero("0", 0u32)]
fn test_deserialize_u32(#[case] input: &str, #[case] expected: u32) {
    assert_eq!(from_str::<u32>(input).unwrap(), expected);
}

#[rstest]
#[case::overflow("256")]
#[case::negative("-1")]
fn test_deserialize_u8_error(#[case] input: &str) {
    assert!(from_str::<u8>(input).is_err());
}

#[rstest]
#[case::fractional("2.5", 2.5f64)]
#[case::from_int("12", 12.0f64)]
#[case::negative("-0.5", -0.5f64)]
fn test_deserialize_f64(#[case] input: &str, #[case] expected: f64) {
    assert!((from_str::<f64>(input).unwrap() - expected).abs() < 1e-10);
}

#[rstest]
#[case::true_val("true", true)]
#[case::false_val("false", false)]
fn test_deserialize_bool(#[case] input: &str, #[case] expected: bool) {
    assert_eq!(from_str::<bool>(input).unwrap(), expected);
}

#[test]
fn test_deserialize_char() {
    assert_eq!(from_str::<char>(r"\a").unwrap(), 'a');
}

#[rstest]
#[case::simple(r#""hello""#, "hello")]
#[case::quotes(r#""with \"quotes\"""#, "with \"quotes\"")]
#[case::newline(r#""line\nbreak""#, "line\nbreak")]
fn test_deserialize_string(#[case] input: &str, #[case] expected: &str) {
    assert_eq!(from_str::<String>(input).unwrap(), expected);
}

#[test]
fn test_deserialize_keyword_as_string() {
    assert_eq!(from_str::<String>(":foo").unwrap(), "foo");
}

#[rstest]
#[case::some("12", Some(12i64))]
#[case::none("nil", None)]
fn test_deserialize_option(#[case] input: &str, #[case] expected: Option<i64>) {
    assert_eq!(from_str::<Option<i64>>(input).unwrap(), expected);
}

#[rstest]
#[case::vector("[1 2 3]", vec![1, 2, 3])]
#[case::list("(1 2 3)", vec![1, 2, 3])]
#[case::empty("[]", vec![])]
fn test_deserialize_vec(#[case] input: &str, #[case] expected: Vec<i64>) {
    assert_eq!(from_str::<Vec<i64>>(input).unwrap(), expected);
}

#[derive(Debug, Deserialize, PartialEq)]
struct Point {
    x: f64,
    y: f64,
}

#[test]
fn test_deserialize_struct() {
    let input = "{:x 1.0 :y 2.0}";
    assert_eq!(from_str::<Point>(input).unwrap(), Point { x: 1.0, y: 2.0 });
}

#[test]
fn test_deserialize_struct_from_nil() {
    assert!(from_str::<Point>("nil").is_err());
}

#[derive(Debug, Deserialize, PartialEq)]
struct OptionalFields {
    name: String,
    age: Option<i64>,
}

#[test]
fn test_deserialize_struct_optional_field() {
    let input = r#"{:name "Alice" :age 30}"#;
    assert_eq!(
        from_str::<OptionalFields>(input).unwrap(),
        OptionalFields {
            name: "Alice".into(),
            age: Some(30)
        },
    );
}

#[test]
fn test_deserialize_hashmap() {
    let input = r#"{"a" 1 "b" 2}"#;
    let m: HashMap<String, i64> = from_str(input).unwrap();
    assert_eq!(m.len(), 2);
    assert_eq!(m["a"], 1);
    assert_eq!(m["b"], 2);
}

#[rstest]
fn test_from_str_map_keys() {
    let input = r#"{:k 1 k 2 "k" 3 9 4}"#;
    let expected = HashMap::from([
        (DynEdn::new(Edn::Keyword(EdnKeyword::new("k"))), 1),
        (DynEdn::new(Edn::Symbol(EdnSymbol::new("k"))), 2),
        (DynEdn::new(Edn::Str("k".into())), 3),
        (DynEdn::new(Edn::Int(9)), 4),
    ]);
    assert_eq!(from_str::<HashMap<DynEdn, i64>>(input), Ok(expected));
}

#[derive(Debug, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
enum Color {
    Red,
    Green,
    Blue,
}

#[rstest]
#[case::red(":red", Color::Red)]
#[case::green(":green", Color::Green)]
#[case::blue(":blue", Color::Blue)]
fn test_deserialize_enum(#[case] input: &str, #[case] expected: Color) {
    assert_eq!(from_str::<Color>(input).unwrap(), expected);
}

#[test]
fn test_deserialize_tuple() {
    let input = "[1 2 3]";
    assert_eq!(from_str::<(i64, i64, i64)>(input).unwrap(), (1, 2, 3));
}

#[derive(Debug, Deserialize, PartialEq)]
struct Nested {
    point: Point,
    label: String,
}

#[test]
fn test_deserialize_nested() {
    let input = r#"{:point {:x 3.0 :y 4.0} :label "origin"}"#;
    assert_eq!(
        from_str::<Nested>(input).unwrap(),
        Nested {
            point: Point { x: 3.0, y: 4.0 },
            label: "origin".into(),
        },
    );
}

#[test]
fn test_deserialize_tagged_unwraps() {
    // Unknown tags produce Tagged(...) which is stripped during deserialization.
    let val = read_string("#my/custom [1 2 3]").unwrap();
    let v: Vec<i64> = Vec::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(v, vec![1, 2, 3]);
}

#[test]
fn test_deserialize_unit() {
    assert_eq!(from_str::<()>("nil").unwrap(), ());
}

#[test]
fn test_deserialize_newtype_struct() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Wrapper(i64);
    assert_eq!(from_str::<Wrapper>("12").unwrap(), Wrapper(12));
}

#[rstest]
#[case::integer("{:x 1.0 12 99 :y 2.0}")]
#[case::string(r#"{:x 1.0 "12" 99 :y 2.0}"#)]
#[case::mixed(r#"{x 1.0 12 99 "y" 2.0}"#)]
fn test_from_str_identifier(#[case] input: &str) {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Reading {
        #[serde(rename = "12")]
        value: i64,
    }

    let expected = Point { x: 1.0, y: 2.0 };
    let val = read_string(input).unwrap();
    assert_eq!(Point::deserialize(EdnDeserializer(val)).unwrap(), expected);
    assert_eq!(from_str::<Point>(input).unwrap(), expected);
    assert_eq!(from_str::<Reading>(input), Ok(Reading { value: 99 }));
}

#[rstest]
#[case::nan(Edn::Float(f64::NAN))]
#[case::nested(Edn::Vector(vec![Edn::Int(2), Edn::Float(f64::INFINITY)].into()))]
#[case::tag(Edn::Tagged("ex/ab'".into(), Box::new(Edn::Nil)))]
fn test_from_value_identifier_error(#[case] key: Edn<'_>) {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Record {
        #[serde(rename = "<unprintable>")]
        value: i64,
    }

    let map = Edn::Map(EdnMap::from_iter([(key, Edn::Int(9))]));
    assert_eq!(
        from_value::<Record>(map),
        Err(EdnError::De(DeError::Unsupported("unprintable map key")))
    );
}

#[test]
fn test_deserialize_struct_non_string_key_denied() {
    #[derive(Debug, Deserialize, PartialEq)]
    #[serde(deny_unknown_fields)]
    struct Strict {
        x: f64,
        y: f64,
    }

    let val = read_string("{:x 1.0 12 99 :y 2.0}").unwrap();
    assert!(Strict::deserialize(EdnDeserializer(val)).is_err());
    assert!(from_str::<Strict>("{:x 1.0 12 99 :y 2.0}").is_err());
}

#[test]
fn test_deserialize_f32() {
    assert!((from_str::<f32>("2.5").unwrap() - 2.5f32).abs() < 1e-5);
    assert!((from_str::<f32>("12").unwrap() - 12.0f32).abs() < 1e-5);
}

#[rstest]
#[case::three_values("1 2 3", vec![1, 2, 3])]
#[case::extra_whitespace("  1  2  3  ", vec![1, 2, 3])]
#[case::empty("", vec![])]
#[case::single("7", vec![7])]
fn test_stream_deserializer_next_integer(#[case] input: &str, #[case] expected: Vec<i64>) {
    let results: Result<Vec<i64>, _> = StreamDeserializer::new(input).collect();
    assert_eq!(results.unwrap(), expected);
}

#[rstest]
fn test_stream_deserializer_next_record() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Record {
        name: String,
        value: i64,
    }
    let input = r#"{:name "a" :value 1} {:name "b" :value 2}"#;
    let results: Vec<Record> = StreamDeserializer::new(input)
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(
        results,
        vec![
            Record {
                name: "a".into(),
                value: 1
            },
            Record {
                name: "b".into(),
                value: 2
            },
        ]
    );
}

#[rstest]
fn test_stream_deserializer_collect_error() {
    let input = "1 2 [invalid";
    let results: Vec<_> = StreamDeserializer::<i64>::new(input).collect();
    assert_eq!(
        results,
        vec![
            Ok(1),
            Ok(2),
            Err(EdnError::Parse(ParseError::UnexpectedEof {
                offset: input.len()
            })),
        ]
    );
}

#[rstest]
fn test_stream_deserializer_next_conversion_and_parse_errors() {
    let input = "true 2 [";
    let mut iter = StreamDeserializer::<i64>::new(input);
    assert!(matches!(
        iter.next(),
        Some(Err(EdnError::De(DeError::Custom(_))))
    ));
    assert_eq!(iter.next(), Some(Ok(2)));
    assert_eq!(
        iter.next(),
        Some(Err(EdnError::Parse(ParseError::UnexpectedEof {
            offset: input.len(),
        })))
    );
    assert_eq!(iter.next(), None);
}

#[rstest]
#[case::unclosed("1 [invalid 3", ParseError::UnexpectedEof { offset: 12 })]
#[case::invalid_then_valid("1 ;é\r] 3", ParseError::UnexpectedToken { offset: 6, found: ']' })]
#[case::discard("1 #_ ;tail", ParseError::UnexpectedEof { offset: 10 })]
fn test_stream_deserializer_next_error(#[case] input: &str, #[case] error: ParseError) {
    let mut iter = StreamDeserializer::<i64>::new(input);
    assert_eq!(iter.next(), Some(Ok(1)));
    assert_eq!(iter.next(), Some(Err(EdnError::Parse(error))));
    assert_eq!(iter.next(), None);
}

#[rstest]
#[case::sequence(vec![Edn::Int(3), Edn::Int(7)].into_iter())]
#[case::set(EdnSet::from_iter([Edn::Int(3), Edn::Int(7)]).into_iter())]
fn test_edn_seq_access_size_hint(#[case] iter: impl ExactSizeIterator<Item = Edn<'static>>) {
    let mut access = EdnSeqAccess(iter);
    assert_eq!(access.size_hint(), Some(2));
    let first = access.next_element::<i64>().unwrap().unwrap();
    assert_eq!(access.size_hint(), Some(1));
    let second = access.next_element::<i64>().unwrap().unwrap();
    assert_eq!(access.size_hint(), Some(0));
    assert_eq!(access.next_element::<i64>(), Ok(None));
    let mut elements = [first, second];
    elements.sort_unstable();
    assert_eq!(elements, [3, 7]);
}

#[rstest]
fn test_edn_map_access_size_hint() {
    let map = EdnMap::from_iter([(Edn::Int(2), Edn::Int(3)), (Edn::Int(5), Edn::Int(7))]);
    let mut access = EdnMapAccess::new(map);
    assert_eq!(access.size_hint(), Some(2));
    let key = access.next_key::<i64>().unwrap().unwrap();
    assert_eq!(access.size_hint(), Some(1));
    let value = access.next_value::<i64>().unwrap();
    assert_eq!(access.size_hint(), Some(1));
    let second = access.next_entry::<i64, i64>().unwrap().unwrap();
    assert_eq!(access.size_hint(), Some(0));
    assert_eq!(access.next_key::<i64>(), Ok(None));
    assert_eq!(
        HashMap::from([(key, value), second]),
        HashMap::from([(2, 3), (5, 7)])
    );
}

#[derive(Debug, Deserialize, PartialEq)]
enum Shape {
    Empty,
    Circle(f64),
    Rect(f64, f64),
    Named {
        width: f64,
        height: f64,
    },
    #[serde(rename = "geom/Group")]
    Group(Vec<Shape>),
}

#[rstest]
#[case::unit(":Empty", Shape::Empty)]
#[case::unit_map("{:Empty nil}", Shape::Empty)]
#[case::newtype("{:Circle 5}", Shape::Circle(5.0))]
#[case::tuple("{:Rect [3 5]}", Shape::Rect(3.0, 5.0))]
#[case::named("{:Named {:height 5 :width 3}}", Shape::Named { width: 3.0, height: 5.0 })]
#[case::mixed(r#"{:Named {width 3 "height" 5}}"#, Shape::Named { width: 3.0, height: 5.0 })]
#[case::renamed(
    "{:geom/Group [:Empty {:Circle 5} {:Rect [3 5]}]}",
    Shape::Group(vec![Shape::Empty, Shape::Circle(5.0), Shape::Rect(3.0, 5.0)])
)]
fn test_edn_deserializer_deserialize_enum(#[case] input: &str, #[case] expected: Shape) {
    let tree = read_string(input).unwrap();
    assert_eq!(from_str::<Shape>(input).unwrap(), expected);
    assert_eq!(
        from_str_with::<Shape>(input, &ParseConfig::default()).unwrap(),
        expected
    );
    assert_eq!(from_value_ref::<Shape>(&tree).unwrap(), expected);
    assert_eq!(from_value::<Shape>(tree.into_owned()).unwrap(), expected);
    let mut iter = StreamDeserializer::<Shape>::new(input);
    assert_eq!(iter.next(), Some(Ok(expected)));
    assert_eq!(iter.next(), None);
}

#[rstest]
#[case::string_key(r#"{"Circle" 5}"#, "keyword", "string")]
#[case::symbol_key("{Circle 5}", "keyword", "symbol")]
#[case::integer_key("{3 5}", "keyword", "int")]
#[case::unit("{:Empty 5}", "nil", "int")]
#[case::newtype("{:Circle [5]}", "number", "vector")]
#[case::list("{:Rect (3 5)}", "vector", "list")]
#[case::set("{:Rect #{3 5}}", "vector", "set")]
#[case::named("{:Named [3 5]}", "map", "vector")]
#[case::nil("{:Named nil}", "map", "nil")]
fn test_edn_deserializer_deserialize_enum_type_error(
    #[case] input: &str,
    #[case] expected: &'static str,
    #[case] got: &'static str,
) {
    assert_eq!(
        from_str::<Shape>(input),
        Err(EdnError::De(DeError::TypeMismatch {
            expected,
            got,
            path: vec![]
        }))
    );
}

#[rstest]
#[case::empty("{}")]
#[case::extra_key("{:Circle 5 :Rect [3 5]}")]
#[case::unknown("{:Group []}")]
#[case::short("{:Rect [3]}")]
#[case::long("{:Rect [3 5 7]}")]
#[case::missing_field("{:Named {:width 3}}")]
fn test_edn_deserializer_deserialize_enum_error(#[case] input: &str) {
    assert!(matches!(
        from_str::<Shape>(input),
        Err(EdnError::De(DeError::Custom(_)))
    ));
}

#[rstest]
fn test_from_str_with_enum() {
    let input = "{:Circle 3 :Circle 5}";
    let config = ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    };
    assert_eq!(
        from_str::<Shape>(input),
        Err(EdnError::Parse(ParseError::DuplicateKey { offset: 11 }))
    );
    assert_eq!(from_str_with(input, &config), Ok(Shape::Circle(5.0)));
    let forms = format!("{input} :Empty {{:Rect [3 5]}}");
    let shapes = StreamDeserializer::with_config(&forms, config).collect::<Result<Vec<Shape>, _>>();
    assert_eq!(
        shapes,
        Ok(vec![
            Shape::Circle(5.0),
            Shape::Empty,
            Shape::Rect(3.0, 5.0)
        ])
    );
}

#[rstest]
fn test_from_str_tagged_enum() {
    let input = "#geom/shape {:Circle 5}";
    assert_eq!(
        from_str(input),
        Ok(EdnTagged::new("geom/shape", Shape::Circle(5.0)))
    );
    let map = [(Edn::keyword("Circle"), Edn::Int(5))]
        .into_iter()
        .collect();
    assert_eq!(
        from_str::<DynEdn>(input).unwrap().into_edn(),
        Edn::Tagged("geom/shape".into(), Box::new(Edn::Map(map)))
    );
}

#[rstest]
#[case::circle("#Circle 2.5", Shape::Circle(2.5))]
#[case::rect("#Rect [1.0 2.0]", Shape::Rect(1.0, 2.0))]
#[case::named("#Named {:width 5.0 :height 10.0}", Shape::Named { width: 5.0, height: 10.0 })]
#[case::mixed(r#"#Named {width 3 "height" 5}"#, Shape::Named { width: 3.0, height: 5.0 })]
fn test_from_str_with_tagged_variant(#[case] input: &str, #[case] expected: Shape) {
    assert_eq!(from_str_permissive::<Shape>(input), expected);
}

#[derive(Debug, Deserialize, PartialEq)]
enum UnitEnum {
    Red,
}

#[test]
fn test_deserialize_tagged_unit_variant() {
    let val: UnitEnum = from_str_permissive("#Red nil");
    assert_eq!(val, UnitEnum::Red);
}

#[rstest]
#[case::int("#Red 1")]
#[case::map("#Red {:a 1}")]
#[case::vector("#Red [1 2]")]
#[case::string("#Red \"hello\"")]
fn test_deserialize_tagged_unit_variant_error(#[case] input: &str) {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    assert!(from_str_with::<UnitEnum>(input, &config).is_err());
}

#[test]
fn test_from_value_set_as_vec() {
    let mut s = EdnSet::new();
    s.insert(Edn::Int(1));
    s.insert(Edn::Int(2));
    s.insert(Edn::Int(3));
    let v: Vec<i64> = from_value(Edn::Set(s)).unwrap();
    assert_eq!(v.len(), 3);
}

#[test]
fn test_from_value_map() {
    let val = read_string(r#"{"x" 1 "y" 2}"#).unwrap();
    let m: HashMap<String, i64> = from_value(val).unwrap();
    assert_eq!(m["x"], 1);
    assert_eq!(m["y"], 2);
}

#[test]
fn test_from_value_map_error() {
    let err = from_value::<HashMap<String, i64>>(Edn::Int(5));
    assert!(err.is_err());
}

#[rstest]
#[case::positive(7i64, 7i8)]
#[case::negative(-1, -1i8)]
fn test_from_value_i8(#[case] input: i64, #[case] expected: i8) {
    assert_eq!(from_value::<i8>(Edn::Int(input)).unwrap(), expected);
}

#[test]
fn test_from_value_i8_error() {
    assert!(from_value::<i8>(Edn::Int(200)).is_err());
    assert!(from_value::<i8>(Edn::Bool(true)).is_err());
}

#[rstest]
#[case::in_range(300i64, 300i16)]
fn test_from_value_i16(#[case] input: i64, #[case] expected: i16) {
    assert_eq!(from_value::<i16>(Edn::Int(input)).unwrap(), expected);
}

#[test]
fn test_from_value_i16_error() {
    assert!(from_value::<i16>(Edn::Int(40000)).is_err());
}

#[test]
fn test_from_value_int_narrowing() {
    assert_eq!(from_value::<i32>(Edn::Int(100000)).unwrap(), 100000i32);
    assert_eq!(from_value::<u16>(Edn::Int(1000)).unwrap(), 1000u16);
    assert_eq!(from_value::<u32>(Edn::Int(100000)).unwrap(), 100000u32);
    assert_eq!(from_value::<u64>(Edn::Int(100)).unwrap(), 100u64);
    assert!(from_value::<i32>(Edn::Int(i64::MAX)).is_err());
}

#[test]
fn test_from_value_u64_error() {
    assert!(from_value::<u64>(Edn::Int(-1)).is_err());
    assert!(from_value::<u64>(Edn::Bool(true)).is_err());
}

#[test]
fn test_from_value_f32() {
    let v = from_value::<f32>(Edn::Float(2.5)).unwrap();
    assert!((v - 2.5f32).abs() < 1e-5);
    let v = from_value::<f32>(Edn::Int(7)).unwrap();
    assert!((v - 7.0f32).abs() < 1e-5);
}

#[test]
fn test_from_value_float_error() {
    assert!(from_value::<f32>(Edn::Bool(true)).is_err());
    assert!(from_value::<f64>(Edn::Bool(true)).is_err());
}

#[test]
fn test_from_value_string() {
    let v = from_value::<String>(Edn::Str(Cow::Owned("hello".into()))).unwrap();
    assert_eq!(v, "hello");
}

#[test]
fn test_from_value_bytes_error() {
    let val = read_string("nil").unwrap();
    assert!(from_value::<&[u8]>(val).is_err());
}

#[test]
fn test_from_value_unit_struct() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Marker;
    assert_eq!(from_value::<Marker>(Edn::Nil).unwrap(), Marker);
}

#[test]
fn test_from_value_tuple_struct() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Pair(i64, i64);
    let val = read_string("[3 4]").unwrap();
    assert_eq!(from_value::<Pair>(val).unwrap(), Pair(3, 4));
}

#[rstest]
#[case::symbol(Edn::Symbol(EdnSymbol::new("red")))]
#[case::string(Edn::Str(Cow::Borrowed("red")))]
fn test_from_value_enum_as_red(#[case] input: Edn<'static>) {
    assert_eq!(
        Color::deserialize(EdnDeserializer(input)).unwrap(),
        Color::Red
    );
}

#[test]
fn test_from_value_struct_from_nil() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Opt {
        x: Option<i64>,
    }
    let val = from_value::<Opt>(Edn::Nil).unwrap();
    assert_eq!(val, Opt { x: None });
}

#[test]
fn test_from_value_struct_error_non_map() {
    assert!(from_value::<Point>(Edn::Int(5)).is_err());
}

#[test]
fn test_stream_deserializer_with_config() {
    let config = ParseConfig::default();
    let results: Vec<i64> = StreamDeserializer::with_config("1 2", config)
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(results, vec![1, 2]);
}

#[test]
fn test_from_value_bool() {
    assert!(from_value::<bool>(Edn::Bool(true)).unwrap());
    assert!(!from_value::<bool>(Edn::Bool(false)).unwrap());
}

#[test]
fn test_from_value_i64() {
    assert_eq!(from_value::<i64>(Edn::Int(99)).unwrap(), 99i64);
}

#[test]
fn test_from_value_char() {
    assert_eq!(from_value::<char>(Edn::Char('z')).unwrap(), 'z');
}

#[test]
fn test_from_value_unit() {
    assert_eq!(from_value::<()>(Edn::Nil).unwrap(), ());
}

#[rstest]
#[case::list("(1 2 3)", vec![1, 2, 3])]
#[case::vector("[4 5]", vec![4, 5])]
fn test_from_value_vec(#[case] input: &str, #[case] expected: Vec<i64>) {
    let val = read_string(input).unwrap();
    let v: Vec<i64> = from_value(val).unwrap();
    assert_eq!(v, expected);
}

#[rstest]
#[case::keyword(Edn::Keyword(EdnKeyword::new("hello")), "hello")]
#[case::symbol(Edn::Symbol(EdnSymbol::new("world")), "world")]
fn test_from_value_atom_as_string(#[case] input: Edn<'static>, #[case] expected: &str) {
    let v = from_value::<String>(input).unwrap();
    assert_eq!(v, expected);
}

#[test]
fn test_from_value_float() {
    let v = from_value::<f64>(Edn::Float(1.618)).unwrap();
    assert!((v - 1.618).abs() < 1e-10);
}

#[rstest]
#[case::some(Edn::Int(7), Some(7))]
#[case::none(Edn::Nil, None)]
fn test_from_value_option(#[case] input: Edn<'static>, #[case] expected: Option<i64>) {
    assert_eq!(from_value::<Option<i64>>(input).unwrap(), expected);
}

#[test]
fn test_from_value_tuple() {
    let val = read_string("[1 2]").unwrap();
    let t: (i64, i64) = from_value(val).unwrap();
    assert_eq!(t, (1, 2));
}

#[test]
fn test_from_value_tagged_newtype_enum() {
    let val = Edn::Tagged(Cow::Borrowed("Circle"), Box::new(Edn::Float(5.0)));
    let s: Shape = Shape::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(s, Shape::Circle(5.0));
}

#[test]
fn test_from_value_tagged_tuple_enum() {
    let inner = Edn::Vector(vec![Edn::Float(1.0), Edn::Float(2.0)].into());
    let val = Edn::Tagged(Cow::Borrowed("Rect"), Box::new(inner));
    let s: Shape = Shape::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(s, Shape::Rect(1.0, 2.0));
}

#[test]
fn test_from_value_tagged_struct_enum() {
    let mut m = EdnMap::new();
    m.insert(Edn::keyword("width"), Edn::Float(3.0));
    m.insert(Edn::keyword("height"), Edn::Float(4.0));
    let val = Edn::Tagged(Cow::Borrowed("Named"), Box::new(Edn::Map(m)));
    let s: Shape = Shape::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(
        s,
        Shape::Named {
            width: 3.0,
            height: 4.0
        }
    );
}

#[test]
fn test_from_value_tagged_unit_enum() {
    let val = Edn::Tagged(Cow::Borrowed("Red"), Box::new(Edn::Nil));
    let e: UnitEnum = UnitEnum::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(e, UnitEnum::Red);
}

#[test]
fn test_from_value_tagged_unit_enum_error() {
    let val = Edn::Tagged(Cow::Borrowed("Red"), Box::new(Edn::Int(123)));
    assert!(UnitEnum::deserialize(EdnDeserializer(val)).is_err());
}

#[test]
fn test_from_value_enum_fallback() {
    assert!(from_value::<Color>(Edn::Int(0)).is_err());
}

#[test]
fn test_from_value_ignored_any() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Sparse {
        x: i64,
    }
    let val = read_string("{:x 1 :y 2 :z 3}").unwrap();
    let s: Sparse = Sparse::deserialize(EdnDeserializer(val)).unwrap();
    assert_eq!(s, Sparse { x: 1 });
}

#[test]
fn test_from_value_map_nil() {
    let m: HashMap<String, i64> = from_value(Edn::Nil).unwrap();
    assert!(m.is_empty());
}

#[test]
fn test_from_value_byte_buf_error() {
    let val = Edn::Str(Cow::Borrowed("data"));
    assert!(from_value::<Vec<u8>>(val).is_err());
}

#[test]
fn test_from_value_newtype_struct_2() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct W(i64);
    assert_eq!(from_value::<W>(Edn::Int(9)).unwrap(), W(9));
}

#[test]
fn test_from_value_tuple_struct_2() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct P(i64, i64);
    let val = read_string("[5 6]").unwrap();
    assert_eq!(from_value::<P>(val).unwrap(), P(5, 6));
}

#[test]
fn test_from_value_ref_deserializes_twice() {
    #[derive(Debug, Deserialize, PartialEq)]
    struct Name {
        name: String,
    }
    #[derive(Debug, Deserialize, PartialEq)]
    struct Count {
        count: i32,
    }
    let edn = read_string(r#"{:name "salt" :count 2}"#).unwrap();
    let a: Name = from_value_ref(&edn).unwrap();
    let b: Count = from_value_ref(&edn).unwrap();
    assert_eq!(
        a,
        Name {
            name: "salt".into()
        }
    );
    assert_eq!(b, Count { count: 2 });
    assert!(matches!(edn, Edn::Map(_)));
}
