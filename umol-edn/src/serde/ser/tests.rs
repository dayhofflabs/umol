use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};

use ::serde::{Deserialize, Serialize, Serializer};
use rstest::rstest;

use super::{
    to_string, to_string_pretty, to_string_with, to_value, EdnSerializer, EdnTreeSerializer,
};
use crate::serde::{from_str, from_value, DynEdn, EdnList, EdnSet, EdnTagged};
use crate::{read_string, Edn, EdnError, EdnKeyword, EdnSymbol, FormatConfig, SerError};

#[rstest]
#[case::true_val(true, "true")]
#[case::false_val(false, "false")]
fn test_serialize_bool(#[case] input: bool, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::positive(12i64, "12")]
#[case::negative(-1i64, "-1")]
#[case::zero(0i64, "0")]
fn test_serialize_i64(#[case] input: i64, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::positive(12u64, "12")]
#[case::zero(0u64, "0")]
fn test_serialize_u64(#[case] input: u64, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::fractional(2.5f64, "2.5")]
#[case::one(1.0f64, "1.0")]
#[case::integer_like(12.0f64, "12.0")]
fn test_serialize_f64(#[case] input: f64, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::nan(f64::NAN)]
#[case::inf(f64::INFINITY)]
#[case::neg_inf(f64::NEG_INFINITY)]
fn test_serialize_f64_error(#[case] input: f64) {
    assert!(to_string(&input).is_err());
}

#[rstest]
#[case::plain("hello", r#""hello""#)]
#[case::quotes("with \"quotes\"", r#""with \"quotes\"""#)]
#[case::newline("line\nbreak", r#""line\nbreak""#)]
#[case::tab("tab\there", r#""tab\there""#)]
#[case::carriage_return("a\rb", r#""a\rb""#)]
#[case::backslash(r"a\b", r#""a\\b""#)]
fn test_serialize_string(#[case] input: &str, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[test]
fn test_serialize_none() {
    assert_eq!(to_string(&None::<i64>).unwrap(), "nil");
}

#[test]
fn test_serialize_some() {
    assert_eq!(to_string(&Some(12i64)).unwrap(), "12");
}

#[test]
fn test_serialize_unit() {
    assert_eq!(to_string(&()).unwrap(), "nil");
}

#[test]
fn test_serialize_vec() {
    assert_eq!(to_string(&vec![1, 2, 3]).unwrap(), "[1 2 3]");
}

#[test]
fn test_serialize_empty_vec() {
    assert_eq!(to_string(&Vec::<i64>::new()).unwrap(), "[]");
}

#[test]
fn test_serialize_tuple() {
    assert_eq!(to_string(&(1, 2, 3)).unwrap(), "[1 2 3]");
}

#[rstest]
#[case::vector(r"[\[ 1 \( x \{ :k]")]
#[case::list(r"(\[ x \( :k \{ 1)")]
#[case::tagged(r"[#ex/char \[ x]")]
#[case::nested(r"[[] 1 {} x () :k #{\{} 2]")]
fn test_to_string_sequence(#[case] input: &str) {
    let value = DynEdn::parse(input).unwrap();
    let text = to_string(&value).unwrap();
    assert_eq!(text, input);
    assert_eq!(&read_string(&text).unwrap(), value.as_edn());
}

#[derive(Serialize)]
struct Run {
    ch: char,
    count: u8,
}

#[derive(Serialize)]
struct CharCount(char, u8);

#[derive(Serialize)]
enum Token {
    Pair(char, u8),
    Run { ch: char, count: u8 },
}

#[rstest]
#[case::tuple(('[', 1, '(', Color::Red, '{', 3), r"[\[ 1 \( :red \{ 3]")]
#[case::strings((1, "", "phenol", "λ🙂", false), r#"[1 "" "phenol" "λ🙂" false]"#)]
#[case::escapes(("a", "é\t\r\n\\\"例", "b"), r#"["a" "é\t\r\n\\\"例" "b"]"#)]
#[case::controls((true, "a\0\x08\x0cb", 2), "[true \"a\0\x08\x0cb\" 2]")]
#[case::string_map(BTreeMap::from([("λ", "a\nb")]), r#"{"λ" "a\nb"}"#)]
#[case::tuple_struct(CharCount('(', 2), r"[\( 2]")]
#[case::tuple_variant(Token::Pair('[', 3), r"{:Pair [\[ 3]}")]
#[case::map(BTreeMap::from([(1, '{'), (2, 'x')]), r"{1 \{ 2 \x}")]
#[case::keyword_map(
    BTreeMap::from([(EdnKeyword::new("a"), '{'), (EdnKeyword::new("b"), 'x')]),
    r"{:a \{ :b \x}"
)]
#[case::record(Run { ch: '{', count: 4 }, r"{:ch \{ :count 4}")]
#[case::struct_variant(Token::Run { ch: '{', count: 5 }, r"{:Run {:ch \{ :count 5}}")]
fn test_to_string_separator<T: Serialize>(#[case] value: T, #[case] expected: &str) {
    let text = to_string(&value).unwrap();
    assert_eq!(text, expected);
    assert_eq!(read_string(&text).unwrap(), to_value(&value).unwrap());
}

#[derive(Serialize)]
struct Point {
    x: f64,
    y: f64,
}

#[test]
fn test_serialize_struct() {
    let p = Point { x: 1.0, y: 2.0 };
    assert_eq!(to_string(&p).unwrap(), "{:x 1.0 :y 2.0}");
}

#[derive(Serialize)]
#[serde(rename_all = "lowercase")]
enum Color {
    Red,
    Green,
    Blue,
}

#[rstest]
#[case::red(Color::Red, ":red")]
#[case::green(Color::Green, ":green")]
#[case::blue(Color::Blue, ":blue")]
fn test_serialize_unit_variant(#[case] input: Color, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[derive(Debug, Deserialize, PartialEq, Serialize)]
enum Shape {
    Empty,
    Circle(f64),
    Pair(i64, i64),
    Rect {
        w: f64,
        h: f64,
    },
    #[serde(rename = "geom/Group")]
    Group(Vec<Shape>),
}

#[rstest]
#[case::unit(Shape::Empty, ":Empty", ":Empty")]
#[case::newtype(Shape::Circle(5.0), "{:Circle 5.0}", "{:Circle 5.0}")]
#[case::tuple(Shape::Pair(1, 2), "{:Pair [1 2]}", "{:Pair [1 2]}")]
#[case::named(
    Shape::Rect { w: 3.0, h: 4.0 },
    "{:Rect {:w 3.0 :h 4.0}}",
    "{:Rect {:h 4.0 :w 3.0}}"
)]
#[case::renamed(
    Shape::Group(vec![Shape::Pair(3, 5), Shape::Circle(2.5), Shape::Empty]),
    "{:geom/Group [{:Pair [3 5]} {:Circle 2.5} :Empty]}",
    "{:geom/Group [{:Pair [3 5]} {:Circle 2.5} :Empty]}"
)]
fn test_to_string_variant_roundtrip(
    #[case] value: Shape,
    #[case] compact: &str,
    #[case] pretty: &str,
) {
    let text = to_string(&value).unwrap();
    let formatted = to_string_pretty(&value).unwrap();
    let tree = to_value(&value).unwrap();
    assert_eq!(text, compact);
    assert_eq!(formatted, pretty);
    assert_eq!(tree, read_string(compact).unwrap());
    assert_eq!(from_str::<Shape>(&text).unwrap(), value);
    assert_eq!(from_str::<Shape>(&formatted).unwrap(), value);
    assert_eq!(from_value::<Shape>(tree).unwrap(), value);
}

#[derive(Serialize)]
struct Nested {
    point: Point,
    label: String,
}

#[test]
fn test_serialize_nested() {
    let n = Nested {
        point: Point { x: 3.0, y: 4.0 },
        label: "origin".into(),
    };
    assert_eq!(
        to_string(&n).unwrap(),
        r#"{:point {:x 3.0 :y 4.0} :label "origin"}"#,
    );
}

#[test]
fn test_serialize_newtype_struct() {
    #[derive(Serialize)]
    struct Wrapper(i64);
    assert_eq!(to_string(&Wrapper(12)).unwrap(), "12");
}

#[test]
fn test_serialize_map() {
    let mut m = HashMap::new();
    m.insert("a", 1);
    m.insert("b", 2);
    let s = to_string(&m).unwrap();
    assert!(s == r#"{"a" 1 "b" 2}"# || s == r#"{"b" 2 "a" 1}"#);
}

#[rstest]
#[case::positive(7i8, "7")]
#[case::negative(-1i8, "-1")]
fn test_serialize_i8(#[case] input: i8, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::positive(300i16, "300")]
#[case::negative(-300i16, "-300")]
fn test_serialize_i16(#[case] input: i16, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::large(100000i32, "100000")]
fn test_serialize_i32(#[case] input: i32, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::small(7u8, "7")]
#[case::max(255u8, "255")]
fn test_serialize_u8(#[case] input: u8, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::large(1000u16, "1000")]
fn test_serialize_u16(#[case] input: u16, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
#[case::large(100000u32, "100000")]
fn test_serialize_u32(#[case] input: u32, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[test]
fn test_serialize_f32() {
    let s = to_string(&2.5f32).unwrap();
    assert!(s.starts_with("2.5"));
}

#[rstest]
#[case::ascii('a', "\\a")]
#[case::newline('\n', "\\newline")]
#[case::return_char('\r', "\\return")]
#[case::space(' ', "\\space")]
#[case::tab('\t', "\\tab")]
#[case::letter('x', "\\x")]
#[case::control('\x01', "\\u0001")]
#[case::del('\x7F', "\\u007F")]
fn test_serialize_char(#[case] input: char, #[case] expected: &str) {
    assert_eq!(to_string(&input).unwrap(), expected);
}

#[rstest]
fn test_edn_serializer_serialize_bytes_error() {
    let mut ser = EdnSerializer::new();
    assert_eq!(
        (&mut ser).serialize_bytes(b"data"),
        Err(EdnError::Ser(SerError::Unsupported("bytes")))
    );
}

#[test]
fn test_serialize_unit_struct() {
    #[derive(Serialize)]
    struct Marker;
    assert_eq!(to_string(&Marker).unwrap(), "nil");
}

#[test]
fn test_serialize_tuple_struct() {
    #[derive(Serialize)]
    struct Pair(i64, i64);
    assert_eq!(to_string(&Pair(3, 4)).unwrap(), "[3 4]");
}

#[test]
fn test_to_value_primitives() {
    assert_eq!(to_value(&true).unwrap(), Edn::Bool(true));
    assert_eq!(to_value(&12i64).unwrap(), Edn::Int(12));
    assert_eq!(to_value(&1.5f64).unwrap(), Edn::Float(1.5));
    assert_eq!(to_value(&None::<i64>).unwrap(), Edn::Nil);
}

#[rstest]
fn test_to_value_struct() {
    let p = Point { x: 1.0, y: 2.0 };
    let edn = to_value(&p).unwrap();
    assert_eq!(edn, read_string("{:x 1.0 :y 2.0}").unwrap());
    for key in edn.as_map().unwrap().keys() {
        let name = key.as_keyword().unwrap().clone().into_cow();
        assert!(matches!(name, Cow::Borrowed("x" | "y")));
    }
}

#[test]
fn test_to_value_keyword_newtype() {
    let kw = EdnKeyword::new("foo");
    let edn = to_value(&kw).unwrap();
    assert_eq!(edn.as_keyword().unwrap().as_str(), "foo");
}

#[test]
fn test_to_value_unit_variant_is_keyword() {
    let edn = to_value(&Color::Red).unwrap();
    assert_eq!(edn.as_keyword().unwrap().as_str(), "red");
}

#[rstest]
fn test_to_string_pretty_struct() {
    let p = Point { x: 1.0, y: 2.0 };
    assert_eq!(to_string_pretty(&p).unwrap(), "{:x 1.0 :y 2.0}");
}

#[rstest]
fn test_to_string_pretty_tag() {
    let values = [EdnTagged::new("ex/ab'", 1)];
    assert_eq!(to_string_pretty(&values).unwrap(), "[#ex/ab' 1]");
    let fmt = FormatConfig {
        line_width: None,
        ..Default::default()
    };
    assert_eq!(to_string_with(&values, &fmt).unwrap(), "[\n  #ex/ab' 1]");
}

#[test]
fn test_to_string_pretty_short_nested_inline() {
    let n = Nested {
        point: Point { x: 3.0, y: 4.0 },
        label: "origin".into(),
    };
    assert_eq!(
        to_string_pretty(&n).unwrap(),
        r#"{:label "origin" :point {:x 3.0 :y 4.0}}"#,
    );
}

#[test]
fn test_to_string_pretty_short_keyword_vec_inline() {
    let v = vec![EdnKeyword::new("a"), EdnKeyword::new("b")];
    assert_eq!(to_string_pretty(&v).unwrap(), "[:a :b]");
}

#[test]
fn test_to_string_pretty_long_vec_wraps() {
    let v: Vec<i64> = (0..50).collect();
    let s = to_string_pretty(&v).unwrap();
    assert!(s.contains('\n'));
}

#[rstest]
fn test_to_string_with_nested() {
    let values = [Point { x: 1.0, y: 2.0 }];
    let fmt = FormatConfig {
        commas: true,
        compact_maps: false,
        ..Default::default()
    };
    assert_eq!(
        to_string_with(&values, &fmt).unwrap(),
        "[\n  {\n    :x 1.0,\n    :y 2.0}]"
    );
}

#[rstest]
fn test_to_string_with_narrow() {
    #[derive(Serialize)]
    struct Molecule {
        atoms: Vec<String>,
        bonds: Vec<(String, String, String)>,
    }

    let mol = Molecule {
        atoms: vec!["C".into(), "O".into(), "H".into()],
        bonds: vec![("0".into(), "1".into(), "single".into())],
    };
    let fmt = FormatConfig {
        line_width: Some(30),
        ..Default::default()
    };
    assert_eq!(
        to_string_with(&mol, &fmt).unwrap(),
        "{\n  :atoms [\"C\" \"O\" \"H\"]\n  :bonds [[\"0\" \"1\" \"single\"]]}"
    );
}

/// Pretty-printing serde values must converge with parsing the compact form
/// and re-formatting the resulting `Edn` tree. This guards against the two
/// pretty-print paths drifting apart.
#[test]
fn test_pretty_path_matches_parse_then_format() {
    #[derive(Serialize)]
    struct Mol {
        atoms: Vec<String>,
        bonds: Vec<(i64, i64, String)>,
        charge: i64,
    }
    let mol = Mol {
        atoms: vec!["C".into(), "O".into(), "H".into()],
        bonds: vec![(0, 1, "single".into()), (1, 2, "double".into())],
        charge: -1,
    };
    let fmt = FormatConfig {
        line_width: Some(30),
        ..Default::default()
    };

    let via_tree = to_string_with(&mol, &fmt).unwrap();

    let compact = to_string(&mol).unwrap();
    let parsed = read_string(&compact).unwrap();
    let via_parse = parsed.to_string_with(&fmt);

    assert_eq!(via_tree, via_parse);
}

#[rstest]
#[case::nan(f64::NAN)]
#[case::inf(f64::INFINITY)]
#[case::neg_inf(f64::NEG_INFINITY)]
fn test_to_value_f64_error(#[case] input: f64) {
    assert!(to_value(&input).is_err());
}

#[test]
fn test_to_value_bytes_error() {
    let mut ser = EdnTreeSerializer {
        keyword_mode: false,
        symbol_mode: false,
        set_mode: false,
        list_mode: false,
        #[cfg(feature = "bignum")]
        bigint_mode: false,
        #[cfg(feature = "bignum")]
        bigdec_mode: false,
    };
    assert!((&mut ser).serialize_bytes(b"data").is_err());
}

#[test]
fn test_to_value_map() {
    let mut m = HashMap::new();
    m.insert("a", 1);
    let edn = to_value(&m).unwrap();
    assert!(edn.is_map());
}

#[test]
fn test_to_value_none() {
    let edn = to_value(&None::<i64>).unwrap();
    assert_eq!(edn, Edn::Nil);
}

#[test]
fn test_to_value_unit_struct() {
    #[derive(Serialize)]
    struct Marker;
    let edn = to_value(&Marker).unwrap();
    assert_eq!(edn, Edn::Nil);
}

#[test]
fn test_to_value_char() {
    let edn = to_value(&'z').unwrap();
    assert_eq!(edn, Edn::Char('z'));
}

#[test]
fn test_to_value_string() {
    let edn = to_value(&"hello").unwrap();
    assert!(edn.is_str());
}

#[test]
fn test_to_value_small_signed_ints() {
    assert_eq!(to_value(&7i8).unwrap(), Edn::Int(7));
    assert_eq!(to_value(&300i16).unwrap(), Edn::Int(300));
    assert_eq!(to_value(&100_000i32).unwrap(), Edn::Int(100_000));
}

#[test]
fn test_to_value_small_unsigned_ints() {
    assert_eq!(to_value(&7u8).unwrap(), Edn::Int(7));
    assert_eq!(to_value(&1000u16).unwrap(), Edn::Int(1000));
    assert_eq!(to_value(&100_000u32).unwrap(), Edn::Int(100_000));
}

#[test]
fn test_to_value_f32() {
    let edn = to_value(&2.5f32).unwrap();
    assert!(matches!(edn, Edn::Float(_)));
}

#[rstest]
fn test_to_value_tuple() {
    let edn = to_value(&(1i64, 2i64)).unwrap();
    assert_eq!(edn.as_vector().unwrap(), &[Edn::Int(1), Edn::Int(2)]);
}

#[rstest]
fn test_to_value_tuple_struct() {
    #[derive(Serialize)]
    struct Pair(i64, i64);
    let edn = to_value(&Pair(3, 4)).unwrap();
    assert_eq!(edn.as_vector().unwrap(), &[Edn::Int(3), Edn::Int(4)]);
}

#[test]
fn test_to_value_newtype_struct() {
    #[derive(Serialize)]
    struct Wrapper(i64);
    let edn = to_value(&Wrapper(12)).unwrap();
    assert_eq!(edn, Edn::Int(12));
}

#[test]
fn test_to_value_some() {
    let edn = to_value(&Some(5i64)).unwrap();
    assert_eq!(edn, Edn::Int(5));
}

#[rstest]
#[case::empty(vec![], &[])]
#[case::integers(vec![1, 2, 3], &[Edn::Int(1), Edn::Int(2), Edn::Int(3)])]
fn test_to_value_vector(#[case] values: Vec<i64>, #[case] expected: &[Edn<'_>]) {
    let edn = to_value(&values).unwrap();
    assert_eq!(edn.as_vector().unwrap(), expected);
}

#[rstest]
fn test_to_value_symbol() {
    let sym = EdnSymbol::new("my-sym");
    assert_eq!(to_value(&sym).unwrap(), Edn::Symbol(sym));
}

#[test]
fn test_to_string_with_custom_width() {
    let v: Vec<i64> = (0..50).collect();
    let fmt = FormatConfig {
        line_width: Some(20),
        ..Default::default()
    };
    let s = to_string_with(&v, &fmt).unwrap();
    assert!(s.contains('\n'));
}

#[rstest]
fn test_to_string_set() {
    let set: EdnSet<i64> = [1, 2, 3].into_iter().collect();
    let text = to_string(&set).unwrap();
    assert_eq!(
        read_string(&text).unwrap(),
        Edn::Set([1, 2, 3].into_iter().map(Edn::Int).collect())
    );
}

#[rstest]
fn test_to_string_list() {
    assert_eq!(to_string(&EdnList(vec![1i64, 2, 3])).unwrap(), "(1 2 3)");
}

#[rstest]
fn test_to_string_tagged() {
    let tagged = EdnTagged::new("myns/thing", vec![1i64, 2]);
    assert_eq!(to_string(&tagged).unwrap(), "#myns/thing [1 2]");
}

#[rstest]
fn test_to_value_set() {
    let set: EdnSet<i64> = [1, 2].into_iter().collect();
    assert_eq!(
        to_value(&set).unwrap(),
        Edn::Set([Edn::Int(1), Edn::Int(2)].into_iter().collect())
    );
}

#[rstest]
#[case::empty(vec![], &[])]
#[case::integers(vec![1, 2], &[Edn::Int(1), Edn::Int(2)])]
fn test_to_value_list(#[case] values: Vec<i64>, #[case] expected: &[Edn<'_>]) {
    let edn = to_value(&EdnList(values)).unwrap();
    assert_eq!(edn.as_list().unwrap(), expected);
}

#[rstest]
fn test_to_value_tagged() {
    let tagged = EdnTagged::new("myns/thing", 7i64);
    assert_eq!(
        to_value(&tagged).unwrap(),
        Edn::Tagged("myns/thing".into(), Box::new(Edn::Int(7)))
    );
}
