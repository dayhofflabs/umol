//! Tests for #[derive(FromEdn)] and #[derive(ToEdn)].

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

use rstest::rstest;
use umol_edn::serde::DynEdn;
use umol_edn::{
    read_string, DeError, Edn, EdnError, EdnStreamDeserializer, FromEdn, ParseError, ToEdn,
};

// ---------------------------------------------------------------------------
// Unit enum
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
enum Color {
    Red,
    DarkBlue,
    LightGreen,
}

#[rstest]
#[case::red(":red", Color::Red)]
#[case::dark_blue(":dark-blue", Color::DarkBlue)]
#[case::light_green(":light-green", Color::LightGreen)]
fn test_unit_enum_from_edn(#[case] input: &str, #[case] expected: Color) {
    let tree = read_string(input).unwrap();
    assert_eq!(Color::from_edn(&tree).unwrap(), expected);
}

#[rstest]
#[case::keyword(":dark-blue", Color::DarkBlue)]
#[case::string(r#""dark-blue""#, Color::DarkBlue)]
#[case::discard(r#"#_ "red" "light-green""#, Color::LightGreen)]
fn test_color_from_edn_str(#[case] input: &str, #[case] expected: Color) {
    let tree = read_string(input).unwrap();
    assert_eq!(Color::from_edn(&tree).unwrap(), expected);
    assert_eq!(Color::from_edn_str(input).unwrap(), expected);
}

#[rstest]
#[case::red(Color::Red, ":red")]
#[case::dark_blue(Color::DarkBlue, ":dark-blue")]
#[case::light_green(Color::LightGreen, ":light-green")]
fn test_unit_enum_to_edn(#[case] value: Color, #[case] expected_edn: &str) {
    let edn = value.to_edn();
    assert_eq!(edn.to_string(), expected_edn);
}

#[test]
fn test_unit_enum_roundtrip() {
    for color in [Color::Red, Color::DarkBlue, Color::LightGreen] {
        let edn = color.to_edn();
        let back = Color::from_edn(&edn).unwrap();
        assert_eq!(color, back);
    }
}

#[test]
fn test_unit_enum_unknown_variant() {
    let tree = read_string(":magenta").unwrap();
    let err = Color::from_edn(&tree).unwrap_err();
    assert!(err.to_string().contains("unknown Color variant"));
}

#[test]
fn test_unit_enum_wrong_type() {
    let tree = read_string("42").unwrap();
    assert!(Color::from_edn(&tree).is_err());
}

// ---------------------------------------------------------------------------
// Unit enum with rename
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
enum Bond {
    #[edn(rename = "single")]
    Single,
    #[edn(rename = "double")]
    Double,
}

#[rstest]
#[case::single(":single", Bond::Single)]
#[case::double(":double", Bond::Double)]
fn test_unit_enum_rename(#[case] input: &str, #[case] expected: Bond) {
    let tree = read_string(input).unwrap();
    assert_eq!(Bond::from_edn(&tree).unwrap(), expected);
    assert_eq!(expected.to_edn().to_string(), input);
}

// ---------------------------------------------------------------------------
// Mixed enum (unit + newtype + tuple + struct variants)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, FromEdn, ToEdn)]
enum Value {
    Nil,
    Int(i64),
    Pair(i64, i64),
    Named { name: String, value: i64 },
}

#[rstest]
#[case::unit(":nil", Value::Nil)]
#[case::string(r#""nil""#, Value::Nil)]
#[case::newtype("{:int 7}", Value::Int(7))]
#[case::tuple("{:pair [3 5]}", Value::Pair(3, 5))]
#[case::struct_variant("{:named {:name \"x\" :value 10}}", Value::Named { name: "x".into(), value: 10 })]
fn test_value_from_edn(#[case] input: &str, #[case] expected: Value) {
    let tree = read_string(input).unwrap();
    assert_eq!(Value::from_edn(&tree).unwrap(), expected);
}

#[rstest]
#[case::unit(":nil", Value::Nil)]
#[case::string(r#""nil""#, Value::Nil)]
#[case::newtype("{:int 7}", Value::Int(7))]
#[case::tuple("{:pair [3 5]}", Value::Pair(3, 5))]
#[case::struct_variant("{:named {:name \"x\" :value 10}}", Value::Named { name: "x".into(), value: 10 })]
fn test_value_from_edn_str(#[case] input: &str, #[case] expected: Value) {
    assert_eq!(Value::from_edn_str(input).unwrap(), expected);
}

#[test]
fn test_mixed_enum_roundtrip() {
    let values = vec![
        Value::Nil,
        Value::Int(7),
        Value::Pair(3, 5),
        Value::Named {
            name: "x".into(),
            value: 10,
        },
    ];
    for v in values {
        let edn = v.to_edn();
        let back = Value::from_edn(&edn).unwrap();
        assert_eq!(v, back);
    }
}

// ---------------------------------------------------------------------------
// Struct with defaulted fields
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
struct Config {
    name: String,
    #[edn(default)]
    items: Vec<i64>,
    #[edn(default)]
    tags: HashSet<String>,
    #[edn(default)]
    metadata: HashMap<String, i64>,
    label: Option<String>,
}

#[test]
fn test_struct_defaults_missing_fields() {
    let input = "{:name \"test\"}";
    let tree = read_string(input).unwrap();
    let cfg = Config::from_edn(&tree).unwrap();
    assert_eq!(cfg.name, "test");
    assert!(cfg.items.is_empty());
    assert!(cfg.tags.is_empty());
    assert!(cfg.metadata.is_empty());
    assert_eq!(cfg.label, None);
}

#[test]
fn test_struct_defaults_all_present() {
    let input = r#"{:name "test" :items [1 2 3] :tags #{"a"} :metadata {"x" 5} :label "lbl"}"#;
    let tree = read_string(input).unwrap();
    let cfg = Config::from_edn(&tree).unwrap();
    assert_eq!(cfg.name, "test");
    assert_eq!(cfg.items, vec![1, 2, 3]);
    assert!(cfg.tags.contains("a"));
    assert_eq!(cfg.metadata.get("x"), Some(&5));
    assert_eq!(cfg.label, Some("lbl".into()));
}

#[test]
fn test_struct_missing_required_field() {
    let input = "{}";
    let tree = read_string(input).unwrap();
    let err = Config::from_edn(&tree).unwrap_err();
    assert!(err.to_string().contains("name"));
}

// ---------------------------------------------------------------------------
// #[edn(default)] attribute
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Default)]
struct Priority(u8);

impl<'de> FromEdn<'de> for Priority {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Ok(Priority(u8::from_edn(edn)?))
    }
}

impl ToEdn for Priority {
    fn to_edn(&self) -> Edn<'static> {
        self.0.to_edn()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, FromEdn)]
struct Task {
    title: String,
    #[edn(default)]
    priority: Priority,
}

#[test]
fn test_edn_default_attr_missing() {
    let input = r#"{:title "do stuff"}"#;
    let tree = read_string(input).unwrap();
    let task = Task::from_edn(&tree).unwrap();
    assert_eq!(task.title, "do stuff");
    assert_eq!(task.priority, Priority(0));
}

#[test]
fn test_edn_default_attr_present() {
    let input = r#"{:title "do stuff" :priority 3}"#;
    let tree = read_string(input).unwrap();
    let task = Task::from_edn(&tree).unwrap();
    assert_eq!(task.priority, Priority(3));
}

// ---------------------------------------------------------------------------
// Struct fused streaming path
// ---------------------------------------------------------------------------

#[test]
fn test_struct_from_edn_str() {
    let input = r#"{:name "test" :items [1 2]}"#;
    let cfg = Config::from_edn_str(input).unwrap();
    assert_eq!(cfg.name, "test");
    assert_eq!(cfg.items, vec![1, 2]);
}

#[test]
fn test_struct_from_edn_str_defaults() {
    let input = r#"{:name "bare"}"#;
    let cfg = Config::from_edn_str(input).unwrap();
    assert_eq!(cfg.name, "bare");
    assert!(cfg.items.is_empty());
    assert!(cfg.tags.is_empty());
    assert!(cfg.metadata.is_empty());
    assert_eq!(cfg.label, None);
}

#[test]
fn test_struct_from_edn_str_error() {
    let err = Config::from_edn_str("{}").unwrap_err();
    assert!(err.to_string().contains("name"));
}

#[rstest]
#[case::field(r#"{:name "é" :tags #{"a" "a"}}"#, ParseError::DuplicateSetMember { offset: 24 })]
#[case::ignored_set(r#"{:name "é" :ignored #{(1) [1]}}"#, ParseError::DuplicateSetMember { offset: 27 })]
#[case::ignored_map(r#"{:name "é" :ignored {:a 1 :a 2}}"#, ParseError::DuplicateKey { offset: 27 })]
#[case::optional(r#"{:name "é" :label "a" :label "b"}"#, ParseError::DuplicateKey { offset: 23 })]
#[case::defaulted(r#"{:name "é" :items [] :items [3]}"#, ParseError::DuplicateKey { offset: 22 })]
#[case::discard(r#"{:name "é" :λ 1 #_ 0 , :λ 2}"#, ParseError::DuplicateKey { offset: 25 })]
fn test_config_from_edn_str_duplicates(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error);
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(Config::from_edn_str(input), Err(expected));
}

// ---------------------------------------------------------------------------
// #[edn(default)] fused streaming path
// ---------------------------------------------------------------------------

#[test]
fn test_edn_default_attr_from_edn_str() {
    let task = Task::from_edn_str(r#"{:title "go"}"#).unwrap();
    assert_eq!(task.title, "go");
    assert_eq!(task.priority, Priority(0));

    let task = Task::from_edn_str(r#"{:title "go" :priority 5}"#).unwrap();
    assert_eq!(task.priority, Priority(5));
}

// ---------------------------------------------------------------------------
// Mixed enum fused streaming path
// ---------------------------------------------------------------------------

#[test]
fn test_mixed_enum_from_edn_str_roundtrip() {
    let values = vec![
        Value::Nil,
        Value::Int(7),
        Value::Pair(3, 5),
        Value::Named {
            name: "x".into(),
            value: 10,
        },
    ];
    for v in values {
        let edn_str = v.to_edn().to_string();
        let back = Value::from_edn_str(&edn_str).unwrap();
        assert_eq!(v, back);
    }
}

#[test]
fn test_mixed_enum_from_edn_str_unknown_variant() {
    let err = Value::from_edn_str(":bogus").unwrap_err();
    assert!(err.to_string().contains("unknown"));
}

#[test]
fn test_mixed_enum_from_edn_str_wrong_type() {
    assert!(Value::from_edn_str("123").is_err());
}

// ---------------------------------------------------------------------------
// Struct field rename
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
struct Renamed {
    #[edn(rename = "full-name")]
    name: String,
    #[edn(rename = "qty")]
    count: i64,
}

#[test]
fn test_struct_field_rename_from_edn() {
    let input = r#"{:full-name "x" :qty 3}"#;
    let tree = read_string(input).unwrap();
    let r = Renamed::from_edn(&tree).unwrap();
    assert_eq!(r.name, "x");
    assert_eq!(r.count, 3);
}

#[test]
fn test_struct_field_rename_to_edn() {
    let r = Renamed {
        name: "x".into(),
        count: 3,
    };
    let edn = r.to_edn().to_string();
    assert!(edn.contains(":full-name"));
    assert!(edn.contains(":qty"));
    assert!(!edn.contains(":name"));
    assert!(!edn.contains(":count"));
}

#[test]
fn test_struct_field_rename_from_edn_str() {
    let r = Renamed::from_edn_str(r#"{:full-name "y" :qty 7}"#).unwrap();
    assert_eq!(r.name, "y");
    assert_eq!(r.count, 7);
}

#[rstest]
#[case::duplicate(r#"{:full-name "x" :qty 3 :qty 4}"#, 23)]
fn test_renamed_from_edn_str_error(#[case] input: &str, #[case] offset: usize) {
    let error = EdnError::Parse(ParseError::DuplicateKey { offset });
    assert_eq!(read_string(input), Err(error.clone()));
    assert_eq!(Renamed::from_edn_str(input), Err(error));
}

#[derive(Debug, PartialEq, FromEdn, ToEdn)]
enum Counts {
    Rows {
        count: i64,
        #[edn(rename = "count", skip)]
        cached: i64,
    },
    Columns {
        count: i64,
    },
}

#[rstest]
#[case::rows("{:rows {:count 5}}", Counts::Rows { count: 5, cached: 0 })]
#[case::columns("{:columns {:count 3}}", Counts::Columns { count: 3 })]
fn test_counts_from_edn_str_roundtrip(#[case] input: &str, #[case] expected: Counts) {
    let tree = read_string(input).unwrap();
    assert_eq!(Counts::from_edn(&tree).unwrap(), expected);
    assert_eq!(Counts::from_edn_str(input).unwrap(), expected);
    assert_eq!(expected.to_edn(), tree);
}

// ---------------------------------------------------------------------------
// Transparent newtype (tuple struct)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
#[edn(transparent)]
struct Score(i64);

#[test]
fn test_transparent_tuple_from_edn() {
    let tree = read_string("7").unwrap();
    assert_eq!(Score::from_edn(&tree).unwrap(), Score(7));
}

#[test]
fn test_transparent_tuple_to_edn() {
    assert_eq!(Score(7).to_edn().to_string(), "7");
}

#[test]
fn test_transparent_tuple_from_edn_str() {
    assert_eq!(Score::from_edn_str("7").unwrap(), Score(7));
}

#[test]
fn test_transparent_tuple_roundtrip() {
    let s = Score(13);
    let back = Score::from_edn(&s.to_edn()).unwrap();
    assert_eq!(s, back);
}

// ---------------------------------------------------------------------------
// Transparent newtype (named struct)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
#[edn(transparent)]
struct Label {
    value: String,
}

#[test]
fn test_transparent_named_from_edn() {
    let tree = read_string(r#""hello""#).unwrap();
    let l = Label::from_edn(&tree).unwrap();
    assert_eq!(l.value, "hello");
}

#[test]
fn test_transparent_named_to_edn() {
    let l = Label {
        value: "hello".into(),
    };
    assert_eq!(l.to_edn().to_string(), r#""hello""#);
}

#[test]
fn test_transparent_named_from_edn_str() {
    let l = Label::from_edn_str(r#""world""#).unwrap();
    assert_eq!(l.value, "world");
}

// ---------------------------------------------------------------------------
// deny_unknown_fields
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn)]
#[edn(deny_unknown_fields)]
struct Strict {
    name: String,
    count: i64,
    #[edn(skip)]
    cached: i64,
}

#[rstest]
#[case::ordered(r#"{:name "a" :count 1}"#, "a", 1)]
#[case::discard(r#"{:count 2 #_ "name" :name "b"}"#, "b", 2)]
fn test_strict_from_edn_str(#[case] input: &str, #[case] name: &str, #[case] count: i64) {
    let expected = Strict {
        name: name.into(),
        count,
        cached: 0,
    };
    let tree = read_string(input).unwrap();
    assert_eq!(Strict::from_edn(&tree).unwrap(), expected);
    assert_eq!(Strict::from_edn_str(input).unwrap(), expected);
}

#[rstest]
#[case::keyword(r#"{:name "a" :count 1 :extra true}"#, "extra")]
#[case::string(r#"{:name "b" :count 2 "name" true}"#, r#""name""#)]
#[case::symbol(r#"{:name "x" count 0 :count 1}"#, "count")]
#[case::integer(r#"{5 8 :name "x" :count 1}"#, "5")]
#[case::vector(r#"{:name "x" :count 1 [:a 1] nil}"#, "[:a 1]")]
#[case::skipped(r#"{:name "x" :cached 0 :count 1}"#, "cached")]
#[case::keywords(r#"{:z 3 :count 1 :a 2 :name "x"}"#, "a")]
#[case::mixed(r#"{:z 3 :count 1 "n" 2 :name "x" 5 8}"#, "5")]
fn test_strict_from_edn_str_error(#[case] input: &str, #[case] key: &str) {
    let error = DeError::UnknownField {
        key: key.into(),
        path: vec![],
    };
    let tree = read_string(input).unwrap();
    assert_eq!(Strict::from_edn(&tree), Err(error.clone()));
    assert_eq!(Strict::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::missing(r#"{"name" "x" :count 1}"#, DeError::MissingField { key: "name".into(), path: vec![] })]
#[case::field(r#"{:z 1 :name "x" :count []}"#, DeError::TypeMismatch { expected: "int", got: "vector", path: vec![] })]
fn test_strict_from_edn_str_conversion(#[case] input: &str, #[case] error: DeError) {
    let tree = read_string(input).unwrap();
    assert_eq!(Strict::from_edn(&tree), Err(error.clone()));
    assert_eq!(Strict::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::unknown(r#"{:name "x" :count 1 :extra [}"#, ParseError::UnexpectedToken { offset: 28, found: '}' })]
#[case::keyword(r#"{:name "x" :count 1 :extra 1 :extra 2}"#, ParseError::DuplicateKey { offset: 29 })]
#[case::integer(r#"{:name "x" :count 1 5 :a 5 :b}"#, ParseError::DuplicateKey { offset: 25 })]
#[case::sequence(r#"{:name "x" :count 1 (1) 3 [1] 4}"#, ParseError::DuplicateKey { offset: 26 })]
#[case::missing("{:extra 1 :extra 2}", ParseError::DuplicateKey { offset: 10 })]
#[case::value(r#"{:name "x" :count 1 :extra 1 :extra "\q"}"#, ParseError::InvalidEscape { offset: 37 })]
#[case::trailing(r#"{:name "x" :count 1 5 0} more"#, ParseError::TrailingContent { offset: 25 })]
fn test_strict_from_edn_str_syntax(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error);
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(Strict::from_edn_str(input), Err(expected));
}

// ---------------------------------------------------------------------------
// Container default
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn)]
#[edn(default)]
struct Opts {
    verbose: bool,
    count: i64,
    label: String,
}

#[test]
fn test_container_default_empty() {
    let tree = read_string("{}").unwrap();
    let o = Opts::from_edn(&tree).unwrap();
    assert!(!o.verbose);
    assert_eq!(o.count, 0);
    assert_eq!(o.label, "");
}

#[test]
fn test_container_default_partial() {
    let tree = read_string(r#"{:count 5}"#).unwrap();
    let o = Opts::from_edn(&tree).unwrap();
    assert_eq!(o.count, 5);
    assert_eq!(o.label, "");
}

#[test]
fn test_container_default_from_edn_str() {
    let o = Opts::from_edn_str(r#"{:verbose true}"#).unwrap();
    assert!(o.verbose);
    assert_eq!(o.count, 0);
}

#[rstest]
#[case::duplicate("{:count 0 :count 1}", 10)]
fn test_opts_from_edn_str_error(#[case] input: &str, #[case] offset: usize) {
    let error = EdnError::Parse(ParseError::DuplicateKey { offset });
    assert_eq!(read_string(input), Err(error.clone()));
    assert_eq!(Opts::from_edn_str(input), Err(error));
}

// ---------------------------------------------------------------------------
// skip and skip_if
// ---------------------------------------------------------------------------

fn is_zero(v: &i64) -> bool {
    *v == 0
}

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
struct Record {
    name: String,
    #[edn(skip)]
    cached: i64,
    #[edn(skip_if = "is_zero")]
    score: i64,
}

#[test]
fn test_skip_field_deser() {
    let tree = read_string(r#"{:name "a" :score 3}"#).unwrap();
    let r = Record::from_edn(&tree).unwrap();
    assert_eq!(r.name, "a");
    assert_eq!(r.cached, 0);
    assert_eq!(r.score, 3);
}

#[test]
fn test_skip_field_ignores_input() {
    // :cached appears in input but is ignored on deser
    let tree = read_string(r#"{:name "a" :cached 99 :score 3}"#).unwrap();
    let r = Record::from_edn(&tree).unwrap();
    assert_eq!(r.cached, 0);
}

#[test]
fn test_skip_field_ser() {
    let r = Record {
        name: "a".into(),
        cached: 99,
        score: 3,
    };
    let edn = r.to_edn().to_string();
    assert!(!edn.contains("cached"));
    assert!(edn.contains(":score"));
}

#[test]
fn test_skip_if_omits_zero() {
    let r = Record {
        name: "b".into(),
        cached: 0,
        score: 0,
    };
    let edn = r.to_edn().to_string();
    assert!(!edn.contains("cached"));
    assert!(!edn.contains("score"));
}

#[test]
fn test_skip_field_from_edn_str() {
    let r = Record::from_edn_str(r#"{:name "c" :score 7}"#).unwrap();
    assert_eq!(r.cached, 0);
    assert_eq!(r.score, 7);
}

#[rstest]
#[case::skipped(r#"{:name "a" :cached 0 :cached 1 :score 2}"#, 21)]
fn test_record_from_edn_str_error(#[case] input: &str, #[case] offset: usize) {
    let error = EdnError::Parse(ParseError::DuplicateKey { offset });
    assert_eq!(read_string(input), Err(error.clone()));
    assert_eq!(Record::from_edn_str(input), Err(error));
}

// ---------------------------------------------------------------------------
// from_edn / from_edn_str parity
// ---------------------------------------------------------------------------

#[rstest]
#[case::red(":red")]
#[case::dark_blue(":dark-blue")]
#[case::light_green(":light-green")]
fn test_from_edn_str_agrees_with_from_edn_unit_enum(#[case] input: &str) {
    let tree = read_string(input).unwrap();
    let via_tree = Color::from_edn(&tree).unwrap();
    let via_str = Color::from_edn_str(input).unwrap();
    assert_eq!(via_tree, via_str);
}

#[rstest]
#[case::unit(":nil")]
#[case::newtype("{:int 7}")]
#[case::tuple("{:pair [3 5]}")]
#[case::struct_variant("{:named {:name \"x\" :value 10}}")]
fn test_from_edn_str_agrees_with_from_edn_mixed_enum(#[case] input: &str) {
    let tree = read_string(input).unwrap();
    let via_tree = Value::from_edn(&tree).unwrap();
    let via_str = Value::from_edn_str(input).unwrap();
    assert_eq!(via_tree, via_str);
}

#[rstest]
#[case::minimal(r#"{:name "a"}"#)]
#[case::with_items(r#"{:name "a" :items [1 2]}"#)]
#[case::all_fields(r#"{:name "a" :items [1] :tags #{"x"} :metadata {"k" 3} :label "l"}"#)]
fn test_from_edn_str_agrees_with_from_edn_struct(#[case] input: &str) {
    let tree = read_string(input).unwrap();
    let via_tree = Config::from_edn(&tree).unwrap();
    let via_str = Config::from_edn_str(input).unwrap();
    assert_eq!(via_tree, via_str);
}

#[rstest]
#[case::renamed(r#"{:full-name "y" :qty 7}"#)]
fn test_from_edn_str_agrees_with_from_edn_renamed(#[case] input: &str) {
    let tree = read_string(input).unwrap();
    let via_tree = Renamed::from_edn(&tree).unwrap();
    let via_str = Renamed::from_edn_str(input).unwrap();
    assert_eq!(via_tree, via_str);
}

// ---------------------------------------------------------------------------
// Roundtrip: value → to_edn → from_edn → value
// ---------------------------------------------------------------------------

#[test]
fn test_struct_roundtrip() {
    let cfg = Config {
        name: "test".into(),
        items: vec![1, 2],
        tags: ["a".into()].into_iter().collect(),
        metadata: [("k".into(), 3)].into_iter().collect(),
        label: Some("lbl".into()),
    };
    let back = Config::from_edn(&cfg.to_edn()).unwrap();
    assert_eq!(cfg, back);
}

#[test]
fn test_struct_roundtrip_defaults_inflate() {
    // Minimal input → deser → ser → deser produces same value
    let input = r#"{:name "x"}"#;
    let first = Config::from_edn_str(input).unwrap();
    let serialized = first.to_edn().to_string();
    let second = Config::from_edn_str(&serialized).unwrap();
    assert_eq!(first, second);
}

#[test]
fn test_renamed_struct_roundtrip() {
    let r = Renamed {
        name: "a".into(),
        count: 5,
    };
    let back = Renamed::from_edn(&r.to_edn()).unwrap();
    assert_eq!(r, back);
}

#[test]
fn test_transparent_roundtrip_via_str() {
    let s = Score(17);
    let text = s.to_edn().to_string();
    let back = Score::from_edn_str(&text).unwrap();
    assert_eq!(s, back);
}

#[test]
fn test_skip_if_roundtrip() {
    // Non-zero score survives roundtrip
    let r = Record {
        name: "a".into(),
        cached: 99,
        score: 5,
    };
    let back = Record::from_edn(&r.to_edn()).unwrap();
    assert_eq!(back.name, "a");
    assert_eq!(back.cached, 0); // skip → always default
    assert_eq!(back.score, 5);
}

#[test]
fn test_skip_if_without_default_is_lossy() {
    // score=0 is omitted by skip_if, but score is required on deser → error
    let r = Record {
        name: "b".into(),
        cached: 0,
        score: 0,
    };
    assert!(Record::from_edn(&r.to_edn()).is_err());
}

// ---------------------------------------------------------------------------
// Enum as struct field
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
struct Settings {
    color: Color,
    label: Option<String>,
}

#[test]
fn test_enum_in_struct() {
    let input = r#"{:color :dark-blue :label "foo"}"#;
    let tree = read_string(input).unwrap();
    let s = Settings::from_edn(&tree).unwrap();
    assert_eq!(s.color, Color::DarkBlue);
    assert_eq!(s.label, Some("foo".into()));

    let back = Settings::from_edn(&s.to_edn()).unwrap();
    assert_eq!(s, back);
}

#[derive(Debug, PartialEq, FromEdn)]
struct Nested {
    known: Option<DynEdn>,
}

#[rstest]
#[case::known("known")]
#[case::ignored("ignored")]
fn test_nested_from_edn_str(#[case] key: &str) {
    let value = format!("{}1{}", "[".repeat(127), "]".repeat(127));
    let input = format!("{{:{key} {value}}}");
    let tree = read_string(&input).unwrap();
    let result = Nested::from_edn_str(&input).unwrap();
    assert_eq!(result, Nested::from_edn(&tree).unwrap());
    assert_eq!(
        result.known.map(|v| v.to_string()),
        (key == "known").then_some(value)
    );
}

#[rstest]
#[case::known("known", 135)]
#[case::ignored("ignored", 137)]
fn test_nested_from_edn_str_error(#[case] key: &str, #[case] offset: usize) {
    let input = format!("{{:{key} {}1{}}}", "[".repeat(128), "]".repeat(128));
    let error = EdnError::Parse(ParseError::RecursionLimit { offset });
    assert_eq!(read_string(&input), Err(error.clone()));
    assert_eq!(Nested::from_edn_str(&input), Err(error));
}

#[derive(Debug, PartialEq, FromEdn)]
struct Data {
    n: i64,
    text: String,
}

#[rstest]
#[case::escape(r#"{:n [] :text "é\u0041"}"#, ParseError::InvalidEscape { offset: 16 })]
#[case::duplicate(r#"{:n [] :n 2 :text "ok"}"#, ParseError::DuplicateKey { offset: 7 })]
#[case::duplicate_value(r#"{:n 1 :n "\q"}"#, ParseError::InvalidEscape { offset: 10 })]
#[case::discard("{:n []} #_ [", ParseError::UnexpectedEof { offset: 12 })]
#[case::trailing("{:n []} more", ParseError::TrailingContent { offset: 8 })]
fn test_data_from_edn_str_syntax(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error);
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(Data::from_edn_str(input), Err(expected));
}

#[rstest]
#[case::missing("{:text []}", DeError::MissingField { key: "n".into(), path: vec![] })]
#[case::reversed("{:text 1 :n []}", DeError::TypeMismatch { expected: "int", got: "vector", path: vec![] })]
fn test_data_from_edn_str_conversion(#[case] input: &str, #[case] error: DeError) {
    let tree = read_string(input).unwrap();
    assert_eq!(Data::from_edn(&tree), Err(error.clone()));
    assert_eq!(Data::from_edn_str(input), Err(EdnError::De(error)));
}

#[derive(Debug, PartialEq)]
struct BorrowedAddress(Option<usize>);

impl<'de> FromEdn<'de> for BorrowedAddress {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Ok(Self(match Cow::<str>::from_edn(edn)? {
            Cow::Borrowed(text) => Some(text.as_ptr().addr()),
            Cow::Owned(_) => None,
        }))
    }
}

#[derive(Debug, PartialEq, FromEdn)]
struct TextField {
    text: BorrowedAddress,
}

#[rstest]
#[case::plain(r#"{:text #_ "λ" "é"}"#, Some(16))]
#[case::escaped(r#"{:text "a\tb"}"#, None)]
fn test_text_field_from_edn_str(#[case] input: &str, #[case] offset: Option<usize>) {
    let expected = TextField {
        text: BorrowedAddress(offset.map(|i| input[i..].as_ptr().addr())),
    };
    let tree = read_string(input).unwrap();
    assert_eq!(TextField::from_edn(&tree).unwrap(), expected);
    assert_eq!(TextField::from_edn_str(input).unwrap(), expected);
}

#[derive(Debug, PartialEq, FromEdn)]
#[edn(deny_unknown_fields)]
struct FieldNames {
    #[edn(rename = "first")]
    __map: i64,
    #[edn(rename = "second")]
    __fields: i64,
    #[edn(rename = "third")]
    __unknown: i64,
}

#[rstest]
fn test_field_names_from_edn_str() {
    let input = "{:second 7 :third 5 :first 3}";
    let expected = FieldNames {
        __map: 3,
        __fields: 7,
        __unknown: 5,
    };
    let tree = read_string(input).unwrap();
    assert_eq!(FieldNames::from_edn(&tree).unwrap(), expected);
    assert_eq!(FieldNames::from_edn_str(input).unwrap(), expected);
}

#[derive(Debug, PartialEq, FromEdn)]
struct Item {
    n: i64,
}

#[rstest]
#[case::string(r#"{:n 3 "n" 8}"#)]
#[case::symbol("{n 8 :n 3}")]
#[case::structured("{[:n] 8 :n 3}")]
#[case::discard(r#"{#_ :n "n" 8 :n 3}"#)]
#[case::distinct(r#"{:n 3 n true "n" nil 1 :a 1.0 :b}"#)]
#[case::unicode("{:n 3 :café 1 :cafe\u{301} 2}")]
#[case::ignored("{:n 3 :x [] #_ :x :y 4}")]
fn test_item_from_edn_str(#[case] input: &str) {
    let tree = read_string(input).unwrap();
    assert_eq!(Item::from_edn(&tree), Ok(Item { n: 3 }));
    assert_eq!(Item::from_edn_str(input), Ok(Item { n: 3 }));
}

#[rstest]
#[case::missing(r#"{"n" 3}"#, EdnError::De(DeError::MissingField { key: "n".into(), path: vec![] }))]
#[case::syntax(r#"{:n 3 [1] "\q"}"#, EdnError::Parse(ParseError::InvalidEscape { offset: 11 }))]
#[case::repeat("{:n 3 (1) 2 [1] 4}", EdnError::Parse(ParseError::DuplicateKey { offset: 12 }))]
#[case::keyword("{:n 3 :x 1 :x 2}", EdnError::Parse(ParseError::DuplicateKey { offset: 11 }))]
#[case::symbol("{:n 3 n 1 n 2}", EdnError::Parse(ParseError::DuplicateKey { offset: 10 }))]
#[case::string(r#"{:n 3 "n" 1 "n" 2}"#, EdnError::Parse(ParseError::DuplicateKey { offset: 12 }))]
#[case::map("{:n 3 {:x 1 :y 2} 4 {:y 2 :x 1} 5}", EdnError::Parse(ParseError::DuplicateKey { offset: 20 }))]
#[case::set("{:n 3 #{1 2} 4 #{2 1} 5}", EdnError::Parse(ParseError::DuplicateKey { offset: 15 }))]
#[case::value(r#"{:n 3 :x 1 :x "\q"}"#, EdnError::Parse(ParseError::InvalidEscape { offset: 15 }))]
fn test_item_from_edn_str_error(#[case] input: &str, #[case] expected: EdnError) {
    let tree = read_string(input).and_then(|edn| Item::from_edn(&edn).map_err(EdnError::De));
    assert_eq!(tree, Err(expected.clone()));
    assert_eq!(Item::from_edn_str(input), Err(expected));
}

#[rstest]
#[case::instant(
    r#"{:n 3 #inst "2026-01-01T00:00:00Z" 1 #inst "2026-01-01T01:00:00+01:00" 2}"#,
    cfg!(feature = "jiff"), 37,
)]
#[case::uuid(
    r#"{:n 3 #uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6" 1 #uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6" 2}"#,
    cfg!(feature = "uuid"), 53,
)]
fn test_item_from_edn_str_tags(#[case] input: &str, #[case] equal: bool, #[case] offset: usize) {
    let expected = if equal {
        Err(EdnError::Parse(ParseError::DuplicateKey { offset }))
    } else {
        Ok(Item { n: 3 })
    };
    let tree = read_string(input).and_then(|edn| Item::from_edn(&edn).map_err(EdnError::De));
    assert_eq!(tree, expected);
    assert_eq!(Item::from_edn_str(input), expected);
}

#[derive(Debug, PartialEq, FromEdn)]
enum Pair {
    Color(i64, Color),
    Item(i64, Item),
}

#[rstest]
#[case::color(r#"{:color [1 "red"]}"#, Pair::Color(1, Color::Red))]
#[case::item("{:item [1 {:n 3 5 8}]}", Pair::Item(1, Item { n: 3 }))]
fn test_pair_from_edn_str(#[case] input: &str, #[case] expected: Pair) {
    let tree = read_string(input).unwrap();
    assert_eq!(Pair::from_edn(&tree).unwrap(), expected);
    assert_eq!(Pair::from_edn_str(input).unwrap(), expected);
}

#[rstest]
#[case::record("{:item [1 []]}", DeError::TypeMismatch { expected: "Item map", got: "vector", path: vec![] })]
#[case::unit("{:color [1 0]}", DeError::TypeMismatch { expected: "keyword or string", got: "int", path: vec![] })]
#[case::list("{:item (1 {:n 3})}", DeError::TypeMismatch { expected: "vector", got: "list", path: vec![] })]
#[case::short("{:item [1]}", DeError::Custom("expected 2 elements for Pair variant item, got 1".into()))]
#[case::long("{:item [1 {:n 3} 4]}", DeError::Custom("expected 2 elements for Pair variant item, got 3".into()))]
fn test_pair_from_edn_str_error(#[case] input: &str, #[case] error: DeError) {
    let tree = read_string(input).unwrap();
    assert_eq!(Pair::from_edn(&tree), Err(error.clone()));
    assert_eq!(Pair::from_edn_str(input), Err(EdnError::De(error)));
}

#[derive(Debug, PartialEq, Default)]
struct Quantity(i64);

impl<'de> FromEdn<'de> for Quantity {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Cow::<str>::from_edn(edn)?
            .parse()
            .map(Self)
            .map_err(|error| DeError::subgrammar("quantity", error))
    }

    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        EdnStreamDeserializer::new(input)
            .read_subgrammar_all("quantity")
            .map(Self)
    }
}

#[derive(Debug, PartialEq, FromEdn)]
struct Row {
    qty: Quantity,
}

#[rstest]
#[case::direct(r#"{:qty "oops"}"#, "@6")]
#[case::discard(r#"{:qty #_ "é" , "oops"}"#, "@16")]
#[case::comment("{:qty  ;λ\r\n\u{2003}\"oops\"}", "@15")]
fn test_row_from_edn_str_error(#[case] input: &str, #[case] location: &str) {
    let tree = read_string(input).unwrap();
    let message = "invalid digit found in string";
    assert_eq!(
        Row::from_edn(&tree),
        Err(DeError::subgrammar("quantity", message))
    );
    assert_eq!(
        Row::from_edn_str(input),
        Err(EdnError::De(DeError::Subgrammar {
            grammar: "quantity",
            message: message.into(),
            path: vec![location.into()],
        }))
    );
}

#[derive(Debug, PartialEq, FromEdn)]
enum Measurement {
    New(Quantity),
    Row(Row),
    Pair(i64, Quantity),
    Named {
        #[edn(default)]
        qty: Quantity,
        other: Option<Quantity>,
    },
}

#[rstest]
#[case::newtype(r#"{:new "3"}"#, Measurement::New(Quantity(3)))]
#[case::tuple(r#"{:pair [4 #_ "é" "7"]}"#, Measurement::Pair(4, Quantity(7)))]
#[case::named(r#"{:named {:other "5"}}"#, Measurement::Named { qty: Quantity(0), other: Some(Quantity(5)) })]
#[case::ignored(r#"{:named {"qty" 1 :extra 0 [:qty] 3}}"#, Measurement::Named { qty: Quantity(0), other: None })]
fn test_measurement_from_edn_str(#[case] input: &str, #[case] expected: Measurement) {
    let tree = read_string(input).unwrap();
    assert_eq!(Measurement::from_edn(&tree).unwrap(), expected);
    assert_eq!(Measurement::from_edn_str(input).unwrap(), expected);
}

#[rstest]
#[case::newtype(r#"{:new "oops"}"#, "@6")]
#[case::nested(r#"{:row #_ 1 {:qty #_ "é" , "oops"}}"#, "@27")]
#[case::tuple(r#"{:pair [7 "oops"]}"#, "@10")]
#[case::defaulted(r#"{:named {:qty "oops"}}"#, "@14")]
#[case::optional(r#"{:named {:other "oops"}}"#, "@16")]
fn test_measurement_from_edn_str_subgrammar(#[case] input: &str, #[case] location: &str) {
    let tree = read_string(input).unwrap();
    let message = "invalid digit found in string";
    assert_eq!(
        Measurement::from_edn(&tree),
        Err(DeError::subgrammar("quantity", message))
    );
    assert_eq!(
        Measurement::from_edn_str(input),
        Err(EdnError::De(DeError::Subgrammar {
            grammar: "quantity",
            message: message.into(),
            path: vec![location.into()],
        }))
    );
}

#[rstest]
#[case::newtype(r#"{:new "oops" "#, ParseError::UnexpectedEof { offset: 13 })]
#[case::tuple(r#"{:pair [3 "oops"]} 4"#, ParseError::TrailingContent { offset: 19 })]
#[case::shape("{:named 1} tail", ParseError::TrailingContent { offset: 11 })]
#[case::named(r#"{:named {:qty "oops" :trailing "\q"}}"#, ParseError::InvalidEscape { offset: 32 })]
#[case::unknown(r#"{:unknown "\q"}"#, ParseError::InvalidEscape { offset: 11 })]
#[case::defaulted(r#"{:named {:qty "0" :qty "1"}}"#, ParseError::DuplicateKey { offset: 18 })]
#[case::optional(r#"{:named {:other "1" :other "2"}}"#, ParseError::DuplicateKey { offset: 20 })]
#[case::ignored("{:named {:extra 1 :extra 2}}", ParseError::DuplicateKey { offset: 18 })]
#[case::sequence("{:named {(1) true [1] false}}", ParseError::DuplicateKey { offset: 18 })]
fn test_measurement_from_edn_str_syntax(#[case] input: &str, #[case] error: ParseError) {
    let expected = EdnError::Parse(error);
    assert_eq!(read_string(input), Err(expected.clone()));
    assert_eq!(Measurement::from_edn_str(input), Err(expected));
}
