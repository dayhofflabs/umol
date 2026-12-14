//! Tests for #[derive(FromEdn)] and #[derive(ToEdn)].

#[path = "derives/whitespace.rs"]
mod whitespace;

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

use rstest::rstest;
use umol_edn::serde::DynEdn;
use umol_edn::{
    read_string, DeError, Edn, EdnError, EdnStreamDeserializer, FromEdn, ParseError, ToEdn,
};

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
enum Color {
    Red,
    DarkBlue,
    LightGreen,
}

#[rstest]
#[case::red(":red", Color::Red, "red")]
#[case::compound(":dark-blue", Color::DarkBlue, "dark-blue")]
#[case::green(":light-green", Color::LightGreen, "light-green")]
#[case::string(r#""dark-blue""#, Color::DarkBlue, "dark-blue")]
#[case::discard(r#"#_ "red" "light-green""#, Color::LightGreen, "light-green")]
#[case::map("{:dark-blue nil}", Color::DarkBlue, "dark-blue")]
#[case::comments("{#_ :blue :red ;value\r\n #_ false nil, #_ 3}", Color::Red, "red")]
fn test_color_from_edn_str_roundtrip(
    #[case] input: &str,
    #[case] expected: Color,
    #[case] key: &str,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Color::from_edn(&tree).unwrap(), expected);
    assert_eq!(Color::from_edn_str(input).unwrap(), expected);
    let output = expected.to_edn();
    assert_eq!(output, Edn::keyword(key));
    assert_eq!(Color::from_edn(&output).unwrap(), expected);
    assert_eq!(Color::from_edn_str(&output.to_string()).unwrap(), expected);
}

#[rstest]
#[case::integer(
    "7",
    DeError::TypeMismatch { expected: "keyword, string or single-key map", got: "int", path: vec![] },
    ParseError::UnexpectedToken { offset: 0, found: '7' }.into()
)]
#[case::empty(
    "{}",
    DeError::Custom("expected single-key map for Color variant, got 0 keys".into()),
    ParseError::UnexpectedToken { offset: 1, found: '}' }.into()
)]
#[case::multiple(
    "{:red 1 :dark-blue nil}",
    DeError::Custom("expected single-key map for Color variant, got 2 keys".into()),
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::string_key(
    r#"{"red" nil}"#,
    DeError::TypeMismatch { expected: "keyword", got: "string", path: vec![] },
    ParseError::UnexpectedToken { offset: 1, found: '"' }.into()
)]
#[case::symbol_key(
    "{red nil}",
    DeError::TypeMismatch { expected: "keyword", got: "symbol", path: vec![] },
    ParseError::UnexpectedToken { offset: 1, found: 'r' }.into()
)]
#[case::number(
    "{:red 3}",
    DeError::TypeMismatch { expected: "nil", got: "int", path: vec![] },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::string(
    r#"{:red "nil"}"#,
    DeError::TypeMismatch { expected: "nil", got: "string", path: vec![] },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::keyword(
    "{:red :nil}",
    DeError::TypeMismatch { expected: "nil", got: "keyword", path: vec![] },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::vector(
    "{:dark-blue []}",
    DeError::TypeMismatch { expected: "nil", got: "vector", path: vec![] },
    DeError::Custom("expected nil for Color variant dark-blue".into()).into()
)]
fn test_color_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Color::from_edn(&tree), Err(error));
    assert_eq!(Color::from_edn_str(input), Err(stream_error));
}

#[rstest]
#[case::unknown(":magenta", DeError::Custom(r#"unknown Color variant: "magenta""#.into()))]
#[case::unknown_map("{:magenta nil}", DeError::Custom(r#"unknown Color variant: "magenta""#.into()))]
fn test_color_from_edn_str_variant(#[case] input: &str, #[case] error: DeError) {
    let tree = read_string(input).unwrap();
    assert_eq!(Color::from_edn(&tree), Err(error.clone()));
    assert_eq!(Color::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::missing(
    "{:red}",
    ParseError::UnexpectedToken { offset: 5, found: '}' },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::escape(
    r#""r\u0065d""#,
    ParseError::InvalidEscape { offset: 2 },
    ParseError::InvalidEscape { offset: 2 }.into()
)]
#[case::duplicate(
    "{:red nil :red nil}",
    ParseError::DuplicateKey { offset: 10 },
    ParseError::UnexpectedToken { offset: 10, found: ':' }.into()
)]
#[case::trailing(
    "{:red nil} tail",
    ParseError::TrailingContent { offset: 11 },
    ParseError::TrailingContent { offset: 11 }.into()
)]
#[case::discard(
    "{:red nil} #_ [",
    ParseError::UnexpectedEof { offset: 15 },
    ParseError::UnexpectedEof { offset: 15 }.into()
)]
fn test_color_from_edn_str_syntax(
    #[case] input: &str,
    #[case] error: ParseError,
    #[case] stream_error: EdnError,
) {
    assert_eq!(read_string(input), Err(error.into()));
    assert_eq!(Color::from_edn_str(input), Err(stream_error));
}

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
enum Bond {
    #[edn(rename = "bond/single")]
    Single,
    #[edn(rename = "double")]
    Double,
}

#[rstest]
#[case::single(":bond/single", Bond::Single, "bond/single")]
#[case::double(":double", Bond::Double, "double")]
#[case::string(r#""bond/single""#, Bond::Single, "bond/single")]
#[case::map("{:bond/single nil}", Bond::Single, "bond/single")]
fn test_bond_from_edn_str(#[case] input: &str, #[case] expected: Bond, #[case] key: &str) {
    let tree = read_string(input).unwrap();
    assert_eq!(Bond::from_edn(&tree).unwrap(), expected);
    assert_eq!(Bond::from_edn_str(input).unwrap(), expected);
    assert_eq!(expected.to_edn(), Edn::keyword(key));
}

#[derive(Debug, PartialEq, FromEdn, ToEdn)]
enum Qualified {
    #[edn(rename = "app/é")]
    Entry {
        #[edn(rename = "id/α2")]
        id: i64,
        #[edn(skip, rename = "bad key")]
        cached: i64,
    },
}

#[rstest]
fn test_qualified_from_edn_str_roundtrip() {
    let text = "{:app/é {:id/α2 7}}";
    let value = Qualified::Entry { id: 7, cached: 0 };
    let tree = value.to_edn();
    assert_eq!(tree.to_string(), text);
    assert_eq!(read_string(text).unwrap(), tree);
    assert_eq!(Qualified::from_edn(&tree).unwrap(), value);
    assert_eq!(Qualified::from_edn_str(text).unwrap(), value);
}

#[derive(Debug, Clone, PartialEq, FromEdn, ToEdn)]
enum Value {
    Nil,
    #[edn(rename = "item/empty")]
    Empty,
    #[edn(rename = "int")]
    Integer(Score),
    Pair(i64, i64),
    Named {
        name: String,
        value: i64,
    },
}

#[rstest]
#[case::unit(":nil", Value::Nil, ":nil")]
#[case::string(r#""nil""#, Value::Nil, ":nil")]
#[case::map("{:nil nil}", Value::Nil, ":nil")]
#[case::renamed(":item/empty", Value::Empty, ":item/empty")]
#[case::renamed_string(r#""item/empty""#, Value::Empty, ":item/empty")]
#[case::renamed_map("{:item/empty #_ [1] nil}", Value::Empty, ":item/empty")]
#[case::newtype("{:int 7}", Value::Integer(Score(7)), "{:int 7}")]
#[case::tuple("{:pair [3 5]}", Value::Pair(3, 5), "{:pair [3 5]}")]
#[case::named(r#"{:named {:value 10 :name "x"}}"#, Value::Named { name: "x".into(), value: 10 }, r#"{:named {:name "x" :value 10}}"#)]
fn test_value_from_edn_str_roundtrip(
    #[case] input: &str,
    #[case] expected: Value,
    #[case] canonical: &str,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Value::from_edn(&tree).unwrap(), expected);
    assert_eq!(Value::from_edn_str(input).unwrap(), expected);
    let output = expected.to_edn();
    assert_eq!(output.to_string(), canonical);
    assert_eq!(Value::from_edn(&output).unwrap(), expected);
    assert_eq!(Value::from_edn_str(canonical).unwrap(), expected);
}

#[rstest]
#[case::integer(
    "123",
    DeError::TypeMismatch { expected: "keyword, string or single-key map", got: "int", path: vec![] },
    ParseError::UnexpectedToken { offset: 0, found: '1' }.into()
)]
#[case::empty(
    "{}",
    DeError::Custom("expected single-key map for Value variant, got 0 keys".into()),
    ParseError::UnexpectedToken { offset: 1, found: '}' }.into()
)]
#[case::multiple(
    "{:nil nil :int 1}",
    DeError::Custom("expected single-key map for Value variant, got 2 keys".into()),
    ParseError::UnexpectedToken { offset: 10, found: ':' }.into()
)]
#[case::multiple_data(
    "{:int [] :nil nil}",
    DeError::Custom("expected single-key map for Value variant, got 2 keys".into()),
    ParseError::InvalidNumber { offset: 6 }.into()
)]
#[case::discarded(
    "{#_ :int #_ 5}",
    DeError::Custom("expected single-key map for Value variant, got 0 keys".into()),
    ParseError::UnexpectedToken { offset: 13, found: '}' }.into()
)]
#[case::string_key(
    r#"{"nil" nil}"#,
    DeError::TypeMismatch { expected: "keyword", got: "string", path: vec![] },
    ParseError::UnexpectedToken { offset: 1, found: '"' }.into()
)]
#[case::number(
    "{:nil 5}",
    DeError::TypeMismatch { expected: "nil", got: "int", path: vec![] },
    DeError::Custom("expected nil for Value variant nil".into()).into()
)]
#[case::boolean(
    "{:item/empty false}",
    DeError::TypeMismatch { expected: "nil", got: "bool", path: vec![] },
    DeError::Custom("expected nil for Value variant item/empty".into()).into()
)]
#[case::vector(
    "{:nil [1 2]}",
    DeError::TypeMismatch { expected: "nil", got: "vector", path: vec![] },
    DeError::Custom("expected nil for Value variant nil".into()).into()
)]
#[case::newtype(
    r#"{:int "3"}"#,
    DeError::TypeMismatch { expected: "int", got: "string", path: vec![] },
    ParseError::InvalidNumber { offset: 6 }.into()
)]
#[case::tuple(
    "{:pair [3 nil]}",
    DeError::TypeMismatch { expected: "int", got: "nil", path: vec![] },
    ParseError::InvalidNumber { offset: 10 }.into()
)]
#[case::named(
    "{:named {:name 3 :value 1}}",
    DeError::TypeMismatch { expected: "string", got: "int", path: vec![] },
    ParseError::UnexpectedToken { offset: 15, found: '3' }.into()
)]
fn test_value_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Value::from_edn(&tree), Err(error));
    assert_eq!(Value::from_edn_str(input), Err(stream_error));
}

#[rstest]
#[case::unknown(":bogus", DeError::Custom(r#"unknown Value variant: "bogus""#.into()))]
#[case::rename("{:empty nil}", DeError::Custom(r#"unknown Value variant: "empty""#.into()))]
#[case::bare_data(r#""int""#, DeError::Custom(r#"unknown Value variant: "int""#.into()))]
fn test_value_from_edn_str_variant(#[case] input: &str, #[case] error: DeError) {
    let tree = read_string(input).unwrap();
    assert_eq!(Value::from_edn(&tree), Err(error.clone()));
    assert_eq!(Value::from_edn_str(input), Err(EdnError::De(error)));
}

#[rstest]
#[case::unit(
    "{:nil nil :nil 5}",
    ParseError::DuplicateKey { offset: 10 },
    ParseError::UnexpectedToken { offset: 10, found: ':' }.into()
)]
#[case::newtype(
    "{:int [] :int 1}",
    ParseError::DuplicateKey { offset: 9 },
    ParseError::InvalidNumber { offset: 6 }.into()
)]
#[case::tuple(
    "{:pair [1 2] :pair [3 4]}",
    ParseError::DuplicateKey { offset: 13 },
    ParseError::UnexpectedToken { offset: 13, found: ':' }.into()
)]
#[case::named(
    "{:named {} :named {}}",
    ParseError::DuplicateKey { offset: 11 },
    DeError::MissingField { key: "name".into(), path: vec![] }.into()
)]
#[case::missing(
    "{:nil #_ 5}",
    ParseError::UnexpectedToken { offset: 10, found: '}' },
    DeError::Custom("expected nil for Value variant nil".into()).into()
)]
#[case::value(
    r#"{:nil 8 :n "\q"}"#,
    ParseError::InvalidEscape { offset: 12 },
    DeError::Custom("expected nil for Value variant nil".into()).into()
)]
#[case::trailing(
    "{:nil 1} more",
    ParseError::TrailingContent { offset: 9 },
    DeError::Custom("expected nil for Value variant nil".into()).into()
)]
fn test_value_from_edn_str_syntax(
    #[case] input: &str,
    #[case] error: ParseError,
    #[case] stream_error: EdnError,
) {
    assert_eq!(read_string(input), Err(error.into()));
    assert_eq!(Value::from_edn_str(input), Err(stream_error));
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
#[case::set(r#"{:name "é" :ignored #{(1) [1]}}"#, ParseError::DuplicateSetMember { offset: 27 })]
#[case::map(r#"{:name "é" :ignored {:a 1 :a 2}}"#, ParseError::DuplicateKey { offset: 27 })]
#[case::discard(r#"{:name "é" :λ 1 #_ 0 , :λ 2}"#, ParseError::DuplicateKey { offset: 25 })]
fn test_config_from_edn_str_ignored(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(read_string(input), Err(error.into()));
    assert_eq!(
        Config::from_edn_str(input),
        Ok(Config {
            name: "é".into(),
            items: vec![],
            tags: HashSet::new(),
            metadata: HashMap::new(),
            label: None,
        })
    );
}

#[rstest]
#[case::field(r#"{:name "é" :tags #{"a" "a"}}"#, ParseError::DuplicateSetMember { offset: 24 })]
#[case::optional(r#"{:name "é" :label "a" :label "b"}"#, ParseError::DuplicateKey { offset: 23 })]
#[case::defaulted(r#"{:name "é" :items [] :items [3]}"#, ParseError::DuplicateKey { offset: 22 })]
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

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
#[edn(transparent)]
struct Score(i64);

#[rstest]
#[case::number("7", Score(7))]
#[case::discard("#_ 9 13", Score(13))]
fn test_score_from_edn_str_roundtrip(#[case] input: &str, #[case] expected: Score) {
    let tree = read_string(input).unwrap();
    assert_eq!(Score::from_edn(&tree).unwrap(), expected);
    assert_eq!(Score::from_edn_str(input).unwrap(), expected);
    let output = expected.to_edn();
    assert_eq!(output, tree);
    assert_eq!(Score::from_edn_str(&output.to_string()).unwrap(), expected);
}

#[rstest]
#[case::vector(
    "[7]",
    DeError::TypeMismatch { expected: "int", got: "vector", path: vec![] },
    ParseError::InvalidNumber { offset: 0 }.into()
)]
fn test_score_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Score::from_edn(&tree), Err(error));
    assert_eq!(Score::from_edn_str(input), Err(stream_error));
}

#[derive(Debug, Clone, PartialEq, Eq, FromEdn, ToEdn)]
#[edn(transparent)]
struct Label {
    value: String,
}

#[rstest]
#[case::string(r#""hello""#, "hello")]
#[case::escape(r#""a\tb""#, "a\tb")]
fn test_label_from_edn_str_roundtrip(#[case] input: &str, #[case] value: &str) {
    let expected = Label {
        value: value.into(),
    };
    let tree = read_string(input).unwrap();
    assert_eq!(Label::from_edn(&tree).unwrap(), expected);
    assert_eq!(Label::from_edn_str(input).unwrap(), expected);
    let output = expected.to_edn();
    assert_eq!(output, tree);
    assert_eq!(Label::from_edn_str(&output.to_string()).unwrap(), expected);
}

#[rstest]
#[case::map(
    r#"{:value "hello"}"#,
    DeError::TypeMismatch { expected: "string", got: "map", path: vec![] },
    ParseError::UnexpectedToken { offset: 0, found: '{' }.into()
)]
fn test_label_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Label::from_edn(&tree), Err(error));
    assert_eq!(Label::from_edn_str(input), Err(stream_error));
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
#[case::keywords(r#"{:z 3 :count 1 :a 2 :name "x"}"#, &["z", "a"])]
#[case::mixed(r#"{:z 3 :count 1 "n" 2 :name "x" 5 8}"#, &["z", r#""n""#, "5"])]
fn test_strict_from_edn_unknown_fields(#[case] input: &str, #[case] keys: &[&str]) {
    let tree = read_string(input).unwrap();
    for error in [
        Strict::from_edn(&tree).unwrap_err().into(),
        Strict::from_edn_str(input).unwrap_err(),
    ] {
        assert!(
            matches!(error, EdnError::De(DeError::UnknownField { key, path })
            if keys.contains(&key.as_str()) && path.is_empty())
        );
    }
}

#[rstest]
#[case::missing(r#"{"name" "x" :count 1}"#, r#""name""#)]
#[case::field(r#"{:z 1 :name "x" :count []}"#, "z")]
#[case::incomplete(r#"{:name "x" :count 1 :extra [}"#, "extra")]
#[case::keyword(r#"{:name "x" :count 1 :extra 1 :extra 2}"#, "extra")]
#[case::integer(r#"{:name "x" :count 1 5 :a 5 :b}"#, "5")]
#[case::sequence(r#"{:name "x" :count 1 (1) 3 [1] 4}"#, "(1)")]
#[case::duplicate("{:extra 1 :extra 2}", "extra")]
#[case::value(r#"{:name "x" :count 1 :extra 1 :extra "\q"}"#, "extra")]
#[case::trailing(r#"{:name "x" :count 1 5 0} more"#, "5")]
fn test_strict_from_edn_stream_unknown_field(#[case] input: &str, #[case] key: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    assert_eq!(
        Strict::from_edn_stream(&mut stream),
        Err(DeError::UnknownField {
            key: key.into(),
            path: vec![],
        }
        .into())
    );
    assert_eq!(stream.position(), input.find(key).unwrap() + key.len());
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

#[derive(ToEdn)]
enum Message {
    Row {
        #[edn(rename = "field")]
        __inner: i64,
        #[edn(skip_if = "is_zero")]
        is_zero: i64,
        count: Option<i64>,
    },
}

#[rstest]
#[case::zero_absent(0, None, "{:row {:field 3}}")]
#[case::zero_present(0, Some(7), "{:row {:field 3 :count 7}}")]
#[case::nonzero_absent(5, None, "{:row {:field 3 :is-zero 5}}")]
#[case::nonzero_present(5, Some(7), "{:row {:field 3 :is-zero 5 :count 7}}")]
fn test_message_to_edn(#[case] value: i64, #[case] count: Option<i64>, #[case] expected: &str) {
    let message = Message::Row {
        __inner: 3,
        is_zero: value,
        count,
    };
    assert_eq!(message.to_edn(), read_string(expected).unwrap());
}

fn m(value: &i64) -> bool {
    *value < 0
}

#[derive(ToEdn)]
struct Counter {
    #[edn(skip_if = "m")]
    n: i64,
}

#[rstest]
#[case::negative(-1, "{}")]
#[case::positive(5, "{:n 5}")]
fn test_counter_to_edn(#[case] n: i64, #[case] expected: &str) {
    assert_eq!(Counter { n }.to_edn(), read_string(expected).unwrap());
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
fn test_record_from_edn_str_skipped(#[case] input: &str, #[case] offset: usize) {
    let error = EdnError::Parse(ParseError::DuplicateKey { offset });
    assert_eq!(read_string(input), Err(error.clone()));
    assert_eq!(
        Record::from_edn_str(input),
        Ok(Record {
            name: "a".into(),
            cached: 0,
            score: 2
        })
    );
}

// ---------------------------------------------------------------------------
// from_edn / from_edn_str parity
// ---------------------------------------------------------------------------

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

#[rstest]
#[case::keyword(r#"{:color :dark-blue :label "sea"}"#)]
#[case::string(r#"{:color "dark-blue" :label "sea"}"#)]
#[case::map(r#"{:color {:dark-blue nil} :label "sea"}"#)]
fn test_settings_from_edn_str_roundtrip(#[case] input: &str) {
    let expected = Settings {
        color: Color::DarkBlue,
        label: Some("sea".into()),
    };
    let tree = read_string(input).unwrap();
    assert_eq!(Settings::from_edn(&tree).unwrap(), expected);
    assert_eq!(Settings::from_edn_str(input).unwrap(), expected);
    let output = expected.to_edn();
    assert_eq!(output.to_string(), r#"{:color :dark-blue :label "sea"}"#);
    assert_eq!(Settings::from_edn(&output).unwrap(), expected);
}

#[rstest]
#[case::payload(
    "{:color {:red {}}}",
    DeError::TypeMismatch { expected: "nil", got: "map", path: vec![] },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::multiple(
    "{:color {:red nil :light-green nil}}",
    DeError::Custom("expected single-key map for Color variant, got 2 keys".into()),
    ParseError::UnexpectedToken { offset: 18, found: ':' }.into()
)]
fn test_settings_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Settings::from_edn(&tree), Err(error));
    assert_eq!(Settings::from_edn_str(input), Err(stream_error));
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
#[case::escape(r#"{:n [] :text "é\u0041"}"#, ParseError::InvalidNumber { offset: 4 })]
#[case::duplicate(r#"{:n [] :n 2 :text "ok"}"#, ParseError::InvalidNumber { offset: 4 })]
#[case::duplicate_value(r#"{:n 1 :n "\q"}"#, ParseError::DuplicateKey { offset: 6 })]
#[case::discard("{:n []} #_ [", ParseError::InvalidNumber { offset: 4 })]
#[case::trailing("{:n []} more", ParseError::InvalidNumber { offset: 4 })]
#[case::missing("{:text []}", ParseError::UnexpectedToken { offset: 7, found: '[' })]
#[case::reversed("{:text 1 :n []}", ParseError::UnexpectedToken { offset: 7, found: '1' })]
fn test_data_from_edn_str_error(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(Data::from_edn_str(input), Err(error.into()));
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
#[case::value(r#"{:n 3 :x 1 :x "\q"}"#, EdnError::Parse(ParseError::InvalidEscape { offset: 15 }))]
fn test_item_from_edn_str_error(#[case] input: &str, #[case] expected: EdnError) {
    let tree = read_string(input).and_then(|edn| Item::from_edn(&edn).map_err(EdnError::De));
    assert_eq!(tree, Err(expected.clone()));
    assert_eq!(Item::from_edn_str(input), Err(expected));
}

#[rstest]
#[case::repeat("{:n 3 (1) 2 [1] 4}", 12)]
#[case::keyword("{:n 3 :x 1 :x 2}", 11)]
#[case::symbol("{:n 3 n 1 n 2}", 10)]
#[case::string(r#"{:n 3 "n" 1 "n" 2}"#, 12)]
#[case::map("{:n 3 {:x 1 :y 2} 4 {:y 2 :x 1} 5}", 20)]
#[case::set("{:n 3 #{1 2} 4 #{2 1} 5}", 15)]
fn test_item_from_edn_str_ignored(#[case] input: &str, #[case] offset: usize) {
    assert_eq!(
        read_string(input),
        Err(ParseError::DuplicateKey { offset }.into())
    );
    assert_eq!(Item::from_edn_str(input), Ok(Item { n: 3 }));
}

#[rstest]
#[case::instant(
    r#"{:n 3 #inst "2026-01-01T00:00:00Z" 1 #inst "2026-01-01T01:00:00+01:00" 2}"#,
    if cfg!(feature = "jiff") {
        ParseError::DuplicateKey { offset: 37 }
    } else {
        ParseError::UnsupportedFeature { offset: 7, feature: "jiff" }
    },
)]
#[case::uuid(
    r#"{:n 3 #uuid "f81d4fae-7dec-11d0-a765-00a0c91e6bf6" 1 #uuid "F81D4FAE-7DEC-11D0-A765-00A0C91E6BF6" 2}"#,
    if cfg!(feature = "uuid") {
        ParseError::DuplicateKey { offset: 53 }
    } else {
        ParseError::UnsupportedFeature { offset: 7, feature: "uuid" }
    },
)]
fn test_item_from_edn_str_tags(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(read_string(input), Err(error.into()));
    assert_eq!(Item::from_edn_str(input), Ok(Item { n: 3 }));
}

#[derive(Debug, PartialEq, FromEdn)]
enum Pair {
    Color(i64, Color),
    Item(i64, Item),
}

#[rstest]
#[case::color(r#"{:color [1 "red"]}"#, Pair::Color(1, Color::Red))]
#[case::unit_map("{:color [1 {:red nil}]}", Pair::Color(1, Color::Red))]
#[case::item("{:item [1 {:n 3 5 8}]}", Pair::Item(1, Item { n: 3 }))]
fn test_pair_from_edn_str(#[case] input: &str, #[case] expected: Pair) {
    let tree = read_string(input).unwrap();
    assert_eq!(Pair::from_edn(&tree).unwrap(), expected);
    assert_eq!(Pair::from_edn_str(input).unwrap(), expected);
}

#[rstest]
#[case::record(
    "{:item [1 []]}",
    DeError::TypeMismatch { expected: "Item map", got: "vector", path: vec![] },
    ParseError::UnexpectedToken { offset: 10, found: '[' }.into()
)]
#[case::unit(
    "{:color [1 0]}",
    DeError::TypeMismatch { expected: "keyword, string or single-key map", got: "int", path: vec![] },
    ParseError::UnexpectedToken { offset: 11, found: '0' }.into()
)]
#[case::payload(
    "{:color [1 {:red 2}]}",
    DeError::TypeMismatch { expected: "nil", got: "int", path: vec![] },
    DeError::Custom("expected nil for Color variant red".into()).into()
)]
#[case::keyword(
    ":color",
    DeError::TypeMismatch { expected: "single-key map", got: "keyword", path: vec![] },
    ParseError::UnexpectedToken { offset: 0, found: ':' }.into()
)]
#[case::string(
    r#""color""#,
    DeError::TypeMismatch { expected: "single-key map", got: "string", path: vec![] },
    ParseError::UnexpectedToken { offset: 0, found: '"' }.into()
)]
#[case::list(
    "{:item (1 {:n 3})}",
    DeError::TypeMismatch { expected: "vector", got: "list", path: vec![] },
    ParseError::UnexpectedToken { offset: 7, found: '(' }.into()
)]
#[case::short(
    "{:item [1]}",
    DeError::Custom("expected 2 elements for Pair variant item, got 1".into()),
    ParseError::UnexpectedToken { offset: 9, found: ']' }.into()
)]
#[case::long(
    "{:item [1 {:n 3} 4]}",
    DeError::Custom("expected 2 elements for Pair variant item, got 3".into()),
    ParseError::UnexpectedToken { offset: 17, found: '4' }.into()
)]
fn test_pair_from_edn_str_error(
    #[case] input: &str,
    #[case] error: DeError,
    #[case] stream_error: EdnError,
) {
    let tree = read_string(input).unwrap();
    assert_eq!(Pair::from_edn(&tree), Err(error));
    assert_eq!(Pair::from_edn_str(input), Err(stream_error));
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

    fn from_edn_stream(stream: &mut EdnStreamDeserializer<'de>) -> Result<Self, EdnError> {
        stream.read_subgrammar("quantity").map(Self)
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
#[case::newtype(r#"{:new "oops" "#, r#"{:new "oops""#)]
#[case::tuple(r#"{:pair [3 "oops"]} 4"#, r#"{:pair [3 "oops""#)]
#[case::nested(r#"{:named {:qty "oops" :trailing "\q"}}"#, r#"{:named {:qty "oops""#)]
fn test_measurement_from_edn_stream_subgrammar(#[case] input: &str, #[case] consumed: &str) {
    let mut stream = EdnStreamDeserializer::new(input);
    assert!(matches!(
        Measurement::from_edn_stream(&mut stream),
        Err(EdnError::De(DeError::Subgrammar {
            grammar: "quantity",
            ..
        }))
    ));
    assert_eq!(stream.position(), consumed.len());
}

#[rstest]
#[case::shape("{:named 1} tail", ParseError::UnexpectedToken { offset: 8, found: '1' }.into())]
#[case::unknown(r#"{:unknown "\q"}"#, DeError::Custom(r#"unknown Measurement variant: "unknown""#.into()).into())]
#[case::defaulted(r#"{:named {:qty "0" :qty "1"}}"#, ParseError::DuplicateKey { offset: 18 }.into())]
#[case::optional(r#"{:named {:other "1" :other "2"}}"#, ParseError::DuplicateKey { offset: 20 }.into())]
fn test_measurement_from_edn_str_syntax(#[case] input: &str, #[case] error: EdnError) {
    assert_eq!(Measurement::from_edn_str(input), Err(error));
}

#[rstest]
#[case::ignored("{:named {:extra 1 :extra 2}}")]
#[case::sequence("{:named {(1) true [1] false}}")]
fn test_measurement_from_edn_str_ignored(#[case] input: &str) {
    assert_eq!(
        read_string(input),
        Err(ParseError::DuplicateKey { offset: 18 }.into())
    );
    assert_eq!(
        Measurement::from_edn_str(input),
        Ok(Measurement::Named {
            qty: Quantity(0),
            other: None
        })
    );
}

#[derive(Debug, Default, PartialEq)]
struct Cache(i64);

#[derive(Debug, PartialEq, FromEdn, ToEdn)]
#[edn(default)]
enum Entry {
    Hidden(#[edn(skip)] Cache),
    Row(i64, #[edn(skip)] Cache, String),
    Size {
        width: i64,
        height: i64,
        title: Option<String>,
        #[edn(skip)]
        cache: Cache,
    },
}

#[rstest]
#[case::sole(Entry::Hidden(Cache(9)), ":hidden", Entry::Hidden(Cache(0)))]
#[case::middle(Entry::Row(3, Cache(8), "x".into()), r#"{:row [3 "x"]}"#, Entry::Row(3, Cache(0), "x".into()))]
fn test_entry_to_edn(#[case] value: Entry, #[case] text: &str, #[case] expected: Entry) {
    let output = value.to_edn();
    assert_eq!(output.to_string(), text);
    assert_eq!(Entry::from_edn(&output).unwrap(), expected);
    assert_eq!(Entry::from_edn_str(text).unwrap(), expected);
}

#[rstest]
#[case::default("{:size {:width 3}}", None, "{:size {:height 0 :width 3}}")]
#[case::supplied(
    r#"{:size {:width 3 :title "a" :cache 7}}"#,
    Some("a"),
    r#"{:size {:height 0 :title "a" :width 3}}"#
)]
fn test_entry_from_edn_str(#[case] input: &str, #[case] title: Option<&str>, #[case] output: &str) {
    let expected = Entry::Size {
        width: 3,
        height: 0,
        title: title.map(str::to_owned),
        cache: Cache(0),
    };
    assert_eq!(
        Entry::from_edn(&read_string(input).unwrap()).unwrap(),
        expected
    );
    assert_eq!(Entry::from_edn_str(input).unwrap(), expected);
    assert_eq!(expected.to_edn().to_string(), output);
}

#[derive(Debug, PartialEq, FromEdn, ToEdn)]
#[edn(transparent)]
struct Hidden(#[edn(skip)] Cache);

#[rstest]
fn test_hidden_to_edn() {
    assert_eq!(Hidden(Cache(7)).to_edn(), Edn::Nil);
    assert_eq!(Hidden::from_edn(&Edn::Nil), Ok(Hidden(Cache(0))));
    assert_eq!(Hidden::from_edn_str("nil"), Ok(Hidden(Cache(0))));
}

#[rstest]
fn test_item_from_edn_stream() {
    let mut stream = EdnStreamDeserializer::new("[{:n 3} #_ 1 {:n 5} :red {:int 7}]");
    stream.consume_byte(b'[').unwrap();
    assert_eq!(Item::from_edn_stream(&mut stream), Ok(Item { n: 3 }));
    assert_eq!(Item::from_edn_stream(&mut stream), Ok(Item { n: 5 }));
    assert_eq!(Color::from_edn_stream(&mut stream), Ok(Color::Red));
    assert_eq!(
        Value::from_edn_stream(&mut stream),
        Ok(Value::Integer(Score(7)))
    );
    stream.consume_byte(b']').unwrap();
    stream.expect_eof().unwrap();
}

#[rstest]
fn test_value_from_edn_stream_error() {
    let input = format!("{{:named {{}} :named [{}]}}", "0 ".repeat(1024));
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(
        Value::from_edn_stream(&mut stream),
        Err(EdnError::De(DeError::MissingField {
            key: "name".into(),
            path: vec![]
        }))
    );
    assert_eq!(stream.position(), "{:named {}".len());
}

#[rstest]
fn test_data_from_edn_stream_error() {
    let input = format!("{{:n [] :text [{}]}}", "0 ".repeat(1024));
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(
        Data::from_edn_stream(&mut stream),
        Err(ParseError::InvalidNumber { offset: 4 }.into())
    );
    assert_eq!(stream.position(), 4);
}

#[rstest]
#[case::field(r#"{:n 7 :text "é\q"}"#, ParseError::InvalidEscape { offset: 15 })]
#[case::trailing(r#"{:n 7 :text "x"} 9"#, ParseError::TrailingContent { offset: 17 })]
fn test_data_from_edn_str_position(#[case] input: &str, #[case] error: ParseError) {
    assert_eq!(Data::from_edn_str(input), Err(error.into()));
}

#[derive(Debug, PartialEq, FromEdn)]
struct Selection {
    value: Option<Option<i64>>,
}

#[rstest]
fn test_selection_from_edn_str() {
    let input = "{:value nil}";
    let expected = Selection { value: Some(None) };
    assert_eq!(
        Selection::from_edn(&read_string(input).unwrap()).unwrap(),
        expected
    );
    assert_eq!(Selection::from_edn_str(input).unwrap(), expected);
    let mut stream = EdnStreamDeserializer::new("{:value nil :value 1}");
    assert_eq!(
        Selection::from_edn_stream(&mut stream),
        Err(ParseError::DuplicateKey { offset: 12 }.into())
    );
    assert_eq!(stream.position(), "{:value nil :value".len());
}

#[derive(Debug, PartialEq)]
struct Amount(Quantity);

impl<'de> FromEdn<'de> for Amount {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        Quantity::from_edn(edn).map(Self)
    }
}

#[rstest]
fn test_amount_from_edn_stream() {
    let mut stream = EdnStreamDeserializer::new(r#" "oops" "7""#);
    assert_eq!(
        Amount::from_edn_stream(&mut stream),
        Err(EdnError::De(DeError::subgrammar(
            "quantity",
            "invalid digit found in string"
        )))
    );
    assert_eq!(
        Amount::from_edn_stream(&mut stream),
        Ok(Amount(Quantity(7)))
    );
}

#[rstest]
fn test_measurement_from_edn_stream_error() {
    let input = format!("{{:pair [false [{}]]}}", "0 ".repeat(1024));
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(
        Measurement::from_edn_stream(&mut stream),
        Err(ParseError::InvalidNumber { offset: 8 }.into())
    );
    assert_eq!(stream.position(), "{:pair [".len());
}
