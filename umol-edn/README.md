# umol-edn

Read, write and convert [Extensible Data Notation](https://github.com/edn-format/edn)
in Rust. See the [crate specification][spec] for the supported
grammar, extensions and reader limits.

## Installation

```sh
cargo add umol-edn
```

The default build includes the tree reader, native conversion traits,
cursor and formatter. Enable just the features you use, for example
`cargo add umol-edn --features macros,uuid`.

| Feature | Adds |
| --- | --- |
| `macros` | `#[derive(FromEdn, ToEdn)]` and the `edn!` literal constructor |
| `serde` | Serde traits and conversion functions in `umol_edn::serde` |
| `indexmap` | Native conversions for `IndexMap`. EDN maps still have unspecified iteration order. |
| `bignum` | Arbitrary-precision `N` integers and `M` decimals, and promotion of integers beyond `i64` |
| `jiff` | Read `#inst`, compare by timestamp and convert `jiff::Timestamp` to EDN |
| `uuid` | Read `#uuid`, compare by UUID and convert `uuid::Uuid` to EDN |

Without the corresponding feature, reading `#inst` or `#uuid` returns
`ParseError::UnsupportedFeature` before parsing the payload or calling a custom reader.
Skipping, slicing, direct construction and writing still work. Directly
constructed payloads compare structurally when the feature is disabled.
See the [timestamp range and precision limits][instants].

## Choosing a reader

| If you want to… | Use | Cost |
| --- | --- | --- |
| Inspect arbitrary EDN | `read_string` for one form, `Reader` for several | One tree per form. Names and unescaped strings borrow the input. |
| Read a known Rust type | `T::from_edn_str` via `FromEdn` | Derives, common scalars and sequences read directly. The default reads a tree. |
| Read part of a form or skip data | `EdnStreamDeserializer` | One cursor over the input. Slices borrow the original text. |
| Reuse `Deserialize` | `umol_edn::serde::from_str` or `umol_edn::serde::EdnStreamDeserializer` | Builds a tree for each form before conversion. |

## Examples

### Inspect a Datalog query

The default reader preserves symbols such as `?id` and `...`. It reads
the query as data.

```rust
use umol_edn::{read_string, Edn};

let text = r#"[:find [?id ...] :where [?id :artist/first-name "Ada"]]"#;
let query = read_string(text).unwrap();
assert_eq!(query[1][0], Edn::symbol("?id"));
assert_eq!(query[3][1], Edn::keyword("artist/first-name"));
assert_eq!(query.to_string(), text);
```

### Read several forms

`Reader` needs no optional features. Use `read_all` to collect all the
trees at once.

```rust
use umol_edn::{Edn, Reader};

let mut forms = Reader::new(":start #_ :draft 5 ; end");
assert_eq!(forms.next(), Some(Ok(Edn::keyword("start"))));
assert_eq!(forms.next(), Some(Ok(Edn::Int(5))));
assert_eq!(forms.next(), None);
```

### Interpret a custom tag

A registered callback receives the payload and replaces the whole tagged
form. This example uses the default features.

```rust
use std::sync::Arc;
use umol_edn::{read_string_with, Edn, EdnMap, ParseConfig};

let mut config = ParseConfig::default();
config.tag_readers.insert("app/point", Arc::new(|payload| {
    Ok(Edn::Map(EdnMap::from_iter([(Edn::keyword("point"), payload)])))
}));

let value = read_string_with("#app/point [3 5]", &config).unwrap();
assert_eq!(value.to_string(), "{:point [3 5]}");
```

### Derive native conversions

Enable `macros`. Named fields use kebab-case keyword keys. The cursor
reads recognized fields directly and skips extra entries by default.

```rust
use umol_edn::{FromEdn, ToEdn};

#[derive(FromEdn, ToEdn)]
struct Artist {
    first_name: String,
    year: Option<u16>,
}

let artist = Artist::from_edn_str(r#"{:first-name "Ada"}"#).unwrap();
assert_eq!(artist.first_name, "Ada");
assert_eq!(artist.year, None);
assert_eq!(artist.to_edn().to_string(), r#"{:first-name "Ada"}"#);
```

### `edn!` macro

Enable the `macros` feature to construct an `Edn` value directly from Rust
tokens. The macro generates constructors at compile time.

```rust
use umol_edn::edn;

let val = edn!({:name "Alice" :age 30});
assert_eq!(val.get_keyword("name").unwrap().as_str(), Some("Alice"));

let query = edn!([:find [?id ...] :where [?id :artist/first-name "Ada"]]);
assert_eq!(query.to_string(), r#"[:find [?id ...] :where [?id :artist/first-name "Ada"]]"#);
```

`edn!("[1 2]")` constructs a string. For EDN text, use `read_string` with
any feature set. It preserves identifier spelling and token boundaries
that Rust can lose before expansion.

The macro reads `ns / name` as `ns/name`, `+ 1` as `+1` and `first -name` as
`first-name`. Use commas to separate forms, as in `edn!([+, 1 2])`.
Construction panics on duplicate keys or set members and reports the
one-based entry number. Discards check syntax only.
See the [Rust token conventions][macro].

### Serde deserialization

With the `serde` feature, `serde::from_str` parses one EDN value into a
tree and deserializes it into a Rust type. To derive `Deserialize`, enable
the `derive` feature on your own `serde` dependency.

```rust
use serde::Deserialize;
use umol_edn::serde::from_str;

#[derive(Deserialize)]
struct Person {
    name: String,
    age: u32,
}

let p: Person = from_str("{:name \"Alice\" :age 30}").unwrap();
assert_eq!(p.name, "Alice");
assert_eq!(p.age, 30);
```

### Serde serialization

With the `serde` feature, compact output writes directly to a string.
Pretty output builds a tree and keeps short collections on one line.

```rust
use umol_edn::serde::{to_string, to_string_pretty};

assert_eq!(to_string(&[1, 2, 3]).unwrap(), "[1 2 3]");
assert_eq!(to_string_pretty(&[1, 2, 3]).unwrap(), "[1 2 3]");
```

## Acknowledgments

Inspired by [edamame](https://github.com/borkdude/edamame) (Clojure),
[go-edn](https://github.com/go-edn/edn) (Go),
[toml-spanner](https://github.com/exrok/toml-spanner), and
[serde_json](https://github.com/serde-rs/json) (both Rust).

## License

MIT OR Apache-2.0

[spec]: https://github.com/dayhofflabs/umol/blob/0e30add06aca805c11c3c2b092fdd120c37e03d6/umol-edn/spec/edn-spec.md
[instants]: https://github.com/dayhofflabs/umol/blob/0e30add06aca805c11c3c2b092fdd120c37e03d6/umol-edn/spec/edn-spec.md#instants
[macro]: https://github.com/dayhofflabs/umol/blob/0e30add06aca805c11c3c2b092fdd120c37e03d6/umol-edn/spec/edn-spec.md#rust-literal-macro
