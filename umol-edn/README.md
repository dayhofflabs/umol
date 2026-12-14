# umol-edn

Rust parser, formatter, and serde integration for
[EDN (Extensible Data Notation)](https://github.com/edn-format/edn).

Inspired by [edamame](https://github.com/borkdude/edamame) (Clojure),
[go-edn](https://github.com/go-edn/edn) (Go),
[toml-spanner](https://github.com/exrok/toml-spanner), and
[serde_json](https://github.com/serde-rs/json) (both Rust).

Implements the [EDN spec](https://github.com/edn-format/edn) strictly. See
[`spec/edn-spec.md`](spec/edn-spec.md) for the full specification including
ambiguity resolutions.

## Usage

### `edn!` macro

Enable the `macros` feature to construct an `Edn` value directly from Rust
tokens. The macro generates constructors at compile time.

```rust
use umol_edn::edn;

let val = edn!({:name "Alice" :age 30});
assert_eq!(val.get_keyword("name").unwrap().as_str(), Some("Alice"));

let query = edn!([:find [?id ...] :where [?id :artist/first-name "Ada"]]);
```

`edn!("[1 2]")` constructs a string. For EDN text, use `read_string` with
any feature set. It preserves identifier spelling and token boundaries
that Rust can lose before expansion.

The macro reads `ns / name` as `ns/name`, `+ 1` as `+1` and `first -name` as
`first-name`. Use commas to separate forms, as in `edn!([+, 1 2])`.
Construction panics on duplicate keys or set members and reports the
one-based entry number. Discards check syntax only.
See the [Rust token conventions](spec/edn-spec.md#rust-literal-macro).

### Value-based parsing

Parse EDN into an `Edn` value tree, then inspect or traverse it:

```rust
use umol_edn::{read_string, Edn};

let val = read_string("{:name \"Alice\" :age 30}").unwrap();
assert_eq!(val.get_keyword("name").unwrap().as_str(), Some("Alice"));
```

### Streaming serde deserialization

Deserialize EDN directly into Rust types without an intermediate value tree.
Requires the `serde` feature.

```rust
use serde::Deserialize;
use umol_edn::from_str;

#[derive(Deserialize)]
struct Person {
    name: String,
    age: u32,
}

let p: Person = from_str("{:name \"Alice\" :age 30}").unwrap();
```

### Serialization

```rust
use umol_edn::{to_string, to_string_pretty};

let edn = to_string(&vec![1, 2, 3]).unwrap();       // "[1 2 3]"
let edn = to_string_pretty(&vec![1, 2, 3]).unwrap(); // formatted with newlines
```

## Features

| Feature  | Description                                               |
| -------- | --------------------------------------------------------- |
| `serde`  | Serde `Serialize`/`Deserialize` support, streaming parser |
| `jiff`   | Read `#inst`, compare by timestamp and convert `jiff::Timestamp` to EDN |
| `uuid`   | Read `#uuid`, compare by UUID and convert `uuid::Uuid` to EDN |
| `macros` | Proc-macro `edn!` with bare EDN syntax                    |
| `bignum` | `N`/`M` suffix for BigInt/BigDecimal                      |

Reading `#inst` requires `jiff` and reading `#uuid` requires `uuid`.
Without the corresponding feature, the reader returns
`ParseError::UnsupportedFeature` before reading the payload or calling a
custom reader. You can still skip or slice the form, construct it with
`Edn::Tagged` or `edn!`, and write it. Directly constructed payloads
compare structurally when the feature is disabled.

## License

MIT OR Apache-2.0
