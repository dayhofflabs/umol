# umol-edn Specification

This document clarifies the
[EDN specification](https://github.com/edn-format/edn) for the purposes of the
umol-edn implementation, resolving points where the original specification is
ambiguous.

## 0. Encoding and reader limits

EDN input is UTF-8. In Rust this is enforced by the `&str` type — all public
parsing entry points accept `&str`, which is guaranteed valid UTF-8 by the
language. There is no encoding detection or BOM handling.

Parse offsets count UTF-8 bytes from zero in the original input, including
preceding forms and separators. An unexpected end of input is at the byte
length of the input.

When an embedded grammar rejects a decoded string, the native stream records
the opening quote's byte offset in the `DeError::Subgrammar` path. For example,
with three spaces before `"oops"`, the path is `["@3"]`. Conversion from an
already constructed `Edn` value has no source position.

The umol-edn readers allow up to 128 simultaneously open forms. Each list,
vector, map, set, tag or discard counts once. Scalars add no depth. A tag or
discard stays open until its value is complete. For example, `#_ a #_ b c`
reaches depth one and `#_ #_ a b c` reaches depth two. Both yield `c`.

Opening a 129th form produces `RecursionLimit` at its first byte. For a set,
tag or discard this is the `#`. The limit applies when reading input,
including skipped values. It places no restriction on constructing `Edn`
values directly.

## 1. Whitespace and commas

Whitespace consists of characters with the Unicode `White_Space` property,
plus comma (U+002C). This includes tab, newline, vertical tab, form feed,
carriage return, space, and Unicode spaces such as nonbreaking space (U+00A0)
and thin space (U+2009). Zero-width space (U+200B) and BOM (U+FEFF) are not
whitespace.

Whitespace separates tokens and is otherwise insignificant. Leading and trailing
whitespace around values is ignored.

**Ambiguity resolution:** The informal EDN specification does not enumerate
whitespace. The narrow ASCII set in the
[proposed grammar](https://github.com/edn-format/edn/issues/56) excluded form feed;
umol-edn instead uses Unicode `White_Space` plus comma consistently for token
separation and the prohibition on literal whitespace after a character-literal
backslash. Rust's `char::is_whitespace` supplies the Unicode property.

## 2. Comments

Line comments begin with `;` and end at CR, LF, CRLF or end of input.
CRLF counts as one line ending. Comments are equivalent to whitespace.
NEL (U+0085), LINE SEPARATOR (U+2028) and PARAGRAPH SEPARATOR (U+2029)
separate tokens outside comments and remain part of the text inside a comment.

## 3. Discard

`#_` followed by a value discards that value. The discarded value must be
syntactically valid. `#_ #_ a b` discards both `a` and `b`. `#_` applied to a
tagged literal discards the entire tagged form (e.g., `#_ #inst "2024"` discards
the whole `#inst` form).

Whitespace, comments and complete discards yield no values. When they exhaust
the input, `read_all` and the iterators finish normally. The single-value
reader requires one value and rejects any additional value. A dangling `#_`
is an error even after a complete value. Both `Reader` and the serde iterator
report a parse error once and then stop.

## 4. Nil, booleans

- `nil` — the nil value
- `true`, `false` — boolean values

These are case-sensitive. `Nil`, `TRUE`, etc. are symbols, not literals.

## 5. Integers

Grammar: `[+-]? digit+`

Parsed as signed 64-bit integer (`i64`). Overflow is an error without the
`bignum` feature; with `bignum`, overflow silently promotes to
`Edn::BigInt(num_bigint::BigInt)`.

The `N` suffix (`42N`) requests arbitrary-precision. Without the `bignum`
feature this is an error. With `bignum`, parsed as `Edn::BigInt`. The `N`
suffix is only valid on integers; `3.14N` is rejected.

No integer other than 0 may begin with 0. Leading zeros (`007`) are rejected.

## 6. Floating-point numbers

Grammar: `[+-]? digit+ ('.' digit+)? ([eE] [+-]? digit+)?`

A number containing `.` or `e`/`E` is a float. Parsed as `f64`.

The `M` suffix (`3.14M`) requests arbitrary-precision decimal. Without the
`bignum` feature this is an error. With `bignum`, parsed as
`Edn::BigDecimal(EdnBigDecimal)`, a newtype over `bigdecimal::BigDecimal`
that adds `Eq`. The `M` suffix is valid on both floats and integers (`42M`
produces a `BigDecimal` with integer value).

`-0.0` is valid and distinct from `0.0` at the bit level.

## 7. Strings

Delimited by `"`. Supports escape sequences:

| Escape   | Character                         |
| -------- | --------------------------------- |
| `\\`     | backslash                         |
| `\"`     | double quote                      |
| `\n`     | newline (0x0A)                    |
| `\r`     | carriage return (0x0D)            |
| `\t`     | tab (0x09)                        |
| `\uNNNN` | unicode code point (4 hex digits) |

Unterminated strings are an error. Unknown escape sequences are an error.
Literal whitespace and commas inside strings are preserved as content.

**Ambiguity resolution:** The EDN spec lists "standard C/Java escape characters
`\t, \r, \n, \\ and \"`" — exactly five. `\uNNNN` is not explicitly listed but
is universally expected. umol-edn accepts `\uNNNN` because rejecting it would
break real-world EDN files.

## 8. Characters

Preceded by `\`. Forms:

| Form              | Example                |
| ----------------- | ---------------------- |
| Single character  | `\a`, `\Z`, `\!`       |
| Named: `\newline` | newline (0x0A)         |
| Named: `\return`  | carriage return (0x0D) |
| Named: `\space`   | space (0x20)           |
| Named: `\tab`     | tab (0x09)             |
| Unicode: `\uNNNN` | 4 hex digits           |

A character literal must be followed by a non-symbol character, whitespace, or
end of input. `\abc` is an error (multi-character sequence that isn't a named
character).

A backslash followed directly by any whitespace character defined in section 1
is invalid, including `\ ` and `\,`. These values use the named forms above or
Unicode escapes: for example, `\u000C` (form feed), `\u002C` (comma), and
`\u2009` (thin space). `\formfeed` and `\backspace` are not accepted names.

Character formatting uses the named forms above where available, and `\uNNNN`
for other whitespace characters, comma, ASCII control characters, and DEL.

## 9. Keywords

Grammar: `:` followed by a symbol name.

The name follows symbol rules: must start with a letter or permitted
punctuation. Digit-starting keywords (`:0`, `:1`) are not valid.

Keywords may be namespace-qualified: `:ns/name`. The `/` separates the namespace
from the name. A bare `:` with no following name is an error.

## 10. Symbols

Grammar: starts with a letter or one of `. * ! _ ? $ % & = < > /`, followed by
any of those characters plus digits, `+`, `-`, `#`, `:`, `'`.

If `-`, `+` or `.` are the first character, the second character (if any) must
be non-numeric.

Reserved symbols: `nil`, `true`, `false` are parsed as their respective
literals, not as symbols.

`/` alone is a valid symbol (the division symbol in Clojure).

Symbols may be namespace-qualified: `ns/name`. `/` can be used once only in the
middle of a symbol. Neither the prefix nor the name part can be empty when `/`
is present. The name after `/` must follow first-character restrictions for
symbols.

## 11. Lists

Delimited by `(` `)`. Ordered sequence of zero or more values. `()` is an empty
list.

## 12. Vectors

Delimited by `[` `]`. Ordered sequence of zero or more values. `[]` is an empty
vector.

## 13. Maps

Delimited by `{` `}`. Sequence of key-value pairs. Keys and values are arbitrary
EDN values. `{}` is an empty map.

An odd number of elements (key without value) is an error.

**Duplicate key handling:** Configurable via `DuplicateKeyPolicy`:

- `Error` (default) — duplicate keys are rejected
- `LastWins` — last value for a given key is kept

**Ambiguity resolution:** The EDN spec is silent on duplicate keys. Clojure's
reader allows them (last wins). umol-edn defaults to error because silent
overwrites mask data bugs.

**Ordering:** Maps use hash-based storage (`FxHashMap`). Iteration order is not
guaranteed. Display output sorts keys for deterministic formatting.

**Non-string keys in struct deserialization:** EDN maps allow arbitrary keys, but
Rust structs have string field names. When deserializing a map into a struct,
non-string keys (integers, booleans, vectors, etc.) are stringified via their
Display representation and passed to serde as field names. Serde then applies its
standard unknown-field handling: ignored by default, rejected with
`#[serde(deny_unknown_fields)]`.

## 14. Sets

Introduced by `#{`, closed by `}`. Unordered collection of unique values. `#{}`
is an empty set.

Duplicate elements in a set are not currently detected at parse time. Sets use
hash-based storage (`FxHashSet`). Iteration order is not guaranteed. Display
output sorts elements for deterministic formatting.

## 15. Tagged literals

Grammar: `#` followed by a symbol (the tag), then a value.

The tag symbol must follow symbol rules. Unqualified tags are reserved for
built-in use; user-defined tags must be namespace-qualified
(`#myapp/Person {...}`). Unqualified tags that are neither built-in nor
registered in `TagReaders` are rejected.

Built-in tags:

| Tag     | Feature  | Rust type               |
| ------- | -------- | ----------------------- |
| `#inst` | `chrono` | `chrono::DateTime<Utc>` |
| `#uuid` | `uuid`   | `uuid::Uuid`            |

With the corresponding feature, the tag reader validates the payload at parse
time (e.g. rejects `#inst "not-a-date"`) and returns
`Tagged(tag_string, Box<Edn>)`. Conversion to the native Rust type happens
during serde deserialization. Without the feature, built-in tags still parse as
`Tagged(tag_string, Box<Edn>)` but without validation.

**Serde enum mapping:** Rust enums serialize/deserialize using tagged literals
for data-carrying variants (`#Circle 3.14`, `#Rect [1.0 2.0]`,
`#Named {:width 5.0 :height 10.0}`). Unit variants use keyword syntax
(`:red`). A tagged literal `#Tag value` deserialized as a unit variant requires
the payload to be `nil`; non-nil payloads are rejected.

## 16. Equality

Per the EDN spec, equality is defined per type:

- `nil`, booleans, strings, characters, symbols: equal when same type and same
  representation.
- Integers and floats: equal only when same magnitude, type, and precision.
  `Int(1)` is never equal to `Float(1.0)`.
- **Sequences:** Lists and vectors are equal to other sequences with the same
  elements in the same order, regardless of container type. `(1 2 3)` equals
  `[1 2 3]`. Both use `EdnSeq` internally and share the same `Hash`
  discriminant.
- Sets: equal when they contain the same elements.
- Maps: equal when they have the same key-value entries.
- Tagged elements: equal when the tag and inner value are equal.

**`#inst` equality:** The EDN spec requires `#inst` elements to be equal when
they designate the same timestamp per RFC-3339 (e.g., `Z` and `+00:00` are
equivalent). umol-edn compares the string representation of the inner value, not
the parsed timestamp. This means `#inst "2024-01-01T00:00:00Z"` is not equal to
`#inst "2024-01-01T00:00:00+00:00"`. This is a known minor deviation; semantic
comparison would require the `chrono` feature to influence equality, which would
make `PartialEq` behavior depend on a feature flag.

## 17. Ambiguity resolutions

Summary of decisions on underspecified areas of the EDN spec:

| Topic                                 | Decision                                      | Section |
| ------------------------------------- | --------------------------------------------- | ------- |
| Integer overflow                      | Error without `bignum`; promote with `bignum` | 5       |
| String escapes beyond the listed five | `\uNNNN` accepted                             | 7       |
| Duplicate map keys                    | Configurable; error by default                | 13      |
| `#_` nesting (`#_ #_ a b`)            | Each `#_` discards next form                  | 3       |
| Whitespace definition                 | Unicode `White_Space` plus comma              | 1, 8    |
| Comment termination                   | CR, LF, CRLF or end of input                 | 2       |
| `#_` + tagged literal                 | Discards entire tagged form                   | 3       |
| Leading zeros (`007`)                 | Rejected                                      | 5       |
| `-0` / `-0.0`                         | Valid                                         | 5, 6    |
| `/` as symbol                         | Valid                                         | 10      |
| Non-string map keys in structs        | Stringified; serde handles as unknown fields  | 13      |
| `#inst` equality                      | String comparison, not semantic timestamp      | 16      |

## Round-tripping

Semantic round-trip is guaranteed: parse → display → parse produces an equal
`Edn` value. Lossless round-trip (preserving whitespace, comments, formatting)
is not a goal; that requires a CST representation.
