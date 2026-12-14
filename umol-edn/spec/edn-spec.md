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
length of the input. Errors returned by a custom tag reader pass through
unchanged. The callback supplies its own offset.

The native `EdnStreamDeserializer::read_value` consumes one EDN value after
leading whitespace, comments and discards. The returned `Edn` can borrow
from the input. The enclosing collections still count toward the depth
limit. A stream with no remaining value gives `UnexpectedEof`.

`read_subgrammar` consumes one value and expects a string. For any other
valid EDN value it returns `DeError::TypeMismatch` with the actual EDN kind.
`read_subgrammar_all` checks for trailing input after conversion succeeds.
Both `7` and `7 8` give a type mismatch. For an integer grammar, `"7" 8`
gives `TrailingContent` at byte 4.

When an embedded grammar rejects a decoded string, the native stream records
the opening quote's byte offset in the `DeError::Subgrammar` path. With three
spaces before `"oops"`, the path is `["@3"]`. A derived struct reader preserves
the original position across field boundaries, so a quantity reader rejecting
the string in `{:qty "oops"}` reports `["@6"]`. Conversion from an already
constructed `Edn` value has no source position. The default
`FromEdn::from_edn_stream` reads a tree for one value and delegates to
`from_edn`. A type can override the cursor method to read directly from
the enclosing input and retain locations for embedded grammars. An override
of `from_edn_str` alone applies only to whole inputs.

For valid input supported by the reader, native `FromEdn::from_edn_str`
implementations agree with `read_string` followed by `FromEdn::from_edn`
on the resulting value. A native reader can skip [ignored fields](#13-maps)
that a tree reader would have to interpret.

Success requires one complete form with no trailing input other than
separators, comments and discards. On invalid input a streaming reader may
stop at the first error it detects. For example, if `n` expects an integer,
either the type mismatch on `:n` or the invalid escape in `:text` can
explain rejection of `{:n [] :text "é\u0041"}`.

The umol-edn readers allow up to 128 simultaneously open forms. Each list,
vector, map, set, tag or discard counts once. Scalars add no depth. A tag or
discard stays open until its value is complete. For example, `#_ a #_ b c`
reaches depth one and `#_ #_ a b c` reaches depth two. Both yield `c`.

Opening a 129th form produces `RecursionLimit` at its first byte. For a set,
tag or discard this is the `#`. Skipped values count toward the same limit.
The enclosing map counts as one level while a derived struct reader reads
or skips each field. The limit places no restriction on constructing
`Edn` values directly.

## 1. Whitespace and commas

Whitespace consists of characters with the Unicode `White_Space` property,
plus comma (U+002C). This includes tab, newline, vertical tab, form feed,
carriage return, space, and Unicode spaces such as nonbreaking space (U+00A0)
and thin space (U+2009). Zero-width space (U+200B) and BOM (U+FEFF) are not
whitespace.

Whitespace separates tokens and is otherwise insignificant. Leading and trailing
whitespace around values is ignored.

A number, character literal or identifier ends at whitespace, a collection
delimiter (`(`, `)`, `[`, `]`, `{`, `}`), a comment (`;`), or end of input.
The reader also treats an opening double quote (`"`) and a character-literal
backslash (`\`) as delimiters. Neither `#` nor `:` ends a token.
For example, `[1 #_ 2]` yields `[1]`, while `[1#_ 2]` is invalid.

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

`#_` discards the next element. The [EDN discard rule](https://github.com/edn-format/edn#discard)
requires that element to be readable. In umol-edn, a **readable form** is
one syntactically complete EDN element. Readability depends only on the text.

- Tokens must follow the spelling and boundary rules, including numeric
  grammar, identifier syntax and escape sequences.
- Collection delimiters must match. A map must contain complete key-value
  pairs after discards.
- A tag must have a syntactically correct name and one readable payload.
  Each `#_` must have a readable operand. A discard contributes no element
  to its enclosing form. For example, `#_ #_ a b c` yields `c`.

Skipping checks readability throughout the form and observes the
[nesting limit](#0-encoding-and-reader-limits). It performs no semantic
validation. The reader skips numeric conversion, duplicate checks,
tag resolution and tag-specific payload checks. It never invokes a
custom reader inside a skipped form. A readable form can therefore
fail when interpreted as a value.

| Input | Result | Reason |
| --- | --- | --- |
| `#_ #{(1) [1]} 7` | `7` | Equal members matter only when constructing the set. |
| `#_ #inst 7 :ok` | `:ok` | The tag has a payload. Interpreting `#inst` would require a string. |
| `#_ 1N 7` | `7` in every build | Skipping the integer requires no `bignum` support. |
| `#_ 1e+ 7` | Error | The exponent has no digits. |
| `#_ {:a #_ 1} 7` | Error | The remaining key has no value. |

The same rule applies to `#_`, `read_skip_value`, `read_value_slice` and
entries skipped by a lenient native reader. `read_value_slice` returns
the source text of one readable form after leading separators, comments
and discards. Interpreting that slice applies the usual value rules.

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

At the start of a value, an ASCII digit or a sign immediately followed by an
ASCII digit starts a number. The entire token must match the numeric grammar
before the reader yields a value. For example, `123abc`, `1-2`, `1:foo` and
`1e+` each produce `InvalidNumber` at the start of the token, even inside a
collection or when reading one value at a time.

An integer matches `[+-]?(0|[1-9][0-9]*)` with an optional `N` suffix.
The same leading-zero rule applies to the integer part of every number.
`0`, `-0` and `0e1` are valid. `007`, `007N`, `007M` and `00.5M` are invalid.

Interpreting a number with an `N` or `M` suffix requires the `bignum`
feature. Without it, the reader returns `UnsupportedFeature`. An invalid
suffix such as the `N` in `3.14N` or `1e2N` produces `InvalidNumber` in
either build, even when [skipping](#3-discard).

The tree reader represents unsuffixed integers as `i64`. Overflow is an error
unless `bignum` is enabled, in which case it promotes the value to `Edn::BigInt`.
An `N` suffix always selects `Edn::BigInt` with that feature. The native stream's
`read_i64` accepts only unsuffixed integers in the `i64` range.

Compact, pretty and tree Serde writers use the `i64` range for ordinary
integers. For a `u64` above `i64::MAX` all three return `SerError::OutOfRange`
with target `i64`. With `bignum`, use `serde::EdnBigInt` explicitly for
larger integers. Native `ToEdn` for `usize` panics above `i64::MAX`.

## 6. Floating-point numbers

After the signed integer part, a number may have a fraction (`\.[0-9]+`),
an exponent (`[eE][+-]?[0-9]+`), or both in that order. Each requires at least
one ASCII digit. Leading zeros are permitted in the fraction and exponent.

When interpreted as a value, an unsuffixed number with a fraction or
exponent must parse to a finite `f64`.
`-0.0` and `-0E+2` both preserve the sign bit of negative zero.

With `bignum`, an `M` suffix selects an arbitrary-precision decimal for any
of these forms, including integers. For example, `3M`, `3.0M` and `3e0M` all
produce `Edn::BigDecimal` values. The payload type `EdnBigDecimal` wraps
`bigdecimal::BigDecimal`.

## 7. Strings

Double quotes delimit a string on both sides. Whitespace is optional next
to either quote. For example, `{:name"Ada"}` and `{:name "Ada"}` represent the
same map. Both `["a""b"]` and `[1"x"]` contain two values.

The reader accepts only the five escapes listed in the
[EDN string rules](https://github.com/edn-format/edn#strings).

| Escape | Character              |
| ------ | ---------------------- |
| `\\`   | backslash              |
| `\"`   | double quote           |
| `\n`   | newline (0x0A)         |
| `\r`   | carriage return (0x0D) |
| `\t`   | tab (0x09)             |

Write Unicode characters directly in strings. For example, `"é"` is valid
and `"\u00E9"` is invalid. The string `"\\u00E9"` contains a literal backslash
followed by `u00E9`. Outside a string, `\u00E9` denotes the character `é`
under section 8.

Literal whitespace and commas inside strings are preserved. Writers escape
only the five characters above. For example, a literal form feed is valid
string content, whereas `\f` is an invalid escape. An invalid escape reports
the byte offset of its backslash. If the reader reaches the end of input
while waiting for a closing quote or an escape code, it reports that byte
position.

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

A single character is one Unicode scalar, including a delimiter such as
`\]` or `\;`. The literal `\u` denotes the letter `u`. A Unicode escape
requires exactly four ASCII hexadecimal digits and must denote a scalar,
so `\uD800` is invalid.

All three forms require a token boundary as defined in section 1.
`\ab`, `\λb`, `\spaceb` and `\u0061b` are invalid. In `[\a b]` the space
separates the character from the symbol. In `[foo\a]`, `[1\a]`, `[:k\space]`
and `[\a\b]` the backslash introducing the second value ends the first.

A backslash followed directly by any whitespace character defined in section 1
is invalid, including `\ ` and `\,`. These values use the named forms above or
Unicode escapes: for example, `\u000C` (form feed), `\u002C` (comma), and
`\u2009` (thin space). `\formfeed` and `\backspace` are not accepted names.

Character formatting uses the named forms above where available, and `\uNNNN`
for other whitespace characters, comma, ASCII control characters, and DEL.

## 9. Keywords

A keyword starts with `:` followed immediately by a name or a qualified
name as defined in section 10. Examples include `:name`, `:café`, `:mol/Δ`
and `:nil`. The standalone slash exception is specific to symbols.
`:`, `::foo`, `:/`, `:/foo`, `:0` and `:-2` are invalid keywords.

The Serde reader accepts keywords and strings for `EdnKeyword`. The
caller is responsible for the spelling of a name supplied as a string.
A symbol, character or tagged keyword is a different EDN type and fails
this conversion. Native `FromEdn` requires a keyword.

**Native Rust enums.** For a unit variant named `DarkBlue`, the derived
`FromEdn` accepts `:dark-blue`, `"dark-blue"` and `{:dark-blue nil}`.
The map must contain exactly one entry with a keyword key and a `nil`
value. The derived `ToEdn` always writes `:dark-blue`. These rules apply
whether or not the enum also has data-carrying variants.

Both derives use the variant's kebab-case name unless
`#[edn(rename = "...")]` supplies the name verbatim. At compile time
they require valid, distinct keyword names within the enum. Renames omit
the leading `:`. For example, `app/é` is valid and `id/1` is invalid.

## 10. Symbols

A symbol is a single name, a namespace and name separated by one `/`,
or the standalone symbol `/`. Both components of a qualified symbol must
be nonempty. The following rules apply independently to each component.

- The first character must be a letter or one of `. * + ! - _ ? $ % & = < >`.
- Later characters may also be numbers, `:`, `#` or the combining marks
  described below.
- A number cannot immediately follow an initial `+`, `-` or `.`. This rules
  out `.5`, `+Ⅳ` and `ns/-2`. At the start of a value, `+2` and `-2` are numbers
  under section 5.
- The ASCII apostrophe (U+0027) is invalid anywhere in an identifier.
  For example, `x'` and `:name'` are errors. The character `\'` and the
  string `"don't"` remain valid.

The reader checks the complete token before returning a value. The unqualified
spellings `nil`, `true` and `false` denote the literals in section 4.

**Unicode interpretation.** The [EDN symbol rules](https://github.com/edn-format/edn#symbols)
leave the extent of “alphanumeric” open. The reader uses the Unicode
`General_Category` property. The workspace currently uses
[Unicode 18.0 data](https://www.unicode.org/Public/18.0.0/ucd/extracted/DerivedGeneralCategory.txt).
Letters comprise `Lu`, `Ll`, `Lt`, `Lm` and `Lo`. Numbers comprise `Nd`, `Nl` and
`No`, including the final characters in `x٢`, `xⅣ` and `x½`. Numeric literals
still use only ASCII digits.

As an extension, nonspacing marks (`Mn`) and spacing combining marks (`Mc`)
may follow the first character, as in `कि`. Enclosing marks (`Me`) are excluded.

## 11. Lists

Delimited by `(` `)`. Ordered sequence of zero or more values. `()` is an empty
list.

## 12. Vectors

Delimited by `[` `]`. Ordered sequence of zero or more values. `[]` is an empty
vector.

Native arrays and tuples accept a list or vector of exactly the declared
length. Native tuples support one through eight elements and write a vector.

Serde tuples, tuple structs and fixed-length arrays also require an exact
length. For example, a pair accepts `[1 2]` and rejects `[1]` and `[1 2 3]`.
Lists and sets are accepted too. A set gives no positional guarantee, so
`#{1 2}` can yield either `(1, 2)` or `(2, 1)`.

## 13. Maps

Delimited by `{` `}`. Sequence of key-value pairs. Keys and values are arbitrary
EDN values. `{}` is an empty map.

An odd number of elements (key without value) is an error.

[EDN maps](https://github.com/edn-format/edn#maps) have unique keys under
the [equality rules](#16-equality). The reader checks uniqueness when
constructing a map. With `DuplicateKeyPolicy::Error` (the default), the
reader reports `DuplicateKey` at the first byte of the repeated key. With
`DuplicateKeyPolicy::LastWins`, the reader keeps the first key and the
last value. For example, `{(1) :a [1] :b}` becomes `{(1) :b}`.

Map iteration order is unspecified. Display sorts entries by key.

**Key conversion.** Callers who need every entry must choose conversions
that keep the keys distinct. Native `FromEdn` and `ToEdn` insert converted
keys directly. Collisions can silently lose an entry, with no guarantee
which value survives. For example, `{:a 2 "a" 3}` has distinct EDN keys.
A derived unit enum `K { A }` reads both as `K::A`, leaving one entry in
`BTreeMap<K, i64>`. The duplicate key policy applies before conversion.

On output, `None::<Option<u8>>` and `Some(None)` both encode as `nil`.
Compact Serde output can then contain `{nil 1 nil 2}`, which the default
reader rejects. Serde tree and pretty output can silently replace an entry.

**Native Rust structs.** The derived `FromEdn` matches fields by keyword,
including names given by `#[edn(rename = "...")]`. It ignores other entries
by default. For a required field `n`, `{:n 3 "n" 8}` supplies `3` and
`{"n" 8}` leaves the field missing. Named enum variants use the same rules.
The native text reader rejects repeated recognized keys, including optional
and defaulted fields. It checks ignored entries only for
[readability](#3-discard). For example, a record with only `n` reads
`{:n 3 :x #{1 1}}` as `n = 3`. Reading the entire map as an `Edn`
would fail on the duplicate set member.

Within a struct or named variant, `FromEdn` and `ToEdn` require valid,
distinct [keyword names](#9-keywords) at compile time, after applying
renames or the default kebab-case conversion. A field with `#[edn(skip)]`
claims no key. Optional fields and fields with `skip_if` still require
valid, distinct keys.

On structs, `#[edn(deny_unknown_fields)]` rejects every unrecognized key,
including non-keywords and keys matching only skipped fields. Both readers
can report any unrecognized key through `UnknownField`. It gives the
keyword name without `:`. For other keys the cursor uses the source
spelling and the tree uses EDN display. If display fails, for example
on a key containing a nonfinite float, `EdnMapHelper::finalize` reports
`<unprintable>` as the key in `UnknownField`.

**Native Rust enums.** For a variant carrying data, the derives read and
write a single-entry map keyed by the variant keyword. A newtype carries
its value directly, as in `{:count 3}`. A tuple carries a vector of the
declared length, as in `{:point [3 5]}`. A named variant carries a field
map, as in `{:size {:width 3 :height 5}}`. Unit variants also accept a map
on input as described in [section 9](#9-keywords).

A skipped field uses `Default::default()` on input and has no key or tuple
position. For example, skipping the middle field of a three-field tuple
variant leaves a two-element vector. Skipping the only field of a newtype
variant gives the unit representation. A transparent wrapper with its sole
field skipped writes `nil` and ignores the input form. On an enum,
`#[edn(default)]` supplies defaults for missing fields of named variants.

**Serde structs.** The deserializer passes keyword and symbol names and
string contents to Serde as field names. It uses the `Display` representation
for other keys. For example, the integer key in `{12 9}` matches a field
with `#[serde(rename = "12")]`. Serde ignores unknown fields by default
and rejects them with `#[serde(deny_unknown_fields)]`. In either case, if
display fails, the deserializer returns
`DeError::Unsupported("unprintable map key")` before field selection.

### Serde enum mapping

For serde's default enum representation, the writer emits a keyword for
a unit variant and a single-entry map for a variant carrying data. The
map key is the variant keyword. Compact text, pretty text and `to_value`
use the same representation.

| Variant | Output | Payload |
| --- | --- | --- |
| Unit | `:Empty` | None |
| Newtype | `{:Circle 5}` | The inner value |
| Tuple | `{:Rect [3 5]}` | A vector of the declared length |
| Struct | `{:Named {:width 3 :height 5}}` | A field map using the serde struct rules above |

The writer uses serde's names verbatim. For example, a newtype variant
with `#[serde(rename = "geom/Disc")]` and value 5 produces `{:geom/Disc 5}`.
For both fields and variants, use valid, distinct
[keyword names](#9-keywords) without the leading `:`.
The serde writer does not check these names. A newtype variant renamed
`"bad key"` with payload `5` produces `{:bad key 5}`. This map is
[unreadable](#3-discard) because its last key has no value.

The reader also accepts a symbol, string or single-entry map with a
`nil` value for a unit variant. It accepts tagged variants subject to
the [tag rules](#15-tagged-literals). Reading `#Circle 5` requires
`allow_unqualified_user_tags = true`. A tagged unit variant requires a
`nil` payload. A tuple variant requires the declared length in either
representation. A single-entry map requires a vector. A tagged tuple can
also carry a list or set, with the positional rules in section 12.

## 14. Sets

Introduced by `#{`, closed by `}`. Unordered collection of unique values. `#{}`
is an empty set.

When constructing a set, the reader reports `DuplicateSetMember` at the
first byte of the repeated member, even with `DuplicateKeyPolicy::LastWins`.
Under the [EDN equality rules](https://github.com/edn-format/edn#equality),
`#{(1) [1]}` has a duplicate at byte 6. The values in `#{1 1.0}` have
distinct numeric types.

Discarded forms never enter a collection, so `#{1 #_1 2}` yields `#{1 2}`.
The [readability rule](#3-discard) allows `#_ #{1 1} 2` to yield `2`.
In `#{1 #_ 2 1}` both copies of `1` remain, so the reader reports a duplicate.

Set iteration order is unspecified. Display sorts members. Inserting an
equal value directly into an `EdnSet` returns `false` and leaves the set unchanged.

Callers must preserve distinct members under EDN equality for lossless
output. For example, a `serde::EdnSet` containing `None::<Option<u8>>` and
`Some(None)` can yield `#{nil nil}` in compact text, which the reader
rejects. Tree and pretty output merge the members. Native `ToEdn` also
merges members that become equal during conversion.

## 15. Tagged literals

A tagged literal consists of `#` followed immediately by a tag name, then a
value. The first character after `#` must be a letter as defined in section 10.
The remaining spelling follows the symbol rules, including the component
rules after `/`. For example, `#例/type 1` and `#ex/+α 2` are valid. `#+ns/t 2`
and `#/ 1` are invalid. The dispatches `#{` and `#_` introduce sets and
discards respectively.

The remaining rules in this section apply when interpreting a tagged value.
[Skipping](#3-discard) checks the tag spelling and the readability of its
payload.

EDN reserves unqualified tags for built-ins. User tags require a namespace,
as in `#myapp/Person {...}`, even when a reader is registered for the name.
The extension `ParseConfig::allow_unqualified_user_tags = true` also admits unqualified
user tags such as `#Person`. Both modes enforce the same tag syntax and
built-in payload rules.

### Built-in validation and custom readers

Reading `#inst` requires the `jiff` feature. Reading `#uuid` requires the
`uuid` feature. If the feature is disabled, the reader returns
`UnsupportedFeature` at the first byte of the tag name after `#`, before
reading the payload. The same rule applies with a registered reader or
with `allow_unqualified_user_tags` enabled. [Skipping](#3-discard) either
tag requires no feature.

With the feature enabled, the payload must be a string literal. The reader
validates the decoded string. `InvalidInst` and `InvalidUuid` point to the
first byte of the payload after separators and discards, including the
opening quote for an invalid string value. A missing payload at end of
input produces `UnexpectedEof`.

`TagReaders::default` and `TagReaders::empty` both start empty.
`TagReaders::get` returns only explicitly registered readers. Built-in
validation runs before dispatch, independently of the registry. A custom
reader receives the original parsed payload and its result replaces the
whole tagged form. For example, a reader for `inst` receives an `Edn::Str`
with the original timestamp spelling. Without a custom reader, the result
is `Edn::Tagged` with the original tag and payload.

### Instants

With `jiff`, the `#inst` payload must follow the
[RFC 3339 grammar](https://www.rfc-editor.org/rfc/rfc3339#section-5.6).
The date and time are separated by `T` or `t`. Seconds are required. A
fraction starts with a period. The offset is `Z`, `z` or a signed `HH:MM`
with hours through 23. Time zone annotations are invalid.

The instant must fit in a [Jiff timestamp](https://docs.rs/jiff/1.1.1/jiff/struct.Timestamp.html#associatedconstant.MAX).
This excludes some late dates in year `9999`. Jiff accepts at most nine
fractional digits, including trailing zeros, and interprets second `60` as
`59`. The EDN value preserves the original spelling, including the offset,
fractional digits and any leap second. For example, reading and printing
`#inst "2016-12-31T23:59:60.250Z"` retains that text.

The `jiff` feature leaves Jiff's serde integration disabled.
To obtain a native value, parse the string payload as `jiff::Timestamp`.
Conversely, `umol_edn::inst_to_edn` writes a timestamp in UTC with a `Z`
suffix. It returns `None` if the UTC year falls outside `0000` through `9999`.
For example, the timestamp of the leap second above converts to
`#inst "2016-12-31T23:59:59.25Z"`.

### UUIDs

With `uuid`, the `#uuid` payload must use the
[canonical UUID representation](https://www.rfc-editor.org/rfc/rfc9562#section-4).
The five groups contain 8, 4, 4, 4 and 12 hexadecimal digits separated by
hyphens. Uppercase, lowercase and mixed case are accepted and preserved.
For example, `#uuid "f81D4FAe-7dEc-11d0-a765-00a0C91E6bF6"` is valid.
Forms without hyphens, with braces or with a `urn:uuid:` prefix are invalid.

To obtain a native value, parse the string payload as `uuid::Uuid`.
Conversely, `umol_edn::uuid_to_edn` writes a UUID in lowercase with hyphens.

### Serde tagged literals

Use `EdnTagged<T>` to retain the tag name alongside a typed payload or
`DynEdn` to retain the whole EDN value. For example, `#geom/shape {:Circle 5}`
combines an explicit tag with a [serde enum](#serde-enum-mapping).

## 16. Equality

Per the EDN spec, equality is defined per type:

- `nil`, booleans, strings and characters are equal for the same type and
  representation.
- Symbols and keywords each compare the exact Unicode scalar sequence of
  the full name, including the namespace. Tag lookup uses the same rule.
  The text reader applies no Unicode normalization. For example, `:café`
  ending in U+00E9 and `:café` ending in U+0065 U+0301 remain distinct
  as map keys and set members.
- Integers and floats: equal only when same magnitude, type, and precision.
  `Int(1)` is never equal to `Float(1.0)`.
- With `bignum`, decimals compare by numeric value regardless of scale.
  `1M`, `1.00M` and `100e-2M` denote the same map key or set member.
- **Sequences:** Lists and vectors are equal to other sequences with the same
  elements in the same order, regardless of container type. `(1 2 3)` equals
  `[1 2 3]`. Both use `EdnSeq` internally and share the same `Hash`
  discriminant.
- Sets: equal when they contain the same elements.
- Maps: equal when they have the same key-value entries.
- Tagged elements require identical tag names. User tags compare their
  payloads as EDN values.

**Built-in tags.** With the corresponding feature enabled, the crate applies
the [EDN equality rules](https://github.com/edn-format/edn#equality) to the
values described in section 15.

- With `jiff`, `#inst` compares by timestamp. For example,
  `#inst "2026-02-01T00:00:00Z"` equals `#inst "2026-02-01T01:00:00+01:00"`.
- With `uuid`, `#uuid` compares by UUID. The case of hexadecimal digits
  makes no difference.

Hashing, ordering, map keys and set membership follow the same rules.
Printing preserves the stored string.

**Rust construction.** `Edn::Tagged` and [`edn!`](#rust-literal-macro) can
construct built-in tags without validating their payloads. Construction
and writing require neither `jiff` nor `uuid`. Without the corresponding
feature, payloads compare structurally, so two strings must match exactly.
Enabling a feature can therefore make two directly constructed map keys or
set members equal. With the feature enabled, valid values sort before
malformed values of the same tag. Malformed payloads compare structurally
with each other.

## 17. Ambiguity resolutions

Summary of decisions on underspecified areas of the EDN spec:

| Topic                                 | Decision                                      | Section |
| ------------------------------------- | --------------------------------------------- | ------- |
| Integer overflow                      | Error without `bignum`; promote with `bignum` | 5       |
| Duplicate keys or members in a value  | Reject by default. Only maps allow `LastWins` | 13, 14  |
| Readability of skipped forms          | Check syntax only, subject to the depth limit | 3       |
| `#_` nesting (`#_ #_ a b`)            | Each `#_` discards next form                  | 3       |
| Whitespace definition                 | Unicode `White_Space` plus comma              | 1, 8    |
| Comment termination                   | CR, LF, CRLF or end of input                 | 2       |
| `#_` + tagged literal                 | Discards entire tagged form                   | 3       |
| Leading zeros (`007`)                 | Rejected                                      | 5       |
| `-0` / `-0.0`                         | Valid                                         | 5, 6    |
| Unicode identifiers                   | Letters, numbers and selected combining marks  | 10      |
| Identifier normalization              | Preserve the exact spelling                   | 16      |
| Struct field names                    | Keywords for native derives. See serde rules  | 13      |
| Built-in tags without their feature   | Reject on read. Compare constructed payloads structurally. | 15, 16 |

## Rust literal macro

With the `macros` feature, `edn!` constructs one value from Rust tokens.
The macro consumes all tokens and requires exactly one surviving form.
For example, `edn!(1 #_ 2)` produces `Int(1)`. Both `edn!(1 2)` and
`edn!(1 #_)` fail to compile.

Rust keeps the spacing between punctuation tokens in `...` and `>=`, so
each is one symbol. The separated forms `. . .` and `> =` produce three
and two symbols respectively. Other boundaries disappear before expansion.
Commas separate forms explicitly.

| Rust tokens | Macro reading | Separate forms |
| --- | --- | --- |
| `ns / name` | `ns/name` | `ns, /, name` |
| `+ 1` or `- 1` | Signed integer | `+, 1` or `-, 1` |
| `first -name` | `first-name` | `first, -name` |
| `? id` | `?id` | `?, id` |

Rust normalizes identifiers to NFC. Construction panics on duplicate
map keys and set members, including `{:Å 1 :Å 2}` and `#{(1) [1]}`.
Each insertion uses the equality rules of section 16 for the enabled
features. A panic identifies the one-based entry number. Discarded
forms must have complete macro syntax and are never constructed.

Ordinary and raw Rust string literals become EDN strings. String contents
and tag names borrow static data. Numbers are limited to `i64` and finite
`f64`. Tags are constructed directly without invoking readers or validating
payloads. Use `read_string` for EDN text, including character literals,
`N` and `M` suffixes with `bignum`, and names whose exact spelling or
punctuation matters.

## Round-tripping

Semantic round-trip is guaranteed: parse → display → parse produces an equal
`Edn` value. Lossless round-trip (preserving whitespace, comments, formatting)
is not a goal; that requires a CST representation.
