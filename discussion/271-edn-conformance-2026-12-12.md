# 271 — EDN conformance and interoperability

Status: Completed
Date: 2026-12-12
Relates: [066](066-edn-spec-conformance-2026-04-01.md),
[068](068-umol-edn-code-review-2026-04-02.md),
[164](164-dsl-edn-worklist-2026-07-27.md),
[273](273-molecular-dsl-parsing-2026-12-13.md),
[274](274-edn-adversarial-review-2026-12-13.md),
[umol-edn specification](../umol-edn/spec/edn-spec.md)

## Scope

Follow the [upstream EDN specification](https://github.com/edn-format/edn) as closely as
possible. Clarify only what it leaves undefined. Reconcile the crate specification with
the readers, writers, value semantics and tests. Check the literal and derive macros where
they produce different values or accept different input. Use Datalog data as evidence of
interoperability. Query evaluation and changes to the molecular DSL are outside this review.
[273](273-molecular-dsl-parsing-2026-12-13.md) owns the remaining molecular DSL
work. Completed consumer checks below record the evidence available at each stage.

[edn-format.dev](https://edn-format.dev/) identifies itself as part of the `edn.c` project
and links to the upstream README. The [upstream history](https://github.com/edn-format/edn/commits/master/)
shows no corresponding specification revision since January 2014. The README still describes
an informal specification. Treat the site's [grammar diagrams](https://edn-format.dev/grammar/edn_ebnf.svg)
as a separate interpretation wherever the prose leaves a gap. The earlier
[grammar proposal](https://github.com/edn-format/edn/issues/56) is also separate.

The initial observations refer to `0408bd76a`. The `umol-edn` tests passed with default
features, `serde` alone and all features. Clippy passed for both EDN crates with all features
and targets. The additional examples and allocation measurements came from temporary probes.
The [Datalog examples](#datalog-examples) and [separator cases](../umol-edn/tests/whitespace.rs)
now have permanent tests. The review sampled consumers and feature combinations.
The [efficiency review](#efficiency-review) compares the implementation at
`ecc3d1fb3` with alternatives and the [original measurements](#initial-cost-estimates).
The completed stages in the [implementation plan](#implementation-plan)
describe the code at each stage. [S6a](#s6a-simplifications) implemented the
revised Decisions 16, 19 and 21–23, [Decision 25](#native-reading-from-a-shared-cursor),
[Decision 26](#skipping-readable-forms), [Decision 27](#native-map-key-conversion),
[Decision 28](#serde-collection-output), [Decision 29](#serde-integer-output),
[Decision 30](#rust-numeric-conversions), [Decision 31](#serde-positional-values),
[Decision 32](#compact-serializer-output), [Decision 34](#native-tuples),
[Decision 35](#borrowed-keyword-names), [Decision 36](#tag-namespace-option),
[Serde keyword input](#serde-keyword-input), [native derive attributes](#native-derive-attributes),
[tag reader errors](#tag-reader-errors) and the removal of unnecessary ordering work.
The [generic derive trial](#generic-derives) reached its agreed limit.
Generic types still need manual implementations.
[S6b](#s6b-verification) records the final acceptance checks and
[release comparison](#release-comparison).

## Whitespace, comments and discard

**Decision 1. Token separators.** Retain Unicode `White_Space` plus comma, as adopted in
`8d173099a`. Upstream explicitly includes comma and leaves the rest of the repertoire
open. The Unicode property supplies a defined set across readers. The same characters
are prohibited immediately after a character-literal backslash. A string preserves
literal whitespace and commas.

**Decision 2. Comment termination.** A line comment ends at CR, LF, CRLF or end of input.
Treat CRLF as one line ending. NEL (U+0085), LINE SEPARATOR (U+2028) and PARAGRAPH
SEPARATOR (U+2029) separate tokens outside comments but leave a comment in effect.
Interpreting them as line endings could expose data another reader treats as commented out.
For example, `1 ;c` followed by CR and `2` yields two values. With NEL it yields only `1`.

### Other readers

These are source observations for interoperability. A reader's choice supplies useful
test cases where the specification is silent. It does not establish an EDN requirement.
The five separators listed on edn-format.dev are space, tab, LF, CR and comma.

| Reader | Token separators | Line comments |
| --- | --- | --- |
| [edn-ruby](https://github.com/relevance/edn-ruby/blob/d44a75c6332d386a93ec063f6c4194e8c914ba7c/lib/edn/char_stream.rb#L33-L82) | The five listed separators | CR or LF ends a comment. |
| [edn.c](https://github.com/DotFox/edn.c/blob/3748ace57a6a883d6976988db7e95bebca615019/src/simd.c#L232-L315) | The five plus VT, FF and U+001C–U+001F | Scans to LF. A bare CR stays inside the comment, unlike the site's diagram. |
| [edn-cpp](https://github.com/shaunxcode/edn-cpp/blob/fa462d1c16aeb5c982e8de7b097d7feb1daa162c/edn.hpp#L98-L159) | The five listed separators | Only LF clears the comment flag. Other comment characters can still reach token handling. |
| [edamame](https://github.com/borkdude/edamame/blob/34190ef389b2cc42a988217f1e82156917b604d6/src/edamame/impl/parser.cljc#L90-L100) | JVM uses Java whitespace plus comma. ClojureScript uses the five listed separators. | Its [comment reader](https://github.com/borkdude/edamame/blob/34190ef389b2cc42a988217f1e82156917b604d6/src/edamame/impl/parser.cljc#L280-L283) delegates to tools.reader. The [JVM indexing reader](https://github.com/clojure/tools.reader/blob/v1.5.2/src/main/clojure/clojure/tools/reader/reader_types.clj#L110-L125) normalizes CR and CRLF to LF. |

[Java whitespace](https://docs.oracle.com/en/java/javase/21/docs/api/java.base/java/lang/Character.html#isWhitespace(char))
excludes nonbreaking space (U+00A0) and includes U+001C. Unicode `White_Space` makes the
opposite choices. Both characters are useful tests for distinguishing the two rules.

### Evidence from umol-edn

At the time of review, [conformance tests](../umol-edn/tests/conformance.rs) covered
all 25 Unicode whitespace characters and comma. The [property test](../umol-edn/tests/property.rs)
varied whitespace around a vector and between two integers over 1,000 cases.
The probes below examined additional positions, readers and writers.

| Observation | Evidence |
| --- | --- |
| Tree and iterator disagree at end of input | Across 13 input patterns and 26 separators, `read_string`, `read_all` and the streaming skip operation agreed with the expected input boundaries in all 338 cases. [Reader](../umol-edn/src/reader.rs) reported an extra `UnexpectedEof` for 21 trailing separators. |
| A comment or complete discard can produce a spurious final error | `read_all` yields just `1` for both `1 ;tail` and `1 #_ 2`. Iterating yields `1` followed by an error. A dangling `#_` must still fail. |
| Character output can be unreadable | [Compact serde output](../umol-edn/src/ser.rs) failed to round-trip comma and 19 non-ASCII whitespace characters. Display and pretty serde output passed all 26. |
| A bare CR can hide the next value | In `1 ;c\r2`, using `\r` here for an actual CR, both parsers continue the comment through `2`. With LF or CRLF the second value survives. The site diagram ends a comment at CR, LF or end of input. |
| Discard runs user code | With a counting handler for `ex/call`, `#_ [#ex/call 1] 2` returned `2` and called the handler once. Upstream specifies that discarded input must be readable and user handlers should not run anywhere inside it. |

## Grammar and value semantics

**Decision 3. Double quotes as delimiters.** Retain the reader's treatment of opening
and closing double quotes as token boundaries. Whitespace is optional on either side
of a string. For example, `{:name"Ada"}` and `{:name "Ada"}` represent the same map,
and `["a""b"]` contains two strings. The writer continues to separate adjacent elements
with whitespace. Upstream names the six collection delimiters and explicitly excludes
`#`. The [question about double quotes](https://github.com/edn-format/edn/issues/92)
remains open upstream. String boundaries are unambiguous in these examples.

**Decision 4. Numeric token boundaries.** An ASCII digit or a sign immediately followed
by an ASCII digit starts a number. The entire token must match the numeric grammar before a
reader yields a value. Whitespace, a delimiter, a comment or end of input ends the
token. This rule applies both inside collections and at the top level, including
when reading one form at a time.

Reject `[123abc]`, `[1e+]`, `[0xFF]`, `[1-2]`, `[1:foo]` and `[1#_ 2]`. None has a
token boundary after the initial digits. Accept `[1 -2]`, `[1[2]]`, `[1"x"]` and
`[1 #_ 2]`. The last example yields `[1]`.

**Decision 5. Character literals.** A backslash introducing a character literal
delimits the preceding token. For example, `[foo\a]`, `[1\a]`, `[:k\space]` and
`[\a\b]` each contain two values. A backslash inside a string retains its escape
semantics.

Require a complete character token regardless of whether it uses a literal scalar,
a name or a Unicode escape. Reject `\ab`, `\λb`, `\spaceb` and `\u0061b` as malformed
character literals. In `[\a b]` the space separates the character from the symbol.

**Decision 6. Unicode letters in identifiers.** Allow Unicode letters wherever EDN
permits letters in symbols, keywords, namespace prefixes and tag names. For example,
`λ`, `?α`, `:café`, `:mol/Δ` and `#例/type 1` are valid forms. The rules for numeric
literals still use ASCII digits `0`–`9`.

**Decision 7. Numeric characters in identifiers.** Use the full
[Unicode Number category](https://www.unicode.org/reports/tr44/#General_Category_Values)
(`Nd`, `Nl`, `No`) for the numeric part of “alphanumeric”. Accept `x٢`, `xⅣ`, `H₂O`
and `x½`. A numeric character cannot start an identifier component or immediately
follow a component's initial `+`, `-` or `.`. This restriction also applies after
`/` and takes precedence when a character is both alphabetic and numeric. For example,
`Ⅳ` (U+2163) is valid in `xⅣ` but invalid in `Ⅳx`, `:ns/Ⅳx` and `+Ⅳ`.

**Decision 8. Combining marks in identifiers.** Allow nonspacing marks (`Mn`) and
spacing combining marks (`Mc`) only after the first character of an identifier
component. This also applies to the name after `/`. Exclude enclosing marks (`Me`).
This extends the alphanumeric rule using the mark categories from
[Unicode identifier guidance](https://www.unicode.org/reports/tr31/#D1).
For example, accept both `:café` with U+00E9 and the spelling with U+0065 followed by
U+0301. In `कि`, the vowel sign U+093F may follow `क` but cannot start a component.

### Identifier equality and normalization

**Decision 9. Exact identifier equality.** Preserve the Unicode scalar sequence of
each symbol, keyword and tag name without normalization. Compare names exactly, including
namespace prefixes. Canonically equivalent spellings with different scalar sequences
remain distinct in map keys, set members and tag lookups. The
[EDN equality rules](https://github.com/edn-format/edn#equality) refer to the
representation of a symbol and prescribe no Unicode normalization.

The choice changes which inputs count as duplicates. Under
[Unicode NFC](https://www.unicode.org/reports/tr15/), the angstrom sign (U+212B),
the letter Å (U+00C5) and A followed by a combining ring (U+0041 U+030A) all become
U+00C5. NFKC additionally collapses distinctions such as `H₂O` and `H2O`.

Programming languages make different choices for source identifiers.
[ECMAScript](https://tc39.es/ecma262/multipage/ecmascript-language-lexical-grammar.html#sec-names-and-keywords)
compares code points after decoding escapes. [Rust](https://doc.rust-lang.org/reference/identifiers.html)
applies NFC and [Python](https://docs.python.org/3/reference/lexical_analysis.html#identifiers)
applies NFKC. [C++](https://eel.is/c++draft/lex.name) requires identifiers to be in NFC
already. A language's rules for variables need not apply to data keys.

In Clojure 1.12.6, `clojure.edn/read-string` preserved both keys and their associated
values for each of four pairs, tested as symbols and again as keywords. The pairs were
the two spellings of café in Decision 8, `Å` and `Å`, `µ` and `μ`, and `H₂O` and `H2O`.
Directly constructed `EdnMap` values also keep the three spellings of Å distinct.
The current text reader rejects non-ASCII identifiers.

Rust passes normalized identifier tokens to procedural macros. In
`edn!({:Å 1 :Å 2})`, both keys reach the macro as U+00C5. At `0408bd76a` the
second insertion overwrote the first, leaving `{:Å 2}`. S5c diagnosed the
duplicate at expansion. Decision 22 moves this check to construction.

### Apostrophes in identifiers

**Decision 10. ASCII apostrophe.** Reject U+0027 anywhere in symbols, keywords,
namespace prefixes and tag names. The [upstream symbol grammar](https://github.com/edn-format/edn#symbols)
enumerates the allowed punctuation and omits the apostrophe. Both current readers
in `umol-edn` and Clojure 1.12.6's `clojure.edn` accept forms such as `x'`, `?x'`
and `:name'`. The string `"don't"` and the character `\'` remain valid.

### String escapes

**Decision 11. String escapes.** Accept only `\t`, `\r`, `\n`, `\\` and `\"` in
strings, as listed in the [upstream string rules](https://github.com/edn-format/edn#strings).
Reject `"\u00E9"` in both readers. The string `"é"` and the character literal
`\u00E9` remain valid. Both `Display` and the serde writer already emit only these
five escapes in strings. Clojure 1.12.6's `clojure.edn` also accepts `\uNNNN`,
`\b` and `\f` in strings.

### Built-in tagged elements

**Decision 12. Built-in payload validation.** When interpreting `#inst` or `#uuid`,
require a string in every build, even with an empty tag registry. Reject `#inst 7` and
`#uuid false`. Keep the dependencies optional. Without the corresponding feature,
preserve the tagged string without validating its contents. With the feature,
validate the [specified format](https://github.com/edn-format/edn#built-in-tagged-elements)
for the tag. This retains the optional validation from
[066](066-edn-spec-conformance-2026-04-01.md#s18-built-in-tagged-elements) and the
generic representation from [068](068-umol-edn-code-review-2026-04-02.md).

**Decision 13. Timestamp library.** Replace the optional `chrono` dependency and
feature with `jiff` 1.x, with Jiff's default features disabled. Use `jiff::Timestamp`
for native conversion. Retain the original string in `Edn::Tagged` when reading
`#inst`. Apply the RFC 3339 grammar even where Jiff accepts additional forms.
The reverse conversion, `umol_edn::inst_to_edn(&Timestamp)`, writes UTC only.
It returns `None` when the UTC year cannot be written with four digits.

[Chrono is unmaintained](https://rustsec.org/advisories/RUSTSEC-2026-0543.html).
A temporary probe compared Chrono 0.4.44's RFC 3339 parser with Jiff 1.1.1's
`Timestamp` parser, both with default features disabled. The Jiff build depended
only on `jiff-core` on the test platform. Jiff and `jiff-core` both declare a
minimum Rust version of 1.85. The workspace requires Rust 1.87.

| Input | Chrono | Jiff |
| --- | --- | --- |
| `2026-02-01T00:00Z` | Rejected | Accepted without seconds |
| `2026-02-01T00:00:00Z[UTC]` | Rejected | Accepted with a zone annotation |
| `2016-12-31T23:59:60Z` | Preserved the leap second | Returned the preceding second |
| `2026-02-01T00:00:00.0000000001Z` | Truncated to whole seconds | Rejected |

**Decision 14. Timestamp precision and leap seconds.** With the `jiff` feature,
delegate timestamp semantics to [Jiff](https://docs.rs/jiff/1.1.1/jiff/struct.Timestamp.html#leap-seconds).
Within the [RFC 3339 grammar](https://www.rfc-editor.org/rfc/rfc3339#section-5.6),
Jiff rejects more than nine fractional digits, even trailing zeros, and interprets
second `60` as `59`. Its upper bound excludes part of year `9999`. Keep the
original string as in Decision 13. Without the feature, preserve the tagged
string without interpreting it.

**Decision 15. Built-in tag equality.** Compare `#inst` values by timestamp with
`jiff` enabled and `#uuid` values by UUID with `uuid` enabled, following the
[EDN equality rules](https://github.com/edn-format/edn#equality) within the limits
of Decision 14. Without the corresponding feature, compare the tagged strings
exactly. Hashing, ordering, borrowed lookups, duplicate detection and membership
must use the same equality rule.

For example, `#inst "2026-02-01T00:00:00Z"` and `#inst "2026-02-01T01:00:00+01:00"`
are equal with `jiff` and distinct without it. This means that
[Cargo feature unification](https://doc.rust-lang.org/cargo/reference/features.html#feature-unification)
can change whether a map contains duplicate keys.

**Decision 16. Custom tag readers.** Read the payload and apply the built-in
checks from Decision 12 before invoking a custom reader. Registration cannot
replace those checks. Pass the original payload to the reader and use its return
value. If no reader is registered, preserve the tag and payload in `Edn::Tagged`.

During [discard](https://github.com/edn-format/edn#discard), apply the
[readability rule](../umol-edn/spec/edn-spec.md#3-discard) throughout the
form. No tag dispatch or built-in validation runs inside it (Decision 26).

**Decision 17. User tag namespaces.** Require a namespace for every user-defined
tag by default, including tags with registered readers. The
[EDN tag rules](https://github.com/edn-format/edn#rules-for-tags) reserve unqualified
names for built-ins. Registering `double` does not make `#double 5` valid by default.
Registering `calc/double` handles `#calc/double 5`. Retain the explicit
[opt-in for unqualified user tags](#tag-namespace-option). Decision 12 still applies to
`#inst` and `#uuid`.

### Serde enum representation

**Decision 18. Serde enum variants.** For serde's default enum representation,
use keywords for unit variants and single-entry maps keyed by a keyword for
data-carrying variants. Follow the structure of the native `ToEdn` and `FromEdn`
derives while preserving serde's variant names and renames. For example, use
`:Empty`, `{:Circle 5}`, `{:Rect [3 5]}` and `{:Named {:width 3}}`. These forms
must round-trip with the default parse configuration. Use `EdnTagged<T>` for
explicit tagged literals.

**Serde field and variant names.** Keep the existing
[caller contract](../umol-edn/spec/edn-spec.md#serde-enum-mapping).
Callers supply valid, distinct EDN keyword names. Both Serde writers
use them verbatim. With `#[serde(rename = "bad key")]` a newtype
variant carrying 3 writes `{:bad key 3}`. The tree converts back, but
reading either text output fails at byte 11. Document that consequence
without rescanning static names on every write. The native derives
retain their compile-time checks.

### Duplicate keys and set members

**Decision 19. Duplicate input.** When constructing collections, the general
EDN readers reject duplicate map keys and set members by default. Derived
text readers reject repeated recognized fields. Decision 23 covers ignored
fields. Retain `DuplicateKeyPolicy::LastWins` as an explicit option for maps.
Determine uniqueness by
[EDN equality](https://github.com/edn-format/edn#equality), including Decision 15
for built-in tags. This rule concerns reading EDN literals. Ordinary insertion
into an existing map or set retains its collection semantics.

For example, reject `{:a 1 :a 2}`, `#{1 1}` and `#{(1) [1]}`. The list and vector
are equal sequences. Accept `#{1 1.0}` because the numeric types differ and
`#{1 #_1 2}` because the discarded value never enters the set. Clojure 1.12.6's
`clojure.edn` gave these results for all five inputs.

### Implementation observations

The streaming reader currently interprets each byte of an identifier as a character.
For `:α` it reports the first UTF-8 byte as `Î`, while the tree reader reports `α`.
Both readers need to classify Unicode scalar values and retain byte offsets for errors.

The [tree parser](../umol-edn/src/parser.rs) and [streaming reader](../umol-edn/src/streaming.rs)
have several discrepancies with explicit rules or with each other.

| Subject | Observed behavior | Consequence |
| --- | --- | --- |
| Numeric grammar | `0e1` and `-0E+2` fail. With `bignum`, `007N`, `007M` and `00.5M` succeed. | The leading-zero check examines the full number and runs after suffix handling. The integer part alone determines whether there is a leading zero. |
| Token boundaries | `[1e+]` becomes `[1 e+]` and `[0xFF]` becomes `[0 xFF]`. | A valid prefix can turn a malformed token into extra data. Single-form tests that reject trailing input miss this. |
| Symbol and keyword starts | `.5`, `:-2`, `ns/+9` and `:n/.4` succeed. | The second-character restriction on `+`, `-` and `.` is missing in these positions. The crate's initial-character list also omits `+` and `-`. |
| Identifier repertoire | The parser restricts letters to ASCII. Both the parser and the local grammar allow interior apostrophes. | Upstream omits apostrophe from its punctuation list and leaves the extent of “alphanumeric” unclear. |
| Character boundaries | `[\λa]` and `[\u0041b]` split into a character and a symbol. `[\aa]` fails. | Enforcement of the local termination rule depends on the encoding of the first character. |
| String escapes | The streaming string reader accepts `"\u+041"` as `"A"`. The tree reader rejects it. | The crate's four-hex-digit rule is enforced inconsistently. Unicode escapes in strings are themselves an [open upstream proposal](https://github.com/edn-format/edn/issues/93). |
| Tag syntax | `#+ns/t 2` and `#/ 1` succeed. | Upstream requires the first character after the dispatch marker of a tag to be alphabetic. |
| User tags | Registering a reader for `double` makes `#double 5` readable with `allow_unknown_tags = false`. The same reader works for `#calc/double 5` when registered as `calc/double`. | [Upstream reserves unqualified tags](https://github.com/edn-format/edn#rules-for-tags) for built-ins. |
| Serde enum tags | Compact, pretty and tree serialization all produce unqualified tags for ordinary newtype, tuple and struct variants. The default serde reader rejected all three in a probe. An explicit `serde(rename = "geom/Disc")` produced `#geom/Disc 5` and round-tripped. | The native derives already round-trip single-entry maps such as `{:circle 5}`. The serde reader currently rejects a map such as `{:Circle 5}` for the same variant. |
| Built-in payloads | Defaults accept `#inst 7` and `#uuid false`. With `uuid`, a string of 32 hex digits without hyphens passes validation. | The specified payloads are RFC 3339 and canonical UUID strings. [Feature-gated readers](../umol-edn/src/tags.rs) validate only when registered. |
| Built-in equality | Map keys `#inst "2026-02-01T00:00:00Z"` and `#inst "2026-02-01T01:00:00+01:00"` remain distinct even with `chrono`. UUIDs differing only in hex case also remain distinct. | Upstream defines equality by instant and canonical UUID respectively. Payload string comparison affects duplicate detection, membership and lookup. |

Any change to equality must keep [Edn](../umol-edn/src/edn.rs) equality, ordering and
hashing consistent with [borrowed keys and collection ordering](../umol-edn/src/collections.rs).
Lists and vectors already compare equal by contents. For example, `{(1) 1 [1] 2}` fails
with a duplicate key and `#{(1) [1]}` collapses to one element.

## Reader contracts and costs

**Decision 20. Nesting depth.** Apply one limit of 128 levels to each input form
across all readers. Each open list, vector, map, set, tag or discard counts as one
level. Report `RecursionLimit` on entry to level 129. A derived reader must account
for the enclosing structure when it reads or skips a field. This is a reader limit.

Finishing a form releases its level. For example, `#_ a #_ b c` reaches depth one
and `#_ #_ a b c` reaches depth two. Both yield `c`. A sequence of sibling forms
must not accumulate call stack depth.

**Decision 21. Source offsets.** For errors produced by the parser, report
zero-based UTF-8 byte offsets from the start of the original input. Preserve
that origin when iterating over forms, reading tags and discards, or
parsing a field from a subslice. Point to the
offending token or character and use the input length for unexpected EOF.
When reading an embedded grammar directly from the stream, locate the
opening quote. A conversion through an already parsed field has no interior
positions. Do not parse the field again to recover them.

Include `offset: usize` on parse errors where needed. `InvalidInst` and
`InvalidUuid` carry both the reason and the offset of the offending payload.
For a malformed timestamp or UUID string, this is its opening quote.
A missing payload at end of input remains `UnexpectedEof`. Custom readers
supply their own errors under [Decision 40](#tag-reader-errors).

**Decision 23. Derived struct fields.** In native `FromEdn` derives, match fields
only by keyword. Ignore unrecognized entries by default. With
`#[edn(deny_unknown_fields)]`, reject every unrecognized key, including a key of
another EDN type. Keep the existing attribute spelling, which matches
[Serde](https://serde.rs/container-attrs.html#deny_unknown_fields). An unknown
key is sufficient to reject a strict record. There is no preferred key to
report if several are unknown.

A lenient derived text reader skips unrecognized entries without remembering
their keys. Thus `{:n 3 :x 1 :x 2}` can yield `n = 3` through the derive while
`read_string` rejects the duplicate. Decision 26 covers the contents of
ignored entries. A complete EDN value read for a field still uses the
usual map and set rules.

For a struct with one field `n`, `{:n 3 "n" 8}` yields `n = 3` by default.
With `deny_unknown_fields`, the string key is an error. In `{"n" 3}` the required
keyword `:n` is missing.

For both `FromEdn` and `ToEdn`, require valid, distinct keyword names within
a struct or named variant at compile time. Check the final names after
renaming or kebab-case conversion. Exclude `#[edn(skip)]`
fields. A field with `skip_if` can still be written and must have its own key.

**Decision 24. Native unit variants.** Both native readers accept `:empty`,
`"empty"` and `{:empty nil}` for a unit variant named `Empty`. Reject every
non-nil payload in the map form. Always write `:empty`. The rule applies
whether or not the enum also contains data-carrying variants.

Both native derives reject invalid or conflicting keyword names at compile time.
Check each enum after renaming or kebab-case conversion. A unit variant
and a data-carrying variant also need separate names because both accept
single-entry maps.

### Native reading from a shared cursor

**Decision 25. One value from the enclosing stream.** Add one provided
method to [FromEdn](../umol-edn/src/traits.rs). Its name identifies
the source, as in `from_edn` and `from_edn_str`.

```rust
fn from_edn_stream(
    stream: &mut EdnStreamDeserializer<'de>,
) -> Result<Self, EdnError> {
    let value = stream.read_value()?;
    Ok(Self::from_edn(&value)?)
}
```

On success, consume one value and leave the next field, element or closing
delimiter to the caller. Keep the original input lifetime, byte positions
and enclosing depth. A failure can return immediately. The default builds
one tree for the requested value. Implementing `from_edn` alone remains
sufficient.

The default `from_edn_str` creates a cursor, calls `Self::from_edn_stream`
and checks EOF on success. An existing `from_edn_str` override still handles
whole inputs. Nested calls use `from_edn_stream` directly. This lets a
derived record read `:rows` straight into a `Vec<i64>`, with each integer
read from the same cursor. The [comparison in 274](274-edn-adversarial-review-2026-12-13.md#one-record-four-ways)
shows the memory cost of building a tree for the field first.

### Skipping readable forms

**Decision 26. Readability.** Use [§3 of the crate specification](../umol-edn/spec/edn-spec.md#3-discard)
for `#_`, `read_skip_value`, `read_value_slice` and entries ignored by
lenient native readers. Upstream requires a readable operand for `#_`
and leaves the extent of validation implicit. We require syntax only.
The depth limit in Decision 20 still applies.

This revises the treatment of discarded input in Decisions 16 and 19.
For example, `#_ #{(1) [1]} 7` yields `7`. Constructing that set would
require comparing its members. Skipping it requires no membership table.
The same distinction lets a reader skip a tagged form without interpreting
its payload or a number without converting it to a supported Rust type.

### Native map key conversion

**Decision 27. Native maps.** Callers who need to preserve every entry
must choose a conversion that keeps the keys in that map distinct.
`FromEdn` and `ToEdn` use ordinary map insertion. If keys collide after
conversion, an entry can be lost silently. Neither direction guarantees
which value survives.

- On input, `{:a 2 "a" 3}` is valid EDN. A derived unit enum `K { A }`
  accepts both keys as `K::A`, so a `BTreeMap<K, i64>` holds one entry.
- On output, `None::<Option<u8>>` and `Some(None)` both encode as `nil`.

The reader's `DuplicateKeyPolicy` still applies to keys that are equal
under EDN equality before conversion.

### Serde collection output

**Decision 28. Serde maps and sets.** For valid, lossless output, callers
must ensure that distinct map keys and distinct `serde::EdnSet` members
remain distinct under [EDN equality](../umol-edn/spec/edn-spec.md#16-equality).
Keep compact serialization direct. Checking arbitrary keys and members
would require retaining them for comparison.

With the two option values from Decision 27, compact output can produce
`{nil 1 nil 2}` or `#{nil nil}`. The default reader rejects both.
`serde::to_value` and pretty printing build a tree, where insertion can
replace a map entry or merge set members. Decision 19 still governs input.

### Serde integer output

**Decision 29. Ordinary integers.** Use the `i64` range for ordinary
integers in compact, pretty and tree output. Choosing a layout should
not change which values the writer accepts. For a `u64` above `i64::MAX`,
all three writers report `SerError::OutOfRange`, including with
`bignum`. With that feature, callers can use `serde::EdnBigInt`
explicitly for larger integers.

Only the compact writer needs a new range check. Keep its existing
`itoa` formatting. The [tree reader's promotion rule](../umol-edn/spec/edn-spec.md#5-integers)
for unsuffixed integers stays unchanged.

### Rust numeric conversions

**Decision 30. Callers own the range of their Rust values.** Keep
`FromEdn` and `ToEdn` for `usize`. Native output uses `Edn::Int`, so
callers must supply values that fit in `i64`. The existing conversion
panics above that range, even with `bignum`.

Keep the ordinary Rust cast from `f64` to `f32` in both native and Serde
readers. For example, `1e100` is a finite EDN float that becomes positive
infinity when read as `f32`. Neither conversion needs a new overflow check.

### Serde positional values

**Decision 31. Fixed-length targets consume the whole sequence.** Require
the declared arity for tuples, fixed-length arrays, tuple structs and
tuple variants. A pair accepts `[1 2]` and rejects both `[1]` and
`[1 2 3]`. The same rule applies to `{:app/Pair [1 2]}` and
`#app/Pair [1 2]` when reading a two-field enum variant.

Keep the existing input shapes. Where Serde already accepts a set as
a sequence, use its unspecified iteration order. Either `(1, 2)` or
`(2, 1)` can result from reading `#{1 2}` as a pair. Callers who need
positions should supply an ordered sequence. A tuple variant in a
single-entry map still requires a vector under Decision 18.

### Compact serializer output

**Decision 32. Keep `serde::EdnSerializer` public.** Code that accepts a
Serde serializer can write to `&mut EdnSerializer` but receives `()` on
success. Let the caller retrieve the compact text directly.

```rust
impl EdnSerializer {
    pub fn into_string(self) -> String
}
```

The serializer creates its own string. `into_string` consumes the serializer
and moves out that string without copying or validating it. After a failed
serialization the string may contain partial output. The name identifies
the result, while `into_inner` on the collection wrappers returns the
value they wrap.

### Generic derives

**Decision 33. Try generic derives after the cursor changes.** The main
use case is a derived record with a borrowed `Cow<'a, str>` field.
Preserve the caller's lifetime, type and const parameters and `where`
clause. Generate only the bounds needed by each derive. For example, a
skipped cache needs `Default` on input and no EDN traits.

A handwritten implementation type-checked with a borrowed name, a
`[T; N]` field, recursive children and a skipped cache. Requiring
`Vec<Node<T>>: FromEdn<'de>` to implement `FromEdn<'de>` for `Node<T>`
caused a cycle in a separate probe. A bound on `T` sufficed. The trial
checked whether the macros could generate these bounds simply.

Limit the trial to one implementation pass of at most 20 minutes.
Stop sooner if it needs custom type or lifetime analysis, new attributes,
dependencies or changes to the runtime traits. If the simple approach
falls short, drop the experimental changes, record the specific limit
in [274](274-edn-adversarial-review-2026-12-13.md#signature-limits-to-discuss-separately)
and continue with the remaining work. Manual implementations remain available.

The trial reached the limit on a skipped generic cache. See
[S6a.12](#s6a-simplifications) for the outcome.

### Native tuples

**Decision 34. Support tuple lengths 1–8.** Native `FromEdn` accepts a
list or vector of the declared length. `ToEdn` writes a vector. For
example, `(3,)` reads from `(3)` or `[3]` and writes as `[3]`. The range
applies to Rust tuples. Unit `()` and derived enum variants are unchanged.

### Borrowed keyword names

**Decision 35. Return the keyword name as an input slice.** Change the
native cursor method to

```rust
impl<'de> EdnStreamDeserializer<'de> {
    pub fn read_keyword_name(&mut self) -> Result<&'de str, ParseError>
}
```

The complete spelling after `:`, including any namespace, is a contiguous
slice of the input. Keywords have no escapes and the reader preserves
their spelling. The current implementation always returns `Cow::Borrowed`.
The new signature makes the borrow explicit. Keep `Cow<'de, str>` for
`read_string` and `read_string_or_keyword` because decoding string escapes
can require owned text.

### Tag namespace option

**Decision 36. Rename the option for unqualified user tags.** Rename
`ParseConfig::allow_unknown_tags` to `allow_unqualified_user_tags`.
Keep the default `false` and the behavior in Decision 17. The option
controls whether a user tag may omit its namespace. For example, the
default reader preserves an unregistered `#app/example 5` and rejects
`#example 5` even with a registered reader. The built-ins `#inst` and
`#uuid` remain available in both modes.

### Serde keyword input

**Decision 37. Accept keywords and strings for `EdnKeyword`.** Reject
other EDN types before Serde converts them to text. For example, the
symbol `a` and, with `bignum`, the integer `12N` are type errors. Keep
string input for interoperability with JSON. Callers remain responsible
for the spelling of names in strings. Keep ordinary `String` conversion
and the native keyword reader unchanged.

### Native derive attributes

**Decision 38. Honor `#[edn(skip)]` on positional fields.** Omit the
field on output and use `Default::default()` on input. It occupies no
position in a tuple variant. For example, a three-field variant with
the middle field skipped writes a two-element vector. Both native
readers consume exactly those two elements. A skipped field needs no
EDN conversion in either direction.

**Spelling when the only field is skipped.** For
`Value(#[edn(skip)] String)`, reuse the unit variant representation
in [Decision 24](#reader-contracts-and-costs) and write `:value`.
A transparent wrapper has no variant name. Write `nil` and default
the field on input. Neither spelling exposes the skipped value.

**Decision 39. Apply `#[edn(default)]` on enums to named variant fields.**
Use the same missing-field rules as for structs. With the attribute,
`{:rectangle {:width 3}}` supplies zero for an absent `height: i64`.
Keep the existing rules for optional and skipped fields. This does
not select a variant or change tuple length.

### Tag reader errors

**Decision 40. Pass callback errors through unchanged.** The
[callback](../umol-edn/src/config.rs) receives an EDN value and supplies
its own error, including any offset. Keep the existing
[dispatch](../umol-edn/src/parser.rs) without reconstructing a location.

### Reader observations

- For a derived struct with one required integer field `n`,
  `{:n 1 :n 2}` produces `DuplicateKey` through the tree and `n = 2` through the
  [generated reader](../umol-edn-macros/src/derive_from_edn.rs). Duplicate unknown keys also
  escape detection. For `{:n 3 5 8}` the tree ignores the extra pair and the override fails.
  The same discrepancy occurs with string, symbol and vector keys, even under
  `#[edn(deny_unknown_fields)]`. Both paths reject an extra keyword under that attribute.
- For an enum with only unit variants, the tree reader accepts both `:empty` and
  `"empty"` for `Empty`. The generated text reader accepts only the keyword. Adding
  a data-carrying variant makes both readers reject the string and accept
  `{:empty nil}`. Both also accept `{:empty 5}` and `{:empty [1 2]}`, silently
  dropping the payload. The [derive source](../umol-edn-macros/src/derive_from_edn.rs)
  describes the map form for a unit variant with a `nil` payload.
- The collection depth limit is 128. The tree, multi-form and streaming skip readers
  rejected 129 nested vectors but accepted 129 nested tags, 129 nested discards
  and 128 nested vectors inside a tag or discard. With 128 nested vectors in an
  ignored field of a top-level map, the tree reader returned `RecursionLimit` and
  the derived struct reader succeeded. The latter starts counting again at the field.
  The [streaming reader](../umol-edn/src/streaming.rs) also recurses between
  consecutive sibling discards.
- For `"é" #_ [`, the unexpected end of input is at byte 9. `read_all` reports 9,
  `read_string` reports 5 and `Reader` reports 4. The latter two restart at different
  suffixes. A temporary `FromEdn` implementation using `read_subgrammar_all` reported
  `@0` for the opening quote of `"oops"` both after three spaces and in the derived
  field `{:qty "oops"}`. The respective byte offsets are 3 and 6.
- `read_value_slice` and `read_skip_value` construct a temporary tree. Derived fields can
  then parse the same text again. [Reaction span entries](../umol-graph-ir/src/dsl/reaction_span.rs)
  also call `read_string` on the returned slice.

A temporary allocation counter measured a debug build with all features. The input was a
vector containing 1,024 copies of `[1 2 3]`, each followed by one space, for a total of
8,194 bytes including the outer brackets. The struct comparison wrapped it in `{:rows …}` with a
`Vec<Vec<i64>>` field. The figures are cumulative allocated bytes per operation, excluding
input construction. Elapsed time and retained memory are separate measures.

| Operation | Bytes |
| --- | ---: |
| Parse the vector into an EDN tree | 294,720 |
| Read the vector's source slice | 294,720 |
| Skip the vector | 294,720 |
| Deserialize the wrapped input through a tree and the derived conversion | 377,052 |
| Deserialize the wrapped input through the derived `from_edn_str` | 671,264 |

[serde::from_str](../umol-edn/src/de.rs) builds a tree before conversion. At review
time the [memory benchmark](../umol-edn/benches/memory.rs) and the single-struct
comparison in [parsing benchmarks](../umol-edn/benches/parsing.rs) labeled that path
as streaming. Both serde paths allocated 376,544 bytes on the unwrapped vector.
Iterating over multiple top-level forms is a separate comparison.

### Generated reader timings

A temporary release build with the `macros` feature compared the default
`read_string` followed by `from_edn` with the generated `from_edn_str`. The first
three cases used the [graph-IR configuration types](../umol-graph-ir/src/dsl/config.rs)
directly. Each input was printed once from `to_edn` and both paths reproduced the
original value. The ranges below span two runs, each taking the median of nine
timed batches per path after warmup. Times are per parse.

| Input | Bytes | Default | Generated |
| --- | ---: | ---: | ---: |
| `IsotopeDefault::Natural` | 8 | 32 ns | 16 ns |
| `AtomDefaults::concrete()` | 285 | 1.84 µs | 0.86–0.87 µs |
| `MoleculeDefaults::concrete()` | 626 | 4.89 µs | 4.19–4.23 µs |
| Struct containing 1,024 rows of `[1 2 3]` | 8,201 | 150–151 µs | 274 µs |

The generated reader benefits the tested configuration types. For the rows,
`read_value_slice` builds the vector tree and the field conversion parses it again.
These measurements concern the current readers, before the duplicate and depth
checks agreed above.

A separate probe isolated the field conversion with the field boundaries already
known. For the vector alone, `read_value_slice` followed by `from_edn_str` took
270–272 µs. Parsing once with `read_string` and applying `from_edn` to the resulting
value took 147–149 µs. For `AtomDefaults` as a field the same comparison was
1.97–1.98 µs versus 1.83–1.84 µs. This comparison isolates the cost of reading
a field twice. It excludes parsing the enclosing map.

Compare generated overrides with the default reader on well-formed inputs
and check that both produce identical values. For example,
[AtomDsl](../umol-graph-ir/src/dsl/atom.rs) can report the position of an
embedded string through `read_subgrammar_all`. Under Decision 21 its tree
conversion need not recover that position.

## Efficiency review

At `ecc3d1fb3` the most useful distinction for native records is what
the extra work buys.

- **On failure**, choosing the same diagnostic as the tree reader can
  require reading a large tail or parsing the form again. Returning the
  first error preserves rejection.
- **On success**, building a tree just to find the end of a field can
  dominate the cost. Relaxing diagnostic order alone leaves that work
  intact.
- **For ignored fields**, enforcing uniqueness can cost almost as much
  as building the whole map. Dropping that check changes acceptance for
  malformed maps. It leaves values on well-formed input unchanged.

The alternatives below describe the tradeoffs at the time of the review.
[S6a](#s6a-simplifications) identifies the changes selected for implementation.
Times come from the individual release comparisons in the implementation
record. New allocation counts come from a temporary consumer using the
[benchmark allocator](../umol-edn/benches/memory.rs) after warmup against
the existing debug builds. The native reader counts were identical in
the `macros,indexmap` and all-feature builds. The serde and formatting
comparisons used all features. Requested bytes include reallocations and
freed temporaries. Peak live bytes measure simultaneous use. Allocation
counts alone give no timing.

### Work after a reader can already reject the input

Decisions 19, 21, 23 and 24 cover uniqueness, locations, field selection
and enum shapes. None needs the same first error from both readers. The
general [reader contract](../umol-edn/spec/edn-spec.md#0-encoding-and-reader-limits)
allows early failure. The more specific [record rules](../umol-edn/spec/edn-spec.md#13-maps)
and [derive tests](../umol-edn/tests/derives.rs) go further, fixing which
error wins when several are possible. That extra requirement came from
the implementation.

Throughout the review `V` stands for the S0c vector of 1,024 copies of `[1 2 3]`.
The record has one required `i64` field `n`.

| Input | Current work before failure | Requested bytes | What an earlier return would give up |
| --- | --- | ---: | --- |
| `{:n 3 :n V}` | Build and drop `V` before testing the occupied slot | 294,720 | A syntax error inside the second value could no longer outrank the duplicate. The second key's offset is already known. |
| `{:extra V :n 3}`, strict | Read the value and remaining fields, collect unknown keys, convert fields, choose the least unknown key | 294,929 | Reporting the first unknown key loses the fixed choice among unknown keys and errors later in the form. |
| `{:n false :extra V}`, lenient | Finish the map before trying to convert `false` | 294,924 | Converting in input order can run a user conversion before a later syntax error. The same type error with no tail requested zero bytes. |
| `{:unit V}` for a unit variant | Read the payload as a slice, then parse the entire rejected map again | 589,836 | Reporting the non-`nil` payload immediately gives up the tree's error precedence. Parsing the tree once requested 295,116 bytes. |

The [derive](../umol-edn-macros/src/derive_from_edn.rs) could reject a
duplicate known key before reading its value, stop on any strict unknown
key and return directly on a wrong enum shape. A strict reader then needs
no collection for unknown keys. On a successful read it still has to check
the closing delimiter and end of input. These changes mainly save work on
failures. They do little for a large valid record.

For example, `test_strict_from_edn_str_error` requires `:a` to win over
an earlier `:z`. `test_data_from_edn_str_syntax` requires a later bad
escape to win over a field type error. Single-fault cases can check exact
locations while cases with competing errors check rejection. This leaves
the implementation free to stop early.

The [subgrammar methods](../umol-edn/src/streaming.rs) make a similar
trade. `read_subgrammar` consumes an entire non-string to supply its EDN
kind. `read_subgrammar_all` can scan trailing discards after conversion
has failed so that `7 8` reports trailing input. Returning immediately is
simpler for a standalone conversion. Leaving an offending value unconsumed
on a shared stream would also change the caller's next position.

### Why valid records can cost more than one tree

| Operation on the same rows | Allocation requests | Requested bytes | Peak live bytes |
| --- | ---: | ---: | ---: |
| Build `V` | 1,033 | 294,720 | 245,760 |
| Skip `V`, take its source slice, or discard it before `nil`, each | 1,033 | 294,720 | 245,760 |
| `{:rows V}` through one tree | 2,068 | 376,984 | 303,544 |
| Same record through the derive | 3,099 | 671,264 | 303,104 |
| `{:data {:rows V}}` through one tree | 2,070 | 377,424 | 303,984 |
| Same nested record through two derives | 4,133 | 966,380 | 303,104 |

The four record results retain the same 57,344 bytes for `Vec<Vec<i64>>`.
[read_value_slice](../umol-edn/src/streaming.rs) calls `read_skip_value`,
which builds an `Edn` and drops it. The field's
[default text conversion](../umol-edn/src/traits.rs) builds it again.
Each enclosing derived record repeats the work over its entire subtree.
The temporary trees die in succession, which explains the similar peaks.
This was already expensive at [S0c](#native-conversions). S4a added
deferred conversion and offsets. The 1,024-row case stayed near 210 µs
across S4a, while `{:n 3}` went from 65 to 69–70 ns.

There are different tradeoffs for different workloads.

- For large ordinary fields, consume `read_value` once and call `from_edn`,
  or use one tree for the record. This preserves the outer depth check and
  borrowing from the input. It bypasses specialized text conversions and
  loses locations inside the converted subtree. Taking the entire record
  through a tree gives up the small record's allocation-free path. At S4b it
  took 69 ns directly and 162–165 ns through the tree.
- For a known hot type, reading directly from the parent stream retains
  positions and depth. Generic `FromEdn` accepts a tree or a complete
  string, so a general solution of this kind would change the interface.
  Moving the existing slice conversion earlier alone still reads twice.
- For skips, slices and `#_`, the reviewed implementation retained keys
  and set members to detect duplicates. [Decision 26](#skipping-readable-forms)
  removes that work. Counting brackets alone would miss malformed numbers,
  escapes and incomplete tags.

### What duplicate rejection actually costs

Under Decisions 19 and 23, distinguish three cases.

| Operation | Cost and alternative |
| --- | --- |
| Building an EDN map or set | Insertion already reports a collision. S3c removed a redundant lookup and the 1,025-key map went from 78–79 to 71–72 µs. Allowing duplicates buys little here and can silently lose data. |
| Reading recognized fields | Presence slots already distinguish a second occurrence, including optional fields. Dropping this check would permit overwrites for almost no saving. |
| Ignoring extra fields in a lenient record | The first extra keyword requested 204 bytes. For 1,024 extras S4b went from 38–39 to 72–74 µs and from zero to 147 KiB peak heap. That buys rejection of duplicates entirely among ignored keys. |

For the last case, ignoring repeated unknown keys would let a typed reader
accept `{:n 3 :x 1 :x 2}` while the default EDN reader rejects it. The
result for every well-formed input is unchanged. This removes the set,
but still leaves the cost of skipping the values. Tracking borrowed keyword
names separately used 51 KiB at S4b and took 89 µs. It saved space at a
time cost.

Even with full uniqueness, the derive currently takes a slice of every
non-keyword key and parses it again. Using `read_value` for that key
would give the set precisely what it needs in one pass. `{:n 3 V 0}`
requested 589,644 bytes, including two builds of `V`. On an existing
tree, [EdnMapHelper](../umol-edn/src/collections.rs) tracks consumed keys
even when the lenient derive never calls `finalize`. For `{:n 3}` that
cost one 44-byte allocation. Direct keyword lookup plus integer conversion
allocated nothing. Neither saving requires a change to accepted inputs.

### Tags, equality and collection ordering

**Decisions 12–14.** A string payload check is one dispatch on the next
token. With the relevant feature, the reader also validates the contents.
For 1,024 timestamps, S3a changed isolated conversion from 21.9 µs with
Chrono to 36.7–36.9 µs with Jiff. The full map went from 170 to 186–189 µs.
The stripped executable grew by 170 KiB with timestamps enabled. Delegating
precision, leap seconds and range to Jiff avoids a second date implementation.
Removing the [spelling check](../umol-edn/src/tags.rs) would admit forms
such as `2026-02-01T00:00Z` and zone annotations. It would still leave the
timestamp conversion. The measurements do not isolate that check.

**Decision 15.** The larger cost is keeping the original text while using
the interpreted value as a key. [Validation](../umol-edn/src/parser.rs)
throws away the parsed value. [Hashing](../umol-edn/src/edn.rs) parses
again on insertion, table growth and lookup. Identical strings shortcut
equality only after hashing for lookup. Comparing different spellings
can require two more conversions.

| 1,024 keys, S3b to S3c | Parse map | Look up every original key | Sorted display |
| --- | ---: | ---: | ---: |
| `#inst` | 185–187 → 277–290 µs | 30 → 63 µs | 377 → 371 µs |
| `#uuid` | 160–161 → 214–217 µs | 31 → 47 µs | 369–376 → 366–369 µs |

S3c also removed a lookup on insertion. Both formatters cache sort keys
when a direct key or member is an enabled built-in tag. Caching
cost 32 KiB of extra requests for either display and brought timestamp
display down from 1,234–1,240 µs in the intermediate build. It helps
sorting, with no benefit to repeated lookups.

- Comparing decoded strings in every build would simplify hashing,
  ordering and duplicate detection, including in `edn!`. Two offsets for
  one instant or two case variants of one UUID would then give distinct
  keys. For instants that departs from EDN value equality.
- Canonicalizing only on input loses the original spelling and leaves
  directly constructed tags and borrowed queries untreated. Retaining
  a typed key alongside the spelling changes the representation and
  costs space even for a tag used once. A consumer doing many lookups
  can instead index by a typed timestamp or UUID after reading.
- Once equality is chosen, hash and ordered collections have to agree
  with it. Deterministic *printing* is an independent choice. Unsorted
  output loses stable text, with no effect on EDN map or set equality.

**Decisions 16–17.** The default [registry](../umol-edn/src/config.rs)
is empty. S3b saved five allocations over each all-feature iterator run.
Enforcing a namespace adds a slash search on a user tag. Relaxing
it changes which names applications may claim. A custom built-in reader
that wants a typed value has to parse the supplied string again. Letting
it replace validation saves one conversion in that case, but registration
could then admit otherwise invalid data. Neither change helps ordinary
untagged records. The S3b Datalog sample took 0.1–0.2 µs longer
per batch, with no evidence isolating a single rule as the cause.

**Existing collection infrastructure.** [EdnMap::cmp](../umol-edn/src/collections.rs)
builds recursive sort keys for both maps, including their values, if
either has a structured key. Comparing two equal `{[:k] V}` maps requested
328,400 bytes in 2,054 allocations. With `{:k V}` it requested 128 bytes
in two allocations. Ordinary equality allocated nothing in either case.
This predates S3c. For single-entry maps, comparing the only pair directly
would preserve ordering. More generally, comparing sorted entry references
delays work on values but can repeat expensive comparisons on nested keys.
Ordinary hash lookup does not use this ordering.

### Serde and formatting

**Decision 18.** Using `{:Scalar 5}` gives data variants a default-readable
shape shared with native derives. A one-entry hash table is expensive for
a scalar. The [writer](../umol-edn/src/ser.rs) pays for it only when
building a tree, including for pretty output. In S5b, for 1,024 scalars,
retained tree size went from 102 to 444 KiB, tree construction from about
42 to 80 µs and pretty output from 82 to 160 µs. Compact output improved
from about 18 to 13 µs. For 64-integer payloads the same 342 KiB increase
was a much smaller fraction of the total.

Restoring unqualified variant tags would trade away default readability
under Decision 17. Changing the wire format buys little for compact
output. A small-map representation could preserve it but would affect
every map operation and potentially the size of every `Edn`. The
[Serde name contract](#serde-enum-representation) avoids rescanning
static names on every record. For 1,024 scalar variants the
[isolated name scans](274-edn-adversarial-review-2026-12-13.md#cost-of-validating-serde-names)
took 8.27 µs and compact output took 12.07 µs. These separate measurements
do not estimate the incremental cost of an integrated check.

One existing check has a similar tradeoff. [Display](../umol-edn/src/display.rs)
scans tag names again even for a tree just read from text. For a directly
constructed invalid name like `ex/ab'` this can make `to_string` panic.
The pretty printer writes a top-level tag name verbatim. Trusting the
name would avoid the rescan and the panic at the risk of emitting unreadable
text. The present check predates S2b and cannot guarantee readable output
for an openly constructed tree.

Two existing costs are independent of variant syntax.

- [Serde input](../umol-edn/src/de.rs) consumes a tree per form.
  Iteration bounds how many forms are live. `from_value_ref` clones
  the selected subtree. Converting the existing `V` to `Vec<Vec<i64>>`
  requested 278,432 bytes via `from_value_ref`, including a 196,608-byte
  clone. Native `from_edn` requested 81,824 bytes. Passing ownership to
  `serde::from_value` avoids the clone if the caller can give up the tree.
- The [pretty printer](../umol-edn/src/formatter.rs) creates temporary
  strings for scalars and inline sequence and set items. With a line
  width of 4,096, a vector of 1,024 ones produced exactly the same text
  through both formatters. Pretty output made 1,034 allocation requests
  against 10 for `Display`. Writing into the output buffer directly, as
  S5b already does for inline map entries, needs no rule change. Disabling
  sorting alone still collects map and set entries into vectors.

### Token rules, positions and nesting

These comparisons measure whole stages. The
[scanner](../umol-edn/src/parser.rs) changed together with the grammar.

| Decisions | Work on a successful read | Consequence of relaxing the rule |
| --- | --- | --- |
| 1–2, separators and comments | ASCII byte tests, Unicode classification on non-ASCII input, search for CR or LF in comments | ASCII-only separators reduce the accepted set. LF alone can hide the next form after a bare CR. Neither saves a pass over the input. |
| 3–5, quotes, numbers and characters | Check the next byte or scalar at a token boundary. Numbers are scanned and then converted. S2a reduced vector time by 19% and repeated native integer time by about 12.5%. | Accepting numeric prefixes can turn `[1e+]` into two values. Combining digit scanning with integer accumulation could save a pass over long numbers, at the cost of handling overflow and fallback to other numeric types. |
| 6–8, Unicode categories | Non-ASCII names use category tables. S2b added 32 KiB to the stripped reader. Datalog time fell 1.6–2.9% in the same change. | Restricting names to ASCII saves table space but excludes scientific and multilingual names. Loosening the category checks admits more characters. Neither has a demonstrated benefit to ASCII throughput. |
| 9–10, exact names and apostrophes | Borrow and compare the original spelling. Apostrophe exclusion is part of the character test. | Normalization would add work and merge distinct keys. Allowing apostrophes is an interoperability choice with no measured saving. |
| 11, escapes | Plain strings borrow. Escaped strings decode into owned storage. S2c reduced time for one escaped string by 42% in the tree and 54% on a fresh stream. | More escapes require more decoding cases. The capacity estimate scans ahead and raised requested bytes from 19,512 to 21,504 over 1,024 escaped strings. That is a buffer choice independent of the accepted escapes. |
| 20, depth | S1b grew the native reader from 48 to 64 bytes. Vector time rose 0.8–1.0% and Datalog iteration 1.7–2.3% with unchanged allocation counts. | Counting only some forms or resetting at a field boundary loses the bound on total recursion. A running depth counter suffices. Checking a whole field twice is unnecessary for this purpose. |
| 21, offsets | The cursor knows the input position. Derived fields retain a start offset with the slice. `EdnError::shift_offset` adjusts errors only on failure. | Dropping precise embedded locations would simplify conversion through a tree. Giving up byte offsets on ordinary parser errors would save no tree allocations. |

### Macro expansion and enum input

**Decision 22.** [edn!](../umol-edn-macros/src/lib.rs) builds generated
code and a second structural description of the literal at expansion.
This includes decoded strings, nested maps and sets, even for values
that will never be compared. It buys compile-time duplicate diagnostics
for reordered collections, equal list and vector keys and identifiers
that Rust has normalized. The extra structures live in the compiler.
At execution, the constructor borrows literals and checks the existing
insertion result for potential feature-dependent collisions.

The simplest alternative is to check every insertion at construction.
It removes the structural description and the duplicate implementation
of equality, but ordinary duplicates would panic at execution and discarded
forms would never run those checks. Building structural keys only where
comparison is possible preserves diagnostics with extra macro complexity.
No compile-time or binary-size comparison was made. Token consumption,
joint punctuation and the documented slash, sign and hyphen conventions
are independent of the duplicate strategy.

**Decisions 23–24.** Checking final field and variant names in the
[derives](../umol-edn-macros/src/lib.rs) costs expansion time once per
type. Removing it can let two fields overwrite one another or a variant
round-trip as a different variant. The three accepted unit spellings
add dispatch code. S4c measured 19.4 ns for the keyword case against
18.8–19.0 ns before, with no allocations for any simple unit spelling.
Restricting input to keywords breaks existing values. Removing the reparse
of rejected maps leaves all three valid spellings available.

## Initial cost estimates

These estimates preceded implementation. The stage comparisons and
[efficiency review](#efficiency-review) cover the resulting code.
The normal workspace build enables `macros` and `indexmap` on `umol-edn`. Serde,
timestamp and UUID support are optional. The `indexmap` feature supplies conversions.
`EdnMap` still uses `hashbrown`.

These were isolated release probes on Apple Silicon with Rust 1.99.1 at `0408bd76a`.
Each timing is a median of nine batches. Ranges span repeated runs. Allocation
probes separately counted requested heap bytes, excluding input construction.
Retained bytes measure the live result, peak bytes include temporary storage and
cumulative bytes count all requests. The costs cannot be added together or used
as performance thresholds for other inputs.

### Lexical rules

| Isolated change | Input | Current | Probe |
| --- | --- | ---: | ---: |
| Numeric boundary check | Vector of nine numbers | 451–453 ns | 465–469 ns |
| Unicode classification with an ASCII fast path | Twelve Datalog forms below, `read_all` | 5.85–5.90 µs | 5.94–6.01 µs |
| Same classifier | Vector containing an `AtomDefaults` map | 1.17 µs | 1.29 µs |

The tree reader probe used [unicode-general-category 1.1.0](https://docs.rs/unicode-general-category/1.1.0/unicode_general_category/)
as an example. The stripped executable grew by about 48 KiB. Consulting the tables
for ASCII too cost 5–9% on the Datalog sample, against about 2% with the fast path.
This isolates classification from the other grammar changes. Decisions 6–9 allow
borrowed identifiers without normalization. The other separator, comment, delimiter,
apostrophe and escape rules in Decisions 1–5 and 10–11 need only scanning or local
checks. Keep unescaped strings borrowed.

### Built-in tag costs

Parsing 1,024 timestamps with nine fractional digits and a numeric offset took
22 µs with Chrono 0.4.44, 77 µs with Jiff 1.1.1 without defaults and 37 µs with
only Jiff's `perf-inline` enabled. None allocated. These timings exclude additional
EDN syntax checks. In a small stripped parser executable, Jiff added about 168 KiB
over Chrono and `perf-inline` added another 1 KiB. Prefer `perf-inline` with defaults
disabled for Decision 13.

Decision 15 affects hashing, equality, membership and the ordering used to print
maps and sets. Sorting 1,024 shuffled timestamp strings with minimal Jiff took
1.72 ms when 11,081 comparisons caused 22,162 parses. Parsing once per sort key
took 96 µs and raised peak heap by 8 KiB. With `perf-inline`, the corresponding
times were 808 µs and 56 µs. Sorting already parsed timestamps took 15 µs.
This isolates key comparison from parsing an EDN collection. Keep conversion
work local to built-in tags. Check any storage change against the measured
48-byte `Edn` and 16-byte `Timestamp`. Canonical UUID strings allow comparison
without allocating a lowercase copy. Decisions 12, 14, 16 and 17 need no second
registry lookup or repeated validation of the same payload.

### Serde enum costs

Decision 18 adds two input bytes per data-carrying variant in the scalar example.
Both measurements used the same permissive configuration to read a vector of
1,024 values into a tree. They compare the two EDN shapes directly.

| Element | Input bytes | Parse time | Allocations | Retained heap |
| --- | ---: | ---: | ---: | ---: |
| `#Circle 5` | 10,241 | 79 µs | 1,033 | 96 KiB |
| `{:Circle 5}` | 12,289 | 137–142 µs | 1,033 | 444 KiB |

The first hash table allocation costs 348 bytes more than the boxed payload.
The same difference held for tuple, record and vector payloads. With 64-element
vectors, retained heap grew from 3,168 to 3,516 KiB and time from 1.87 to 1.93 ms.
The cost buys the agreed default round trip and matches the native representation.
Direct compact output can write delimiters without constructing a map.

### Duplicates and derived readers

Using the insertion result in the tree parser reduced the time to read a map of
1,024 distinct keyword keys from 91 to 85 µs. Set insertion already reports
whether the member was new. Neither check requires another collection.

The original Decisions 19 and 23 required checking ignored entries. A
reader probe used a single known integer field and 1,024 distinct ignored
keyword keys.

| Treatment of ignored keys | Time | Peak heap |
| --- | ---: | ---: |
| Current, unchecked | 52 µs | 0 |
| Track keyword names | 74 µs | 75 KiB |
| Track general EDN keys | 85 µs | 147 KiB |

The keyword experiment cannot cover arbitrary keys. Exact tracking must also
recognize equivalent structured keys. With only the recognized field, all
three paths took 92–94 ns and allocated nothing.

The release probe confirmed the [existing reader costs](#generated-reader-timings).
The generated `AtomDefaults` path made zero allocations against 16 via the tree.
Of those 16, 13 occurred in conversion, including tracking consumed field names.
Skipping or discarding the vector of 1,024 rows requested 294,720 bytes each.
The cost of reading a field twice predates the decisions. Preserve the benefit
for small records when addressing large fields.

Decisions 20 and 21 require depth and source position during reading. Neither
requires storing locations on every value. Decision 22 allows most token checks
at expansion time. Decision 24 leaves the canonical keyword path intact.

## S0c release baseline

These measurements use the library at `33dd2085f`, Rust 1.99.1 on Apple Silicon
and the optimized bench profile. Ranges span the rounded central estimates from
two Criterion runs. Each timing includes processing the complete input and
dropping the result. The [timing benchmarks](../umol-edn/benches/parsing.rs)
check comparable outputs first. The [allocation benchmark](../umol-edn/benches/memory.rs)
runs separately after warmup. Requested bytes count every allocation and the full
new size on reallocation. Peak and retained bytes measure live heap above the
starting level, at the high point and immediately before dropping the result.
Input construction is excluded. The benchmark checks that dropping the result
restores the starting level. Run each timing command twice.

```bash
args=(--warm-up-time 0.3 --measurement-time 1 --sample-size 30 --nresamples 10000 --noplot --discard-baseline)
cargo bench --locked -p umol-edn --all-features --bench parsing -- \
  '^(conformance|tagged_keys|enum_shapes|deserialize|serialize|stream_throughput)/' "${args[@]}"
cargo bench --locked -p umol-graph-ir --bench parsing -- edn_defaults "${args[@]}"
cargo bench --locked -p umol-edn --all-features --bench memory
```

### Reading and uniqueness

The [Datalog input](../umol-edn/benches/datalog.edn) contains the twelve S0a forms.
The ASCII input contains 1,024 keywords. Iteration drops each value as it goes.
Both map policies read the same 1,025 distinct keys. The rejection case appends
a second `:n` and checks its byte offset. The vector contains 1,024 rows of
`[1 2 3]`. Discard reads `#_` and the vector followed by `nil`.

| Input and operation | Time | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: |
| Datalog, `read_all` | 5.81–5.86 µs | 15,276 | 13,548 | 13,548 |
| Datalog, `Reader` | 5.80–5.91 µs | 14,100 | 1,896 | 0 |
| ASCII, `read_all` | 31.9 µs | 98,112 | 49,152 | 49,152 |
| ASCII, `Reader` | 32.0–32.2 µs | 168 | 168 | 0 |
| Map, duplicate check | 93.7–93.8 µs | 397,004 | 298,000 | 198,664 |
| Map, `LastWins` | 86.2–87.0 µs | 397,004 | 298,000 | 198,664 |
| Map, reject last key | 93.8–96.0 µs | 397,004 | 298,000 | 0 |
| Vector, build tree | 124–125 µs | 294,720 | 245,760 | 245,760 |
| Vector, skip | 121–123 µs | 294,720 | 245,760 | 0 |
| Vector, take source slice | 122–125 µs | 294,720 | 245,760 | 0 |
| Vector, discard | 122–123 µs | 294,720 | 245,760 | 0 |

### Native conversions

Each pair gives `read_string` followed by `from_edn` first and the generated
`from_edn_str` second. Both must reproduce the original value. The ignored fields
are the 1,024 extra entries from the duplicate check. The last three inputs come
from the [graph-IR benchmark](../umol-graph-ir/benches/parsing.rs), with
`macros,indexmap` on EDN. A temporary optimized consumer linked the same two
crate artifacts and applied the allocation benchmark's allocator and `measure`
to those two calls on the same `to_edn().to_string()` inputs.

| Input | Tree / generated time | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: |
| `{:n 3}` | 212 / 84 ns | 505 / 0 | 505 / 0 | 0 / 0 |
| Same with ignored fields | 93.2–95.3 / 48.8–49.0 µs | 448,213 / 0 | 298,000 / 0 | 0 / 0 |
| Vector in a `:rows` field | 145–146 / 265 µs | 377,052 / 671,264 | 303,612 / 303,104 | 57,344 / 57,344 |
| `IsotopeDefault::Natural` | 34 / 17–19 ns | 0 / 0 | 0 / 0 | 0 / 0 |
| `AtomDefaults::concrete()` | 1.87 / 0.84–0.94 µs | 3,306 / 0 | 2,344 / 0 | 0 / 0 |
| `MoleculeDefaults::concrete()` | 5.18–5.64 / 4.15 µs | 9,062 / 4,712 | 5,674 / 2,344 | 0 / 0 |

At S0c the generated reader was faster for all three configurations. For
the nested rows it read the field twice and requested 78% more heap for
the same result. It skipped ignored fields without checking their keys
for duplicates.

### Tags and enum representations

Chrono conversion covers 1,024 shuffled RFC 3339 strings with nine fractional
digits and a numeric offset. Each tagged map contains 1,024 keys. Lookup uses
independently parsed keys. Display includes ordering and text output. The enum
cases parse vectors of 1,024 tags or single-entry maps with identical `Circle`
payloads under the same permissive configuration. They measure tree construction.

| Operation | Time | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: |
| Timestamp conversion | 21.9–22.0 µs | 0 | 0 | 0 |
| `#inst` map, parse | 191–195 µs | 446,156 | 341,056 | 247,816 |
| `#inst` map, lookup | 22.6–23.2 µs | 0 | 0 | 0 |
| `#inst` map, display | 379–381 µs | 163,832 | 81,920 | 65,536 |
| `#uuid` map, parse | 192–194 µs | 446,156 | 341,056 | 247,816 |
| `#uuid` map, lookup | 23.4–23.8 µs | 0 | 0 | 0 |
| `#uuid` map, display | 371–376 µs | 163,832 | 81,920 | 65,536 |
| `#Circle 5` | 74–75 µs | 147,264 | 98,304 | 98,304 |
| `{:Circle 5}` | 136–138 µs | 503,616 | 454,656 | 454,656 |
| Tag, 64 integers | 1.82–1.86 ms | 6,242,112 | 3,244,032 | 3,244,032 |
| Map, 64 integers | 1.93–1.98 ms | 6,598,464 | 3,600,384 | 3,600,384 |

### Serde

The small molecule has two atoms and one bond. Conversion alone takes
270–278 ns with the input tree cloned outside the timed batch. The memory runs
include building the consumed tree. Both full deserialization paths requested
1,366 bytes and retained 394. Peak varied by six bytes across runs. The last two
rows consume and drop 1,000 records.

| Operation | Time | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: |
| `read_string` | 374 ns | 972 | 972 | 972 |
| `serde::from_str` | 580–582 ns | 1,366 | 1,070–1,076 | 394 |
| `read_string` then `serde::from_value` | 571–605 ns | 1,366 | 1,070–1,076 | 394 |
| Direct text, `serde::to_string` | 170–175 ns | 136 | 80 | 64 |
| Owned tree, `serde::to_value` | 313–316 ns | 704 | 704 | 704 |
| Serde iterator | 564–566 µs | 1,366,168 | 1,244 | 0 |
| `read_all` then `serde::from_value` | 629–638 µs | 1,464,112 | 1,021,256 | 0 |

## Datalog examples

The sample draws on [Datomic queries and rules](https://docs.datomic.com/query/query-data-reference.html),
[pull patterns](https://docs.datomic.com/query/query-pull.html),
[transactions](https://docs.datomic.com/transactions/transaction-data-reference.html),
[DataScript query tests](https://github.com/tonsky/datascript/blob/master/test/datascript/test/query.cljc)
and [XTDB 1.x queries](https://v1-docs.xtdb.com/language-reference/1.24.3/datalog-queries/).
Use the query data itself. The leading quote in a Clojure call belongs to the host language.

All twelve forms parsed and round-tripped through compact and pretty text with default and
all features. The sample covers vector and map queries, the four find shapes, source and
rule inputs, bindings, predicates, aggregates, recursive rules, pull, transaction data,
result sets and an instant. These are EDN examples. No database executed the queries.

```clojure
[:find ?e :where [?e :artist/name "The Beatles"]]
[:find (count ?e) . :in $ % :where (known ?e) (not-join [?e] [?e :artist/alias _])]
[:find [?id ...] :in $ [?id ...] :where [?id :age _]]
[:find [?n ?a] :in $db [[?e ?a]] :where [$db ?e :person/name ?n] [(>= ?a 18)]]
[:find (pull ?e [* {:person/_parent ...}]) :where [?e :person/name _]]
[[(ancestor ?x ?y) [?x :parent ?y]]
 [(ancestor ?x ?y) [?x :parent ?z] (ancestor ?z ?y)]]
{:find [?e] :in [$ ?attr ?value] :where [[?e ?attr ?value]]}
{:find [n] :where [[p :last-name n]]}
{:find [(/ total (count e))] :where [[e :cost total]]}
[[:db/add "r" :artist/name "River"]]
#{[1 "A"] [2 "B"]}
[:find ?e :in $ :where [?e :event/start ?d] [(< ?d #inst "2020-12-31T00:00:00Z")]]
```

## Literal macro

**Decision 22. Keep the bare-token `edn!` constructor.** Its purpose is to write
EDN values directly in Rust and generate constructors at compile time. Fix the
cases the existing procedural macro can resolve and document the conventions
required by Rust tokenization. Keep this work within the existing macro crate.

The initial comparison of the [literal macro](../umol-edn-macros/src/lib.rs)
and the text reader gave the following results.

| Input | `edn!` | `read_string` |
| --- | --- | --- |
| `[?id ...]` | `[?id . . .]` | `[?id ...]` |
| `[(>= ?a 18)]` | `[(> = ?a 18)]` | `[(>= ?a 18)]` |
| `[?e :artist/first-name ?name]` | `[?e :artist/first -name ?name]` | `[?e :artist/first-name ?name]` |
| `[a / b]` | `[a/b]` | `[a / b]` |
| `[+ 1 2]` | `[1 2]` | `[+ 1 2]` |
| `1 2` | `1` | `TrailingContent` |
| `{:x 1 :x 2}` | `{:x 2}` | `DuplicateKey` |

### Fixes within the existing macro

- Require exactly one surviving form and consume all tokens. Diagnose `edn!(1 2)`
  and the incomplete discard in `edn!(1 #_)`. Accept a complete final discard,
  including `edn!([1 #_ 2])`.
- Use [Rust punctuation spacing](https://doc.rust-lang.org/proc_macro/enum.Spacing.html)
  to distinguish `...` from `. . .` and `>=` from `> =`. Tests should check the
  number and spelling of symbols and the actual list and vector variants.
- Reject token and syntax errors such as `edn!(:0)` at expansion.
- For every map or set constructed by `edn!`, use the result of insertion
  to detect duplicates. Panic with the collection kind and entry number.
  This uses the consuming crate's equality for normalized Rust names,
  equal sequences and feature-dependent tags alike. Discarded forms must
  parse at expansion, but no insertion runs inside them.

### Rust token conventions and limits

The [namespace test](../umol-edn/tests/macros.rs) explicitly treats `ns / name`
as one qualified symbol. Preserve that convention. Rust supplies the same token
kinds and punctuation spacing for `a/b` and `a / b`, for `+1` and `+ 1`, and for
`first-name` and `first -name`. Read the sign as part of the number and the
hyphen between identifiers as part of the name, so `:artist/first-name`
works directly. Use commas for separate forms, as in `[a, /, b]`, `[+, 1 2]`
or `[first, -name]`. Rust also supplies identifiers after NFC normalization.
Rust documents [source text recovery](https://doc.rust-lang.org/proc_macro/struct.Span.html#method.source_text)
as best effort for diagnostics. Use `read_string` for EDN source whose exact
spacing or identifier spelling carries meaning.

## Documentation

Section 17 of the crate specification groups explicit rules, local clarifications, Rust
conversion policy and known deviations together. Upstream already covers `/` as a symbol,
integer leading zeros, key uniqueness and instant equality. Duplicate handling is a separate
reader policy. The current [Clojure EDN reader](https://github.com/clojure/clojure/blob/master/src/jvm/clojure/lang/EdnReader.java)
uses [duplicate checking](https://github.com/clojure/clojure/blob/master/src/jvm/clojure/lang/RT.java).
The crate uses `hashbrown` collections. The [README](../umol-edn/README.md) describes
obsolete serde imports and tree-free serde conversion. The macro fallback claim
was removed in S5c. At `69dc5a912`, default-feature rustdoc reported 17 unresolved
links to optional serde and bignum exports with warnings denied.

## Implementation plan

Keep the specification, code and tests for each rule together. Work in
`umol-edn` unless another crate is named. Decision numbers refer to the sections
above. Every subitem includes the indicated tests and any affected callers.
**Additive** stays green. **Breaking** can go red during the edit and must be
green with its migrations in the same stage. Each stage ends with passing tests.
Review new public signatures, public signature changes and unresolved design
decisions together before the affected edits. Follow the repository rules
for internal helpers and track open findings in this worklist.

### Contracts across stages

- The wire format lives in [edn-spec.md](../umol-edn/spec/edn-spec.md). Separate
  upstream rules, local clarifications, optional extensions, Rust conversions and
  known limitations. Keep the molecular DSL and database semantics outside it.
- Check single-form, multi-form and iterator results against independent expected
  values. Compare the native `EdnStreamDeserializer` primitives on their supported
  inputs. The namesake under `serde` iterates through `Reader` and converts trees.
  Neither successful skipping nor round-trip equality proves the right shape.
  Match list and vector variants, names, original tag payloads and borrowed strings
  explicitly where equality hides the distinction.
- Compare [FromEdn::from_edn_str](../umol-edn/src/traits.rs) to `read_string`
  followed by `from_edn` on well-formed input. Both must produce identical
  values, except that Decision 27 leaves the surviving value unspecified
  when converted map keys collide.
  A successful read consumes exactly one complete form, allowing
  trailing separators, comments and discards. A failure can stop immediately.
  Test the relevant error and position on each path independently. Apply
  Decisions 19, 21, 23 and 26 to ignored fields and tree conversions.
- `Edn` remains openly constructible. `Edn::Tagged`, custom reader output,
  `EdnTagged` conversions and `DynEdn::new` can supply payloads a text reader
  would reject. Parsing validates input. Ownership conversion preserves values.
  Equality, ordering, hashing and lookup must remain total and consistent even
  for manually constructed values. No direct Python EDN API is required.

### S0 — Fixtures and measurements

- **S0a · Additive** [dep: none] **Completed.** [Datalog tests](../umol-edn/tests/datalog.rs)
  retain the twelve [forms](#datalog-examples) and their sources. The default build
  checks explicit trees, list and vector distinctions, borrowed strings, the instant
  payload, compact and pretty round trips, multi-form reading, iteration and source
  slices. With `serde`, the same forms exercise `DynEdn` conversion, iteration and
  both output formats.
- **S0b · Additive** [dep: none] **Completed.** The default-build
  [whitespace tests](../umol-edn/tests/whitespace.rs) exercise all 26 separators
  in collections, map pairs, tags, discards, literals and multi-form input.
  U+001C, U+200B and U+FEFF remain valid character data and fail as separators.
  The [property tests](../umol-edn/tests/property.rs) retain the integer-vector
  law and independently vary runs in a map containing a string and a tagged
  character, with 1,000 cases per property. S1a covers trailing iterator input.
  S2c covers compact serde character output for all 26 separators.
- **S0c · Additive** [dep: S0a] **Completed.** The [release baseline](#s0c-release-baseline)
  records timings, requested bytes, peak and retained heap for the reader,
  native conversions, tagged keys, enum shapes and serde. The benchmarks check
  equivalent results before timing and separate direct output, tree construction,
  conversion and iteration. Graph-IR configurations run in the consumer crate.

### S1 — Form boundaries and source positions

- **S1a · Breaking** [dep: S0b, S0c] **Completed.** The [tree reader](../umol-edn/src/parser.rs)
  and [native stream](../umol-edn/src/streaming.rs) share the separator and
  comment scan. CR, LF and CRLF end comments. NEL, U+2028 and U+2029 leave them
  in effect. Strict trailing checks, `read_all`, `Reader`, native skips and
  serde iteration retain the original byte positions (Decisions 1, 2 and 21).
  [Boundary tests](../umol-edn/tests/whitespace.rs) cover all 26 separators,
  empty input, comments, discards and one terminal parse error per iterator.
  All paths now locate EOF at byte 9 for `"é" #_ [`. Winnow treats `&str`
  as complete input. The `Incomplete` fallback uses the input length, tested
  separately from actual EOF in strings, escapes and other incomplete forms.
- **S1b · Breaking** [dep: S1a] **Completed.** `ParseContext` carries the
  configuration and depth into each form. The native stream counts consumed
  delimiters and passes the enclosing depth into skips and slices. Each
  collection, tag or discard counts once until it finishes (Decisions 20–21).
  [Depth tests](../umol-edn/tests/depth.rs) cover mixed nesting at 128,
  the opening byte at 129, nested and trailing discards and 20,000 sibling
  discards. The S1a boundary tests cover a dangling `#_` and byte 9 for
  `"é" #_ [`. S3 separates built-in validation from callbacks. S4 covers
  descent through derived fields.

  The native stream grew from 48 to 64 bytes on Apple Silicon. Its context
  uses `AssertUnwindSafe` to preserve the stream's unwind traits. This relies
  on the absence of user callbacks in the shared default registry. Custom
  registries have no such guarantee.

  All 47 warmed allocation cases matched S1a in request count, requested
  bytes and retained bytes. A temporary probe compared S1a (`ef56f85c0`)
  and S1b in one process on the S0c inputs with all features. Two runs of
  32 pairs alternated the order of the parsers. The median increase in time
  within each run's pairs was 0.8–1.0% for vector tree construction and
  1.7–2.3% for Datalog iteration.
- **S1c · Breaking** [dep: S1a] **Completed.** The [native stream](../umol-edn/src/streaming.rs)
  skips separators, comments and discards before recording the opening quote
  for `read_subgrammar` and `read_subgrammar_all` (Decision 21). Tests check
  the exact `DeError::Subgrammar` grammar, message and path with multibyte
  prefixes and escaped text. Invalid EDN retains its own parse error.
  A probe of all six graph-IR callers covered all 26 separators. For
  `{:qty "C#z"}`, reading the atom on the original stream reports `@6`.
  A derived field still reports `@0` relative to its slice. S4a covers that
  boundary.

### S2 — Tokens and output

- **S2a · Breaking** [dep: S1a] **Completed.** The [tree reader](../umol-edn/src/parser.rs)
  and the native stream's `read_i64` share a number scanner. It checks the integer
  part before the fraction, exponent or suffix and the complete spelling before
  feature support. Numbers and all three character forms use the same token
  boundaries (Decisions 3–5). [Token tests](../umol-edn/tests/tokens.rs) check
  adjacency, signed zero, suffixes and UTF-8 offsets at top level and in
  vectors. Both iterators reject malformed tokens before yielding a prefix.
  The S1b sibling fixture now separates `2` from the next `#_`, preserving
  all 20,000 discards.

  Temporary probes checked 52,782 short numeric spellings against an independent
  grammar with and without `bignum`, all Unicode scalars as characters and
  as possible token boundaries, and all 65,536 four-digit character escapes.

  Two all-feature runs compared S1c (`1d33c2b5b`) and S2a in one process,
  alternating the order over 32 pairs per input. The median decrease
  within each run's pairs was 19% for the S0c vector tree and about 12.5%
  for 1,024 calls to `read_i64` on repetitions of `1 2 3 -7 0 368 8877 11`.
  For a single `+12345` followed by a space, the median change ranged
  from −5.5% to +2.3%. All 47 allocation cases matched S1b in request count,
  requested bytes and retained bytes. Peak live bytes varied by up to six.
- **S2b · Breaking** [dep: S2a] **Completed.** The [tree reader](../umol-edn/src/parser.rs),
  [native keyword reader](../umol-edn/src/streaming.rs) and [tag formatter](../umol-edn/src/display.rs)
  share one scanner (Decisions 6–10). It checks both components, borrows
  the original spelling and skips category lookup for ASCII. Identifier
  errors point to the start of the name, after any `:` or `#`.
  [Token tests](../umol-edn/tests/tokens.rs) cover the grammar, exact lookup,
  hashing and round trips. The [property tests](../umol-edn/tests/property.rs)
  generate Unicode names in both parts of qualified identifiers.

  `unicode-properties` 0.1.5 with only `general-category` enabled supplies the
  [Unicode 18.0 data](https://www.unicode.org/Public/18.0.0/ucd/extracted/DerivedGeneralCategory.txt)
  on Rust 1.87.0 and 1.99.1. Temporary probes checked every non-ASCII scalar
  in eleven identifier positions and 23,602 short ASCII spellings. Both
  graph-IR readers preserved distinct atom IDs and the bond between them
  for four pairs, including the two spellings of `café`.

  Direct construction still permits invalid tag names. For example, given
  `Edn::Tagged` with the name `ex/ab'`, `Display` returns `fmt::Error` and
  `to_string` panics. The [pretty printer](../umol-edn/src/formatter.rs)
  emits the name verbatim. The text reader rejects it.

  A stripped `read_all` executable grew by 32 KiB relative to S2a (`7644d269c`).
  All 47 allocation cases matched in request count, requested bytes and
  retained bytes. Peak live bytes varied by up to six. Two all-feature
  executables each compared both revisions in two runs of 32 alternating
  pairs per input. Median time for `read_all` fell by 1.6–2.9% on the S0c
  Datalog sample. The effect on `read_keyword_name` for 1,024 ASCII keywords
  varied with the executable, from a 2.4% to a 16.5% decrease. The executable
  that also measured `FromEdn` derives took about 6% less time to read the
  map with 1,024 ignored fields through `from_edn_str`.
- **S2c · Breaking** [dep: S2a] **Completed.** The [tree reader](../umol-edn/src/parser.rs)
  and [native stream](../umol-edn/src/streaming.rs) share one string scanner.
  It borrows plain strings and decodes the five escapes from Decision 11.
  An invalid escape points to the backslash. A final backslash without a
  following character reports the end of input. The [token tests](../umol-edn/tests/tokens.rs)
  distinguish `"é"`, `"\\u00E9"`, `"\u00E9"` and the character `\u00E9`.
  Compact serde and `Display` share character formatting. The [separator tests](../umol-edn/tests/whitespace.rs)
  check the spelling of all 26 separators as characters and in strings.
  The pretty printer counts literal backspace and form feed as one byte each.

  Temporary probes checked every Unicode scalar as a character, in a string
  and after a backslash in a string. All 65,536 four-digit hex sequences
  failed as string escapes. As character literals, only the 2,048 surrogates
  failed. The tree and native readers agreed with an independent decoder on
  1,111,111 short inputs. The molecule, reaction and reaction span readers
  agreed with tree parsing on malformed escapes in atom strings and discards.

  Two all-feature runs compared S2b (`01c6fd50c`) and S2c in 32 alternating
  pairs per input. On the [escaped string](../umol-edn/benches/parsing.rs)
  `"line\nwith\ttabs\\path"`, median time fell by 42% for `reader::read_string` and
  54% for a fresh native reader. Compact serde output for `λ` took about
  0.8 ns longer. All 47 S0c cases matched S2b in allocation count, requested
  and retained bytes. Peak live bytes varied by up to six.

  Reading 1,024 copies of that string on one native stream took 5–11% less
  time. Removing the scratch buffer cut peak live bytes from 51 to 21 and
  requests from 1,027 to 1,024. Estimating capacity up to the next quote
  raised cumulative requested bytes from 19,512 to 21,504.

### S3 — Built-ins, equality and duplicate input

- **S3a · Breaking** [dep: S2b, S2c] **Completed.** The optional `jiff`
  feature replaces `chrono`. The [default reader](../umol-edn/src/tags.rs)
  checks RFC 3339 spelling, delegates timestamp semantics to Jiff and retains
  the original string. The [tag tests](../umol-edn/tests/tags.rs) run with
  and without Jiff and also exercise serde when enabled. A [property test](../umol-edn/tests/property.rs)
  samples the full range of `Timestamp`, checking the UTC year limit and
  round-tripping representable instants through EDN at nanosecond precision.

  A temporary probe compared 166,168 spellings with a separate check of
  RFC 3339 syntax and Jiff's timestamp parser. All agreed. A second check
  covered 518,403 instants around the start of year `0000`.

  On the [S0c input](#tags-and-enum-representations), Jiff 1.1.1 with defaults
  off took 63.9–64.4 µs to parse 1,024 timestamps in isolation. Enabling only
  `perf-inline` reduced that to 37.6 µs. The [Criterion benchmark](../umol-edn/benches/parsing.rs)
  took 36.7–36.9 µs with this feature and 21.9 µs with Chrono at S2c
  (`67a39761e`). Parsing the full `#inst` map took 186–189 µs, up from
  170 µs at S2c. Parsing the timestamps alone allocated nothing with
  either library. All 47 S0c cases matched S2c in allocation count,
  requested and retained bytes. Peak live bytes varied by up to six.
  A stripped `reader::read_all` executable grew by 170 KiB with the
  migration and stayed the same size with both features off.
- **S3b · Breaking** [dep: S1b, S3a] **Completed.** The [parser](../umol-edn/src/parser.rs)
  requires a string for both built-ins. It checks the decoded text once
  when the corresponding feature is enabled, before the single reader
  lookup (Decisions 12, 16 and 17). `InvalidInst` and `InvalidUuid` locate
  the payload in the original input (Decision 21). [TagReaders](../umol-edn/src/config.rs)
  starts empty in every build. `TagReaders::get` exposes only explicitly
  registered readers. Registration leaves the namespace rule in force.
  A discard uses an empty registry and retains the other parse settings.

  The [tag tests](../umol-edn/tests/tags.rs) check default, empty and
  overridden registries, qualified and permissive tags, exact errors,
  borrowed payloads and callback counts across nested discards. A temporary
  probe checked 29,019 UUID inputs against the five hexadecimal groups in
  [RFC 9562](https://www.rfc-editor.org/rfc/rfc9562#section-4). Live,
  discarded, skipped and sliced forms agreed on all 2,127 accepted and
  26,892 rejected inputs. In 72 comparisons with tree conversion, the
  molecule, reaction and reaction span readers agreed on values, errors
  and byte offsets for discards containing tags.

  Compared with S3a (`4cd001e52`), each all-feature S0c iterator case
  made five fewer allocations and requested 168 fewer bytes. Iterating
  over 1,024 ASCII keywords now allocates nothing. The other 44 cases
  matched in requests and requested bytes. Retained bytes matched in all
  47 cases. Two runs alternating 32 pairs per input measured a 4.7–5.2%
  median decrease for the 1,024-key UUID map and less than 1% change for
  instants. Reading the twelve Datalog forms took 2.4–2.8% longer, about
  0.1–0.2 µs per batch. Vectors of 1,024 short strings and keywords
  took 3% and 4–5% longer respectively in these runs. The integer vector
  result changed direction in a separate build.
- **S3c · Breaking** [dep: S3b] **Completed.** `Edn`, `DynEdn`, borrowed
  lookups and nested collection ordering follow Decision 15. The
  [tag key](../umol-edn/src/tags.rs) interprets valid strings with the
  corresponding feature enabled. Other payloads compare structurally.
  Within the same tag, interpreted values sort before malformed payloads
  constructed in Rust. Two spellings of the same instant therefore compare
  identically to a malformed string even when it falls between them lexically.
  The [tag tests](../umol-edn/tests/tags.rs) cover both features independently,
  hashing, membership, lookup and original spellings in sorted output.
  A [property test](../umol-edn/tests/property.rs) varies the offset and
  compares both spellings to a third instant.

  The [parser](../umol-edn/src/parser.rs) now detects duplicate keys from
  the map insertion result, bringing that part of S3d forward. This saves
  a hash lookup per entry. Both formatters use `collections::sort_by_edn`.
  When a map key or set member has an enabled built-in tag, the sort
  computes each key once. Other collections keep the ordinary sort.
  Hashing still interprets the stored string on demand. Matching strings
  need no conversion for equality. `Edn` stores no additional state.

  Two all-feature [benchmark](../umol-edn/benches/parsing.rs) runs per build
  on the 1,024-key maps gave the following times in µs. The S3c rows show
  the effect of the insertion and sorting changes. Lookup visits every key
  using its original spelling. Display includes sorting.

  | Key | Build | Parse | Lookup | Display |
  | --- | --- | ---: | ---: | ---: |
  | `#inst` | S3b (`ae484a9da`) | 185–187 | 30 | 377 |
  | `#inst` | S3c before | 333–335 | 62–64 | 1,234–1,240 |
  | `#inst` | S3c after | 277–290 | 63 | 371 |
  | `#uuid` | S3b | 160–161 | 31 | 369–376 |
  | `#uuid` | S3c before | 253–256 | 47 | 873–892 |
  | `#uuid` | S3c after | 214–217 | 47 | 366–369 |

  Reading the 1,025-entry keyword map took 71–72 µs, down from 78–79 µs.
  Sorting either tagged map requested 32 KiB more temporary storage.
  Peak live bytes stayed at 80 KiB for both display cases. Allocation
  counts and retained bytes matched across all 47 S0c cases.
- **S3d · Breaking** [dep: S3c] **Completed.** The [set parser](../umol-edn/src/parser.rs)
  reports `DuplicateSetMember` at the first byte of the repeated form when
  insertion returns `false` (Decision 19). This requires no second lookup.
  `DuplicateKey` and `LastWins` remain specific to maps. Ordinary collection
  insertion is unchanged.

  The [conformance tests](../umol-edn/tests/conformance.rs) check both
  policies. A [property test](../umol-edn/tests/property.rs) repeats a
  generated value as a map key and a set member and checks both byte offsets
  across runs of whitespace and commas. The [derive tests](../umol-edn/tests/derives.rs)
  cover duplicates inside known and ignored fields. Duplicate keys in the
  enclosing struct map remain in S4b.

  In a temporary probe the tree, iterator, native and serde readers agreed
  on all 84 sets. They rejected 42 duplicate pairs at the expected offsets
  and retained both values in the other 42. The tree and streaming paths
  for molecules, reactions and reaction spans agreed on all 63 cases with
  discarded sets, including 45 duplicate errors. Two all-feature runs of
  the [50-keyword set benchmark](../umol-edn/benches/parsing.rs) took
  2.35–2.37 µs after the change and 2.47 µs before it.

### S4 — Native derives and consumers

- **S4a · Breaking** [dep: S1c, S3d] **Completed.** The [native derive](../umol-edn-macros/src/derive_from_edn.rs)
  checks field slices on the enclosing stream, including skipped values,
  while the outer containers count toward the depth limit (Decisions 20–21).
  It checks the closing delimiters and trailing input before converting the
  borrowed slices in declaration order. [EdnError::shift_offset](../umol-edn/src/error.rs)
  adds the slice's starting byte to parse offsets and embedded grammar
  locations. The [derive tests](../umol-edn/tests/derives.rs) check borrowing,
  `@6` in `{:qty "oops"}`, nested variants and `InvalidEscape` at byte 16
  in `{:n [] :text "é\u0041"}` even though `:n` expects an integer.

  A repeated known key now fails at the second key after its value parses.
  Tuple elements use their own text readers to retain source positions.
  To keep `{:color [1 "red"]}` and `{:item [1 {:n 3 5 8}]}` readable, S4a
  also covers string names for unit variants and non-keyword keys in
  lenient records. The first non-keyword key initializes a set for duplicate
  detection under EDN equality. Each such key currently parses twice.
  Strict fields and duplicate ignored keywords remain in S4b. Unit map
  forms remain in S4c.

  Temporary downstream checks covered all 26 separators and all six forms
  that count toward the limit. Both paths accepted 936 forms at depth 128
  and rejected 936 at the first byte of level 129. With nested records,
  separators and trailing input the readers agreed on 1,092 values and
  5,772 errors. Across six graph IR string readers, 468 failures located
  the opening quote and 468 malformed trailing discards took precedence
  over conversion errors. A separate compile check verified that fields
  can share names with the derive's local bindings in structs and named
  variants.

  Two [benchmark](../umol-edn/benches/parsing.rs) runs per build compared
  S3d (`69dc5a912`) with S4a. The one-field record went from 65 ns to
  69–70 ns. With 1,024 ignored keywords it went from 38.7–39.0 µs to
  38.3–38.4 µs. The 1,024-row field took 209–211 µs and 209–210 µs.
  Reading [AtomDefaults and MoleculeDefaults](../umol-graph-ir/benches/parsing.rs)
  went from 952–954 ns to 1,015–1,032 ns and from 4.31–4.34 µs to
  4.52–4.57 µs respectively. Request counts, requested bytes and retained
  bytes matched in all 47 allocation cases. The one-field record and
  the record with ignored keywords still allocated nothing.
- **S4b · Breaking** [dep: S4a] **Completed.** The [native derive](../umol-edn-macros/src/derive_from_edn.rs)
  matches struct and named variant fields by keyword (Decisions 19, 23).
  Field slots track presence independently of the decoded value. The first
  unrecognized key creates an `EdnSet` for all such keys, including skipped
  fields. A repeated key fails at its second occurrence after its value
  parses. Non-keyword keys still parse twice.

  With `deny_unknown_fields`, both readers report the least unrecognized
  key in `Edn` order after field conversion. This keeps the error independent
  of map iteration order. [EdnMapHelper](../umol-edn/src/collections.rs)
  borrows the keys it consumes. Its `finalize` now rejects non-keywords too.
  [EditHandleDsl](../umol-graph-ir/src/dsl/edit.rs) uses that check and
  reports `UnknownField` for an extra string key.

  The [derive tests](../umol-edn/tests/derives.rs) cover optional, renamed,
  skipped and defaulted fields, equal sequences, maps, sets and built-in
  tags. A downstream check across all 26 separators matched 2,340 duplicate
  offsets, 2,340 invalid escape offsets, 312 lenient values and 312 strict
  errors against explicit expectations through both readers.

  A struct declaring `a` and `#[edn(rename = "a")] second` exposed a
  separate ambiguity. The tree reader filled both fields, the text reader
  reported `MissingField` and [ToEdn](../umol-edn-macros/src/derive_to_edn.rs)
  overwrote the first value. Both derives now [check field keys](../umol-edn-macros/src/lib.rs)
  at compile time. A downstream build verified all six diagnostics at the
  second field, including a Unicode rename.

  Two [benchmark](../umol-edn/benches/parsing.rs) runs per build compared
  S4a (`ab8cc922e`) with S4b. Reading `{:n 3}` directly took 68 ns and
  69 ns with no allocations. Tree parsing and conversion went from 195 ns
  to 162–165 ns and from three allocations to two. With 1,024 ignored
  keywords the direct reader went from 38–39 µs to 72–74 µs and from
  zero to [147 KiB peak heap](../umol-edn/benches/memory.rs). Tracking
  borrowed keyword names separately took 89 µs and 51 KiB. A single
  `EdnSet` was faster and covers arbitrary keys.
- **S4c · Breaking** [dep: S4b] **Completed.** The [native derive](../umol-edn-macros/src/derive_from_edn.rs)
  uses one expansion for all enums (Decision 24). Both readers accept
  `:empty`, `"empty"` and `{:empty nil}` for a unit variant. Any other
  payload gives `TypeMismatch` with `expected: "nil"`. The [writer](../umol-edn-macros/src/derive_to_edn.rs)
  emits `:empty`. For an incompatible map the text reader can reparse the
  original input through the tree to preserve error precedence. For example,
  `{:int [] :int 1}` fails with `DuplicateKey` at byte 9 before conversion.

  With `Red` and `#[edn(rename = "red")] Count(i64)`, writing `Count(3)`
  produced `{:red 3}` and both readers returned `Red`. Both derives now
  [check variant names](../umol-edn-macros/src/lib.rs) at compile time.
  A downstream build verified six diagnostics at the second variant.
  S4c still allowed arbitrary rename strings. For example,
  `#[edn(rename = "bad key")]` wrote `:bad key`, which the text reader
  rejected with `TrailingContent` at byte 5. S4g covers these names.

  The [derive tests](../umol-edn/tests/derives.rs) cover renames, map size,
  payload types, output and nested conversions. Across all 26 separators,
  a downstream check matched 1,456 values and outputs, 4,056 payload
  errors, 520 map size errors and 3,588 syntax errors against explicit
  expectations. In a Rust 2024 crate the readers agreed in all 50,616
  comparisons.

  Two [benchmark](../umol-graph-ir/benches/parsing.rs) runs per build compared
  S4b (`751b54629`) with S4c. Reading `:natural` directly went from
  18.8–19.0 ns to 19.4 ns. `AtomDefaults` went from 1.00–1.04 µs to
  1.03–1.05 µs and `MoleculeDefaults` from 4.48–4.49 µs to 4.63 µs.
  Simple keyword, string and map inputs for a unit variant took no heap
  allocations in the text reader for either unit-only or mixed enums.
- **S4d · Breaking** [dep: S4c] **Completed.**
  The [native stream](../umol-edn/src/streaming.rs) exposes
  `EdnStreamDeserializer::read_value` to return the value it already parses
  with the enclosing depth and original byte offsets. `read_subgrammar`
  consumes a valid non-string and reports `DeError::TypeMismatch`. A
  standalone entity reader checks trailing syntax before returning a
  conversion error. For example, `7 8` gives `TrailingContent` at byte 2.

  All eight graph IR entity readers report `EdnError::De` with
  `TypeMismatch` and the actual kind `int` for `7`.
  [Bonds](../umol-graph-ir/src/dsl/bond.rs) accept all five keywords
  emitted by the writer. [Dative bonds](../umol-graph-ir/src/dsl/dative.rs)
  accept the four order keywords. [Stereo atoms and bonds](../umol-graph-ir/src/dsl/stereo.rs)
  use the same dispatch with their own keyword tables. Embedded entity
  strings, aliases and reaction updates read directly from the stream
  report the opening quote on conversion failure. Noncovalent attributes
  require a string such as `"Hbd"` under the [DSL grammar](../umol-graph-ir/spec/umol-dsl-spec.md#4-molecule-map).
  The molecule and reaction text readers previously also accepted `:Hbd`.

  [Configuration derives](../umol-graph-ir/src/dsl/config.rs) ignore extra
  fields by default. The handwritten [map reader](../umol-graph-ir/src/dsl/edn_utils.rs)
  keeps each DSL's allowed keys. It validates a repeated key's value
  before reporting the duplicate and skips the second callback.
  [Reaction spans](../umol-graph-ir/src/dsl/reaction_span.rs) read each
  entry once. All seven `:modify` map shapes reject unrecognized keys.
  An atom ID belongs outside the verb, as in `[:a {:add "C"}]`.
  Both readers used to accept `{:add [:a "C"]}` and drop the ID.

  Temporary downstream checks across all 26 separators covered 10,114
  entity inputs, 624 embedded quote locations and 624 trailing syntax
  errors. The 141 molecule, reaction and span seeds produced 3,807
  comparisons with and without surrounding comments and discards.
  Both paths agreed on 546 duplicate and malformed inputs and on
  468 examples at each of depths 128 and 129 across all six nesting
  forms. The [span tests](../umol-graph-ir/src/dsl/reaction_span.rs)
  check 28 invalid keys and the placement and preservation of atom IDs.

  Two [benchmark](../umol-graph-ir/benches/parsing.rs) runs per build
  compared S4c (`ed8fba8a3`) with S4d. Reading the quoted bond `"1"`
  took 49.9–50.0 ns and 64.9–65.6 ns. Four additional runs with varying
  sample counts and filters gave 56–69 ns on S4d. Reading `"C"` went
  from 26.8 to 25.1–25.2 ns and the dative `"*"` from 61–62 to 47 ns.
  Reading the small molecule went from 1.25 to 1.22–1.23 µs and the
  large molecule with all IDs from 67.3–69.5 to 66.9–67.5 µs.

  In a separate release build, 13 alternating batches gave medians of
  51.6 ns for `BondDsl::from_edn_str` on `"1"` and 49.4 ns for
  `read_subgrammar_all` on the same input. For `:single`, the text reader
  took 56.4 ns and tree construction and conversion took 65.1 ns.
  [273](273-molecular-dsl-parsing-2026-12-13.md#bond-reader-cost) tracks the
  variation between builds and measurement methods.

  A release probe compared reading span entry slices twice with using
  each parsed entry once. With 128 copies of `{:modify ["C" "N"]}` in
  `:atoms`, the median of 13 batches went from 74.85 to 52.12 µs.
  Allocation requests fell from 845 to 589 and requested bytes from
  357,600 to 282,336. Peak and retained bytes stayed at 99,328 and
  46,976. Parsing the entire tree and converting it took 52.51 µs
  and peaked at 181,132 bytes.

  The EDN builds passed with default features, the feature combinations
  in S6 and all features. Each graph IR run with property tests passed
  14,849 tests with seven ignored, both with and without `jiff,uuid`.
  The graph conformance suites passed 4,325 cases. The five graph IR
  fuzz targets replayed 260 existing seeds and 61 temporary inputs.
  The affected Clippy checks, EDN all-feature rustdoc, Rust 1.87 checks,
  formatting and `git diff --check` passed.
- **S4e · Breaking** [dep: S4d] **Completed.** The
  [native contract](../umol-edn/spec/edn-spec.md#0-encoding-and-reader-limits)
  requires agreement on acceptance and successful values. In
  `{:atoms ["C#z"] :atoms []}` the stream can stop at the bad atom at
  byte 9 while the tree parser reports the duplicate at byte 16. Matching
  diagnostics would require extra work such as buffering field errors
  or reading the form again. The [molecule](../umol-graph-ir/src/dsl/molecule/tests.rs),
  [reaction](../umol-graph-ir/src/dsl/reaction.rs) and
  [span](../umol-graph-ir/src/dsl/reaction_span.rs) tests check rejection
  of invalid keys, sections, entries, duplicates and trailing content.
  The [structural reference property](../umol-graph-ir/tests/property/molecule/serialization.rs)
  still covers non-keyword keys in either position.

  The [constraint reader](../umol-graph-ir/src/dsl/constraint.rs) reads a
  pair of positions directly and [borrows single-key map names](../umol-graph-ir/src/dsl/edn_utils.rs)
  for constraints and reaction deltas. The range checks introduced during
  S4e were removed. [273](273-molecular-dsl-parsing-2026-12-13.md) covers
  the consequences of narrowing and the proposed alternatives.

#### S4 follow-ups

- **S4f · Moved to [273](273-molecular-dsl-parsing-2026-12-13.md#embedded-grammar-locations).**
  Embedded grammar locations in molecular DSL readers.
- **S4g · Breaking** [dep: S4c] **Completed.** Both
  [native derives](../umol-edn-macros/src/lib.rs) check the final keyword
  name at expansion, alongside the collision check. The field or variant
  `_1` would produce `:1`. It now gets a compile error at the Rust identifier,
  as do renames such as `"bad key"` and `"id/1"`. Skipped fields claim no key.
  The macro crate uses the same Unicode categories as the
  [keyword reader](../umol-edn/src/parser.rs). The
  [derive tests](../umol-edn/tests/derives.rs) check `app/é` through writing
  and both reading paths. A downstream compile check verified ten diagnostic
  locations across the two derives.

### S5 — Serde and the literal macro

- **S5a · Additive** [dep: S3d] **Completed.** The
  [serde reader](../umol-edn/src/de.rs) consumes single-entry keyword maps
  for enum variants under the default configuration (Decision 18). It moves
  the name and payload out of the map. The [input rules](../umol-edn/spec/edn-spec.md#serde-enum-mapping)
  require an exact-length vector for tuple variants and a field map for
  struct variants. Tagged input keeps its existing behavior.

  Tests cover `from_str`, `from_str_with`, `from_value`, `from_value_ref`
  and iteration with unit, newtype, tuple, struct, renamed and nested
  variants. They check malformed keys, extra entries, payload shapes,
  `LastWins` and `#geom/shape {:Circle 5}` through `EdnTagged` and `DynEdn`.
  All 1,635 tests and the all-target Clippy check passed with `serde`.
- **S5b · Breaking** [dep: S5a] **Completed.** The
  [serde writer](../umol-edn/src/ser.rs) emits `:Empty`, `{:Circle 5}`,
  `{:Rect [3 5]}` and `{:Named {:width 3}}` under Decision 18. Compact
  output writes the delimiters directly. Tree output borrows the static
  variant and field names. The [parity tests](../umol-edn/tests/parity.rs)
  keep explicit tags beside and around variants. Compact, pretty and tree
  output round-trip under the default configuration, including nested
  variants and qualified renames. See the [caller contract for Serde
  names](#serde-enum-representation).

  The [timings](../umol-edn/benches/parsing.rs) and
  [heap measurements](../umol-edn/benches/memory.rs) compare S5a
  (`6ce627b3b`) with S5b for 1,024 copies of `Scalar(5)` or
  `Vector(vec![1; 64])`. Each pair gives tagged output first and map
  output second. Times are the central estimates from two Criterion runs
  per build with the S0c sampling settings, `serde` only and bench debug
  information disabled.

  | Output | Scalar time | Vector time | Scalar allocation requests | Vector allocation requests |
  | --- | ---: | ---: | ---: | ---: |
  | Compact | 18.3–18.5 / 12.8 µs | 321 / 329 µs | 13 / 13 | 17 / 17 |
  | Tree | 41.8–42.1 / 79.4–80.1 µs | 291–297 / 339–349 µs | 2,049 / 1,025 | 3,073 / 2,049 |
  | Pretty | 81.8–81.9 / 159.6–159.7 µs | 2.81 / 3.22–3.25 ms | 3,087 / 2,063 | 68,628 / 69,653 |

  Each map adds 342 retained bytes over the box and six-byte name in
  these trees. The scalar batch grew from 102 to 444 KiB and the vector
  batch from 3,174 to 3,516 KiB. Writing inline map entries directly in
  the [formatter](../umol-edn/src/formatter.rs) removed 2,048 temporary
  strings from the scalar batch and reduced pretty output from 186 to
  160 µs. The crate passed 1,634 tests with `serde` and 1,897 with all
  features, plus all-feature Clippy across all targets.
- **S5c · Breaking** [dep: S2b, S3d] **Completed.** The
  [literal macro](../umol-edn-macros/src/lib.rs) generates constructors for
  one surviving form (Decision 22). It checks names, numbers and structural
  duplicates at expansion. String literals and tag names borrow static data.
  The [token conventions](../umol-edn/spec/edn-spec.md#rust-literal-macro)
  cover punctuation, signs, slash, hyphen and normalization.
  [Tests](../umol-edn/tests/macros.rs) check the exact Datalog symbols and
  collection variants, discards and feature-dependent collisions. The
  compile-fail examples at this stage included the NFC collision.
  Across both EDN crates, 1,335 tests passed with `macros,indexmap` and
  1,982 with all features. Clippy passed for all targets with all features.
  A downstream compiler check verified 20 diagnostics in each build and
  both construction panics with debug assertions disabled.

### S6 — Simplification and verification

#### S6a simplifications

The [efficiency review](#efficiency-review) records the initial costs.
The [specification](../umol-edn/spec/edn-spec.md) and rustdoc describe
the revised contracts. Valid values agree across the native readers.
When several errors compete, a cursor can stop at the first failure.

- **S6a.1 · Breaking** [dep: S4d] **Completed.** [read_subgrammar_all](../umol-edn/src/streaming.rs)
  checks EOF only after successful conversion. A failed conversion on
  `7 8` or a bad string followed by a dangling discard returns immediately.
  Direct quote offsets and the single-value cursor behavior are unchanged.
- **S6a.2 · Breaking** [dep: S4b, S4g] **Completed.** Lenient
  [tree conversions](../umol-edn-macros/src/derive_from_edn.rs) look up
  keywords directly. Strict records use [EdnMapHelper](../umol-edn/src/collections.rs)
  and can report any unread key. Converting an existing `{:n 3}` or the
  same tree with 1,024 ignored fields allocated nothing.
- **S6a.3 · Breaking** [dep: S6a.2, S4d, S4e] **Completed.** The provided
  [FromEdn::from_edn_stream](../umol-edn/src/traits.rs) converts one value
  from the enclosing cursor. The default builds one tree. Maps and sets
  retain that path and its uniqueness checks. `Edn` takes the value
  directly. Scalars, strings, names, options, vectors, arrays and tuples
  read from the cursor. Native tuples now cover arities 1–8. Whole-input
  conversion checks EOF after success.

  The [derive](../umol-edn-macros/src/derive_from_edn.rs) converts recognized
  fields once, in input order. It checks presence before reading a repeated
  field, rejects a strict unknown key immediately and skips ignored pairs
  without storing keys. Missing fields and defaults are handled at the close.
  [Tests](../umol-edn/tests/derives.rs) cover consecutive reads, nested
  offsets, borrowing, depth and early failure. The cursor borrows the
  complete keyword name as `&str`. The five [DSL callers](../umol-graph-ir/src/dsl)
  use the borrow or copy into owned fields. The atom, overrides and map
  tests account for the changed error order and skipped entries. The
  molecular parsing policy remains in [273](273-molecular-dsl-parsing-2026-12-13.md).
- **S6a.4 · Breaking** [dep: S6a.3, S4c] **Completed.** Enum variants
  use the enclosing cursor without retries. Named variants share field
  conversion and container defaults. Both derives omit skipped positions.
  A skipped sole newtype field uses the unit spelling. A transparent
  wrapper with a skipped field writes `nil`. `EdnError::shift_offset`
  remains available for readers that parse subslices.
- **S6a.5 · Breaking** [dep: S5c] **Completed.** The [literal macro](../umol-edn-macros/src/lib.rs)
  checks each insertion once. Duplicates panic at construction with
  the collection kind and entry number. Discards require complete macro
  syntax and perform no insertion. All 61 [literal tests](../umol-edn/tests/macros.rs)
  passed in release mode, including normalized names, compound keys,
  forwarded tokens and both feature-dependent collisions.
- **S6a.6 · Additive** [dep: S3c, S5b] **Completed.** The
  [formatter](../umol-edn/src/formatter.rs) iterates unsorted collections
  directly and measures set widths without a temporary vector. The
  [ordering implementation](../umol-edn/src/collections.rs) compares
  singleton pairs directly. Equal `{[:k] V}` and `{:k V}` comparisons
  each requested zero bytes. Larger structured collections retain their
  ordering strategy. The ordering properties passed. In the focused
  `nested_ordering` run the structured singleton comparison took 9.9 µs.
- **S6a.7 · Breaking** [dep: S6a.4, S3d] **Completed.** A shared
  [syntax scan](../umol-edn/src/parser.rs) checks [readability](../umol-edn/spec/edn-spec.md#3-discard)
  on discards, skips, slices and ignored entries. It shares token and
  depth rules without constructing values, decoding strings into buffers,
  comparing entries, invoking callbacks or checking numeric feature support.
- **S6a.8 · Additive** [dep: S3d, S4c, S5b] **Completed.** The
  [map](../umol-edn/spec/edn-spec.md#13-maps) and
  [set](../umol-edn/spec/edn-spec.md#14-sets) rules, [native traits](../umol-edn/src/traits.rs)
  and [Serde docs](../umol-edn/src/serde.rs) explain collisions after conversion, compact duplicate output,
  tree insertion and the caller's responsibility for distinct valid names.
  Collection conversions are unchanged.
- **S6a.9 · Breaking** [dep: S5b] **Completed.** Both
  [Serde writers](../umol-edn/src/ser.rs) use the `i64` limit for `u64`.
  Larger values require explicit `serde::EdnBigInt` with `bignum`.
  Native `usize` still panics above `i64::MAX`. Both `f32` casts are unchanged.
- **S6a.10 · Breaking** [dep: S5a] **Completed.** The
  [Serde reader](../umol-edn/src/de.rs) checks the available length for
  tuples, arrays, tuple structs and tuple variants. Set iteration order
  stays unspecified. `EdnKeyword` accepts only keyword and string input.
  [Tests](../umol-edn/tests/parity.rs) include JSON, tagged variants and
  integer and keyword inputs with and without `bignum`.
- **S6a.11 · Additive** [dep: S5b] **Completed.**
  [EdnSerializer::into_string](../umol-edn/src/ser.rs) moves out the compact
  output. It may be partial after an error. `serde::to_string` uses the
  same method as external callers.
- **S6a.12 · Additive** [dep: S6a.4] **Trial completed, support deferred.**
  Simple type parameter bounds supported borrowing, recursion, const
  generics, defaults and a concrete skipped cache. They imposed both EDN
  traits on a skipped generic cache. Distinguishing its uses exceeded the
  agreed limit on type analysis. The trial changes were removed.
  [274](274-edn-adversarial-review-2026-12-13.md#signature-limits-to-discuss-separately)
  records the compile cases.
- **S6a.13 · Breaking** [dep: S3b] **Completed.**
  [ParseConfig::allow_unqualified_user_tags](../umol-edn/src/config.rs)
  replaces `allow_unknown_tags`. The default remains `false`. Registration
  and built-in validation are independent of this option. The
  [tag tests](../umol-edn/tests/tags.rs) cover both modes. Callback errors
  retain the offset supplied by the callback.

##### Focused checks and measurements

The [allocation benchmark](../umol-edn/benches/memory.rs) and
[Criterion benchmark](../umol-edn/benches/parsing.rs) used release builds
with all features. `V` contains 1,024 copies of `[1 2 3]`. The tree path
includes parsing. Times are indicative estimates from a focused
`--quick` run. See the [release comparison](#release-comparison) for the S0c inputs.

| Input | Tree requests | Cursor requests | Tree bytes requested | Cursor bytes requested | Tree time | Cursor time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `{:n 3}` | 1 | 0 | 396 | 0 | 143 ns | 41 ns |
| Same with 1,024 ignored fields | 10 | 0 | 397,004 | 0 | 87.4 µs | 37.3 µs |
| `{:rows V}` | 2,067 | 1,033 | 376,940 | 81,824 | 130.5 µs | 83.9 µs |
| `{:data {:rows V}}` | 2,068 | 1,033 | 377,336 | 81,824 | 131.5 µs | 83.8 µs |

The two cursor results containing `V` each retained 57,344 bytes.
The [earlier nested derive](#why-valid-records-can-cost-more-than-one-tree)
requested 966,380 bytes in 4,133 requests. Skip, slice and discard each
allocated nothing on `V`, a vector of 1,024 ones and maps and sets with
16 or 1,024 entries. On `V` the three operations took 50.0–51.0 µs each,
against 111.5 µs for tree construction.

The default EDN suite passed 1,062 tests. The `serde,macros` build
passed 1,961. Both EDN crates together passed 2,056 tests with all
features, including the property suites and doctests. The affected
graph-IR DSL suite passed 3,261 tests. Clippy passed for both EDN crates
with all targets and all features. Formatting and `git diff --check` passed.

#### S6b verification

- **S6b · Additive** [dep: S6a.1, S6a.5, S6a.6, S6a.7, S6a.8, S6a.9, S6a.10, S6a.11, S6a.13] **Completed.**
  Verified `b253aa022` on 2026-12-13 with locked workspace dependencies
  and `CARGO_INCREMENTAL=0`. The workspace checks used Python 3.13.18.

```bash
source umol-py/.venv/bin/activate
export CARGO_INCREMENTAL=0
cargo +nightly fmt --all
cargo test --locked -p umol-edn
cargo test --locked -p umol-edn --features macros,indexmap
cargo test --locked -p umol-edn --features serde
cargo test --locked -p umol-edn --features jiff
cargo test --locked -p umol-edn --features uuid
cargo test --locked -p umol-edn --features serde,jiff
cargo test --locked -p umol-edn --features serde,uuid
cargo test --locked -p umol-edn --features bignum
cargo test --locked -p umol-edn -p umol-edn-macros --all-features
cargo test --locked --workspace --no-fail-fast
cargo clippy --locked -p umol-edn -p umol-edn-macros --all-features --all-targets -- -D warnings
cargo clippy --locked --workspace --all-targets -- -D warnings
args=(--warm-up-time 0.3 --measurement-time 1 --sample-size 30 --nresamples 10000 --noplot --discard-baseline)
cargo bench --locked -p umol-edn --all-features --bench parsing -- "${args[@]}"
cargo bench --locked -p umol-edn --all-features --bench parsing -- \
  '^(conformance|tagged_keys|enum_shapes|deserialize|serialize|stream_throughput)/' "${args[@]}"
for run in 1 2; do cargo bench --locked -p umol-edn --all-features --bench memory; done
git diff --check
```

##### Acceptance and values

The default and feature builds ran separately. The two Serde builds
with one validator each exercised [tag handling](../umol-edn/tests/tags.rs)
with the other validator absent. The all-feature total includes both
EDN crates, the [properties](../umol-edn/tests/property.rs) and doctests.

| Build | Tests passed |
| --- | ---: |
| Default | 1,062 |
| `macros,indexmap` | 1,333 |
| `serde` | 1,689 |
| `jiff` | 1,072 |
| `uuid` | 1,063 |
| `serde,jiff` | 1,699 |
| `serde,uuid` | 1,690 |
| `bignum` | 1,065 |
| Both crates, all features | 2,056 |
| Workspace | 30,737 |

The EDN runs had no ignored tests. The workspace skipped five reaction
tests and four doctests marked ignored. Both Clippy runs passed with
warnings denied. Formatting and `git diff --check` passed.

The [twelve Datalog forms](../umol-edn/tests/datalog.rs) matched the
expected trees, including list and vector shapes and the instant spelling.
Compact and pretty output reparsed to the same values. Single reads,
iteration, source slices and Serde conversion passed their checks.

A temporary all-feature test repeated the
[separator comparison](274-edn-adversarial-review-2026-12-13.md#edn-semantics).
For each of the 26 separators it used the separator alone, a comment
ending in CR, LF or CRLF, a nested discard or a discarded instant.
The native tree and cursor readers produced the expected Rust value in
all 1,404 cases. Three records varied the ignored entry. The enum cases
covered three unit spellings and newtype, tuple and named variants.
All 156 cursor checks read the integer, Unicode keyword and escaped
string in order. Malformed inputs can fail at different points.

Each of the [five fuzz targets](../umol-edn/fuzz/fuzz_targets) replayed
the same 180 inputs with `serde` alone. They included the Datalog forms,
all separators, Unicode names, escapes, numeric limits, tags, duplicates,
discards and nesting at depths 128 and 129. Separate Rust tests checked
the expected outcome of every input.

- The default reader accepted 88 single forms. Allowing unqualified tags
  added `#foo 1` and `#bar [1 2]`. Adding `LastWins` accepted two more
  maps. Both kept the last value, including `{(1) 1 [1] 2}` with equal
  sequence keys. Both round-trip configurations preserved accepted values.
- With default settings, `read_all`, `Reader` and the Serde iterator
  accepted 125 inputs and rejected 55. The 125 included three empty
  streams and 34 streams with multiple forms. All three readers agreed
  on every value.
- Each target also completed a bounded run seeded with the same corpus
  under AddressSanitizer (`-runs=2000 -seed=271 -max_len=1024`). These
  runs found no crash. The feature matrix covers optional validation
  and big numbers separately.

##### Release comparison

The [timing](../umol-edn/benches/parsing.rs) and
[allocation](../umol-edn/benches/memory.rs) runs used the
[S0c inputs and sampling settings](#s0c-release-baseline), Rust 1.99.1
on Apple Silicon and all features, with Jiff replacing Chrono.
The first timing run covered all 112 cases and the second repeated
the six S0c groups. Ranges span the two rounded central estimates.
Small differences between builds can include measurement noise.
The first estimate for rejecting a duplicate final key had a wide
interval of 77.2–110.8 µs.

Heap columns give S6b results per operation. Both memory runs agreed
on request counts, requested bytes and retained bytes for all 79
measurements, including the 47 S0c cases. Peak heap varied by at most
six bytes. A dash means the measurement was unavailable.

**Reading and native conversions.** `V` holds 1,024 copies of `[1 2 3]`.
The tree path includes `read_string` and `from_edn`. The derive path
uses `from_edn_str`. Both produced the expected records. Reading `:rows`
directly cut requested bytes from 671,264 to 81,824 and peak heap from
303,104 to the 57,344 bytes retained by the result. The extra `:data`
map required no additional allocation on this path. Skipping, slicing
and discarding `V` each went from 294,720 requested bytes to zero.

| Operation | S0c time | S6b time | Requests | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Datalog, `read_all` | 5.81–5.86 µs | 5.92–5.99 µs | 65 | 15,276 | 13,548 | 13,548 |
| Datalog, `Reader` | 5.80–5.91 µs | 5.83 µs | 62 | 13,932 | 1,728 | 0 |
| ASCII, `read_all` | 31.9 µs | 30.4–30.6 µs | 9 | 98,112 | 49,152 | 49,152 |
| ASCII, `Reader` | 32.0–32.2 µs | 29.5–29.6 µs | 0 | 0 | 0 | 0 |
| Map, duplicate check | 93.7–93.8 µs | 76.4–77.1 µs | 10 | 397,004 | 298,000 | 198,664 |
| Map, `LastWins` | 86.2–87.0 µs | 75.5–77.6 µs | 10 | 397,004 | 298,000 | 198,664 |
| Map, reject last key | 93.8–96.0 µs | 76.4–88.7 µs | 10 | 397,004 | 298,000 | 0 |
| Vector, build tree | 124–125 µs | 111–114 µs | 1,033 | 294,720 | 245,760 | 245,760 |
| Vector, skip | 121–123 µs | 49.3–51.4 µs | 0 | 0 | 0 | 0 |
| Vector, take source slice | 122–125 µs | 49.4–52.2 µs | 0 | 0 | 0 | 0 |
| Vector, discard | 122–123 µs | 49.6–50.0 µs | 0 | 0 | 0 | 0 |
| `{:n 3}`, tree | 212 ns | 139–141 ns | 1 | 396 | 396 | 0 |
| `{:n 3}`, derive | 84 ns | 40.7–41.1 ns | 0 | 0 | 0 | 0 |
| 1,024 ignored fields, tree | 93.2–95.3 µs | 75.7–76.3 µs | 10 | 397,004 | 298,000 | 0 |
| 1,024 ignored fields, derive | 48.8–49.0 µs | 37.2–37.7 µs | 0 | 0 | 0 | 0 |
| `{:rows V}`, tree | 145–146 µs | 129–130 µs | 2,067 | 376,940 | 303,500 | 57,344 |
| `{:rows V}`, derive | 265 µs | 84.5–87.6 µs | 1,033 | 81,824 | 57,344 | 57,344 |
| `{:data {:rows V}}`, tree | — | 129–136 µs | 2,068 | 377,336 | 303,896 | 57,344 |
| `{:data {:rows V}}`, derive | — | 83.5–84.2 µs | 1,033 | 81,824 | 57,344 | 57,344 |

**Tagged keys and enum shapes.** Lookup visits all 1,024 keys using
their original spellings. To give [equivalent keys](#tags-equality-and-collection-ordering)
the same hash, the [hash implementation](../umol-edn/src/edn.rs) parses
the timestamp or UUID on each lookup. Timestamp conversion alone took
about 1.7 times as long as at S0c. Timestamp lookup took about 2.7 times
as long. UUID lookup took roughly twice as long.
Caching sort keys for display requested an extra 32 KiB for each map
and left peak live heap at 80 KiB. The enum rows measure tree construction
from 1,024 copies of each input shape.

| Operation | S0c time | S6b time | Requests | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Timestamp conversion | 21.9–22.0 µs | 36.7 µs | 0 | 0 | 0 | 0 |
| `#inst` map, parse | 191–195 µs | 294–295 µs | 1,034 | 446,156 | 341,056 | 247,816 |
| `#inst` map, lookup | 22.6–23.2 µs | 62.5–62.9 µs | 0 | 0 | 0 | 0 |
| `#inst` map, display | 379–381 µs | 383–398 µs | 16 | 196,600 | 81,920 | 65,536 |
| `#uuid` map, parse | 192–194 µs | 229–234 µs | 1,034 | 446,156 | 341,056 | 247,816 |
| `#uuid` map, lookup | 23.4–23.8 µs | 47.3–56.1 µs | 0 | 0 | 0 | 0 |
| `#uuid` map, display | 371–376 µs | 380–391 µs | 16 | 196,600 | 81,920 | 65,536 |
| `#Circle 5` | 74–75 µs | 62.1–66.1 µs | 1,033 | 147,264 | 98,304 | 98,304 |
| `{:Circle 5}` | 136–138 µs | 127 µs | 1,033 | 503,616 | 454,656 | 454,656 |
| Tag, 64 integers | 1.82–1.86 ms | 1.51 ms | 6,153 | 6,242,112 | 3,244,032 | 3,244,032 |
| Map, 64 integers | 1.93–1.98 ms | 1.63–1.79 ms | 6,153 | 6,598,464 | 3,600,384 | 3,600,384 |

**Serde.** The conversion-only timing excludes cloning the input tree.
The iterator still builds one tree per record. Iterating over 1,000
records kept peak heap near 1 KiB. Collecting the trees first required
about 1 MiB at peak.

| Operation | S0c time | S6b time | Requests | Requested B | Peak B | Retained B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `read_string` | 374 ns | 362–365 ns | 4 | 972 | 972 | 972 |
| `serde::from_str` | 580–582 ns | 568–584 ns | 11 | 1,366 | 1,070 | 394 |
| `read_string` then `serde::from_value` | 571–605 ns | 561–562 ns | 11 | 1,366 | 1,070–1,076 | 394 |
| `serde::from_value` alone | 270–278 ns | 270–273 ns | — | — | — | — |
| `serde::to_string` | 170–175 ns | 169–172 ns | 5 | 136 | 80 | 64 |
| `serde::to_value` | 313–316 ns | 303–313 ns | 11 | 704 | 704 | 704 |
| Serde iterator, 1,000 records | 564–566 µs | 563–564 µs | 11,000 | 1,366,000 | 1,076 | 0 |
| `read_all` then `serde::from_value`, 1,000 records | 629–638 µs | 611–620 µs | 11,009 | 1,464,112 | 1,021,250–1,021,256 | 0 |

For vectors of records, `serde::from_str` and `read_string` followed by
`serde::from_value` used the same number of requests and the same total
requested and retained bytes at all four sizes. On the 10,485,748-byte
input each requested 355,087,230 bytes and retained 100,484,706.
Reading only the tree requested 242,019,804 and retained 229,437,084.

**Limits and follow-up.** Native maps and sets, the default cursor
implementation and Serde still use trees. Generic types still need
manual implementations after the [bounded trial](#generic-derives).
The [review fixes](274-edn-adversarial-review-2026-12-13.md#implementation-plan)
remain in 274. The graph-IR properties, molecule, reaction and span
examples and `edn_defaults` measurements remain in
[273](273-molecular-dsl-parsing-2026-12-13.md#dsl-verification).
