# 274 — Adversarial review of umol-edn

Status: Completed
Date: 2026-12-13
Relates: [271](271-edn-conformance-2026-12-12.md),
[EDN specification](../umol-edn/spec/edn-spec.md),
[code reviews](../docs/development/code-reviews.md),
[review cycle](../.agents/skills/review-cycle/SKILL.md)

## Scope

Review `umol-edn` and `umol-edn-macros` at
`87a3aa99d7387ce5e45717ce2c00622805c4bf52`, before
[S6a](271-edn-conformance-2026-12-12.md#s6a-simplifications).
The [implementation plan](#implementation-plan) tracks the review fixes
and checks that a Rust project outside the workspace can use `umol-edn`
independently. Both EDN crates share the umol release process.
The [test review after S2e](#test-review-after-s2e) reopened this document
for [S1k–S1s](#additional-reader-and-writer-tests), completed on
2026-12-14. The original review and earlier implementation steps retain
their recorded scope.
[Work already in 271](#work-already-in-271) stays there.
Decisions in 271 cover the
[native reader interface](271-edn-conformance-2026-12-12.md#native-reading-from-a-shared-cursor),
[skipping](271-edn-conformance-2026-12-12.md#skipping-readable-forms),
[native map conversion](271-edn-conformance-2026-12-12.md#native-map-key-conversion),
[Serde collection output](271-edn-conformance-2026-12-12.md#serde-collection-output),
[Serde integer output](271-edn-conformance-2026-12-12.md#serde-integer-output),
[Rust numeric conversions](271-edn-conformance-2026-12-12.md#rust-numeric-conversions),
[Serde positional values](271-edn-conformance-2026-12-12.md#serde-positional-values),
[compact serializer output](271-edn-conformance-2026-12-12.md#compact-serializer-output),
the [generic derive trial](271-edn-conformance-2026-12-12.md#generic-derives),
[native tuples](271-edn-conformance-2026-12-12.md#native-tuples),
[borrowed keyword names](271-edn-conformance-2026-12-12.md#borrowed-keyword-names),
the [tag namespace option](271-edn-conformance-2026-12-12.md#tag-namespace-option),
[Serde keyword input](271-edn-conformance-2026-12-12.md#serde-keyword-input),
[native derive attributes](271-edn-conformance-2026-12-12.md#native-derive-attributes)
and [tag reader errors](271-edn-conformance-2026-12-12.md#tag-reader-errors).

For each proposed runtime check, identify the EDN rule, API guarantee or
concrete downstream requirement it serves. A caller's choice of a lossy
conversion alone warrants documenting the consequence. It does not
justify a new check or removing support for the type.

The [whitepaper](../docs/umol-whitepaper.pdf) uses EDN as the outer
representation. The molecular grammar, its integer widths and its handwritten
readers remain in [273](273-molecular-dsl-parsing-2026-12-13.md).
The comparison here requires the same values for well-formed inputs.
When native map keys collide after conversion, Decision 27 leaves the
surviving value unspecified.
A failure can stop as soon as it is known. Neither diagnostic ordering nor
agreement on which of several faults to report justifies extra parsing.

### What changes the decision

1. **Read nested values on the parent cursor in S6a.3–4.**
   The [cursor measurements](#one-flat-vector) show that ignoring a
   1,024-integer vector costs the same 98,112 requested bytes as building
   it. On a record containing that vector, converting each field through
   one tree removed most of the time lost to reparsing. Reading directly
   into the destination reduced peak heap use from 57,344 to 8,192 bytes.
   The agreed `FromEdn::from_edn_stream` method makes this possible
   for generic fields.
2. **Fix failures on ordinary values.** Compact Serde can join two
   tokens, fixed-length targets silently accept extra elements and a
   derived writer can emit a field marked `skip`. These need local
   corrections in [Serde](#readable-output-and-lost-values) and the
   [derives](#derives). They do not require a stricter EDN grammar.
3. **Keep representability decisions where the conversion happens.**
   [Different keys can collapse](#map-keys-and-set-members-after-conversion)
   after the wire reader has done everything right. Callers choose
   native key conversions in both directions and bear the risk of
   losing an entry. For Serde output, callers must keep map keys and
   set members distinct under EDN equality.
4. **Treat [decimal hashing](#decimal-keys) as a correctness issue.**
   A short accepted decimal can panic when hashed with overflow checks.
   Less extreme exponents already allocate in proportion to the exponent.
5. **Reuse the existing `memchr` dependency for string output.** Avoid
   tree clones, per-element temporary strings and redundant buffers.
   The [string measurements](#string-output-after-s6a) support three
   changes in S1e–S1g. S1h reuses `itoa` for [integer output](#integer-output-after-s6a).
   S1i skips [sorting buffers](#sorting-and-hashing-after-s6a) for
   empty and singleton collections. Larger collections still use `Vec`.
   The [reader measurements](#number-conversion-after-s6a) leave the
   benefit of `fast-float2` inconclusive.

The [disposition of the findings](#disposition-of-the-findings) covers
the implications for 271. The detailed review also covers
[interfaces](#interfaces-and-generated-code), [names](#nomenclature),
[documentation](#documentation) and [tests](#tests-and-generators).

### How to read the evidence

Identifiers such as S1 and L1 refer to individual claims in this review.
S0a, S1a and similar labels identify local implementation steps.
S6a and S6b refer to 271. Of 76 claims, 60 were
confirmed, two reduced, two left open and 12 refuted as current defects.
Seven of the refutations concern historical migrations. The verdicts use
the [review guide’s definitions](../docs/development/code-reviews.md#review-and-refutation-stance).
Priority follows the consequences above, irrespective of the number of
individual documentation or test corrections.

The citations below use the reviewed revision. Bare Rust paths start in
[umol-edn/src](../umol-edn/src), `M/` in
[umol-edn-macros/src](../umol-edn-macros/src), and `tests/` in
[umol-edn/tests](../umol-edn/tests). Section numbers refer to the crate
specification. The [conversion contract](../docs/development/data-types.md#conversion)
requires preservation where the target can represent the input. The
[review guide](../docs/development/code-reviews.md#priority-order) separates
costs forced by an interface from local optimizations.

The common deferral check for each defense covered the [index](000-status.md), the
decisions in [066](066-edn-spec-conformance-2026-04-01.md),
[068](068-umol-edn-code-review-2026-04-02.md),
[077](077-umol-edn-usability-review-2026-04-07.md) and
[078](078-edn-subgrammar-design-2026-04-09.md), and current scope in
[164](164-dsl-edn-worklist-2026-07-27.md), 271 and 273.
An existing observation in 271 is identified where it matters.
An accepted change in S6a is accounted for once. A confirmed observation
does not by itself settle the remedy.

### Consumers and scope of inspection

The review covered 21 runtime and three macro source files, generated
bodies, the public feature surface, integration and unit tests, property
strategies, benchmark inputs, fuzz entry points, examples and documentation.
The source inventory counted 618 function sites including templates and
trait implementations. Counts refer to definitions before expansion.
They give no estimate of downstream usage.

- [Graph IR](../umol-graph-ir/Cargo.toml) enables `macros` and `indexmap`.
  The [configuration types](../umol-graph-ir/src/dsl/config.rs) use native
  derives. [IDs](../umol-graph-ir/src/ir/id.rs) use transparent delegation.
  The [edit reader](../umol-graph-ir/src/dsl/edit.rs) uses the map helper,
  and [reference readers](../umol-graph-ir/src/dsl/refs.rs) read integers
  from the cursor. [Python molecule operations](../umol-py/src/molecule.rs)
  reach the [molecule boundary](../umol-graph-ir/src/dsl/molecule.rs).
- No direct production caller was identified for the failing positional
  derive examples, the literal macro or the optional Serde adapters outside
  the two crates. The published interfaces and 077 justify reviewing them.
  Tests, examples, fuzz targets and benchmarks establish behavior only.
  External use is unknown. There is no separate Python EDN API to migrate.

## EDN semantics

The [upstream text](https://github.com/edn-format/edn#spec)
describes itself as informal. [edn-format.dev](https://edn-format.dev/)
links to it and gives a narrower list of separators. I used upstream for
wire requirements and the crate specification for local choices. The site’s
diagrams and Rust’s tokenization are useful comparisons. Neither resolves
omissions in the upstream prose.

| Area | Evidence and disposition |
| --- | --- |
| Encoding, boundaries and `#_` (§§0–3) | UTF-8 positions, comma, the 25 Unicode whitespace characters, CR/LF/CRLF, quote and backslash boundaries, nesting and dangling discards have coverage in [whitespace](../umol-edn/tests/whitespace.rs) and [depth tests](../umol-edn/tests/depth.rs). Upstream [requires a readable discard and suppresses callbacks](https://github.com/edn-format/edn#discard). Keeping those rules does not require retaining each discarded sequence. |
| Literals and names (§§4–10) | [Token tests](../umol-edn/tests/tokens.rs) and `parser.rs:200–510` distinguish ASCII numeric grammar from Unicode letters, numbers and two continuing mark categories. Keep the explicit mark extension, no normalization, the single slash symbol and the five string escapes. Raw Rust identifier spelling in `edn!` cannot restore distinctions lost before expansion. |
| Collections (§§11–14) | [Upstream equality](https://github.com/edn-format/edn#equality) equates equal lists and vectors. A shape test must still distinguish them. Map input keeps the first key and last value only under the chosen replacement policy. Set membership has no such policy. The loss after typed key conversion below happens after EDN uniqueness has been established. |
| Tags (§15) | [Tag tests](../umol-edn/tests/tags.rs) cover namespace policy, discarded handlers, payload types, feature-dependent comparison and borrowed lookup. Require the [corresponding feature](#reading-built-in-tags) to interpret each built-in. Preserve spelling and retain Jiff’s range, precision and leap-second interpretation. |
| Equality, output and macros (§§16–17 and following) | `edn.rs:620–714`, `collections.rs:85–159`, `tags.rs:15–74` and `M/lib.rs:103–395` give separate value, borrowed-query and compile-time paths. Preserve total float ordering including signed zero (068 §1.2), numeric type distinctions, exact identifier spelling and feature-aware tag equality. The macro’s duplicate implementation is already due for removal in S6a.5. |
| Datalog input | [Datomic, DataScript and XTDB fixtures](../umol-edn/tests/datalog.rs) include relations, scalar, tuple and collection queries, pull, rules, transactions and results. They check the EDN envelope. Query interpretation and Clojure extensions remain outside the contract. |

Additional all-feature probes over the pinned crate gave the following results.

- Every Unicode scalar (1,112,064) round-tripped through character
  `Display` and `read_string`. Repeating the sweep as the first element
  of a compact Serde pair with integer 1 isolated the three failures in S1.
- Of 100,000 generated bit patterns, all 99,957 finite floats survived both
  compact writers and tree parsing bit-for-bit. Starting at 274, each sample
  used the next wrapping `u64` value under `x * 6364136223846793005 + 1`.
  This samples binary round trips. It does not prove correctness on every
  decimal spelling.
- All 1,404 well-formed native comparisons passed. For each of 26 separators
  use it by itself, around a CR, LF or CRLF comment, around nested discards,
  or around a discarded instant. Vary three records with ignored scalar,
  Unicode or structured entries, all three unit spellings and
  tuple, named and newtype variants. Compare actual Rust values through
  `from_edn_str` and a parsed tree. The same 156 separator combinations
  worked between an integer, a Unicode keyword and an escaped string
  read directly from a cursor.

### Reading built-in tags

**Decision for S0e.** Reading `#inst` as a value requires `jiff`. Reading
`#uuid` as a value requires `uuid`. Without the corresponding feature,
return `ParseError::UnsupportedFeature` before dispatching a custom reader,
as for [numbers requiring `bignum`](../umol-edn/spec/edn-spec.md#5-integers).
Neither registration nor allowing unqualified user tags bypasses this
rule. With the feature, keep validation, original spelling and callback
behavior. This replaces the feature-off reading policy in
[271, Decisions 12–16](271-edn-conformance-2026-12-12.md#built-in-tagged-elements).

The [EDN tag rules](https://github.com/edn-format/edn#tagged-elements)
permit rejection of unhandled tags. Before S0e a reader without `jiff`
could forward an instant as text and accept two spellings of the
[same instant](#values-collections-and-tags) as distinct map keys.
[Cargo feature unification](https://doc.rust-lang.org/cargo/reference/features.html#feature-unification)
could then turn that input into a duplicate-key error. Requiring the feature
gives up transparent forwarding in exchange for one
[equality rule](https://github.com/edn-format/edn#equality) for each
built-in the reader supports. Both dependencies stay optional.

[Skipping](../umol-edn/spec/edn-spec.md#3-discard) still checks only
readability, including discards, slices and ignored fields. Direct
construction through `Edn::Tagged` or `edn!` and writing remain open.
For directly constructed values, equality, hashing, ordering and duplicate
detection still depend on the enabled features. Without the corresponding
feature the payloads compare structurally.

## Which readers actually stream?

| Entry point | What happens on successful input | Location |
| --- | --- | --- |
| `read_string`, `read_all`, `Reader` | Construct the requested `Edn` trees. `Reader` returns one at a time. | `reader.rs:15–73`, `parser.rs:72–113` |
| `serde::from_str`, `serde::EdnStreamDeserializer` | Parse a whole tree, then visit it. The iterator handles a single complete form at a time. `from_value` takes ownership. `from_value_ref` clones the selected subtree. | `de.rs:22–103` |
| Default `FromEdn::from_edn_str` | `read_string` then `Self::from_edn(&tree)`. This includes ordinary integers and `Vec<T>`. | `traits.rs:81–97,146–177,300–323` |
| Native `EdnStreamDeserializer` | Delimiters, keyword names, plain and escaped strings, `read_i64` and successful string subgrammars read directly. Leading discards take the tree route even here. | `streaming.rs:41–181,214–254` |
| `read_value` | Calls `parse_next` with the input, position and enclosing context. The tree is the requested result. A non-string subgrammar input also uses this operation to consume the value and report its kind. | `streaming.rs:89–96,186–192,214–226` |
| `read_skip_value`, `read_value_slice`, `#_` | A skip is `read_value().map(drop)`. A slice skips first. Both paths consume discards by building values. | `streaming.rs:56–68,194–206`, `parser.rs:142–166` |
| Named native derive | Reads the outer delimiters and keyword names directly. Each recognized field becomes a slice after a complete parse, then goes to its text reader. Unknown non-keywords are parsed twice. | `M/derive_from_edn.rs:150–173,177–274` |
| Enum and transparent derives | Bare units can be direct. Map payloads and tuple elements use slices. Several failures retry the entire input through a tree. Transparent structs delegate to their field. | `M/derive_from_edn.rs:277–568,619–635` |

**L7 · Confirmed.** The native skip pays for the complete tree even on a
flat vector whose elements are never used. The strongest defense is a single
implementation of the entire grammar. At the reviewed revision, duplicate
detection inside discards required retaining keys and members. Decision 26
removes this requirement for skipped input. This is the same cost identified in
[271](271-edn-conformance-2026-12-12.md#why-valid-records-can-cost-more-than-one-tree).
S6a.3 shortens field processing but leaves this cost for skips.

### One flat vector

Release build, all features, 1,024 copies of `1` followed by a space
inside brackets. For the record cases the vector is the value of `:rows`.
Requested bytes count each allocation and reallocation at its requested size.
Peak excludes input construction. Time is the median of nine batches of 400
operations after warmup, including result destruction. Allocation and timing
probes ran separately.

| Operation | Requests | Bytes requested | Peak bytes | µs |
| --- | ---: | ---: | ---: | ---: |
| Construct the tree | 9 | 98,112 | 49,152 | 13.95 |
| Native skip | 9 | 98,112 | 49,152 | 14.16 |
| Native slice | 9 | 98,112 | 49,152 | — |
| Native `#_` followed by `7` | 9 | 98,112 | 49,152 | 14.00 |
| Native `Vec<i64>::from_edn_str` | 18 | 114,464 | 57,344 | 15.00 |
| Direct cursor into a growing `Vec<i64>` | 9 | 16,352 | 8,192 | 13.57 |
| Direct cursor summing the integers | 0 | 0 | 0 | — |

The direct loops consume `[`, use `try_consume_byte` for `]`, call
`read_i64` for each item and check EOF. The sum has no result vector.

### One record, four ways

A second probe returned exactly the same Rust record in all four cases.
All retained 8,192 bytes. The first two use existing methods. The other
two are handwritten experiments for a single known field. Both consume
`{`, check the keyword `:rows`, read the payload, consume `}` and require
EOF. They have no unknown-field logic or other generic derive machinery.

| Record containing `Vec<i64>` | Requests | Bytes requested | Peak bytes | Median µs | Min–max µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Current derived `from_edn_str` | 27 | 212,576 | 57,344 | 29.63 | 28.96–30.34 |
| `read_string` and derived `from_edn` | 20 | 114,904 | 57,784 | 15.26 | 14.97–15.81 |
| `read_value` for the field and `Vec::from_edn` | 18 | 114,464 | 57,344 | 15.09 | 14.83–15.41 |
| Direct cursor loop into `Vec<i64>` | 9 | 16,352 | 8,192 | 13.05 | 12.77–13.43 |

The first two medians in the earlier vector run were 29.27 and 15.30 µs.
For this input the strongest timing case is removing the repeated parse.
The two single-tree intervals overlap. The stronger case for a new typed
cursor interface is avoiding the large intermediate allocation. The
[nested example in 271](271-edn-conformance-2026-12-12.md#why-valid-records-can-cost-more-than-one-tree)
compounds the work at each enclosing derive. These probes do not predict
the speed of a general derive implementation.

### Reader boundary

**Decision.** Put token scanners, separators, depth, source positions
and form boundaries in the shared parser module. The tree reader and
the native cursor import them from their parent.

Keep [traits.rs](../umol-edn/src/traits.rs) separate from
both readers. Group each native type's tree conversion, direct cursor
conversion and `ToEdn` implementation together. Accepting a list or
vector for a Rust sequence is a conversion rule. A private
`traits::read_sequence_start` can select the closing delimiter using
only `try_consume_byte` and `consume_byte`. The cursor still owns position
and depth.

**Agreed in [Decision 26](271-edn-conformance-2026-12-12.md#skipping-readable-forms).**
Use the [crate definition of readability](../umol-edn/spec/edn-spec.md#3-discard)
for all skips, slices and discards. This removes the need to buffer
collection members or interpret tag payloads. A bracket counter alone
would miss invalid tokens and incomplete map entries.

Recheck skips, slices and discards on the flat vector, an escaped string,
a nested map with equal list/vector keys, a repeated set member, a bad
built-in and depth 128/129. Compare peak memory with a fixed output and
growing ignored input. Keep the explicit whole-value operation available
to callers asking for `Edn`.

The original S6a.3–4 proposal removed replay by building one tree per
field. At the reviewed revision a generic field accepts a tree or a
complete string. Passing a slice requires finding its boundary first.

**Agreed in [Decision 25](271-edn-conformance-2026-12-12.md#native-reading-from-a-shared-cursor).**
`FromEdn::from_edn_stream` reads one value from the parent cursor.
The default `from_edn_str` checks EOF after success. A record can convert
a field immediately and retain only the result and presence information.
A sequence can append straight to its destination. Each type selects
its own implementation. The default cursor method builds one tree for
that value and calls `from_edn`. Existing whole-string overrides still
apply at the top level.

The documented default tree route and the Serde adapter are deliberate
[077 decisions](077-umol-edn-usability-review-2026-04-07.md).
A second, full streaming Serde implementation has no demonstrated need.

## Values, failures and panics

The review classified 318 result-bearing signature sites, 48 optional
results and 25 explicit assertions, panics, unwraps or expects across the
24 sources. The census counts each template once, including `fmt`, Winnow,
Serde and Syn results. It excludes test bodies. It also followed nine parser
closures, iterator items and `TagFn` through their callers. An inherited
trait return type alone creates no reason for a new check.

| Boundary | Result sites | Where failure belongs |
| --- | ---: | --- |
| Macro syntax, names, generated native conversions | 27 | Expansion owns the syntax and statically known name collisions. Conversion owns payload shape. Feature-dependent equality is known at construction. |
| Parser, reader, cursor and configuration | 37 | The wire reader owns spelling, depth, readability and uniqueness. A complete-form caller owns EOF. A primitive owns its requested type. |
| Collections, native traits, tags, errors | 32 | The requested representation owns conversion failure. Membership, absence, iteration end and supported instant range account for optional results. |
| Numbers, dynamic values, scalar and collection wrappers | 84 | Wrapper conversions and visitors own the target shape. |
| Serde, display, formatting | 138 | Consumer shape, representability, serializer protocols and the output sink determine failure. |

The first two classes in the [review guide](../docs/development/code-reviews.md#review-areas)
cover representation integrity and a condition first needed by this operation.
The internal assertions in the macro shape dispatch, singleton variant
extraction, scanner lookahead and enum discriminants have local proofs.
The serializer’s close stack and pending key rely on the Serde protocol.
Writing a character into a `String` cannot fail on the sink.
`Reader` stops after a parse failure. The Serde iterator can continue
after conversion of a successfully parsed form fails.
The duplicate panics at `M/lib.rs:350,384` implement Decision 22.
The stated formatter limit on open trees and the integer conversion
exception below matter at `formatter.rs:305` and `traits.rs:169`.
No independent construction check without a consumer or needless
fallibility inherited from a callee was found. No general constructor
validation or overflow policy follows from this audit.

### Caller obligations and guarantees

The [fallibility review in 157](157-umol-perm-fallibility-and-arguments-2026-07-20.md#redundant-validation-and-retained-assertions)
distinguishes bad input from a caller breaking an operation's contract.
[206](206-umol-perm-review-2026-08-21.md#contract-sections-for-umol-perm)
also identifies which later operation relies on each guarantee. EDN has
few such dependencies. Keep construction open. State these contracts
where callers need them, without additional scans or checks.

Small probes used the all-feature debug build at `6e3835457`, after S6a.
They also expose a gap in the [error descriptions](../umol-edn/src/error.rs).
`ParseError` covers the requested reading operation. For example, `true`
is valid EDN but `read_i64` returns `InvalidNumber`. Consuming only the
first byte of `é` leaves the cursor between UTF-8 boundaries, so
`read_value` returns `InvalidUtf8` despite the valid source. `DeError`
covers conversion from either a tree or a cursor. For example,
`u8::from_edn_str("256")` returns `EdnError::De` wrapping
`DeError::OutOfRange` without building a tree. Keep the
[existing error types](#error-integration).

| Operation | What the caller supplies or can rely on |
| --- | --- |
| [Native cursor](../umol-edn/src/parser/cursor.rs) | The cursor counts depth. The caller pairs delimiters when assembling a form byte by byte. Consuming `[` and `)` from `[)` succeeds and `expect_eof` finds no remaining input. Both `peek_byte` and a nonmatching `try_consume_byte` advance past separators, comments and discards. Either can fail on a malformed discard. |
| [Native conversion](../umol-edn/src/traits.rs) | A successful `FromEdn::from_edn_stream` consumes exactly one value. Sequence loops rely on progress and the enclosing reader needs the next form or delimiter intact. An error can leave the cursor inside the value. A successful `read_value_slice` establishes only [readability](../umol-edn/spec/edn-spec.md#3-discard). |
| [Map fields](../umol-edn/src/collections.rs) | Looking up a present field marks it read before converting it. For `{:n false}`, `optional::<i64>("n")` fails but `finalize` succeeds. Propagate field errors separately. Finalization checks only for unread keys. |
| [Serde iteration](../umol-edn/src/serde/de.rs) | On `true 2 [`, the iterator for `i64` gives a conversion error, then `2`, then one parse error and stops. Conversion has already consumed a complete form. Parsing can fail inside one. |
| [Compact serializer](../umol-edn/src/serde/ser.rs) | Use one successful top-level serialization per buffer for a single value. Two calls writing `1` and `2` produce `12`. `into_string` returns the buffer as written, including partial output after failure. |
| [Configured output](../umol-edn/src/format.rs) | The writer copies `newline` and `indent` verbatim. For readable output use EDN whitespace that separates adjacent tokens. With both strings empty and `line_width = None`, native and Serde writers turn `[1 2]` into `[12]`. |

**Open values.** Callers who need a round trip supply names and payloads
that the intended reader accepts with the same meaning. For example,
`Edn::symbol("true")` prints as the boolean `true`. For `Edn` and
`DynEdn`, `Display` returns `fmt::Error` for a nonfinite float or a
malformed tag name, so `to_string` panics. Native configured output can
also panic on nonfinite floats. Serde serialization reports
`SerError::UnsupportedFloat` for them.

These contracts affect two planned fixes.

- **S0b.** A fallback description is safe inside `UnknownField`.
  [Serde identifier conversion](../umol-edn/src/serde/de.rs) passes the
  spelling to a visitor that can select a real field. With
  `#[serde(rename = "12")]`, the key in `{12 9}` selects that field.
  Even `"<unprintable>"` can be a field name. If formatting fails,
  return a conversion error before calling the visitor.
- **S1d.** A tag named `ex/ab'` in a vector makes
  `serde::to_string_pretty` panic when compact layout delegates to
  `Display`. Expanded layout writes the name verbatim. Using the
  configured writer for nested values makes both layouts follow its
  existing top-level rule. Keep tag spelling the caller's responsibility.

### Readable output and lost values

**S1 · Confirmed. Compact output can join two tokens.**
`serde::to_string(&('[', 1_i32))` emits `[\[1]`. The reader rejects
the character at byte 2. Pretty output is `[\[ 1]`. The other failing
characters are `(` and `{`. A struct with `a = '{'` and `b = 1` gives
`{:a \{:b 1}`. See `ser.rs:403–421,438–442,474–478,499–503,516–520,543,567`
and §§1, 8. Testing the last byte is cheap and works before another
delimiter. A character literal can end with exactly that byte.
Track whether the current container has emitted a member. Test sequence,
map, struct and variant output with numeric and identifier successors.

**L1 · Confirmed. Fixed-length readers can drop a suffix.**
`serde::from_str::<(u8,u8)>("[1 2 3]")` returns `(1,2)`. The same
happens for `[u8; 2]` and a pair tuple struct. `de.rs:342–370,555–584`
ignores the requested length. Serde treats the length as a hint
(`serde_core` 1.0.228 `de/mod.rs:1128–1140`). Decision 31 requires
the declared arity for fixed-length targets. The complete input length
is already available, so the check needs no second traversal.

**L2 · Confirmed. The tagged tuple path bypasses the length check.**
With a two-field variant renamed `app/Pair`, `{:app/Pair [1 2 3]}` fails
but `#app/Pair [1 2 3]` returns `Pair(1,2)` under default settings
(`de.rs:762–781`, §13, 271 Decision 18). Apply Decision 31 to both
representations and retain their existing container choices.

**L4 · Confirmed. Serde can manufacture an unreadable keyword from
readable input.** Requesting `EdnKeyword` from `12N` gives a keyword
printed as `:12N`, rejected by §9. `3.0M`, the symbol `a`, character `\a`
and `#app/x :k` also go through `String::deserialize`
(`edn.rs:139–143`, `de.rs:111–143`). The string case is intentional
for interoperability (`tests/parity.rs:86–92`). The wider coercion loses
the source type before the wrapper sees it, contrary to the typed
wrapper intent in 077. [Decision 37](271-edn-conformance-2026-12-12.md#serde-keyword-input)
restricts EDN input for the wrapper to keywords and strings. It leaves
string contents to the caller.

### Map keys and set members after conversion

These cases start with **distinct** source keys or members. Neither EDN
duplicate detection nor `LastWins` specifies what to do after a projection.
Changing parser validation cannot recover an overwritten entry.

| ID and verdict | Counterexample and boundary | Best defense and proposed disposition |
| --- | --- | --- |
| S2 · Confirmed | A derived unit enum `K { A }` accepts both `:a` and `"a"`. `{:a 2 "a" 3}` yields one entry in `BTreeMap<K,i64>`. With `bignum`, `{1 2 1N 3}` does the same for `num_bigint::BigInt`. `traits.rs:416–418,452–454,547–549,681–684`, §§13, 16. | Accepted loss. Keep ordinary collection into the target map. Callers who need both entries must choose a key type that preserves the distinction. EDN iteration order gives no preferred winner. |
| S3 · Confirmed | A `BTreeMap` mapping `None::<Option<u8>>` to 1 and `Some(None)` to 2 becomes `{nil 2}`. `traits.rs:291–297,427–431,463–467,559–563`. | Accepted loss. Callers who need both entries must choose distinct EDN encodings for their keys. Keep ordinary insertion and infallible `ToEdn`. |
| S4 · Confirmed | The same map through compact Serde produces `{nil 1 nil 2}`, rejected by default. Pretty and `to_value` keep only 2. `ser.rs:516–531,1007–1023`. | Callers must preserve distinct EDN keys. Keep direct output without a key table and ordinary insertion in tree output. |
| X1 · Confirmed | A `serde::EdnSet` containing the same two option values emits `#{nil nil}` compactly and `#{nil}` through a tree. `set.rs:115–132`, `ser.rs:328–333,417–421,892–897`, §14. | Callers must preserve distinct EDN members. Keep direct output without buffering a second set. |
| L10 · Refuted | `{:a 1 "a" 2 a 3}` becomes one entry in a Serde `BTreeMap<String,i64>`. `de.rs:111–143,647–676`. | The external visitor chooses both key coercion and insertion (`serde_core` 1.0.228 `de/impls.rs:1542–1544,1557–1563`). The EDN parser sees three distinct keys. Document the limitation and use `DynEdn` when distinctions matter. A second EDN duplicate table would miss this case. |

### Errors at the responsible operation

| ID and verdict | Evidence | Best defense and proposed disposition |
| --- | --- | --- |
| S5 · Confirmed | A map with `Edn::Float(f64::NAN)` as an unread key makes `EdnMapHelper::finalize` panic. Deserializing a struct from that tree via Serde also panics. `collections.rs:443–457`, `de.rs:536–544`, `display.rs:51–68`. | Text input excludes such floats. Open trees and callbacks have no such precondition (271:1064–68). 068 accepted `fmt::Error` on bad values, but `to_string` panics on that error. Fall back to a safe key description when reporting an error. Check nested keys too. |
| S6 · Confirmed | On this 64-bit host `usize::MAX.to_edn()` panics even with `bignum`. `traits.rs:108–117,139–177` and `error.rs:10–12` promise infallibility. | Keep `usize` support. Document the caller's responsibility to supply a value that fits in `i64` and the existing panic outside that range. |
| S7 · Reduced | Compact `u64::MAX` writes `18446744073709551615`. `to_value` reports `OutOfRange` and so does pretty output. With `bignum` the typed reader rejects the promoted integer. `ser.rs:178–182,653–661`, `de.rs:487–503`, §5. | The spelling is valid for a wider consumer. Use the tree writer's `i64` ceiling in all layouts. This adds one comparison to compact `u64` output. Larger values require explicit `serde::EdnBigInt` with `bignum`. |
| S8 · Open question at review | `1e100` becomes positive infinity via both typed `f32` readers, `traits.rs:198–209` and `de.rs:506–518`. | Resolved by Decision 30. §6 requires finite `f64` input. Keep the ordinary Rust cast to `f32` in both readers. |
| S9 · Confirmed | A callback returning `TagReaderFailed` with offset 1 as in `tests/tags.rs:382–399` reports byte 1 inside `88` for `88 #app/fail 7`. The tag name begins at 4. `config.rs:17–22`, `parser.rs:659–679`, §0. | [Decision 40](271-edn-conformance-2026-12-12.md#tag-reader-errors) keeps callback errors unchanged. The callback supplies the offset. Document this limit and keep dispatch as it is. |

**L3 · Open question at review. Sets as positional values.** Two runs
converting `#{1 2}` to a Serde pair yielded `(2,1)` and `(1,2)`.
Decision 31 retains this behavior. Section 14 leaves iteration order
unspecified and `de.rs:136–140` exposes that order to sequence visitors.

**S11 · Confirmed. Token dispatch repeats checks.** `parser.rs:185–193,656`
has already established the exact byte when `291,468,514,536,558,592,655`
parse it again. The same is true of closing branches at `525,547,569,603`.
A Winnow literal combines checking and consumption idiomatically. Where
the only caller has proved the byte and the input has not moved, consume
it directly as at line 163. This is a class 3 simplification, with no
measured speed claim. Recheck delimiters and offsets when separating
the grammar.

**S12 · Reduced. Array conversion.** `traits.rs:336–346` checks the
length, maps each element once and converts the vector into an array.
Safe conversion still checks length and early rejection avoids converting a
wrong-sized input. Only the second, unreachable user-facing `Custom` error
is misleading. Keep the safe operation. Treat its success as an internal
consequence of the first check, under [containing fallibility](../docs/development/data-types.md#containing-fallibility).

### Decimal keys

**L5 · Confirmed.** Under `bignum`, a parsed scalar `1e100000M` requested
9 bytes. In `#{1e100000M}` the operation requested **200,223 bytes**,
peaked at 200,009 and retained 212. `#{1e10M}` requested 243 bytes.
This comes from `bigdecimal.rs:25`, `edn.rs:700` and `collections.rs:115`
delegating to [BigDecimal 0.4.10 hashing](https://docs.rs/bigdecimal/0.4.10/src/bigdecimal/lib.rs.html#1058-1076).
The implementation appends exponent-many zeros for a negative scale.
Delegation usually keeps equality and hashing consistent. It needlessly
expands the magnitude here.

**L5a · Confirmed.** The same implementation can break the totality
requirement of 271:1064–1068. No malformed input is needed. With
overflow checks on,
`read_string("1e9223372036854775808M")` returned a value with scale
`i64::MIN`. Hashing that value panicked on negation. This is an accepted
value failing at use, independently of the choices for open construction.

**L6 · Confirmed.** The same hash also drops scale information for a
different family. The 128 distinct values `1e-kM` for `k` from 1 to 128
produced one `DefaultHasher` digest. They remained distinct set members.
Collisions are permitted, so this is an efficiency finding only.

Prefer an upstream solution if available. Otherwise hash the coefficient
with decimal trailing zeros removed and its correspondingly adjusted scale.
Give zero a single representation. Compute the adjustment in a wider
temporary so that an extreme scale remains representable. Simply calling
`normalized()` in 0.4.10 risks subtracting from `i64::MIN` for a
coefficient of 10 (`lib.rs:917–927` in that dependency). Do this only
when hashing, through the existing wrapper shared by owned and borrowed
keys. Leave the stored value untouched. Verify `1M`, `1.00M` and
`100e-2M` as equivalent keys, check the minimum scale and measure the
two exponent families. Do not prescribe distinct hashes for unequal values.

## Interfaces and generated code

The [review skill](../.agents/skills/review-cycle/SKILL.md#production-use-names-and-method-boundaries)
asks which operations users can complete, which require repeated work and
which boundaries combine unrelated duties. A single call site alone does
not decide this. For example, `read_value_slice` returns a meaningful source
span even if most callers immediately parse it. Its unnecessary materialization
belongs to L7. The two phases of generated named-field handling are coupled
by a table of delayed slices. S6a.3 already addresses that split.

### Derives

All examples below used the exported derive macros from a separate Rust
source file. The [attribute table](../umol-edn/src/lib.rs#L112-L143)
is the public contract. No user field names or predicate paths in these
examples are reserved.

| ID and verdict | Observable result | Defense and proposed check |
| --- | --- | --- |
| V1 · Confirmed | For `enum E { Value(#[edn(skip)] String) }` the derived writer emits `{:value "secret"}` for `E::Value("secret".into())`. The positional reader also consumes the field. `M/derive_to_edn.rs:122–177`, `M/derive_from_edn.rs:291–386`. | [Decision 38](271-edn-conformance-2026-12-12.md#native-derive-attributes) omits skipped fields and defaults them on input. Check the emitted positions and both readers, including the case where the only field is skipped. |
| V2 · Confirmed | With container `#[edn(default)]` on `enum E { Named { n: i64 } }`, `{:named {}}` fails with a missing field. `M/derive_from_edn.rs:56–75,416,641–681` parses the flag and passes `false`. | [Decision 39](271-edn-conformance-2026-12-12.md#native-derive-attributes) gives named variants the struct rules for missing, optional and skipped fields. Verify both readers. |
| V3 · Confirmed | A named enum field `#[edn(rename="field")] __inner: i64` conflicts with the generated map. Rust reports E0308 at the generated conversion. `M/derive_to_edn.rs:183–229`. | Rare field, valid key. Renaming the EDN key cannot fix Rust shadowing. Give generated locals hygienic identities. Compile and inspect the emitted map. |
| V4 · Confirmed | With a function `is_zero`, an enum field `#[edn(skip_if="is_zero")] is_zero: i64` hides the predicate, E0618 at `M/derive_to_edn.rs:204–209`. | Qualifying the function works. Avoid imposing that workaround by binding the pattern to a generated name. Verify both predicate outcomes. |
| N1 · Confirmed | A struct field `#[edn(skip_if="m")] n: i64` and a predicate function `m` hit E0618 because the writer introduces a map called `m`. `M/derive_to_edn.rs:92,113`. | `self::m` works. Use the same mixed-site technique as `M/derive_from_edn.rs:98` for the map and its references. Check both outcomes. |

### API and module boundaries

| ID and verdict | Evidence | Defense and proposal |
| --- | --- | --- |
| V5 · Confirmed | The exported `serde::EdnSerializer` has `new` and `Default`, but its serialization result is `()` and its output private. Only `serde::to_string` extracts it (`ser.rs:28–32,62–83,93–139`). | Keep the public serializer for generic Serde callers. Decision 32 adds `into_string` to return the accumulated text without a copy. An error may leave partial output. |
| V8 · Confirmed | `serde.rs:21–25` exposes pretty and configured output via `formatter.rs:351–361`, which only forward to `ser.rs:49–60`. | Grouping layout APIs is useful. The public group can import from `ser` directly and remove the return dependency on Serde from the formatter. Check import paths in both builds. |
| V9 · Confirmed | `de.rs:303–332,633–713,790` keeps two copies of the pending key/value protocol for maps and structs. | Struct identifiers differ, but the requesting seed selects `deserialize_identifier`. Reuse map access and preserve outer shape checks. Exercise mixed key types and struct variants. |
| V10 · Confirmed | `list.rs:136–173` and `set.rs:151–188` each implement a stateless seed to call `T::deserialize`. | Stateful seeds are useful. These carry no data. Use `next_element::<T>()` as in `tagged.rs:102–108` and check nested conversion errors. |

### Visibility map

**Decision.** Adopt the module boundaries and visibility below under the
[module guide](../docs/development/code-reviews.md#review-areas).

The reviewed revision contained 51 `pub(crate)` declarations, including
18 modules, 17 functions, eight constants, three structs, three enums,
one alias and one tuple field. No `pub(in ...)` or `pub(super)` was found.
After S6a, `6e3835457` has 60. The net increase comes from four shared
parser functions and five cursor methods.

| Owner | Private within the group | Exposed across the boundary |
| --- | --- | --- |
| Crate root | Declare internal modules with plain `mod`. | Root imports for native symbols and macros. One `serde` namespace for adapters and wrappers, including those available without the feature. Keep [import tests](../umol-edn/tests/import_paths.rs) aligned. |
| [Parser](#reader-boundary) | Shared grammar and context in the parent. Tree reading and the native cursor in separate children. Keep depth, default configuration, token scanning, byte positions and Winnow error conversion private to the family. | Re-export the public readers and cursor once. Formatting needs only the whitespace and tag name predicates, `is_ws` and `is_valid_tag`. |
| Native conversions | Keep `FromEdn` and `ToEdn` together in `traits.rs`, with `traits::read_sequence_start` private to that module. | Keep `try_consume_nil`, `read_symbol`, `read_char` and `read_f64` as `pub(crate)` cursor methods. They need direct access to the input and byte position. |
| [Values and collections](#values-collections-and-tags) | Import `EdnBigDecimal` from its defining module instead of through `edn.rs:24`. Keep cached sort keys private in `collections`. | Keep `collections::sort_by_edn` available to `format`. |
| [Built-in tags](#values-collections-and-tags) | Keep the timestamp spelling check private in `tags`. | Share `TagKey` and `TagKey::new` with `edn` and `collections`, and `tags::parse_inst` with the tree reader under `jiff`. |
| [Native formatting](#native-formatting) | Keep width calculation, layout and sorting buffers private in `format.rs`. | Export `FormatConfig` at the crate root. Keep `format::format_char` available to the compact Serde writer. |
| Serde | Keep all eight token constants private in the [Serde module](#serde-module). Keep the visitors, the `DynEdn` field and the value carrier with their owners. | Preserve the public imports under `umol_edn::serde` and the feature requirements of each item. |

Across all features this design leaves 11 `pub(crate)` declarations in
`umol-edn`. The count includes two lexical predicates, four cursor
methods, three declarations in `tags`, `collections::sort_by_edn` and
`format::format_char`.

Move long inline suites to private test children, particularly in `de`,
`ser` and `format`. Use `pub(super)` for tests only if needed.

The chosen lifetime on `TagFn` permits borrowing from one payload per call.
Replacing it with owned strings would change that ability. The native
keyword reader always borrows its result.
[Decision 35](271-edn-conformance-2026-12-12.md#borrowed-keyword-names)
exposes that guarantee as `&'de str`. The mixed reader can decode string
escapes and keeps `Cow`. No evidence here justifies replacing
`Edn::iter`’s boxed heterogeneous iterator or introducing more wrapper types.

### Values, collections and tags

**Decision.** Keep three separate modules. [edn.rs](../umol-edn/src/edn.rs)
owns `Edn`, `EdnKeyword`, `EdnSymbol` and their value operations.
[collections.rs](../umol-edn/src/collections.rs) owns the containers,
borrowed lookup through `EdnKeyRef` and collection ordering.
[tags.rs](../umol-edn/src/tags.rs) owns built-in tag interpretation
and conversion.

With `jiff` enabled, `#inst "2026-02-01T00:00:00Z"` and
`#inst "2026-02-01T01:00:00+01:00"` denote the same instant. A map
must find the stored key through either spelling. `TagKey` gives value
comparison, hashing, borrowed lookup and cached sorting the same
interpretation while the tree retains the original text. The tree
reader uses `tags::parse_inst` to report invalid timestamps. Both
operations use the private `tags::is_inst_format` check.

### Serde module

**Decision.** Keep [serde.rs](../umol-edn/src/serde.rs) available in every
build. It owns the public exports and the eight private token constants.
Each private child retains the feature requirements of its contents.

| Required feature | Children of `serde` | Contents |
| --- | --- | --- |
| None | `dyn_edn`, `list`, `set`, `tagged` | `DynEdn`, `EdnList`, `EdnSet` and `EdnTagged` with their native conversions |
| `bignum` | `bigint` | `EdnBigInt`, the wrapper for `BigInt` |
| `serde` | `de`, `ser` | Deserialization and serialization functions and adapters |

Keep `EdnKeyword`, `EdnSymbol` and `EdnBigDecimal` with the native values.
The tree stores `EdnBigDecimal` directly. Preserve its public export as
`serde::EdnBigDecimal` whenever `bignum` is enabled. Move the Serde trait
implementations and visitors for all three types under `serde`. Gate all
Serde trait implementations on the `serde` feature.

Keep `ValueVisitor` and the inner field of `DynEdn` private in `dyn_edn`.
Move `ValuePayload`, `ValueCarrier` and its access implementations into
`de`, where the carrier is constructed. Keep the constructor and
`de::visit_cow_str` private. Together with the tokens, this removes all
14 `pub(crate)` declarations in `serde`, `dyn_edn` and `de` at `6e3835457`.

Use the associated iterator of `EdnSeq` in `de` and remove the exposed
`EdnSeqIntoIter` alias. Keep `EdnTreeSerializer` and its five associated
serializers private in `ser`.

### Native formatting

**Decision.** Group both writers in [format.rs](../umol-edn/src/format.rs). Keep
`Display` and `Edn::to_string_with` as separate entry points. Both use
the same scalar spelling and can share private sorting buffers. Collection
comparison also uses the cached keys, so `collections` owns the ordering
and exposes only `collections::sort_by_edn` to the writers.

Re-export `serde::to_string_pretty` and `serde::to_string_with` directly
from `ser`. Both build a tree for configured layout. Compact Serde output
writes directly into its own buffer and uses `format::format_char` for
characters. Native formatting has no dependency on Serde.

### Renamed dependencies

All three macros generate paths through `::umol_edn`. With the dependency
renamed, `edn!` and both derives failed to compile with E0433 unless the
caller restored the original name with `extern crate`.

**Decision.** Resolve the caller's Cargo dependency name automatically
with [proc-macro-crate](https://docs.rs/proc-macro-crate/). A probe
resolved `edn` for both direct and workspace-inherited aliases and
`umol_edn` for the existing graph-IR dependency. This costs five or six
additional build-time packages in the two dependency graphs checked.
The default build is unchanged. The lookup runs during macro expansion.

### Signature limits to discuss separately

- `traits.rs:358–398` describes tuples up to arity eight. Native
  implementations exist for 2, 3, 4, 6, 7 and 8. The five-tuple probe
  failed for both traits. The public contract does not specify a range.
  [Decision 34](271-edn-conformance-2026-12-12.md#native-tuples) adds
  lengths 1 and 5 for a contiguous range of 1–8. Enum tuple variants
  are generated separately.
- `struct R<'a> { name: Cow<'a, str> }` with derived `FromEdn` fails
  with E0726 and E0261. Manual implementations can borrow. Both derives
  emit bare names without generics or where clauses
  (`M/derive_from_edn.rs:56–75,126,523,619`, `M/derive_to_edn.rs:50–60,111,250,298`).

**Generic derive trial under [Decision 33](271-edn-conformance-2026-12-12.md#generic-derives).**
With bounds on type parameters, the trial passed the borrowed record,
escaped text, recursive `Vec<Node<'a, T, N>>`, `[T; N]`, defaulted fields,
a concrete skipped cache, a where clause, an enum and a transparent wrapper
using `'de`. It failed on the generic skipped cache below. Both derives
required EDN traits on `C`, though only the reader needs `C: Default`.
Blindly bounding every field instead makes the recursive example cyclic.
Distinguishing parameters used only by skipped fields from those needed
for conversion requires inspecting type uses. That exceeds the agreed
limit. The trial code was removed. Use manual implementations for generics.

Keep these cases together in a future compile test. Check borrowing on
both read paths for `R` and instantiate `Cached<i64, Cache>` with a cache
that implements only `Default`.

```rust
#[derive(FromEdn, ToEdn)]
struct R<'a> {
    name: Cow<'a, str>,
}

#[derive(Default)]
struct Cache;

#[derive(FromEdn, ToEdn)]
struct Cached<T, C> {
    data: T,
    #[edn(skip)]
    cache: C,
}
```

## Nomenclature

The [nomenclature guide](../docs/development/nomenclature.md), the
[review skill](../.agents/skills/review-cycle/SKILL.md#production-use-names-and-method-boundaries)
and the [test guide](../.agents/skills/test-writing/SKILL.md) apply to
private bindings, errors and tests as well as exports. N1 appears with
the other derive failures. Decision 36 covers the public field rename in N2.

| ID and verdict | Claim | Defense and disposition |
| --- | --- | --- |
| N2 · Confirmed | `allow_unknown_tags = false` keeps an unknown `#ex/t 1` and rejects a registered `#double 5`. `config.rs:79–82`, `parser.rs:659–678`. | Qualification precedes lookup. Rename the field to `allow_unqualified_user_tags` and preserve Decision 17's behavior. Keep the matrix at `tests/tags.rs:351–380`. |
| N3 · Confirmed | The cursor’s `skip_ws` consumes seven bytes of `#_ [1] 2` and can fail on `#_ [` at byte 4. `streaming.rs:56–67,106–126`. | Comments and discards both yield nothing. Only a discard here requires structural parsing (§§1–3). Use the existing `skip_ws_and_discards` terminology of `parser.rs:144–165` and state the consequence for peek operations. |
| N4 · Refuted | Using `name()` as a lookup key can select the wrong entry for `:ns/a`. | §§9–10 define namespace and name separately. `edn.rs:37–65,150–178` supplies `as_str` for the complete spelling required by `collections.rs:262–265`. The component names are accurate. |
| N5 · Refuted | `:id/1` and `#id/1 2` both report `InvalidSymbol` at byte 1. | §§9–10, 15 use symbol grammar after the prefix. The separate tag-start restriction has its own failure at `parser.rs:231–232,254–261`. No additional error variants follow. |
| N6 · Refuted | Two `EdnStreamDeserializer` types mean a native cursor and an iterator of Serde results. | 271:1052–1054 distinguishes these interfaces. The public paths in `lib.rs:193`, `serde.rs:16–19` and `tests/import_paths.rs:14–20,29–33` disambiguate. Wider entry-point naming is open in 164:73–78. |
| N7 · Refuted | `is_inst_format` accepts `xxxx-xx-xxTxx:xx:xxZ`. | `tags.rs:25–39,44–73` uses a punctuation prefilter. Both consumers immediately parse with Jiff. The [classification rule](../docs/development/nomenclature.md) permits that distinction. |
| N8 · Confirmed | `test_edn_map_ord`, `collections.rs:966–975`, names the trait. | It exercises both orderings. The test guide calls for the method. Prefer `test_edn_map_cmp`. |
| N9 · Confirmed | `test_edn_set_ord`, `collections.rs:1025–1034`, has the same problem for a separate implementation. | Both directions matter. Retain them under `test_edn_set_cmp`. |
| N10 · Confirmed | `test_display_nested_collections`, `display.rs:230–244`, omits the type and method. | It reparses too, but exercises `Edn::fmt`. Prefer `test_edn_fmt_nested_collections`, as at line 288. |

The three test names date to `8c57e5cc2` after the September convention.
The broader migration is older. Of 817 `fn test_*` declarations, 645
predate September. When working on the relevant tests, use operation and
case names, preserve the minimized examples and remove labels based on
prior failures. `tests/property.rs:175,207` predates the November guide
on naming comparison helpers. Describe recursive and sequence comparison.
Keep test imports local to the test module.

For the same migration, separate the classification in the payload-bearing
`FieldKind` from its common type in `FieldInfo` (`M/derive_from_edn.rs:689–700`).
Revisit `EdnKeyRef::str_` alongside `Edn::string` only if revising public
names. The spelling was explicitly selected in 068:530–534. The native
and Serde set types express the same EDN concept at distinct public paths.

## Cost of representation and formatting

The [priority order](../docs/development/code-reviews.md#priority-order)
puts forced copying and re-parsing ahead of local tuning. These figures
use the same release build and allocator as the reader measurements. A
request is the size asked of the allocator, including replacement buffers.
It is distinct from peak live memory and from the size of the result.

### Ownership and collection adapters

| ID and verdict | Evidence | Defense and proposal |
| --- | --- | --- |
| V6 · Confirmed | For `Edn` and `DynEdn`, native `from_edn_str` peaks at 98,304 bytes on the flat vector. Parsing once peaks at 49,152. Both retain 49,152. `traits.rs:94–96,568–571,618–622,637–640,660–663` and `dyn_edn.rs:137–140` do this for values and native containers. | A borrowed tree can require a clone. The text method already owns one. Return it, move out the requested collection, or convert to owned once. Check borrowed strings, escapes and the wrong shape. Keep the explicitly borrowed Serde conversion in 077 separate. |
| V7 · Confirmed | `clone().into_owned()` traverses twice and rebuilds maps, sets and tag boxes. `traits.rs:574–576,631–634,650–652,673–675`, `dyn_edn.rs:112–115,137–140`, `edn.rs:590–610`, `collections.rs:296–303,503–505`. For `{:a 1 :b 2}`, cloning requested 396 bytes and `to_edn` requested 794, retaining 398. For `#a/b #a/b #a/b 1` the figures were 144, 297 and 153. | Owning the names requires bytes. The intermediate containers add independent work. Consider building the owned copy directly in one traversal. Flat vectors can already reuse storage. `DynEdn::to_edn` itself just clones. |
| X2 · Confirmed | A Serde set passes through `Vec<Edn>` en route to `Vec<DynEdn>` and a new set. `de.rs:225–228`, `dyn_edn.rs:348–354,470–473`. For a set of integers 0 through 1,023, `serde::from_str::<DynEdn>` requested 548,449 bytes. Giving the parsed set directly to the same vector visitor then rebuilding the set requested 499,288. | A sequence interface is required. The set already provides one at `de.rs:136–140,586–602`. Eliminate the intermediate vector and verify nested sets and tags. The difference includes a nine-byte token. Both retained 100,360 bytes and peaked near 200 KB. |
| L11 · Confirmed | `de.rs:560–602,633–713` withholds exact iterator lengths. Deserializing the flat vector into `Vec<i64>` took 18 requests and 114,464 bytes. Passing the same parsed elements through Serde’s `SeqDeserializer` with an exact hint took 10 and 106,304. Both peaked at 57,344. | Hints are advisory. `serde_core` 1.0.228 `de/impls.rs:1161,1570` and `dyn_edn.rs:309–320` use them. Forward cheap remaining counts from the tree and check partially consumed containers. Never scan a stream for a hint. |
| V11 · Confirmed | Struct serialization to trees copies each static field name at `ser.rs:1036–1044`. | Ownership simplifies generic keys. The key here is static. Borrow it as the struct variant path does at `1062–1068`. Verify the resulting key storage. |

### Formatting

**S10 · Confirmed. Nested controls disappear.** Set `commas = true` and
`compact_maps = false`. The map `{:a 1 :b 2}` expands with a comma
on its own. Inside a vector it prints as `[{:a 1 :b 2}]`. Compact parents
use ordinary `Display`, including with a sorted root. A single-line parent
could explain flattening, but cannot explain losing punctuation.
`formatter.rs:25–44,97–122,253–263,293–306,331–340` promises per-kind
controls. Respect the same settings while estimating width and writing.
Cover nested sequences, maps, sets and tags, including a comma that puts
the parent over the width. This applies to Serde via `ser.rs:54–59`.

**L8 · Confirmed. Temporary strings.** With width 4,096, the flat vector
renders identically under `to_string_with` and `Display`. The former
made 1,034 requests for 16,376 bytes, the latter 10 for 8,184 bytes.
Both peaked at 4,096. Reusing established display logic is sensible.
`formatter.rs:89–90,260,337` first produces a string per element.
Write scalars into the destination as at line 305. For nested items use
the configured writer. S6a.6 covers unsorted reference vectors. Apply
the same iteration rule to set width calculation in the
[formatter work here](#s1--readers-and-formatting).

**L9 · Confirmed. Per-character formatting.** `display.rs:90–103` uses a
simple Unicode loop. §7 has five escapable ASCII bytes. A second `Display`
implementation copied each unchanged slice with `write_str` between those
bytes. The boundaries are always UTF-8 boundaries. The following results
include `to_string` and destruction, with identical output checked first.
Each batch ran one million divided by the input byte count iterations.

| Input | Current | Copy spans | Compact Serde |
| --- | ---: | ---: | ---: |
| 4,096 ASCII letters | 24.15 µs | 3.60 µs | 5.79 µs |
| `abc` and LF repeated 1,024 times | 22.22 µs | 11.47 µs | 6.01 µs |
| 2,048 lambdas | 12.70 µs | 3.51 µs | 5.12 µs |
| Backslash and double quote | 35.7 ns | 36.6 ns | 24.3 ns |

This supports a small change in `Display`. The short dense case and the
separate Serde writer argue for measuring them independently. One common
implementation is optional.

### Algorithms and dependencies

- **Scanning.** `parser.rs:121–141,409–453` already uses
  [memchr2](https://docs.rs/memchr/latest/memchr/fn.memchr2.html) for
  CR/LF and for quote/backslash. Keep those searches. `scan_number`
  already encounters the decimal point and exponent in `307–392`.
  Returning the category could save the subsequent `memchr3` scan.
  The tradeoff is a more complicated scanner result for short tokens.
  Compare full number-heavy inputs before changing its interface.
- **Float conversion.** [fast-float2 0.2.3](https://docs.rs/fast-float2/0.2.3/fast_float2/)
  is in the lockfile and used by [CTfile](../umol-io/src/ctfile/parser/utils.rs).
  That still adds a dependency for a standalone EDN build. On eight short
  inputs, standard conversion took 62.76 ns per group, fast-float2 51.74 ns
  and eight whole `read_string` calls 265.55 ns. On eight longer or extreme
  inputs the figures were 114.79, 116.18 and 338.60 ns. The two converters
  returned identical bits for these 16 spellings. These are separate
  timings, with 50,000 groups per conversion batch and 20,000 for the
  reader. The [follow-up](#number-conversion-after-s6a) measures both
  converters inside the readers.
- **Allocation.** An arena can suit a caller retaining many nodes until
  a single reset. It changes lifetime and ownership constraints for
  `Edn`, `into_owned`, tags and `DynEdn`. Escaped strings and hash tables
  still need storage. [Bump allocation](https://docs.rs/bumpalo/latest/bumpalo/)
  also requires a plan for destructors when resetting the arena. Remove
  unwanted trees first. For a genuine retained-tree workload, measure
  node counts, retained bytes, reuse and teardown before changing storage.
- **Collections.** An `Edn` here is 48 bytes. Inline storage for small
  containers can make every element larger or require indirection for
  recursive values. A vector of pairs saves a table on tiny maps but
  requires linear equality scans for uniqueness and lookup. `IndexMap`
  maintains insertion order, which neither determines sorted output nor
  implements EDN equality. Preserve hash lookup and borrowed queries.
  S6a.6 covers singleton comparisons. The [formatting trials](#sorting-and-hashing-after-s6a)
  change only the temporary references used for sorting.
- **Build cost.** Before S2a the [manifest](../umol-edn/Cargo.toml)
  enabled Serde derive on both the normal and development dependencies.
  Only tests use these derives. S2a removed `serde_derive` from the
  normal dependency graph with `serde` alone. `thiserror` still brings
  in procedural macro infrastructure. The effect on compile time and
  binary size is unknown.

The short float group was `3.14 -1.25 0.1 0.035 +2.0 42.007 1000.8 -0.1e3`.
The other was `-8.567302343334e-12 6.67430100102930e-11 3.141592653589793 5e-324 1.7976931348623157e308 1.32e69 0.1234567890123456789 1.0000000000000001`.

### String output after S6a

At `6e3835457`, two searches cover every byte that needs escaping on
output. Use `memchr2` for double quote and backslash and `memchr3` for
LF, CR and tab. The readers already use `memchr2` for CR/LF in comments
and quote/backslash in strings.

These are isolated string operations on 4,096 bytes of ASCII, in µs.
The first alternative visits each match with the two search iterators.
The second copies or measures plain strings directly and falls back to
the existing writers or a byte count for escaped strings. The compact
writer also reserves space for the quoted string on the plain path.
Ranges span two runs of 16 interleaved batches each, using the median
per run with `rustc -O` on Apple silicon.

| Operation | Input | Current | Visit matches | Check for plain text |
| --- | --- | ---: | ---: | ---: |
| `Display` | Plain | 23.47–23.70 | 0.50–0.52 | 0.47–0.48 |
| `Display` | One tab in the middle | 23.40–23.45 | 0.55 | 22.19–22.53 |
| `Display` | Every fourth byte LF | 19.86–20.21 | 10.25–10.31 | 18.08–18.14 |
| Compact Serde | Plain | 5.62–5.63 | 0.46–0.52 | 0.31 |
| Compact Serde | One tab in the middle | 5.60–5.62 | 0.48–0.56 | 5.69–5.70 |
| Compact Serde | Every fourth byte LF | 5.28–5.36 | 10.07–10.21 | 5.35 |
| Width | Plain | 4.77–4.84 | 0.23 | 0.23 |
| Width | Every fourth byte LF | 4.13–4.26 | 7.80–7.99 | 1.93–1.99 |

Visiting matches works well for `Display` on long strings. For compact
Serde and width, the plain string check gives up speed on sparse escapes
to keep dense escapes cheap. Both approaches can cost more on short
strings. Visiting matches raised `Display` time for a backslash and a
quote from 22 to 36 ns. The plain string check raised compact output
time for `phenol` from 26 to 29–32 ns.
All variants agreed on output bytes and widths for 4,096 cases varying
the UTF-8 prefix and the sequence of escaped and unescaped characters.

### Number conversion after S6a

**Decision.** Keep standard `f64` conversion in both readers. Omit
`fast-float2`, including as an optional feature. Its effect on complete
reads varied with the input and build.

At `6e3835457`, substituting `fast-float2` 0.2.3 in `parser::parse_float`
kept the EDN scanner, whole-token conversion and finite check. Of 100,000
sampled bit patterns, 99,957 represented finite values. After `zmij`
printed these, both readers recovered every bit with either converter.

Using the same timing method, vectors of 1,024 long or extreme numbers
took about 6% less time with either one or 16 codegen units. For
`Vec<f64>` read directly from 1,024 varied signed decimals with four
fractional digits, the change saved 10–11% with one codegen unit and
cost 10% with 16. Reading 128 maps containing names, coordinates and
integer IDs into a tree changed by less than 2% in both builds.

Separately, carrying the number kind out of the scanner eliminated the
`memchr3` rescan. With standard conversion this saved 5–10% on the tree
reader's integer vector. The direct integer reader already skips the
rescan. This change can be evaluated independently of float conversion.

### Integer output after S6a

**Decision.** Use `itoa` for `Edn::Int` in `Display`. Compact Serde output
and width calculation already use it. In two runs each with one and
16 codegen units, formatting 1,024 integers took 37–39% less time for
short integers and 27–28% less for 14–19 digit magnitudes. Output
matched byte for byte, including both `i64` limits.

### Sorting and hashing after S6a

**Decision.** Skip the sorting buffer for empty and singleton maps
and sets in both `Display` and configured output. Keep `Vec` for larger
sorted collections. The tree representation, ordering and output bytes
stay the same.

The `SmallVec` trial kept up to four key–value reference pairs per map
or four member references per set inline during sorted output. Larger
collections used the heap.

The `:input` values in 4,219 [resolution fixtures](../umol-graph/tests/resolution/data)
and 61 [kekulization files](../umol-graph/tests/kekulization/data)
contained 11,827 maps and no sets. Of these maps, 287 had one entry,
3,021 had two, 8,480 had three and 39 had four. A capacity of three
covered 99.7%. Four covered every map. The [Datalog file](../umol-edn/benches/datalog.edn)
had just one set, with two members. It gives little guidance on set capacity.

Formatting the 4,280 pre-parsed values with `Display` and `itoa` took
2–6% less time with four slots than with `Vec`. Three slots came within
1% of four. Bypassing the buffer only for singletons saved 29–41% on
batches of singleton maps or sets but changed the molecular batch by
less than 2% either way. All five variants (`Vec`, singleton bypass and
capacities two, three and four) produced identical bytes. The trials
measured the two changes separately.

**Decision (S1j).** Keep `Vec` for sorting buffers. The measured gain
from `smallvec` is too small to justify another Cargo feature and a
second build configuration to test and maintain.

`hashbrown` already uses `foldhash` for table lookups. The separate
[map and set hashes](../umol-edn/src/collections.rs) run when hashing
a whole collection, including as part of a key or set member. Changing
the inner hasher saved 14–23% when reading synthetic sets of 256 maps
or sets. Across all 4,281 `.edn` files, no map or set occurred anywhere
inside a key or set member. No change to hashing is planned.

### Cost of validating Serde names

A standalone check ran the existing keyword scanner and required full
consumption of every field or variant name. It rejected `bad key` and
`id/1` and accepted `geom/é`. Each batch repeated a vector of 1,024 values
500 times for the isolated scans, 100 for current compact output or
40 for current tree construction. Times are per vector.

| Shape | Scans alone | Compact | Tree |
| --- | ---: | ---: | ---: |
| `Scalar(5)` | 8.27 µs | 12.07 µs | 82.20 µs |
| `Vector` of 64 ones | 8.19 µs | 326.47 µs | 359.01 µs |
| `atoms` containing C and O, `bonds` containing one triple of strings | 14.03 µs | 57.71 µs | 356.57 µs |

These are independent loops. They cannot predict the incremental cost of
an integrated check. Repeated static names make the scalar case especially
sensitive. Keep the [existing caller contract](271-edn-conformance-2026-12-12.md#serde-enum-representation)
for Serde field and variant names. Invalid names can produce unreadable
output. Keep the native compile-time checks. L4 concerns typed keyword
input and remains separate.

## Documentation

The [documentation rule](../docs/development/code-reviews.md#review-areas)
and [contract skill](../.agents/skills/data-type-contracts/SKILL.md)
distinguish individual incorrect statements from adoption of later
conventions. D1–3 and D13 confirm observations in 271:1024–1034.

Across all features the public inventory had 14 free functions, 136
inherent methods and three trait methods, excluding repeated implementations
and the macros. **52 of 153** had direct doc comments. Of 32 direct
`Result` signatures, 31 had prose and only `EdnMapHelper::finalize`
had an `Errors` section. One `Panics` section covers `edn!`. Neither
derive has its own item prose. Four sections state semantic properties.
The absence of `Assumes` and `Establishes` headings alone does not
justify repeating type-wide conditions at every method.

| ID and verdict | Evidence | Defense and correction |
| --- | --- | --- |
| D1 · Confirmed | [README](../umol-edn/README.md) lines 59 and 73 import missing root functions. | 077:886 described the old layout. Use `umol_edn::serde` with the feature enabled, as in `tests/import_paths.rs:14–17`. Compile both examples. |
| D2 · Confirmed | README lines 52–55,83 promise tree-free Serde. `de.rs:28–42` builds a whole map for `Person`. | Even the iterator at lines 95–102 visits a tree per form. Describe the distinction in the [reader table](#which-readers-actually-stream). |
| D3 · Confirmed | `lib.rs:30–32,41–44,76–77,102–103` has 15 Serde and two big-number link failures with default features and warnings denied. | All-feature docs pass. Use conditional links or plain names, checking default, Serde, big numbers and all features. |
| D4 · Confirmed | README line 76 predicts a newline. The example printed `[1 2 3]`. | Larger forms do wrap. Show the actual default at `formatter.rs:46–58,253–263,394–398` or set a narrower width. |
| D5 · Confirmed | `lib.rs:38` says `ToEdn` borrows from the receiver. `traits.rs:104–105` says there are no borrows. | The receiver is borrowed, while the result can outlive it. `String` is cloned at lines 249–252. A derived unit variant can borrow static data at `M/derive_to_edn.rs:132–135`. State both cases. |
| D6 · Confirmed | `traits.rs:74–79` asks tree implementers for `EdnError`. `bool::from_edn(&Edn::Int(1))` gives `DeError::TypeMismatch`. | The text method wraps the error at lines 94–97. Name the narrow error on the tree method. |
| D7 · Confirmed | `lib.rs:29`, `de.rs:25–27` imply fused native conversion. `Vec<i64>` inherits a tree conversion at `traits.rs:94–97,300–313`. | Overrides are possible. State the default and identify specialized cases. |
| D8 · Confirmed | `lib.rs:24,81–88` describes a zero-copy tree. `parser.rs:420–453` owns decoded text for `"a\nb"`. | The example borrows ordinary input. Qualify the claim by the need for unescaping and distinguish collection storage. |
| D9 · Confirmed | The round-trip law at specification lines 512–516 lacks a reader domain. A callback retaining `app/t` and incrementing its integer changed `#app/t 0` to `#app/t 1` and then `#app/t 2` when reparsed. | The natural reading assumes the empty registries in [the fuzz target](../umol-edn/fuzz/fuzz_targets/fuzz_roundtrip.rs). Specify matching reader settings without transforming callbacks. Keep the callback contract at `parser.rs:677–679`. |
| D10 · Confirmed | `lib.rs:69–73`, `serde.rs:3–6` promise foreign-format fallback generally. `DynEdn::parse("{[1] 2}")` succeeds. JSON serialization fails on the sequence key. | Examples at `dyn_edn.rs:705–736` work for compatible shapes. Limit the claim to representable targets, as required by `serde_json` 1.0.157 `ser.rs:632,1103–1104`. |
| D11 · Confirmed | `traits.rs:656–675` promises list to `EdnSeq` to vector. Tests at lines 1101–1112 would accept list output. | Sequence equality is intentional. The shape claim requires matching the vector and contents after converting `(1)`. |
| D12 · Confirmed | `streaming.rs:186–191` describes EOF on `read_value` but lacks the required `Errors` section. | The specification and tests at lines 493–504 cover more failures. Link the shared syntax and depth rules and state EOF. The method (`4ab4bc8e4`) postdates the rule (`cf52236ae`). |
| D13 · Confirmed | §17 groups the ban on leading zeros and key uniqueness with choices about integer storage and Rust field names. | A summary can help. Label upstream requirements, clarifications, extensions and Rust conventions, or remove the repetition. Check against §§5, 13 and 271:1049–1051. |
| D14 · Confirmed | README lines 11–13 claim strict conformance. Without `uuid`, `#uuid "bad"` survives per `parser.rs:630–650` and §15. | State which [built-in tags](#reading-built-in-tags) each build can read and document Jiff’s limits. |
| D15 · Confirmed | `traits.rs:139–143` lists `u64`, absent from the native implementations at line 177. | Serde has its own support. Remove the list from the internal comment. |
| D16 · Confirmed | That comment also implies `isize` rejects negatives. Lines 150,177 accept `-1`. | The warning fits unsigned targets. Describe the target range and distinguish S6 on output. |
| X3 · Confirmed | `formatter.rs:95–111` promises `None` beyond the limit. `compact_len(Nil, 0)` returns `Some(3)`. | Callers recheck totals at lines 172–229. Describe early exit as opportunistic. Leave the scalar path alone. |

### Common migration

Native public interfaces from April precede August’s contract sections.
Document each exported item’s purpose and the properties its operation
first requires. Give fallible methods `# Errors`, potentially panicking
methods `# Panics`, and optional methods the meaning of absence. Use
`# Assumes` for unchecked caller obligations and `# Establishes` for
guarantees a later operation uses, as in the
[cursor and output contracts](#caller-obligations-and-guarantees).
Link common conditions once. Include nonfinite manual values in `Display` and
`to_string_with`, list/vector equality, signed float zero and the
difference between casting via `as_f64` and converting via `FromEdn`.

Describe both derives on their own items. Add the missing `indexmap`
row to both feature tables. It adds native conversions without changing
`EdnMap` storage or ordering. Drop speculative implementation prose
at `de.rs:66–68` and `collections.rs:395–397`, retaining present costs
and limitations. Update error agreement and duplicate timing with the
corresponding S6a decisions.

## Tests and generators

### Laws and samples

The [property guide](../docs/development/property-tests.md) and
[review guide](../docs/development/code-reviews.md#review-areas) ask
how often the generated values exercise the stated law. For each
strategy in [property.rs](../umol-edn/tests/property.rs), including
the inline domains, pairs and triples, the review sampled 10,000 initial
`new_tree().current()` values without shrinking. Proptest 1.9.0 used
seed `27420261213`, reset for each strategy. This is separate from the
1,000 cases per property in the test runs.

- Root counts were nil 58, bool 54, integer 64, float 60, character 264,
  string 80, keyword 68, symbol 129, list 1,886, vector 1,819, map 1,775,
  set 1,884 and tag 1,859. Empty counts for list, vector, map and set were
  229, 229, 470 and 311. No big numbers were generated.
- Across 52,451 nodes, tree size had median 4, p90 12, p99 20 and maximum
  38, counting keys and values. Maximum depth per tree from zero through
  four had counts 777, 4,980, 3,976, 267 and zero. None of the 3,072
  floats had magnitude below one. All 3,157 nested or root tags were
  user-qualified.
- Of the independent symbol names, 956 were qualified and 3,889 had
  non-ASCII text. Of the tag names, all were qualified and 6,064 had
  non-ASCII text. String samples included 178 empty, 3,418 non-ASCII
  and 4,458 requiring an escape. Whitespace samples covered all 26
  separators, lengths 1 to 12 with median 6, including 4,199 with a comma.
- The mixed keyword domain gave 3,603 accepted inputs. The full timestamp
  domain had 5,007 representable values. The transitivity premise held for
  1,636 triples. The pairs included 336 map pairs, 383 set pairs and 28
  pairs of singleton containers of the same unordered kind.

All 13 properties have a source. The reverse check covered all four
`Semantic properties` sections and the shape claim D11.

| Lines in `tests/property.rs` | Checked law and source | Limits of this evidence |
| --- | --- | --- |
| 231–244, 357–369 | UTC recovery and equality across offsets, `tags.rs:80–83`, `edn.rs:314–320`, §§15–16. | Interpreted, malformed, borrowed and spelling cases also occur in `tests/tags.rs:494–625`. |
| 248–283, 287–309 | Separator behavior, preserved string contents and full keyword acceptance, §§0–1, 7, 9–10. | Both keyword paths share a scanner. Agreement alone cannot establish its grammar. |
| 312–318, 379–397 | Readable values round-trip and render stably, §§13–14 and Round-tripping. | Equality can hide a change of container. See T2. |
| 321–333 | Duplicate offsets, §§0, 13–14. | Single-fault fixtures justify precise locations. Competing failures can return early. |
| 336–353, 372–376 | Hash agreement, reflexivity, reversal, recursive comparison, equality and transitivity, §16, `collections.rs:226–229,467–470,957–975,1018–1034`. | The recursive comparison delegates scalar and unlike-kind cases. Its structural tag branch works for generated user tags. Interpreted instants need their own rule. |

### Test findings

| ID and verdict | Claim | Defense and proposal |
| --- | --- | --- |
| T1 · Confirmed | Of 10,000 independent pairs in the hash law (`tests/property.rs:336–340`) only 52 were equal. Of those, 51 were empty collections and one was a symbol. The first 1,000 yielded 12 empty pairs. | The implication is sound. Tag and borrowed-query fixtures exercise selected equivalences. None of these samples directly tested insertion-order independence on a nonempty map or set. Supplement the law with related equal pairs, permuted multi-entry collections and list/vector substitutions. Check retrieval too. |
| T2 · Confirmed | `edn!(()) == edn!([])`. Equality in `parser.rs:805–816`, `tests/conformance.rs:576–583`, `tests/macros.rs:81–95,151–155` and `tests/parity.rs:339–353` cannot detect a swapped constructor. | Other Datalog and macro examples do inspect shape. Keep semantic equality for round trips. Match variants in shape tests, especially empty forms, per 271:1052–1057. |
| T3 · Confirmed | All 13 `*_streaming` cases in `tests/conformance.rs:97–967` use the helper at lines 25–27, which calls the Serde tree path at `de.rs:36–42`. | They test real Serde behavior. Their names became inaccurate when that streaming implementation was removed in `90f19388c`. Rename for Serde. Count direct cursor tests separately. |
| T4 · Refuted | `tests/conformance.rs:1007–1012` ignores the result on two malformed discards. Accidental success would pass. | The April tests (`49753aa97`, `3a36130b6`) promised only freedom from panic. The later [test guide](../.agents/skills/test-writing/SKILL.md) makes this a migration. Keep both cases under descriptive names and assert rejection without requiring error precedence. |
| T5 · Confirmed | `tests/parity.rs:3–12` claims four paths for each wrapper. Lines 326–337 exercise only Serde for `EdnBigDecimal`. | `bigdecimal.rs:145–201` covers JSON and other Serde uses. Native `traits.rs:723–741` still has zero hits. Check native shape and recovery and describe the actual matrix. |

### Measured module coverage

The merged default and all-feature runs covered **4,520 of 4,987**
distinct instrumented production lines (90.64%). All features alone
covered 4,513 of 4,980. The difference is seven feature-off parser
lines. These counts use LCOV `DA` records before each final unit-test
module. They exclude downstream expansions and do not measure branches.

Seven modules fell below the guide’s 80% baseline. **Refuted** here
dismisses classification as a new defect. The uncovered sites in T6–8
and T10–12 date to April, before `a9a690b0b` introduced the guide.
They belong to one historical migration under its
[findings rule](../docs/development/code-reviews.md#findings-and-evidence).
The figures and useful missing cases stand.

| ID and verdict | Module and covered lines | Evidence and disposition |
| --- | --- | --- |
| T6 · Refuted | `M/derive_to_edn` 182/228, 79.8% | Struct predicates have examples. Named variants generate distinct bindings at lines 192–213. Optional absence/presence crossed with zero/nonzero `skip_if` gave four expected maps in the probe. Include both conditions with V4. |
| T7 · Refuted | `bigdecimal` 23/44, 52.3% | Equality and hash have fixtures. Delegated comparison at lines 43–51 lacks equivalent and distinct scale checks. Pair with L5. |
| T8 · Refuted | `bigint` 35/56, 62.5% | Core conversions have examples. Parsing, mutation and extraction at lines 35–63 need a valid and an invalid integer. |
| T9 · Confirmed | `error` 34/62, 54.8% | Composition has an example. Most parse variants at lines 53–68 are unexercised since `ab8cc922e`. S6a.4 keeps `shift_offset`. Check UTF-8 prefixes and unchanged details on EOF, bad escapes and duplicate errors. |
| T10 · Refuted | `list` 56/74, 75.7% | Existing Serde tests establish list shape. Exercise ordered collection, mutation and extraction at lines 36–55,65–67. |
| T11 · Refuted | `set` 62/80, 77.5% | EDN round trips and JSON output miss the newtype input visitor at lines 159–164. Use a JSON array with duplicates and check membership. |
| T12 · Refuted | `config` 17/24, 70.8% | Only `TagReaders` debug output at lines 35–42 is missing. A name check could exercise it. No specific format was promised. Leave the spelling free. |

The other counts were `collections` 352/366, `de` 482/540, `display`
87/88, `dyn_edn` 218/245, `edn` 369/433, `formatter` 237/253, `parser`
485/485, `reader` 35/35, `ser` 691/722, `streaming` 156/156, `tagged`
43/46, `tags` 54/54, `traits` 312/370, `M/derive_from_edn` 319/352 and
`M/lib` 271/274. Runtime `lib` and `serde` had no instrumented lines.
Despite the `traits` aggregate, lines 530–566 and 679–741 had no hits
for native `IndexMap` and big-number conversions. Of the five fuzz
harnesses, only `fuzz_roundtrip` asserts semantic equality.

### Test review after S2e

On 2026-12-14 at `b67125609`, repeating the [coverage measurement](#measured-module-coverage)
with `cargo llvm-cov` gave **4,811 of 5,152** production lines (93.38%).
Nineteen of 21 instrumented modules reached 80%. The uncovered lines in
[`config`](../umol-edn/src/config.rs) (17/24) format debug output. Most
misses in [`error`](../umol-edn/src/error.rs) (30/42) are alternatives
of one `shift_offset` match arm. Neither warrants tests solely to reach
the guideline.

Repeating the [tree sample](#laws-and-samples) yielded 52,451 nodes in
10,000 trees. None of the 3,072 floats had magnitude below one. There
were no big numbers, built-in tags or strings combining non-ASCII text
and escapes. Temporary checks of configured formatting, compact Serde
output, `DynEdn` conversion and source slicing passed on those trees.
The [derived reader comparison](#edn-semantics) passed all 1,404 cases.
With the Serde-dependent tests set aside, 177 conformance cases passed
against the default library.

Of the 180 [S6b inputs](271-edn-conformance-2026-12-12.md#s6b-verification),
139 were readable streams and 126 produced values or an empty stream
with all features. For example, `#{(1) [1]}` is readable but contains
equal members. The [discard rule](../umol-edn/spec/edn-spec.md#3-discard)
explains why skipping can succeed when interpretation fails.

## Disposition of the findings

### Error integration

Keep `umol-edn` independent of `umol-utils`. Retain concrete `EdnError`
results and the existing conversions from the three individual errors.
This is a local exception to the [workspace error convention](../docs/development/nomenclature.md#error).
No current EDN caller needs promotion to `Box<dyn UmolError>`.
The [standalone crate goal](063-rust-edn-reader-2026-03-31.md#naming)
therefore takes precedence. No dependency or signature changes are needed.

### Work already in 271

The [S6a plan](271-edn-conformance-2026-12-12.md#s6a-simplifications)
already covers these findings. The [implementation plan below](#implementation-plan)
covers the remaining work from this review.

| In 271 | Findings | Existing work |
| --- | --- | --- |
| S6a.3–4 | V1, V2 and the `Edn` case of V6 | Use the parent cursor, return an explicitly requested tree directly, omit skipped fields and apply defaults to named variants. |
| S6a.7 | L7 | Skip readable forms directly. |
| S6a.8 | S2–S4, X1 | Document caller responsibility for collection conversions and Serde names. Preserve ordinary insertion and direct compact output. |
| S6a.9 | S6–S8, D15–D16 | Align compact Serde integer output with tree output. Keep native integer and float conversions. |
| S6a.10 | L1–L4 | Check tuple length and accept only keywords and strings for Serde `EdnKeyword` input. |
| S6a.11 | V5 | Expose the serializer output through `into_string`. |
| S6a.13 | N2, S9 | Rename the namespace option. Document that callback errors pass through unchanged. |

The [generic derive trial](271-edn-conformance-2026-12-12.md#generic-derives)
ended at its agreed limit. S1e–S1g cover [string output](#string-output-after-s6a).
The [sorting trials](#sorting-and-hashing-after-s6a) leave arena allocation
and alternative storage for the tree itself unmeasured.

## Verification and limits

- The five area reviews and supplemental probes used the same checkout.
  A separate refutation pass checked the evidence, callers, history and
  normative basis against the pinned revision. The review used the
  repository [DSL serialization guidance](../.agents/skills/dsl-serialization/SKILL.md)
  at the public boundary. There were no source changes or temporary worktrees.
- Rust 1.99.1 on `aarch64-apple-darwin`, locked dependencies, offline.
  `cargo llvm-cov` 0.9.2 ran `-p umol-edn -p umol-edn-macros` with
  `--all-features` and again with defaults, with `--no-clean` for the
  merged LCOV and seed `27420261213`. All **1,973** and **1,085** tests
  respectively passed, including 13 and 11 property tests. Each run
  included 53 macro tests. The temporary coverage build was removed.
- Separate doctest runs passed, nine with all features and two with
  defaults. `cargo doc --no-deps` for both crates with warnings denied
  passed with all features and failed with defaults on the 17 unresolved
  links in D3.
- Standalone Rust probes used the locked all-feature release library and
  `rustc -O`. The decimal panic was checked separately with overflow
  checks enabled. The [allocation benchmark](../umol-edn/benches/memory.rs)
  supplied the counting method. Timings use warmed operations, opaque
  inputs and outputs and medians over nine batches. They are local
  comparisons for the stated inputs. No comparison to earlier revisions
  or estimate of typical workloads is implied.
- The review did not run the full workspace, all intermediate feature
  combinations, a fuzz campaign, Python tests or the S6b benchmark
  matrix. Counts of Rust sources exclude downstream expansion. Direct
  probes checked selected shapes, untrusted input examples and numerical
  boundaries. They cannot establish completeness of the informal grammar,
  all third-party `Serialize` implementations or every floating-point
  conversion.

## Implementation plan

Each item owns its change, callers, documentation and focused tests.
Additive items keep the build green. Breaking items move internal code
and its users together. Keep the public import paths and signatures.
The only dependency on work in 271 is the cursor method used in S1b.

### S0 — Local fixes

- **S0a · Additive** [dep: none] **Completed.** Owned and borrowed
  [decimal keys](#decimal-keys) share `EdnBigDecimal::hash` (L5, L5a,
  L6, T1, T7). It hashes the sign, significant coefficient digits and
  adjusted scale in `i128`. Zero uses only the sign. The stored value,
  equality and ordering are unchanged. Tests cover equivalent spellings,
  ordering, lookup and `i64::MIN`, including a trailing zero at that scale.
  The [property suite](../umol-edn/tests/property.rs) also checks equal
  hashes and lookup after reversing map and set insertion order and
  substituting vectors for lists.

  With all features, the [allocation benchmark](../umol-edn/benches/memory.rs)
  now requests 222 bytes for each of four singleton sets. Previously
  `#{1e100000M}` requested 200,223 bytes, `#{1e10M}` requested 243 bytes
  and both `#{1e-10M}` and `#{1e-100000M}` requested 223 bytes. Temporary
  storage still depends on coefficient size. The 128 values in L6 produced 128 distinct
  `DefaultHasher` digests in this run. The all-feature library, token,
  conformance and property suites passed, as did the decimal cases with
  `bignum` alone and the new property with default features.

- **S0b · Additive** [dep: none] **Completed.** If a key fails to format,
  `EdnMapHelper::finalize` reports `<unprintable>` in `UnknownField` and
  Serde returns `DeError::Unsupported` [before field selection](#caller-obligations-and-guarantees)
  (S5, T9). [§13](../umol-edn/spec/edn-spec.md#13-maps) records both
  outcomes. Tests cover renamed fields, a nonfinite float alone and inside
  a vector, and a malformed tag name. Direct `EdnError::shift_offset`
  cases use a multibyte prefix for EOF, invalid escapes and duplicate
  keys and members. The library tests passed with default and all features,
  and the derive tests passed with all features.

- **S0c · Additive** [dep: none] **Completed.** The [compact writer](../umol-edn/src/serde/ser.rs)
  records the output position after opening a container (S1). Closing a
  nested container advances past that position even when the child is
  empty. Tests reparse sequences, tags, maps, structs and variants with
  delimiter characters. In an all-feature release probe, every Unicode
  scalar (1,112,064) round-tripped as the first element of a compact pair
  with either the integer `1` or the symbol `x` second.

  The tree writer borrows static struct field names (V11). Tests check
  the stored keywords. For the two-field record in the [allocation benchmark](../umol-edn/benches/memory.rs),
  `serde::to_value` fell from 11 requests for 704 bytes to 9 for 694 bytes.
  `serde::to_string` stayed at 5 requests for 136 bytes. The serializer
  tests passed with `serde` alone and the library, conformance and parity
  suites passed with all features.

- **S0d · Additive** [dep: none] **Completed.** The [writer derive](../umol-edn-macros/src/derive_to_edn.rs)
  uses mixed-site spans for generated locals (V3, V4, N1, T6). Enum
  patterns bind each field to a generated name. Caller-supplied `skip_if`
  paths keep their original spans. The [derive tests](../umol-edn/tests/derives.rs)
  compile the [three examples](#derives) and check the emitted maps for
  both outcomes of `m` and all four combinations of `is_zero` and an
  optional field. They passed with `macros` alone and with all features.

- **S0d.1 · Additive** [dep: S0d] **Completed.** `edn!`, `FromEdn` and
  `ToEdn` resolve the [Cargo dependency name](#renamed-dependencies) once
  per expansion using `proc-macro-crate`. The [standalone project](../umol-edn/tests/renamed/Cargo.toml)
  imports `umol-edn` as `edn` with only `macros` enabled. Run
  `cargo run --manifest-path umol-edn/tests/renamed/Cargo.toml` to check
  the fields read from a literal map and from text, and the map emitted
  by the writer. This passed without an `extern crate` alias. A separate
  probe passed with a workspace-inherited `reader-lib` alias. The ordinary
  macro and derive tests, doctests and graph-IR library build also passed.

- **S0e · Breaking** [dep: none] **Completed.** [Tag dispatch](../umol-edn/src/parser/tree.rs)
  requires `jiff` for `#inst` and `uuid` for `#uuid` (D14). A missing feature
  produces `UnsupportedFeature` at the start of the tag name, before the
  payload or callback. [§§15–17](../umol-edn/spec/edn-spec.md#15-tagged-literals),
  the README and rustdoc record the [reading rule](#reading-built-in-tags).
  The [tag tests](../umol-edn/tests/tags.rs) passed with neither feature,
  each alone and both. They cover registered readers, validation,
  duplicate detection, skipping and directly constructed values.

  The [Datalog tests](../umol-edn/tests/datalog.rs) slice all twelve forms
  in every build. They read all twelve with `jiff` and otherwise read eleven
  and check rejection of the instant query. Both benchmarks ran in test
  mode with `serde` alone and with all features. Their [shared inputs](../umol-edn/benches/fixtures.rs)
  keep the all-feature cases and label the shorter Datalog input and
  qualified user tags separately. The default and all-feature EDN suites
  passed.

### S1 — Readers and formatting

- **S1a · Breaking** [dep: S0e] **Completed.** The [parser](../umol-edn/src/parser.rs)
  owns the shared grammar, form boundaries, depth, default configuration
  and private state of `EdnStreamDeserializer` (S11, N3). The
  [tree reader](../umol-edn/src/parser/tree.rs) implements `read_value`
  beside `parse_next` and consumes delimiters already identified by
  dispatch. The [cursor](../umol-edn/src/parser/cursor.rs) reads primitives
  directly. Its `skip_ws_and_discards` advances past comments and readable
  discards even when the next byte fails to match. Formatting imports
  only `is_ws` and `is_valid_tag` from the parser. `serde::from_str` calls
  `from_value(read_string(s)?)`. Public imports and signatures are unchanged.

  [Native conversions](../umol-edn/src/traits.rs) select a list or vector
  with the private `traits::read_sequence_start`. Tests cover vectors,
  arrays and tuples followed by another form. The [whitespace tests](../umol-edn/tests/whitespace.rs)
  check all 156 separator combinations, including cursor positions after
  a failed byte match, a peek and a nested read before its closer.
  All 1,404 [derived comparisons](#edn-semantics) passed on replay.
  The default and all-feature EDN suites, Clippy, rustdoc and graph-IR
  library check passed. Both all-feature benchmarks ran in test mode.
  The [allocation benchmark](../umol-edn/benches/memory.rs) recorded zero
  heap requests for skipping, slicing and discarding both flat and nested
  vectors of 1,024 elements.

- **S1b · Additive** [dep: 271 S6a.3] **Completed.** The [native readers](../umol-edn/src/traits.rs)
  for `EdnMap`, `EdnSet` and `EdnSeq` move the container out of the value
  returned by `read_value` (V6). [DynEdn](../umol-edn/src/serde/dyn_edn.rs)
  takes ownership of that value once. The reader still checks EDN
  uniqueness. Generic map and set conversions are unchanged.
  `Edn::to_edn` copies a borrowed tree in one traversal, preserving nested
  list and vector variants (V7). `EdnSeq` itself always writes a vector
  (D11). Array conversion rejects wrong lengths before converting elements.
  Once all elements convert, the safe conversion to an array must succeed
  (S12).

  The all-feature [memory benchmark](../umol-edn/benches/memory.rs)
  measured the following changes from S1a in the test profile. The first
  three rows give peak heap bytes for 1,024 elements. The last three give
  total bytes requested for an owned copy of an existing tree, identical
  for `Edn::to_edn` and `DynEdn::from`. Retained bytes were unchanged.

  | Operation and input | Before | After |
  | --- | ---: | ---: |
  | Read a flat integer vector as `EdnSeq` or `DynEdn` | 98,304 | 49,152 |
  | Read keyword keys and integer values as `EdnMap` | 397,328 | 298,000 |
  | Read keywords as `EdnSet` | 200,720 | 150,544 |
  | Copy `{:a 1 :b 2}` | 794 | 398 |
  | Copy `#{:a :b}` | 410 | 206 |
  | Copy `#a/b #a/b #a/b 1` | 297 | 153 |

  The default and all-feature EDN suites passed, including borrowing,
  escapes, wrong shapes, cursor position and a [property test](../umol-edn/tests/property.rs)
  of value and printed form after copying. Clippy, rustdoc and the
  graph-IR library check passed.

- **S1c · Additive** [dep: none] **Completed.** The [Serde deserializer](../umol-edn/src/serde/de.rs)
  uses one map adapter for maps, structs and struct variants (V9).
  The field seed requests an identifier when reading a struct. Vectors,
  lists and sets share one sequence adapter. Both adapters report the
  remaining iterator length (L11). The sequence adapter takes the
  iterator directly, so [collections](../umol-edn/src/collections.rs)
  no longer exposes the `EdnSeqIntoIter` alias. The [list](../umol-edn/src/serde/list.rs)
  and [set](../umol-edn/src/serde/set.rs) wrappers use `next_element` (V10).

  For a set, [DynEdn](../umol-edn/src/serde/dyn_edn.rs) passes the parsed set
  directly to the `Vec<DynEdn>` visitor, eliminating the extra `Vec<Edn>`
  (X2). Collecting the owned members into the final set lets it reserve
  space from their known count. The all-feature [memory benchmark](../umol-edn/benches/memory.rs)
  measured `serde::from_str` in the test profile on 1,024 integers.
  Retained bytes were unchanged.

  | Input and target | Requests | Requested bytes | Peak bytes |
  | --- | ---: | ---: | ---: |
  | Flat vector of ones into `Vec<i64>` | 18 → 10 | 114,464 → 106,304 | 57,344 → 57,344 |
  | Set of 0 through 1,023 into `DynEdn` | 31 → 13 | 548,449 → 350,109 | 199,705 → 150,544 |

  The default, Serde-only and all-feature EDN suites passed. Tests cover
  mixed keys, struct variants, nested sets and tags, element errors,
  partially consumed iterators, list order after mutation (T10) and
  duplicate JSON array elements read into a set (T11). Clippy, rustdoc
  and both benchmarks in test mode passed.

- **S1d · Additive** [dep: none] **Completed.** The [configured writer](../umol-edn/src/format.rs)
  preserves commas, sorting and per-kind expansion through nested maps,
  sequences, sets and tags (S10). A nonempty child that requires expansion
  also expands its parent. A parent that fits on one line lets its children
  skip a second width check. Width counts UTF-8 bytes already on the line,
  including indentation, tag prefixes and map keys. Measurement iterates
  sets directly. The `format::compact_len` documentation now explains
  that measurement may stop early and callers still check the result
  against the limit (X3).

  Scalars write directly into the destination (L8). For 1,024 ones in
  a vector at width 4,096, the all-feature [memory benchmark](../umol-edn/benches/memory.rs)
  measured a drop from 1,034 requests for 16,376 bytes to 10 for 8,184
  in the test profile. Output and allocations now match `Display` on
  this input. Peak and retained heap use stayed at 4,096 bytes each.

  Tests cover nested map keys and values, unsorted iteration, a comma at
  the width boundary and [caller-supplied tag spelling](#caller-obligations-and-guarantees)
  in compact and expanded layouts. The default, Serde-only and all-feature
  EDN suites passed, along with Clippy, rustdoc and both benchmarks in
  test mode.

- **S1d.1 · Breaking** [dep: S1d] **Completed.** The private
  [format module](../umol-edn/src/format.rs) owns both native writers
  and their sorting buffers. The crate root still exports `FormatConfig`.
  [Serde](../umol-edn/src/serde.rs) re-exports `to_string_pretty` and
  `to_string_with` directly from [ser](../umol-edn/src/serde/ser.rs) (V8).
  Their tests moved there, with one copy of the identical `Point` test.
  Public paths and signatures are unchanged.

  Both native writers passed the default, Serde-only and all-feature EDN
  suites. The [tagged variant test](../umol-edn/tests/parity.rs) checks
  both public Serde formatting functions. The standalone default and
  `bignum` library checks, Clippy, rustdoc and the parsing benchmark in
  test mode passed.

- **S1e · Additive** [dep: S1d.1] **Completed.** In [format.rs](../umol-edn/src/format.rs),
  `format::format_string` merges the positions from `memchr2_iter` and
  `memchr3_iter` (L9). Each search keeps its next match until consumed.
  The five [escape bytes](#string-output-after-s6a) are ASCII, so the
  writer can pass each intervening UTF-8 slice directly to `write_str`.

  The [Criterion benchmark](../umol-edn/benches/parsing.rs) measured
  `Edn::to_string` before and after the change from `3a7034ad8`. Each
  optimized all-feature run used 50 samples per input, one second of
  warmup and two seconds of measurement. The benchmark checks the output
  against compact Serde before timing. Reuse these inputs in S1f and S1g.

  | Input | Before | After |
  | --- | ---: | ---: |
  | `phenol` | 56.6 ns | 39.2 ns |
  | Backslash and double quote | 34.2 ns | 43.9 ns |
  | 64 ASCII letters | 561 ns | 92.6 ns |
  | 4,096 ASCII letters | 23.37 µs | 0.487 µs |
  | 2,048 lambdas | 13.35 µs | 0.487 µs |
  | 4,096 bytes with one tab in the middle | 23.74 µs | 0.517 µs |
  | `abc` and LF repeated 1,024 times | 21.55 µs | 10.49 µs |

  The two-byte input cost 9.7 ns more. All other measured inputs were
  faster. Exact output tests cover empty strings, all five escapes
  separately and together, multibyte text and literal controls. The
  default, Serde-only and all-feature EDN suites passed, along with
  Clippy, rustdoc and the parsing benchmark in test mode.

- **S1f · Additive** [dep: S1e] **Completed.** In [format.rs](../umol-edn/src/format.rs),
  `format::display_string_len` uses `memchr3` and `memchr2` to identify
  plain strings. Their width is the UTF-8 byte length plus two quotes.
  When the searches find an escape, a byte loop counts one extra byte
  per escape. Tests compare all seven S1e widths with `Display` and
  check nested plain and escaped Unicode strings at the exact width
  and one byte below it.

  The [Criterion benchmark](../umol-edn/benches/parsing.rs) times
  `Edn::to_string_with` on a one-element vector at its exact printed
  width. This includes both measuring and writing the string. Runs used
  the S1e sampling settings with `eac38941c` as the baseline.

  | String in the vector | Quoted bytes | Before | After |
  | --- | ---: | ---: | ---: |
  | `phenol` | 8 | 74.5 ns | 77.3 ns |
  | Backslash and double quote | 6 | 56.0 ns | 71.0 ns |
  | 64 ASCII letters | 66 | 181 ns | 112 ns |
  | 4,096 ASCII letters | 4,098 | 5.25 µs | 0.768 µs |
  | 2,048 lambdas | 4,098 | 3.18 µs | 0.753 µs |
  | 4,096 bytes with one tab in the middle | 4,099 | 5.30 µs | 2.60 µs |
  | `abc` and LF repeated 1,024 times | 5,122 | 13.98 µs | 13.22 µs |

  Criterion flagged eight high outliers for the two-byte string.
  Repeating both short cases against the same baseline gave 74.2 ns
  for `phenol` (no detectable change) and 58.4 ns for the two escapes
  (4% slower). The default, Serde-only and all-feature EDN suites passed,
  along with Clippy, rustdoc and the parsing benchmark in test mode.

- **S1g · Additive** [dep: S0c, S1e] **Completed.** The [compact Serde
  writer](../umol-edn/src/serde/ser.rs) uses `memchr3` and `memchr2` to check
  for the five escape bytes. For plain text it reserves space for the
  quoted string and copies the contents in one write. Other strings
  still use the character loop. Tests check exact output and reparse
  mixed vectors and a map with plain and escaped strings.

  The [Criterion benchmark](../umol-edn/benches/parsing.rs) times
  `serde::to_string` on 32 copies of each S1e input in one vector,
  including buffer growth. Runs used the S1e settings and baseline
  `42bfecc47`. A separate `rustc -O` probe timed `ser::write_escaped_str`
  on one string at a time, clearing a preallocated buffer between
  writes. The last two columns give medians over 16 interleaved batches.

  | Input | Vector before | Vector after | Reused buffer before | Reused buffer after |
  | --- | ---: | ---: | ---: | ---: |
  | `phenol` | 628 ns | 712 ns | 12.4 ns | 11.2 ns |
  | Backslash and double quote | 401 ns | 465 ns | 4.67 ns | 7.19 ns |
  | 64 ASCII letters | 3.37 µs | 0.719 µs | 122 ns | 8.60 ns |
  | 4,096 ASCII letters | 174 µs | 15.8 µs | 7.42 µs | 0.287 µs |
  | 2,048 lambdas | 154 µs | 17.8 µs | 4.50 µs | 0.280 µs |
  | 4,096 bytes with one tab in the middle | 178 µs | 187 µs | 7.35 µs | 7.41 µs |
  | `abc` and LF repeated 1,024 times | 184 µs | 167 µs | 6.59 µs | 6.61 µs |

  The two short vectors cost 2–3 ns more per string. The single tab
  required a search up to the middle followed by a full character
  pass and cost about 5% more per vector. The default, Serde-only
  and all-feature EDN suites passed, along with Clippy, rustdoc and
  the parsing benchmark in test mode.

- **S1h · Additive** [dep: S1d.1] **Completed.** [Display](../umol-edn/src/format.rs)
  writes the decimal spelling of `Edn::Int` directly from `itoa::Buffer`.
  Configured output uses the same code for scalars. Tests check exact
  output for zero, both signs and both `i64` limits alone and together
  in a vector through both writers.

  The [Criterion benchmark](../umol-edn/benches/parsing.rs) checks
  each 1,024-integer vector against compact Serde before timing
  `Edn::to_string`. Runs used the S1e settings with `a9586ed15` as the
  baseline. The long input repeats eight values including both limits.

  | Integers | Before | After |
  | --- | ---: | ---: |
  | −512 through 511 | 21.55 µs | 14.36 µs |
  | 14–19 digit magnitudes | 26.92 µs | 18.97 µs |

  The default, Serde-only and all-feature EDN suites passed, along
  with Clippy, rustdoc and the parsing benchmark in test mode.

- **S1i · Additive** [dep: S1d.1] **Completed.** Both [native writers](../umol-edn/src/format.rs)
  iterate empty and singleton maps and sets directly. Larger collections
  use the existing sorting buffers when sorting is enabled. Tests check
  exact compact and expanded output at sizes zero, one and two, including
  a two-entry map nested inside a singleton set and a singleton map.

  The [timing](../umol-edn/benches/parsing.rs) and [allocation](../umol-edn/benches/memory.rs)
  benchmarks use the same [inputs](../umol-edn/benches/fixtures.rs) for
  both writers. Runs used the S1e settings with `8c01d749f` as the baseline.
  Times are in ns. Requested bytes were the same for both writers.

  | Input | `Display` before → after | Default layout before → after | Bytes before → after |
  | --- | ---: | ---: | ---: |
  | `{}` | 26.0 → 25.3 | 26.5 → 24.0 | 8 → 8 |
  | `{:a 1}` | 77.7 → 57.1 | 86.4 → 64.0 | 72 → 8 |
  | `{:a 1 :b 2}` | 137.5 → 141.5 | 158.3 → 152.0 | 88 → 88 |
  | `#{}` | 36.5 → 34.0 | 26.2 → 23.6 | 8 → 8 |
  | `#{1}` | 65.1 → 45.3 | 55.9 → 38.5 | 40 → 8 |
  | `#{1 2}` | 82.5 → 84.0 | 77.5 → 77.1 | 40 → 40 |

  Each singleton saved one allocation. Two-entry maps and sets took
  3% and 2% longer respectively with `Display`.

  A separate local probe formatted the 4,219 resolution `:input` values
  and 61 complete kekulization forms from the [molecular batch](#sorting-and-hashing-after-s6a).
  Only 287 of 11,827 maps were singletons. Each writer saved 287 requests
  and 18,368 bytes across the batch. Output bytes matched the baseline.
  Median batch times over 21 samples of three passes each rose from
  6.75 to 6.91 ms for `Display` and 8.29 to 8.39 ms for default layout.

  The default, Serde-only and all-feature EDN suites, macro tests,
  Clippy, rustdoc and both benchmarks passed.

#### Additional reader and writer tests

S1k–S1s build on the completed work through S2e. Dependencies below
are within this group. Keep the public API, reader contracts and runtime
dependencies unchanged. Use the [property guide](../docs/development/property-tests.md)
to distinguish a law from the inputs sampled to exercise it.

- **S1k · Additive** [dep: none] **Completed.** The [native reader
  properties](../umol-edn/tests/property/native.rs) generate Rust values
  and matching EDN for vectors of tuples with optional arrays. Each level
  accepts list or vector syntax. With `macros`, the generators also cover
  unit, newtype, tuple and named variants on their own and inside records.
  They vary field order, ignored entries, comments and discards.
  Each property compares `FromEdn::from_edn`, `from_edn_str` and
  `from_edn_stream` with the expected value. Two reads on one cursor
  leave the intervening keyword and the closing bracket for the caller.

  The [derive tests](../umol-edn/tests/derives/whitespace.rs) retain all
  [1,404 comparisons](#edn-semantics) across 26 separators, six ways of
  separating tokens and nine record and enum inputs. The property suite
  passed with defaults, `macros` alone and all features, with 1,000 cases
  per new property. All 221 derive tests passed in both builds with
  `macros`. Clippy passed for both targets with all features.

- **S1l · Additive** [dep: none] **Completed.** The [cursor properties](../umol-edn/tests/property/cursor.rs)
  generate leading ignored text, a readable form and a following integer
  separately. They check the exact source from `read_value_slice`, the
  byte position after slicing or skipping and the value left after `#_`.
  The inputs include nested discards, duplicate set members, out-of-range
  numbers and tags with uninterpretable payloads.

  A fourth property pairs each readable input with one syntax fault.
  Slicing, skipping and discarding must reject the malformed version.
  The checks leave diagnostic choice and location open. All four properties
  ran 1,000 cases each with defaults and with all features. Both property
  suites and all-feature Clippy for the target passed.

- **S1m · Additive** [dep: none] **Completed.** The [tree generator](../umol-edn/tests/property/strategy.rs)
  draws floats from Proptest's finite bit patterns and the existing
  `-1e15..1e15` range with weights 3 to 1. Enabled features add signed
  integers and decimal coefficients of up to 32 bytes, decimal scales
  from −32 through 64, UUIDs from 128 bits and Jiff instants with
  four-digit UTC years.

  The [comparison properties](../umol-edn/tests/property/edn.rs) vary
  decimal scale, UUID case and timestamp offset. Equivalent keys compare
  equal, have equal hashes and support map and set lookup through both
  `Edn` and `EdnKeyRef`. Only user tags take the structural branch of
  `recursive_cmp`.

  Repeating the [10,000-tree sample](#laws-and-samples) reproduced the
  original counts. All sampled trees round-tripped with stable output.
  Adding four leaf choices reduces the share of each existing choice
  in the all-feature sample.

  | Sample | Nodes | Floats | Magnitude below 1 | Subnormal | Positive zero | Negative zero |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: |
  | Original | 52,451 | 3,072 | 0 | 0 | 0 | 0 |
  | Defaults | 52,986 | 3,028 | 1,387 | 238 | 147 | 183 |
  | All features | 57,700 | 2,353 | 1,120 | 180 | 133 | 136 |

  The all-feature sample contained 2,364 big integers (1,739 outside
  `i64`), 2,365 decimals (809 negative scales), 2,334 UUIDs and 2,288
  instants. The property suite passed with defaults, each of `bignum`,
  `jiff` and `uuid` alone, and all features. Clippy passed for the
  property target with defaults and all features.

- **S1n · Additive** [dep: S1m] **Completed.** One [display property](../umol-edn/tests/property/format.rs)
  checks readability, value recovery and stable redisplay on the same
  tree. A second reparses configured output with varying widths, indentation,
  CR, LF or CRLF, commas, sorting and collection expansion. With `serde`,
  a third checks `DynEdn` through compact text and tree serialization.
  All three check list and vector variants recursively after value equality.
  Matching map keys and set members by value permits different iteration
  orders while checking sequence shape inside the keys and members.

  The [all-feature sample](#laws-and-samples) of 10,000 trees contained
  239 strings mixing non-ASCII text and escapes across 235 trees.
  Display and both Serde writers preserved values and sequence shapes.
  The property suite passed with defaults, `serde` alone and all features.
  Clippy passed for the property target with defaults and all features.

- **S1o · Additive** [dep: none] **Completed.** The [conformance suite](../umol-edn/tests/conformance.rs)
  runs with defaults. Only Serde imports, cases and assertions require
  `serde`. Mixed cases still exercise the tree reader and native cursor.

  The [boundary cases](../umol-edn/tests/conformance/boundaries.rs) check
  all 144 ordered pairs of 12 forms in 10 arrangements. They cover direct
  adjacency, space, comma, thin space, comments ending in CR, LF or CRLF
  and three discard placements. Expected values, collection variants and
  rejections follow the [grammar](../umol-edn/spec/edn-spec.md#1-whitespace-and-commas).
  For example, `λ:k` is one symbol and `:k#{}` is the keyword `:k#`
  followed by an empty map.

  The suite passed with defaults (268 tests), `serde` alone (286),
  `bignum` alone (279) and all features (297). Clippy passed for the
  conformance target with defaults and all features.

- **S1p · Additive** [dep: none] **Completed.** The [public derive examples](../umol-edn/src/lib.rs)
  import each macro separately. `FromEdn` rejects invalid and duplicate
  field names after renaming, and `ToEdn` rejects the corresponding
  variant names. A fifth example shows why `FromEdn` rejects `transparent`
  with `default`. Each produced only the intended error. Three matching
  valid examples compiled and ran.

  The [expansion tests](../umol-edn-macros/src/lib.rs) check the diagnostic
  for `transparent` with either `default` or `deny_unknown_fields` alongside
  the name diagnostics for both derives. All 48 macro tests and 221 derive
  tests passed. Doctests passed with defaults (5), `macros` alone (17)
  and all features (18). Clippy and rustdoc passed.

- **S1q · Additive** [dep: none] **Completed.** [`fuzz_cursor`](../umol-edn/fuzz/fuzz_targets/fuzz_cursor.rs)
  checks successive reads, exact slices and progress past each readable
  form. Skipping and slicing share the grammar. A successful tree read
  checks their end position independently. When interpretation fails on
  a readable form, the target checks the isolated slice and resumes at
  the next form with a fresh value reader.

  Typed reads receive the remaining input, including leading ignored
  text and following forms. For interpreted values the target compares
  scalar, vector and tuple conversions with `FromEdn::from_edn` and
  checks the position after success. It leaves error details open.

  With `serde` alone, the target replayed all [180 S6b inputs](271-edn-conformance-2026-12-12.md#s6b-verification)
  and ten temporary streams. Separate checks confirmed the expected
  slices for 47 readable forms in those streams, including nine that
  failed interpretation, and rejection of two malformed tails.
  An AddressSanitizer run seeded with all 190 inputs completed without
  a failure (`-runs=10000 -seed=274 -max_len=1024`). The two targets
  touched only by rustfmt, `fuzz_deser` and `fuzz_roundtrip`, also
  replayed all 190 inputs. Clippy passed for all three targets.

- **S1r · Additive** [dep: none] **Completed.** [`fuzz_dyn_edn`](../umol-edn/fuzz/fuzz_targets/fuzz_dyn_edn.rs)
  requires every accepted value to serialize and read back with unqualified
  user tags allowed on both reads. [`fuzz_parse_all`](../umol-edn/fuzz/fuzz_targets/fuzz_parse_all.rs)
  checks `Reader` and the Serde iterator over `DynEdn` against `read_all`
  one form at a time. Both iterators must stop after the last value or
  the first parse error. Error messages and locations can differ.

  The [shared checks](../umol-edn/fuzz/fuzz_targets/compare.rs) compare
  values and distinguish lists from vectors recursively. Temporary
  indexes of borrowed entries and members match unordered collections
  without scanning the whole collection for each key or member.
  Separate checks detected seven list/vector swaps and eight incorrect
  streams, including an extra value or error after a parse error.
  Reordered map entries and set members passed.

  With `serde` alone, both targets replayed the 190 inputs from S1q and
  ten more temporary streams. The single-value reader accepted 89 inputs
  with unqualified tags allowed. The default stream readers accepted 130
  inputs, including six empty streams, and rejected 70. Each target then
  completed an AddressSanitizer run (`-runs=10000 -seed=274 -max_len=1024`)
  without a failure. Clippy passed for both targets.

- **S1s · Additive** [dep: S1o, S1q, S1r] **Completed.** The [fuzz crate](../umol-edn/fuzz/Cargo.toml)
  enables `serde` and forwards `bignum`, `jiff` and `uuid` independently.
  All six targets share [18 seeds](../umol-edn/fuzz/seeds) from S6b and
  the S1o boundary cases. The [runner](../scripts/run-fuzz.sh) uses
  `serde` alone and writes each target's generated corpus separately.

  Before replay, all 38 [seed checks](../umol-edn/fuzz/tests/seeds.rs)
  passed with `serde` alone and with `serde,bignum,jiff,uuid`. In both
  configurations the cursor read 15 streams and rejected three malformed
  inputs. With default reader settings, `read_all` accepted seven streams
  with `serde` alone and ten with all three optional features. Enabling
  the features made the big numbers, instant and UUID available. The two
  readable tags with invalid payloads then produced `InvalidInst` and
  `InvalidUuid` in place of `UnsupportedFeature`.

  Each target replayed every seed once in each configuration, then ran
  under AddressSanitizer with `-runs=10000 -seed=274 -max_len=1024`.
  All 216 replays and 120,000 fuzz iterations passed. The seed files
  stayed unchanged. Clippy passed for both fuzz configurations.

**Verification.** All ten [EDN workflow](../.github/workflows/edn.yml)
test configurations passed locally, including doctests. The default run
passed 1,366 tests and the all-feature run passed 2,266 across both crates.
The Rust 1.87 library check, renamed consumer, both Clippy runs and four
rustdoc checks passed. Fuzzing stays outside routine CI.

### S2 — Interfaces, tests and documentation

- **S2a · Breaking** [dep: S1a, S1c, S1f, S1g, S1i] **Completed.** The
  [Serde module](#serde-module) owns seven private children. Public
  imports and signatures are unchanged. The [visibility map](#visibility-map)
  reduced `pub(crate)` declarations from 39 to 11. Seven long test
  suites now live in private test modules alongside their owners.

  The [manifest](../umol-edn/Cargo.toml) enables Serde's `derive` only
  for development. With `serde` alone, `cargo tree -p umol-edn --features serde --edges normal,build`
  showed no `serde_derive`. Consumers using derives enable them on their
  own Serde dependency. The [README](../umol-edn/README.md) corrections
  for imports, tree construction and pretty output moved here from S2c
  (D1, D2, D4). All four examples ran in a separate crate with warnings
  denied.

  The [import tests](../umol-edn/tests/import_paths.rs) gate individual
  imports and round-trip tagged lists through native and enabled Serde
  conversions. Library builds, import tests and [tag tests](../umol-edn/tests/tags.rs)
  passed with defaults, `serde`, `bignum`, both together and all features.
  An external compile check rejected 44 private or absent paths and
  access to the inner field of `DynEdn`. The full default, Serde-only
  and all-feature suites, macro tests, renamed consumer, Clippy,
  all-feature rustdoc, both benchmark smoke tests and the graph IR
  library check passed.

- **S2b · Additive** [dep: S0a, S0d.1, S1b, S1h, S2a] **Completed.** The
  [naming review](#nomenclature) covered both crates. Public names and
  errors are unchanged. In the [reader derive](../umol-edn-macros/src/derive_from_edn.rs),
  `FieldKind` has unit variants and `FieldInfo` borrows the identifier
  and type. The affected tests name the operations, including `cmp`
  and `fmt` (N8–N10). The [property tests](../umol-edn/tests/property.rs)
  name recursive and sequence comparison explicitly. Their generators
  and laws are unchanged.

  The [conformance cases](../umol-edn/tests/conformance.rs) call Serde
  explicitly (T3). Four tables with 40 cases also call the native cursor
  directly. Both malformed discards must fail in `serde::from_str` and
  `read_all`, which would accept a complete discard alone (T4). Tree,
  macro and [Serde tests](../umol-edn/tests/parity.rs) distinguish list
  and vector variants, including empty and nested sequences (T2).

  [Native conversions](../umol-edn/src/traits/tests.rs) cover `IndexMap`
  entries independently of iteration order, both big-number types and
  the decimal wrapper (T5). [Integer wrapper tests](../umol-edn/src/serde/bigint.rs)
  cover parsing, mutation and extraction (T8). The full default,
  Serde-only and all-feature suites passed, as did library and macro
  tests with `macros,indexmap,bignum` alone, the macro crate suite,
  the renamed consumer and Clippy.

- **S2c · Additive** [dep: S0b, S2b] **Completed.** The
  [crate documentation](../umol-edn/src/lib.rs) and
  [derives](../umol-edn-macros/src/lib.rs) describe reader costs,
  borrowing, conversion, feature requirements and the
  [caller obligations and guarantees](#caller-obligations-and-guarantees).
  The [error descriptions](../umol-edn/src/error.rs) distinguish a
  requested read from conversion on a tree or cursor. The
  [specification](../umol-edn/spec/edn-spec.md#17-scope-of-the-rules)
  separates EDN requirements from crate choices and limits the round-trip
  guarantee to matching readers without transforming callbacks
  (D3, D5–D10, D12–D13).

  [Map helper tests](../umol-edn/src/collections/tests.rs) distinguish a
  failed field conversion from an unread key. The [Serde iterator](../umol-edn/src/serde/de/tests.rs)
  continues after a conversion error and stops after a parse error.
  No runtime behavior changed.

  All seven [README examples](../umol-edn/README.md#examples) ran in an
  external consumer with their stated features. Doctests and rustdoc
  passed with defaults, `serde` alone, `bignum` alone and all features.
  Rustdoc denied warnings and missing documentation in both crates.
  The default and all-feature EDN suites, macro tests and Clippy passed.

- **S2d · Additive** [dep: S2c] **Completed.** The [docs.rs build](../umol-edn/Cargo.toml)
  enables all features and [rustdoc](../umol-edn/src/lib.rs) displays
  feature badges. Cargo defaults remain empty. The [macro README](../umol-edn-macros/README.md)
  directs users to the `macros` feature. [Edn](../umol-edn/src/edn.rs)
  describes reading and equality of built-in tags together.

  Both packaged READMEs matched their sources. All four specification
  links resolve locally to the packaged text and its sections at
  `0e30add06`. [202](202-release-followups-2026-08-19.md#published-rust-documentation)
  covers the live pages.

  Nightly rustdoc with `--cfg docsrs` passed with warnings and missing
  documentation denied. Inspection of 51 listings and item pages found
  the expected 18 feature-gated exports, including both derives alongside
  the unconditional traits. The `IndexMap` implementations and big-number
  variants also carried their badges. Rust 1.87 checks, Clippy, default
  rustdoc, and default and all-feature doctests, imports, tags, token and
  whitespace tests passed for the affected crates.

- **S2e · Additive** [dep: S0d.1, S2d] **Completed.** The [EDN workflow](../.github/workflows/edn.yml)
  runs on manual dispatch and on pull requests that touch either EDN
  crate or the workflow itself. One runner reuses compiled dependencies
  across separate Cargo invocations. Publication stays in the
  [workspace release workflow](../.github/workflows/release.yml).

  The workflow adds `serde,bignum` to the [S6b matrix](271-edn-conformance-2026-12-12.md#s6b-verification).
  All ten configurations passed locally, including doctests. The default
  run passed 1,094 tests in `umol-edn` and the all-feature run passed
  2,228 across both crates. The default library passed on Rust 1.87.
  The [renamed consumer](../umol-edn/tests/renamed/Cargo.toml), both
  Clippy runs and the four S2c rustdoc checks also passed.

  The workflow passed GitHub Actions schema validation and shell syntax
  checks. Applied locally to the tracked paths and the new workflow, the
  filters selected all 65 files in the two crates and only the workflow
  outside them. Verification did not include a hosted run.
