# 273 — Molecular DSL parsing and integer representation

Status: Proposed
Date: 2026-12-13
Relates: [164](164-dsl-edn-worklist-2026-07-27.md),
[271](271-edn-conformance-2026-12-12.md),
[molecular DSL specification](../umol-graph-ir/spec/umol-dsl-spec.md),
[data type contracts](../docs/development/data-types.md),
[representation integrity](../docs/development/integrity.md)

## Scope

Review the molecular DSL readers in `umol-graph-ir`, including their use of
EDN and the integer values carried into graph IR. The issues below came from
[271](271-edn-conformance-2026-12-12.md). The S numbers identify the original
items. They impose no dependency on the EDN work or on one another.

For well-formed inputs the tree and streaming readers should produce identical
values. The stream may fail at the first error. Different diagnostics for
malformed inputs are acceptable. Weigh any proposed extra parsing, buffering
or validation against its benefit to callers.

## Reader issues

### Embedded grammar locations

**S4f.** The [reaction span reader](../umol-graph-ir/src/dsl/reaction_span.rs)
converts each of nine entry kinds through a tree. In
`{:atoms [{:modify ["C" "C#z"]}]}` the text and tree paths both report an
empty `Subgrammar` path. The failing string starts at byte 23. The text reader
already reports `@19` for the alias in `{:atom-aliases [:c "C#z"] :atoms [:c]}`.
[Numeric](../umol-graph-ir/src/dsl/constraint.rs) and
[boolean](../umol-graph-ir/src/dsl/boolean.rs) strings inside constraints also
lose their opening quote locations.

Decide whether the diagnostic and streaming benefits justify separate span
entry readers. Check both sides of modifications, additions, removals,
unchanged entries, aliases, escaped strings, repeated text, multibyte
comments and discards. For source locations, count UTF-8 bytes from the start
of the original input. Conversion from an existing tree has no positions.
Check allowed keys, nesting depth and the S4d span cost for 128 copies of
`{:modify ["C" "N"]}` in `:atoms`.

### Trailing input after conversion failure

**S7b, entity readers only.** [Entity readers](../umol-graph-ir/src/dsl/edn_utils.rs)
scan trailing input after conversion fails. For `7 8`, a standalone reader
can report trailing content at byte 2 after discovering a type mismatch at
byte 0. Check whether the first error can be returned immediately, including
when a large tail follows. Successful reads still require one complete form.

### Bond reader cost

**S7c.** The S4d measurements for `"1"` varied by build and sample size.
Compare [quoted bonds and keyword shorthands](../umol-graph-ir/src/dsl/bond.rs)
in isolation and inside molecules. Measure the string-only operation on the
same build. Verify any improvement across inputs and sample sizes while
preserving supported inputs and source locations.

## Integer widths in graph-IR forms

### Why the width matters

In `#R(262)1`, the author asks for one ring of size 262. Storing the size with
an unchecked cast to `u8` turns that into a request for a six-membered ring.
The [structured readers](../umol-graph-ir/src/dsl/constraint.rs) make this
cast for `{:ring-membership {:size 262 :count 1}}`. The
[compact reader](../umol-graph-ir/src/dsl/predicate.rs) parses the size
directly as `u8` and rejects 262. Neither preserves the original constraint.

The distinction is observable. Under §5.5, atom and localized-bond predicates
count relevant rings through size 22. The derived count for size 262 is zero,
so the assertion fails even on an atom that belongs to one six-membered ring.
The same scope with count zero would succeed. Dative-bond ring membership is
a stored assertion with no derived projection.

### Proposal

Use `i64` for integer literals in open forms where callers need to preserve
the supplied value. [NumForm](../umol-graph-ir/src/ir/num.rs) already uses it
for literals, finite sets and range bounds. Ordinary EDN integers arrive as
`i64` through both `Edn::Int` and `read_i64`. Storing the value directly keeps
`RingMembershipDsl` and `TopicityDsl` transparent wrappers around their forms.
A separate DSL representation would duplicate the affected fields and move
the same conversion into the DSL-to-IR step.

| Value | Current storage | Proposed treatment |
| --- | --- | --- |
| Ring count | `NumForm` | Keep the full expression language. |
| Ring size | `RingScope::Size(u8)` | Use `Size(i64)`. The size remains a single literal and a constraint key. |
| Isotope mass | `u32` in `IsotopeMassForm` and `IsotopeMass` | Consider `i64` for literals, set members, variable domains and the exact mass number together. |
| Topicity pair | Two `StereoLigandPosition(u32)` values | Decide whether the position belongs with open literals or with frame indices. |
| Stereo cosets | `u32` | Retain the explicit numeral limit in §5.8. Validity for a particular kind is a separate question. |

Graph IDs, storage indices, permutation storage and collection lengths keep
their existing representations and arithmetic assumptions. This proposal
requires no change to `umol-edn`.

### Where checks belong

The grammar determines which spellings a field admits. Ring sizes and ligand
positions are `nat` in §§5.5, 7.11 and 7.12. Signed storage alone gives no
reason to accept a minus sign there. Lexical `nat` is unbounded, so `i64`
would still be an implementation limit. Section 7.2 assigns numerical limits
to concrete values. Its ring-membership row does not give the size selector
an independent bound.

Keep open forms available for patterns, edits and explicit validation. Any
new tier-1 check needs an individual justification identifying the common
downstream operations it simplifies and the failure it prevents. A field's
current storage width alone supplies neither. A consumer that needs a narrower
value must identify the requirement at its own boundary.

### Open decisions and evidence

**Roundtrips.** An open Rust or Python form could hold `Size(-1)` after a
change to `i64`. The current grammar cannot spell it and
[ToEdn](../umol-edn/src/traits.rs) returns a value directly. Decide whether
the roundtrip guarantee covers only values expressible in the DSL or whether
preserving all signed literals warrants a grammar change. Use the same test
for any other `nat` field under consideration.

**Ring scope.** Should §7.2 explicitly distinguish the count from the size
selector? Under the proposal, sizes 6 and 262 must remain distinct through
compact and structured reads, rendering, [edit keys](../umol-graph-ir/src/dsl/edit.rs)
and lookup. The [ring views](../umol-graph-ir/src/ir/view/ring.rs) can compare
the measured length as `i64` to the supplied size. A six-membered ring gives
a direct test of both counts.

**Isotope mass.** [AsLit](../umol-graph-ir/src/ir/traits.rs) promises exact
projection for every ground value. Widening only [IsotopeMassForm](../umol-graph-ir/src/ir/atom.rs)
would leave `Lit(4294967296)` without an exact `IsotopeMass::MassNumber`.
Returning `None` would violate the [projection law](../umol-graph-ir/tests/property/lattice.rs).
Keep `Natural` distinct. Decide whether preserving such literals warrants
changing both types and their consumers, including [fingerprints](../umol-graph/src/fingerprint/ecfp.rs)
and [depiction](../umol-io/src/depict/molecule.rs). Section 5.3 also spells a
single mass as `signed-int`, while the [compact reader](../umol-graph-ir/src/dsl/atom.rs)
uses an unsigned integer. Resolve that discrepancy separately from the
concrete `u32` requirement in §7.2.

**Ligand positions.** The [compact reader](../umol-graph-ir/src/dsl/stereo.rs)
reads a position as `usize` and casts it to `u32`. On a 64-bit target,
`#o(0,4294967297)=` can therefore name positions 0 and 1. For structured
input, the [streaming reader](../umol-graph-ir/src/dsl/constraint.rs)
casts `i64` to `u32` and the tree reader rejects values outside `u32`.
Either choice of width must keep that input from silently selecting
position 1. With `i64`, an inline constraint
could retain the supplied position until an operation such as
[stereo validation](../umol-graph/src/ops/validate/stereo.rs) needs the frame.
[Top-level constraints](../umol-graph-ir/src/ir/stereo/integrity.rs) already
require each position to lie in the referenced frame at publication. Check
that relationship before converting to an index. With `u32`, specify the
representable range consistently across both syntaxes.

For each adopted change, check that the Rust and Python constructors, getters,
constraint keys and literal projections preserve the same values. Exercise
the compact and structured forms where available and compare successful EDN
tree and streaming results. Matching diagnostics on malformed input is outside
this work.

## DSL verification

**S6b, graph-IR portion.** Verify the molecule, reaction and reaction-span
examples through both readers. Run `cargo test -p umol-graph-ir --features proptest`
for the graph-IR properties. Compare the [configuration benchmarks](../umol-graph-ir/benches/parsing.rs)
with the [S0c measurements](271-edn-conformance-2026-12-12.md#native-conversions)
for `IsotopeDefault`, `AtomDefaults` and `MoleculeDefaults` with the same
inputs and features. The `edn_defaults` group measures those downstream
uses of the EDN derives. The small record and nested rows in `umol-edn`
cover the derives independently.
