# 266 — Delta correspondence transport and reaction-span reversal / entry extraction

Status: Completed
Date: 2026-12-10
Relates: [168](168-api-hygiene-2026-07-27.md),
[184](184-deltas-and-edits-2026-08-04.md),
[209](209-normalization-canonical-semantics-2026-08-25.md),
[214](214-aggregate-frame-semantics-2026-08-28.md),
[233](233-graph-ir-delta-review-2026-09-23.md),
[236](236-operation-ownership-copy-costs-2026-10-09.md),
[244](244-reaction-span-canonicalization-2026-11-09.md),
[255](255-reaction-span-bond-normalization-2026-11-26.md),
[260](260-graph-symmetry-restructuring-2026-11-30.md),
[data-types guide](../docs/development/data-types.md),
[integrity guide](../docs/development/integrity.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md),
[property-tests guide](../docs/development/property-tests.md),
[Python API guide](../docs/development/python-api.md)

## 1. Motivation and scope

Two missing public operations on `umol-graph-ir`'s reaction types force downstream consumers (in
particular reaction-template composition in `experimental/fragment`) to duplicate low-level IR
unpacking and entity-ID rewriting across all entity kinds:

1. **Delta correspondence transport:** `Constraint`, `MoleculeConstraint`, `RelationalConstraint`,
   `StereoLigand`, and all six overlay tables already expose `map` / `try_map` over
   correspondences, while `Delta`, `Deltas`, and the nine per-entity `*Delta` enums expose only
   `inverse` and participant-frame `FrameTransport`. Callers embedding operand deltas into a shared
   union ID frame must manually match all nine `Delta` variants and rewrite every owner ID,
   bond/overlay participant, stereo site/ligand, and constraint.
2. **Reaction-span reversal and entry extraction:** `ReactionSpan` already exposes `from_entries` /
   `try_from_entries` taking `ReactionSpanEntries`, implements private `fn reverse_sides(&self) ->
   Self`, and stores six overlay span containers that all implement `pub(crate) fn
   into_entries(self)`. However, `ReactionSpan` exposes neither in-frame side reversal (preserving
   union-frame entity IDs, unlike `Reaction::reverse` which re-anchors to `rhs`) nor
   `into_entries(self) -> ReactionSpanEntries` (the only structural rebuild path on `ReactionSpan`,
   which has no editor).

### Scope boundaries

- **In scope:**
  - `map` / `try_map(&MoleculeCorrespondence)` on all nine `*Delta` enums (`AtomDelta`,
    `BondDelta`, `DativeBondDelta`, `AromaticSystemDelta`, `MulticenterBondDelta`,
    `NoncovalentBondDelta`, `StereoAtomDelta`, `StereoBondDelta`, `ConstraintDelta`), `Delta`, and
    `Deltas` in `umol-graph-ir`, with unit and property tests.
  - `EntitySpan::reverse`, `ConstraintSpan::reverse`, `ReactionSpan::reverse`, and
    `ReactionSpan::into_entries` in `umol-graph-ir`, retiring private `reverse_sides`,
    `reverse_entity_span`, and `reverse_constraint_span`, with unit and property tests.
  - `ReactionSpan.reverse()` in `umol-py`, with Rust unit tests and pytest coverage.
  - Normative documentation updates in `docs/development/data-types.md` and
    `docs/development/python-api.md`.
- **Out of scope:**
  - `umol-py` bindings for `Delta` / `Deltas` / `*Delta` `map` / `try_map` (low-level
    reaction-engine correspondence plumbing with no Python use case; consistent with
    `Constraint::map` and `Molecule::remap` being Rust-only).
  - `Molecule::into_entries` (`Molecule` already has `MoleculeEditor` / `Molecule::edit`, unlike
    `ReactionSpan`).
  - `umol-py` `ReactionSpan.into_entries` (Python has no `ReactionSpanEntries` carrier).
  - `Reaction::to_reaction_span` error-type expansion (after `Reaction::try_new` checks
    representation integrity, remaining `Err(Contradiction)` outcomes are cross-operand or
    materialization conflicts; error typing stays coordinated with
    [168](168-api-hygiene-2026-07-27.md), [233](233-graph-ir-delta-review-2026-09-23.md), and
    [255](255-reaction-span-bond-normalization-2026-11-26.md)).
  - `Molecule` automorphism/isomorphism witness exposure (owned by
    [260](260-graph-symmetry-restructuring-2026-11-30.md)).

## 2. Settled design

### 2.1 Delta correspondence transport (`umol-graph-ir`)

Every `*Delta` lives in a molecule-level union ID frame, so `MoleculeCorrespondence` is the uniform
transport carrier (matching `Constraint::map`, `MoleculeConstraint::map`, and
`RelationalConstraint::map`, and mirroring `inverse` across all nine `*Delta` enums plus `Delta`).
`MoleculeRemapping` already widens to `MoleculeCorrespondence` via `From<&MoleculeRemapping>`.

#### Public Rust signatures (`umol-graph-ir/src/ir/delta.rs`)

On each of `AtomDelta`, `BondDelta`, `DativeBondDelta`, `AromaticSystemDelta`,
`MulticenterBondDelta`, `NoncovalentBondDelta`, `StereoAtomDelta`, `StereoBondDelta`,
`ConstraintDelta`, `Delta`, and `Deltas`:

```rust
pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self
pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self>
```

#### Semantics and laws

- **Ownership:** Consumes `self` and borrows `&MoleculeCorrespondence` (per
  `docs/development/data-types.md` §Operation ownership).
- **Referenced IDs mapped per type:**
  - `AtomDelta`: owner `id` via `correspondence.atoms()`.
  - `BondDelta`: owner `id` via `bonds()`; `Add`/`Remove` `atoms` via `atoms()`.
  - `DativeBondDelta`: owner `id` via `dative_bonds()`; `Add`/`Remove` `donors` and `acceptor` via
    `atoms()`.
  - `AromaticSystemDelta`: owner `id` via `aromatic_systems()`; `Add`/`Remove` `atoms` via
    `atoms()`.
  - `MulticenterBondDelta`: owner `id` via `multicenter_bonds()`; `Add`/`Remove` `atoms` via
    `atoms()`.
  - `NoncovalentBondDelta`: owner `id` via `noncovalent_bonds()`; `Add`/`Remove` `atoms` via
    `atoms()`.
  - `StereoAtomDelta`: owner `id` via `stereo_atoms()`; `Add`/`Remove` `site` and each
    `StereoLigand.atom_id` via `atoms()` (preserving `StereoLigandKind`, including virtual ligands).
  - `StereoBondDelta`: owner `id` via `stereo_bonds()`; `Add`/`Remove` `site` via `bonds()` and
    each `StereoLigand.atom_id` via `atoms()` (preserving `StereoLigandKind`).
  - `ConstraintDelta`: inner `Constraint` via `Constraint::try_map(correspondence)`.
  - `Delta`: 9-arm delegation to each variant's `try_map`.
  - `Deltas`: maps every entry in order; fails with `None` if any entry fails.
- **Preservation and failure:** No `*FieldChange` or per-entity `*ConstraintForm` carries entity
  IDs. Payloads, participant sequence order, `StereoLigandKind`, and `Deltas` entry order are
  preserved verbatim without normalization or entry dropping. Unreferenced entities need not have
  images. `try_map` returns `None` when any referenced entity ID has no image in `correspondence`;
  `map` delegates to `try_map` and panics on a missing image.
- **Semantic laws (property suite):**
  - Identity correspondence is exact: `d.clone().try_map(&id) == Some(d)`.
  - Composition: `d.clone().try_map(&ab).and_then(|d| d.try_map(&bc)) ==
    d.try_map(&ab.compose(&bc).unwrap())` when `bc` covers every image of `d`'s references.
  - Commutes with inversion: `d.clone().try_map(&c).map(T::inverse) == d.inverse().try_map(&c)` for
    every `*Delta` and `Delta`.
  - Missing image on any referenced ID returns `None` from `try_map` and panics in `map`.

### 2.2 Span reversal and entry extraction (`umol-graph-ir`, `umol-py`)

#### Public Rust signatures

```rust
// umol-graph-ir/src/ir/span.rs
impl<T> EntitySpan<T> {
    pub fn reverse(self) -> Self
}

impl ConstraintSpan {
    pub fn reverse(self) -> Self
}

// umol-graph-ir/src/ir/reaction_span.rs
impl ReactionSpan {
    pub fn reverse(self) -> Self
    pub fn into_entries(self) -> ReactionSpanEntries
}
```

#### Public Python signature (`umol-py/src/reaction_span.rs`)

```rust
// #[pymethods] impl ReactionSpan
fn reverse(&self) -> Self
```

#### Semantics and laws

- **Storage:** `ReactionSpan` retains its exact existing fields (no prebuilt `ReactionSpanEntries`).
- **`EntitySpan::reverse(self) -> Self`:** `Unchanged(v) -> Unchanged(v)`, `Added(v) ->
  Removed(v)`, `Removed(v) -> Added(v)`, `Modified { lhs, rhs } -> Modified { lhs: rhs, rhs: lhs }`.
- **`ConstraintSpan::reverse(self) -> Self`:** `Unchanged(c) -> Unchanged(c)`, `Added(c) ->
  Removed(c)`, `Removed(c) -> Added(c)`.
- **`ReactionSpan::reverse(self) -> Self`:**
  - Swaps `L ↔ R` **in-frame**, preserving union-frame entity IDs (does not re-anchor to `rhs`).
  - Consumes `self`, reusing `self.graph` and uniquely owned `Arc` buffers (`Arc::unwrap_or_clone`)
    and overlay span stores (`into_entries`), and mapping element spans with `EntitySpan::reverse`
    and `ConstraintSpan::reverse`. Replaces private `fn reverse_sides(&self) -> Self`,
    `reverse_entity_span`, and `reverse_constraint_span`.
  - Infallible: reversing a closed `ReactionSpan` preserves union-frame integrity, both projected
    sides, stereo kind agreement, and constraint-span state uniqueness by construction.
  - `Reaction::reverse(&self)` delegates to `Ok(self.to_reaction_span()?.reverse().to_reaction())`.
  - Python `ReactionSpan.reverse(&self) -> Self` returns an independent reversed `ReactionSpan`
    leaving `self` unchanged (consistent with `Reaction.reverse()` and copy-on-write cloning).
- **`ReactionSpan::into_entries(self) -> ReactionSpanEntries`:**
  - Consumes `self` and builds `ReactionSpanEntries` on demand from existing storage, moving
    uniquely owned `Arc<Vec<_>>` buffers via `Arc::unwrap_or_clone`, pairing each bond entry with
    `self.graph.edge_endpoints(EdgeId(i as u32))`, and calling each overlay store's existing
    `pub(crate) fn into_entries(self)`.
  - Preserves all supplied `EntitySpan` / `ConstraintSpan` variants (including redundant `Modified`)
    and entity ordering without normalization.
- **Semantic laws (property suite):**
  - `EntitySpan::reverse`, `ConstraintSpan::reverse`, and `ReactionSpan::reverse` are exact
    involutions: `x.clone().reverse().reverse() == x`.
  - For `reversed = span.clone().reverse()`: `reversed.lhs() == span.rhs()`, `reversed.rhs() ==
    span.lhs()`, `reversed.correspondence() == span.correspondence().reverse()`, and
    `reversed.entity_counts() == span.entity_counts()`.
  - `ReactionSpan::from_entries(span.clone().into_entries()) == span` (exact structural equality).
  - `span.clone().reverse().into_entries()` agrees with reversing every `EntitySpan` and
    `ConstraintSpan` in `span.into_entries()`.

### 2.3 Cross-crate, language, test, and documentation consequences

- **`umol-graph-ir`:** Purely additive public surface on `delta.rs`, `span.rs`, and
  `reaction_span.rs`; zero new public types, zero breaking signature changes.
- **`umol-py`:** Adds `ReactionSpan.reverse()` only; zero new Python classes or exception types.
- **Tests:** All new unit tests follow the `test-writing` skill (`#[rstest]`, `#[case]` tables,
  source-order placement, exact structural assertions); property suites in `tests/property/delta.rs`
  and `tests/property/reaction/span.rs` follow `docs/development/property-tests.md`.
- **Living guides:** `docs/development/data-types.md` records `Delta`/`Deltas` reference transport
  and `ReactionSpan::{reverse, into_entries}`; `docs/development/python-api.md` records
  `ReactionSpan.reverse`.

### 2.4 Rejected alternatives

- **Per-entity `*Delta` `map` taking separate `&Correspondence<...>` arguments:** Six overlay
  `*Delta`s require 2–3 distinct ID tables with no existing pair/triple carrier, breaking the
  single-argument `map(self, correspondence)` convention and adding non-uniform arity with no
  caller benefit.
- **`Delta`/`Deltas`-only `map` without per-entity `*Delta` methods:** All nine `*Delta` enums are
  already first-class public types with `inverse` and `for_update`; keeping `map`/`try_map` on them
  costs zero extra implementation code and preserves symmetry with `Constraint` /
  `MoleculeConstraint` / `RelationalConstraint`.
- **Exposing `Delta`/`Deltas` `map`/`try_map` in `umol-py`:** Adds 22 methods to `umol-py/src/delta.rs`
  with no Python use case (matching Rust-only `Constraint::map` and `Molecule::remap`).
- **Adding `Molecule::into_entries`:** `Molecule` already has `MoleculeEditor` / `Molecule::edit`,
  so exposing flat entry extraction purely for symmetry with `ReactionSpan` has no consumer.
- **Prebuilding or caching `ReactionSpanEntries` inside `ReactionSpan`:** Duplicates storage and
  violates `ReactionSpan`'s closed `Graph` + `Arc` representation; building on demand in
  `into_entries(self)` moves uniquely owned buffers cleanly.
- **Borrowing `ReactionSpan::reverse(&self)`:** Consuming `reverse(self) -> Self` matches
  `data-types.md` §Operation ownership and `ReactionSpan::{remap, normalize, reframe, canonicalize}`
  while reusing `self.graph` and uniquely owned `Arc` storage.
- **Expanding `Reaction::to_reaction_span` error typing:** Every post-`try_new` failure is a genuine
  cross-operand or materialization conflict; changing `Contradiction` belongs to the broader error
  review tracked by [168](168-api-hygiene-2026-07-27.md), [233](233-graph-ir-delta-review-2026-09-23.md),
  and [255](255-reaction-span-bond-normalization-2026-11-26.md).

## 3. Staged implementation plan

Notation: `S0`–`S3` are green stage milestones; `S0a`, `S0b`, ... are individually reviewable
subitems carrying their own `#[rstest]` or property tests.

### Stage S0 — Delta correspondence transport (`umol-graph-ir`)

- **S0a** *(done)* (`umol-graph-ir/src/ir/delta.rs`) — **additive (green)** `[dep: none]`
  - Add `pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self` and
    `pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self>` on `AtomDelta`,
    `BondDelta`, `DativeBondDelta`, `AromaticSystemDelta`, `MulticenterBondDelta`,
    `NoncovalentBondDelta`, `StereoAtomDelta`, `StereoBondDelta`, and `ConstraintDelta`.
  - Add `#[rstest]` unit tests in `delta.rs` covering all nine `*Delta` enums across `Add`,
    `Remove`, `ModifyField`, and `ModifyConstraint`, virtual stereo ligands (`ImplicitHydrogen`,
    `LonePair`, `Virtual`), identity preservation, and missing-image `None` / `#[should_panic]`
    cases.
- **S0b** *(done)* (`umol-graph-ir/src/ir/delta.rs`) — **additive (green)** `[dep: S0a]`
  - Add `pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self` and
    `pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self>` on `Delta`
    (9-arm delegation) and `Deltas` (order-preserving, non-normalizing `Option` collect).
  - Add `#[rstest]` unit tests in `delta.rs` covering `Delta` and `Deltas` (empty collection,
    order and duplicate preservation, partial failure returning `None`, and `map` panic).
- **S0c** *(done)* (`umol-graph-ir/tests/property/delta.rs`) — **additive (green)** `[dep: S0b]`
  - Extend delta proptest strategies to cover all nine delta kinds (all six overlay delta kinds and
    virtual stereo ligands) and `Deltas`.
  - Add property tests verifying identity correspondence, `MoleculeCorrespondence::compose`
    compatibility, `inverse` commutativity across all nine `*Delta` enums and `Delta`, and
    missing-image `None` rejection.

### Stage S1 — Span reversal and entry extraction (`umol-graph-ir`)

- **S1a** *(done)* (`umol-graph-ir/src/ir/span.rs`) — **additive (green)** `[dep: none]`
  - Add `pub fn reverse(self) -> Self` on `EntitySpan<T>` and `ConstraintSpan`.
  - Add `#[rstest]` unit tests in `span.rs` covering every `EntitySpan` and `ConstraintSpan`
    variant and exact involution.
- **S1b** *(done)* (`umol-graph-ir/src/ir/reaction_span.rs`) — **additive (green)** `[dep: S1a]`
  - Add `pub fn reverse(self) -> Self` and `pub fn into_entries(self) -> ReactionSpanEntries` on
    `ReactionSpan`.
  - Retire private `fn reverse_sides(&self) -> Self`, `reverse_entity_span`, and
    `reverse_constraint_span`; update `Reaction::reverse` to call
    `self.to_reaction_span()?.reverse().to_reaction()` and migrate the internal `reverse_sides`
    test.
  - Add `#[rstest]` unit tests in `reaction_span.rs` covering `ReactionSpan::reverse` (involution,
    union-ID preservation on non-LHS-anchored spans, `lhs`/`rhs`/`correspondence` swap, all eight
    entity kinds and constraints) and `ReactionSpan::into_entries` (exact `from_entries` roundtrip,
    redundant `Modified` preservation, non-LHS-anchored ordering preservation).
- **S1c** *(done)* (`umol-graph-ir/tests/property/reaction/span.rs`) — **additive (green)** `[dep: S1b]`
  - Add property tests verifying `ReactionSpan::reverse` involution, `lhs`/`rhs`/`correspondence`
    and `entity_counts` swap, `to_reaction` agreement with `Reaction::reverse`,
    `ReactionSpan::from_entries(span.clone().into_entries()) == span`, and commutation of `reverse`
    with `into_entries`.

### Stage S2 — Python bindings (`umol-py`)

- **S2a** *(done)* (`umol-py/src/reaction_span.rs`, `umol-py/tests/test_reaction_span.py`,
  `umol-py/tests/test_import.py`) — **additive (green)** `[dep: S1b]`
  - Expose `ReactionSpan.reverse(&self) -> Self` in `umol-py/src/reaction_span.rs`.
  - Add Rust unit tests in `umol-py/src/reaction_span.rs` and pytest coverage in
    `umol-py/tests/test_reaction_span.py` (plus `test_import.py` if method exports are checked
    there), verifying independence of the returned `ReactionSpan`, involution, and `lhs`/`rhs`
    swapping without mutating `self`.

### Stage S3 — Normative documentation and verification gate

- **S3a** *(done)* (`docs/development/data-types.md`, `docs/development/python-api.md`,
  `discussion/266-delta-map-span-reverse-entries-2026-12-10.md`, `discussion/000-status.md`) —
  **verification (green)** `[dep: S0c, S1c, S2a]`
  - Update `docs/development/data-types.md` (delta correspondence transport alongside constraint
    transport; `ReactionSpan::reverse` and `ReactionSpan::into_entries`) and
    `docs/development/python-api.md` (`ReactionSpan.reverse`).
  - Run full verification gate:
    - `cargo +nightly fmt --all -- --check`
    - `cargo clippy --workspace --all-targets -- -D warnings`
    - `cargo test --workspace`
    - `cargo test -p umol-graph-ir --features proptest --test property`
    - `umol-py/.venv` (Python 3.13): `maturin develop` and `pytest -q umol-py/tests`
  - Inspect full diff and Symbol Diff across all visibilities; mark completed subitems and close
    out doc 266 and `discussion/000-status.md`.

### Critical path and deferrable follow-ups

- **Critical path:** `S0a → S0b → S0c → S3a` in parallel with `S1a → S1b → {S1c, S2a} → S3a`.
- **Deferrable follow-ups (out of scope):**
  - Migrating `experimental/fragment` (`combination.rs`, `composition.rs`, `same.rs`, `stereo.rs`)
    onto `Deltas::map`, `ReactionSpan::reverse`, and `ReactionSpan::into_entries` on
    `feature/molecule-reaction-sets` after this branch merges into `main`.
  - Broader `Reaction::to_reaction_span` error typing under [168](168-api-hygiene-2026-07-27.md),
    [233](233-graph-ir-delta-review-2026-09-23.md), and
    [255](255-reaction-span-bond-normalization-2026-11-26.md).
  - Public `Molecule` automorphism witnesses under
    [260](260-graph-symmetry-restructuring-2026-11-30.md).
