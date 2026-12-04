# 263 — Selective hydrogen folding and unfolding

Status: Completed
Date: 2026-12-03
Relates: [166](166-molecule-ops-2026-07-27.md),
[242](242-stereo-transformers-2026-10-29.md),
[258](258-graph-logic-constraint-basis-2026-11-29.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[262](262-iupac-depiction-rules-2026-12-03.md),
[data-type guide](../docs/development/data-types.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md),
[Python API guide](../docs/development/python-api.md)

## 1. Motivation and scope

`HydrogenFolder` and `HydrogenUnfolder` in `umol-graph` currently act uniformly on the entire
molecule: folding collapses every eligible ordinary explicit hydrogen into its partner's
implicit-hydrogen count, and unfolding expands every positive literal implicit-hydrogen count into
ordinary explicit hydrogens.

Selective hydrogen folding and unfolding supports both targeted graph-IR manipulation (such as
exposing explicit hydrogens on reactive or prochiral centers per
[242](242-stereo-transformers-2026-10-29.md)) and graph-level preparation for IUPAC depiction
([262](262-iupac-depiction-rules-2026-12-03.md), such as unfolding implicit hydrogens at fused-ring
junction stereocenters under `ST-1.3.2` or aldehydes under `GR-2.1.4` while keeping `umol-io`
depiction topology-preserving).

### Scope boundaries

- **In scope:** explicit `AtomId`-based selective folding and unfolding in `umol-graph`
  (`ops::transform`), dedicated selection structs extensible for future partner/query filters,
  uniform `Transform` receiver methods on `Molecule`, strict-request error variants and scoped
  checking, property laws, benchmarks, `umol-py` bindings, and normative doc updates
  (`docs/development/operations.md`, `docs/development/nomenclature.md`).
- **Out of scope:** declarative structural/chemical selection categories (such as fused-ring
  junctions, stereo participation, or functional groups), which belong in a single unified query
  layer grounded in [258](258-graph-logic-constraint-basis-2026-11-29.md) rather than duplicated
  across individual transformers; partial per-partner unfolding counts; automatic topology mutation
  inside `umol-io` depiction; changes to `umol-graph-ir` storage or edit primitives.

## 2. Settled design

### 2.1 Selection types

Target selection does not belong inside `*Config` (which governs operational execution such as
algorithms, modes, and limits). Selection lives in dedicated open `*Selection` structs passed
directly to the transformers and `Transform` methods (separately from any future `*Config`):

```rust
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FoldHydrogensSelection {
    pub hydrogens: Option<BTreeSet<AtomId>>,
}

impl FoldHydrogensSelection {
    pub fn matches(&self, atom: AtomId) -> bool;
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UnfoldHydrogensSelection {
    pub partners: Option<BTreeSet<AtomId>>,
}

impl UnfoldHydrogensSelection {
    pub fn matches(&self, atom: AtomId) -> bool;
}
```

- **Target identity:** `FoldHydrogensSelection` selects **explicit hydrogen** atoms (`hydrogens`);
  `UnfoldHydrogensSelection` selects **partner** atoms (`partners`). Keeping the two structs and
  field names distinct allows adding `partners: Option<BTreeSet<AtomId>>` to
  `FoldHydrogensSelection` or unified [258](258-graph-logic-constraint-basis-2026-11-29.md) query
  fields to both structs later via field-wise intersection without renaming.
- **Polarity:** include-only (`None` = unrestricted; `Some(set)` = restricted to `set`; empty set
  selects nothing), matching `StereoSelection.sites`.
- **Open-carrier contract:** construction preserves the supplied IDs without checking them against
  a molecule. The executing transformer validates all supplied IDs before indexing or mutation.

### 2.2 Transformers and `Transform` trait

```rust
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HydrogenFolder {
    selection: FoldHydrogensSelection,
}

impl HydrogenFolder {
    pub fn new(selection: FoldHydrogensSelection) -> Self;
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HydrogenUnfolder {
    selection: UnfoldHydrogensSelection,
}

impl HydrogenUnfolder {
    pub fn new(selection: UnfoldHydrogensSelection) -> Self;
}
```

Both structs drop `Copy` (because `BTreeSet` is heap-allocated) while keeping `Clone, Debug,
Default, PartialEq, Eq` and implementing `Transformer` unchanged.

`Transform` on `Molecule` takes the selection directly for uniformity with `aromatize`, `kekulize`,
`add_stereo`, and `remove_stereo` (breaking change on the prior zero-argument methods):

```rust
fn fold_hydrogens(self, selection: FoldHydrogensSelection) -> Result<Self, FoldHydrogensError>;
fn fold_hydrogens_into(&mut self, selection: FoldHydrogensSelection) -> Result<(), FoldHydrogensError>;
fn unfold_hydrogens(self, selection: UnfoldHydrogensSelection) -> Result<Self, UnfoldHydrogensError>;
fn unfold_hydrogens_into(&mut self, selection: UnfoldHydrogensSelection) -> Result<(), UnfoldHydrogensError>;
```

Both transformers remain completely model-free and perception-free (no `StereoModel`, `RingSet`, or
`GraphSymmetry`).

### 2.3 Folding semantics and errors

```rust
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum FoldHydrogensError {
    #[error("hydrogen selection references unavailable atom {atom}")]
    InvalidAtom { atom: AtomId },
    #[error("atom {atom} is not an eligible ordinary hydrogen to fold")]
    IneligibleHydrogen { atom: AtomId },
    #[error("partner {partner} of hydrogen {hydrogen} has a non-concrete implicit-hydrogen count")]
    NonConcretePartnerHydrogenCount {
        hydrogen: AtomId,
        partner: AtomId,
        value: NumForm,
    },
    #[error("atom {atom} has negative implicit-hydrogen count {count}")]
    NegativeImplicitHydrogenCount { atom: AtomId, count: i64 },
    #[error("folding hydrogen {hydrogen} would repeat an implicit-hydrogen ligand in {entity}")]
    StereoHydrogenConflict { entity: Entity, hydrogen: AtomId },
}
```

- **Unrestricted (`hydrogens: None`):** identical to existing `HydrogenFolder` behavior. Ineligible
  hydrogens, non-hydrogens, and hydrogens on partners with non-literal `implicit_hydrogens` are
  skipped; negative affected partner counts and stereo conflicts reject planning.
- **Explicit selection (`hydrogens: Some(ids)` — strict request):**
  1. Validate every `atom` in `ids` (ascending `AtomId`) against `molecule.atoms().count()` →
     `InvalidAtom { atom }`.
  2. Validate every `atom` in `ids` (ascending `AtomId`) against the ordinary-hydrogen eligibility
     rules (concrete default `H` attributes, degree 1, ordinary concrete single bond, known non-`H`
     partner, no molecule-constraint references to atom or bond, no incident non-stereo overlays,
     not a `StereoAtom` site or `StereoBond` site) → `IneligibleHydrogen { atom }`; if eligible
     except that its partner has a non-literal `implicit_hydrogens` count →
     `NonConcretePartnerHydrogenCount { hydrogen, partner, value }`.
  3. Run the existing partner-count, constraint-adjustment, and stereo-frame planning restricted to
     selected hydrogens (`NegativeImplicitHydrogenCount`, `StereoHydrogenConflict`).
- **Multiple explicit hydrogens on one partner:** selecting one of several explicit hydrogens on the
  same partner folds only the selected hydrogen (including on a stereo site, converting only the
  folded ligand to `StereoLigandKind::ImplicitHydrogen` while retaining the unselected explicit
  hydrogen ligand if `count + added <= 1`).
- **Idempotence:** unrestricted folding (`hydrogens: None`) remains idempotent. Explicit folding
  (`hydrogens: Some(nonempty)`) is not generally idempotent on repeated application with the same
  IDs because topology removal compacts `AtomId`s.

### 2.4 Unfolding semantics and errors

```rust
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum UnfoldHydrogensError {
    #[error("hydrogen selection references unavailable atom {atom}")]
    InvalidAtom { atom: AtomId },
    #[error("atom {atom} has a non-concrete implicit-hydrogen count")]
    NonConcreteHydrogenCount { atom: AtomId, value: NumForm },
    #[error("atom {atom} has negative implicit-hydrogen count {count}")]
    NegativeImplicitHydrogenCount { atom: AtomId, count: i64 },
    #[error("implicit-hydrogen ligand on atom {atom} in {entity} has a non-concrete count")]
    NonConcreteStereoHydrogenCount {
        entity: Entity,
        atom: AtomId,
        value: NumForm,
    },
    #[error(
        "atom {atom} has implicit-hydrogen count {implicit_hydrogens} but {virtual_hydrogens} virtual hydrogens in {entity}"
    )]
    StereoHydrogenCountMismatch {
        entity: Entity,
        atom: AtomId,
        implicit_hydrogens: i64,
        virtual_hydrogens: usize,
    },
}
```

- **Whole-partner expansion:** every selected partner with positive literal `implicit_hydrogens = k`
  expands all `k` hydrogens to concrete default `H` atoms and ordinary single bonds (appended in
  ascending partner-atom order), zeroes `implicit_hydrogens`, and adjusts localized `#v`/`#D`
  constraints. Selected partners with `Lit(0)` are no-ops (preserving idempotence).
- **Scoped validation and precedence:**
  1. When `partners: Some(ids)`, validate every `atom` in `ids` (ascending `AtomId`) against
     `molecule.atoms().count()` → `InvalidAtom { atom }`.
  2. For selected partners only (ascending `AtomId`), reject literal counts `< 0` with
     `NegativeImplicitHydrogenCount`. Unselected atoms are neither modified nor checked.
  3. For each `StereoAtom` and `StereoBond`, inspect only site/endpoint atoms matching the
     selection: reject count/virtual-H mismatches (`StereoHydrogenCountMismatch`) and non-literal
     counts backing virtual hydrogens (`NonConcreteStereoHydrogenCount`), and replace only
     `StereoLigandKind::ImplicitHydrogen` ligands whose partner matches the selection. Unselected
     endpoints of a `StereoBond` retain their `ImplicitHydrogen` ligands untouched.
  4. When `partners: Some(ids)`, reject any remaining selected partner with a non-literal
     `implicit_hydrogens` count (ascending `AtomId`) with `NonConcreteHydrogenCount { atom, value }`.
     Running stereo checks before step 4 guarantees that `partners: Some(all_atoms)` reports the
     exact same stereo error variant as `partners: None`.
- **Idempotence and partial roundtrip:** unfolding is idempotent for every selection (`None` and
  `Some(partners)`). Unfolding `partners: Some(P)` followed by folding `hydrogens: Some(new_H_ids)`
  restores exact representation equality under the existing roundtrip preconditions. Both selective
  folding and selective unfolding satisfy atom-relabeling equivariance when selection IDs are
  transported through the same atom remapping.

### 2.5 Python surface (`umol-py`)

- Export two immutable frozen classes from `umol` (`umol-py/src/transform.rs`, `umol-py/src/lib.rs`,
  `umol-py/python/umol/__init__.py`), mirroring `StereoSelection`:
  - `FoldHydrogensSelection(*, hydrogens=None)` with `hydrogens -> frozenset[int] | None`,
    `matches(atom: int) -> bool`, equality, and `__repr__`.
  - `UnfoldHydrogensSelection(*, partners=None)` with `partners -> frozenset[int] | None`,
    `matches(atom: int) -> bool`, equality, and `__repr__`.
- Update `Molecule` methods to accept optional keyword-only `*, selection=None` (matching
  `add_stereo`, `remove_stereo`, `kekulize`, and `aromatize`; omitting `selection` uses the
  unrestricted default):
  - `fold_hydrogens(self, *, selection=None) -> Molecule`
  - `fold_hydrogens_into(self, *, selection=None) -> None`
  - `unfold_hydrogens(self, *, selection=None) -> Molecule`
  - `unfold_hydrogens_into(self, *, selection=None) -> None`
- Python exception mapping (`umol-py/src/error.rs`):
  - `FoldHydrogensError`: `InvalidAtom` → `IndexError`; `IneligibleHydrogen`,
    `NegativeImplicitHydrogenCount` → `InvalidStructureError`;
    `NonConcretePartnerHydrogenCount` → `UnderdeterminedError`;
    `StereoHydrogenConflict` → `ModelConversionError`.
  - `UnfoldHydrogensError`: `InvalidAtom` → `IndexError`; `NonConcreteHydrogenCount`,
    `NonConcreteStereoHydrogenCount` → `UnderdeterminedError`;
    `NegativeImplicitHydrogenCount`, `StereoHydrogenCountMismatch` → `InvalidStructureError`.

## 3. Staged implementation plan

Notation: `S0`–`S4` are green stage milestones; `S0a`, `S0b`, ... are individually reviewable
subitems carrying their own `#[rstest]` tests.

### Stage S0 — Selection types and error vocabulary

- **S0a** *(done)* (`umol-graph/src/ops/transform/hydrogens.rs`, `umol-graph/src/ops/transform.rs`) —
  **additive (green)** `[dep: none]`
  - Add `FoldHydrogensSelection` (`hydrogens: Option<BTreeSet<AtomId>>`, `Default`, `matches`) and
    `UnfoldHydrogensSelection` (`partners: Option<BTreeSet<AtomId>>`, `Default`, `matches`), and
    re-export them from `ops::transform`.
  - Add `#[rstest]` unit tests for default values, equality, and `matches` (`None`, empty,
    non-empty).
- **S0b** *(done)* (`umol-graph/src/ops/transform/hydrogens.rs`, `umol-py/src/error.rs`) —
  **breaking (red→green)** `[dep: S0a]`
  - Add `InvalidAtom`, `IneligibleHydrogen`, and `NonConcretePartnerHydrogenCount` to
    `FoldHydrogensError`, and `InvalidAtom` and `NonConcreteHydrogenCount` to
    `UnfoldHydrogensError`.
  - Update `umol-py/src/error.rs` exhaustive matches (`fold_hydrogens_error`,
    `unfold_hydrogens_error`) and error-mapping tests.

### Stage S1 — Selective transformer engines (`umol-graph`)

- **S1a** *(done)* (`umol-graph/src/ops/transform/hydrogens.rs`,
  `umol-graph/src/ops/transform/hydrogens/tests/hydrogen_folder.rs`,
  `umol-graph/src/ops/transform.rs`, `umol-graph/benches/transform.rs`,
  `umol-graph/tests/property/transform/hydrogens.rs`) — **breaking (red→green)** `[dep: S0b]`
  - Store `selection: FoldHydrogensSelection` on `HydrogenFolder` with
    `HydrogenFolder::new(selection)` (plus `Default` for unrestricted folding); migrate unit-struct
    callers to `HydrogenFolder::default()`.
  - Implement selective strict-request planning and error precedence in
    `HydrogenFolder::plan_transform`.
  - Add `#[rstest]` tests covering selective single/multi-hydrogen folding, folding one of multiple
    explicit hydrogens on one partner (ordinary and stereo), empty selection no-op, `InvalidAtom`,
    every `IneligibleHydrogen` condition, `NonConcretePartnerHydrogenCount`, error precedence, and
    in-place preservation on rejection.
- **S1b** *(done)* (`umol-graph/src/ops/transform/hydrogens.rs`,
  `umol-graph/src/ops/transform/hydrogens/tests/hydrogen_unfolder.rs`,
  `umol-graph/src/ops/transform.rs`, `umol-graph/benches/transform.rs`,
  `umol-graph/tests/property/transform/hydrogens.rs`) — **breaking (red→green)** `[dep: S0b]`
  - Store `selection: UnfoldHydrogensSelection` on `HydrogenUnfolder` with
    `HydrogenUnfolder::new(selection)` (plus `Default` for unrestricted unfolding); migrate
    unit-struct callers to `HydrogenUnfolder::default()`.
  - Implement selective strict-request planning, scoped partner/stereo validation, and selective
    `StereoAtom`/`StereoBond` ligand replacement in `HydrogenUnfolder::plan_transform`, aligning
    rustdoc/local `bearer` wording to `partner`.
  - Add `#[rstest]` tests covering selective single/multi-partner unfolding, `Lit(0)` idempotent
    no-op, empty selection no-op, partial `StereoBond` single-endpoint unfolding, unselected
    negative/mismatched atoms ignored, `InvalidAtom`, `NonConcreteHydrogenCount`, stereo-vs-partner
    precedence, and in-place preservation on rejection.

### Stage S2 — `Transform` trait migration, property laws, and benchmarks

- **S2a** *(done)* (`umol-graph/src/ops/transform.rs`, `umol-graph/src/ops/transform/tests.rs`,
  `umol-py/src/molecule.rs`) — **breaking (red→green)** `[dep: S1a, S1b]`
  - Update `Transform::{fold_hydrogens, fold_hydrogens_into, unfold_hydrogens,
    unfold_hydrogens_into}` to accept `FoldHydrogensSelection` / `UnfoldHydrogensSelection`, update
    doctests, receiver tests, and `umol-py/src/molecule.rs` delegation.
- **S2b** *(done)* (`umol-graph/tests/property/transform/hydrogens.rs`,
  `umol-graph/benches/transform.rs`) — **additive (green)** `[dep: S1a, S1b]`
  - Add property tests for selective folding/unfolding conservation, retained-atom readings,
    selective unfolding idempotence, atom-relabeling equivariance with transported selections,
    partial unfold→fold roundtrip, and `partners: Some(all)` vs. `partners: None` error agreement.
  - Add selective hydrogen fold/unfold benchmark fixtures to `umol-graph/benches/transform.rs`.

### Stage S3 — Python bindings (`umol-py`)

- **S3a** *(done)* (`umol-py/src/transform.rs`, `umol-py/src/lib.rs`, `umol-py/python/umol/__init__.py`,
  `umol-py/src/molecule.rs`) — **additive (green)** `[dep: S2a]`
  - Add frozen `FoldHydrogensSelection` and `UnfoldHydrogensSelection` classes and export them from
    `umol`.
  - Update `Molecule.{fold_hydrogens, fold_hydrogens_into, unfold_hydrogens,
    unfold_hydrogens_into}` to accept keyword-only `*, selection=None`.
- **S3b** *(done)* (`umol-py/src/transform.rs`, `umol-py/tests/test_import.py`,
  `umol-py/tests/test_transform.py`, `umol-py/tests/test_molecule.py`,
  `umol-py/tests/test_molecule_view.py`) — **additive (green)** `[dep: S3a]`
  - Add Rust unit tests and pytest cases covering selection objects, signatures in `test_import.py`,
    selective `Molecule` folding/unfolding and `_into` variants, view invalidation, and all new
    Python error mappings.

### Stage S4 — Normative documentation and verification gate

- **S4a** *(done)* (`docs/development/operations.md`, `docs/development/nomenclature.md`,
  `docs/development/python-api.md`, `discussion/263-selective-hydrogen-transforms-2026-12-03.md`,
  `discussion/000-status.md`) — **verification (green)** `[dep: S2b, S3b]`
  - Update `docs/development/operations.md` and `docs/development/nomenclature.md` for selective
    hydrogen transformations, `*Selection` types, and the boundary that selection does not belong
    in `*Config`.
  - Run full verification gate (`cargo +nightly fmt --all -- --check`, `cargo test --workspace`,
    `cargo test -p umol-graph --features proptest --test property`,
    `cargo clippy --workspace --all-targets -- -D warnings`, Python wheel build and `pytest -q
    umol-py/tests`), then close out doc 263 and `discussion/000-status.md`.

### Critical path and deferrable follow-ups

- **Critical path:** `S0a → S0b → S1a / S1b → S2a → S3a → S3b → S4a` (`S2b` runs in parallel with
  `S3a`/`S3b`).
- **Deferrable follow-ups (out of scope):** unified [258](258-graph-logic-constraint-basis-2026-11-29.md)
  declarative query selectors (ring-junction stereo, aldehydes, element classes) and partner-side
  selection on `FoldHydrogensSelection`.
