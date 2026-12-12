# 268 — Explicit stereo model and perception

Status: Completed
Date: 2026-12-10
Relates: [242](242-stereo-transformers-2026-10-29.md),
[267](267-aromaticity-kekule-model-2026-12-10.md),
[data-type guide](../docs/development/data-types.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md),
[Python API guide](../docs/development/python-api.md)

## 1. Motivation and scope

`StereoModel` (`umol-graph/src/ops/model.rs`) currently exposes only `kind_models` (`scope:
ElementScope`) and two double-bond ring-size thresholds (`stereo_bond_min_ring_size`,
`stereo_bond_e_min_ring_size`). Unasserted tetrahedral site discovery in
`StereoPerceiver::recognize` (`umol-graph/src/ops/stereo/recognize.rs:440-682`) bypasses
`StereoModel` and embeds hardcoded RDKit/CDK rules directly in Rust:

1. **Hardcoded element/charge/valence/lone-pair table (`tetrahedral_eligible`, lines 494–562):**
   hardcodes rules for 10 elements (`B, C, Si, Ge, Sn, P, As, S, Se, N`), omits `Pb, Sb, Bi, Te`,
   special-cases `hydrogens == 0` on `S/Se`, restricts incident bond orders to `1..=2` (rejecting
   valid tetrahedral centers such as `N#SF(Cl)Br`), and falls back to an ad-hoc catch-all arm.
2. **Hardcoded pyramidal-`N` ring and conjugation heuristics (lines 514–555, 605–682):**
   special-cases 3-membered rings (`triangle`) and bridged bridgeheads (`rings.are_bridged`,
   internally calling `RingModel::default()`), gated by an 80-line periodic-table/octet
   `nitrogen_conjugated` / `conjugation_eligible` function.
3. **No model control over lone-pair stereo ligands:** `StereoKindModel` cannot distinguish
   bonded-only tetrahedral centers (`[N+]R4`, `N(=O)R3`, `lp == 0`) from lone-pair pyramidal
   centers (amines and peptide amides, `lp == 1`), or control lone-pair `CisTrans` endpoints
   (imines, oximes, azo compounds).
4. **Leftover naming inconsistencies:** `StereoKindModel::scope` diverges from `element_scope`
   ([267](267-aromaticity-kekule-model-2026-12-10.md)); `StereoPerceptionError` uses the operation
   noun instead of the verb stem `StereoPerceiveError` required by the
   [nomenclature guide](../docs/development/nomenclature.md); and `StereoAdder` / `StereoRemover`
   name their `StereoPerceiver` field `perception`.

### Scope boundaries

- **In scope:** adding `AtomView::steric_number` in `umol-graph-ir`; updating `StereoKindModel`
  (`element_scope` and `lone_pair_scope`) and `StereoModel::default()` in `umol-graph`; replacing
  `tetrahedral_eligible`, `nitrogen_conjugated`, and `conjugation_eligible` with steric-number and
  `StereoKindModel` scope checks for unasserted `Tetrahedral` and `CisTrans` recognition; renaming
  `StereoPerceptionError -> StereoPerceiveError` and `perception -> perceiver` on stereo
  transformers; updating `umol-py`, normative docs, and unit/property tests.
- **Out of scope:** changing `StereoPerceiver::derive`, `derive_stereo_atom`, `derive_stereo_bond`,
  `classify`, `StereoResolver`, or `StereoConformanceValidator` beyond `scope -> element_scope`;
  implementing higher geometries (`SquarePlanar`, `TrigonalBipyramidal`, `Octahedral`, `Axial`);
  adding `steric_number` to `AtomForm`, `AtomConstraintForm`, or `umol-py`.

## 2. Settled design

### 2.1 `AtomView::steric_number` (`umol-graph-ir`)

Add one derived reading to `AtomView` in `umol-graph-ir/src/ir/view/atom.rs` (alongside
`total_degree` and `covalence`):

```rust
/// VSEPR electron-domain count (steric number, `m + n` in AX_mE_n):
/// `total_degree + lone_pairs + dative_degree`.
/// Unpaired electrons are excluded (treated as half-domains in VSEPR) and checked separately.
/// Collapses to `Undetermined` if a normalized term is non-`Lit`; contradiction is `None`.
pub fn steric_number(&self) -> Option<NumForm>
```

where `total_degree = degree + implicit_hydrogens + multicenter_degree` and `dative_degree` is the
count of incident dative bonds (`self.dative_bonds().len()`).
Literature basis: Sidgwick & Powell (*Proc. R. Soc. Lond. A* **176**, 153–180, 1940), Gillespie &
Nyholm (*Q. Rev. Chem. Soc.* **11**, 339–380, 1957), Gillespie (*Molecular Geometry*, 1972), and
Gillespie & Hargittai (*The VSEPR Model of Molecular Geometry*, 1991).

Two concrete consumers justify this core-crate addition:

1. **`StereoPerceiver::recognize`:** checks `unpaired_electrons == 0` and `steric_number == 4` for
   `Tetrahedral` (or `steric_number == 3` for `CisTrans` endpoints), preventing hypervalent dative
   adducts (such as 5-coordinate `SiF4·NH3`: 4 localized bonds + 1 dative bond →
   `steric_number == 5`) from being misclassified as tetrahedral.
2. **`AromaticityPerceiver::derive_from_kekule` ([267](267-aromaticity-kekule-model-2026-12-10.md)):**
   enforces the 3-in-plane-domain (`sp²`) orbital-planarity invariant across all Kekulé cases —
   ring double bonds (`steric_number + unpaired == 3`), exocyclic double bonds (`unpaired == 0 &&
   steric_number == 3`), lone-pair donors (`lone_pairs >= 1 && steric_number + unpaired == 4`), and
   vacant-orbital `#a0` centers (`unpaired == 0 && steric_number == 3`).

`steric_number` is **not** added to `AtomForm` (topology-dependent) or `AtomConstraintForm` (no
assertion or pattern-matching consumer), and remains Rust-only (no concrete Python use case per
[Python API guide](../docs/development/python-api.md)).

### 2.2 `StereoKindModel` and `StereoModel::default()`

`StereoKindModel` renames `scope` to `element_scope` (matching `AromaticityModel::element_scope`
in [267](267-aromaticity-kekule-model-2026-12-10.md)) and adds `lone_pair_scope`:

```rust
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoKindModel {
    pub element_scope: ElementScope,
    pub lone_pair_scope: ElementScope,
}
```

`StereoModel` keeps `kind_models: [Option<StereoKindModel>; StereoKind::COUNT]`,
`stereo_bond_min_ring_size: u32`, and `stereo_bond_e_min_ring_size: u32` unchanged.

`StereoModel::default()`:

| Kind | `element_scope` | `lone_pair_scope` |
| --- | --- | --- |
| `StereoKind::Tetrahedral` | `ElementScope::Any` | `ElementScope::AllowList([P, As, Sb, Bi, S, Se, Te])` |
| `StereoKind::CisTrans` | `ElementScope::Any` | `ElementScope::Any` |
| Other kinds | `None` | — |

Ring thresholds stay `stereo_bond_min_ring_size: 8` and `stereo_bond_e_min_ring_size: 8`.

Scope contracts:

- **`element_scope`** bounds all sites of that kind — both explicit `#T`/`#C` assertions and stored
  entities (`StereoPerceiver::derive`, `StereoResolver`, `StereoConformanceValidator`, and the
  `asserted` path of `StereoPerceiver::recognize`) and unasserted discovery in
  `StereoPerceiver::recognize`. Keeping `ElementScope::Any` as the default preserves wildcard
  `*#T`/`*#C` resolution and avoids arbitrary periodic-table cutoffs; callers who want to restrict
  recognition to specific elements supply an `AllowList`.
- **`lone_pair_scope`** bounds only **unasserted** recognition of sites that use a virtual
  `LonePair` ligand (`lp == 1`) in `StereoPerceiver::recognize` (intersected with `element_scope`).
  - For `Tetrahedral`, excluding `N`, `C`, `O` from `lone_pair_scope` prevents every secondary/tertiary
    amine and peptide amide (`R-C(=O)-NH-R'`) from being auto-labeled as a stereocenter while keeping
    `[N+]R4` / `N(=O)R3` (`lp == 0`) and period-3+ pyramids (`P`, `As`, `Sb`, `Bi`, `S`, `Se`, `Te`,
    `lp == 1`) recognized.
  - For `CisTrans`, defaulting `lone_pair_scope` to `ElementScope::Any` keeps imines (`C=NR`),
    oximes (`C=NOH`), azo compounds (`RN=NR'`), and sulfines (`R1R2C=S=O`) recognized; setting
    `AllowList([])` restricts automatic `CisTrans` recognition to bonds with no lone-pair endpoints.
  - Explicit `#T`/`#C` assertions and stored stereo entities do **not** consult `lone_pair_scope`,
    so explicitly marked aziridines, bridged bridgehead `N` (e.g. Tröger's base), or carbanions
    remain fully realizable and valid under `StereoModel::default()`.

### 2.3 Unasserted recognition rules (`StereoPerceiver::recognize`)

Delete `tetrahedral_eligible`'s `match element` table, `nitrogen_conjugated`,
`conjugation_eligible`, and `atom_rings` (eliminating the hidden `RingModel::default()` call from
tetrahedral recognition). Unasserted site discovery uses pure steric-number geometry plus
`StereoKindModel`:

- **Unasserted `Tetrahedral` atom `a`:**
  1. `!view.is_in_aromatic_system()`.
  2. Literal frame fields required: `element`, `implicit_hydrogens`, `lone_pairs`, and
     `unpaired_electrons.count` (missing literal yields
     `StereoPerceiveError::UnderdeterminedAtomField`). `charge` and incident bond orders are no
     longer inspected or required to be literal for `Tetrahedral`.
  3. `element` is in `kind_model.element_scope`.
  4. `unpaired_electrons == 0`, `implicit_hydrogens <= 1`, `lone_pairs <= 1`, and
     `view.steric_number() == Some(NumForm::Lit(4))`.
  5. If `lone_pairs == 1`: `element` is in `kind_model.lone_pair_scope`.
  6. `derive_stereo_atom` builds the 4-ligand frame (`neighbors` + virtual H / lone pair).
- **Unasserted `CisTrans` bond `b = (u, v)`:**
  1. Literal bond order `order == 2` (missing literal yields
     `StereoPerceiveError::UnderdeterminedBondOrder`).
  2. `stereo_bond_ring_eligible` (`stereo_bond_min_ring_size`).
  3. Both endpoints `u, v`: literal `element`, `implicit_hydrogens`, `lone_pairs`, and
     `unpaired_electrons.count`; `element` in `kind_model.element_scope`;
     `unpaired_electrons == 0`, `implicit_hydrogens <= 1`, `lone_pairs <= 1`,
     `view.steric_number() == Some(NumForm::Lit(3))`; if `lone_pairs == 1`, `element` is in
     `kind_model.lone_pair_scope`.
  4. `derive_stereo_bond` builds the disjoint 2+2 ligand frame.
- **Asserted `#T`/`#C` sites in `recognize`:** continue to bypass `lone_pair_scope` and steric-number
  screening, checking `element_scope`, `stereo_bond_ring_eligible`, and `derive_stereo_atom` /
  `derive_stereo_bond` as before.

### 2.4 Naming cleanup

- Rename `StereoPerceptionError` → `StereoPerceiveError` (verb stem per
  [nomenclature guide](../docs/development/nomenclature.md), replacing the operation noun
  `Perception`; wrapper variants `AddStereoError::Perception`, `RemoveStereoError::Perception`, and
  `EnumerateStereoError::Perception` keep their variant name).
- Rename `StereoResolver::perception` (`ops/resolve/stereo.rs`), `StereoAdder::perception`, and
  `StereoRemover::perception` (`ops/transform/stereo.rs`) to `perceiver`, and update `perception`
  test locals in `ops/stereo/recognize/tests.rs` and `tests/property/{stereo.rs,transform/stereo.rs}`
  to `perceiver` (matching [267](267-aromaticity-kekule-model-2026-12-10.md)).
- Rename `StereoKindModel::scope` → `element_scope`.

### 2.5 Reference cases

Expected `StereoPerceiver::recognize` outcomes under `StereoModel::default()`:

| Molecule | Site | Unasserted `recognize` | Asserted `#T` / `#C` |
| --- | --- | --- | --- |
| `C(F)(Cl)(Br)I`, `CH(F)(Cl)Br`, `Si/Ge/Sn/Pb` | atom | `Tetrahedral` | `Tetrahedral` |
| `[B-](F)(Cl)(Br)I`, `[N+](F)(Cl)(Br)I`, `N(=O)(R1)(R2)R3` | atom | `Tetrahedral` | `Tetrahedral` |
| `P(F)(Cl)Br`, `AsH(F)Cl`, `P(=O)(F)(Cl)Br`, `[P+](F)(Cl)(Br)I` | atom | `Tetrahedral` | `Tetrahedral` |
| `S(=O)(Me)Et`, `[S+](Me)(Et)Pr`, `[S+H](Me)Et`, `S(=O)(=NH)(R1)R2`, `[Se+](F)(Cl)Br` | atom | `Tetrahedral` | `Tetrahedral` |
| `N#SF(Cl)Br` (triple bond, `steric_number == 4`) | atom | `Tetrahedral` | `Tetrahedral` |
| `SiF4·NH3` (4 localized + 1 dative, `steric_number == 5`) | atom | none | `Tetrahedral` (if `#T` asserted on 4-neighbor frame) |
| `SF4` (`steric_number == 5`), `XeF4` (`steric_number == 6`), `C(=O)(F)Cl` (`3`) | atom | none | none (`derive_stereo_atom` rejects) |
| `N(F)(Cl)Br`, `R1-NH-R2`, peptide `O=C(Me)NHMe` (`N`, `lp == 1`) | atom | none | `Tetrahedral` |
| Aziridine `FN1CC1`, Tröger's base bridgehead `N` (`N`, `lp == 1`) | atom | none | `Tetrahedral` |
| `F(Cl)C=C(Br)I`, oxime `F(H)C=N(OH)`, imine `F(H)C=N(Me)`, azo `RN=NR'`, sulfine `R1R2C=S=O` | bond | `CisTrans` | `CisTrans` |
| Ketone `R1R2C=O` (`lp == 2`), allene `R1R2C=C=CR3R4` (`steric_number == 2`), ketene `R1R2C=C=O` (`2`) | bond | none | none |
| Cyclohexene (`ring 6 < 8`) vs. cyclooctene (`ring 8 >= 8`) | bond | none / `CisTrans` | none / `CisTrans` |

### 2.6 Rejected alternatives

- **Element-by-element `AtomForm` / charge-valence table per `StereoKind`:** duplicates VSEPR
  steric-number geometry across every element and invites an open-ended list of special cases.
- **Keeping aziridine (`#R(3)`), bridged-bridgehead (`rings.are_bridged`), or RDKit conjugation
  (`nitrogen_conjugated`) heuristics in automatic recognition:** aziridine inversion is a
  substituent- and temperature-dependent kinetic borderline; automatic bridgehead-cage analysis is
  over-specialized for unasserted site discovery when explicit `#T` already represents both cleanly.
- **Adding `steric_number` to `AtomForm` or `AtomConstraintForm`:** `steric_number` depends on
  graph topology and has no assertion or pattern-matching consumer.
- **Restricting `StereoModel::default().element_scope` to a p-block `AllowList`:** breaks wildcard
  `*#T`/`*#C` resolution under the default model and introduces an arbitrary element cutoff; callers
  needing an element restriction pass `ElementScope::AllowList` directly.

## 3. Cross-crate, Python, documentation, and test consequences

### `umol-graph-ir`

- Add `AtomView::steric_number(&self) -> Option<NumForm>` in `umol-graph-ir/src/ir/view/atom.rs`
  with unit tests covering localized bonds, implicit hydrogens, lone pairs, multicenter bonds,
  dative bonds, and undetermined/contradictory inputs.

### `umol-graph`

- Breaking public API updates:
  - `StereoKindModel`: rename `pub scope` to `pub element_scope`; add `pub lone_pair_scope:
    ElementScope`.
  - `StereoModel::default()`: set `Tetrahedral` `lone_pair_scope` to
    `AllowList([P, As, Sb, Bi, S, Se, Te])` and `CisTrans` `lone_pair_scope` to `ElementScope::Any`,
    keeping `element_scope: ElementScope::Any` on both.
  - Rename `StereoPerceptionError` → `StereoPerceiveError`.
- Internal updates: simplify `StereoPerceiver::recognize` using `AtomView::steric_number`,
  `element_scope`, and `lone_pair_scope`; delete `nitrogen_conjugated`, `conjugation_eligible`, and
  `atom_rings`; rename `StereoAdder::perception` / `StereoRemover::perception` → `perceiver`.

### `umol-py`

Following the [Python API guide](../docs/development/python-api.md):

- `StereoKindModel` (`umol-py/src/model/stereo.rs`): rename `scope` to `element_scope`, add
  `lone_pair_scope: ElementScope`, update constructor `StereoKindModel(*, element_scope,
  lone_pair_scope)`, getters, `__repr__`, and `StereoModel.default()` tests.
- Rename internal `stereo_perception_error` → `stereo_perceive_error` in `umol-py/src/error.rs`
  (Python exception mapping unchanged).
- Keep `AtomView::steric_number` Rust-only.
- Update `umol-py/tests/`.

### Documentation and tests

- Update [operations guide](../docs/development/operations.md) and
  [Python API guide](../docs/development/python-api.md) for `StereoKindModel::{element_scope,
  lone_pair_scope}`, steric-number recognition, and `StereoPerceiveError`.
- Update `umol-graph/src/ops/stereo/recognize/tests.rs` and `ops/transform/stereo/tests/`:
  - Remove RDKit-ported automatic-discovery expectations for aziridine, bridgehead `N`, and
    conjugated/vinyl/phosphoryl `N`, replacing them with explicit `#T` realization tests for
    aziridine and bridgehead `N` plus unasserted rejection tests for amines, amides, aziridine, and
    bridgehead `N`.
  - Add cases for `N#SF(Cl)Br`, `[S+H](Me)Et`, dative 5-coordinate `SiF4·NH3`, `unpaired_electrons`
    underdetermination, `Tetrahedral` succeeding with undetermined `charge` / bond orders, and
    `CisTrans` `lone_pair_scope` (`AllowList([])` excluding imines/oximes while keeping alkenes).
- Migrate `umol-graph/tests/property/` stereo suites to the updated `StereoKindModel` and
  `StereoPerceiveError` names.

## 4. Staged implementation plan

Foundation-first, one breaking API stage paired with full Rust and Python caller migration. Every
stage ends with a green workspace build and test suite (`cargo +nightly fmt --all`,
`cargo test --workspace`, `cargo test -p umol-graph --features proptest --test property`,
`cargo test -p umol-graph --features conformance --test resolution`,
`cargo clippy --workspace --all-targets -- -D warnings`, and `maturin build` / `pytest -q umol-py/tests`
under `umol-py/.venv` Python 3.13).

### S0 — Foundation primitive

- **S0a** *(done in [267](267-aromaticity-kekule-model-2026-12-10.md))* — `AtomView::dative_degree` and `AtomView::steric_number` (`umol-graph-ir/src/ir/view/atom.rs`) — **additive (green)** `[dep: none]`
  - Already implemented and tested in 267 (`total_degree + lone_pairs + dative_degree`).

### S1 — `StereoKindModel` scopes, `StereoPerceiveError`, steric-number recognition, and caller migration

One breaking public API surface (`StereoKindModel`, `StereoModel::default()`, `StereoPerceiveError`)
paired with full Rust and Python caller migration in the same stage.

- **S1a** *(done)* — `StereoKindModel` scopes and `StereoModel::default()` (`umol-graph/src/ops/model.rs`) — **breaking (red→green in S1)** `[dep: none]`
  - Rename `StereoKindModel::scope` to `pub element_scope: ElementScope` and add
    `pub lone_pair_scope: ElementScope`.
  - Update `StereoModel::default()`: `Tetrahedral` with `element_scope: Any` and
    `lone_pair_scope: AllowList([P, As, Sb, Bi, S, Se, Te])`; `CisTrans` with `element_scope: Any`
    and `lone_pair_scope: Any`.
  - Update unit tests in `umol-graph/src/ops/model.rs`.
- **S1b** *(done)* — Steric-number recognition and `StereoPerceiveError` (`umol-graph/src/ops/stereo.rs`, `umol-graph/src/ops/stereo/recognize.rs`) — **breaking (red→green in S1)** `[dep: S0a, S1a]`
  - Rename `StereoPerceptionError` to `StereoPerceiveError` and re-export from `ops/stereo.rs`.
  - Update `.scope` accesses to `.element_scope` in `ops/stereo.rs` and `ops/stereo/recognize.rs`.
  - Delete `tetrahedral_eligible`'s element/charge/valence `match` table, `nitrogen_conjugated`,
    `conjugation_eligible`, and `atom_rings` in `ops/stereo/recognize.rs`.
  - Implement unasserted `Tetrahedral` screening using `!view.is_in_aromatic_system()`, literal
    `element`/`implicit_hydrogens`/`lone_pairs`/`unpaired_electrons.count`, `element_scope`,
    `unpaired == 0`, `implicit_hydrogens <= 1`, `lone_pairs <= 1`,
    `steric_number == Some(NumForm::Lit(4))`, and `lone_pair_scope` when `lone_pairs == 1` (no
    inspection of `charge` or incident bond orders).
  - Implement unasserted `CisTrans` endpoint screening using literal
    `element`/`implicit_hydrogens`/`lone_pairs`/`unpaired_electrons.count`, `element_scope`,
    `unpaired == 0`, `implicit_hydrogens <= 1`, `lone_pairs <= 1`,
    `steric_number == Some(NumForm::Lit(3))`, and `lone_pair_scope` when `lone_pairs == 1`.
  - Keep asserted `#T`/`#C` paths bypassing `lone_pair_scope` and steric-number screening.
- **S1c** *(done)* — Rust and Python caller migration and `perception -> perceiver` cleanup (`umol-graph`, `umol-py`) — **restores green for S1** `[dep: S1a, S1b]`
  - Migrate `StereoKindModel` literals and `StereoPerceptionError` → `StereoPerceiveError` across
    `umol-graph/src/ops/{resolve/stereo.rs,validate/stereo.rs,transform/stereo.rs,transform/stereo/enumeration.rs,transform/tests.rs,transform/stereo/tests/{adder,remover,enumerator}.rs,transform/stereo/enumeration/tests.rs}`
    and `umol-graph/tests/property/transform/stereo.rs`.
  - Rename `perception: StereoPerceiver` fields and test locals to `perceiver` across
    `ops/resolve/stereo.rs`, `ops/transform/stereo.rs`, `ops/stereo/recognize/tests.rs`, and
    `tests/property/{stereo.rs,transform/stereo.rs}`.
  - Update `umol-py/src/model/stereo.rs` (`StereoKindModel(*, element_scope, lone_pair_scope)`,
    getters, `__repr__`, `from_rust`/`to_rust`, `StereoModel::default()`), `umol-py/src/error.rs`
    (`stereo_perception_error` → `stereo_perceive_error`), and `umol-py/tests/test_model.py`.

### S2 — Reference tests and normative documentation

Non-breaking; the workspace stays green after each subitem.

- **S2a** *(done)* — Stereo recognition reference tests (`umol-graph/src/ops/stereo/recognize/tests.rs`, `umol-graph/src/ops/transform/stereo/tests/adder.rs`, `umol-py/tests/test_molecule_stereo.py`) — **additive (green)** `[dep: S1c]`
  - Replace RDKit-ported automatic-discovery cases for aziridine, bridgehead `N`, and
    conjugated/vinyl/phosphoryl `N` with unasserted rejection tests plus explicit `#T` realization
    tests for aziridine and bridgehead `N`.
  - Add §2.5 cases: `N#SF(Cl)Br`, `[S+H](Me)Et`, `[B-](F)(Cl)(Br)I`, `N(=O)R3`, `S(=O)(=NH)R2`,
    `Pb`/`Sb`/`Bi`/`Te`, dative 5-coordinate `SiF4·NH3`, `SF4`, `XeF4`, `unpaired_electrons`
    underdetermination, `Tetrahedral` succeeding with undetermined `charge` and bond orders, and
    `CisTrans` `lone_pair_scope: AllowList([])` excluding imines/oximes/azo/sulfine while keeping
    alkenes.
  - Add Python `add_stereo` tests in `umol-py/tests/test_molecule_stereo.py` covering
    `lone_pair_scope` (default amine vs. phosphine and custom `lone_pair_scope`).
- **S2b** *(done)* — Normative documentation updates and closeout (`docs/development/{operations,python-api}.md`, `discussion/268-stereo-model-perception-2026-12-10.md`, `discussion/000-status.md`) — **additive (green)** `[dep: S2a]`
  - Update `docs/development/operations.md` for `StereoKindModel::{element_scope, lone_pair_scope}`,
    steric-number unasserted recognition, and `StereoPerceiveError`.
  - Update `docs/development/python-api.md` for `StereoKindModel(*, element_scope, lone_pair_scope)`.
  - Mark all subitems done and close out 268 and `000-status.md`.

### Critical path and verification gate

- **Critical path:** `S0a (done) → S1a → S1b → S1c → S2a → S2b`.
- **Stage gates (S1–S2):** `cargo +nightly fmt --all`, `cargo test --workspace`,
  `cargo test -p umol-graph --features proptest --test property`,
  `cargo test -p umol-graph --features conformance --test resolution`,
  `cargo clippy --workspace --all-targets -- -D warnings`, and (in `umol-py/.venv` Python 3.13)
  `maturin build` + `pytest -q umol-py/tests`.
