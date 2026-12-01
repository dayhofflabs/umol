# 250 — Stereo frame dependencies in reaction application

Status: Completed
Date: 2026-11-16
Relates: [134](134-reaction-application-overlays-2026-06-26.md),
[238](238-non-cascading-removal-2026-10-16.md),
[257](257-tier2-invariants-relocation-2026-11-28.md),
[data type contracts](../docs/development/data-types.md),
[integrity guide](../docs/development/integrity.md),
[operations guide](../docs/development/operations.md)

## Purpose

Reaction application rejects matches where a rule removes an atom or bond that a retained host
stereo atom or stereo bond depends on, but currently allows a rule to modify an atom's hydrogen or
lone-pair count into contradiction with a retained stereo frame's virtual ligands. This document
records the observed failures, the two-stage DPO design bringing virtual-ligand count dependencies
under DPO in `umol-graph-ir`, and the staged implementation plan.

The cases arise in reaction templates for enzyme classes: a center that may or may not carry a
stereo entity is described by two rules, one naming the entity and one without it. The second rule
must be inapplicable wherever the host carries the entity.

## Observed behavior

The cases were run on release 0.11.0. Hosts given as SMILES were read with
default resolution.

### Hydrogen count at a stereo-atom site

Host: (S)-butan-2-ol, `C[C@H](O)CC`. Atom 1 bears

    {:site 1 :ligands [0 [:h 1] 2 3] :attrs :ccw}

Rule:

    {:lhs {:atoms ["C#h1" "O#h1"] :bonds [[0 1 "1"]]}
     :deltas [{:atom {:modify [0 "#h0"]}}
              {:atom {:modify [1 "#h0"]}}
              {:bond {:modify [0 "2"]}}]}

Result: one product. Atom 1 has no hydrogen and a double bond to oxygen. The
stereo atom is unchanged and still lists `[:h 1]`. The product is not
canonical_eq to butanone, and SMILES export reports
`invalid stereo frame at atom 1`.

### Hydrogen counts and bond order at a stereo-bond site

Host: (E)-but-2-ene, `C/C=C/C`. Bond 1 bears

    {:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs :e}

Rule:

    {:lhs {:atoms ["C#h1" "C#h1"] :bonds [[0 1 "2"]]}
     :deltas [{:atom {:modify [0 "#h2"]}}
              {:atom {:modify [1 "#h2"]}}
              {:bond {:modify [0 "1"]}}]}

Result: two products, one per match. Each keeps the stereo bond on bond 1,
which now has order 1 and joins atoms with two hydrogens each. Neither product
is canonical_eq to butane.

### Removed ligand bond

Host: (S)-2-bromobutane, `C[C@H](Br)CC`, combined with hydroxide. Rule:

    {:lhs {:atoms ["C" "Br" "O#c-#h1"] :bonds [[0 1 "1"]]}
     :deltas [{:bond {:remove 0}}
              {:bond {:add [0 2 "1#c0#u0#s"]}}
              {:atom {:modify [1 "#c-#n4"]}}
              {:atom {:modify [2 "#c0#n2"]}}]}

Result: no product. The same rule gives butan-2-ol from 2-bromobutane without a
stereo atom.

### Rule that names the stereo atom

Rule:

    {:lhs {:atoms ["C#h1" "O#h1" "C" "C"]
           :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
           :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th*"}]}
     :deltas [{:stereo-atom {:remove 0}}
              {:atom {:modify [0 "#h0"]}}
              {:atom {:modify [1 "#h0"]}}
              {:bond {:modify [0 "2"]}}]}

Result: butanone from either enantiomer of butan-2-ol. The rule does not match
butan-2-ol without a stereo atom.

Lone-pair ligands and generic virtual ligands were not run.

## Current contract

Reaction::apply_at checks the DPO gluing condition against the host before it
lowers the deltas to edits. The check collects the host atoms, bonds, and
overlay entities that the rule removes. It returns Ok(None) when

- a removed atom is the site or a ligand anchor of a stereo atom or stereo bond
  that the rule does not remove;
- a removed bond is the site of a stereo bond that the rule does not remove;
- a removed bond joins the site of a retained stereo atom to one of its atom
  ligands;
- a removed bond takes an atom ligand out of an endpoint block of a retained
  stereo bond.

Atom and bond field changes do not enter the check.

[238](238-non-cascading-removal-2026-10-16.md) records this boundary as
specified behavior: virtual ligands introduce no bond dependency, and
bond-order changes and bond additions remain permitted. The integrity guide
states it as well: changing bond order or adding bonds is not a dangling
violation, and chemical acceptability remains Tier 3 validation.

Molecule integrity requires each stereo ligand to be borne by or adjacent to
its site. A virtual ligand is borne by its site whatever hydrogen and lone-pair
counts that atom has. Both observed products therefore pass the integrity check
that application runs before it returns.

The rule-intrinsic DPO check covers bonds, dative bonds, aromatic systems,
multicenter bonds, and noncovalent bonds incident to an atom the rule deletes.
It has no stereo case.

## Settled design

Every input required for the virtual-ligand check (`StereoLigand`, `StereoLigandKind`, `NumForm`,
bearing-atom counts, and rule deltas) is owned by `umol-graph-ir`; only model-dependent perception,
frame completeness, and conformance belong in `umol-graph`. Because a frame can hold at most one
implicit-hydrogen or lone-pair ligand per bearing atom, both dropping a count (`#h1 -> #h0`) and
raising it (`#h1 -> #h2`) break the listed virtual ligand.

### Tier classification and short-term placement

- Virtual-ligand vs. bearing-atom `#h`/`#n` agreement is a **Tier-2 model-independent invariant**,
  not a Tier-1 `Molecule::check_integrity` check. Direct attribute mutation on `Molecule` values
  (`AtomViewMut::attributes_mut`) and open pattern representations preclude enforcing it at Tier-1.
- Moving all Tier-2 `*InvariantsValidator` types to `umol-graph-ir` and consolidating scattered
  model-independent stereo checks into `StereoInvariantsValidator` is tracked separately in
  [257](257-tier2-invariants-relocation-2026-11-28.md) so `StereoInvariantsValidator` is not designed
  piecemeal around one rule.
- For this work unit, `umol-graph-ir` introduces a `pub(crate)` per-bearing-atom check function with
  a `TODO` comment to replace it with `StereoInvariantsValidator` once Tier-2 invariants relocate.

### Virtual-ligand count predicate (presence-only compatibility)

For a stereo frame and one bearing atom `a` (the site of a `StereoAtom`, or an endpoint of a
`StereoBond`), Tier-1 integrity guarantees at most one each of `[:h a]` (`ImplicitHydrogen`),
`[:n a]` (`LonePair`), and `[:v a]` (`Virtual`). Each required count is tested directly with
`Lattice::is_compatible(&NumForm::Lit(1))`:

- `true` when `Lit(1)` is compatible with the form (`Lit(1)`, `Undetermined`, `LitSet` containing
  `1`, `RangeFrom(lo <= 1)`, `RangeTo(hi > 1)`, or constant-folding expressions reducing to those).
- `false` when the form excludes `1` or fails normalization (`Lit(k != 1)`, empty `LitSet`,
  `LitSet` excluding `1`, `RangeFrom(lo > 1)`, `RangeTo(hi <= 1)`, or forms whose `meet` with
  `Lit(1)` is `None`).

Listed virtual ligands on `a` combine as follows (absent virtual ligands impose no `== 0` check,
matching DPO where unframed additions are not dangling violations and preserving non-tetrahedral
centers with non-ligand lone pairs such as square-planar `#n2`):

- `[:h a]` listed: `implicit_hydrogens.is_compatible(&Lit(1))`.
- `[:n a]` listed: `lone_pairs.is_compatible(&Lit(1))`.
- `[:v a]` listed: must be assignable to a virtual slot (`ImplicitHydrogen` or `LonePair`) not
  already listed on `a`:
  - `[:h a]`, `[:n a]`, and `[:v a]` all listed: `false`.
  - `[:v a]` with `[:h a]` (or `[:v a]` with `[:n a]`):
    `implicit_hydrogens.is_compatible(&Lit(1)) && lone_pairs.is_compatible(&Lit(1))`.
  - `[:v a]` alone:
    `implicit_hydrogens.is_compatible(&Lit(1)) || lone_pairs.is_compatible(&Lit(1))`.

### Applicability and two-stage DPO parity

In Double Pushout (`L ← K → R` applied to host `G` via `m: L → G`), there are two distinct DPO
checks, and virtual-ligand `#h`/`#n` dependencies belong in both alongside the structural
dependencies:

1. **Stage 1 — Rule-intrinsic DPO validity (`check_reaction_dpo` → `Err`):**
   A rule whose own `lhs` contains an entity that `deltas` retains while breaking a required
   dependency cannot form a valid DPO rule for any host:
   - `AtomDelta::Remove` leaving an LHS bond, DAMN overlay, `StereoAtom`, or `StereoBond` undeleted.
   - `BondDelta::Remove` leaving an LHS `AromaticSystem` (internal bond), `StereoBond` (site bond),
     or `StereoAtom`/`StereoBond` (actual-atom ligand bond) undeleted.
   - `AtomDelta::ModifyField` (`implicit_hydrogens` or `lone_pairs`) actually changing a surviving
     LHS atom (`!lhs_val.normalized_eq(new)`) such that post-delta `(post_h, post_n)` fails
     `check_stereo_virtual_ligands` on a retained LHS `StereoAtom` or `StereoBond`.

   `check_reaction_dpo` runs in both `Reaction::prepare_deltas` (`Err(ApplyPreconditionError::ReactionDpo)`)
   and `Reaction::tracked_apply_at` (`Err(ApplyError::ReactionDpo)`), making Stage 1 uniform across
   all application entry points (`apply*`, `apply_at*`, `tracked_apply*`, `PreparedReaction::new`,
   and `React::*`).

2. **Stage 2 — Match-time DPO gluing (`Reaction::apply_deltas_at` → `Ok(None)`):**
   Given a valid rule and match `m: L → G`, for each surviving host atom whose `implicit_hydrogens`
   or `lone_pairs` actually changes (`!current.normalized_eq(new)`, matching `Edits::update_atom`),
   evaluate `check_stereo_virtual_ligands` against post-edit `(post_h, post_n)` for every retained
   host `StereoAtom` (at site) and `StereoBond` (at endpoint).
   - `false` → `Ok(None)` (match inapplicable; iterators skip it).
   - `true` → applicable. Using compatibility admits open pattern forms compatible with `1` (`#h*`,
     `#h{0,1}`, `#h>=1`) and preserves `Reaction::compose` completeness
     (`compose(A, B).apply(H) == B.apply(A.apply(H))`) when `A⁻¹` widens `#h1 -> #h*` on a glued
     host carrying `[:h]`.
   - Unmodified atoms, no-op field deltas (`current.normalized_eq(new)`), and newly `Add`ed stereo
     entities are not checked here.
   - Only explicit `StereoAtomDelta::Remove` / `StereoBondDelta::Remove` clears a stereo entity's
     frame dependency — not a kind-changing `ModifyField`, because kind-changing replacement reuses
     `rule.ligand_ids()` verbatim.

### Error surface and documentation

- `DpoContradiction` is simplified to two `Entity`-based variants mirroring
  `TransactionError::DanglingReference`:
  - `Dangling { removed: Entity, dependent: Entity }`
  - `VirtualLigand { atom: AtomId, dependent: Entity }`
- `ApplyError` gains `ReactionDpo(DpoContradiction)`.
- In `umol-py`, `ApplyError::ReactionDpo` maps to `InvalidStructureError` (matching
  `ApplyPreconditionError::ReactionDpo`); all Python reaction application surfaces already delegate
  to `umol-graph-ir`.
- [data type contracts](../docs/development/data-types.md),
  [integrity guide](../docs/development/integrity.md), and the reaction application rustdoc are
  updated to state the Stage 1 (rule-intrinsic DPO → `Err`) vs. Stage 2 (host-match gluing →
  `Ok(None)`) distinction and virtual-ligand dependencies explicitly.

### Rejected alternatives

- **Tier-1 integrity check:** Rejected because `AtomViewMut::attributes_mut` allows direct
  attribute mutation on `Molecule` values and open patterns require non-literal `#h`/`#n`.
- **Absence check (`required == 0 => count == 0`):** Rejected for DPO because unframed additions
  are not dangling violations (parallel to explicit bond addition) and would reject non-tetrahedral
  centers carrying non-ligand lone pairs.
- **Rejecting `Underdetermined` in `apply_deltas_at`:** Rejected because `compose_overlap` applies
  `A⁻¹` (e.g. `#h1 -> #h*`) to glued hosts carrying `[:h]`, which would break `Reaction::compose`
  completeness.
- **Building full `StereoInvariantsValidator` inside Doc 250:** Deferred to
  [257](257-tier2-invariants-relocation-2026-11-28.md) so all scattered model-independent stereo
  checks and Tier-2 validator relocation are designed together.

## Implementation plan

### Stage S0 — Virtual-ligand count check kernel

- **S0a** (`umol-graph-ir/src/ir/stereo.rs`) — **additive (green)** `[dep: none]` — **Done**
  - Add `pub(crate) fn check_stereo_virtual_ligands(ligands: &[StereoLigand], atom: AtomId, implicit_hydrogens: &NumForm, lone_pairs: &NumForm) -> bool`
    with a `TODO` comment to replace it with `StereoInvariantsValidator` once Tier-2 invariants move
    to `umol-graph-ir`.
  - Check presence-only compatibility against `NumForm::Lit(1)` via `Lattice::is_compatible` across
    all virtual-ligand combinations (`[:h]`, `[:n]`, `[:v]`, pairs, all three).
  - Unit tests covering `NumForm` compatibility cases and virtual-ligand combinations.

### Stage S1 — Stage 1 rule-intrinsic DPO parity and error surface

- **S1a** (`umol-graph-ir/src/ir/reaction/dpo.rs`, `umol-graph-ir/src/ir/error.rs`) — **breaking (red→green)** `[dep: S0a]` — **Done**
  - Replace `DpoContradiction`'s per-kind variants with `Dangling { removed: Entity, dependent: Entity }`
    and `VirtualLigand { atom: AtomId, dependent: Entity }`.
  - Extend `check_reaction_dpo` to check:
    - LHS atom removals against bonds, DAMN overlays, `StereoAtom`, and `StereoBond`;
    - LHS bond removals against `AromaticSystem` internal bonds, `StereoAtom` actual-atom ligand
      bonds, and `StereoBond` site and endpoint-block actual-atom ligand bonds;
    - LHS `#h`/`#n` field modifications (`!lhs_val.normalized_eq(new)`) against retained LHS
      `StereoAtom`/`StereoBond` virtual ligands via `check_stereo_virtual_ligands` (only explicit
      `Remove` clears a stereo entity's dependency, not kind-changing `ModifyField`).
  - Add `ApplyError::ReactionDpo(DpoContradiction)` in `umol-graph-ir/src/ir/error.rs`.
- **S1b** (`umol-graph-ir/src/ir/reaction.rs`, `umol-py/src/reaction.rs`, `umol-py/src/error.rs`) — **caller migration (red→green)** `[dep: S1a]` — **Done**
  - Migrate existing `DpoContradiction` match sites and unit tests in `dpo.rs` and `reaction.rs`.
  - Call `check_reaction_dpo(&self.lhs, &deltas).map_err(ApplyError::ReactionDpo)?` in
    `Reaction::tracked_apply_at` right after `bond_endpoints_are_disjoint`.
  - Update `test_reaction_apply_at_stereo_bond_incidence` (`include_stereo == true && !applicable`)
    and `test_reaction_apply_at_stereo_bond_ligands` (`actual_ligand`) to assert Stage 1
    `Err(...::ReactionDpo(_))` on malformed rules while keeping `include_stereo == false` as Stage 2
    `Ok(None)`.
  - Map `GraphIrApplyError::ReactionDpo` to `InvalidStructureError` in `umol-py/src/reaction.rs`
    iterator wrappers.
  - Add unit tests in `dpo.rs` and `reaction.rs` covering all Stage 1 `Dangling` and `VirtualLigand`
    cases, open compatible forms passing Stage 1, kind-changing `ModifyField` preserving frame
    dependency, and parity across `apply`, `PreparedReaction::new`, `apply_at`, and
    `tracked_apply_at`.

### Stage S2 — Stage 2 match-time virtual-ligand check and property / Python coverage

- **S2a** (`umol-graph-ir/src/ir/reaction.rs`, `umol-graph-ir/src/ir/compose.rs`) — **additive (green)** `[dep: S0a, S1b]` — **Done**
  - In `Reaction::apply_deltas_at`, track surviving host atoms whose `implicit_hydrogens` or
    `lone_pairs` actually change (`!current.normalized_eq(new)`), and distinguish explicitly
    `Remove`d host stereo entities from kind-changing `ModifyField` replacements.
  - Before lowering edits, evaluate `check_stereo_virtual_ligands` against post-edit
    `(post_h, post_n)` for each retained host `StereoAtom` (site) and `StereoBond` (endpoint) on
    affected bearing atoms; return `Ok(None)` when incompatible (`false`).
  - Unit tests covering chiral alcohol oxidation (`#h1 -> #h0`), `(E)-but-2-ene` reduction
    (`#h1 -> #h2`), explicit stereo removal + `#h` change, same-kind and kind-changing
    `ModifyField`, lone-pair (`#n`) modifications, generic `Virtual` (`[:v]`), non-concrete
    `NumForm` (`#h*`, `#h{0,1}`, `#h{0,2}`, `#h>=2`), no-op `#h` deltas, unrelated broken host
    stereo, and `Reaction::compose` completeness on `#h* -> #h1` composed with a stereo rule.
- **S2b** (`umol-graph-ir/src/ir/compose.rs`, `umol-graph-ir/tests/property/reaction/application.rs`, `umol-graph-ir/tests/property/reaction/composition.rs`, `umol-py/tests/test_reaction.py`) — **additive (green)** `[dep: S2a]` — **Done**
  - In `compose_all`/`compose_overlap`, run `Reaction::prepare_deltas` on `a` and verify forward
    `A` virtual-ligand compatibility on `lhs` via `check_virtual_ligand_dependencies` so
    directional `#h`/`#n` modifications cannot produce Stage-1-invalid or unsound composites.
  - Add property tests verifying Stage 2 virtual-ligand applicability parity across all application
    entry points under arbitrary frame permutations, and `Reaction::compose` soundness/completeness
    with virtual-ligand `#h`/`#n` modifications.
  - Add Python tests in `umol-py/tests/test_reaction.py` for Doc 250's chiral alcohol and
    `(E)-but-2-ene` cases, explicit stereo removal, and Stage 1 `InvalidStructureError` on malformed
    rules.

### Stage S3 — Normative documentation and rustdoc

- **S3a** (`docs/development/data-types.md`, `docs/development/integrity.md`, `umol-graph-ir/src/ir/reaction.rs`, `umol-graph-ir/src/ir/reaction/dpo.rs`, `umol-graph-ir/src/ir/error.rs`) — **additive (green)** `[dep: S2a]` — **Done**
  - Clarify `data-types.md` (Validation and Supplied-match reaction application sections) and
    `integrity.md` to separate Stage 1 rule-intrinsic DPO validity (`Err`) from Stage 2 host-match
    gluing (`Ok(None)`) and document virtual-ligand `#h`/`#n` dependencies.
  - Update rustdoc on `Reaction::{apply*, apply_at*, tracked_apply_at}`, `PreparedReaction::new`,
    `ApplyError`, `ApplyPreconditionError`, and `DpoContradiction`.

### Critical path and verification gate

- **Critical path:** `S0a → S1a → S1b → S2a → S2b` (`S3a` can follow `S2a` independently).
- **Deferrable stages:** None in Doc 250; retiring `S0a`'s `pub(crate)` helper into
  `StereoInvariantsValidator` is tracked in [257](257-tier2-invariants-relocation-2026-11-28.md).
- **Gate:** `cargo +nightly fmt --all`, `cargo test --workspace`,
  `cargo test -p umol-graph-ir --features proptest --test property`,
  `cargo clippy --workspace --all-targets -- -D warnings`, and in `umol-py/.venv` (Python 3.13)
  `maturin develop` + `pytest -q umol-py/tests`.
