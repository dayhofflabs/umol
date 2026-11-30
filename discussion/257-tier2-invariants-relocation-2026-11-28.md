# 257 — Tier-2 invariants relocation and consolidation

Status: Proposed
Date: 2026-11-28
Relates: [118](118-validator-architecture-2026-06-20.md),
[129](129-crate-organization-2026-06-24.md),
[134](134-reaction-application-overlays-2026-06-26.md),
[195](195-molecule-constraint-matching-2026-08-12.md),
[219](219-path-constraints-2026-09-01.md),
[250](250-stereo-frame-dependencies-2026-11-16.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[data type contracts](../docs/development/data-types.md),
[operations guide](../docs/development/operations.md)

## Purpose

Review and relocate model-independent Tier-2 `*InvariantsValidator` types from `umol-graph` to
`umol-graph-ir`, introduce `StereoInvariantsValidator`, and consolidate scattered model-independent
invariant checks into those validators — retiring temporary lower-layer helpers such as the
`pub(crate)` virtual-ligand count check introduced by
[250](250-stereo-frame-dependencies-2026-11-16.md).

## Motivation and verified dependency facts

The current rule in [data type contracts](../docs/development/data-types.md) places all
`*Validator` types in `umol-graph` and forbids defining them in `umol-graph-ir`. That boundary
originated when Tier-1, Tier-2, and Tier-3 validators all sat together in `umol-graph`, before
Tier-1 integrity moved onto the `umol-graph-ir` aggregate types.

In the current crate graph:

- `umol-graph-ir` already depends on `umol-graph-core`, `umol-perm`, `umol-chem`, and `umol-utils`
  (`Solution`), and does not depend on `umol-params` or `ChemistryModel`.
- None of the existing Tier-2 validators in `umol-graph` — `ConstraintInvariantsValidator` (and its
  four focused sub-validators), `ValenceInvariantsValidator`, or `SpinInvariantsValidator` — depend
  on `ChemistryModel`, `umol-params`, or other `umol-graph` modules.
- DPO reaction application and rule-intrinsic DPO checks live in `umol-graph-ir` and need
  model-independent stereo-frame invariant checks directly.

Moving Tier-2 invariants into `umol-graph-ir` aligns the crate split with model independence:

- `umol-graph-ir`: IR representations, rewriting/DPO, Tier-1 `check_integrity`, and model-independent
  Tier-2 `*InvariantsValidator` types.
- `umol-graph`: chemistry models, resolvers, transformers, Tier-3 `*ConformanceValidator` types, and
  the composite `Validator` composing both tiers.

## Candidate checks to consolidate

1. **Temporary Doc 250 helper (mandatory retirement):**
   - Replace the `pub(crate)` virtual-ligand `#h`/`#n` check added for
     [250](250-stereo-frame-dependencies-2026-11-16.md) in `umol-graph-ir` with
     `StereoInvariantsValidator` (or its per-entity entry point).
2. **Model-independent stereo checks currently inside `StereoConformanceValidator`
   (`umol-graph/src/ops/validate/stereo.rs`):**
   - Configuration kind/degree agreement, coset/term/action bounds, and configuration normalization.
   - Local stereo constraint frame bounds: `TopicityPositionOutOfRange` and ligand-symmetry
     permutation degree.
   - Audit whether graph-symmetry-derived `Stereogenicity`, `Topicity`, and `LigandSymmetry`
     validation belongs in Tier-2 (using an explicit `AutomorphismAlgorithm` selector) or remains in
     Tier-3.
3. **Duplicated virtual-ligand count checks in `umol-graph`:**
   - `StereoPerceiver::identify_virtual_ligands` (`umol-graph/src/ops/stereo.rs`).
   - `HydrogenUnfolder` (`umol-graph/src/ops/transform/hydrogens.rs`).
4. **Other deferred Tier-2 representation checks:**
   - `ElectronCountsForm` length vs. entity participants and remaining deferred checks noted in
     [representation integrity](../docs/development/integrity.md).
   - Reaction-level Tier-2 validation (`check_reaction_dpo` / `DpoValidator` noted in
     [134](134-reaction-application-overlays-2026-06-26.md)).
5. **Molecule-level constraint Tier-2 evaluation (jointly with [195](195-molecule-constraint-matching-2026-08-12.md)):**
   - Relocate `ConstraintInvariantsValidator`, `MoleculeConstraintInvariantsValidator`, and
     `RelationalConstraintInvariantsValidator` into `umol-graph-ir` directly alongside
     `ConstraintEvaluator` (`ir/constraint/evaluation.rs`, seeded in
     [219](219-path-constraints-2026-09-01.md) Stage 1) and `BooleanValue` (`ir/boolean.rs`).
   - Retire `StereoEnumerator`'s duplicate `StereoAssignmentEvaluation` (`umol-graph/src/ops/transform/stereo/enumeration.rs`)
     and reconcile `ConstraintInvariantsValidator`'s lifted `StereoAtom`/`StereoBond` evaluation
     and `SpinInvariantsValidator`'s polarity-blind `UnpairedElectronCoupling` walk against the
     contract settled in [195](195-molecule-constraint-matching-2026-08-12.md).

## Open questions

- **Presence-only vs. completeness in `StereoInvariantsValidator`:** DPO checks only listed virtual
  ligands (`[:h]`, `[:n]`, `[:v]`) so non-tetrahedral centers with non-ligand lone pairs (e.g.
  `SquarePlanar` with `#n2`) remain valid. Determine how `StereoInvariantsValidator` should separate
  model-independent listed-ligand agreement from `Tetrahedral`/`CisTrans` frame completeness
  (currently enforced in `StereoPerceiver` and `HydrogenUnfolder`).
- **Public module layout and re-exports:** Decide the module path in `umol-graph-ir`, whether
  `umol-graph::ops::validate` re-exports the relocated Tier-2 validators alongside the composite
  `Validator`, and the corresponding `umol-py` binding updates.
- **Guide updates:** Revise [data type contracts](../docs/development/data-types.md),
  [operations guide](../docs/development/operations.md),
  [nomenclature](../docs/development/nomenclature.md), and
  [Python API](../docs/development/python-api.md) once the relocated validator set and
  `StereoInvariantsValidator` contract are settled.
