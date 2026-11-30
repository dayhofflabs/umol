# 195 — Matching molecule-level constraints

Status: Proposed
Date: 2026-08-12
Relates: [128](128-substructure-derived-predicates-2026-06-23.md),
[165](165-ast-api-worklist-2026-07-27.md),
[166](166-molecule-ops-2026-07-27.md),
[193](193-subpattern-constraints-2026-08-09.md),
[194](194-constraint-assertion-semantics-2026-08-10.md),
[219](219-path-constraints-2026-09-01.md),
[223](223-pattern-semantics-spike-2026-09-05.md),
[257](257-tier2-invariants-relocation-2026-11-28.md),
[258](258-graph-logic-constraint-basis-2026-11-29.md),
[261](261-path-constraints-stage2-2026-11-30.md),
[operations guide](../docs/development/operations.md)

## Purpose

Design and implement coherent evaluation and cross-operation semantics for molecule-level
constraints (`Molecule::constraints()`): lifted entity leaves, `Relational` leaves, `Molecule`
leaves, and `And`/`Or`/`Not` combinators. Originally scoped to substructure matching after the
doc 194 blanket gate, a cross-operation audit (2026-11-29) showed that existing handling of
`Molecule::constraints()` across matching, validation, resolution, transformations, symmetry,
and reaction composition is an inconsistent patchwork.

[219](219-path-constraints-2026-09-01.md) Stage 1 seeds the shared lower-level evaluation core
(`umol-graph-ir/src/ir/constraint/evaluation.rs`, `ConstraintEvaluator`, plus computational
`BooleanValue` in `umol-graph-ir/src/ir/boolean.rs`) with `MoleculeConstraint::Path` alone; this
document records the full cross-operation patchwork, the open design decisions required to resolve
it, and the migration path to bring every remaining `Constraint` variant and operation into one
coherent model.

## Interim policy

Until this design lands, matching rejects any unimplemented molecule-scope construct loudly (with
a panic naming the construct, retaining infallible matching signatures) rather than returning
silently weakened results; fail → evaluate is the compatible evolution, while the previous silent
ignore admitted false positives.

Under [219](219-path-constraints-2026-09-01.md) Stage 1, the blanket non-empty gate is replaced
by an admission walk in `umol-graph-ir/src/ir/constraint/evaluation.rs`:
- `MoleculeConstraint::Path` (with non-symbolic or unsatisfiable normalized `Repeat.count`) under
  `And`/`Or`/`Not` is admitted and evaluated post-hoc through `ConstraintEvaluator`;
- every other leaf (`Atom`..`StereoBond`, `Relational`, `ChargeSum`, `BondOrderSum`,
  `UnpairedElectronCoupling`, `Connected`, plus unresolved symbolic `Repeat.count`) remains
  rejected loudly until populated in `ConstraintEvaluator` here.
- `Reaction::compose` fails loudly (panics) whenever either reaction carries molecule-level `lhs`
  constraints or `ConstraintDelta` entries, replacing the previous unsound naive `A⁻¹` pullback
  until backward-shifting (`Shift`) is designed.

The matching gate still closes the matcher path for reactions whose LHS carries a non-`Path`
molecule-scope constraint (every `ConstraintDelta::Remove`-style rule that asserts the removed
constraint on its LHS); `apply_at` with a supplied correspondence is ungated. Six tests exercising
`TransactionError::MissingEntry` through that path (using `Connected`) are `#[ignore]`d until
evaluation lands (2026-08-13); dropping the remaining gate must un-ignore them:

- `umol-graph-ir/src/ir/reaction.rs`: `test_reaction_application_iter_error`,
  `test_reaction_products_iter_error`, `test_reaction_apply_error` (`case_1_transaction`);
- `umol-graph-ir/tests/property/reaction/malformed.rs`: `test_reaction_apply_error`;
- `umol-py/src/reaction.rs`: `test_reaction_application_iter_error`,
  `test_reaction_products_iter_error`;
- `umol-py/tests/test_reaction.py` (pytest, `@pytest.mark.skip`):
  `test_reaction_apply_iteration_error`, `test_molecule_react_iteration_error`.

## Scope

### Adjacent validation work

Doc 166's additive hydrogen and entity-field work excludes new or revised
validation semantics for molecule-level constraints. That deferred work
includes the local domain and physical validity of
`UnpairedElectronCoupling` targets and the treatment of those targets inside
logical constraint trees. Existing behavior is unchanged. Settle that work
with the molecule-level constraint surface rather than extending an entity
validator or the 0.7.1 scope. This note records the ownership boundary; it does
not add an implementation plan here.

Note (2026-08-13): matching keeps the open-world reading of the asserted side — a pattern
constrains only what it mentions, and the absence of a constraint on a pattern entity means
unconstrained, never a negative claim. The closed-world `asserted_complete` reading
introduced in [196](196-aromatic-assignment-selection-2026-08-13.md) belongs to resolution
alone (there, absence of a mark is actual absence) and does not apply to any matcher
evaluation specified here.

Doc 194 normalizes constraint placement only through resolution, and patterns are never resolved:
a pattern's list may carry bare entity leaves alongside `Relational` and `Molecule` leaves and
combinators. Matching must therefore evaluate:

- bare entity leaves, bound to host entities through the match correspondence and evaluated like
  inline predicates through the doc 194 constraints views;
- entity leaves carrying ring keys (`#R`, `#x`, `#y`), bare or inside combinators, which need the
  ring context: the `RingSet` built once per match run (fixed Relevant projection, size 22)
  serves the inline predicate path and this evaluation alike;
- `Molecule` leaves (`ChargeSum`, `BondOrderSum`, `UnpairedElectronCoupling`, `Connected`);
- `Relational` leaves, whose entity references are pattern ids and must be bound to host entities
  through the match correspondence;
- combinator trees whose entity leaves are evaluated the same way.

## Current cross-operation patchwork (audit 2026-11-29)

Code inspection across `umol-graph-ir`, `umol-graph`, and `umol-geometric-graph` shows no unified
contract for `Molecule::constraints()` across operations. Each operation currently inspects,
ignores, or partially reimplements subsets of `Constraint` independently:

| Operation / owner | Lifted entity leaves | `Relational` | `Molecule` leaves | Combinators (`And`/`Or`/`Not`) |
| --- | --- | --- | --- | --- |
| Substructure matching & `Reaction::apply*` (`umol-graph-ir`) | Rejected (panics) | Rejected (panics) | Rejected (Doc 219 Stage 1 proposes admitting `Path`) | Rejected (Doc 219 Stage 1 proposes admitting over `Path`) |
| `Reaction::apply_at` (`umol-graph-ir`) | Unchecked | Unchecked | Unchecked | Unchecked |
| `Reaction::compose` (`umol-graph-ir`) | Blind `A⁻¹` transport (Doc 219 Stage 1 proposes guard) | Blind `A⁻¹` transport (guard proposed) | Blind `A⁻¹` transport (guard proposed) | Blind `A⁻¹` transport (guard proposed) |
| `Molecule::canonicalize` / `canonical_eq` (`Full`) | Included via `framed_eq_under` | Included | Included | Included |
| `Molecule::graph_symmetry` (`Structure`) | Excluded | Excluded | Excluded | Excluded |
| `Molecule::proper_incidence_generators` | Ignored (Doc 219 Stage 1 proposes `framed_eq_under` filtering) | Ignored (filtering proposed) | Ignored (filtering proposed) | Ignored (filtering proposed) |
| `ConstraintInvariantsValidator` (`umol-graph`) | Evaluated (`Stereo*` checks stored inline only, not symmetry) | Evaluated | Evaluated (`UnpairedElectronCoupling` always `Underdetermined` unless vacuous) | Evaluated (`Or([])` is `Determined`) |
| `SpinInvariantsValidator` (`umol-graph`) | Ignored | Ignored | Walks `UnpairedElectronCoupling` payload only | Recurses ignoring `Not`/`Or` polarity |
| `ValenceInvariantsValidator` & Tier-3 conformance (`Valence`, `Aromaticity`, `Stereo`) | Ignored | Ignored | Ignored | Ignored |
| `ConnectivityConformanceValidator` (`umol-graph`) | Checks `constraint_atoms` spans | Checks `constraint_atoms` spans | Checks `constraint_atoms` spans | Checks `constraint_atoms` spans |
| `Resolver::resolve` & phase resolvers (`umol-graph`) | Ignored (`inline_constraints` is explicit) | Ignored | Ignored | Ignored |
| `Resolver::project` & phase projectors (`umol-graph`) | Passive `compact` only | Passive `compact` only | Passive `compact` only | Passive `compact` only (drops whole tree if any ref removed) |
| `Convey::convey` (`umol-graph/src/export.rs`) | Rejected (`ConveyError::Constraint`) | Rejected | Rejected | Rejected |
| `StereoEnumerator` (`umol-graph/src/ops/transform/stereo/enumeration.rs`) | Ad-hoc `TetrahedralStereo`/`CisTransStereo` + `Stereo*` via `GraphSymmetry` | Delegated only inside stereo-touching combinators | Delegated only inside stereo-touching combinators | Own 3-valued evaluator on stereo-touching trees; ignores others |
| `StereoAdder`, `StereoRemover`, `Aromatizer`, `Kekulizer`, `ChargeDelocalizer` | Ignored (passive `compact` only) | Ignored | Ignored | Ignored |
| `HydrogenFolder` / `HydrogenUnfolder` (`umol-graph/src/ops/transform/hydrogens.rs`) | Protects named atom/bond in folder; unfolder ignores | Protects named refs in folder | Protects `Some(ids)` (Doc 219 Stage 1 adds `Path`); skips `None` (folding deletes C–H bond, breaking `BondOrderSum { bonds: None }`) | Recurses in folder; unfolder ignores |
| `PerceivedMolecule::into_ir` (`umol-geometric-graph`) | — | — | Emits `ChargeSum { atoms: None }` & `UnpairedElectronCoupling { atoms: None }` | — |

Specific defects and inconsistencies recorded by this audit:

1. **Unsettled placement contract for lifted entity leaves.** Doc 194 proposed running
   `Molecule::inline_constraints` at the start of `Resolver::resolve`, but the implemented
   `Resolver::resolve` leaves `inline_constraints` as an explicit caller operation and tests
   (`test_resolver_resolve_molecule_constraints_identity`) that even bare lifted entity leaves and
   contradictory `ChargeSum` pass through untouched. Consequently, resolvers, conformance
   validators, `StereoAdder`, `StereoRemover`, `HydrogenFolder` valence/degree adjustments, and
   `HydrogenUnfolder` all miss lifted entity leaves, while `StereoEnumerator` and
   `ConstraintInvariantsValidator` inspect them selectively.
2. **Divergent evaluators for `Constraint::StereoAtom` / `Constraint::StereoBond`.**
   `ConstraintInvariantsValidator` evaluates lifted stereo leaves by comparing against the entity's
   stored inline `asserted(key)` (never calling `GraphSymmetry`), `StereoConformanceValidator`
   evaluates inline stereo constraints via `GraphSymmetry` and ignores `molecule.constraints()`,
   and `StereoEnumerator` (`StereoAssignmentEvaluation`) duplicates a third evaluator that uses
   `GraphSymmetry` for stereo leaves and falls back to `ConstraintInvariantsValidator` for sibling
   leaves inside the same combinator.
3. **Polarity-blind walk in `SpinInvariantsValidator`.** `validate_couplings_in_constraint`
   (`umol-graph/src/ops/validate/spin.rs`) recurses straight through `Not` and `Or`, checking
   `UnpairedElectronCoupling` payload validity and returning `Underdetermined` regardless of
   boolean polarity.
4. **Silent invalidation under `HydrogenFolder` / `HydrogenUnfolder`.** `HydrogenFolder` protects
   only explicit `Some(ids)` references in `collect_topology_references` and skips `bonds: None`,
   so folding an explicit H removes a C–H single bond and silently invalidates
   `BondOrderSum { bonds: None, .. }`. Neither folder nor unfolder adjusts or checks lifted
   localized `#v`/`#d` entity leaves in `molecule.constraints()`.
5. **Unconsumed `umol-geometric-graph` outputs.** `PerceivedMolecule::into_ir` emits whole-molecule
   `ChargeSum` and `UnpairedElectronCoupling` into `molecule.constraints()`, expecting resolution
   to use them, while `Resolver::resolve` currently ignores `molecule.constraints()`.
6. **Empty disjunction convention (`Or([])`).** `Constraint::is_vacuous`, `Constraint::normalize`,
   and `ConstraintInvariantsValidator::evaluate_or` treat `Or([])` as vacuous (`true` /
   `Determined(())`) rather than boolean false; matching (`ConstraintEvaluator`) matches
   this invariant so `Normalize` preserves matches, while `BooleanValue::any([]) == BooleanValue::False`
   preserves Kleene `K₃` identity; the `Or([])` convention should be explicitly reviewed when
   settling full boolean semantics.
7. **Unsound `Reaction::compose` transport.** Pulling `B.lhs.constraints()` across `A⁻¹` without
   Habel–Pennemann backward-shifting (`Shift`) is unsound whenever `A` modifies structure observed
   by `B`'s constraints (guarded in Doc 219 Stage 1 pending a proper `Shift` design).

## Required design

### Matching semantics (original scope)

- Scoping per predicate kind: whether `ChargeSum`, `BondOrderSum`, and `UnpairedElectronCoupling`
  with `atoms: None` / `bonds: None` constrain the matched image or the whole host. (Doc 219 Stage
  1 narrows `Connected` to a global-only unit variant spelled `:connected` — whole molecule connected
  — with 2-atom `{:intramolecular [a b]}` desugaring to `Path`, so global `Connected` unambiguously
  targets the whole host once evaluated here.)
- Evaluation point: combinators over entity leaves break per-entity independence, so evaluation
  completes at embedding completion; decide what is soundly prunable earlier and what remains a
  post-filter.
- Reading: host evaluation uses the closure reading (`derived_complete`), mirroring `satisfies`.
- Cost model at reaction-network scale: per-embedding evaluation of relational predicates, gated
  on presence as the ring machinery gates today; one `RingSet` per match run shared between the
  inline predicate path and molecule-scope evaluation, built only when ring keys occur anywhere
  in the pattern.
- Interaction with doc 193: a recursive subpattern constraint is a molecule-scope constraint of
  the same family; the evaluation surface designed here is the one doc 193 plugs into.
- Conformance and property coverage for the complete contract.

### Cross-operation contract (added 2026-11-29)

- **Lifted entity leaves and combinators outside matching:** settle one rule across resolvers,
  projectors, transformers, and conformance validators — whether operations require prior
  `Molecule::inline_constraints` normalization, reject non-inlined bare entity leaves or
  unsupported molecule constraints explicitly, or handle them uniformly — and retire ad-hoc
  per-op peeking such as `StereoEnumerator`'s private evaluator.
- **Unified Tier-2 evaluation (jointly with [257](257-tier2-invariants-relocation-2026-11-28.md)):**
  reconcile `ConstraintInvariantsValidator` (`StereoAtom`/`StereoBond` via `GraphSymmetry` vs.
  stored inline, `Or([])`, `UnpairedElectronCoupling` feasibility), `SpinInvariantsValidator`'s
  polarity-blind `UnpairedElectronCoupling` walk, `RelationalConstraintInvariantsValidator`'s
  `Option<bool>` combinators, and `StereoEnumerator`'s duplicate evaluator by migrating all of them
  onto `ConstraintEvaluator` + `BooleanValue`.
- **Whole-molecule aggregates in transformers and resolvers:** settle `HydrogenFolder` /
  `HydrogenUnfolder` behavior on `BondOrderSum { bonds: None, .. }` and lifted `#v`/`#d`,
  `ConnectivityConformanceValidator` on negated cross-component constraints, and whether
  `Resolver::resolve` consumes `ChargeSum` / `UnpairedElectronCoupling` emitted by
  `umol-geometric-graph`.
- **`GraphSymmetry` boundary:** confirm whether public `Molecule::graph_symmetry` stays
  permanently at `DescriptionLevel::Structure` (excluding `molecule.constraints()`) while
  canonicalization and pattern-symmetry reduction use `DescriptionLevel::Full`.

## Target architecture and migration path

Rather than patching operations piecemeal or duplicating constraint evaluation inside
`substructure/` and `umol-graph`, molecule-level constraint support is built on one shared
evaluation surface in `umol-graph-ir` and documented in one
explicit cross-operation matrix in [operations guide](../docs/development/operations.md):

1. **Shared evaluation surface (`MoleculeConstraintsView` in `ir/view/constraints.rs` +
   `BooleanValue` in `ir/boolean.rs`, seeded in Doc 219 Stage 1):** carries caller-supplied
   auxiliaries (`RingSet`, `ConnectedComponents`, later `GraphSymmetry`) and exposes 3-valued
   `derived` / `derived_complete` (for validators, `StereoEnumerator`, and future `umol-graph` ops)
   plus `satisfies` (`derived_complete == BooleanValue::True`). Strong Kleene tree evaluation over
   `And`/`Or`/`Not` lives on `Constraint::evaluate` / `Constraints::evaluate`. Doc 219 Stage 1
   populates `MoleculeConstraint::Path`; this document populates the remaining leaves (`Atom`..`StereoBond`, `Relational`, `ChargeSum`,
   `BondOrderSum`, `UnpairedElectronCoupling`, `Connected`), removes the temporary matching panic
   once exhaustive, and un-ignores the six `Connected` reaction tests. Doc 193 subpatterns plug
   into the same core later.
   *Note:* All `MoleculeConstraintsView` method signatures seeded in Doc 219 (`derived`,
   `derived_complete`, `satisfies` currently taking `&MoleculeConstraint`) may move or widen (e.g.
   to `&Constraint` / `&Constraints` or a dedicated evaluator) once this document settles unified
   multi-leaf evaluation and cross-operation contracts.
2. **Thin consumers across `umol-graph-ir` and `umol-graph`:**
   - `umol-graph-ir/src/ir/substructure/` owns only matcher admission, `HostCaches`, embedding ID
     binding, and post-verification wiring;
   - `ConstraintInvariantsValidator`, `RelationalConstraintInvariantsValidator`,
     `MoleculeConstraintInvariantsValidator`, `StereoEnumerator` (retiring
     `StereoAssignmentEvaluation`), and `SpinInvariantsValidator` wrap `MoleculeConstraintsView` +
     `BooleanValue` instead of reimplementing Kleene logic or leaf semantics.
3. **Cross-operation migration sequence:**
   - **Step 1 — [219](219-path-constraints-2026-09-01.md) Stage 1:** build `BooleanValue`
     (`ir/boolean.rs`), `ConnectedComponents` (`ir/components.rs`), and `MoleculeConstraintsView`
     (`ir/view/constraints.rs` + `ir/view/constraints/path.rs`, populated with `Path` only), wire
     `substructure/` and `MoleculeConstraintInvariantsValidator` directly onto it, refactor proper
     generators onto `AutomorphismGenerators` / `Molecule::proper_generators` with `Full`-level
     `framed_eq_under` filtering, add the temporary `Reaction::compose` guard, and document the
     Stage 1 boundary and `*Form`/`*Value`/`Solution` split in
     `docs/development/{nomenclature.md, operations.md}`.
   - **Step 2 — This document (Doc 195):** settle the matching and cross-operation questions above,
     finalize the `MoleculeConstraintsView` (or evaluator) signatures and populate all remaining
     leaf arms, migrate `ConstraintInvariantsValidator` / `RelationalConstraintInvariantsValidator`
     / `StereoEnumerator` / `SpinInvariantsValidator` onto it + `BooleanValue`, retire the
     temporary matching panic, un-ignore the six `Connected` tests, and align resolvers/transformers
     with the settled cross-operation contract.
   - **Step 3 — [257](257-tier2-invariants-relocation-2026-11-28.md):** relocate the thin Tier-2
     `*InvariantsValidator` wrappers into `umol-graph-ir` alongside `MoleculeConstraintsView`.
   - **Step 4 — Deferred Stage 2 / composition follow-up (extracted at Doc 219 closeout):**
     `umol-graph-core` pair checks, candidate domain restriction, future `PathExpr` constructors,
     and Habel–Pennemann backward-shifting (`Shift`) to lift the `Reaction::compose` guard.

An implementation plan belongs here after these questions are settled.
