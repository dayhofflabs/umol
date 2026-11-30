# 259 — Algorithm transparency and config policy

Status: Proposed
Date: 2026-11-29
Relates: [219](219-path-constraints-2026-09-01.md),
[257](257-tier2-invariants-relocation-2026-11-28.md),
[260](260-graph-symmetry-restructuring-2026-11-30.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md)

## Purpose

Separate **algorithmic transparency** (knowing which named algorithm an operation runs and
keeping every graph algorithm under its own name in `umol-graph-core`) from **algorithmic
configurability** (exposing `*Algorithm` selectors on higher-layer `*Config` types and Python
bindings), and audit existing `umol-graph-ir`, `umol-graph`, and `umol-py` configs against a
single workspace-wide policy.

## Motivation and verified workspace facts

The repository currently maintains **36 `*Algorithm` enums** and **30 `*Config` structs** across
the workspace ([nomenclature guide](../docs/development/nomenclature.md)). In `umol-graph-core`,
18 of 21 `*Algorithm` enums currently have a single variant; only three
(`SubgraphIsomorphismAlgorithm`, `AutomorphismAlgorithm`, `CommonSubgraphEnumerationAlgorithm`)
have multiple implementations.

Two conventions currently interact poorly as higher-layer operations compose more graph
primitives:

1. Every `umol-graph-core` primitive takes an explicit `*Algorithm` argument, with no defaults.
2. Higher-layer composite operations have tended to hoist every transitive `umol-graph-core`
   algorithm selector onto their own `*Config` (and into `umol-py`), even when that primitive is
   only an auxiliary subroutine.

The resulting duplication and field growth are already visible in existing code:

- **`ValidateConfig`** (`umol-graph/src/ops/validate.rs`) carries 11 algorithm fields across its
  three nested sub-configs: `relevant_cycle_algorithm` appears **3 times** (`constraint`,
  `aromaticity.ring_config`, `stereo.ring_config`), `connected_components_algorithm` appears
  **2 times** (`constraint`, `aromaticity`), and `simple_cycle_algorithm` appears **2 times**
  (`aromaticity.ring_config`, `stereo.ring_config`) even though default `RingModel` uses
  `RingSetKind::Relevant` only.
- **`ResolveConfig`** (`umol-graph/src/ops/resolve.rs`) repeats `ring_config` **2 times**
  (`aromaticity.perception.ring_config`, `stereo.ring_config`), and `StereoResolveConfig` has
  `ring_config` solely for minimum ring-size checks on `E` double bonds.
- **`SubstructureMatchConfig`** (`umol-graph-ir/src/ir/substructure.rs`, no `Default`) carries
  `relevant_cycle_algorithm` alongside its primary matching and symmetry fields; hoisting
  connected components, shortest path, and path enumeration for
  [219](219-path-constraints-2026-09-01.md) would have grown it to 9 mandatory fields and 6
  `umol-graph-core` imports at every Rust call site, plus matching growth in Python's
  `SubstructureSearchConfig` and `ReactionApplicationConfig`.
- **`ConstraintValidateConfig`** (`umol-graph/src/ops/validate/constraint.rs`, no `Default`)
  carries `relevant_cycle_algorithm` and `connected_components_algorithm` alongside
  `derived_kind`; `StereoAssignmentCheck::is_consistent`
  (`umol-graph/src/ops/transform/stereo/enumeration.rs`) already constructs it internally with
  hardcoded `Vismara` / `Bfs`.
- **`PatternFingerprinter`** (`umol-graph/src/fingerprint/pattern.rs`) and Python's
  `PatternFingerprintConfig` expose `relevant_cycle_algorithm` even though current templates carry
  no ring constraints.
- **`RingConfig`** (`umol-graph-ir/src/ir/ring.rs`) and **`GraphSymmetryConfig`**
  (`umol-graph-ir/src/ir/molecule/symmetry.rs`) implement `Default` in `umol-graph-ir`, while
  `SubstructureMatchConfig` and `ConstraintValidateConfig` (the latter in `umol-graph`) do not.

## Proposed policy

### 1. Transparency is universal and enforced at the `umol-graph-core` boundary

- Every graph algorithm lives in `umol-graph-core` under its own named `*Algorithm` enum (with
  typed `AtomId`/`BondId` wrappers on `GraphView`), with no defaults at that layer.
- Higher layers (`umol-graph-ir`, `umol-graph`, `umol-io`) must invoke those named primitives
  rather than hand-rolling private traversals, so the algorithm choice is explicit in code at
  every call site.
- Any higher-layer operation that fixes an auxiliary `umol-graph-core` algorithm internally states
  the fixed algorithm(s) in its rustdoc.

### 2. Configurability is opt-in via an explicit admission policy

Configurability on a higher-layer `*Config` (and in `umol-py`) is a separate API decision, not an
automatic consequence of calling a `umol-graph-core` primitive. Whether an enum currently has one
variant or several must **not** decide the policy (doing so would encode implementation history
into the public API).

Proposed admission criteria for a `*Algorithm` field on a higher-layer `*Config` (parallel to the
`*Scratch` admission policy in [nomenclature guide](../docs/development/nomenclature.md)):

- The algorithm solves the operation's **primary problem** (the operation exists to run that
  algorithm family or search engine), or
- Benchmarks or real operational use cases establish a meaningful tradeoff that callers need to
  switch independently on that operation.

Auxiliary subroutines invoked while evaluating constraints, caching host topology, or checking
supporting invariants (such as ring-size cutoffs, component partitioning, or bounded path search)
remain **transparent** (explicit `umol-graph-core` calls + rustdoc) rather than automatically
**configurable** on every composite `*Config`.

## Inventory of existing configs to review

| Crate | Type / operation | Current algorithm fields | Proposed review under new policy |
| --- | --- | --- | --- |
| `umol-graph-ir` | `RingConfig` (`Molecule::rings`) | `simple_cycle_algorithm`, `relevant_cycle_algorithm` | Keep or reassess: primary ring-enumeration entrypoint vs. `GraphView` cycle wrappers (see Open questions). |
| `umol-graph-ir` | `GraphSymmetryConfig` (`Molecule::graph_symmetry`) | `automorphism_algorithm` | Keep: primary algorithm of graph symmetry. |
| `umol-graph-ir` | `SubstructureMatchConfig` | `match_algorithm`, `subgraph_isomorphism_algorithm`, `relevant_cycle_algorithm`, `automorphism_algorithm` | Review dropping `relevant_cycle_algorithm` (auxiliary `#R` constraint evaluation); keep primary match/subiso and symmetry-reduction selectors. |
| `umol-graph-ir` | `MoleculeConstraintsView` (`Molecule::constraints`) | None (fixed `ShortestPathAlgorithm::Bfs`, `PathEnumerationAlgorithm::Dfs` for path evaluation) | Keep config-free, matching all eight entity `*ConstraintsView` types (completed in [219](219-path-constraints-2026-09-01.md) Stage 1). |
| `umol-graph` | `ConstraintValidateConfig` and focused constraint validators (`Ring*`, `Relational*`, `Incidence*`) | `relevant_cycle_algorithm`, `connected_components_algorithm` | Review dropping both auxiliary algorithm selectors (leaving `derived_kind`), coordinated with [257](257-tier2-invariants-relocation-2026-11-28.md). |
| `umol-graph` | `AromaticityConfig` / `AromaticityResolveConfig` | `ring_config`, `connected_components_algorithm`, `maximum_independent_set_algorithm`, `atom_selection_algorithm` | Review dropping `connected_components_algorithm` and `ring_config` (especially unused `simple_cycle_algorithm`); keep primary Clar MIS / atom-selection selectors where justified. |
| `umol-graph` | `StereoValidateConfig`, `StereoResolveConfig`, `AddStereoConfig` | `automorphism_algorithm`, `ring_config` | Review dropping auxiliary `ring_config` (only used for `E`-bond minimum ring-size checks); keep `automorphism_algorithm`. |
| `umol-graph` | `RemoveStereoConfig`, `EnumerateStereoConfig`, `CanonicalizeConfig` | `automorphism_algorithm` | Keep: primary symmetry / canonicalization selector. |
| `umol-graph` | `KekulizeConfig` | `algorithm: MaximumMatchingAlgorithm` | Keep: primary matching algorithm of kekulization. |
| `umol-graph` | `PatternFingerprinter` | `match_algorithm`, `subgraph_isomorphism_algorithm`, `relevant_cycle_algorithm` | Review dropping `relevant_cycle_algorithm`. |
| `umol-graph` | `SubstructureFeaturizer` | `subgraph_enumeration_algorithm`, `automorphism_algorithm` | Keep or reassess: both are core to subgraph-key generation. |
| `umol-graph` | `ValidateConfig`, `ResolveConfig` | Composes sub-configs above | Eliminates 3× `relevant_cycle_algorithm`, 2× `connected_components_algorithm`, and 2× `simple_cycle_algorithm` duplication once sub-configs drop auxiliary fields. |
| `umol-py` | `SubstructureSearchConfig`, `ReactionApplicationConfig`, `PatternFingerprintConfig`, `AromaticityConfig`, `StereoResolveConfig`, `AddStereoConfig`, `RingConfig`, `algorithm.rs` | Mirrors Rust configs above | Align with settled Rust config surfaces; retire unused auxiliary algorithm classes only if no remaining public Python API accepts them. |

## Scope and exclusions

- **In scope:** Settling the transparency-vs-configurability rule, resolving the open questions
  below, auditing and migrating the configs listed above across `umol-graph-ir`, `umol-graph`,
  and `umol-py`, and updating `AGENTS.md`, `docs/development/nomenclature.md`, and
  `docs/development/operations.md`.
- **Out of scope:** Changing `umol-graph-core` or `GraphView` algorithm signatures (those remain
  explicit with no defaults); changing chemistry models (`*Model`) or recovery policies
  (`*Policy`); [219](219-path-constraints-2026-09-01.md) Stage 1 (completed using this policy for
  new path/component work so it did not enlarge the backlog, with the transparency-vs-configurability
  rule now recorded in [nomenclature guide](../docs/development/nomenclature.md)).

## Open questions

1. **`RingConfig` on `Molecule::rings` vs. `GraphView` cycle methods.** In
   [219](219-path-constraints-2026-09-01.md) Stage 1, path-predicate evaluation landed on
   `MoleculeConstraintsView` (`Molecule::constraints()`), putting all constraint readings under the
   same config-free `*ConstraintsView` family while topological path operations stay explicit on
   `GraphView::{distance, shortest_path, visit_simple_paths_between,
   enumerate_simple_paths_between}`. Confirm whether `Molecule::rings` should keep `RingConfig` as
   the primary ring-enumeration operation, or whether `RingConfig` itself should be reconsidered
   alongside `GraphView`'s cycle methods.
2. **Where `Default` belongs on `umol-graph-ir` configs.** Under the current `umol-graph-ir`
   surface, `RingConfig` and `GraphSymmetryConfig` implement `Default` while
   `SubstructureMatchConfig` does not (and `ConstraintValidateConfig` in `umol-graph` also lacks
   `Default`). Once auxiliary fields are removed, should `umol-graph-ir` configs follow one
   uniform `Default` rule (either all composite `umol-graph-ir` configs have `Default`, or none
   do and only `umol-graph` / `umol-py` supply defaults)?
3. **Enforcement mechanism for transparency.** Is "explicit `umol-graph-core` call + rustdoc"
   sufficient, or should fixed auxiliary algorithm choices in `umol-graph-ir` / `umol-graph` live
   in named `const` items so they are auditable in one place without becoming public config
   fields?
4. **Clar `maximum_independent_set_algorithm` and `SubstructureFeaturizer` selectors.** Confirm
   per-operation which selectors in the inventory table qualify as primary algorithms vs.
   auxiliary subroutines before planning changes.
5. **Coordination with [257](257-tier2-invariants-relocation-2026-11-28.md).** `ConstraintValidateConfig`
   and the focused Tier-2 constraint validators are scheduled to move to `umol-graph-ir` under
   Doc 257; decide whether to simplify their algorithm parameters before or during that
   relocation.
