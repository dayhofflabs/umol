# 260 — Graph symmetry restructuring

Status: Proposed
Date: 2026-11-30
Relates: [109](109-permutation-infrastructure-2026-06-09.md),
[110](110-molecular-symmetry-structure-2026-06-11.md),
[219](219-path-constraints-2026-09-01.md),
[246](246-stereo-derived-readings-2026-11-12.md),
[254](254-edge-colored-automorphisms-2026-11-26.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[261](261-path-constraints-stage2-2026-11-30.md),
[269](269-stabilized-target-symmetry-2026-12-11.md),
[270](270-role-matching-reaction-pomsets-2026-12-22.md),
[data types guide](../docs/development/data-types.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md),
[python api guide](../docs/development/python-api.md)

## Purpose

Audit and restructure the naming, description-level boundaries, constraint-participation semantics
(`include_constraints`), and internal architecture of graph-IR automorphism and symmetry operations
(`GraphSymmetry`, `GraphSymmetryView`, `GraphSymmetryConfig`, `AtomAutomorphismGroup`,
`AutomorphismGenerators`, and coloring helpers on `Molecule` and `ReactionSpan`).

This document records verified facts from the codebase after [219](219-path-constraints-2026-09-01.md)
Stage 1 (`Completed`) and enumerates the unresolved design questions. No implementation plan is
included until semantics and names are settled.

## Motivation and verified facts

### Description-level and incidence-graph tower

The data model imposes a four-level cumulative description hierarchy (`DescriptionLevel` in
`umol-graph-ir/src/ir/entity.rs`) backed by a three-level nested incidence graph (`IncidenceLevel`
in `umol-graph-ir/src/ir/incidence.rs`):

| `DescriptionLevel` | Included entities / assertions | Carrier (`IncidenceLevel`) | Proper automorphism group |
| --- | --- | --- | --- |
| `Topology` | Atoms and localized bonds | `Topology` (`0..atom_count`) | $G_{\text{Topology}}$ |
| `Constitution` | `Topology` + dative, aromatic, multicenter, noncovalent overlays | `Constitution` (`0..constitution_count`) | $G_{\text{Constitution}} \le G_{\text{Topology}}$ |
| `Structure` | `Constitution` + stereo atoms and stereo bonds | `Full` (`0..full_count`) | $G_{\text{Structure}} \le G_{\text{Constitution}}$ |
| `Full` | `Structure` + molecule-level `Constraints` | `Full` (`0..full_count`) | $G_{\text{Full}} \le G_{\text{Structure}}$ |

`umol-graph-ir` currently exposes or maintains three separate symmetry/automorphism surfaces over
this tower:

1. **Topology-only public graph automorphisms (`ir/view/graph.rs`):** `GraphView::automorphisms`
   and `GraphView::canonical_labeling` return `AtomAutomorphismGroup` and `AtomCanonicalLabeling`
   over `Molecule::graph()` (localized bonds only, caller-supplied color closures).
2. **Public `GraphSymmetry` family (`ir/molecule/symmetry.rs`, `ir/view/symmetry.rs`,
   `umol-py/src/symmetry.rs`):** `Molecule::graph_symmetry(&GraphSymmetryConfig)` returns
   `GraphSymmetryView` owning `GraphSymmetry`, built over `IncidenceLevel::Constitution`. It serves
   `Molecule::is_chiral`, `same_proper_orbit`, `proper_orbit_of`, `same_star_orbit`,
   `star_orbit_of`, `stereogenic_site_kinds`, and attached stereo-view readings
   (`StereoAtomView` / `StereoBondView::{stereogenicity, topicity, ligand_symmetry}`).
3. **Internal proper generator tower (`ir/symmetry.rs`, `ir/molecule/symmetry.rs`,
   `ir/reaction_span/symmetry.rs`):** introduced in Doc 219 `S1a`. `AutomorphismGenerators`,
   `Molecule::proper_generators(level, target, algorithm)`, and `ReactionSpan::proper_generators`
   decouple symmetry breaking (`PreparedSubstructureHost`, `PreparedSubstructurePattern`,
   `Reaction::proper_lhs_generators`) from `GraphSymmetry` and operate across all four
   `DescriptionLevel`s.

### Inherent vs. accidental complexity

Three boundaries are forced by the mathematics and operation contracts rather than by piecemeal
implementation:

1. **`IncidenceLevel::Constitution` is required for constitutional queries.**
   `Topicity::Diastereotopic` (`ir/view/stereo.rs`) tests equivalence ignoring stereo records, and
   `stereogenicity` / `stereogenic_site_kinds` (`ir/molecule/symmetry.rs`) check constitutional
   ligand distinctness via `GraphSymmetry::cell`. Because a molecule may carry a stereo record on
   one atom and no stereo record on a constitutionally equivalent atom, `IncidenceLevel::Full`
   splits those atoms into different cells prematurely. Proper generator extraction and
   canonicalization at `Structure`/`Full`, by contrast, belong on `IncidenceLevel::Full`, where
   stereo entities are incidence nodes and participate directly in coloring and Schreier–Sims bases.
2. **Exact decision queries vs. sound-subgroup extraction.**
   `GraphSymmetry` queries are exact decision procedures (`remapping_exists`, no subgroup budget
   fallback). Symmetry breaking uses `extract_subgroup_generators` (`ir/symmetry.rs`), which falls
   back to the pointwise stabilizer `Stab(base)` when `SUBGROUP_SEARCH_NODE_BUDGET` (8192) is
   exceeded — always a sound subgroup of $G$, not guaranteed to equal $G$ on pathological inputs.
3. **Proper vs. mirror (`Orientation`) actions.**
   Chirality, star orbits, enantiotopicity, and oriented ligand symmetry require both
   `Orientation::Proper` and `Orientation::Improper` remappings; canonicalization and match
   symmetry breaking require `Orientation::Proper` only.

Seven remaining issues are accidental complexity or naming debt:

1. **Misleading `GraphSymmetry` name.** Inside `umol-graph-ir`, `Graph` (`Molecule::graph()`,
   `GraphView`) means localized-bond topology only, whereas `GraphSymmetry` operates on topology +
   overlays + stereo (`DescriptionLevel::Structure`). At the same time, `MoleculeSymmetry` sits too
   close to 3D point-group symmetry (`umol-geometric`, `umol-msym`). Grounding the graph-IR family
   in **automorphisms** (parallel to `AutomorphismGroup`, `AtomAutomorphismGroup`,
   `AutomorphismGenerators`) may distinguish combinatorial graph-IR symmetry from spatial symmetry
   more cleanly than either `GraphSymmetry` or `MoleculeSymmetry`.
2. **Disposition of `include_constraints`.** See the workspace audit below.
3. **Duplicated Schreier–Sims / BSGS engine across crates.** `SchreierTree`, `SimsFilter`,
   `stabilize_point`, `invert_perm`, and `first_moved` are copied field-for-field between
   `umol-graph-core/src/algorithms/subgraph_isomorphism/symmetry.rs` and
   `umol-graph-ir/src/ir/symmetry.rs`. Docs [109](109-permutation-infrastructure-2026-06-09.md) and
   [110](110-molecular-symmetry-structure-2026-06-11.md) anticipated this and assigned
   representation-independent generated permutation groups and BSGS / Schreier–Sims stabilizers to
   `umol-perm` (which has zero crate dependencies, so both `umol-graph-core` and `umol-graph-ir`
   can depend on it cleanly), while Stage 1 (`DynPermutation`) landed and Stages 2–4 were deferred.
   Note that `DynPermutation` currently stores `Vec<usize>`, whereas both Schreier implementations
   use `Vec<u32>` for cache density in hot loops.
4. **Silent exactness degradation in subgroup extraction.** `extract_subgroup_generators`
   (`ir/symmetry.rs`) returns `Vec<Vec<NodeId>>` with no signal distinguishing exact completion
   from a `SUBGROUP_SEARCH_NODE_BUDGET` fallback to `Stab(base)`. Exposing an explicit exact-vs-fallback
   outcome is what would allow exact consumers (such as `GraphSymmetry` orbit queries) to reuse
   generator extraction safely without weakening exactness.
5. **Repeated backtracking in `GraphSymmetry` orbit queries.** `Molecule::proper_orbit_of` and
   `star_orbit_of` invoke `same_proper_orbit` / `same_star_orbit` in an $O(N)$ loop of
   `remapping_exists_at` searches instead of deriving orbits once from exact generators when
   available.
6. **Duplicated stereo-checking and subgroup-extraction drivers.**
   - `molecule/symmetry.rs` and `reaction_span/symmetry.rs` mirror ~170 lines of Schreier–Sims
     setup (stereo normalizability, `reframe`, `collect_constraint_entities` validation, fast-path
     check, stereo+constraint base assembly, `extract_subgroup_generators`) and duplicate
     Full-incidence `stereo_record_preserved`.
   - Inside `molecule/symmetry.rs`, `remapping_matches_stereo` (`Constitution`, raw equality,
     proper/mirror/changed-coset, `include_constraints: bool`) and `stereo_record_preserved`
     (`Full`, normalized equality, proper-only) remain two separate stereo verifiers.
7. **Level-dispatch asymmetries and local clutter.**
   - `molecule/canonicalize.rs` still splits into four near-identical functions
     (`canonicalize_topology`..`canonicalize_full`) rather than one level-parameterized driver
     matching `canonical_eq_at`.
   - `ReactionSpan::proper_generators` is `Full`-only (taking no `DescriptionLevel` or
     `IncidenceLevel` target, unlike `Molecule::proper_generators`).
   - `Molecule::proper_generators` contains a redundant `color_level` match (`initial_colors`
     already handles empty stereo tables as no-ops for any `DescriptionLevel`).

### Workspace audit of `include_constraints`

All current sites of `include_constraints` after Doc 219 `S1a`:

1. **`Molecule::proper_generators` (`ir/molecule/symmetry.rs`) — removed in Doc 219 `S1a`.**
   Entity constraints always participate at every `DescriptionLevel`; molecule-level constraints
   participate iff `level == DescriptionLevel::Full`. Every consumer (`PreparedSubstructurePattern`,
   `PreparedSubstructureHost`, `Reaction::proper_lhs_generators`) requires entity-constraint
   preservation — including `PreparedSubstructureHost`, because `AtomConstraintsView::satisfies`
   and `BondConstraintsView::satisfies` (`ir/view/constraints.rs`) read `evidenced_complete`, which
   meets host asserted entity constraints with derived values. Excluding entity constraints in
   `proper_generators` would be unsound.
2. **`GraphSymmetryConfig.include_constraints` (`ir/molecule/symmetry.rs`, `umol-py/src/symmetry.rs`)
   — default `false`.**
   Every production caller in `umol-graph` passes `include_constraints: false` (via
   `..Default::default()`):
   - `StereoPerceiver` (`umol-graph/src/ops/stereo/recognize.rs`),
   - `StereoInvariantsValidator` (`umol-graph/src/ops/validate/stereo.rs`), and
   - `AddStereo`, `RemoveStereo`, and `StereoEnumerator` (`umol-graph/src/ops/transform/stereo.rs`).

   `include_constraints: false` is genuinely required by those operations: derived stereo readings
   (stereogenicity, topicity, chirality, ligand symmetry) are properties of **inherent** molecular
   structure, not of unverified assertions written on entities. If `include_constraints` were `true`
   there, an unverified or contradictory constraint written on one of two equivalent ligands would
   break symmetry and validate itself circularly.

   Conversely, once Doc 219 `S1a` moved `PreparedSubstructureHost`, `PreparedSubstructurePattern`,
   and `Reaction::proper_lhs_generators` off `GraphSymmetry`, **zero** internal production callers
   construct `GraphSymmetryConfig { include_constraints: true }`; only unit, property, and Python
   tests pass `true`.
3. **`reaction_span::symmetry::initial_colors` (`ir/reaction_span/symmetry.rs`).**
   Takes `include_constraints: bool`, yet every non-test caller (`reaction_span/canonicalize.rs`
   and `ReactionSpan::proper_generators`) passes `true`; `false` is exercised only by unit tests in
   `reaction_span/{symmetry,canonicalize}/tests.rs`.

## Boundaries and exclusions

- **Independent of Doc 219:** Doc 219 `S1a` performed only the bounded internal refactor needed to
  add `DescriptionLevel::Full` constraint-preserving symmetry breaking without mixing a breaking
  cross-crate + Python rename into path-constraint work.
- **Spatial symmetry excluded:** `umol-geometric*` and `umol-msym` point-group symmetry remain
  separate models; this document governs `umol-perm` (generated-group / BSGS layer per Doc 110),
  `umol-graph-core` (shared Schreier–Sims boundary), `umol-graph-ir`, its `umol-graph` callers,
  and its `umol-py` surface.
- **No premature plan:** Settling the naming, level surface, and `include_constraints` contract
  precedes any staged implementation plan.

## Open questions

1. **Public family naming (`GraphSymmetry`, `GraphSymmetryView`, `GraphSymmetryConfig`,
   `Molecule::graph_symmetry`, `from_graph_symmetry`, `into_graph_symmetry`).**
   Should this public surface (across `umol-graph-ir`, `umol-graph`, `umol-py`, and living docs):
   - move to an automorphism-grounded name that clearly separates combinatorial graph-IR structure
     from both topology-only `GraphView` and 3D spatial symmetry,
   - adopt a level-specific name (e.g. `Structure*`), or
   - retain `GraphSymmetry` and document its scope more sharply against `GraphView`?
2. **Public description-level exposure.**
   Should the public API stay at two surfaces (`GraphView::automorphisms` at `Topology` plus one
   `Structure`-level stereo/orbit carrier), or expose a unified level-explicit or parallel-carrier
   tower (`Topology`, `Constitution`, `Structure`, `Full`)? If parallel carriers are exposed, how
   do `AtomAutomorphismGroup` and the `Structure` carrier relate?
3. **Disposition of `GraphSymmetryConfig.include_constraints`.**
   Given that every production `umol-graph` caller requires `false` (inherent-only derived stereo)
   and zero internal production callers pass `true` after Doc 219 `S1a`:
   - Is there a real downstream/user need for `include_constraints: true` on `GraphSymmetry`
     (e.g., querying proper/star orbits on patterns carrying entity constraints), or is the flag a
     crutch that should be dropped so derived stereo symmetry is always inherent-only?
   - If constraint-aware symmetry queries remain public, how should the distinction between
     inherent-only, entity-level constraints, and molecule-level constraints (`DescriptionLevel::Full`)
     be expressed instead of a single `bool`?
4. **`reaction_span::symmetry::initial_colors` `include_constraints` parameter.**
   Since reaction spans have no inherent-only stereo perception consumer and every production caller
   passes `true`, should the `include_constraints: bool` parameter (and any span-only
   `as_field_color` plumbing used exclusively by it) be removed?
5. **Moving BSGS / Schreier–Sims and subgroup extraction into `umol-perm` (Doc 110 Stages 2–4) —
   *completed*:**
   Landed in [110](110-molecular-symmetry-structure-2026-06-11.md) (*Settled `umol-perm` BSGS
   consolidation*): `DynPermutation` unified onto `Vec<u32>`; added `GroupOrder` (replacing
   `AutomorphismGroupOrder`), `PermutationGroupError`, `SimsFilter`, `SchreierTree`,
   `StabilizerChain`, `SubgroupGenerators::{Exact, StabilizerOnly}`, `DynPermutationGroup` (exact
   BSGS + lazy `iter_elements` / `visit_elements`), and unified `representative` orbit queries
   across `umol-perm`, `umol-graph-core`, and `umol-graph-ir`; deleted private Schreier–Sims
   copies from `umol-graph-core` and `umol-graph-ir` while retaining `QuerySymmetryConstraints`,
   `TargetSymmetry`, and `TargetSchreierTree` / `TargetStabilizerChain` search scratch in
   `umol-graph-core`. Exactness (no silent fallback) and lazy BSGS traversal directly support
   `MoleculeAutomorphisms` / `MoleculeIsomorphisms` in
   [270](270-role-matching-reaction-pomsets-2026-12-22.md) §5.3.
6. **Exact orbit computation in `GraphSymmetry`.**
   Given an explicit exactness status from subgroup extraction, should `Molecule::proper_orbit_of`
   and `star_orbit_of` compute orbits once from exact generators when within budget (falling back
   to per-pair `remapping_exists_at` only on budget exhaustion), while preserving `GraphSymmetry`'s
   contract of holding auxiliary search data rather than final query results?
7. **`Molecule` / `ReactionSpan` shared internal machinery and stereo-verifier reconciliation.**
   - How much of the mirrored Schreier–Sims base setup, Full-incidence stereo-record checking, and
     coloring/canonicalization code (`canonicalize_topology`..`canonicalize_full`, `ReactionSpan`'s
     `Full`-only `proper_generators`, and `Molecule::proper_generators`'s redundant `color_level`
     match) should be unified vs. kept separate?
   - Can `molecule::symmetry::remapping_matches_stereo` (`Constitution`, raw equality,
     proper/mirror/changed-coset) and `stereo_record_preserved` (`Full`, normalized equality,
     proper-only) share core frame-transport logic without blurring their raw vs. normalized
     contracts?
8. **Disposition of hardcoded `SUBGROUP_SEARCH_NODE_BUDGET` (`8192`) in `umol-graph-ir/src/ir/symmetry.rs`.**
   `umol_perm::StabilizerChain::subgroup_generators` takes an explicit `node_budget: Option<usize>`
   and returns `SubgroupGenerators::{Exact, StabilizerOnly}`, leaving no hardcoded cutoff in
   `umol-perm`. Inside `umol-graph-ir`, `Molecule::proper_generators` and
   `ReactionSpan::proper_generators` still pass the private constant `SUBGROUP_SEARCH_NODE_BUDGET`
   (`8192`) and discard exactness via `.into_generators()`. When unifying these drivers and wiring
   `MoleculeAutomorphisms` / `GraphSymmetry` orbit queries:
   - Exact consumers must pass `None` (or handle `SubgroupGenerators::StabilizerOnly` explicitly).
   - Should pruning-only symmetry-breaking callers replace the magic constant with an explicit
     config field (paralleling `GraphSymmetryConfig::max_classification_trials`) or keep an
     explicitly documented internal pruning cap?

## Settled direction from [270](270-role-matching-reaction-pomsets-2026-12-22.md) §5.3 (full-molecule automorphisms and isomorphisms)

Three consumers in [270](270-role-matching-reaction-pomsets-2026-12-22.md) (§2.4 tag-preserving
host symmetry $\mathrm{Aut}(G, A) \cap \mathrm{Aut}(G, \Lambda)$, §3.5 pomset equivalence, and §4
equivariant boundary cancellation over $\mathrm{Iso}(U(C'), U(C))$) require a full-molecule
witness symmetry layer complementing raw-form `GraphSymmetry` and localized-bond `GraphView`:

- **Three-layer naming alignment** (parallel to `GraphCorrespondence`/`MoleculeCorrespondence` and
  `GraphComponents`/`ConnectedComponents`/`MoleculeComponents`):
  - `umol-graph-core`: **`GraphAutomorphisms`** *(renaming `AutomorphismGroup`)*
  - `umol-graph-ir` (`GraphView`): **`AtomAutomorphisms`** *(renaming `AtomAutomorphismGroup`)*
  - `umol-graph-ir` (`Molecule`): **`MoleculeAutomorphisms`** (compact BSGS/generator group over
    `MoleculeRemapping`, entity orbits across all eight `Entity` kinds, `HostSymmetry` projection,
    lazy `iter`, omitting `PartialEq` so equality never conflates bases) and
    **`MoleculeIsomorphisms`** (compact `(representative: MoleculeRemapping, automorphisms:
    MoleculeAutomorphisms)` witness set of `framed_eq_under` / `Canonicalize`, lazy `iter`).
    *(Completed in Doc 110: `AutomorphismGroupOrder` is replaced by `umol_perm::GroupOrder`.)*
- **Methods on `Molecule`:** `automorphisms`, `colored_automorphisms`, `isomorphisms`, and
  `colored_isomorphisms`, taking `AutomorphismAlgorithm` and returning
  `Result<MoleculeAutomorphisms, Contradiction>` /
  `Result<Option<MoleculeIsomorphisms>, Contradiction>` (agreeing with `Reframe` /
  `framed_eq_under` on normalized, reframed `Full` molecules — proper symmetries only). The
  `colored_*` forms accept `entity_color: impl Fn(Entity) -> C` (`C: Ord`, no `'static` bound so
  enriched wrappers borrow keys like `Option<&TagsForm>` or `Option<PortId>` without cloning),
  refining built-in molecule colors inside cell refinement rather than replacing them.
- **Relationship to Open Questions 1–4, 6–7 above:** `GraphSymmetry` (raw unnormalized forms,
  `Structure`, chirality/mirror/topicity queries), `include_constraints`, orbit caching, and
  internal verifier deduplication remain open under this document.
