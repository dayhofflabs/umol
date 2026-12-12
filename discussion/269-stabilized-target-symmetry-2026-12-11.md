# 269 — Stabilized and transported target symmetry for multi-step substructure matching

Status: In Progress
Date: 2026-12-11
Relates: [110](110-molecular-symmetry-structure-2026-06-11.md),
[218](218-mutation-witness-2026-08-31.md),
[219](219-path-constraints-2026-09-01.md),
[254](254-edge-colored-automorphisms-2026-11-26.md),
[256](256-subgraph-isomorphism-performance-2026-11-27.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[260](260-graph-symmetry-restructuring-2026-11-30.md),
[266](266-delta-map-span-reverse-entries-2026-12-10.md),
[data types guide](../docs/development/data-types.md),
[integrity guide](../docs/development/integrity.md),
[operations guide](../docs/development/operations.md),
[nomenclature guide](../docs/development/nomenclature.md),
[property tests guide](../docs/development/property-tests.md),
[Python API guide](../docs/development/python-api.md)

## 1. Motivation and mathematical background

Multi-step reaction-template and pomset execution (e.g. `experimental/template`) repeatedly matches
rule patterns against an initial host molecule $H_0$ and derived intermediate causal states
$M_1, M_2, \dots, M_d$ produced by earlier steps. When $H_0$ contains multiple identical
disconnected components (such as `8 × NADPH + 8 × H+` or `4 × SAM` in a biochemical reaction) or
symmetric internal sites (such as `HO-CH2-CH2-OH` or `PO3²⁻`), enumerating all unreduced matches
at every step causes $k!$ / $\prod m_i!$ combinatorial blowup across all pomset topologies:

- **Sequential chains with `:same` links** (e.g. `k` sequential modifications on one substrate each
  consuming one copy of a cofactor): intermediate states differ in the substrate, so caching or
  quotienting only whole intermediate molecules fails to collapse the $k!$ cofactor assignments
  whenever cross-step `:same` links keep steps coupled.
- **Concurrent multi-molecule combinations** (e.g. `k` identical pairs of steps acting on `k`
  identical copies of two distinct cofactors): produces $k!$ redundant bijections between the two
  cofactor pools.
- **Diamonds, N-graphs, and nested pomsets** mixing concurrent and sequential steps.

### Why full intermediate host symmetry is unsound for whole-span provenance

Reducing step $k$'s substructure search by the **full** automorphism group $\mathrm{Aut}(M_k)$ of
intermediate state $M_k$ is **unsound** when distinct reactant molecules converge to isomorphic
intermediates. For example, starting from `1-propanol + 2-propanol`:

1. Step 1 dehydrates `1-propanol` and `2-propanol` to two identical copies of `propene`.
2. Step 2 hydrogenates one `propene` to `propane`.

In $M_1 = \{\text{propene}_A, \text{propene}_B\}$, $\mathrm{Aut}(M_1)$ swaps $\text{propene}_A$
and $\text{propene}_B$, collapsing Step 2 to a single match — which silently drops one of the two
distinct net reaction spans (`1-propanol → propane, 2-propanol → propene` vs.
`1-propanol → propene, 2-propanol → propane`).

### Exact solution: pointwise-stabilized initial host symmetry transported along $H_0 \rightharpoonup M_k$

Let $G_0 = \mathrm{Aut}(H_0)$ be the proper stereo-preserving automorphism group of the initial
host $H_0$. Suppose steps $0 \dots k-1$ have touched or read a set of initial host atoms
$T_{<k} \subseteq V(H_0)$ (every atom of $H_0$ matched in the LHS of any prior step, including
removed, modified, bond/overlay-incident, and read-only spectator atoms).

1. **Pointwise stabilization:** Form the subgroup fixing every prior-touched atom:
   $$G_k = \mathrm{Stab}_{G_0}(T_{<k}) = \{ \sigma \in G_0 \mid \forall v \in T_{<k},\ \sigma(v) = v \}.$$
   Every $\sigma \in G_k$ fixes the entire edited and read region pointwise and permutes only
   completely untouched atoms (and untouched components) of $H_0$.
2. **Transport across $c_k : H_0 \rightharpoonup M_k$:** Every atom moved by $G_k$ is untouched
   by steps $0 \dots k-1$, so it survives unaltered in $M_k$ via the partial correspondence
   $c_k : H_0 \rightharpoonup M_k$. Conjugating $G_k$ along $c_k$ and extending by identity on
   every unmatched (newly added) entity of $M_k$ produces
   $$\hat{G}_k = c_k \circ G_k \circ c_k^{-1} \le \mathrm{Aut}(M_k).$$
   Every $(\sigma, \hat{\sigma}) \in G_k \cong \hat{G}_k$ is a **whole-span automorphism** of
   $H_0 \to M_k$ (fixing all prior edits, reads, and newly created atoms pointwise).
3. **Substructure matching modulo $\hat{G}_k$:** Matching step $k$'s pattern on $M_k$ with host
   symmetry reduced by $\hat{G}_k$ (and pattern-symmetry reduction **disabled**) emits exact
   $\hat{G}_k$-orbit representatives inside subgraph isomorphism search:
   - collapses $k!$ identical-cofactor permutations to 1 branch at every depth across all pomset
     topologies (sequences with `:same`, multi-molecule combinations, diamonds, N-graphs, nested
     pomsets),
   - collapses intra-component symmetries on untouched symmetric sites and automatically breaks
     them once one site is touched (so the remaining sites remain reachable on subsequent steps),
   - preserves **100% exact provenance** on convergent intermediates (since both `1-propanol` and
     `2-propanol` were touched in Step 1, $G_1$ fixes both resulting propenes and never conflates
     their ancestries).

### Scope boundaries

- **In scope:**
  - `umol-graph-core`: rename `TargetSymmetry::none` and `QuerySymmetryConstraints::none` to
    `trivial`; remove the panicking target-symmetry node-count assertion in `PreparedSubgraphQuery`
    to align with the provenance contract in `docs/development/data-types.md`; add
    `TargetSymmetry::{stabilize, map, restrict}`, `TargetSymmetryMapError`, and
    `TargetSymmetryRestrictError`.
  - `umol-graph-ir`: add strategy-independent `HostSymmetry` and `HostSymmetryMapError`;
    consolidate `PreparedSubstructureHost`'s immutable data and caches into a single `Arc` for true
    `O(1)` cloning and collapse its dual symmetry caches into one `OnceLock<HostSymmetry>` per
    `AutomorphismAlgorithm`; add
    `PreparedSubstructureHost::{symmetry, trivial_symmetry, with_symmetry}` so every existing
    `PreparedSubstructurePattern::*_in_host` and `Reaction` / `PreparedReaction` `*_to_host` method
    consumes explicit host symmetry directly with zero new pattern methods.
  - Unit and property tests across both crates, plus normative documentation updates in
    `docs/development/data-types.md` and `docs/development/operations.md`.
- **Out of scope:**
  - `umol-py` bindings (no concrete Python use case; `TargetSymmetry`, `visit_*` visitors, and
    `Delta::map` are Rust-only per `docs/development/python-api.md`).
  - Changes to `SubstructureMatchConfig` (coordinated with
    [259](259-algorithm-config-policy-2026-11-29.md)) or `GraphSymmetry` / `umol-perm` BSGS
    consolidation (owned by [260](260-graph-symmetry-restructuring-2026-11-30.md)).
  - Public `TargetSymmetry::is_fixed`, `*_with_scratch` stabilization variants, atom-orbit queries
    on `HostSymmetry`, `HostSymmetry::restrict`, and atom-only `Correspondence<AtomId>` mapping
    (no demonstrated consumer or measured bottleneck).

---

## 2. Settled design

### 2.1 `umol-graph-core` (`TargetSymmetry`, `QuerySymmetryConstraints`, `PreparedSubgraphQuery`)

`PreparedSubgraphQuery::visit_matches` (and `has_match` / `first_match` / `count_matches`) already
accepts an arbitrary caller-supplied `Option<&TargetSymmetry>` and runs exact Schreier–Sims
stabilizer-chain pruning across all four `SubgraphIsomorphismAlgorithm` variants (`Vf2Rdkit`,
`RayKirsch`, `BitsetRi`, `Glasgow`) with both trivial and non-trivial `QuerySymmetryConstraints`
([256](256-subgraph-isomorphism-performance-2026-11-27.md)).

#### Public Rust signatures (`umol-graph-core/src/algorithms/subgraph_isomorphism/{symmetry,prepared}.rs`)

Re-exported from `umol_graph_core::algorithms::subgraph_isomorphism` and `umol_graph_core`:

```rust
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TargetSymmetryMapError {
    DomainMismatch { expected: usize, actual: usize },
    UnmatchedMovedNode { node: NodeId },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TargetSymmetryRestrictError {
    DomainMismatch { expected: usize, actual: usize },
    SplitOrbit { representative: NodeId },
}

impl QuerySymmetryConstraints {
    pub fn trivial(node_count: usize) -> Self; // renamed from `none`
}

impl TargetSymmetry {
    pub fn trivial(node_count: usize) -> Self; // renamed from `none`
    pub fn stabilize(&self, fixed: &[NodeId]) -> Option<Self>;
    pub fn map(
        &self,
        correspondence: &Correspondence<NodeId>,
    ) -> Result<Self, TargetSymmetryMapError>;
    pub fn restrict(
        &self,
        correspondence: &Correspondence<NodeId>,
    ) -> Result<Self, TargetSymmetryRestrictError>;
}
```

#### Semantics, invariants, and provenance contract

1. **Trivial symmetry naming:** Both `QuerySymmetryConstraints::none` and `TargetSymmetry::none`
   are renamed to `trivial` (`{1}` is the trivial subgroup, matching `is_trivial()` and
   `AutomorphismGenerators::trivial`).
2. **Provenance contract on `PreparedSubgraphQuery`:**
   - Remove the panicking `assert_eq!(ts.node_count(), target.node_count(), ...)` in
     `solve_prepared` across all four engines (`bitset_ri`, `glasgow`, `vf2_rdkit`, `ray_kirsch`)
     and remove the `# Panics` clauses on `PreparedSubgraphQuery::{visit_matches, has_match,
     first_match, count_matches}`.
   - Replace with a local guard: `let target_sym = target_sym.filter(|ts| ts.node_count() ==
     target.node_count());`.
   - Consistent with `docs/development/data-types.md` §Provenance (`GraphSymmetry`, `RingSet`,
     `ConnectedComponents`, `Undo`): `target_symmetry` must describe `target` for meaningful orbit
     reduction; pairing mismatched target symmetry with a different target never panics and has no
     specified semantic result (mismatched node count degrades safely to unreduced matching).
3. **Ownership:** `stabilize`, `map`, and `restrict` all borrow `&self` (and `map` / `restrict`
   borrow `&Correspondence<NodeId>`), keeping the source group reusable across DFS branches without
   forced cloning (`docs/development/data-types.md` §Operation ownership, matching `umol-graph-core`
   `RelationSet::map`).
4. **Exact pointwise stabilizer (`stabilize`):**
   - Panic-free contextual bounds check: validates `node.index() < self.node_count()` for every
     entry in `fixed` unconditionally — returning `None` on any out-of-bounds `NodeId` even when
     `self.is_trivial()`. Single failure cause uses `Option<Self>` with no `try_` prefix and no
     panicking counterpart (`docs/development/data-types.md`, `docs/development/nomenclature.md`).
   - Order-independent and duplicate-tolerant: permuting or repeating entries in `fixed` produces
     the exact same orbit partition, `orbit_count`, fixed-point set, and generated subgroup.
   - Exactness: for any graph $G$, coloring, and subset $F \subseteq V(G)$,
     `TargetSymmetry::from_graph(G, ...).stabilize(&F)` produces the exact same orbit partition,
     `orbit_count`, and generated subgroup as `TargetSymmetry::from_graph` on $G$ with each vertex
     in $F$ assigned a distinct unique color.
   - Fast paths:
     - Trivial group or all `fixed` vertices already fixed (checked via `TargetGeneratorMasks`'s
       `moved` bitset) → `Some(self.clone())`.
     - Isolated involution whose support is disjoint from all other active generators → drop that
       generator directly without BFS or `SimsFilter`.
     - General case → reuse existing `stabilize_point_indexed_scratch` + `SimsFilter` +
       `compute_orbits` in `symmetry.rs`, reusing scratch vectors across `fixed`.
   - When the generator set empties, return `Some(Self::trivial(self.node_count))`.
5. **Faithful correspondence transport (`map`):**
   - Uses the repository's standard correspondence-transport verb `map` (matching `RelationSet::map`,
     `Delta::map`, `Constraint::map`, `StereoLigand::map`, and all overlay stores, without `try_`
     because there is no asserted panicking counterpart).
   - Panic-free checked `Result<Self, TargetSymmetryMapError>` (two distinct caller-actionable
     failure causes).
   - Domain check first (even when `self.is_trivial()`): if
     `correspondence.left_count() != self.node_count()`, return
     `Err(TargetSymmetryMapError::DomainMismatch { expected: self.node_count(), actual: correspondence.left_count() })`.
   - Trivial fast path: if `self.is_trivial()`, return `Ok(Self::trivial(correspondence.right_count()))`,
     even if all left nodes are unmatched.
   - Moved-vertex check: build a dense `left_to_right` lookup from `correspondence.matched_pairs()`,
     then scan `0..self.node_count()` in ascending order. For the smallest moved node `v` with no
     right image, return `Err(TargetSymmetryMapError::UnmatchedMovedNode { node: NodeId(v as u32) })`.
   - Conjugation: for each generator `g`, define `g'` on `0..right_count` as identity everywhere
     except `g'[c(v)] = c(g[v])` for every matched `v` with `g[v] != v`. Because `g` is a bijection
     on `0..node_count` (`g[v] != v` implies `g[v]` is also moved, hence matched) and `c` is a valid
     partial bijection, `g'` is guaranteed to be a bijection on `0..right_count` fixing all
     unmatched right nodes and all matched fixed nodes.
   - Re-filter conjugated generators through `SimsFilter::new(right_count)` in destination index
     order, recompute minimum-`NodeId` orbits via `compute_orbits`, and build via
     `from_orbits_and_generators`.
6. **Invariant-domain restriction (`restrict`):**
   - Complements `map` using the same `&Correspondence<NodeId>` carrier and shared conjugation
     kernel: whereas `map` requires $\mathrm{supp}(G) \subseteq \mathrm{dom}(c)$ (faithful
     push-forward $G \cong \hat{G}$, guaranteeing every resulting symmetry lifts by identity outside
     $\mathrm{dom}(c)$ — essential when a coupled symmetry like $(0\ 1)(2\ 3)$ must not be
     silently projected onto $\{0, 1\}$ if $\{2, 3\}$ was touched), `restrict` requires only that
     $\mathrm{dom}(c)$ be $G$-invariant (a union of orbits), projecting $G \twoheadrightarrow
     c \circ G|_{\mathrm{dom}(c)} \circ c^{-1}$ and dropping orbits wholly outside $\mathrm{dom}(c)$.
   - Panic-free checked `Result<Self, TargetSymmetryRestrictError>` (two distinct failure causes, no
     `try_` prefix):
     - Domain check first (even when `self.is_trivial()`): if
       `correspondence.left_count() != self.node_count()`, return
       `Err(TargetSymmetryRestrictError::DomainMismatch { expected: self.node_count(), actual: correspondence.left_count() })`.
     - Trivial fast path: every singleton orbit is trivially contained or disjoint, so return
       `Ok(Self::trivial(correspondence.right_count()))`.
     - $O(n)$, basis-invariant orbit-invariance check: scan `v` in `0..self.node_count()` checking
       `left_to_right[v].is_some() != left_to_right[self.orbits[v].index()].is_some()`. Track the
       minimum `self.orbits[v]` across any mismatches; if any exists, return
       `Err(TargetSymmetryRestrictError::SplitOrbit { representative })`. Because `self.orbits` is
       canonical, the check and reported `representative` are strictly invariant across generating
       bases and `AutomorphismAlgorithm` variants.
   - Conjugation: shares the exact same matched-pair conjugation + `SimsFilter` + `compute_orbits`
     kernel as `map` (generators acting solely outside $\mathrm{dom}(c)$ project to identity and are
     dropped by `SimsFilter`).
   - Eliminates lockstep dual-`TargetSymmetry` workarounds in higher layers (such as `HostSymmetry`
     projecting constitutional symmetry to the atom domain or restricting symmetry to an extracted
     invariant component/subgraph).
7. **Witness contract:**
   - `map` and `restrict` enforce structural/domain safety (domain count, valid bijections,
     moved-node coverage or orbit invariance), NOT edge preservation against a destination `Graph`.
   - Automorphism validity of the resulting subgroup on the destination graph remains the caller's
     obligation (guaranteed when all edited/removed/read vertices were stabilized prior to `map`,
     or when restricting to an invariant induced subgraph). Callers requiring edge-checked external
     generators on a concrete graph continue to use `TargetSymmetry::try_from_generators`.

### 2.2 `umol-graph-ir` (`HostSymmetry`, `PreparedSubstructureHost`)

`Molecule::proper_generators(DescriptionLevel::Structure, IncidenceLevel::Topology, alg)` already
runs the exact same automorphism search as `IncidenceLevel::Constitution` and takes its
`0..atom_count` prefix projection (and the two domains are identical whenever a molecule has no
constitutional overlays). Therefore host symmetry is an intrinsic constitutional property of the
host molecule — **not** strategy-dependent on `SubstructureMatchAlgorithm` — and attaches directly
to `PreparedSubstructureHost` via `with_symmetry(self, symmetry: HostSymmetry) -> Self` (matching
`PreparedSubgraphQuery::with_symmetry` and `StereoAtomView::with_symmetry`).

#### Public Rust signatures (`umol-graph-ir/src/ir/substructure/{symmetry.rs, prepared.rs}`)

Re-exported from `umol_graph_ir::ir::substructure` and `umol_graph_ir::ir`:

```rust
#[derive(Clone, Debug)]
pub struct HostSymmetry { /* Arc<HostSymmetryInner> */ }

#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum HostSymmetryMapError {
    DomainMismatch {
        kind: EntityKind,
        expected: usize,
        actual: usize,
    },
    UnmatchedMovedEntity {
        entity: Entity,
    },
}

impl PreparedSubstructureHost {
    pub fn symmetry(&self, automorphism_algorithm: AutomorphismAlgorithm) -> HostSymmetry;
    pub fn trivial_symmetry(&self) -> HostSymmetry;
    pub fn with_symmetry(self, symmetry: HostSymmetry) -> Self;
}

impl HostSymmetry {
    pub fn atom_count(&self) -> usize;
    pub fn is_trivial(&self) -> bool;
    pub fn stabilize(&self, fixed: &[AtomId]) -> Option<Self>;
    pub fn map(
        &self,
        correspondence: &MoleculeCorrespondence,
    ) -> Result<Self, HostSymmetryMapError>;
}
```

No new methods are added to `PreparedSubstructurePattern`, `Reaction`, or `PreparedReaction`: every
existing `*_in_host` and `*_to_host` method reads the host's attached symmetry automatically.

#### Stored representation, cache simplification, and semantics

1. **Strategy-independent, operation-issued carrier (`HostSymmetry`):**
   - Separate from `GraphSymmetry` (which operates at `DescriptionLevel::Constitution` with
     `include_constraints: bool` and exact decision search for chirality/stereo readings, and whose
     restructuring is tracked in [260](260-graph-symmetry-restructuring-2026-11-30.md)).
   - Has **no public constructors**, following every other operation-issued analysis carrier in
     `umol-graph-ir` (`GraphSymmetry`, `RingSet`, `ConnectedComponents`, `AtomAutomorphismGroup`).
     Issued exclusively by `PreparedSubstructureHost::{symmetry, trivial_symmetry}` and derived via
     `HostSymmetry::{stabilize, map}`.
   - Uses `trivial_symmetry` (not `none`) to construct the identity subgroup `{1}`, matching the
     mathematical group term and `is_trivial()`.
   - Deliberately omits `PartialEq` (matching `TargetSymmetry`, so equality never conflates
     generating bases).
   - Wraps `Arc<HostSymmetryInner>` (`O(1)` `Clone`, `Send + Sync`) storing:
     - `counts: [usize; 5]` for `[Atom, DativeBond, AromaticSystem, MulticenterBond,
       NoncovalentBond]`,
     - `constitution: TargetSymmetry` over `0..sum(counts)` aligned with
       `IncidenceGraph(IncidenceLevel::Constitution)`,
     - `atom: OnceLock<TargetSymmetry>` lazily populated via `constitution.restrict(&atom_corr)`
       **only** when `constitution.node_count() > counts[0]`, `!constitution.is_trivial()`, and a
       `GraphAndOverlays` pattern matches with it.
     - When `constitution.node_count() == counts[0]` (no constitutional overlays), `GraphAndOverlays`
       borrows `&self.0.constitution` directly with zero allocation and zero extra work.
2. **`O(1)` host cloning and unified lazy cache (`PreparedSubstructureHost`):**
   - Move `PreparedSubstructureHost`'s immutable host snapshot, bitsets, summary masks, and
     `HostCaches` into `Arc<PreparedSubstructureHostInner>`, paired with
     `symmetry_override: Option<HostSymmetry>`. This makes `PreparedSubstructureHost::clone()` and
     `host.clone().with_symmetry(sym)` genuinely `O(1)` (matching its existing rustdoc contract).
   - Replaces the previous `HostSymmetryCache` (which kept two separate `OnceLock<TargetSymmetry>`
     fields, `atom_symmetry` and `incidence_symmetry`, running `proper_generators` twice when both
     strategies matched the same host) with a single `OnceLock<HostSymmetry>` per
     `AutomorphismAlgorithm` (`symmetry_trail_ir`, `symmetry_nauty`) inside `HostCaches`.
   - `PreparedSubstructureHost::symmetry(&self, automorphism_algorithm)` returns the attached
     `symmetry_override` if set (without populating any lazy cache), or an `O(1)` clone of the
     cached full `HostSymmetry`, computing `proper_generators(DescriptionLevel::Structure,
     IncidenceLevel::Constitution, automorphism_algorithm)` at most once per `(host,
     AutomorphismAlgorithm)` across `GraphAndOverlays`, `Incidence`, and explicit `host.symmetry`
     calls, without populating `self.inner.caches.incidence` (`PreparedIncidenceHost`).
   - `PreparedSubstructureHost::trivial_symmetry(&self)` constructs trivial `HostSymmetry` directly
     from `self`'s constitution counts without populating any lazy cache.
3. **Strict atom-bounds pointwise stabilization:**
   - `HostSymmetry::stabilize(&self, fixed: &[AtomId]) -> Option<Self>` checks
     `atom.index() < self.atom_count()` for every entry in `fixed` unconditionally — returning
     `None` on any out-of-bounds `AtomId` even when `self.is_trivial()`, and strictly rejecting
     overlay pseudonode indices (`atom_count..constitution_node_count`).
   - Delegates once to `self.0.constitution.stabilize(&nodes)`; order-independent and
     duplicate-tolerant; preserves `counts` and leaves the lazy `atom` restriction empty.
   - Atom-only stabilization suffices for constitutional symmetry: under `Molecule` tier-1
     integrity (`umol-graph-ir/src/ir/molecule/integrity.rs`), every non-empty constitutional
     overlay has a unique atom-incidence + role key (`DativeBond` has unique `(acceptor, donor
     multiset)` with distinct donor/acceptor edge colors; `AromaticSystem` is atom-disjoint;
     `MulticenterBond` has unique participant set; `NoncovalentBond` has unique unordered atom
     pair). The sole degenerate case — multiple empty (`atoms: []`) `AromaticSystem` entries —
     has zero incident atoms; removing a moved one is rejected deterministically by `map`.
4. **Uniform correspondence transport (`map`):**
   - `HostSymmetry::map(&self, correspondence: &MoleculeCorrespondence)` uses the repository's
     standard correspondence-transport verb (matching `Delta::map`, `Constraint::map`, and overlay
     `map`) and accepts the standard `umol-graph-ir` transport carrier
     (`ReactionSpan::correspondence()`, `Molecule::tracked_apply`, `Molecule::tracked_apply_at`,
     `MoleculeCorrespondence::induce`).
   - Checks left-domain counts first across all five constitutional entity kinds in entity-kind
     order (`Atom`, `DativeBond`, `AromaticSystem`, `MulticenterBond`, `NoncovalentBond`). First
     mismatch returns `Err(HostSymmetryMapError::DomainMismatch { kind, expected, actual })` even
     when `self.is_trivial()`.
   - Trivial fast path: returns trivial `HostSymmetry` over the correspondence's right counts.
   - Non-trivial case: assembles a single `Correspondence<NodeId>` across the five constitution
     blocks (strictly sorted by left `NodeId`) and delegates once to
     `self.0.constitution.map(&combined)`, decoding any `UnmatchedMovedNode { node }` back through
     the source block offsets to `UnmatchedMovedEntity { entity }`.
5. **Explicit host symmetry on `PreparedSubstructureHost` (`with_symmetry`):**
   - `PreparedSubstructureHost::with_symmetry(mut self, symmetry: HostSymmetry) -> Self` attaches
     `symmetry` as this prepared host's effective host symmetry without mutating the shared
     `Arc<PreparedSubstructureHostInner>` or populating any lazy cache (following the repo-wide
     consuming `with_*(self, ...) -> Self` convention; `host.clone().with_symmetry(sym)` is `O(1)`).
   - Clean, orthogonal interaction with `SubstructureMatchConfig`:
     - When `config.reduce_host_symmetry` is `true`, matching reduces host symmetry using the
       attached `HostSymmetry` (full `Aut(host)` by default, stabilized/transported subgroup via
       `with_symmetry(sym)`, or unreduced via `with_symmetry(host.trivial_symmetry())`), while
       independently honoring `config.reduce_pattern_symmetry` (`false` or `true`).
     - When `config.reduce_host_symmetry` is `false`, host symmetry reduction remains disabled (no
       hidden override of the pattern's config).
   - Works automatically across every existing `PreparedSubstructurePattern::*_in_host` method
     (`visit_matches_in_host`, `visit_embeddings_in_host`, `matches_in_host`, `has_match_in_host`,
     `first_match_in_host`, `count_matches_in_host`) and every `Reaction` / `PreparedReaction`
     `*_to_host` method.
   - Provenance contract (`docs/development/data-types.md` §Provenance): `with_symmetry` is
     infallible and never panics. `symmetry` must describe `self.molecule()` (or a valid subgroup of
     its proper symmetries) for meaningful orbit reduction; pairing mismatched `HostSymmetry` with a
     different host never panics and has no specified semantic result (local domain-count guards in
     `atom_symmetry` and `incidence_symmetry` degrade mismatched domains safely to unreduced
     matching).
   - Identical match-orbit semantics across `GraphAndOverlays` and `Incidence` using the exact same
     `HostSymmetry` instance, across all four `SubgraphIsomorphismAlgorithm`s (`Vf2Rdkit`,
     `RayKirsch`, `BitsetRi`, `Glasgow`), and across both `AutomorphismAlgorithm`s (`TrailIr`,
     `Nauty`), including all six overlay kinds and molecule-level `Path` constraints.

### 2.3 Cross-crate, language, test, and documentation consequences

- **`umol-graph-core`:** Adds `TargetSymmetry::{stabilize, map, restrict}`,
  `TargetSymmetryMapError`, and `TargetSymmetryRestrictError` (re-exported from
  `algorithms::subgraph_isomorphism` and crate root); renames `QuerySymmetryConstraints::none` and
  `TargetSymmetry::none` to `trivial` (8 internal call sites); replaces the panicking
  target-symmetry node-count assertion in `PreparedSubgraphQuery` across all four engines with a
  panic-free provenance guard.
- **`umol-graph-ir`:** Adds `ir/substructure/symmetry.rs` (`HostSymmetry`, `HostSymmetryMapError`,
  re-exported from `ir::substructure` and `ir`); consolidates `PreparedSubstructureHost`'s
  immutable host payload and caches into one `Arc`, collapses `HostSymmetryCache` into
  `OnceLock<HostSymmetry>` per `AutomorphismAlgorithm`, and adds
  `PreparedSubstructureHost::{symmetry, trivial_symmetry, with_symmetry}`. Zero new methods on
  `PreparedSubstructurePattern`, `Reaction`, or `PreparedReaction`.
- **`umol-py`:** Unchanged (Rust-only; no concrete Python use case per
  `docs/development/python-api.md`).
- **Tests:** All new unit tests follow the `test-writing` skill (`#[rstest]`, `#[case]` tables,
  source-order placement, exact assertions); property tests in
  `umol-graph-core/tests/property/subgraph_isomorphism.rs` and
  `umol-graph-ir/tests/property/substructure.rs` follow `docs/development/property-tests.md`.
- **Living guides:** `docs/development/data-types.md` records `TargetSymmetry::{trivial,
  stabilize, map, restrict}`, `PreparedSubgraphQuery` provenance, `HostSymmetry`, and
  `PreparedSubstructureHost::with_symmetry`; `docs/development/operations.md` updates §Substructure
  matching with explicit host-symmetry reduction and its provenance contract.

### 2.4 Rejected alternatives

- **Coined method verb `transport` instead of `map`:** Across `umol-graph-core` and
  `umol-graph-ir`, 35+ correspondence-transport methods (`RelationSet::map`, `Delta::map`,
  `Constraint::map`, `StereoLigand::map`, and all six overlay stores) use `map(&correspondence)`;
  `transport` is the prose concept in `docs/development/data-types.md` and has zero `pub fn
  transport` precedents in the repository.
- **Pattern-side `PreparedSubstructurePattern::visit_matches_in_host_with_symmetry`:** Stacks two
  suffixes (`_in_host` + `_with_symmetry`) into a 34-character method name, forces callers to either
  miss or duplicate all six `*_in_host` and eight `Reaction`/`PreparedReaction` `*_to_host`
  methods, and creates a config contradiction when `reduce_host_symmetry` is `false`. Once
  `HostSymmetry` is strategy-independent and `PreparedSubstructureHost` shares its immutable state
  via `Arc`, `host.with_symmetry(sym)` is `O(1)`, matches the repo-wide `with_symmetry(self, ...)
  -> Self` idiom, and works uniformly across all host-accepting match and reaction APIs.
- **`TargetSymmetry::restrict_prefix(usize)` or `restrict(&[NodeId])`:** `Graph` has no concept
  of a vertex prefix (`0..atom_count` is an `IncidenceGraph` layout convention in `umol-graph-ir`),
  and `&[NodeId]` reinvents reindexing and uniqueness validation already provided by
  `Correspondence<NodeId>`. Taking `&Correspondence<NodeId>` in `TargetSymmetry::restrict` keeps the
  primitive domain-independent, shares the conjugation kernel with `map`, and avoids lockstep
  dual-`TargetSymmetry` workarounds in `HostSymmetry`.
- **Strategy-tagged `HostSymmetry` (`match_algorithm` parameter + `StrategyMismatch`):** Unnecessary
  because `DescriptionLevel::Structure` proper automorphisms at `Topology` are already the
  `0..atom_count` restriction of `Constitution` automorphisms. Tagging `HostSymmetry` with
  `SubstructureMatchAlgorithm` leaks matcher strategy into a host symmetry object, prevents
  attaching `HostSymmetry` to strategy-independent `PreparedSubstructureHost`, and splits
  `HostCaches` into duplicate automorphism searches.
- **`HostSymmetryMatchError` / `Result<ControlFlow<B>, HostSymmetryMatchError>` and panicking on
  `TargetSymmetry` node-count mismatch:** Violates `docs/development/data-types.md` §Provenance
  ("do not add validation merely to defend against swapping an opaque, provenance-bound result into
  a different operation history"; mismatched auxiliary data must not panic and has no specified
  semantic result, matching `GraphSymmetry`, `RingSet`, `ConnectedComponents`, and `Undo`).
- **Combining `TargetSymmetryMapError` and `HostSymmetryMapError`:** Kept separate across the crate
  boundary so `umol-graph-core` carries `NodeId` and `umol-graph-ir` carries typed
  `EntityKind` / `Entity` without leaking `NodeId` into IR errors or adding dummy type parameters.
- **Public `TargetSymmetry::is_fixed` or `*_with_scratch` stabilization:** No demonstrated consumer
  for `is_fixed` (the `moved` bitmask stays private), and no benchmark establishing per-call
  allocation as a bottleneck in `stabilize` (`docs/development/nomenclature.md` §Scratch).
- **Panicking on out-of-bounds `stabilize`:** Inputs `&[NodeId]` / `&[AtomId]` are open carriers,
  so out-of-bounds checks return `None` unconditionally (`docs/development/data-types.md`).
- **`Option<Self>` for `map`:** Conflates domain-count wiring bugs (`DomainMismatch`) with
  expected removal of a moved entity (`UnmatchedMovedNode` / `UnmatchedMovedEntity`, on which
  callers such as `umol-template` fall back to trivial symmetry).
- **Keeping `TargetSymmetry::none` / `QuerySymmetryConstraints::none`:** `{1}` is the `trivial`
  subgroup, matching `is_trivial()` and `AutomorphismGenerators::trivial`; backward compatibility is
  not enforced and all 8 existing call sites are internal to `umol-graph-core`.
- **Associated constructors on `HostSymmetry` (`from_host`, `trivial`):** Breaks `umol-graph-ir`'s
  uniform pattern where operation-issued analysis carriers (`GraphSymmetry`, `RingSet`,
  `ConnectedComponents`, `AtomAutomorphismGroup`) have no public constructors and are issued by
  methods on their owning object (`PreparedSubstructureHost`).
- **Reusing `GraphSymmetry` or blocking on Doc 260:** `GraphSymmetry` operates at
  `DescriptionLevel::Constitution` with `include_constraints: bool` and exact decision search;
  `PreparedSubstructureHost` already separated from it in Doc 219 `S1a`.
- **Host-side `*View` wrapper or `*Options` struct:** Passing a `*View` violates `nomenclature.md`
  ("Views are receivers, never arguments"); introducing `*Options` coins a new suffix for one
  argument.
- **Atom-orbit queries on `HostSymmetry` or `GraphAndOverlays`-only
  `transport_atoms(&Correspondence<AtomId>)`:** Symmetry-only additions or strategy-restricted seams
  without a demonstrated consumer or measured bottleneck; callers with `Correspondence<AtomId>`
  invoke `MoleculeCorrespondence::induce` once per DFS step.
- **`umol-py` bindings:** No concrete Python use case (`docs/development/python-api.md`).

---

## 3. Data-type contract sheets

### `TargetSymmetry` (`umol-graph-core`, extended)

```text
Type and role:
  Subgraph-isomorphism target symmetry carrier over `0..node_count`, storing minimum-NodeId orbits,
  orbit-representative bitmasks, and a compact Sims-filtered generating set for Schreier--Sims
  stabilizer-chain pruning.
Open carrier or operation-issued value:
  Operation-issued or generator-validated value (no arbitrary-parts constructor; derived from
  `trivial`, `from_graph*`, `from_automorphism_group`, checked `try_from_generators`, `stabilize`,
  `map`, or `restrict`).
Intrinsic representation invariants:
  `orbits.len() == node_count`; `orbit_count` equals the number of distinct values in `orbits`;
  every generator is a non-identity bijection on `0..node_count`; `orbit_reps_*` and `gen_masks`
  match `orbits` and `generators`; `is_trivial() == (orbit_count == node_count) ==
  generators.is_empty()`.
Contextual properties and supplied context:
  - `stabilize(&self, fixed)`: every `NodeId` in `fixed` must satisfy `node.index() < node_count`.
  - `map(&self, correspondence)`: `correspondence.left_count() == node_count`, and every moved
    node of `self` must be matched on the left of `correspondence`.
  - `restrict(&self, correspondence)`: `correspondence.left_count() == node_count`, and the matched
    left domain of `correspondence` must be a union of orbits of `self` (`G`-invariant).
  - Matching (`PreparedSubgraphQuery::*`): `target_symmetry` must describe `target` for meaningful
    orbit reduction (caller obligation after `map` / `restrict`).
Semantic predicates and validators:
  `is_trivial()`, `orbit_count()`, `orbit_of(node)`, `same_orbit(a, b)`,
  `is_orbit_representative(node)`. Edge preservation on an external graph is validated only by
  `try_from_generators`.
Public constructors:
  `trivial` (renamed from `none`), `from_graph`, `from_graph_with_scratch`,
  `from_automorphism_group`, `try_from_generators`.
Conversions and preserved information:
  None added.
Explicit transformations:
  - `stabilize(&self, fixed: &[NodeId]) -> Option<Self>`: exact pointwise stabilizer fixing all
    nodes in `fixed`.
  - `map(&self, correspondence: &Correspondence<NodeId>)
    -> Result<Self, TargetSymmetryMapError>`: faithful conjugation of every generator by
    `correspondence`, extending by identity on unmatched right nodes.
  - `restrict(&self, correspondence: &Correspondence<NodeId>)
    -> Result<Self, TargetSymmetryRestrictError>`: restricts the group action to the `G`-invariant
    matched left domain of `correspondence` and conjugates it onto `0..right_count`, dropping orbits
    wholly outside the matched left domain and fixing unmatched right nodes.
First public consumer requiring each contextual property:
  - `stabilize` validates all `NodeId` bounds unconditionally before any fast path.
  - `map` validates `left_count` before the trivial fast path and validates all moved nodes are
    matched before conjugation.
  - `restrict` validates `left_count` before the trivial fast path and verifies orbit invariance of
    the matched left domain before conjugation.
  - `PreparedSubgraphQuery::{visit_matches, has_match, first_match, count_matches}` guards against
    mismatched `node_count` locally (degrading safely to unreduced matching, never panicking).
Failure, absence, and panic behavior:
  - `stabilize`: panic-free; returns `None` if any `node.index() >= self.node_count()` (even when
    `self.is_trivial()`).
  - `map`: panic-free; returns `Err(TargetSymmetryMapError::DomainMismatch { expected, actual })`
    on `left_count != node_count`, or `Err(TargetSymmetryMapError::UnmatchedMovedNode { node })`
    for the smallest moved node unmatched on the left.
  - `restrict`: panic-free; returns `Err(TargetSymmetryRestrictError::DomainMismatch { expected,
    actual })` on `left_count != node_count`, or `Err(TargetSymmetryRestrictError::SplitOrbit {
    representative })` for the smallest orbit representative whose orbit splits across matched and
    unmatched left nodes.
  - `PreparedSubgraphQuery::*`: panic-free on mismatched `target_symmetry` (no specified semantic
    result).
  - Existing indexing queries (`orbit_of`, `same_orbit`, `is_orbit_representative`) retain their
    documented out-of-bounds panic contracts.
Algebraic, preservation, or roundtrip properties:
  - `stabilize`: order-independent and duplicate-tolerant; exact orbit and subgroup equivalence
    with colored `from_graph` assigning distinct unique colors to `fixed`; idempotent and
    composable (`s.stabilize(a)?.stabilize(b)?` has the same orbits and generated subgroup as
    `s.stabilize(a ∪ b)?`).
  - `map`: identity correspondence preserves orbits and generated subgroup; composes with
    `Correspondence::compose` when intermediate moved nodes are matched; preserves group order and
    orbit structure on the matched image while fixing all unmatched right nodes.
  - `restrict`: agrees identically with `map` whenever `map` succeeds; composes with
    `Correspondence::compose` on nested invariant domains; commutes with `stabilize` on matched
    left vertices; preserves induced orbits on matched vertices while fixing unmatched right nodes;
    acceptance and `SplitOrbit { representative }` are strictly invariant across generating bases
    and `AutomorphismAlgorithm` variants.
  - Emitted match-orbit representatives under `PreparedSubgraphQuery` are invariant across all four
    `SubgraphIsomorphismAlgorithm` variants and both `AutomorphismAlgorithm` variants.
Rust/Python boundary:
  Rust-only (`umol-graph-core`).
```

### `HostSymmetry` (`umol-graph-ir`, new)

```text
Type and role:
  Strategy-independent proper (`DescriptionLevel::Structure`) constitutional host symmetry subgroup
  for `PreparedSubstructureHost` / `PreparedSubstructurePattern`, supporting pointwise atom
  stabilization and correspondence transport across multi-step host rewrites.
Open carrier or operation-issued value:
  Operation-issued value with no public constructors. Issued by
  `PreparedSubstructureHost::symmetry` and `PreparedSubstructureHost::trivial_symmetry`; derived by
  `HostSymmetry::stabilize` and `HostSymmetry::map`.
Intrinsic representation invariants:
  - Stores constitutional entity counts `[Atom, DativeBond, AromaticSystem, MulticenterBond,
    NoncovalentBond]` and a `constitution: TargetSymmetry` with `node_count() == sum(counts)`
    aligned to `IncidenceGraph(IncidenceLevel::Constitution)`, preserving each entity-kind block
    (so `0..atom_count` is always a union of orbits of `constitution`).
  - Lazily caches the atom-domain `TargetSymmetry` via `constitution.restrict(&atom_corr)` when
    `constitution.node_count() > atom_count` and `!constitution.is_trivial()`.
  - `Clone` (`O(1)` via `Arc`) + `Debug + Send + Sync`; deliberately omits `PartialEq`.
Contextual properties and supplied context:
  - `stabilize(&self, fixed)`: every `AtomId` in `fixed` must satisfy `atom.index() < atom_count`
    (never accepting overlay pseudonode indices).
  - `map(&self, correspondence)`: `correspondence`'s left counts must match all five constitutional
    entity kinds, and every moved entity in those domains must be matched on the left.
  - `PreparedSubstructureHost::with_symmetry(self, symmetry)`: `symmetry` must describe
    `self.molecule()` (or a valid subgroup of its proper symmetries) for meaningful orbit reduction
    when matching with `SubstructureMatchConfig::reduce_host_symmetry: true` (provenance contract
    matching `GraphSymmetry` and `TargetSymmetry`).
Semantic predicates and validators:
  `atom_count()`, `is_trivial()`.
Public constructors:
  None on `HostSymmetry`. Issued by:
  - `PreparedSubstructureHost::symmetry(&self, automorphism_algorithm: AutomorphismAlgorithm)
    -> HostSymmetry` (returns attached override if set, otherwise reuses lazy `HostCaches` without
    populating the incidence cache);
  - `PreparedSubstructureHost::trivial_symmetry(&self) -> HostSymmetry` (does not populate lazy
    caches).
Conversions and preserved information:
  None.
Explicit transformations:
  - `stabilize(&self, fixed: &[AtomId]) -> Option<Self>`
  - `map(&self, correspondence: &MoleculeCorrespondence) -> Result<Self, HostSymmetryMapError>`
First public consumer requiring each contextual property:
  - `HostSymmetry::stabilize` validates all `AtomId` bounds against `atom_count()` unconditionally.
  - `HostSymmetry::map` validates all five constitutional left counts in entity-kind order before
    the trivial fast path and validates moved entities before conjugation.
  - `PreparedSubstructureHost::{atom_symmetry, incidence_symmetry}` guard domain counts locally
    (`Atom` for `GraphAndOverlays`; all five constitutional kinds for `Incidence`), degrading
    mismatched hosts safely to unreduced matching without panicking.
Failure, absence, and panic behavior:
  All operations are panic-free:
  - `stabilize` returns `None` if any `atom.index() >= self.atom_count()` (even when trivial, and
    strictly rejecting overlay pseudonode indices).
  - `map` returns `Err(HostSymmetryMapError::DomainMismatch { kind, expected, actual })` on the
    first left-count mismatch in entity-kind order, or
    `Err(HostSymmetryMapError::UnmatchedMovedEntity { entity })` for the smallest moved entity in
    constitutional incidence order with no right image.
  - `PreparedSubstructureHost::with_symmetry` is infallible and never panics when paired with a
    mismatched or non-automorphism `HostSymmetry` (no specified semantic result).
Algebraic, preservation, or roundtrip properties:
  - With `reduce_host_symmetry: true`, `host.clone().with_symmetry(host.symmetry(alg))` matches
    `host` directly, and `host.clone().with_symmetry(host.trivial_symmetry())` reproduces
    `reduce_host_symmetry: false` (independently of `reduce_pattern_symmetry`); with
    `reduce_host_symmetry: false`, host symmetry reduction remains disabled.
  - `stabilize` is order-independent, duplicate-tolerant, and idempotent/composable; `map`
    preserves identity, composes with `MoleculeCorrespondence::compose`, and preserves match orbits
    across compaction, extension, relabeling, and overlay-bearing rewrites.
  - The same `HostSymmetry` produces identical match-orbit sets and counts across
    `GraphAndOverlays` and `Incidence`, all four `SubgraphIsomorphismAlgorithm` variants, both
    `AutomorphismAlgorithm` variants, all `PreparedSubstructurePattern::*_in_host` methods, and
    `Reaction` / `PreparedReaction` `*_to_host` methods, including all six overlay kinds and
    molecule-level `Path` constraints.
Rust/Python boundary:
  Rust-only (`umol-graph-ir`).
```

---

## 4. Downstream consumer sketch (`experimental/template`)

For context, `umol-template`'s pomset execution DFS consumes the API in this lifecycle:

1. **Entry (`PreparedTemplate::apply`):** Acquire initial host symmetry $G_0$ via
   `host.symmetry(config.automorphism_algorithm)` (rule patterns prepared with
   `reduce_pattern_symmetry: false, reduce_host_symmetry: true`).
2. **Thread through template recursion:**
   - `Where { inner, .. }` and `Union(branches)`: forward current `HostSymmetry` unchanged.
   - `Rule`: match the rule's `PreparedSubstructurePattern` against
     `host.clone().with_symmetry(g_current)` via `visit_matches_in_host` (or apply a
     `PreparedReaction` via `tracked_apply_to_host`).
   - `Pomset`: maintain $G_{\text{depth}}$ in the $H_0$ frame along the DFS:
     - If `G_depth.is_trivial()`: use the existing cached `root_pools` + `SharedKeepJoin` +
       `compute_symmetry_breaking` path (passing `host.clone().with_symmetry(host.trivial_symmetry())`
       for unreduced matching on the same prepared pattern).
     - If `!G_depth.is_trivial()`:
       - Root cluster (`pre_state == 0`, host is $H_0$): match on
         `host_h0.clone().with_symmetry(G_depth.clone())`.
       - Non-root cluster (`pre_state != 0`, host is $M(\mathrm{Pred}(\text{depth}))$):
         map `G_depth` across $H_0 \rightharpoonup M$ via `G_depth.map(&corr)` and match on
         `host_m.clone().with_symmetry(g_m)` (falling back to `host_m.trivial_symmetry()` on
         `Err(HostSymmetryMapError::UnmatchedMovedEntity { .. })`).
       - After choosing a candidate at `depth`, collect all $H_0$ `AtomId`s touched or read by the
         candidate and recurse to `depth + 1` with `G_depth.stabilize(&touched_h0)`.
3. **Acceptance criteria from `umol-template`:**
   - Multi-copy `:sequence` with cross-step `:same` links and `k ≥ 6` copies of two cofactors
     runs in linear time ($O(k)$) rather than $O((k!)^2)$.
   - Multi-molecule `:combination` on `k ≥ 6` identical pairs runs in $O(k)$ rather than $O(k!)$.
   - Convergent distinct reactants (`C#h2-F + C#h2-Cl → 2 C#h2 → C#h1 + C#h2`) retain both
     distinct provenance spans.
   - Intra-component symmetric substrates (`HO-CH2-CH2-OH` modified twice) break symmetry after
     step 1 and match the second site cleanly.

---

## 5. Staged implementation plan

Notation: `S0`–`S3` are green stage milestones; `S0a`, `S0b`, ... are single-unit reviewable
subitems, each carrying its own `#[rstest]` or property tests. All additive vocabulary lands first
(`S0`–`S1`, green after every subitem); breaking cleanups are localized to `S2` (migrating callers
and tests within each subitem so every stage ends green).

### Stage S0 — `TargetSymmetry` stabilization, transport, and restriction (`umol-graph-core`)

- **S0a** *(done)* (`umol-graph-core/src/algorithms/subgraph_isomorphism/symmetry.rs`) — **additive (green)** `[dep: none]`
  - Add `pub fn TargetSymmetry::stabilize(&self, fixed: &[NodeId]) -> Option<Self>`
    (unconditional out-of-bounds `None` even when trivial, order-independent and duplicate-tolerant,
    trivial/all-fixed clone fast path, isolated disjoint-support involution fast path, general
    Schreier–Sims + `SimsFilter` path reusing scratch across `fixed`).
  - Add `#[rstest]` unit tests in `symmetry.rs`: empty/trivial/non-trivial graphs, out-of-bounds
    `None` (including on trivial symmetry), duplicate/reordered `fixed`, already-fixed no-op,
    isolated involution fast path, dihedral/clique/symmetric graphs, wide (`> 128`) graphs, and
    exhaustive stabilization equivalence against distinct-color `TargetSymmetry::from_graph` over
    small graphs through order 6 across `TrailIr` and `Nauty`.
- **S0b** *(done)* (`umol-graph-core/src/algorithms/subgraph_isomorphism/symmetry.rs`,
  `umol-graph-core/src/algorithms/subgraph_isomorphism.rs`, `umol-graph-core/src/lib.rs`) —
  **additive (green)** `[dep: S0a]`
  - Add `pub enum TargetSymmetryMapError { DomainMismatch { expected: usize, actual: usize },
    UnmatchedMovedNode { node: NodeId } }` with `Display` and `Error`, re-exported from
    `algorithms::subgraph_isomorphism` and crate root.
  - Add `pub fn TargetSymmetry::map(&self, correspondence: &Correspondence<NodeId>)
    -> Result<Self, TargetSymmetryMapError>` (domain-count check before trivial fast path;
    deterministic smallest unmatched moved node check; generator conjugation + destination
    `SimsFilter` + orbit/mask rebuild via a shared matched-pair conjugation helper; no
    destination-graph edge verification).
  - Add `#[rstest]` unit tests in `symmetry.rs`: `DomainMismatch` (trivial and non-trivial),
    `UnmatchedMovedNode` (deterministic smallest node), trivial `map` with all left nodes
    unmatched, identity/relabeling/compaction/extension/combined correspondences, wide (`> 128`)
    graphs, and `PreparedSubgraphQuery::visit_matches` orbit-representative parity across
    `Vf2Rdkit`, `RayKirsch`, `BitsetRi`, and `Glasgow` with trivial and non-trivial
    `QuerySymmetryConstraints`.
- **S0c** *(done)* (`umol-graph-core/src/algorithms/subgraph_isomorphism/symmetry.rs`,
  `umol-graph-core/src/algorithms/subgraph_isomorphism.rs`, `umol-graph-core/src/lib.rs`) —
  **additive (green)** `[dep: S0b]`
  - Add `pub enum TargetSymmetryRestrictError { DomainMismatch { expected: usize, actual: usize },
    SplitOrbit { representative: NodeId } }` with `Display` and `Error`, re-exported from
    `algorithms::subgraph_isomorphism` and crate root.
  - Add `pub fn TargetSymmetry::restrict(&self, correspondence: &Correspondence<NodeId>)
    -> Result<Self, TargetSymmetryRestrictError>` (domain-count check before trivial fast path;
    $O(n)$ basis-invariant orbit-invariance check reporting smallest `SplitOrbit { representative }`;
    reuses the shared matched-pair conjugation + `SimsFilter` + orbit/mask rebuild helper).
  - Add `#[rstest]` unit tests in `symmetry.rs`: `DomainMismatch` (trivial and non-trivial),
    `SplitOrbit` (deterministic smallest representative independent of `TrailIr`/`Nauty`), trivial
    restriction with empty/partial correspondence, identity-projection drop, multi-block invariant
    subdomains (emulating atom + overlay incidence and disjoint symmetric components), wide
    (`> 128`) graphs, agreement with `map` when all moved nodes are matched, composition, and
    commutativity with `stabilize`.
- **S0d** *(done)* (`umol-graph-core/tests/property/subgraph_isomorphism.rs`) — **additive (green)** `[dep: S0c]`
  - Add property tests validating:
    - `TargetSymmetry::stabilize` exact orbit and subgroup equivalence against colored
      `TargetSymmetry::from_graph`, order/duplicate invariance, composability
      (`stabilize(a)` then `stabilize(b)` agrees with `stabilize(a ∪ b)`), and out-of-bounds `None`;
    - `TargetSymmetry::map` identity, `Correspondence::compose` compatibility, stabilize-then-map
      across random compactions/extensions/relabelings, and `PreparedSubgraphQuery`
      orbit-representative parity across all four solvers and both `AutomorphismAlgorithm`s;
    - `TargetSymmetry::restrict` orbit-invariance characterization (`SplitOrbit` invariance across
      `TrailIr`/`Nauty`), exact agreement with `map` when `supp(G) ⊆ dom(c)`, composition on nested
      invariant domains, and commutativity with `stabilize`.

### Stage S1 — Strategy-independent `HostSymmetry` and explicit-symmetry substructure matching (`umol-graph-ir`)

- **S1a** (`umol-graph-ir/src/ir/substructure/symmetry.rs`,
  `umol-graph-ir/src/ir/substructure.rs`, `umol-graph-ir/src/ir.rs`) — **additive (green)** `[dep: S0c]`
  - Add `HostSymmetry` (`Arc<HostSymmetryInner>` with `counts: [usize; 5]`,
    `constitution: TargetSymmetry`, lazy `atom: OnceLock<TargetSymmetry>` via
    `TargetSymmetry::restrict`) and `HostSymmetryMapError` in `ir/substructure/symmetry.rs`,
    re-exported from `ir/substructure.rs` and `ir.rs`.
  - Implement `HostSymmetry::{atom_count, is_trivial, stabilize, map}` and crate-internal
    construction/accessors (`from_constitution`, `trivial`, `counts`, `atom_target_symmetry`,
    `incidence_target_symmetry`) with strict `atom.index() < self.atom_count()` bounds checking
    (rejecting overlay pseudonode indices with `None`) and uniform `&MoleculeCorrespondence`
    mapping across all five constitutional entity kinds.
  - Add `#[rstest]` unit tests in `substructure/symmetry.rs`: strict atom-bounds rejection of
    overlay pseudonode indices (trivial and non-trivial), duplicate/order invariance of
    `stabilize`, lazy `atom` restriction parity, `DomainMismatch` across each of the five
    constitutional entity kinds, `UnmatchedMovedEntity` for atoms and overlays, and `map` across
    compaction, extension, adding/removing overlays, `Molecule::tracked_apply`, and
    `ReactionSpan::correspondence()`.
- **S1b** (`umol-graph-ir/src/ir/substructure/prepared.rs`) — **additive (green)** `[dep: S1a]`
  - Wrap `PreparedSubstructureHost`'s immutable data and `HostCaches` in
    `Arc<PreparedSubstructureHostInner>`, paired with `symmetry_override: Option<HostSymmetry>` for
    true `O(1)` cloning.
  - Collapse `HostSymmetryCache` into `OnceLock<HostSymmetry>` per `AutomorphismAlgorithm` inside
    `HostCaches` and route internal `atom_symmetry` and `incidence_symmetry` through
    `symmetry_override` (with panic-free local domain guards) before the lazy cache.
  - Add `PreparedSubstructureHost::symmetry(&self, automorphism_algorithm: AutomorphismAlgorithm)
    -> HostSymmetry`, `PreparedSubstructureHost::trivial_symmetry(&self) -> HostSymmetry`, and
    `PreparedSubstructureHost::with_symmetry(self, symmetry: HostSymmetry) -> Self`.
  - Add `#[rstest]` unit tests in `substructure/prepared.rs`:
    - unified cache reuse across `GraphAndOverlays`, `Incidence`, and `host.symmetry`; `symmetry`
      non-population of the incidence cache; `trivial_symmetry` and `with_symmetry` non-population
      of caches; `O(1)` shared lazy cache across `clone()` / `with_symmetry()`;
    - `reduce_pattern_symmetry: false` + `reduce_host_symmetry: true` with stabilized/transported
      `host.with_symmetry(sym)` (and `reduce_pattern_symmetry: true` double-orbit parity);
    - `host.with_symmetry(host.trivial_symmetry())` reproducing `reduce_host_symmetry: false`, and
      `reduce_host_symmetry: false` ignoring attached host symmetry;
    - full parity using the **same** `HostSymmetry` across `GraphAndOverlays` / `Incidence`, all
      four `SubgraphIsomorphismAlgorithm`s (`Vf2Rdkit`, `RayKirsch`, `BitsetRi`, `Glasgow`), both
      `AutomorphismAlgorithm`s (`TrailIr`, `Nauty`), all six `PreparedSubstructurePattern::*_in_host`
      methods, and `PreparedReaction::tracked_apply_to_host`, including all six overlay kinds and
      molecule-level `Path` constraints;
    - multi-copy cofactor stabilization + transport, convergent distinct reactants retaining both
      provenance spans, intra-component symmetric substrate (`HO-CH2-CH2-OH`), and panic-free
      provenance behavior with mismatched-size and non-automorphism `HostSymmetry`.
- **S1c** (`umol-graph-ir/tests/property/substructure.rs`) — **additive (green)** `[dep: S1b]`
  - Add property tests validating:
    - `HostSymmetry::stabilize` exact match-orbit equivalence against atom-distinguished hosts;
    - multi-copy stabilize + transport across compaction, extension, relabeling, and overlay-bearing
      molecules with full orbit parity using the same `HostSymmetry` via `with_symmetry` across
      `GraphAndOverlays` / `Incidence`, all four `SubgraphIsomorphismAlgorithm`s, and both
      `AutomorphismAlgorithm`s (for both `reduce_pattern_symmetry: false` and `true`);
    - panic-free behavior when pairing mismatched `HostSymmetry` with another host.

### Stage S2 — Breaking symmetry-naming and provenance cleanups (`umol-graph-core`)

- **S2a** (`umol-graph-core/src/algorithms/subgraph_isomorphism/{symmetry,prepared,bitset_ri,glasgow}.rs`,
  `umol-graph-ir/src/ir/substructure/symmetry.rs`) — **breaking (red→green)** `[dep: S0c, S1a]`
  - Rename `QuerySymmetryConstraints::none` and `TargetSymmetry::none` to `trivial`.
  - Migrate all call sites across `umol-graph-core` (8 existing sites plus `S0` code/tests) and
    `umol-graph-ir` (`S1a`), restoring green within the subitem.
- **S2b** (`umol-graph-core/src/algorithms/subgraph_isomorphism/{prepared,bitset_ri,glasgow,vf2_rdkit,ray_kirsch}.rs`,
  `umol-graph-core/tests/property/subgraph_isomorphism.rs`) — **breaking (red→green)** `[dep: S2a]`
  - Remove the panicking `assert_eq!(ts.node_count(), target.node_count(), ...)` in
    `solve_prepared` across all four engines (`bitset_ri`, `glasgow`, `vf2_rdkit`, `ray_kirsch`),
    replacing it with `let target_sym = target_sym.filter(|ts| ts.node_count() ==
    target.node_count());`.
  - Update `PreparedSubgraphQuery::{visit_matches, has_match, first_match, count_matches}` rustdoc
    to state the panic-free provenance contract.
  - Convert the 3 existing `#[should_panic]` tests (`prepared.rs`, `bitset_ri.rs`, `glasgow.rs`) to
    panic-free provenance tests, add `vf2_rdkit` and `ray_kirsch` coverage, and add a
    mismatched-`TargetSymmetry` panic-free property test.

### Stage S3 — Normative documentation, closeout, and full verification gate

- **S3a** (`docs/development/data-types.md`, `docs/development/operations.md`,
  `discussion/269-stabilized-target-symmetry-2026-12-11.md`, `discussion/000-status.md`) —
  **additive (green)** `[dep: S0d, S1c, S2b]`
  - Update `docs/development/data-types.md` (recording `TargetSymmetry::{trivial, stabilize, map,
    restrict}`, `PreparedSubgraphQuery` provenance contract, `HostSymmetry`, and
    `PreparedSubstructureHost::with_symmetry`) and `docs/development/operations.md` (§Substructure
    matching — explicit stabilized/mapped host symmetry and provenance contract).
  - Run full verification gate:
    - `cargo +nightly fmt --all -- --check`
    - `cargo clippy --workspace --all-targets -- -D warnings`
    - `cargo clippy -p umol-graph-core --all-targets --features proptest -- -D warnings`
    - `cargo clippy -p umol-graph-ir --all-targets --features proptest -- -D warnings`
    - `cargo test --workspace`
    - `cargo test -p umol-graph-core --features proptest --test property`
    - `cargo test -p umol-graph-ir --features proptest --test property`
  - Inspect full diff and Symbol Diff across all visibilities; mark completed subitems and close
    out Doc 269 and `discussion/000-status.md`.

### Critical path and deferrable follow-ups

- **Critical path:** `S0a → S0b → S0c → S1a → S1b → S1c → S3a` (with `S0d` parallel after `S0c`
  and `S2a → S2b` parallel with `S1b`–`S1c` after `S1a`).
- **Deferrable follow-ups (out of scope):**
  - Wire `experimental/template` (`umol-template`) onto `PreparedSubstructureHost::{symmetry,
    trivial_symmetry, with_symmetry}` and `HostSymmetry::{stabilize, map}`.
  - Coordinate any future symmetry-carrier unification with
    [260](260-graph-symmetry-restructuring-2026-11-30.md) and config updates with
    [259](259-algorithm-config-policy-2026-11-29.md).
