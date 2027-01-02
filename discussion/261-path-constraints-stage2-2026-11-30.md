# 261 — Path constraints Stage 2 and rule shifting

Status: Proposed
Date: 2026-11-30
Relates: [195](195-molecule-constraint-matching-2026-08-12.md),
[219](219-path-constraints-2026-09-01.md),
[255](255-reaction-span-bond-normalization-2026-11-26.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[260](260-graph-symmetry-restructuring-2026-11-30.md),
[270](270-role-matching-reaction-pomsets-2026-12-22.md),
[DSL specification](../umol-graph-ir/spec/umol-dsl-spec.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md)

## Purpose

Track the work explicitly deferred at the closeout of Stage 1 in
[219](219-path-constraints-2026-09-01.md): pushing binary pair predicates into `umol-graph-core`
subgraph isomorphism, candidate domain restriction, component-factored lowering in
`PreparedSubstructurePattern`, regular-path `PathExpr` extensions (`Atom`, `Concat`, `Alt`), and
Habel–Pennemann backward-shifting (`Shift`) of molecule-level constraints in `Reaction::compose`.

This document records the current Stage 1 baseline, boundaries, and unresolved design questions. No
implementation plan is included until benchmarks and semantics settle each item.

## Stage 1 baseline

[219](219-path-constraints-2026-09-01.md) completed Stage 1 across `umol-graph-core`,
`umol-graph-ir`, `umol-graph`, and `umol-py`:

- `MoleculeConstraint::Path { start, end, expr: PathExpr }` with Stage 1 `PathExpr::{Bond, Repeat}`
  and global unit `MoleculeConstraint::Connected`.
- `BooleanValue` (`ir/boolean.rs`), `GraphComponents` / `ConnectedComponents` (`ir/components.rs`),
  pair-path primitives on `Graph` and `GraphView`, and `MoleculeConstraintsView`
  (`ir/view/constraints.rs` + `ir/view/constraints/path.rs`).
- Post-verification of admitted `Path` trees (`And`, `Or`, `Not`) under strong Kleene (`K₃`) logic
  in `PreparedSubstructurePattern`, with `DescriptionLevel::Full` pattern symmetry via
  `AutomorphismGenerators` and `Molecule::proper_generators`.
- Explicit fail-loudly guard in `Reaction::compose` whenever either input reaction carries
  molecule-level `lhs` constraints or `ConstraintDelta` entries.

## Deferred scope

### 1. `umol-graph-core` pair checks during subgraph isomorphism

In Stage 1, `PreparedSubstructurePattern` evaluates all pattern `Path` constraints post-hoc after a
complete embedding is found. On bondless or multi-component patterns over large hosts, search can
enumerate many pairs that fail a binary pair constraint early (such as non-adjacency or
same-component reachability).

The proposed Stage 2 mechanism extends `umol-graph-core` subgraph isomorphism with a pair check
beside the node and edge predicates: a set of constrained query pairs and a callback over their two
mapped host images, invoked at the extension step when the second endpoint of a pair becomes mapped.
`umol-graph-ir` would factor single-pair conjunctions and negations into per-pair callbacks while
retaining Stage 1 post-verification permanently for cross-pair disjunctions (`Or` across different
pairs) and non-binary leaves. Nothing at the IR, DSL, or Python level changes.

### 2. Candidate domain restriction

For positive binary pair predicates whose first endpoint `u` is already mapped to host atom `h_u`,
the second endpoint `v` can only map into a restricted host subset:

- the connected component of `h_u` for reachability (`Repeat(Bond(*), 1..)`), or
- a bounded breadth-first ball of radius `max_len` around `h_u` for bounded-length paths.

This optimization is independent of the pair callback above and requires benchmark evidence on
representative multi-component and reaction-network workloads before complicating candidate domains.

### 3. Component-factored lowering in `PreparedSubstructurePattern`

Patterns with multiple disconnected components and cross-component constraints could factor search
per component rather than running global monomorphism search across the disjoint union. Preserving
global Schreier–Sims double-orbit canonicality across isomorphic host and pattern components is
subtle (~600–900 lines of slicing and symmetry plumbing) and does not eliminate intra-component path
evaluation. Kept separate and benchmark-driven behind the same public matching contract.

### 4. Additional `PathExpr` constructors (`Atom`, `Concat`, `Alt`)

Stage 1 populated `PathExpr` with `Bond(BondForm)` and `Repeat { expr, count }`. Full regular path
queries with node tests add three constructors to the existing recursive enum:

- `Atom(AtomForm)` — zero-length test on the reached interior atom (`{:atom atom-spec}`),
- `Concat(Vec<PathExpr>)` — sequential concatenation (`{:concat [path-expr+]}`),
- `Alt(Vec<PathExpr>)` — alternation (`{:alt [path-expr+]}`).

Unlike Stage 1 (where every `PathExpr` is undirected and `reverse` is the identity), `Concat` makes
path direction observable: `Path(a, b, e)` normalizes against `Path(b, a, e.reverse())` by reversing
`Concat` operand order, and evaluation generalizes from length-set DFS over uniform bond steps to an
NFA / product-graph simple-path search over `PathExpr` automata.

### 5. Constraint backward-shifting (`Shift`) in `Reaction::compose`

`Reaction::compose` currently panics when either input rule carries molecule-level `lhs` constraints
or `ConstraintDelta` entries because pulling `B`'s `lhs` constraints backward across `A`'s edits
onto `composite.lhs` cannot be done by naive ID transport across `A⁻¹` (edits in `A` can create,
delete, or modify bonds referenced indirectly by a `Path` or other molecule-scope constraint).

Sound sequential composition requires Habel–Pennemann backward-shifting (`Shift`) of application
conditions across rule morphisms, coordinated with [195](195-molecule-constraint-matching-2026-08-12.md)
so shifted constraints remain representable in `Constraints` (or explicitly rejected with a typed
boundary if a constraint class is not closed under `Shift`).

## Boundaries and exclusions

- **No Stage 1 API churn:** Items 1–3 are internal search/lowering optimizations preserving exact
  Stage 1 matching and symmetry-reduction semantics.
- **No `umol-graph-core` defaults:** Any new pair-check or domain-restriction API in
  `umol-graph-core` preserves explicit algorithm selection without defaults.
- **Non-path molecule constraints stay in Doc 195:** Evaluating `Connected`, `ChargeSum`,
  `BondOrderSum`, `UnpairedElectronCoupling`, `Relational`, and lifted entity leaves belongs to
  [195](195-molecule-constraint-matching-2026-08-12.md).
- **Non-path pair relations stay out of scope:** Same-block (biconnected component) and same-ring
  pair leaves are distinct derived relations outside regular path queries.

## Open questions

1. **Pair-constraint carrier in `umol-graph-core`.** Should constrained query pairs be passed to
   subgraph isomorphism as a slice `&[(NodeId, NodeId)]`, a pre-indexed adjacency list on
   `PreparedSubgraphQuery`, or a second auxiliary `Graph` over query nodes?
2. **Benchmark bar for Stage 2 search optimizations.** Which realistic multi-component and
   reaction-network workloads (pattern sizes, host sizes, pair-constraint selectivity) justify adding
   pair callbacks, domain restriction, or component-factored lowering?
3. **NFA simple-path semantics for `Atom` / `Concat` / `Alt`.** When `Atom(AtomForm)` tests an
   interior atom, does simple-path semantics forbid revisiting an atom even across distinct NFA
   states, and how should `Atom(AtomForm)` interact with endpoint atoms (`start` / `end`)?
4. **Canonical normalization of `Concat` and `Alt`.** What flattening, empty-operand, and ordering
   laws apply to `Concat` and `Alt` under `Normalize`, and how does `Path(start, end, expr)`
   canonicalize when `start == end` with a non-palindromic `Concat`?
5. **Closure of `Constraints` under `Reaction::compose` `Shift`.** Which subset of molecule-scope
   constraints (e.g., `Path` with single-bond vs. arbitrary `Repeat`, or Doc 195 leaves) is closed
   under backward-shifting across `A`'s bond additions/deletions, and what should `Reaction::compose`
   do when a constraint cannot be shifted without splitting into unbounded disjunctions?
