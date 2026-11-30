# 219 — Path constraints in substructure matching

Status: Completed
Date: 2026-09-01
Relates: [060](060-molecule-builder-dsl-2026-03-21.md),
[079](079-pattern-language-design-2026-04-10.md),
[080](080-unified-constraint-ast-2026-04-10.md),
[087](087-constraint-taxonomy-2026-04-17.md),
[165](165-ast-api-worklist-2026-07-27.md),
[193](193-subpattern-constraints-2026-08-09.md),
[195](195-molecule-constraint-matching-2026-08-12.md),
[197](197-deferred-dsl-features-2026-08-16.md),
[207](207-reaction-network-spike-2026-08-24.md),
[223](223-pattern-semantics-spike-2026-09-05.md),
[257](257-tier2-invariants-relocation-2026-11-28.md),
[258](258-graph-logic-constraint-basis-2026-11-29.md),
[259](259-algorithm-config-policy-2026-11-29.md),
[260](260-graph-symmetry-restructuring-2026-11-30.md),
[261](261-path-constraints-stage2-2026-11-30.md),
[DSL specification](../umol-graph-ir/spec/umol-dsl-spec.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md)

## Purpose

Design one molecule-level constraint that relates two pattern atoms through the host topology
between them: not bonded, same or different connected component, a path length in a range, and
later a path whose interior bonds and atoms satisfy patterns. The document settles the
graph-theoretic model, the placement under the homoiconicity requirement, the leaf and expression
shape that grows into regular path queries without a second leaf, and the two-stage evaluation that
makes the leaf usable in matching before the graph-core search learns about it.

Stage 1 is complete across `umol-graph-core`, `umol-graph-ir`, `umol-graph`, `umol-py`, the
normative DSL specification, and the living development guides; Stage 2 graph-core pair checks,
candidate domain restriction, component-factored lowering, later `PathExpr` constructors, and
`Reaction::compose` constraint backward-shifting are tracked in
[261](261-path-constraints-stage2-2026-11-30.md).

## Problem

Substructure matching is a monomorphism: every pattern bond maps to a host bond, and a pattern atom
pair with no pattern bond is unconstrained. A two-atom pattern with no bond therefore matches every
atom pair of the host, bonded or not, in one component or in two.

The reaction-network rules in doc 207 meet this directly. A bond-forming rule such as the carbanion
plus carbocation rule has a bondless left-hand side. It matches already-bonded pairs, and those
applications are rejected only at checked product publication, when the parallel bond fails
integrity and `apply` reports a structural conflict. A rule that closes rings only, or associates
two components only, cannot be written.

The constraint vocabulary has one pair-topology leaf, the connectedness leaf with an atom subset,
and negation around it expresses different components. Nothing evaluates it: the matcher rejects
every pattern with a non-empty molecule-scope list under the doc 195 gate. The intramolecular
predicate on noncovalent bonds derives same-component membership by reachability over localized
bonds and is the one existing decision that "connected" means the localized-bond topology. No leaf
expresses non-adjacency, a distance, or a path. Doc 079 sketched all three; doc 080 declined a
dormant path variant.

Graph-core provides connected components, biconnected blocks, a bounded breadth-first neighborhood,
and bounded simple-path enumeration. The subgraph-isomorphism search accepts one predicate per node
and one per edge and nothing indexed by a non-adjacent query pair.

## Model

### Matching preserves positive facts

A pattern and a host are relational structures over one signature: the atom relation, the
localized-bond relation, and one relation per overlay kind. A match is an injective homomorphism.
Homomorphisms preserve positive facts: a pattern bond becomes a host bond, a pattern aromatic system
becomes a host aromatic system. A non-bond is not a fact but the absence of one, and no homomorphism
preserves absence.

There are two ways to constrain absence. Strengthen the morphism globally, which is the induced
embedding; or add negated and derived atoms to the query, which is conjunctive queries with negation
over relations definable from the bond relation. This document selects the second.

### Monomorphism and induced embeddings

Under a monomorphism every pattern bond maps onto a host bond and pattern non-bonds say nothing.
Under an induced embedding every pattern non-bond additionally maps onto a host non-bond, so the host
bonds among the image atoms are exactly the pattern bonds. The propane pattern matches cyclopropane
as a monomorphism and not as an induced embedding.

Induced reads the pattern's bond relation as complete over the pattern's atoms. That is the
closed-world reading, and doc 195 fixed the open-world reading for matching: a pattern constrains
only what it mentions. Induced is also a property of the embedding rather than of the term and has
no truth value on a ground molecule, which is why it could only ever live as an operation parameter.
An induced match is a monomorphism with non-adjacency asserted on every pattern non-edge, so per-pair
predicates are its open-world form, and no embedding-kind parameter is adopted for substructure
matching. The nomenclature guide's embedding-kind entry describes the common-subgraph operations,
which are the only operations that take it.

### The shortest-path metric

Let d be the shortest-path distance over localized bonds, with unreachable pairs at infinity. The
metric layer of pair statements:

| Statement | In terms of d |
|---|---|
| bonded | d = 1 |
| not bonded | d ≥ 2 |
| same component | d < ∞ |
| different component | d = ∞ |
| separated by k to l bonds | k ≤ d ≤ l |

A monomorphism maps paths to paths, so it is non-expanding: the host distance between two images is
at most the pattern distance between the atoms. The pattern's own bonds therefore supply upper
bounds on host distance, and upper bounds need no predicate. Lower bounds, which "not bonded" and
"different component" are, can never come from the pattern's structure and must be written. Induced
embeddings reflect adjacency, and an isometric embedding would preserve d exactly; both sit on the
same axis, and a per-pair predicate is a two-sided bound on d for one pair.

### Regular path queries

The second layer relates two atoms by the label sequence of some path between them: a regular
expression over steps, where a step is a localized bond satisfying a bond pattern, with optional
tests on the atoms passed. Conjunctive queries whose atoms are regular path queries are the standard
graph-database formalism, from Mendelzon and Wood (1995, *Finding regular simple paths in graph
databases*, SIAM J. Comput. 24) through Barceló (2013, *Querying graph databases*, PODS) to Cypher,
GQL (ISO/IEC 39075:2024), and SPARQL property paths.

The metric layer is the unlabeled case with negation: "some path of length k to l" is any bond
repeated k to l times, and a lower bound on shortest distance is the negation of an upper-bounded
existential. Regular path queries are positive statements, so absence comes from the boolean
combinators already in the constraint tree, never from the expression.

Paths are simple paths. Under walk semantics a lower bound on length is meaningless on an undirected
graph, since a walk may retrace one bond. Simple-path evaluation is NP-hard on general graphs and
irrelevant at molecular size with bounded lengths.

### Relations outside path queries

Two atoms lie on a common cycle exactly when they lie in one biconnected block of at least three
atoms (Whitney 1932). That relation is not a regular path query: a common cycle is two internally
disjoint paths, and a path query speaks about one path's labels and cannot make a path return
through a named atom once interior atoms are unbound. Biconnectivity is definable in monadic
second-order logic, which is why graph databases do not offer it. It is a derived pair relation with
its own evaluator over the block decomposition graph-core already has.

Same block and same ring differ chemically. In naphthalene every atom shares a block with every
other, since all lie on the ten-membered perimeter cycle, while atoms of the two six-rings share no
ring. Same ring means some relevant cycle contains both, which depends on the ring model and is
what the ring-count predicates already use; a size-qualified form is a lookup in the same ring set.
These are further pair leaves with their own evaluators, sharing the pair index and matcher
admission designed here and nothing else. They are outside this document's scope.

## Homoiconicity

Doc 060 and the specification state the requirement: a ground term is a degenerate pattern, one
grammar, differing by evaluation context. The test that decides a placement is whether the predicate
has a truth value on a ground term by itself.

The existing derived predicates show the scheme. The degree predicate written on an atom is a claim
about that term's own topology. On a ground molecule it has a truth value discharged by derivation.
On a pattern it is evaluated at the image in the host, and the pattern atom's own degree is not
consulted. Same syntax, same meaning, evaluated on whichever structure the term is.

Pair predicates are that scheme at arity two. The index is a pair of the term's own atoms, never
host atoms and never a match parameter. On a ground molecule "atoms 3 and 5 are joined by a path of
two to four bonds" is a derived fact, redundant or false, exactly as a degree predicate is. On a
pattern it constrains the images. The derived relations are definable from the bond relation and
add nothing to the signature, so ground and pattern remain structures over one signature, one
complete and one partial.

Doc 079 settled the home: the constraints list is the general-arity location, and the inline atom
and bond forms are its arity-one sugar. The connectedness leaf is this predicate at arity n. No
different shape from the molecule and pattern pair is needed.

Three placements fail the test and are rejected. A pattern-only overlay entity has no ground
meaning. A parameter of the match operation is not on the term. An induced flag has no ground truth
value.

A path predicate whose degenerate case is one step of any bond states that a bond exists between
the images. That has the same truth as a bond entry, produces no bond correspondence, and cannot be
edited. The distinction between entity and predicate is the existing one between mapped and
filtered, and unbound interior atoms are what keep a path a predicate.

The intramolecular predicate on noncovalent bonds is this pair predicate placed on an overlay
instead of on the atom pair. It is subsumed rather than kept alongside; its removal is a separate
decision.

## Design

### Leaf and expression

The leaf is the path leaf from the start, and its expression type is the recursive algebra from the
start, populated with the constructors the metric layer needs.

```rust
pub enum MoleculeConstraint {
    ChargeSum { atoms: Option<Vec<AtomId>>, sum: NumForm },
    UnpairedElectronCoupling { atoms: Option<Vec<AtomId>>, unpaired_electrons: UnpairedElectronsForm },
    BondOrderSum { bonds: Option<Vec<BondId>>, sum: NumForm },
    /// Global whole-molecule connectivity (at most one localized-bond component).
    Connected,
    Path {
        start: AtomId,
        end: AtomId,
        expr: PathExpr,
    },
}

pub enum PathExpr {
    /// One localized bond satisfying the pattern.
    Bond(BondForm),
    /// The inner expression repeated; the repetition count satisfies the form.
    Repeat {
        expr: Box<PathExpr>,
        count: NumForm,
    },
}
```

Endpoints are named `start` and `end` (not `from` and `to`) so Rust, EDN, and Python share one
identifier pair without colliding with Python's `from` keyword. `PathExpr` and `expr` follow the
established `ArithExpr` / `PredExpr` naming convention and provide `PathExpr::bond` and
`PathExpr::repeat` convenience constructors alongside direct variant construction.

`MoleculeConstraint::Connected` is narrowed to a global-only unit variant (whole molecule has at
most one localized-bond component), eliminating overlap with `Path` in the IR, canonicalization,
validators, and Python bindings. Whole-molecule connectivity cannot be expressed by binary `Path`,
while subset connectivity (`Some([a, b])`) is exact reachability `Path(a, b, Repeat(Bond(*), 1..))`
evaluated in O(1) via the shared `components` cache. Narrowing `Connected` also removes vacuous
`[]`/`[a]` cases, the `Connected([a, a])` vs. `Path(a, a, 1..)` truth divergence, the
`Not(Connected([a, b, c]))` vs. pairwise-disjointness footgun, and host-vs-image scoping ambiguity
on `Connected`.

The metric layer in this vocabulary, with `Not` from the constraint tree:

| Statement | Constraint |
|---|---|
| bonded | `Path(Bond(any))` |
| not bonded | `Not(Path(Bond(any)))` |
| same component | `Path(Repeat { expr: Bond(any), count: 1.. })` |
| different component | `Not(Path(Repeat { expr: Bond(any), count: 1.. }))` |
| some path of length k to l | `Path(Repeat { expr: Bond(any), count: k..=l })` |
| shortest distance at least k | `Not(Path(Repeat { expr: Bond(any), count: 1..=k-1 }))` |

The later constructors are additions to the same enum (deferred beyond Stage 1): `Atom(AtomForm)`
as a zero-length test on the atom reached, `Concat(Vec<PathExpr>)`, and `Alt(Vec<PathExpr>)`. That
is the nested regular expression with node tests. Nothing written for the initial fragment moves,
and no second leaf appears: a distance leaf, a non-adjacency leaf, or a pair form of the
connectedness leaf would each duplicate an expression above.

Three properties carry the extension:

- **Recursive from day one.** A flat step-with-bounds struct is smaller today, but adding
  concatenation turns it into the `Repeat` case of a recursive enum and rewrites the payload type,
  its serialization, and its Python class. The two-constructor enum is already the final type.
- **Steps reuse the pattern bond type.** A step's `BondForm` is the value a pattern bond entry
  carries, so a path step and a bond entry have one matching semantics, including derived
  predicates such as ring membership on the step bond, and no second bond-pattern grammar exists.
- **The count slot is a `NumForm`.** It reads, serializes, and matches like every other numeric
  slot (`Lit`, `LitSet`, `RangeFrom`, `RangeTo`, `Undetermined`), supports non-contiguous length
  sets without adding a second range form, and inherits the same deferred treatment of symbolic
  `ArithExpr`/`PredExpr` forms.

### Semantics

- **Endpoints are ordered.** An expression with future concatenation reads from `start` to `end`.
  Because the underlying graph is undirected, `Path(a, b, e)` is always equivalent to
  `Path(b, a, reverse(e))`, where `reverse` is the identity for Stage 1 `Bond`/`Repeat`.
- **Tier-1 integrity checks reference validity only.** Both `start` and `end` must refer to valid
  atoms (`InvalidReference`). Identical endpoints (`start == end`) are permitted (no distinctness
  error variant is added, matching `ChargeSum`): under simple-path semantics, the
  only simple path from `v` to `v` is the trivial 0-edge path `(v)` (cycles repeat `v` and are not
  simple paths), so `Bond(_)` and `Repeat` requiring length `>= 1` evaluate to `false`, while
  `Repeat` admitting count `0` (such as `Lit(0)` or `Undetermined`) evaluates to `true`.
- **`is_vacuous` and `Normalize`.** `MoleculeConstraint::Path::is_vacuous()` is always `false`
  (asserting path existence, even for `Bond(*)` or `Repeat { count: Undetermined }`).
  `PathExpr::normalize` normalizes inner `BondForm` and `NumForm` (propagating `Contradiction` on
  unsatisfiable forms) and collapses `Repeat { expr, count: NumForm::Lit(1) }` to `*expr`.
  `MoleculeConstraint::Path::normalize` normalizes `expr` and, when `start > end`, swaps
  `(start, end)` and reverses `expr`.
- **Paths are simple paths in the host, blind to the embedding.** Interior atoms are distinct from
  each other and from both endpoints, are not part of the correspondence, and may coincide with
  images of other pattern atoms. This keeps the predicate binary in the two endpoints, which is
  what Stage 2 below depends on.
- **Scope is the host.** Evaluation reads the host's localized bonds at the images. The pattern's
  own topology is not consulted, exactly as for the degree predicate.
- **Topology is localized bonds.** Overlays do not carry paths. This follows the topology
  definition in the nomenclature guide and the existing intramolecular derivation.
- **Negation is tree-level.** The expression algebra has no complement; `Not` wraps the leaf.
- **Arbitrary nested `Repeat`.** On a finite host of `N` atoms, a simple path has length in
  `0..N`. For any Stage 1 `PathExpr` (one innermost `Bond(form)` under zero or more `Repeat`
  layers), evaluation computes the exact admissible length set `S ⊆ 0..N` (including length `0`
  for `start == end`).
- **Lower bounds alone.** `Repeat { expr: Bond(any), count: k.. }` with `k > 1` asks for some
  simple path of length at least `k`, a long-path question rather than reachability. It is well
  defined and computable at molecular size, and the shortest-distance readings above avoid it. The
  operative shapes are bounded counts and the open range from one.

### DSL surface

One production joins `molecule-constraint` in specification §7.12, admitted to the normative DSL
specification with tree (`FromEdn`/`ToEdn`), streaming (`EdnStreamDeserializer`), and edit-DSL
parity:

```
molecule-constraint ::= ...
  | :connected                                              ; global Connected
  | { :intramolecular [atom-ref atom-ref] }                 ; 2-atom pair sugar -> Path(Repeat(Bond(*), 1..))
  | { :path { :start atom-ref :end atom-ref :expr path-expr } }

path-expr ::= { :bond bond-dsl }
            | { :repeat { :expr path-expr :count num-form } }
```

`MoleculeConstraintDsl` stays 1-to-1 faithful to `MoleculeConstraint` (`Connected` unit variant +
`Path { start: AtomRef, end: AtomRef, expr: PathExprDsl }`). On parsing (`FromEdn` tree, streaming
`EdnStreamDeserializer`, and `dsl/edit.rs`), bare keyword `:connected` produces `Connected` (LL(1)
`b':'` vs. `b'{'` in streaming), while `{:intramolecular [a b]}` (restricted to a 2-vector of
syntactically distinct `AtomRef`s; rejecting wrong arity or `a == b`) desugars directly to
`MoleculeConstraintDsl::Path { start: a, end: b, expr: PathExprDsl(Repeat(Bond(*), 1..)) }`.
Canonical `ToEdn` renders one spelling per IR variant (`:connected` and `{:path ...}`), mirroring
`BondDsl` keyword sugar (`:single` → `"1"`).

`PathExprDsl(pub PathExpr)` is a `#[repr(transparent)]` DSL boundary wrapper. `:bond` accepts any
`BondDsl` form (bond-string such as `"*"` or `"1#R+"`, or bond keyword shorthand such as `:single`,
`:double`, `:aromatic`), always raised and lowered with `BondDefaults::new()` so
`MoleculeDefaults::concrete()` never injects `charge = 0` or spin defaults onto a pattern path
step. `:repeat` uses a keyed map `{:expr ... :count ...}` mirroring the Rust struct fields and
allowing arbitrary key order in streaming EDN. Later constructors (deferred) will add
`{:atom atom-dsl}`, `{:concat [path-expr+]}`, and `{:alt [path-expr+]}`.

### Evaluation

Path evaluation splits into two clean pieces matching `umol-graph-ir`'s existing view/cache split
(`RingSet` + `AtomConstraintsView` / `BondConstraintsView`):

1. **`GraphComponents` (`umol-graph-core`) and `ConnectedComponents` (`umol-graph-ir/src/ir/components.rs`, re-exported from `umol_graph_ir::ir`):**
   `umol_graph_core::GraphComponents` (`components: Vec<u32>`, `members: Vec<NodeId>`,
   `offsets: Vec<usize>`) is an operation-issued owned partition of a graph's vertices into
   connected components, issued by `Graph::connected_components(alg)`. `ConnectedComponents`
   wraps it with `AtomId` queries (`count()`, `atom_count()`, `is_connected()`,
   `component_of(AtomId) -> Option<usize>`, `same_component(AtomId, AtomId) -> Option<bool>`,
   `component(usize)`, `members_of(AtomId)`, `iter()`) via `molecule.graph().connected_components(alg)`
   (retiring `GraphView::enumerate_connected_components`). Like `RingSet`, it is pure topology data
   (valid across attribute-only mutations), has private fields with no arbitrary-parts constructor,
   and serves directly as the cache value stored in `HostCaches` (`OnceLock<ConnectedComponents>`)
   and `ConstraintEvaluation`.
2. **`MoleculeConstraintsView<'a>` (`umol-graph-ir/src/ir/view/constraints.rs` + submodule
   `ir/view/constraints/path.rs`, re-exported from `umol_graph_ir::ir`):**
   a stateless `Copy` view returned by `molecule.constraints()` (upgrading `Molecule::constraints()`
   to match all eight entity `*ConstraintsView` types, with `Molecule::raw_constraints() -> &Constraints`
   as the raw storage escape hatch matching `raw_graph`, `raw_dative_bonds`, etc.;
   `MoleculeEditor::constraints()` remains `&Constraints`, matching entity editor views). It
   inherits the stored `Constraints` read API (`is_empty`, `len`, `as_slice`, `iter`), builds on
   general pair-to-pair traversal primitives in `umol-graph-core` (`ShortestPathAlgorithm`,
   `Graph::distance`, `Graph::shortest_path`, `Graph::visit_simple_paths_between`,
   `Graph::enumerate_simple_paths_between`, wrapped on `GraphView`), and grows hand-in-hand with
   additional `MoleculeConstraint` / `Constraint` evaluation across operations in
   [195](195-molecule-constraint-matching-2026-08-12.md) and
   [257](257-tier2-invariants-relocation-2026-11-28.md). Callers attach optional auxiliaries via
   `Copy` builder methods:
   - `with_rings(&'a RingSet)` — **required** when evaluating ring predicates (`#R`), panicking if
     omitted (matching `AtomConstraintsView` / `BondConstraintsView`, because `RingSet` carries a
     semantic `RingModel`);
   - `with_components(&'a ConnectedComponents)` — **optional performance accelerator**: gives
     O(1) unbounded reachability and O(1) disconnected short-circuiting when attached, and falls
     back to `Graph::distance` when omitted so one-off callers pay neither full-graph labeling nor
     a panic. Mismatched `ConnectedComponents` must not panic (per `docs/development/data-types.md`).

Three computational / IR layers stay strictly separate (recorded in `docs/development/nomenclature.md`):

1. **`*Form` (`BooleanForm`, `NumForm`, ...)** — IR representation and information-lattice carriers
   (`Lattice`, `Normalize`).
2. **`*Value` (`BooleanValue` in `ir/boolean.rs`; future `NumValue`)** — computational partial
   values. `BooleanValue` (`False < Unknown < True`) implements strong Kleene `K₃` logic (`not`,
   `and`, `or`, `all`, `any`, `as_bool`, `From<bool>`, `From<Option<bool>>`, `From<BooleanForm>`),
   separating the truth order from `BooleanForm`'s information order. Existing constraint readings
   will migrate to `*Value` types over time, out of scope here.
3. **`Solution<T, C, U>`** — constraint-satisfaction / validator / resolver outcomes carrying
   domain payloads (never `Solution<(), ()>` as a computational substitute).

For Stage 1, `MoleculeConstraintsView` exposes the same uniform derived-reading pair as
`AtomConstraintsView` / `BondConstraintsView`, taking `&MoleculeConstraint` (currently supporting
`MoleculeConstraint::Path` and panicking on other variants until Docs 195 / 257 populate them;
panicking if `start` or `end` is out of range, permitting `start == end`, and explicitly calling
`ShortestPathAlgorithm::Bfs` and `PathEnumerationAlgorithm::Dfs` without hoisting them into caller
configs):

- `derived(&MoleculeConstraint) -> BooleanValue` — 3-valued open reading (`evidenced`);
- `derived_complete(&MoleculeConstraint) -> BooleanValue` — 3-valued closed reading
  (`evidenced_complete`);
- `satisfies(&MoleculeConstraint) -> bool` — `self.derived_complete(c) == BooleanValue::True`.

All three share one private `MoleculeConstraintsView::derived_path` implementation in
`ir/view/constraints/path.rs` parameterized by the step-bond predicate (`definite` vs. `compatible`
under open `evidenced` vs. closed `evidenced_complete`). `PreparedSubstructurePattern` evaluates
admitted pattern constraints via `Constraints::evaluate` (strong Kleene `K₃`) delegating each
`Path` leaf to `MoleculeConstraintsView::derived_complete`, preserving soundness on partial hosts
(so an undetermined host bond or expression `Repeat.count` yields `Unknown`, satisfying neither
`Path` nor `Not(Path)`). Evaluation dispatches by the exact admissible simple-path length set
`S ⊆ 0..N`:

- `start == end`: `true` iff `0 ∈ S`;
- `S ∩ 1..N` empty: `false`;
- single step (`S = {1}`): direct edge lookup `find_edge(start, end)` + step-bond predicate;
- disconnected short-circuit: if `ConnectedComponents` is attached and
  `same_component == Some(false)`, `false` in O(1);
- unbounded any-bond reachability (`Bond(*)` and `S ⊇ 1..N`): O(1) lookup via
  `ConnectedComponents` when attached, else `Graph::distance(..., None, Bfs)`;
- unweighted bounded prefix (`Bond(*)` and `S ∩ 1..N = 1..=max`): `Graph::distance(..., Some(max), Bfs)`;
- general bounded or bond-filtered `Repeat`: `Graph::visit_simple_paths_between` up to
  `max(S ∩ 1..N)` over edges satisfying the step-bond predicate, breaking on first length in `S`.

**Stage one, `MoleculeConstraintsView` + matcher post-verification (active scope).**

- **Structural queries on IR types:** `NumForm::is_expr` (non-canonicalizing expression-variant
  check), `PathExpr::{has_repeat, is_single_bond}`, `{Atom,Bond,DativeBond}ConstraintKey::is_ring`,
  and `has_ring_constraints` across `{Atom,Bond,DativeBond}ConstraintsForm`, `PathExpr`,
  `RelationalConstraint`, `MoleculeConstraint`, `Constraint`, `Constraints`, and the corresponding
  `*ConstraintsView` types — single source of truth shared across matching and validation.
- **Constraint tree operations (`ir/constraint/molecule.rs`):** `Constraint` and `Constraints`
  expose `visit_leaves`, `any_leaf`, and strong-Kleene `evaluate` (`And([]) == Or([]) == True`,
  matching `Constraint::is_vacuous`, `Constraint::normalize`, and `ConstraintInvariantsValidator`);
  `MoleculeConstraintsView` mirrors `visit_leaves` and `any_leaf`.
- **Matcher admission (`Molecule::assert_matchable_pattern` in `ir/substructure.rs`):** walks
  leaves via `self.constraints().visit_leaves(...)`, admitting `MoleculeConstraint::Path` leaves
  under `And`, `Or`, and `Not` (unresolved expression `Repeat.count` evaluates to
  `BooleanValue::Unknown`, rejecting both `Path` and `Not(Path)` consistently with `AtomForm`/
  `BondForm`). Any other leaf (`ChargeSum`, `BondOrderSum`, `UnpairedElectronCoupling`,
  `Connected`, `Relational`, or lifted entity leaves) retains the current infallible matching
  signatures and panics naming the rejected construct; once Doc 195 settles all remaining leaves,
  the temporary panic is removed with no signature churn.
- **Matcher integration (`umol-graph-ir/src/ir/substructure/prepared.rs`):** checks ring needs via
  `has_ring_constraints()`, component-cache eligibility via `PathExpr::has_repeat()` inside
  `any_leaf`, admission via `pattern.assert_matchable_pattern()`, lazily caches host
  `ConnectedComponents` on `HostCaches` (`OnceLock<ConnectedComponents>`, computed explicitly via
  `ConnectedComponentsAlgorithm::Bfs`), and evaluates admitted pattern constraint trees post-hoc via
  `Constraints::evaluate` + `MoleculeConstraintsView::derived_complete` (sharing host `RingSet`
  and `ConnectedComponents`) after overlay verification in `visit_matches_in_host` and
  `visit_embeddings_in_host`. `has_match_in_host` and `count_matches_in_host` bypass their raw fast
  paths whenever `present_overlays != 0 || has_molecule_constraints`. Both `GraphAndOverlays` and
  `Incidence` share this path without further strategy work.

**Pattern symmetry (`reduce_pattern_symmetry: true`).** Internal generator extraction is refactored
around a typed `AutomorphismGenerators` carrier (`ir/symmetry.rs`) and `DescriptionLevel`-driven
`Molecule::proper_generators(level, target, algorithm)` (retiring `proper_atom_generators`,
`proper_incidence_generators(&GraphSymmetry)`, and raw `project_generators`, and removing throwaway
`GraphSymmetry` allocations from `PreparedSubstructureHost`, `PreparedSubstructurePattern`, and
`Reaction::proper_lhs_generators`). Entity constraints always participate at every level;
`DescriptionLevel::Structure` and `Full` run on `IncidenceLevel::Full`, and `Full` additionally
filters to the `framed_eq_under`-preserving subgroup via Schreier–Sims base extension
(`collect_constraint_entities` + `extract_subgroup_generators`, falling back conservatively to the
trivial subgroup on invalid entity references or `reframe()` contradiction). Because it operates via
`framed_eq_under`, it automatically handles every `Constraint` variant without `Path`-specific
special cases. Public `Molecule::graph_symmetry` remains unchanged at level `Structure` per
`docs/development/data-types.md` and `docs/development/nomenclature.md`.

**Tier-2 validation (`umol-graph`).** `MoleculeConstraintInvariantsValidator` checks `start`/`end`
`InvalidReference`, obtains `RingSet` (only if `expr.has_ring_constraints()`) and
`ConnectedComponents` (from `ConstraintEvaluation` or
`molecule.graph().connected_components(config.connected_components_algorithm)` when
`matches!(expr, PathExpr::Repeat { .. })`), and delegates directly to `MoleculeConstraintsView::derived`
(`DerivedKind::Derived`) or `derived_complete` (`DerivedKind::DerivedComplete`):
- `BooleanValue::True` → `Solution::Determined(())` (a path exists using definitely-matching bonds);
- `BooleanValue::False` → `Solution::Contradictory(...)` (no path exists even using compatible bonds);
- `BooleanValue::Unknown` → `Solution::Underdetermined(())` (relies on non-ground bond attributes or
  an unresolved symbolic `Repeat.count`).
No duplicate `Path` evaluator exists in `umol-graph`.

**Stage two, graph-core pair check (deferred).** The subgraph-isomorphism search gains a pair check
beside the node and edge predicates: a set of constrained query pairs and a callback over their two
images, invoked at the extension step when the second endpoint of a pair becomes mapped.

```rust
pub fn visit_subgraph_isomorphisms<B, F>(
    &self,
    query: &Graph,
    constrained_pairs: &[(NodeId, NodeId)],
    node_match: &mut impl FnMut(NodeId, NodeId) -> bool,
    edge_match: &mut impl FnMut(EdgeId, EdgeId) -> bool,
    pair_match: &mut impl FnMut(NodeId, NodeId, NodeId, NodeId) -> bool,
    alg: SubgraphIsomorphismAlgorithm,
    visitor: F,
) -> ControlFlow<B>
```

That is the loop each algorithm already runs over edges to mapped neighbors. It touches neither
vertex ordering nor candidate generation, so every selector takes it uniformly, and domain reduction
in ArcMatch may ignore the pairs soundly. The callback is the evaluator with the host bound.
Graph-IR compiles the admitted tree into per-pair predicates, conjunctions and negations of leaves
on one pair, and anything that does not factor into pairs, such as a disjunction across two pairs,
keeps using stage-one post-verification. Nothing at the IR, DSL, or Python level changes between
the stages, and the post-verification path remains as the permanent fallback. Stage 2 is tracked in
[261](261-path-constraints-stage2-2026-11-30.md).

**Later, domain restriction (deferred).** A positive pair predicate restricts the second endpoint's
candidates once the first is mapped: the first image's component for reachability, a ball of
bounded radius for a bounded count. This is separable from both stages and is tracked in
[261](261-path-constraints-stage2-2026-11-30.md).

### Reactions and cross-operation contract

A path constraint on a reaction left-hand side is a precondition. It is evaluated by matching and is
not transported to the product; the product's constraints are the host's own. `Reaction::apply*`
and `PreparedReaction::new` match through `PreparedSubstructurePattern`, while `Reaction::apply_at`
remains unchanged (trusting the supplied correspondence). The six tests ignored under the Doc 195
gate use `Connected` and stay ignored until Doc 195 admits `Connected`.

**`Reaction::compose` guard.** Pulling a second rule's `lhs` constraints (`Path`, `ChargeSum`,
`Connected`, `Relational`, or lifted entity leaves) backward across `A`'s edits onto
`composite.lhs` requires Habel–Pennemann backward-shifting (`Shift`) of application conditions, not
naive ID transport across `A⁻¹`. Until constraint shifting is designed, `Reaction::compose` fails
loudly (panics, matching `substructure_matches`'s temporary guard) when either reaction carries
molecule-level constraints on `lhs` or `ConstraintDelta` entries, rather than silently emitting
unsound composites.

**Cross-operation contract and migration roadmap for `Molecule.constraints()`.** Following
`docs/development/operations.md`, `Path` is active in substructure matching, canonicalization
(`Full`), validation (`ConstraintInvariantsValidator`, `ConnectivityConformanceValidator`),
`HydrogenFolder` (endpoint protection), and `StereoEnumerator`, and passively preserved via
`compact` in `Resolver`, projection, bond-editing transforms, and `host.constraints()` during
`Reaction::apply`. The full cross-operation patchwork audit across all existing `Constraint`
variants and the open design questions for migrating them out of ad-hoc per-op handling are
recorded in [195](195-molecule-constraint-matching-2026-08-12.md). Migration proceeds in four
steps:
1. **Doc 219 Stage 1 (this work):** Build `BooleanValue` (`ir/boolean.rs`), `ConnectedComponents`
   (`ir/components.rs`), `MoleculeConstraintsView` (`ir/view/constraints.rs` +
   `ir/view/constraints/path.rs`), `AutomorphismGenerators` and `DescriptionLevel`-aligned
   `Molecule::proper_generators`, and the `Reaction::compose` guard; populate with
   `MoleculeConstraint::Path` across `umol-graph-ir`, `umol-graph`, and `umol-py`.
2. **[195](195-molecule-constraint-matching-2026-08-12.md):** Settle the recorded cross-operation
   contract (lifted entity leaves, `atoms: None`/`bonds: None` scoping, `Or([])`,
   `UnpairedElectronCoupling`, `HydrogenFolder`/`Resolver` interaction), design unified multi-leaf
   evaluation over `BooleanValue`, retire the temporary matching panic, and un-ignore the six
   `Connected` reaction tests.
3. **[257](257-tier2-invariants-relocation-2026-11-28.md):** Relocate Tier-2 `*InvariantsValidator`
   wrappers (`ConstraintInvariantsValidator`, `MoleculeConstraintInvariantsValidator`, etc.) into
   `umol-graph-ir`.
4. **[261](261-path-constraints-stage2-2026-11-30.md):** `umol-graph-core` pair checks, candidate
   domain restriction, component-factored lowering, future `PathExpr` constructors (`Atom`,
   `Concat`, `Alt`), and Habel–Pennemann `Shift` for `Reaction::compose` on constrained rules.

The pair leaf completes a vocabulary the bond side already has. The inverse of a bond formation with
a different-component precondition is a bond removal whose bond carries the not-in-ring predicate,
since a bond whose removal disconnects is exactly a non-ring bond. The inverse of a ring closure
with a same-component precondition is a bond removal on a ring bond. Doc 207's reversibility
invariant can state both.

## Contract sheet

```text
Type and role:
  PathExpr — recursive simple-path predicate algebra over localized bonds (Stage 1: Bond, Repeat).
  MoleculeConstraint::Path — binary atom-pair path constraint on Molecule::constraints().
  PathExprDsl — #[repr(transparent)] EDN/DSL boundary wrapper around PathExpr.
  BooleanValue — computational 3-valued strong-Kleene boolean (False < Unknown < True) in ir/boolean.rs.
  ConnectedComponents — owned localized-bond component partition in ir/components.rs (cache value analogous to RingSet).
  MoleculeConstraintsView — stateless Copy molecule constraint-reading view in ir/view/constraints.rs
    (with path evaluation in ir/view/constraints/path.rs), parallel to AtomConstraintsView / BondConstraintsView.

Open carrier or operation-issued value:
  PathExpr, MoleculeConstraint::Path, PathExprDsl, and BooleanValue are open value carriers.
  ConnectedComponents is an operation-issued value (private fields, issued by GraphView::connected_components).
  MoleculeConstraintsView is a stateless Copy borrowed view constructed via Molecule::constraints().

Intrinsic representation invariants:
  None on PathExpr, detached MoleculeConstraint::Path, or BooleanValue.
  ConnectedComponents maintains component_by_atom[i] < count for all i < atom_count (and count == 0 iff atom_count == 0).
  Inside a published Molecule, Reaction, or ReactionSpan, start and end must resolve in the owning
  atom namespace (InvalidReference); start == end is allowed.

Contextual properties and supplied context:
  Host topology, bond attributes, and optional auxiliaries (RingSet via with_rings, required on #R;
  ConnectedComponents via with_components, optional O(1) accelerator) supplied to
  MoleculeConstraintsView by the evaluated Molecule and caller.

Semantic predicates and validators:
  MoleculeConstraintsView::derived / derived_complete compute 3-valued BooleanValue (open / closed)
  for MoleculeConstraint (Stage 1: Path; panics on other variants until Docs 195/257), used
  directly by MoleculeConstraintInvariantsValidator.

Public constructors:
  PathExpr::Bond(BondForm), PathExpr::Repeat { expr: Box<PathExpr>, count: NumForm },
  PathExpr::bond(BondForm), PathExpr::repeat(PathExpr, NumForm).
  MoleculeConstraint::Connected (unit variant, global whole-molecule connectivity).
  MoleculeConstraint::Path { start: AtomId, end: AtomId, expr: PathExpr }.
  PathExprDsl(PathExpr), PathExprDsl::from_ref(&PathExpr).
  BooleanValue::{False, Unknown, True}; From<bool>, From<Option<bool>>, From<BooleanForm>.
  Graph::connected_components(ConnectedComponentsAlgorithm) -> GraphComponents.
  GraphView::connected_components(ConnectedComponentsAlgorithm) -> ConnectedComponents.
  Graph::{distance, shortest_path, visit_simple_paths_between, enumerate_simple_paths_between} and
  GraphView counterparts.
  Molecule::constraints() -> MoleculeConstraintsView<'_> (with_rings, with_components, stored
  Constraints read API is_empty / len / as_slice / iter, derived / derived_complete, and
  satisfies);
  Molecule::raw_constraints() -> &Constraints.

Conversions and preserved information:
  PathExprDsl <-> PathExpr via FromIr / IntoIr (Context = ()) and FromEdn / ToEdn (tree and
  streaming); preserves exact BondForm and NumForm variants without applying MoleculeDefaults.
  MoleculeConstraintDsl::Path resolves/denotes AtomRef <-> AtomId via Namespace / Metadata.
  DSL parse sugar {:intramolecular [a b]} (2 distinct AtomRefs) lowers to Path(a, b, Repeat(Bond(*), 1..))
  in FromEdn (tree, streaming, edit DSL); ToEdn renders canonical :connected and {:path ...}.
  BooleanValue::as_bool -> Option<bool>; From<BooleanForm> maps Undetermined -> Unknown and Lit(b) -> True/False.

Explicit transformations:
  PathExpr::normalize normalizes BondForm and NumForm (Result<Self, Contradiction>) and collapses
  Repeat { expr, count: Lit(1) } -> *expr.
  MoleculeConstraint::Path::normalize normalizes expr and orders start <= end (reversing expr).
  compact drops Path if either endpoint is removed; try_map / map transport both endpoints.
  BooleanValue implements strong Kleene K3 not, and, or, all, any (plus Not, BitAnd, BitOr).

First public consumer requiring each contextual property:
  Molecule::try_from_entries / Reaction::try_new / ReactionSpan::try_from_entries (InvalidReference);
  MoleculeConstraintsView::{derived, derived_complete}
  (valid start/end atom IDs in molecule, and RingSet when has_ring_constraints());
  Molecule::substructure_matches* / PreparedSubstructurePattern::new / Reaction::apply* /
  PreparedReaction::new (admission walk and host topology/ring evaluation);
  MoleculeConstraintInvariantsValidator::validate (InvalidReference and 3-valued evaluation via
  MoleculeConstraintsView::derived / derived_complete).

Failure, absence, and panic behavior:
  Invalid atom references return MoleculeIntegrityError::InvalidReference /
  ReactionIntegrityError::InvalidReference / ConstraintInvariantsError::InvalidReference.
  MoleculeConstraintsView::{derived, derived_complete} panics on out-of-range start or end
  (matching Molecule::atom / Molecule::bond), on missing RingSet when a ring predicate is
  evaluated (matching AtomConstraintsView / BondConstraintsView), and on not-yet-supported
  MoleculeConstraint variants. Omitting ConnectedComponents falls back to single-pair BFS
  (`Graph::distance`); mismatched ConnectedComponents never panics (returns None from
  component_of / same_component / members_of).
  Unsatisfiable BondForm/NumForm returns Err(Contradiction) from Normalize.
  Substructure matching keeps infallible signatures and temporarily panics naming any non-admitted
  constraint (expression Repeat.count yields Unknown under strong Kleene evaluation without
  panicking); Reaction::compose panics on reactions carrying molecule-level lhs constraints or
  ConstraintDelta entries.

Algebraic, preservation, or roundtrip properties:
  BooleanValue satisfies strong Kleene K3 laws (De Morgan, commutativity, associativity, absorption,
  identity: all([]) == True, any([]) == False).
  GraphComponents and ConnectedComponents agree with Graph::visit_connected_components
  across algorithms and remain valid across attribute-only mutations.
  MoleculeConstraintsView::{derived, derived_complete} gives identical results with and without
  matching ConnectedComponents.
  Tree and streaming FromEdn agree on all PathExprDsl / MoleculeConstraintDsl::Path inputs and
  roundtrip through ToEdn (including under MoleculeDefaults::concrete()).
  Normalize is idempotent; Path(a, b, e).normalized_eq(&Path(b, a, e)) holds for Stage 1.
  Constrained matches are a subset of unconstrained matches; Not(Path) is the exact complement on
  concrete hosts (and for Bond(*) paths on any host) and rejects undetermined host bonds under
  strong Kleene K3 semantics; Bond(any) matches iff adjacent; Repeat(Bond(any), 1..) is symmetric
  and monotone under bond addition; bounded Repeat is monotone under bond addition; all strategies,
  algorithms, and symmetry-reduction modes agree on canonical match sets.

Rust/Python boundary:
  umol.PathExpr (frozen pyclass enum: Bond(_0), Repeat(expr, count)) with __eq__, __repr__,
  reverse, normalize, normalized_eq, and PEP 634 pattern matching.
  umol.MoleculeConstraint.Connected() (global unit variant, no atoms parameter).
  umol.MoleculeConstraint.Path(start, end, expr) with identical field names and semantics.
  BooleanValue, GraphComponents, ConnectedComponents, and MoleculeConstraintsView are Rust-only in Stage 1.
```

## Consequences

- **Specification.** §6.1 lists the path leaf among derived predicates; §6.2 changes from rejecting
  every non-empty molecule-scope list to evaluating admitted `:path` trees under `:and`/`:or`/`:not`
  and rejecting deferred constructs; §7.12 adds `{:path {:start ... :end ... :expr ...}}` and
  `path-expr` normatively.
- **Graph-core.** Adds `GraphComponents` (`Graph::connected_components`),
  `ShortestPathAlgorithm`, `Graph::distance`, `Graph::shortest_path`,
  `Graph::visit_simple_paths_between`, and `Graph::enumerate_simple_paths_between`; Stage 2 pair
  checks stay deferred.
- **Graph IR.** `PathExpr`, `MoleculeConstraint::Path`, `PathExprDsl`, `BooleanValue` (`ir/boolean.rs`),
  `ConnectedComponents` (`ir/components.rs`), `GraphView` pair-path wrappers (retiring
  `GraphView::enumerate_connected_components`), `MoleculeConstraintsView`
  (`ir/view/constraints.rs` + `ir/view/constraints/path.rs`, upgrading `Molecule::constraints()` to
  a constraint-reading view with `Molecule::raw_constraints()` as raw escape hatch), matcher wiring
  in `substructure/`, `AutomorphismGenerators` and `DescriptionLevel`-aligned
  `Molecule::proper_generators` / `ReactionSpan::proper_generators`, the `Reaction::compose` guard,
  and one arm in each exhaustive `MoleculeConstraint` match (integrity,
  compaction, remapping, normalization, `constraint_atoms`, edit collection/mapping,
  tree/streaming/edit DSL).
- **Graph (`umol-graph`).** `hydrogens.rs` marks `[start, end]` as referenced;
  `MoleculeConstraintInvariantsValidator` delegates `Path` validation directly to
  `MoleculeConstraintsView` with zero duplicate path-search logic.
- **Python (`umol-py`).** Exports `PathExpr` and `MoleculeConstraint.Path` with full parity.
- **Nomenclature and operations guides.** Embedding-kind entry scoped to common-subgraph
  operations; path constraint and simple-path semantics added; `Expr` recorded alongside `Ir`,
  `Dsl`, `Id`, `Config`; the three-layer boundary between `*Form` (IR information lattice),
  `*Value` (computational partial values, seeded with `BooleanValue`), and `Solution`
  (CP/validation/resolution outcomes) recorded; algorithmic transparency (explicit `umol-graph-core`
  calls + rustdoc) distinguished from `*Config` configurability (opt-in admission policy parallel
  to `*Scratch`).
- **Doc 197.** Molecule-scope matching entry records that `:path` under `:and`/`:or`/`:not` is
  admitted and the remaining leaves stay deferred to Doc 195.
- **Doc 195.** Receives `BooleanValue`, `ConnectedComponents`, and `MoleculeConstraintsView` as
  reusable building blocks; the remaining leaves, unified multi-leaf evaluation, cross-operation
  migrations, and six ignored `Connected` tests stay deferred to Doc 195.
- **Doc 257.** Relocates the Tier-2 validator wrappers into `umol-graph-ir`.

## Rejected alternatives

- **A length form over an extended domain with an unreachable value.** Duplicates
  `Repeat { expr: Bond(any), .. }` under negation and adds a lattice type.
- **Boolean leaves for not bonded and same component.** Smallest today, no seam to counts or
  paths, and the third leaf arrives anyway.
- **A path kind in the bond relation.** Reads like Cypher, but places a non-bond in the topology
  that every consumer of bonds would skip, against the topology definition and the doc 079 rule
  that constraints are the escape hatch.
- **A ninth entity kind.** Has no ground meaning and costs deltas, spans, remapping, and bindings.
- **An embedding-kind parameter on substructure matching.** Closed-world, an embedding property
  rather than a term property, and subsumed by per-pair predicates.
- **Component-factored lowering in `PreparedSubstructurePattern` in Stage 1.** Preserving global
  Schreier–Sims double-orbit canonicality across isomorphic host/pattern components adds ~600–900
  lines of slicing/symmetry plumbing without removing the intra-component path evaluator; deferred
  as a benchmark-driven optimization behind the same contract.
- **Tier-1 `start != end` prohibition.** Fails `docs/development/integrity.md`'s admission test:
  `start == end` causes no panic or ambiguity and has exact 0-edge simple-path semantics.
- **Reintroducing `Result<..., SubstructureMatchError>` for temporary gaps.** Substructure matching
  has no permanent domain error once Doc 195 lands; keeping infallible signatures with a temporary
  panic avoids a temporary error type in the public API.
- **Hoisting auxiliary graph-core traversals onto composite `*Config` structs.** Transparency
  (naming every algorithm in `umol-graph-core`, invoking it explicitly there, and stating fixed
  auxiliary algorithms in rustdoc) is separate from configurability (adding `*Algorithm` fields to
  higher-layer `*Config` structs and `umol-py`). Adding `ConnectedComponentsAlgorithm`,
  `ShortestPathAlgorithm`, and `PathEnumerationAlgorithm` fields to `ConstraintValidateConfig`,
  `SubstructureMatchConfig`, or `PathConfig` would bloat every composite config without a
  demonstrated operational tradeoff.

## Stage 1 implementation plan

Every stage ends green (`cargo test --workspace` + Python suite after `S0f`). Because adding a
variant to `MoleculeConstraint` is an exhaustive-match change across `umol-graph-ir`, `umol-graph`,
and `umol-py`, `S0` batches the IR variant and all exhaustive-match consumers into one green
milestone; `S1`–`S3` stay green after every subitem.

### S0 — `PathExpr`, `MoleculeConstraint::Path`, `BooleanValue`, `GraphComponents` / `ConnectedComponents`, and `MoleculeConstraintsView`

- **S0a — IR types, `Connected` split, transport, integrity, and edit wiring** — **Completed**
  (`umol-graph-ir/src/ir/{constraint/molecule.rs, constraint.rs, molecule.rs,
  molecule/integrity.rs, molecule/canonicalize/tests.rs, molecule/editor.rs, molecule/tests.rs,
  molecule/transact/tests.rs, canonicalize/tests.rs, reaction.rs, reaction/integrity.rs,
  reaction_span.rs, reaction_span/canonicalize/tests.rs, edit.rs}`, `umol-graph-ir/src/ir.rs`) —
  **breaking (red→green within S0)** `[dep: none]`
  - Split current `MoleculeConstraint::Connected { atoms: Option<Vec<AtomId>> }` into two IR
    variants: global-only unit `MoleculeConstraint::Connected` (whole molecule) and
    `MoleculeConstraint::Path { start: AtomId, end: AtomId, expr: PathExpr }` with
    `PathExpr` (`Bond(BondForm)`, `Repeat { expr: Box<PathExpr>, count: NumForm }`, `bond`,
    `repeat`, `Normalize`, `reverse`).
  - Implement `is_vacuous` (`false`), `compact`, `try_map`, `Normalize` (normalize inner forms,
    order `start <= end` reversing `expr`, collapse `Repeat { expr, count: Lit(1) }`),
    `Molecule::constraint_atoms` (`[start, end]` for `Path`, all atoms for `Connected`),
    `ConstraintEdit` entity collection/mapping, and `InvalidReference` checks in
    `Molecule::check_integrity` and `Reaction::check_integrity`.
  - Migrate all existing `umol-graph-ir` IR sites/tests from `Connected { atoms: None }` to unit
    `Connected`, and from `Connected { atoms: Some([a, b]) }` to `Path`.
  - Unit tests for `PathExpr`, `MoleculeConstraint::Path`, and unit `Connected` (normalization,
    vacuity, compaction, remapping, `combine`, `split`, `canonicalize`, integrity
    `InvalidReference`, and `start == end` acceptance).
- **S0b — Tree, streaming, and edit DSL, benches, and fuzz seeds** — **Completed**
  (`umol-graph-ir/src/dsl/{bond.rs, constraint.rs, edit.rs, molecule.rs, molecule/tests.rs,
  reaction.rs, reaction_span.rs}`, `umol-graph-ir/src/dsl.rs`,
  `umol-graph-ir/src/ir/{substructure.rs, substructure/prepared.rs}`,
  `umol-graph-ir/benches/{fixtures.rs, parsing.rs}`, `umol-graph-ir/fuzz/seeds/*`,
  `umol-graph-ir/tests/property/strategies.rs`) — **restores `umol-graph-ir` green** `[dep: S0a]`
  - Add `#[repr(transparent)] pub struct PathExprDsl(pub PathExpr)` with `from_ref`,
    `FromIr`/`IntoIr` (`Context = ()`, using `BondDefaults::new()`), `FromEdn` (tree +
    `from_edn_str` → `read_path_expr_dsl`), and `ToEdn`.
  - Split `MoleculeConstraintDsl::Connected { atoms }` into unit `MoleculeConstraintDsl::Connected`
    and `MoleculeConstraintDsl::Path { start: AtomRef, end: AtomRef, expr: PathExprDsl }`. Wire
    bare `:connected`, `{:intramolecular [a b]}` (2 distinct `AtomRef`s → `Path(a, b,
    Repeat(Bond(*), 1..))`, rejecting wrong arity or `a == b`), and `"path"` in tree and streaming
    `ConstraintDsl` / `MoleculeConstraintDsl`, `dsl/edit.rs`, and `dsl/reaction_span.rs`
    (rejecting old `{:connected {}}` / `{:connected {:atoms [...]}}` map forms).
  - Migrate existing DSL tests (including `mol_dsl!` temporary gate strings in `substructure.rs`
    and `substructure/prepared.rs`), `benches/{fixtures.rs, parsing.rs}`, and `fuzz/seeds/*` from
    `{:connected {}}` to `:connected` and from `{:connected {:atoms [...]}}` to
    `{:intramolecular [a b]}` / `:path` / parse-rejection tests.
  - Unit tests covering tree/streaming parity, edit and reaction-span DSL roundtrip, bare
    `:connected` roundtrip, `{:intramolecular [a b]}` desugaring and arity/`a == b` rejection, old
    `{:connected ...}` map rejection, `BondDsl` keyword shorthands, `MoleculeDefaults::concrete()`
    non-raising of step bond forms, unknown/missing field errors, and canonical EDN roundtrip.
- **S0c — `BooleanValue`, `GraphComponents` / `ConnectedComponents`, pair-path primitives, and `PathView`** — **Completed**
  (`umol-graph-core/src/{algorithms/connectivity.rs, algorithms/connectivity/components.rs,
  algorithms/paths.rs, lib.rs}`, `umol-graph-ir/src/ir/{bond.rs, boolean.rs, components.rs,
  constraint/molecule.rs, molecule.rs, molecule/tests.rs, substructure.rs, substructure/prepared.rs,
  view.rs, view/graph.rs, view/path.rs}`, `umol-graph-ir/src/ir.rs`) — **additive (`umol-graph-core`
  and `umol-graph-ir` stay green)** `[dep: S0a, S0b]`
  - Add `GraphComponents` (`Graph::connected_components`), `ShortestPathAlgorithm`,
    `Graph::distance`, `Graph::shortest_path -> Option<Vec<EdgeId>>`,
    `Graph::visit_simple_paths_between`, and `Graph::enumerate_simple_paths_between` in
    `umol-graph-core`.
  - Add `BooleanValue` (`False < Unknown < True`, strong Kleene `K₃` `not`/`and`/`or`/`all`/`any`,
    `as_bool`, `From<bool>`, `From<Option<bool>>`, `From<BooleanForm>`) in `ir/boolean.rs`.
  - Add operation-issued `ConnectedComponents` in `ir/components.rs` wrapping
    `umol_graph_core::GraphComponents` (`count`, `atom_count`, `is_connected`, `component_of`,
    `same_component`, `component`, `members_of`, `iter`), issued by
    `GraphView::connected_components` (retiring `GraphView::enumerate_connected_components`), plus
    `GraphView` pair-path wrappers (`distance`, `shortest_path`, `visit_simple_paths_between`,
    `enumerate_simple_paths_between`).
  - Share `BondForm::inherent_matches` / `inherent_is_compatible` (`pub(crate)` in `ir/bond.rs`)
    between `substructure/prepared.rs` and `PathView`, add `PathExpr::needs_rings` /
    `needs_components`, `Molecule::path(start, end) -> PathView<'_>`, and stateless `Copy`
    `PathView<'a>` in `ir/view/path.rs` backed by `PathLengthSet`, `Graph::distance`, and
    `Graph::visit_simple_paths_between`.
  - Relocate `ir/view/readings.rs` tests into `ir/view/{atom,constraints}.rs` and move
    `assert_exact_size_by` into `#[cfg(test)] mod tests` in `ir/view.rs`.
  - Unit tests for `GraphComponents`, `Graph::{distance, shortest_path,
    visit_simple_paths_between, enumerate_simple_paths_between}`, `BooleanValue` Kleene laws,
    `ConnectedComponents`, `GraphView` pair paths, and `PathView`.
- **S0d — `MoleculeConstraintsView` replacing `Molecule::path` / `PathView`** — **Completed**
  (`umol-graph-ir/src/ir/{molecule.rs, molecule/canonicalize.rs, molecule/editor.rs,
  molecule/pushout.rs, molecule/tests.rs, reaction.rs, reaction_span.rs, view.rs,
  view/constraints.rs, view/constraints/path.rs}`, `umol-graph-ir/src/ir.rs`,
  `umol-graph-ir/src/dsl/{molecule.rs, molecule/tests.rs}`, deleted
  `umol-graph-ir/src/ir/view/path.rs`) — **keeps `umol-graph-core` and `umol-graph-ir` green**
  `[dep: S0c]`
  - Upgrade `Molecule::constraints(&self)` to return stateless `Copy`
    `MoleculeConstraintsView<'_>` (matching all eight entity `*ConstraintsView` types), add
    `Molecule::raw_constraints(&self) -> &Constraints` (matching `raw_graph`, `raw_dative_bonds`,
    etc.), and leave `MoleculeEditor::constraints(&self) -> &Constraints` unchanged (matching
    entity editor views).
  - Relocate path evaluation from `ir/view/path.rs` into `ir/view/constraints/path.rs` as an
    internal path engine backing `MoleculeConstraintsView::{with_rings, with_components, derived,
    derived_complete}` (supporting `MoleculeConstraint::Path` in Stage 1 and panicking on other
    variants until Docs 195/257) plus stored `Constraints` read accessors (`is_empty`, `len`,
    `as_slice`, `iter`); remove `Molecule::path` and `PathView`. Document the fixed
    `ShortestPathAlgorithm::Bfs` and `PathEnumerationAlgorithm::Dfs` choices in
    `MoleculeConstraintsView` rustdoc.
  - Migrate `umol-graph-ir` call sites passing `molecule.constraints()` directly as `&Constraints`
    to `molecule.raw_constraints()` (or `.as_slice()`), and update tests for
    `MoleculeConstraintsView`.
- **S0e — `umol-graph` consumers** — **Completed**
  (`umol-graph/src/ops/transform/hydrogens.rs`,
  `umol-graph/src/ops/transform/hydrogens/tests/hydrogen_folder.rs`,
  `umol-graph/src/ops/validate.rs`, `umol-graph/src/ops/validate/spin.rs`,
  `umol-graph/src/ops/validate/constraint.rs`,
  `umol-graph/src/ops/validate/constraint/incidence.rs`,
  `umol-graph/src/ops/validate/constraint/molecule.rs`,
  `umol-graph/src/ops/resolve/{bonds.rs, multicenter.rs}`,
  `umol-graph/tests/property/resolve.rs`) — **restores `umol-graph` green**
  `[dep: S0d]`
  - Leave `ConstraintValidateConfig` and `ValidateConfig` unchanged (no new algorithm fields).
  - Protect `[start, end]` for `Path` (and update unit `Connected`) in
    `collect_topology_references` (`hydrogens.rs`).
  - Retire `bond_components_by_atom` (`incidence.rs`) and private `connected` (`molecule.rs`),
    replacing `ConstraintEvaluation::component_by_atom` with cached `ConnectedComponents` and
    migrating existing `Connected { atoms: None }` / `Connected { atoms: Some(...) }` and
    `GraphView::enumerate_connected_components` call sites across `validate.rs`, `validate/spin.rs`,
    `validate/constraint.rs`, `validate/constraint/incidence.rs`, and
    `validate/constraint/molecule.rs` to `ConnectedComponents` and unit `Connected` / `Path` (plus
    any `umol-graph` sites expecting `&Constraints` from `molecule.constraints()`).
  - Implement `MoleculeConstraint::Path` in `MoleculeConstraintInvariantsValidator` by validating
    endpoint `InvalidReference` and delegating directly to `MoleculeConstraintsView::derived` /
    `derived_complete` (mapping `BooleanValue` to `Solution`, zero duplicate path search), sharing
    `ConstraintEvaluation`'s cached `RingSet` and `ConnectedComponents` across constraints.
  - Unit tests for hydrogen folding preservation and `MoleculeConstraintInvariantsValidator` /
    `ConstraintInvariantsValidator` outcomes.
- **S0f — Python bindings** — **Completed**
  (`umol-py/src/{constraint/molecule.rs, molecule.rs, reaction.rs, reaction_span.rs, edit.rs,
  lib.rs}`, `umol-py/python/umol/__init__.py`, `umol-py/tests/`) — **restores full workspace green**
  `[dep: S0a, S0b, S0d]`
  - Expose frozen `PathExpr` pyclass enum (`Bond(_0)`, `Repeat { expr, count }`) with `__eq__`,
    `__repr__`, `reverse`, `normalize`, `normalized_eq`, `from_rust`/`to_rust`, and export in
    `umol`.
  - Split `MoleculeConstraint::Connected { atoms }` into global unit `MoleculeConstraint::Connected`
    and `MoleculeConstraint::Path { start: u32, end: u32, expr: Py<PathExpr> }`, migrating all
    existing `umol-py` Rust/pytest call sites (`molecule.rs`, `reaction.rs`, `reaction_span.rs`,
    `edit.rs`, `tests/test_molecule_constraint.py`, `tests/test_molecule.py`, `tests/test_edit.py`,
    `tests/test_reaction.py`, `tests/test_import.py`). Leave `SubstructureSearchConfig` and
    `ReactionApplicationConfig` unchanged.
  - Rust and pytest tests covering construction, `__eq__`, `__repr__`, `reverse`, `normalize`,
    `normalized_eq`, `test_import.py`, and structural pattern matching.

### S1 — `AutomorphismGenerators` tower and constraint-preserving proper generators

- **S1a — `AutomorphismGenerators` carrier and `DescriptionLevel`-aligned proper generators** — **Completed**
  (`umol-graph-ir/src/ir/{incidence.rs, symmetry.rs, symmetry/tests.rs,
  molecule/symmetry.rs, molecule/symmetry/tests.rs, molecule/canonicalize.rs,
  reaction_span/symmetry.rs, reaction_span/symmetry/tests.rs, reaction.rs,
  substructure/prepared.rs}`) — **internal rewire + additive `Full`-level constraint preservation
  (green)** `[dep: S0a]`
  - Derive `PartialOrd, Ord` on `IncidenceLevel` and implement `From<DescriptionLevel> for
    IncidenceLevel` in `ir/incidence.rs`.
  - Introduce `pub(crate) struct AutomorphismGenerators` in `ir/symmetry.rs` carrying
    `(level, domain, node_count, generators)` with `trivial`, `from_raw`, `is_trivial`,
    `project_prefix`, `project_incidence`, `to_query_symmetry`, and `to_target_symmetry`; retire
    raw free function `project_generators`.
  - Deduplicate `stereo_compatible` in `Molecule::graph_symmetry` with `initial_colors` via
    shared private helpers, unify Full-incidence single-record stereo verification across
    `remapping_preserves_stereo` and `proper_generators` (deleting `stereo_record_matches_proper`),
    and expose `molecule::canonicalize::remapping_from_images` as `pub(super)`.
  - Retire `Molecule::proper_incidence_generators(&GraphSymmetry)` and
    `Molecule::proper_atom_generators`; replace with
    `Molecule::proper_generators(level, target, algorithm) -> AutomorphismGenerators` (always
    including entity constraints, with a direct `raw_graph()` fast path when higher domains are
    empty, `IncidenceLevel::Full` stereo and molecule-constraint subgroup extraction via
    `collect_constraint_entities` + `framed_eq_under` + `extract_subgroup_generators`, and
    conservative fallback to `trivial` on invalid entity references or `reframe()` contradiction).
    Leave public `GraphSymmetry` unchanged at level `Structure`.
  - Migrate `ReactionSpan::proper_incidence_generators` → `ReactionSpan::proper_generators`
    returning `Option<(IncidenceGraph, AutomorphismGenerators)>`, migrate
    `Reaction::proper_lhs_generators` to `AutomorphismGenerators` (removing its throwaway
    `GraphSymmetry` and manual projection loop), and migrate `HostSymmetryCache`
    (`DescriptionLevel::Structure`) and `PreparedSubstructurePattern::{new, with_pattern_symmetry}`
    (`DescriptionLevel::Full`) to `Molecule::proper_generators` + `AutomorphismGenerators`
    (removing throwaway `GraphSymmetry` allocations).
  - Unit tests covering `AutomorphismGenerators` projection/lowering, `Molecule::proper_generators`
    across all four `DescriptionLevel`s (overlay-free and overlay-bearing `Path` constraints,
    endpoint-swap `(start end)`, `TrailIr`/`Nauty` agreement, stereo-referencing and
    invalid/contradictory constraint fallback), unchanged public `GraphSymmetry`, and migrated
    `ReactionSpan` / `PreparedSubstructurePattern` tests.

### S2 — Matcher integration, `compose` guard, and property suites

- **S2a — Bottom-up IR predicates, constraint tree ops, matcher wiring, and `compose` guard** — **Completed**
  (`umol-graph-ir/src/ir/{num.rs, constraint/{atom.rs, bond.rs, dative.rs, relational.rs,
  molecule.rs}, view/constraints.rs, view/constraints/path.rs, substructure.rs,
  substructure/prepared.rs, reaction.rs, compose.rs}`,
  `umol-graph/src/ops/{stereo.rs, validate/constraint.rs, validate/constraint/{incidence.rs,
  molecule.rs, relational.rs, ring.rs}}`, `umol-py/tests/test_reaction.py`) — **additive (green)**
  `[dep: S0d, S1a]`
  - Layer 1: add `NumForm::is_expr` (non-canonicalizing), `PathExpr::{has_repeat, is_single_bond}`,
    `{Atom,Bond,DativeBond}ConstraintKey::is_ring`, and `has_ring_constraints` across
    `{Atom,Bond,DativeBond}ConstraintsForm`, `PathExpr`, `RelationalConstraint`,
    `MoleculeConstraint`, `Constraint`, and `Constraints`.
  - Layer 2: add `visit_leaves`, `any_leaf`, and strong-Kleene `evaluate` on `Constraint` and
    `Constraints`.
  - Layer 3: mirror `has_ring_constraints` on `{Atom,Bond,DativeBond,Molecule}ConstraintsView`,
    mirror `visit_leaves`/`any_leaf` and add `satisfies` (`self.derived_complete(c) ==
    BooleanValue::True`) on `MoleculeConstraintsView`, and move `Path` derivation onto
    `impl MoleculeConstraintsView` in `ir/view/constraints/path.rs` (`derived_path`, retiring
    free `evaluate_path`).
  - Layer 4: leave `SubstructureMatchConfig` (and Python mirrors) unchanged (`Full`-level pattern
    symmetry via `Molecule::proper_generators` / `AutomorphismGenerators` is already wired from
    `S1a`). Widen existing `Molecule::assert_matchable_pattern` to `pub(super)` using
    `visit_leaves`, add lazy `OnceLock<ConnectedComponents>` on `HostCaches`
    (`ConnectedComponentsAlgorithm::Bfs`), wire `PreparedSubstructurePattern` via
    `has_ring_constraints`, `PathExpr::has_repeat`, and `Constraints::evaluate` +
    `MoleculeConstraintsView::derived_complete`, and migrate duplicate checks in `umol-graph` onto
    the Layer 1 predicates. State the fixed auxiliary algorithms
    (`ConnectedComponentsAlgorithm::Bfs`, `ShortestPathAlgorithm::Bfs`,
    `PathEnumerationAlgorithm::Dfs`) in `visit_substructure_matches` / `PreparedSubstructureHost`
    rustdoc.
  - Add the explicit fail-loudly guard in `Reaction::compose` when `a` or `b` carries
    molecule-level `lhs` constraints or `ConstraintDelta` entries (with rustdoc noting the
    boundary), and document `Reaction::apply_at`'s topology-only contract.
  - Unit tests across all new Layer 1–3 methods, `GraphAndOverlays` / `Incidence`, all four
    `SubgraphIsomorphismAlgorithm`s, both `AutomorphismAlgorithm`s, all `reduce_*_symmetry` flags,
    `PreparedSubstructurePattern` / `PreparedSubstructureHost`, `Reaction::apply*` /
    `PreparedReaction`, and `Reaction::compose` guard.
- **S2b — Property suites and Python matching tests** — **Completed**
  (`umol-graph-ir/tests/property/{strategies.rs, substructure.rs}`,
  `umol-py/tests/{test_substructure.py, test_reaction.py}`) — **additive (green)** `[dep: S0e, S0f, S2a]`
  - Add `PathExpr` / `MoleculeConstraint::Path` generators to `strategies.rs` so canonicalization,
    compaction, remapping, edit/delta, and DSL roundtrip property suites cover `Path`.
  - Add path-matching property tests in `tests/property/substructure.rs` (constrained subset law,
    `Not(Path)` exact complement on concrete hosts and strong Kleene realization soundness on
    partial hosts, adjacency equivalence, endpoint symmetry, bond-addition and bond-removal
    monotonicity, strategy/algorithm/symmetry invariance with exact `(G_Q × G_H)`-orbit partitions,
    prepared parity, and direct comparison against `Graph::enumerate_simple_paths_between`).
  - Add Python substructure-matching and reaction-application tests using `MoleculeConstraint.Path`.

### S3 — Specification, living guides, and closeout

- **S3a — Spec, living guides, Doc 197, deferred Stage 2 extraction, and closeout** — **Completed**
  (`umol-graph-ir/spec/umol-dsl-spec.md`, `docs/development/{nomenclature.md, operations.md}`,
  `discussion/197-deferred-dsl-features-2026-08-16.md`,
  `discussion/219-path-constraints-2026-09-01.md`,
  `discussion/261-path-constraints-stage2-2026-11-30.md`,
  `discussion/{195-molecule-constraint-matching-2026-08-12.md, 259-algorithm-config-policy-2026-11-29.md, 260-graph-symmetry-restructuring-2026-11-30.md, 000-status.md}`) — **additive (green)** `[dep: S2b]`
  - Update `umol-dsl-spec.md` (§6.1, §6.2, §7.12), `docs/development/nomenclature.md`
    (embedding-kind scope, path constraint, `Expr`, the `*Form` / `*Value` / `Solution`
    three-layer boundary, and the transparency-vs-configurability rule / `*Config`
    algorithm-selector admission policy parallel to `*Scratch`), `docs/development/operations.md`
    (cross-op `Molecule.constraints()` contract, fixed auxiliary algorithms, and
    `Reaction::compose` / `Reaction::apply_at` boundaries), and
    `discussion/197-deferred-dsl-features-2026-08-16.md`.
  - Extract deferred Stage 2 (`umol-graph-core` pair check, domain restriction, component-factored
    lowering, future `PathExpr` constructors, and `Reaction::compose` constraint backward-shift)
    into [261](261-path-constraints-stage2-2026-11-30.md) with reciprocal `Relates` links,
    synchronize [259](259-algorithm-config-policy-2026-11-29.md) (existing `*Config` audit) and
    [260](260-graph-symmetry-restructuring-2026-11-30.md) (graph symmetry restructuring), close
    Doc 219 as `Completed`, and update `discussion/000-status.md`.

**Critical path:** `S0a → S0b → S0c → S0d → S0e/S0f → S1a → S2a → S2b → S3a`.
**Deferrable (moved to [261](261-path-constraints-stage2-2026-11-30.md)):** Stage 2 `umol-graph-core`
pair checks, candidate domain restriction, component-factored lowering, additional `PathExpr`
constructors (`Atom`, `Concat`, `Alt`), and `Reaction::compose` constraint backward-shift.

## Open questions (moved to [261](261-path-constraints-stage2-2026-11-30.md))

- The stage-two carrier for constrained pairs in `umol-graph-core`: a slice of pairs or a second
  graph over the query nodes (carried forward into [261](261-path-constraints-stage2-2026-11-30.md)).
