# 258 — Graph-logic basis for molecular constraints

Status: Informational
Date: 2026-11-29
Relates: [079](079-pattern-language-design-2026-04-10.md),
[087](087-constraint-taxonomy-2026-04-17.md),
[193](193-subpattern-constraints-2026-08-09.md),
[195](195-molecule-constraint-matching-2026-08-12.md),
[219](219-path-constraints-2026-09-01.md),
[223](223-pattern-semantics-spike-2026-09-05.md),
[operations guide](../docs/development/operations.md)

## Purpose

Map how molecular pattern and molecule-level constraints in `umol` sit inside the standard
graph-logic hierarchy — First-Order Logic (FO), Monadic Second-Order Logic ($\text{MSO}_1$,
$\text{MSO}_2$), and Counting MSO ($\text{CMSO}_2$) — and identify the smallest orthogonal set of
composable, polynomial-time clause families covering chemistry and reaction-template needs without
overlap or exponential generic evaluation.

This document is an architectural reference; it tracks no implementation of its own.

## Literature baseline

No standardized $\text{MSO}_2$ clause language exists in cheminformatics. SMARTS lies strictly below
FO (recursive SMARTS is single-anchor, with no general multi-anchor nested `Exists`/`Not`, no
unbounded path queries, and no component disjointness). Outside chemistry, two formalisms provide
the exact theoretical footing:

- **Habel–Pennemann nested graph conditions (2009):** built from anchored extension
  $\exists(P \hookrightarrow C, c)$ and boolean connectives ($\land, \lor, \neg$). On finite graphs,
  nested graph conditions are **exact and complete for FO** and are closed under DPO
  backward-shifting (`Shift`) across rule composition.
- **Conjunctive Two-Way Regular Path Queries (C2RPQ; Mendelzon–Wood 1995, Barceló 2013; Cypher,
  ISO GQL, SPARQL property paths):** conjunctive patterns plus binary regular path queries
  `Path(u, v, regex)` and boolean negation — capturing **FO + regular path queries** inside
  $\text{MSO}_2$.

Two structural properties of molecular graphs simplify the landscape:

1. **$\text{MSO}_1 = \text{MSO}_2$ on bounded-degree simple graphs.** On general graphs
   $\text{MSO}_2$ (quantifying over vertex sets and edge sets) strictly exceeds $\text{MSO}_1$
   (vertex sets only). Localized-bond molecular graphs are simple graphs with bounded degree, where
   $\text{MSO}_1$ and $\text{MSO}_2$ have equal expressive power (Courcelle).
2. **Courcelle's theorem vs. specialized evaluators.** Most organic molecules have small treewidth
   ($\le 4$), so every $\text{MSO}_2$ property is theoretically linear-time. Generic
   tree-automaton compilation carries non-elementary constants, however; dedicated polynomial-time
   evaluators for a small set of orthogonal clause families are vastly faster in practice.

## Expressiveness boundaries

- **FO is complete via one recursive constructor.** Pattern matching plus anchored nested subpattern
  `Exists` plus `And`/`Or`/`Not` ([193](193-subpattern-constraints-2026-08-09.md)) covers all of FO.
  By Gaifman/Hanf locality, FO can only inspect bounded-radius neighborhoods; connectivity,
  arbitrary-length paths, arbitrary cycles, and cut-region substituent classes all lie strictly
  above FO.
- **Full $\text{MSO}_1$ / $\text{MSO}_2$ has no fixed finite clause basis.** Any finite library of
  fixed graph-predicate clauses combined with FO and booleans is strictly weaker than full
  $\text{MSO}_2$, which requires either explicit set quantification ($\exists X \subseteq V$,
  $\exists F \subseteq E$) or general fixpoint/recursion — and even monadic Datalog misses
  NP-complete $\text{MSO}_2$ properties such as 3-colorability or Hamiltonian cycles. Note that
  Kekulé-structure existence (a perfect matching $\exists M \subseteq E$ with degree 1 at every
  atom) is itself an $\text{MSO}_2$ sentence, while parity, Hückel $4n+2$, `ChargeSum`,
  `BondOrderSum`, and ring counts lie outside pure $\text{MSO}_2$ in $\text{CMSO}_2$ or numeric
  arithmetic.

## Orthogonal clause basis for chemistry

The chemistry-relevant fragment of $\text{MSO}_2$ decomposes into five largely non-overlapping
clause families composable under `And`/`Or`/`Not`, each backed by standard fast graph algorithms on
localized-bond topology:

| Family | Expresses | Logic tier | Evaluation primitive | `umol` ownership |
| --- | --- | --- | --- | --- |
| **1. Nested subpatterns** | Local environments, exclusions (`Exists` / `Not(Exists)`) | **Complete for FO** | Subgraph isomorphism (`PreparedSubstructurePattern`) | [193](193-subpattern-constraints-2026-08-09.md) |
| **2. Global topology** | Whole-molecule `:connected` (optionally `:acyclic`, `:bipartite`) | **$\text{MSO}_1$** | $O(\|V\|+\|E\|)$ components / bridges / 2-coloring, cached once per host | `:connected` ([219](219-path-constraints-2026-09-01.md) / [195](195-molecule-constraint-matching-2026-08-12.md)) |
| **3. Binary regular paths** | `Path(start, end, expr)`: direct adjacency, distance bounds, `:intramolecular`, bond/atom-filtered simple paths, RPQs | **FO + $\text{MSO}_2$** (C2RPQ) | $O(1)$ component lookup (`1..`), BFS, bounded simple-path DFS, Stage 2 pair checks | [219](219-path-constraints-2026-09-01.md) |
| **4. 2-connectivity and cycles** | Same biconnected block (two internally disjoint paths), same relevant ring, bridge / ring tests | **$\text{MSO}_2$** (not RPQ) | $O(\|V\|+\|E\|)$ Tarjan biconnected components; Vismara relevant rings | Inline `#R`/`#x`/`#y` today; pair leaves noted in [219](219-path-constraints-2026-09-01.md) |
| **5. Cut-region quantifiers** | Universal predicates over the component(s) reachable from an anchor in $G \setminus \text{cut}$ (intensional substituent classes such as *alkyl*) | **$\text{MSO}_1$ / $\text{MSO}_2$** | $O(\|V\|+\|E\|)$ BFS/DFS from anchor stopping at cut bonds | Future (noted in reaction-template work) |

Numeric aggregate leaves (`ChargeSum`, `BondOrderSum`, `UnpairedElectronCoupling`) and ring-count
bounds sit alongside these families in $\text{CMSO}_2$ / arithmetic rather than pure $\text{MSO}_2$.

## Orthogonality notes

### `:connected` vs. `Path` (Family 2 vs. Family 3)

Neither global connectivity nor binary paths is dispensable:

- Binary `Path` has no universal quantifier over unnamed host atoms and cannot state whole-molecule
  connectivity stably across structural edits (`{:constraint {:add :connected}}`).
- `Connected` cannot state non-adjacency, distance bounds, bond-filtered paths, or future RPQs.

With `MoleculeConstraint::Connected` narrowed to a global-only unit variant (`:connected`) and
`{:intramolecular [a b]}` provided as 2-atom parse sugar over
`Path(a, b, Repeat(Bond(*), 1..))` ([219](219-path-constraints-2026-09-01.md)):

- IR overlap between Family 2 and Family 3 is **zero**.
- Evaluation loses no efficiency: both global `Connected` and unbounded any-bond `Path` reachability
  read the same cached $O(\|V\|+\|E\|)$ `components: &[u32]` array ($O(1)$ per check, and $O(1)$
  candidate bitset masking in Stage 2 search).
- Both are defined strictly over localized-bond topology (matching `NoncovalentBondConstraint::Intramolecular`
  `#I` and `ConnectivityConformanceValidator`).

### Independence of Families 4 and 5

- **2-connectivity (Family 4) is outside Family 3:** two atoms lie on a common simple cycle iff they
  share a biconnected block of at least three atoms (Whitney 1932), which requires two internally
  disjoint paths and cannot be expressed by a single regular path query over unbound interior atoms.
- **Cut-region quantifiers (Family 5) are outside Family 3 unless combined with cut avoidance and
  FO negation:** "every atom reachable from $a$ avoiding bond $(a, b)$ satisfies $\varphi$" can be
  encoded as $\neg\exists v.\,(\neg\varphi(v) \wedge \text{Path}_{\setminus\{(a,b)\}}(a, v))$,
  requiring an `avoid` cut set on `Path` plus FO `Exists`; a dedicated cut-region clause expresses
  this directly in one $O(\|V\|+\|E\|)$ traversal.

### Interaction with DPO rule composition (`Shift`)

- **Family 1 (FO nested conditions)** is closed under Habel–Pennemann `Shift` across arbitrary DPO
  rules.
- **Family 3 (`Path`)** is **not** closed under naive ID pullback across `A⁻¹` (which is why
  [219](219-path-constraints-2026-09-01.md) guards `Reaction::compose` against molecule-level
  constraints):
  - Backward-shifting `Path(a, b, expr)` across a **bond deletion** $(x, y)$ rewrites it into a
    path **avoiding edge $(x, y)$** (`avoid` set).
  - Backward-shifting `Path(a, b, expr)` across a **bond addition** $(x, y)$ splits into either an
    existing path $a \leadsto b$ or pairs of **vertex-disjoint paths** $(a \leadsto x, y \leadsto b)$
    or $(a \leadsto y, x \leadsto b)$, leaving single-path RPQs for multi-path $\text{MSO}_2$.
- Any future `Shift` algorithm for `Reaction::compose` on constrained rules must therefore account
  for this closure boundary rather than assuming `Path` shifts into `Path`.
