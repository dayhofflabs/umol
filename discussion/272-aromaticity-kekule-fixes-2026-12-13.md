# 272 — Hückel ring-union enumeration, Kekulé-invariant perception, and SMILES aromatic-input semantics

Status: Draft
Date: 2026-12-13
Relates: [058](058-aromaticity-perception-2026-03-11.md),
[147](147-kekulization-single-structure-2026-07-13.md),
[247](247-aromatic-system-bonds-2026-11-16.md),
[267](267-aromaticity-kekule-model-2026-12-10.md),
GitHub issue #45,
[operations guide](../docs/development/operations.md),
[property tests guide](../docs/development/property-tests.md)

## 1. Problem statement

Testing `Aromatizer` (`AromaticityModel::daylight()`) on oxidized flavins and 5-deazaflavins, plus
ingesting RDKit-written mapped reactions across Rhea/RXNMapper and PMechDB (GitHub issue #45),
exposed three related defects/boundaries in `umol`'s Hückel aromaticity perception and SMILES
aromaticity ingestion:

1. **Incomplete, `RingId`-order-dependent union enumeration in `HueckelAromaticity::enumerate_unions`
   (`umol-graph/src/ops/aromaticity/hueckel.rs:306–368`):**
   `enumerate_unions` only walks *simple paths* in the ring-adjacency graph starting at their
   minimum `RingId`, rather than enumerating *connected induced subgraphs*. This breaks
   graph-isomorphism (atom-numbering) invariance on linear tricyclic systems (flavins,
   5-deazaflavins, anthracene) and unconditionally omits branched ring systems (triphenylene)
   under every atom ordering.
2. **Kekulé-matching dependence in `AromaticityPerceiver::derive_from_kekule`
   (`umol-graph/src/ops/aromaticity.rs:570–576`):**
   Even after Defect 1 is fixed, `KekuleContribution::RingDouble { partner }` checks
   `members.contains(&partner)` against the single localized Kekulé matching supplied in the input.
   Different valid Kekulé resonance structures of the same molecule therefore still produce
   different perceived aromatic systems on $4n$ polycycles whose aromaticity depends on overlapping
   $4n+2$ sub-unions (pyrene), on fused $2\pi$ rings (benzocyclobutenedione), and on fused
   polycycles whose input double bonds cross the boundary of the perceived aromatic subset
   (biphenylene, benzocyclobutadiene).
3. **SMILES aromatic-input contradictions from induced-subgraph `bond_exclusions` and writer-dependent
   lowercase notation (GitHub issue #45):**
   Two classes of valid Kekulizable SMILES emitted by RDKit (and other external toolkits whose
   aromaticity rules differ from `umol`'s and evolve across releases) raise `ContradictionError` in
   `Molecule::from_smiles`:
   - **3a (regression since 0.9.0): explicit transannular single bond `-` inside perimeter-aromatic
     fused systems** — azulene (`c1ccc2cccc-2cc1`), guaiazulene, and every RDKit-serialized oxidized
     isoalloxazine/flavin (`riboflavin`, `FMN`, `FAD`, e.g.
     `Cc1cc2nc3c(=O)[n-]c(=O)nc-3n(...)c2cc1C`). Because `umol`'s `AromaticSystem` uses
     induced-subgraph semantics on member atoms, `bond_exclusions` (`hueckel.rs:131, 149–152,
     187–192, 291–295`) disqualifies both the non-$4n+2$ sub-rings and their $4n+2$ outer-perimeter
     unions whenever the internal chord asserts `aromatic == Lit(false)`.
   - **3b (0.9.0 and `main`): lowercase aromatic notation on rings outside `umol`'s aromaticity
     model** — quinoid rings carrying two exocyclic double bonds (`C=c1ccc(=C)cc1`, julolidine
     iminium) whose underlying Kekulé structures are valid and parse cleanly when written in
     Kekulé form.

Defect 1 is a self-contained graph-algorithm bug with a unique exact fix and no semantic trade-offs.
Defect 2 has an exact matching-theoretic characterization with two clean design points (perception-only
with unchanged `Aromatizer` edits vs. full Kekulé invariance with external $\pi$-bond re-localization).
Defect 3 reflects the boundary between `umol`'s strict induced-subgraph `AromaticSystem` IR and
OpenSMILES's writer-dependent lowercase shorthand; once Defects 1 and 2 make `derive_from_kekule`
order- and Kekulé-invariant, treating SMILES lowercase notation at the IO layer as a Kekulizable
bond shorthand before running `umol`'s own `AromaticityModel` resolves both 3a and 3b cleanly
without tracking any external toolkit's moving aromaticity rules.

---

## 2. Defect 1: `HueckelAromaticity::enumerate_unions`

### 2.1 Root cause

In `umol-graph/src/ops/aromaticity/hueckel.rs:328–364`, `enumerate_unions` explores ring unions via
a stack of `(union_rings: Vec<RingId>, atoms: HashSet<AtomId>)`:

```rust
let last = *union_rings.last().unwrap();
let mut neighbors = rings.fused_neighbors(last);
neighbors.extend(rings.bridged_neighbors(last));
neighbors.sort_unstable();
for neighbor_idx in neighbors {
    if !eligible_set.contains(&neighbor_idx) || union_rings.contains(&neighbor_idx) {
        continue;
    }
    if neighbor_idx <= union_rings[0] {
        continue;
    }
    ...
}
```

Extending exclusively from `last` while requiring `union_rings[0]` to be the minimum `RingId` in the
union enumerates only those ring sets that admit a **Hamiltonian path starting at their minimum
`RingId`** in the `Fused ∪ Bridged` ring-adjacency graph.

Two classes of connected ring unions are dropped:

1. **Atom-order / `RingId`-order failures on linear chains (`A — B — C`):**
   Whenever atom ordering causes Vismara relevant-cycle enumeration to assign the middle ring
   `RingId(0)` (for example, starting a flavin or 5-deazaflavin SMILES at `N10`, or an anthracene
   SMILES in the central ring):
   - Starting at `0` (`B`) produces `[0, 1]` (`last = 1`, whose only neighbor is `0`) and `[0, 2]`
     (`last = 2`, whose only neighbor is `0`). Both terminate at size 2.
   - Starting at `1` (`A`) or `2` (`C`) skips `0` because `0 <= union_rings[0]`.
   - The 3-ring union `{0, 1, 2}` is **never enumerated**.

   Concrete `Aromatizer::new(&AromaticityModel::daylight())` failures on identical molecules:
   - **Oxidized flavin (`C5a-C9a` single):**
     - `CN1C2=CC(C)=C(C)C=C2N=C2C(=O)[N-]C(=O)N=C21` (`R0` = middle ring) $\to$ `[6]`
     - `CC1=C(C)C=C2N(C)C3=NC(=O)[N-]C(=O)C3=NC2=C1` (`R0` = benzene ring, identical Kekulé bonds) $\to$ `[14]`
     - *(In the `C5a=C9a`-double Kekulé form, `{B, C}` passes independently as a `10e` 2-ring union
       and merges with `{A}` (`6e`) via `merge_overlapping_aromatic_systems`, masking the missing
       `{A, B, C}` union and making the bug appear Kekulé-sensitive.)*
   - **Oxidized 5-deazaflavin (`C5a-C9a` single):**
     - `CN1C2=CC(O)=CC=C2C=C2C(=O)[N-]C(=O)N=C21` (`R0` = middle ring) $\to$ `[6]`
     - `OC1=CC=C2C=C3C(=O)[N-]C(=O)N=C3N(C)C2=C1` (`R0` = benzene ring, identical Kekulé bonds) $\to$ `[14]`
   - **Anthracene (plain hydrocarbon):**
     - `C1=C2C=CC=CC2=CC2=CC=CC=C21` (`R0` = middle ring) $\to$ `[10]`
     - `C1=CC=C2C=C3C=CC=CC3=CC2=C1` (`R0` = outer ring) $\to$ `[14]`

2. **Unconditional omission of branched ring graphs under *all* atom orderings:**
   Any connected ring set whose ring-adjacency graph is a claw or star (no Hamiltonian path under
   any numbering) can never be enumerated:
   - **Triphenylene** (`C1=CC=C2C(=C1)C1=CC=CC=C1C1=CC=CC=C21`, ring graph $K_{1,3}$, `18` $\pi$-e⁻)
     $\to$ `[6, 6, 6]` instead of `[18]`.

Because `enumerate_unions` is shared by `HueckelAromaticity::recognize_from_rings`,
`HueckelAromaticity::candidate_aromatic_systems`, and
`HueckelAromaticity::systems_missing_contributions`, this defect affects `AromaticityPerceiver`
(`recognize`, `derive`, `derive_from_kekule`), `AromaticityResolver`,
`AromaticityConformanceValidator`, and `Aromatizer`.

### 2.2 Exact algorithm: Wernicke/ESU connected induced subgraph enumeration

Let $H = (E_{\text{elig}}, F)$ be the undirected adjacency graph over `eligible` rings (sorted
ascending by `RingId`), where $\{r, s\} \in F$ iff $s \in (\text{fused\_neighbors}(r) \cup
\text{bridged\_neighbors}(r)) \cap E_{\text{elig}}$.

Enumerate all connected induced subgraphs of $H$ of size $2 \dots \text{max\_ring\_count}$ using
Wernicke's ESU algorithm (canonicalized by minimum vertex `root`):

- For each `root` in sorted `eligible`:
  - Initialize `current = [root]` and `extension = [nb ∈ adj[root] | nb > root]`.
  - Maintain (or test) the closed neighborhood $N_{\text{closed}}(\text{current}) = \text{current} \cup
    \bigcup_{r \in \text{current}} \text{adj}[r]$.
  - At each step `extend(root, current, extension)`:
    1. If `current.len() >= 2`, emit the atom set $\bigcup_{r \in \text{current}} \text{atoms}(r)$,
       stopping early if the `max_unions` cap is reached.
    2. If `current.len() >= max_ring_count`, return.
    3. For each index `i` in `0..extension.len()` with `w = extension[i]`:
       - Form `next_extension` from `extension[i + 1..]` followed by every `nb ∈ adj[w]` satisfying:
         - `nb > root`, and
         - `nb ∉ N_closed(current)` (i.e. `nb` is neither in `current` nor adjacent to any ring
           already in `current` *before* adding `w`).
       - Recurse on `(current ∪ {w}, next_extension)`.

#### Correctness and duplicate-freeness invariant

- **Exactness:** Every connected induced subgraph $U \subseteq E_{\text{elig}}$ of size
  $2 \le |U| \le \text{max\_ring\_count}$ has a unique minimum element $r = \min(U)$ and is
  generated **exactly once** under root $r$.
- **Why `nb ∉ N_closed(current)` is required (not merely `nb ∉ current && nb ∉ extension`):**
  On a 4-cycle of rings `0 — 1 — 3 — 2 — 0`, after exploring `w = 1` from `{0}` (with `extension =
  [1, 2]`), the sibling branch `w = 2` reaches `current = {0, 2}` with `extension = [3]`. When
  adding `w = 3`, neighbor `1` of `3` is neither in `{0, 2}` nor in `[3]`, so checking only
  `current` and the local `extension` would re-introduce `1` and emit `{0, 2, 3, 1}` as a duplicate
  of `{0, 1, 2, 3}`. Checking `nb ∉ N_closed(current)` sees `1 ∈ adj[0]` and excludes `1` cleanly.
  No `seen_unions: HashSet<Vec<RingId>>` table is needed.
- **Atom-set deduplication in bridged cages:** Two *distinct* connected subsets of rings in
  `RingSetKind::Relevant` (e.g. in a bridged cage such as cubane or adamantane) can induce the exact
  same `HashSet<AtomId>`. Deduplicating emitted atom sets (or checking a sorted `Vec<AtomId>` set)
  prevents redundant Hückel evaluations and avoids consuming `max_unions` budget on identical atom
  sets.
- **Isomorphism invariance:** Whenever the total number of distinct connected unions up to
  `max_ring_count` does not exceed `max_unions`, the returned set of atom sets is strictly invariant
  under any atom or `RingId` permutation. Because `HueckelAromaticity::recognize_from_rings` sorts
  unions by atom count before applying `strictly_increases_subsets`, the accepted systems are
  likewise order-invariant.

---

## 3. Defect 2: Kekulé-matching dependence in `derive_from_kekule`

### 3.1 Root cause and reproducers

In [267](267-aromaticity-kekule-model-2026-12-10.md) §2.4, `AromaticityPerceiver::derive_from_kekule`
classifies each non-stored ring atom with one endocyclic double bond as
`KekuleContribution::RingDouble { partner }` and supplies:

```rust
KekuleContribution::RingDouble { partner } => {
    if members.contains(&partner) {
        AromaticValence::Aromatic(1)
    } else {
        AromaticValence::NotAromatic
    }
}
```

This solved global ring-bond coupling (`6,7-dihydropteridine`, quinonoid dihydropterin lactim) and
enforced `Aromatizer`'s transfer-conservation invariant. However, testing `members.contains(&partner)`
against the **single arbitrary input Kekulé matching** makes perception depend on which resonance
structure was drawn, even after Defect 1 is fixed:

| Molecule | Kekulé structure A | With Defect 1 fixed | Kekulé structure B | With Defect 1 fixed | Expected (`daylight()`) |
| --- | --- | --- | --- | --- | --- |
| Pyrene (`16` $\pi$-e⁻) | `C1=CC2=C3C(=C1)C=CC1=CC=CC(=C31)C=C2` (central `C=C` double) | `[16]` | `C1=CC2=CC=C3C=CC=C4C=CC(=C1)C2=C34` (Clar central `C-C` single) | `[14]` | `[16]` ([267](267-aromaticity-kekule-model-2026-12-10.md) §2.3, §2.6) |
| Benzocyclobutenedione | `O=C1C(=O)C2=C1C=CC=C2` (bridge `C=C` double) | `[8]` | `O=C1C(=O)C2=CC=CC=C12` (bridge `C-C` single) | `[6]` | `[8]` ([267](267-aromaticity-kekule-model-2026-12-10.md) §2.3) |
| Biphenylene | `C1=CC=C2C(=C1)C1=CC=CC=C21` (Clar benzenoid) | `[6, 6]` | `C1=CC2=C3C=CC=CC3=C2C=C1` (cross-bridge doubles) | `[]` | `[6, 6]` |
| Benzocyclobutadiene | `C1=CC=C2C=CC2=C1` (benzenoid) | `[6]` | `C1=CC2=CC=C2C=C1` (cross-bridge double) | `[]` | `[6]` |

Why each pair diverges:

- **Pyrene** has 16 $\pi$-electrons ($4n$), so the 4-ring union itself fails $4n+2$; full `[16]`
  aromaticity arises from merging overlapping 14-electron 3-ring unions. In the Clar Kekulé form,
  a 14-atom 3-ring union cuts across one outer double bond in the fourth ring, failing
  `members.contains(&partner)` even though the merged 16-atom system contains all partners.
- **Benzocyclobutenedione** achieves `[8]` via its `2e` 4-ring (`[1, 1, 0, 0]`) merging with the
  `6e` benzene ring. When the benzene ring is drawn with a single bridge bond, the 4-ring fails
  `members.contains(&partner)` even though the merged 8-atom system contains all partners.
- **Biphenylene** and **benzocyclobutadiene** admit cross-bridge Kekulé drawings where input double
  bonds span the boundary of the final aromatic system(s) (`[6, 6]` and `[6]`).

### 3.2 Mathematical characterization: matching-based Kekulé realizability

Two Kekulé resonance structures of the same localized conjugated $\pi$-skeleton are two **perfect
matchings** of the same subgraph of `sp²` 1-electron centers.

#### The $\pi$-matching graph $G_\pi = (V_1, E_\pi)$

Partition all non-stored atoms with literal incident bond orders and literal `steric_number`,
`lone_pairs`, and `unpaired_electrons.count`:

- **Fixed contributions (outside $V_1$):**
  - Stored `AromaticSystem` members (`Fixed(value)` from `read_aromatic_valence`).
  - Exocyclic `Aromatic(0)` pairs: a localized double bond `u=v` where one endpoint is in `rings`
    (`steric_number == 3`, `unpaired == 0`, 1 double bond) and the other endpoint is acyclic
    (`!rings.contains_atom`). Neither endpoint enters $V_1$; the exocyclic double bond stays
    localized at order 2 (so quinones, pyridones, fulvenes, and quinone methides never re-match
    across `=O`, `=N`, `=S`, `=Se`, or `=CH2`).
  - All-single-bond `Fixed(Aromatic(2))` lone-pair donors and vacant-orbital `Fixed(Aromatic(0))`
    acceptors.
- **1-electron double-bond vertices $V_1$:**
  Every non-stored atom `u` having exactly one incident `order == 2` bond `u=v`, all other incident
  bonds `order == 1`, `steric_number + unpaired == 3` (covering closed-shell `sp²` atoms and
  in-plane $\sigma$-radicals), and not belonging to an exocyclic `Aromatic(0)` pair above.
  - Note: atoms with negative aromatic evidence (`#a!`) or atoms in non-aromatic rings (such as `N5`
    and `N8` in `6,7-dihydropteridine`, `C1=NC=NC2=NCCN=C12`) **still belong to $V_1$** when they
    meet the local geometry condition above, even though they cannot enter any aromatic system.
    Keeping them in $V_1$ ensures that aromatizing an adjacent ring cannot strand them without a
    double-bond partner.
- **Edges $E_\pi$ on $V_1$:**
  An edge $\{u, v\} \in E_\pi$ between $u, v \in V_1$ exists iff:
  1. `(u, v)` is an input localized double bond (`order == 2`), **or**
  2. `(u, v)` is a ring single bond (`rings.contains_bond(bond)` and `order == 1`).

  Excluding acyclic single bonds from $E_\pi$ guarantees that resonance re-matching never crosses
  acyclic linkers (such as biphenyl, stilbene, or styrene) and never disturbs acyclic `CisTrans`
  bonds. Because every input double bond on $V_1$ is in $E_\pi$, the input double-bond set $M_0$ is
  always a perfect matching of $G_\pi$.

  *(If external bond re-localization is enabled — Option 2b below — any ring double bond carrying an
  existing `CisTrans` stereo entity or an incompatible bond-order assertion must be treated as a
  forced matching edge so re-localization cannot lower it from order 2 to 1 and break molecule
  integrity.)*

#### Boundary-free perfect-matching condition

A candidate set of atoms $S$ (a single ring or connected ring union) is **Kekulé-realizable** with
respect to the rest of the molecule iff there exists a perfect matching $M'$ of $G_\pi$ with no
edge crossing the cut $(S \cap V_1,\ V_1 \setminus S)$ — equivalently:

1. $G_\pi[S \cap V_1]$ admits a perfect matching (every 1-electron contributor inside $S$ pairs
   internally; also required by `Kekulizer`), **and**
2. $G_\pi[V_1 \setminus S]$ admits a perfect matching (every remaining `sp²` double-bond atom
   outside $S$ pairs without creating a radical).

Both checks reduce to Edmonds general maximum matching (`umol-graph-core`, already used by
`Kekulizer`) restricted to the connected component(s) of $G_\pi$ meeting $S$.

#### Verification against positive and negative controls

- **Positive cases (all Kekulé structures give identical results):**
  - **Pyrene (all 6 Kekulé structures):** every 14-atom 3-ring union $U$ has $G_\pi[U]$ matched
    (14 atoms) and $G_\pi[V_1 \setminus U]$ a single outer `C-C` edge (matched) $\implies$ overlapping
    14-atom unions merge to `[16]`.
  - **Benzocyclobutenedione (both Kekulé structures):** the 4-ring $R_4$ has $R_4 \cap V_1 =$
    bridge `C-C` (matched) and $V_1 \setminus R_4 =$ 4-path (matched) $\implies$ `2e` 4-ring merges
    with `6e` benzene to `[8]`.
  - **Biphenylene (both Kekulé structures):** each 6-ring $R$ has $G_\pi[R]$ matched and
    $G_\pi[V_1 \setminus R]$ (the opposite 6-ring) matched $\implies$ `[6, 6]`.
  - **Benzocyclobutadiene (both Kekulé structures):** the 6-ring $R$ has $G_\pi[R]$ matched and
    $G_\pi[V_1 \setminus R]$ (outer 4-ring `C-C`) matched $\implies$ `[6]`.
  - **Acenaphthylene (both Kekulé structures):** naphthalene (`10e`) has $V_1 \setminus S =$ 5-ring
    `C-C` edge (matched) $\implies$ `[10]`.
  - **Perylene:** the two inter-naphthalene single bonds are essential single bonds in every Kekulé
    structure; both `10e` naphthalenes pass and yield `[10, 10]`.
- **Negative controls (forced double bonds reject invalid aromatization):**
  - **`6,7-dihydropteridine` (`C1=NC=NC2=NCCN=C12`):** `N5` and `N8` are in $V_1$ with degree 1 in
    $G_\pi$ (adjacent only to `C4` and `C9`). For $S =$ pyrimidine, $V_1 \setminus S = \{N5, N8\}$
    has no edge $\implies$ no perfect matching $\implies$ `[]`.
  - **Quinonoid dihydropterin lactim (`N=C1N=C(O)C2=NCCN=C2N1`):** identical degree-1 obstruction at
    the dihydropyrazine nitrogens $\implies$ `[]`.
  - **2,3-Naphthoquinodimethane (`C=C1C=C2C=CC=CC2=CC1=C`):** `C1` and `C4` adjacent to the
    exocyclic `=CH2` carbons have degree 1 in $G_\pi$ $\implies$ `V_1 \ benzene` has no edge
    $\implies$ `[]`.
  - **Fluoranthene** (`[6, 10]`), **fluorenone** (`[6, 6]`), **acenaphthenequinone** (`[10]`),
    **heptafulvalene** (`[]`), **1,4-naphthoquinone** (`[6]`), **p-benzoquinone** (`[]`),
    **fulvene** (`[]`), **pentalene** (`[]`): all match [267](267-aromaticity-kekule-model-2026-12-10.md) §2.6.
  - **Mixed stored + Kekulé molecules** (e.g. `c1ccccc1-C2=CC=CC=C2`, stored ring fused to Kekulé
    naphthalene): stored system atoms are `Fixed` (outside $V_1$), preserving existing behavior.

#### Two subtle global invariants after merging

Individual candidate realizability is necessary, but two multi-system effects appear after
`merge_overlapping_aromatic_systems` produces a disjoint partition $\{S_1, \dots, S_k\}$:

1. **Odd-overlap merges:** If two overlapping matching-realizable systems $A, B$ share an odd
   number of $V_1$ atoms (possible in bridged systems), $|(A \cup B) \cap V_1|$ is odd and $A \cup B$
   has no internal perfect matching. Every final merged system $S_i$ must therefore still satisfy
   `has_perfect_matching(S_i ∩ V_1)`.
2. **Jointly unrealizable disjoint systems:** Two disjoint systems $S_1, S_2$ can each be
   individually realizable while $V_1 \setminus (S_1 \cup S_2)$ admits **no** perfect matching.
   Canonical example: **anthracene with `RingLimits { include_unions: false, .. }`**:
   - Left 6-ring $A$ is individually realizable ($V_1 \setminus A$ = 8 atoms, matched).
   - Right 6-ring $C$ is individually realizable ($V_1 \setminus C$ = 8 atoms, matched).
   - Together, $V_1 \setminus (A \cup C) = \{C9, C10\}$ are non-adjacent $\implies$ no perfect matching
     (aromatizing both simultaneously would create a 9,10-diradical).

   Therefore, any final disjoint partition $\{S_1, \dots, S_k\}$ emitted for aromatization must
   satisfy the **joint residual invariant**: $G_\pi[V_1 \setminus \bigcup_{i=1}^k S_i]$ admits a
   perfect matching (in addition to each $G_\pi[S_i \cap V_1]$ admitting one).

### 3.3 Design options for Defect 2

| Property | Option 2a: Perception-only matching + boundary-free final systems | Option 2b: Full Kekulé invariance + external re-localization |
| --- | --- | --- |
| Candidate ring / union check | Boundary-free matching in $G_\pi$ (`S ∩ V_1` and `V_1 \ S`) | Boundary-free matching in $G_\pi$ (`S ∩ V_1` and `V_1 \ S`) |
| Final merged system check | Existing check: every input `RingDouble { partner }` in $S_i$ has `partner ∈ S_i` | Every `G_π[S_i ∩ V_1]` matched **and** joint residual `G_π[V_1 \ ⋃ S_i]` matched |
| `Aromatizer::plan_transform` edits | **Unchanged** (lowers internal doubles only; zero edits outside $S_i$) | Fast path unchanged when no input double crosses $\partial S_i$; otherwise re-localizes affected components of `G_π[V_1 \ ⋃ S_i]` to a perfect matching $M_{\text{ext}}$ |
| Fixes **pyrene** (all 6 Kekulé forms $\to$ `[16]`) | **Yes** | **Yes** |
| Fixes **benzocyclobutenedione** (both forms $\to$ `[8]`) | **Yes** | **Yes** |
| Fixes **biphenylene** (`[6, 6]`) & **benzocyclobutadiene** (`[6]`) | No (cross-bridge Kekulé drawings still yield `[]`) | **Yes** |
| Risk to external `CisTrans` / bond assertions | None | Must keep `CisTrans` and constrained bonds as forced edges in $E_\pi$ |
| Jointly unrealizable disjoint systems (e.g. anthracene, `include_unions = false`) | Impossible (input matching $M_0$ already witnesses joint realizability) | Requires an explicit conflict policy (see §6) |
| External matching determinism ($M_{\text{ext}}$) | N/A | Deterministic given fixed node order when $G_\pi[V_1 \setminus \bigcup S_i]$ has multiple matchings (for biphenylene and benzocyclobutadiene $M_{\text{ext}}$ is unique) |

### 3.4 Interaction with HMO and Clar

- **`HmoAromaticity`:** Starts from whole connected $\pi$-components of `can_contribute` atoms
  rather than individual rings, so all `V_1` atoms of a fused polycycle already lie in the same
  candidate component. HMO is therefore already unaffected by Defect 1 and already Kekulé-invariant
  on pyrene, biphenylene, benzocyclobutadiene, and benzocyclobutenedione. The only corner case is a
  `#a!` negative bond assertion splitting a fused $\pi$-component when one Kekulé drawing puts a
  double bond on that `#a!` bond and another puts a single bond on it.
- **`ClarAromaticity`:** Under current `RingDouble { partner }`, Clar is also Kekulé-dependent
  (e.g. on phenanthrene, the Clar Kekulé structure `C1=CC=C2C(=C1)C=CC1=CC=CC=C12` gives 2 sextets
  `[12]`, whereas the central-sextet Kekulé structure `C1=CC2=C3C=CC=CC3=CC=C2C=C1` gives 1 sextet
  `[6]`). However, exact Kekulé-invariant Clar perception is a
  stronger problem than maximum independent set on the sextet conflict graph (selecting maximum
  disjoint 6-rings whose joint complement $V_1 \setminus \bigcup R_i$ admits a perfect matching),
  and [267](267-aromaticity-kekule-model-2026-12-10.md) §1 explicitly placed re-kekulizing bonds
  outside a selected Clar sextet out of scope. Clar should therefore remain separate unless
  explicitly brought into scope.

---

## 4. Defect 3: Induced-subgraph `bond_exclusions` and SMILES aromatic-input semantics (Issue #45)

### 4.1 Root cause: induced-subgraph semantics vs. bond-scoped SMILES notation

In `umol`'s IR, an `AromaticSystem` is defined as an **induced subgraph** on its member atom set
$V_S$: every bond $(u, v)$ with $u \in V_S$ and $v \in V_S$ is entailed to be aromatic
(`bond.constraints.aromatic() == Lit(true)`). This invariant is enforced in both
`AromaticityResolver` (`umol-graph/src/ops/resolve/aromaticity.rs:107–127`, rejecting any
`aromatic = false` bond inside a system) and `HueckelAromaticity::recognize_from_rings`
(`umol-graph/src/ops/aromaticity/hueckel.rs:111, 131, 149–152, 187–192, 291–295`):

```rust
let excluded_bonds = bond_exclusions(molecule); // bonds with constraints.aromatic() == Lit(false)
// Disqualifies every individual ring AND every ring union containing both endpoints of an excluded bond.
```

This creates two concrete ingestion failures on valid, Kekulizable SMILES produced by RDKit
(observed across 92 of 66,259 PMechDB reactions in issue #45 and across oxidized flavin reactions
in Rhea/RXNMapper EC 1.3.8, 1.5.1, and 3.5.99.1):

#### 4.1.1 Item 3a — Transannular single bond `-` inside perimeter-aromatic fused systems (regression since 0.9.0)

Bond-scoped aromaticity models (such as RDKit's default model) mark a **bond** aromatic only if it
lies on the perimeter of a simple $4n+2$ cycle:

- **Azulene** (`c1ccc2cccc-2cc1`) and **guaiazulene** (`Cc1ccc(C(C)C)cc2c(C)ccc1-2`): the fused
  5-ring and 7-ring are individually non-$4n+2$, while their 10-atom outer perimeter is $10\pi$.
  The transannular bond `C3a–C8a` is single in every neutral Kekulé structure and lies on no $4n+2$
  simple cycle, so RDKit marks all 10 atoms lowercase aromatic and serializes `C3a–C8a` with an
  explicit `-` (`cccc-2`).
- **Oxidized isoalloxazines / flavins** (`riboflavin`, `FMN`, `FAD`, both neutral `N3H` and
  anionic `[N3-]`, e.g. `Cc1cc2nc3c(=O)[n-]c(=O)nc-3n(...)c2cc1C`): the three 6-rings have $\pi$
  counts `6` (benzene), `7` (center), and `5` (pyrimidinedione); fused perimeters have `11`
  (left+center), `10` (center+right, $4n+2$), and `14` (full tricyclic, $4n+2$). The internal
  `C4a–C10a` bridge is single in every neutral Kekulé structure (`N5=C4a–C10a=N1`) and lies on no
  $4n+2$ simple cycle, so RDKit marks all 14 atoms lowercase aromatic and serializes `C4a–C10a`
  with an explicit `-` (`c-3`).

During SMILES ingestion, the explicit `-` between lowercase atoms asserts
`bond.constraints.aromatic() == Lit(false)`.

- For **inter-system** single bonds connecting *distinct* aromatic systems (`S_1 ≠ S_2`) — biphenyl
  (`c1ccccc1-c1ccccc1`), fluorene (`c1ccc2c(c1)Cc1ccccc1-2`), biphenylene
  (`c1ccc2c(c1)-c1ccccc1-2`), and fluoranthene (`c1ccc2c(c1)-c1cccc3cccc-2c13`) — the endpoints lie
  in disjoint accepted systems, so `excluded_bonds` cleanly prevents false merging.
- For **intra-system transannular chords** (azulene `C3a–C8a`, isoalloxazine `C4a–C10a`), the two
  endpoints must belong to the *same* aromatic system $S$. Under induced-subgraph semantics,
  $u, v \in V_S$ directly contradicts `bond(u, v).aromatic == false`: `excluded_bonds` disqualifies
  every sub-ring and ring union containing $\{u, v\}$, leaving the lowercase atoms with no surviving
  aromatic system (`AromaticValenceFailure`).
- Removing only the `-` (`c1ccc2cccc2cc1`, `...nc3c(=O)[n-]c(=O)nc3n...`) parses cleanly on `main`
  into the exact same 10-atom / 14-atom `AromaticSystem` produced by `umol`'s own
  `Aromatizer` from Kekulé input.

*(Note: `AromaticityFailurePolicy::Keep` does not recover a usable molecule on `c1ccc2cccc-2cc1` —
atoms and bonds retain aromatic flags, no `AromaticSystem` is created, and every ring bond remains
order 1.)*

#### 4.1.2 Item 3b — Lowercase aromatic notation on rings outside `umol`'s model (0.9.0 and `main`)

External SMILES writers differ on which exocyclic double bonds participate in aromaticity (and
RDKit's own aromaticity model changes across releases). For example, RDKit counts exocyclic `=C`
as a $\pi$-contribution and writes quinoid systems in lowercase:

- **p-xylylene:** `C=c1ccc(=C)cc1` (valid Kekulé form: `C=C1C=CC(=C)C=C1`)
- **julolidine iminium:** `COC(c1ccccc1)C1C=CC=C1C=c1cc2c3c(c1)CCC[N+]=3CCC2` (valid Kekulé form:
  `COC(C1=CC=CC=C1)C1C=CC=C1C=C1C=C2CCC[N+]3=C2C(=C1)CCC3`)

Because `umol` treats SMILES lowercase letters as strict `#a` assertions that must directly satisfy
`umol`'s configured `AromaticityModel` rather than as Kekulé-resolvable bond shorthand, both 0.9.0
and `main` raise `AromaticValenceFailure` on these inputs even though they have unique, valid
Kekulé structures.

### 4.2 Design options for Defect 3

Tracking or emulating RDKit's aromaticity model is not viable (different toolkits disagree, and
RDKit's own model shifts across releases). Three clean architectural options exist:

| Property | Option 3a: OpenSMILES Kekulé-shorthand IO mode (recommended) | Option 3b: Relax `bond_exclusions` on intra-union chords in `HueckelAromaticity` | Option 3c: Bond-set `AromaticSystem` IR |
| --- | --- | --- | --- |
| Preserves induced-subgraph `AromaticSystem` IR | **Yes** | **Yes** (if chord `-` is discharged into $S$) | No (replaces atom-set with bond-set) |
| Fixes **3a** (azulene, guaiazulene, oxidized flavins `c-3`) | **Yes** | **Yes** | **Yes** |
| Fixes **3b** (quinoids: p-xylylene, julolidine iminium) | **Yes** | No | No |
| Writer- / release-agnostic (zero RDKit-specific rules) | **Yes** | Partial (only transannular `-`) | Partial |
| Preserves canonical equality with `aromatize(kekule)` | **Yes** | Yes if chord `-` discharged; No if retained | No (`c1ccc2cccc-2cc1` $\ne$ `c1ccc2cccc2cc1`) |
| Rejects genuinely un-kekulizable invalid SMILES (e.g. `c1cccc1`) | **Yes** | **Yes** | **Yes** |
| Semantic cost | Requires an explicit SMILES IO policy (strict vs. re-perceive/kekulize) and depends on Defects 1–2 so Kekulé re-perception is order- and matching-invariant | Makes `bond.constraints.aromatic() == false` mean "non-aromatic except when absorbed as a chord of a Hückel union" | High IR, canonicalization, and subgraph-matching complexity for no valence gain (kekulization already fixes `C3a–C8a` and `C4a–C10a` single) |

**How Option 3a works semantically (OpenSMILES §3.5):**
1. Treat lowercase atoms and aromatic bonds in input SMILES purely as a **Kekulizable valence
   shorthand**: implicit bonds between lowercase atoms may take order `1` or `2`; explicit `-` is
   fixed `1`; explicit `=` is fixed `2`; explicit `:` is `1` or `2`.
2. Resolve a valid Kekulé bond assignment over the lowercase subgraph (rejecting genuinely
   un-kekulizable inputs such as `c1cccc1`).
3. Discard the writer's aromatic flags and perceive aromatic systems solely via `umol`'s configured
   `AromaticityModel` (`derive_from_kekule` / `Aromatizer`).
   - Azulene `c1ccc2cccc-2cc1` $\to$ Kekulé `C1=CC=C2C=CC=C2C=C1` $\to$ 10-atom `AromaticSystem`.
   - Riboflavin/FAD `...nc3c(=O)[n-]c(=O)nc-3n...` $\to$ Kekulé isoalloxazine $\to$ 14-atom
     `AromaticSystem` (dependent on Defect 1!).
   - p-Xylylene `C=c1ccc(=C)cc1` $\to$ Kekulé `C=C1C=CC(=C)C=C1` $\to$ localized quinodimethane
     (`[]` aromatic systems under `daylight()`, no contradiction).
   - Inter-system bridges (biphenyl, fluorene, biphenylene, fluoranthene) $\to$ exact Kekulé bonds
     $\to$ `[6, 6]` / `[6, 10]` (dependent on Defect 2 for biphenylene cross-bridge forms!).

Note the direct synergy with Defects 1 and 2: **Option 3a is only fully canonical and
representation-invariant once `derive_from_kekule` is invariant to atom ordering (Defect 1) and
arbitrary Kekulé matching choice (Defect 2)**, because step 2 may pick any valid Kekulé matching
of the lowercase subgraph.

---

## 5. Reference verification matrix

All SMILES below are concrete, valence-valid inputs under `AromaticityModel::daylight()`:

### 5.1 Defect 1 — atom-ordering & branched-ring invariance (must match identically)

| Case | SMILES | Current | Expected |
| --- | --- | --- | --- |
| Flavin (`C5a=C9a` double, benz-first) | `CC1=CC2=C(C=C1C)N(C)C1=NC(=O)[N-]C(=O)C1=N2` | `[14]` | `[14]` |
| Flavin (`C5a-C9a` single, middle-first) | `CN1C2=CC(C)=C(C)C=C2N=C2C(=O)[N-]C(=O)N=C21` | `[6]` | `[14]` |
| Flavin (`C5a-C9a` single, benz-first) | `CC1=C(C)C=C2N(C)C3=NC(=O)[N-]C(=O)C3=NC2=C1` | `[14]` | `[14]` |
| 5-Deazaflavin (`C5a=C9a` double, benz-first) | `OC1=CC2=C(C=C1)C=C1C(=O)[N-]C(=O)N=C1N2C` | `[14]` | `[14]` |
| 5-Deazaflavin (`C5a-C9a` single, middle-first) | `CN1C2=CC(O)=CC=C2C=C2C(=O)[N-]C(=O)N=C21` | `[6]` | `[14]` |
| 5-Deazaflavin (`C5a-C9a` single, benz-first) | `OC1=CC=C2C=C3C(=O)[N-]C(=O)N=C3N(C)C2=C1` | `[14]` | `[14]` |
| Anthracene (end-first) | `C1=CC=C2C=C3C=CC=CC3=CC2=C1` | `[14]` | `[14]` |
| Anthracene (middle-first) | `C1=C2C=CC=CC2=CC2=CC=CC=C21` | `[10]` | `[14]` |
| Triphenylene ($K_{1,3}$ claw) | `C1=CC=C2C(=C1)C1=CC=CC=C1C1=CC=CC=C21` | `[6, 6, 6]` | `[18]` |

### 5.2 Defect 2 — Kekulé resonance pairs

| Case | SMILES | Current | Option 2a | Option 2b |
| --- | --- | --- | --- | --- |
| Pyrene (central double) | `C1=CC2=C3C(=C1)C=CC1=CC=CC(=C31)C=C2` | `[16]` | `[16]` | `[16]` |
| Pyrene (Clar central single) | `C1=CC2=CC=C3C=CC=C4C=CC(=C1)C2=C34` | `[14]` | `[16]` | `[16]` |
| Benzocyclobutenedione (bridge double) | `O=C1C(=O)C2=C1C=CC=C2` | `[8]` | `[8]` | `[8]` |
| Benzocyclobutenedione (bridge single) | `O=C1C(=O)C2=CC=CC=C12` | `[6]` | `[8]` | `[8]` |
| Biphenylene (Clar) | `C1=CC=C2C(=C1)C1=CC=CC=C21` | `[6, 6]` | `[6, 6]` | `[6, 6]` |
| Biphenylene (cross-bridge doubles) | `C1=CC2=C3C=CC=CC3=C2C=C1` | `[]` | `[]` | `[6, 6]` |
| Benzocyclobutadiene (benzenoid) | `C1=CC=C2C=CC2=C1` | `[6]` | `[6]` | `[6]` |
| Benzocyclobutadiene (cross-bridge double) | `C1=CC2=CC=C2C=C1` | `[]` | `[]` | `[6]` |

### 5.3 Defect 3 — SMILES aromatic inputs with transannular `-` chords and quinoid rings (Issue #45)

| Case | SMILES | `main` (`from_smiles`) | Expected (Option 3a / `daylight()`) |
| --- | --- | --- | --- |
| Azulene (RDKit transannular `-`) | `c1ccc2cccc-2cc1` | Error (atom 0) | `[10]` (canonically equal to `c1ccc2cccc2cc1` and Kekulé) |
| Guaiazulene (RDKit transannular `-`) | `Cc1ccc(C(C)C)cc2c(C)ccc1-2` | Error (atom 1) | `[10]` |
| Isoalloxazine neutral (RDKit `c-2`) | `Cn1c2ccccc2nc2c(=O)[nH]c(=O)nc-21` | Error (atom 1) | `[14]` (canonically equal to Kekulé-aromatized) |
| Isoalloxazine `[N3-]` / riboflavin (RDKit `c-3`) | `Cc1cc2nc3c(=O)[n-]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C` | Error (atom 1) | `[14]` (canonically equal to Kekulé-aromatized) |
| Fluoranthene (inter-system `-`) | `c1ccc2c(c1)-c1cccc3cccc-2c13` | `[6, 10]` | `[6, 10]` |
| Biphenylene (inter-system `-`) | `c1ccc2c(c1)-c1ccccc1-2` | `[6, 6]` | `[6, 6]` |
| Fluorene (inter-system `-`) | `c1ccc2c(c1)Cc1ccccc1-2` | `[6, 6]` | `[6, 6]` |
| p-Xylylene (RDKit quinoid) | `C=c1ccc(=C)cc1` | Error (atom 1) | `[]` (localized `C=C1C=CC(=C)C=C1`, no error) |
| Julolidine iminium (RDKit quinoid) | `COC(c1ccccc1)C1C=CC=C1C=c1cc2c3c(c1)CCC[N+]=3CCC2` | Error (atom 15) | `[6]` (phenyl aromatic; julolidine quinoid localized) |
| Un-kekulizable invalid ring | `c1cccc1` | Error | Error (must remain rejected) |

### 5.4 Negative controls & regressions (must stay invariant)

| Case | SMILES | Expected (`daylight()`) |
| --- | --- | --- |
| `6,7-dihydropteridine` | `C1=NC=NC2=NCCN=C12` | `[]` |
| Quinonoid dihydropterin lactim | `N=C1N=C(O)C2=NCCN=C2N1` | `[]` |
| 2,3-Naphthoquinodimethane | `C=C1C=C2C=CC=CC2=CC1=C` | `[]` |
| Acenaphthenequinone | `O=C1C(=O)C2=CC=CC3=CC=CC1=C32` | `[10]` |
| Acenaphthylene (both Kekulé forms) | `C1=CC2=C3C(=CC=C2)C=CC3=C1`, `C1=CC2=CC=CC3=C2C(=C1)C=C3` | `[10]` |
| Fluoranthene | `C1=CC=C2C3=CC=CC4=CC=CC(=C43)C2=C1` | `[6, 10]` |
| Fluorenone | `O=C1C2=CC=CC=C2C3=CC=CC=C13` | `[6, 6]` |
| Heptafulvalene | `C1=CC=CC=CC1=C2C=CC=CC=C2` | `[]` |
| Perylene | `C1=CC2=C3C(=C1)C1=CC=CC4=C1C(=CC=C4)C3=CC=C2` | `[10, 10]` |
| Pentalene | `C1=CC2=CC=CC2=C1` | `[]` |
| Chlorophyll *a* (`[Mg-2]`-chelated chlorin, `RHEA:38011`) | `C=CC1=C(C)C2=CC3=[N+]4C(=C5C6=C(C(=O)[C@@H]5C(=O)OC)C(C)=C5C=C7C(CC)=C(C)C8=[N+]7[Mg-2]4(N65)N2C1=C8)[C@@H](CCC(=O)OC/C=C(C)/CCC[C@H](C)CCC[C@H](C)CCCC(C)C)[C@@H]3C` | `[]` (no valence error under `daylight()` `AllowList`) |

### 5.5 Property invariants to enforce

1. **Atom-permutation invariance (Defect 1):** For any molecule (both `recognize` / `derive` with
   explicit `#a` contributions and `derive_from_kekule` / `Aromatizer`), permuting atom IDs must
   produce isomorphic perceived aromatic systems whenever `max_unions` is not exceeded.
2. **Kekulé-matching invariance (Defect 2):** For any aromatic molecule aromatized under Hückel and
   re-kekulized across distinct `Kekulizer` node orders, re-running `Aromatizer` should recover the
   same aromatic partition (under Option 2a for boundary-free merged systems; under Option 2b for all
   Kekulé drawings of any conjugated ring system).
3. **SMILES aromatic-spelling invariance (Defect 3, under Option 3a):** For any molecule with a
   valid Kekulé structure, ingesting its Kekulé SMILES and aromatizing under `AromaticityModel`
   must produce a canonically equal molecule to ingesting any valid lowercase/transannular-`-`
   SMILES encoding of the same Kekulé graph (azulene, oxidized flavins, p-xylylene, julolidine
   iminium).
4. **Valence and integrity conservation:** Every `Aromatizer` output must satisfy
   `ValenceInvariantsValidator` and `Molecule::edit().finish()` (including `CisTrans` preservation).

---

## 6. Open design decisions

1. **Scope of Defect 2 (`Option 2a` vs. `Option 2b` vs. Defect 1 alone):**
   - Fixing Defect 1 alone resolves flavins, 5-deazaflavins, anthracene, triphenylene, and general
     atom-order invariance across Hückel perception, while leaving pyrene, benzocyclobutenedione,
     biphenylene, and benzocyclobutadiene Kekulé-dependent.
   - Adding **Option 2a** fixes pyrene and benzocyclobutenedione with zero edits to
     `Aromatizer::plan_transform` and no external bond re-localization.
   - Adding **Option 2b** achieves full Kekulé invariance (adding biphenylene and
     benzocyclobutadiene) at the cost of external $\pi$-component re-localization in `Aromatizer` —
     note that **Option 3a** (re-perceiving aromaticity after Kekulé resolution of input SMILES)
     benefits directly from Option 2b so any Kekulé matching chosen during SMILES ingestion yields
     the exact same aromatic partition.
2. **Defect 3 policy (`Option 3a` vs. `Option 3b`, and default SMILES IO behavior):**
   - Should `Molecule::from_smiles` (or `SmilesIoConfig`) adopt **Option 3a** (interpret SMILES
     lowercase notation as Kekulizable valence shorthand and re-perceive via `AromaticityModel`),
     and if so, should that be the default SMILES ingestion mode or opt-in via a config flag while
     keeping strict assertion-checking available for conformance testing?
   - Clarify intended behavior of `AromaticityFailurePolicy::Keep` when a ring fails perception
     (currently leaves lowercase aromatic flags with all bond orders `1` and no `AromaticSystem`).
3. **Conflict policy for jointly unrealizable disjoint systems under Option 2b:**
   If `include_unions = false` (or a $4n$ polycycle has two disjoint $4n+2$ rings whose joint
   complement $V_1 \setminus (S_1 \cup S_2)$ has no perfect matching, such as outer rings of
   anthracene without unions), should Hückel perception:
   - reject the conflicting pair (paralleling `HueckelAromaticity`'s existing "conflicting combined
     candidates are rejected without an alternative partition search" contract),
   - fall back to the input matching $M_0$ on that component, or
   - leave the partition underdetermined / apply `AromaticityTieBreak`?
4. **Interaction with `RingLimits::max_unions`:**
   Should `enumerate_unions` deduplicate identical atom sets produced by distinct ring subsets in
   bridged cages before counting against `max_unions`?
5. **Clar scope:**
   Confirm that Kekulé-invariant `ClarAromaticity` (selecting maximum disjoint 6-rings with a
   matchable complement) stays out of scope here, matching [267](267-aromaticity-kekule-model-2026-12-10.md) §1.
