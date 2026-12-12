# 267 — Explicit aromaticity model and Kekulé perception

Status: Completed
Date: 2026-12-10
Relates: [058](058-aromaticity-perception-2026-03-11.md),
[247](247-aromatic-system-bonds-2026-11-16.md),
[248](248-explicit-import-repair-2026-11-16.md),
[268](268-stereo-model-perception-2026-12-10.md),
[data-type guide](../docs/development/data-types.md),
[nomenclature guide](../docs/development/nomenclature.md),
[operations guide](../docs/development/operations.md),
[Python API guide](../docs/development/python-api.md)

## 1. Motivation and scope

`AromaticityModel` currently carries only `scope`, `rule`, and `tie_break`. Kekulé-to-aromatic
transfer in `Aromatizer` (`umol-graph/src/ops/transform/aromaticity.rs`) does its perception outside
`AromaticityPerceiver` through `electrons_from_kekule`, which embeds a hardcoded RDKit-style
element/charge table and evaluates ring-bond membership globally rather than per candidate system.
This causes four concrete defects:

1. **Hardcoded chemistry rules outside the model:** `electrons_from_kekule` grants exocyclic
   `Aromatic(0)` exclusively to `Element::C` regardless of the double-bond partner, hardcodes
   `C+ -> Aromatic(0)`, hardcodes lone-pair `Aromatic(2)` for `C- | N | O | S | Se | P | As`, and
   never checks steric planarity (admitting hypervalent ring double bonds such as
   thiophene-1-oxide), ignoring `AromaticityModel::element_scope` (currently `scope`).
2. **Global ring-bond coupling (`rings.contains_bond(double)`):** An atom whose localized double
   bond lies in *any* ring receives `Aromatic(1)` even when evaluating a candidate system that
   omits the double-bond partner. On `6,7-dihydropteridine` (`C1=NC=NC2=NCCN=C12`) and quinonoid
   dihydropterin lactim (`N=C1N=C(O)C2=NCCN=C2N1`), the 6-membered pyrimidine ring claims
   `Aromatic(1)` at both bridgeheads while `Aromatizer::plan_transform` only decrements double
   bonds inside the selected system, leaving the cross-ring `C=N` bonds at order 2 and failing
   `ValenceInvariantsValidator` (`orbital count 10 != electron count 9`). The same coupling causes
   `ClarAromaticity` to select a 6-ring whose double bonds cross into an adjacent ring on
   asymmetric Kekulé naphthalene.
3. **Zero-electron union appendages in `HueckelAromaticity`:** Any connected ring union totaling
   `4n+2` is accepted even when an appended ring adds only `0`-electron atoms to an already-accepted
   aromatic subset. On acenaphthenequinone (`O=C1C(=O)c2cccc3cccc1c23`), naphthalene (`10e`) plus
   the two diketone carbons (`0e` each) forms an invalid 12-atom `10e` union.
4. **Cyclic exocyclic-partner admission and acyclic Kekulé assignments:** Treating a double bond
   whose partner belongs to another ring as an exocyclic `0`-electron substituent breaks
   fluoranthene (`C1=CC=C2C3=CC=CC4=CC=CC(=C43)C2=C1`), fluorenone (`O=C1C2=CC=CC=C2C3=CC=CC=C13`),
   and heptafulvalene (`C1=CC=CC=CC1=C2C=CC=CC=C2`) whenever carbon is allowed as an exocyclic
   partner. Assigning Kekulé aromatic contributions to acyclic atoms also causes phenol
   (`OC1=CC=CC=C1`) to fail under `ClarAromaticity` with `ClarError::NonBenzenoid` because acyclic
   `-OH` receives `Aromatic(2)`.

### Scope boundaries

- **In scope:** adding `AtomView::steric_number` in `umol-graph-ir` (shared with
  [268](268-stereo-model-perception-2026-12-10.md)); renaming `AromaticityModel::scope` to
  `element_scope` and adding `exocyclic_scope`; enforcing both uniformly across
  `AromaticityPerceiver` (`HueckelAromaticity`, `HmoAromaticity`), `AromaticityResolver`,
  `AromaticityConformanceValidator`, and `Aromatizer`; forbidding zero-electron union appendages in
  `HueckelAromaticity`; moving steric-number-based, system-scoped Kekulé perception into
  `AromaticityPerceiver::derive_from_kekule` across Hückel, HMO, and Clar; retiring
  `electrons_from_kekule`; cleaning up leftover `AromaticityPerceiver` field/local/variant-binding
  names; updating `umol-py`, normative docs, and unit/property tests.
- **Out of scope:** coupling `AromaticityPerceiver` or `Aromatizer` to `ValenceModel`; editing
  `ValenceModel`, `AtomTypeRegistry`, or `ValenceTable`; explicit import repair of non-conforming
  external inputs ([248](248-explicit-import-repair-2026-11-16.md)); stereo perception
  ([268](268-stereo-model-perception-2026-12-10.md)); re-kekulizing bonds outside a selected Clar
  sextet.

## 2. Settled design

### 2.1 `AromaticityModel` and presets

`AromaticityModel` renames `scope` to `element_scope` (aligning with `HueckelAromaticity` and
`HmoAromaticity`) and adds `exocyclic_scope`, controlling which acyclic double-bond partners
permit a ring atom to contribute `Aromatic(0)`:

```rust
#[derive(Debug, Clone, PartialEq)]
pub struct AromaticityModel {
    pub element_scope: ElementScope,
    pub exocyclic_scope: ElementScope,
    pub rule: AromaticityRule,
    pub tie_break: AromaticityTieBreak,
}
```

Preset values:

| Preset | `element_scope` | `exocyclic_scope` | `rule` | `tie_break` |
| --- | --- | --- | --- | --- |
| `AromaticityModel::daylight()` | `AllowList([C, N, O, S, Se, As])` | `AllowList([O, N, S, Se])` | `Hueckel` (`min_ring_size: 3`) | `MinElectronCount` |
| `AromaticityModel::mdl()` | `AllowList([C, N])` | `AllowList([])` | `Hueckel` (`min_ring_size: 6`) | `MinElectronCount` |
| `AromaticityModel::permissive()` | `Any` | `Any` | `Hueckel` (`min_ring_size: 3`) | `MinElectronCount` |

`ValenceModel` and `AromaticityModel` remain strictly orthogonal on `ChemistryModel`:

- `exocyclic_scope = AllowList([])` on `AromaticityModel::mdl()` rejects exocyclic-double-bond
  `#a0` (such as 2-pyridone and tropone) while still admitting vacant-orbital `#a0` on in-scope
  elements without an incident double bond (such as tropylium `C+`, which in `CountsValence`
  shifts to `[B]`'s primary `aromatic_valences = [0]`).
- `[C].fallback_aromatic_valences = [0]` stays in `mdl-valence-table.toml` untouched (frozen table;
  also needed when pairing `ValenceModel::mdl()` with `AromaticityModel::daylight()` or
  `AromaticityModel::permissive()`).

### 2.2 Uniform exocyclic `#a0` check in `AromaticityPerceiver`

`AromaticityPerceiver` stays a valence-free `pub enum` constructed solely from `&AromaticityModel`,
preserving `new`, `recognize`, and `derive` unchanged. Both rule engines carrying `ElementScope`
gain `exocyclic_scope`:

```rust
pub struct HueckelAromaticity {
    pub element_scope: ElementScope,
    pub exocyclic_scope: ElementScope,
    pub ring_limits: RingLimits,
}

impl HueckelAromaticity {
    pub fn new(
        element_scope: ElementScope,
        exocyclic_scope: ElementScope,
        ring_limits: RingLimits,
    ) -> Self;
}

pub struct HmoAromaticity {
    pub element_scope: ElementScope,
    pub exocyclic_scope: ElementScope,
    pub stabilization_threshold: f64,
}

impl HmoAromaticity {
    pub fn new(
        element_scope: ElementScope,
        exocyclic_scope: ElementScope,
        stabilization_threshold: f64,
    ) -> Self;
}
```

A shared `pub(super)` helper (`exocyclic_double_bonds_in_scope(molecule, rings, exocyclic_scope,
atom)`) in `ops/aromaticity.rs` applies whenever an atom contributes `Aromatic(0)` in
`HueckelAromaticity` or `HmoAromaticity`:

- **0 incident localized double bonds** (`order == NumForm::Lit(2)`): vacuously `true`
  (vacant-orbital `#a0` such as `B`, `C+`, `Si+`, `P+`, `Ga`, `Ge+`; unaffected by
  `exocyclic_scope`).
- **1 incident localized double bond `u=v`:** `true` iff `!rings.contains_atom(v)` (the partner is
  acyclic, not a member of any ring in `rings`) **and** `exocyclic_scope` accepts `v` (`Any`
  without inspecting `v`'s element; `AllowList(elements)` requiring `ElementForm::Lit(e)` in
  `elements`).
- **2 or more incident localized double bonds:** `false` (cumulated).

Because `AromaticityPerceiver` owns this check, `AromaticityPerceiver`, `AromaticityResolver`,
`AromaticityConformanceValidator`, and `Aromatizer` enforce identical exocyclic semantics: for
example, `O=c1cccc[nH]1` is rejected under `AromaticityModel::mdl()` and `C=c1cccc[nH]1` is
rejected under `AromaticityModel::daylight()` across resolution, validation, and aromatization.

`ClarAromaticity` remains benzenoid-only (all-carbon 6-rings): each member of a candidate sextet
must be `Element::C` contributing `Aromatic(1)` (6 × 1 = 6 π-electrons). `Aromatic(0)` does not
form a Clar sextet.

### 2.3 Hückel union electron-increase rule

In `HueckelAromaticity`, candidate systems are evaluated in two phases:

1. Eligible single rings (size within `ring_limits`, in `element_scope`, no `#a!` bond spanning
   the ring, all members contributing under `electrons_in` and `exocyclic_double_bonds_in_scope`)
   are tested against `4n+2`.
2. Connected ring unions (`include_unions`, `2..=max_ring_count`) are sorted by ascending atom
   count and evaluated in order. A union `U` is accepted iff `4n+2` holds **and**
   `electrons(U) > electrons(A)` for every already-accepted proper subset `A ⊂ U`.

Sorting unions by atom count guarantees every accepted proper subset `A ⊂ U` (`|A| < |U|`) is
decided before `U`. Because every aromatic contribution is non-negative, `electrons(U) >
electrons(A)` is equivalent to requiring `U \ A` to contribute at least one π-electron.

- **Acenaphthenequinone** (`O=C1C(=O)C2=CC=CC3=CC=CC1=C32`): naphthalene (`10e`) is accepted; the
  5-ring fails; the 12-atom union (`10e == 10e`) fails → `[10]`.
- **Naphthalene** (`10 > 6`), **azulene** (`10e`, no accepted subset), **2-quinolone** (`10 > 6`),
  **benzotropone** (`10 > 6`), and **pyrene** (`14 > 10 > 6`, merged `[16]`) are preserved.
- **Single `2e` (`n = 0`) rings:** cyclopropenone (`[1,1,0]`) and squaric acid (`[1,1,0,0]`) pass
  as single rings; by the same rule, the 4-ring of benzocyclobutenedione (`[1,1,0,0]`) and 5-ring
  of anhydrous ninhydrin (`[1,1,0,0,0]`) pass as `2e` single rings and merge with their fused
  benzene ring under `merge_overlapping_aromatic_systems` (matching Daylight/RDKit Hückel).

### 2.4 Steric-number Kekulé perception in `AromaticityPerceiver` and thin `Aromatizer`

All Kekulé perception moves into `AromaticityPerceiver`, eliminating `ValenceModel` coupling and
retiring `electrons_from_kekule`:

```rust
impl AromaticityPerceiver {
    pub fn derive_from_kekule(
        &self,
        molecule: &Molecule,
        config: AromaticityConfig,
    ) -> Result<Solution<AromaticityDerivation, AromaticityContradiction>, AromaticityError>;
}
```

`Aromatizer` keeps its exact owned, lifetime-free shape and `&AromaticityModel` constructors (exact
mirror of `StereoAdder { perceiver: StereoPerceiver, config }`):

```rust
#[derive(Clone, Debug)]
pub struct Aromatizer {
    perceiver: AromaticityPerceiver,
    config: AromaticityConfig,
}

impl Aromatizer {
    pub fn new(model: &AromaticityModel) -> Self;
    pub fn with_config(model: &AromaticityModel, config: AromaticityConfig) -> Self;
}
```

`Aromatizer::plan_transform` calls `self.perceiver.derive_from_kekule(molecule, self.config)`,
converts `Solution::Underdetermined` to `AromatizeError::Underdetermined`, reports any
inconsistencies as `AromatizeError::Contradiction`, skips perceived systems that match an already
stored `AromaticSystem`, and translates newly perceived systems into `Edits` (lowering internal
double bonds to single, decrementing donor `lone_pairs`, checking `ValenceInvariantsValidator` and
retained assertions, and discharging realized `#a` assertions). Dropping `Aromatizer`'s legacy
blanket `aromatic_systems().count() > 0` no-op guard makes `Aromatizer` handle mixed stored +
Kekulé molecules (such as `c1ccccc1-C2=CC=CC=C2`) while remaining an idempotent no-op on wholly
aromatized conforming inputs and rejecting non-conforming stored systems.
`Transform::aromatize{,_into}`, `AromaticityResolver`, `AromaticityConformanceValidator`, and
Python `Molecule.aromatize{,_into}` keep their `&AromaticityModel` signatures unchanged.

#### Stored systems and per-atom Kekulé classification (VSEPR orbital-planarity invariant)

Checking all 46 `#a` entries in `default-registry.toml`, local Kekulé π-eligibility reduces to one
element-agnostic planarity condition using `AtomView::steric_number`
(`total_degree + lone_pairs + dative_degree`, defined in §4 S0a and
[268](268-stereo-model-perception-2026-12-10.md)): after contributing `0`, `1`, or `2` π-electrons
to one perpendicular `p_z` orbital, the atom retains exactly **3 in-plane domains** (trigonal-planar
`sp²` geometry).

`derive_from_kekule` checks stored bond assertions (`check_aromatic_bonds`) and precomputes a
private `KekuleContribution` for each atom:

```rust
enum KekuleContribution {
    NotAromatic,
    Fixed(AromaticValence),
    RingDouble { partner: AtomId },
}
```

Because exocyclic `#a0` requires `!rings.contains_atom(partner)`, endocyclic double bonds and
exocyclic double bonds are **strictly disjoint** — no atom can switch between `Aromatic(1)` and
`Aromatic(0)` across candidate systems:

1. **Atoms already in a stored `AromaticSystem`:** read their contribution via
   `read_aromatic_valence` (`Fixed(Aromatic(e))`, reporting `Underdetermined` or `Inconsistency`
   identically to `AromaticityPerceiver::derive`). `check_aromatic_systems` verifies every stored
   system is reproduced with equal members and compatible attributes (so wholly-aromatized
   conforming molecules reproduce their stored systems, disjoint mixed molecules aromatize the
   remaining Kekulé rings, and non-conforming stored systems or stored rings fused to a newly
   aromatizing Kekulé ring report `AromaticSystemFailure`).
2. **Acyclic atoms (`!rings.contains_atom(atom)`):** `NotAromatic` (acyclic atoms never enter
   aromatic systems during aromatization; their undetermined fields do not underdetermine
   perception).
3. **Negative aromatic evidence (`#a!`):** `NotAromatic`.
4. **Incident localized bond orders:** any non-literal bond order yields `Underdetermined`; any
   bond order `> 2` or two or more double bonds yields `NotAromatic`.
5. **Required literal ring-atom fields:** `implicit_hydrogens`, `lone_pairs`, and
   `unpaired_electrons.count` must be literal so `steric_number` and `unpaired` are determined
   (missing literals yield `Underdetermined`; `charge` and `isotope` are not required to be literal
   for contribution classification).
6. **One localized double bond `u=v`:**
   - `!rings.contains_atom(v)` (`v` is acyclic): `Fixed(AromaticValence::Aromatic(0))` if
     `unpaired == 0 && steric_number == 3`, else `NotAromatic`. (`HueckelAromaticity` /
     `HmoAromaticity` subsequently enforce `exocyclic_double_bonds_in_scope`.) Excludes
     thiophene-1-oxide and phosphole oxides (`steric_number == 4`).
   - `rings.contains_atom(v)` (`v` is in a ring): `RingDouble { partner: v }` if
     `rings.contains_bond(bond)` and `steric_number + unpaired == 3`, else `NotAromatic`. Covers
     closed-shell `sp²` double-bond atoms (`C=C`, `C=N`, `N+`, `O+`, `S+`, `P`, `As`, `Si`, `B-`,
     dative `N #v2 #a #d`) and in-plane σ-radicals (`C #u #v2 #a`); excludes hypervalent `P(V)` /
     `S(IV)` (`steric_number >= 4`) and acyclic inter-ring bridges (`heptafulvalene`, where
     `!rings.contains_bond(bond)`).
7. **All single bonds:**
   - If `lone_pairs >= 1` and `steric_number + unpaired == 4` (moving 1 lone pair into `p_z` leaves
     3 in-plane domains): `Fixed(AromaticValence::Aromatic(2))`. Covers pyrrole `N`, furan `O`,
     thiophene `S`, `Se`, `P`, `As`, `C-`, `N-`, `Si2-`, `B2-`, and σ-pyrrolyl `N #u #v2 #a2`;
     excludes sulfuranes (`steric_number == 5`), `P+` (`steric_number == 3`), and singlet carbenes
     (`steric_number == 3`).
   - Else if `unpaired == 0 && steric_number == 3` (vacant `p_z` orbital):
     `Fixed(AromaticValence::Aromatic(0))`. Covers `B`, `C+`, `Si+`, `Ga`, `Ge+`, dative
     `B #v2 #a #t`, phosphirenylium `P+ #n #v2`, and singlet aromatic carbenes (cyclopropenylidene,
     NHC); excludes `sp³` `CH2`, `C(R)4`, `SiH2`, `[NH2+]`, and 4-coordinate `B(R)3·L`
     (`steric_number == 4`).
   - Else `NotAromatic`.
8. **Non-literal `element` checks on geometrically eligible atoms:**
   - When the active rule inspects the atom's element (non-empty `AllowList` on `element_scope`,
     `Hmo`, or `Clar`), a non-literal `element` on a geometrically eligible non-stored ring atom
     yields `Solution::Underdetermined`. `Hueckel` with `ElementScope::Any` does not inspect
     `element` (matching `recognize`), and `AllowList([])` rejects deterministically.
   - For an acyclic double-bond `Fixed(Aromatic(0))` atom, when `exocyclic_scope` is a non-empty
     `AllowList`, a non-literal `element` on the acyclic partner `v` yields
     `Solution::Underdetermined`; `ElementScope::Any` leaves `v`'s element uninspected, and
     `AllowList([])` rejects deterministically.

Element and exocyclic-partner filtering come solely from `AromaticityModel::{element_scope,
exocyclic_scope}`, and `Aromatizer`'s existing `ValenceInvariantsValidator` check rejects any
planned system violating physical electron/orbital conservation.

#### System-scoped perception and transfer conservation

Internal `AromaticityPerceiver::recognize_from_rings` and rule-level `recognize_from_rings`
accept two closures (replacing the single-caller `recognize_with_exclusions` wrappers):

- `can_contribute(atom) -> bool`: true for `Fixed(Aromatic(_))` and `RingDouble { .. }`.
- `electrons_in(atom, members) -> AromaticValence`: returns `Fixed(v)` directly, and for
  `RingDouble { partner }` returns `Aromatic(1)` iff `partner ∈ members` (else `NotAromatic`).

Existing `recognize`, `derive`, and `derive_from_rings` pass constant wrappers over `electrons_at`.

This establishes one transfer-conservation invariant across all three rules: every atom
contributing `Aromatic(1)` from a localized double bond `u=v` in a perceived system `S` has
`v ∈ S`, so `Aromatizer` decrements `u=v` from order 2 to order 1 for both endpoints simultaneously.

- **Hückel:** `eligible` rings are filtered using `can_contribute` (so asymmetric Kekulé
  naphthalene keeps both 6-rings eligible for `enumerate_unions` to construct the 10-atom union
  where all double-bond partners lie inside `S`), while each candidate single ring or union `S` is
  evaluated with `electrons_in(_, S)` and `exocyclic_double_bonds_in_scope`. Because contributions
  are monotone under union and unique per atom, `merge_overlapping_aromatic_systems` never conflicts
  or loses a partner.
- **HMO:** connected π-components over `can_contribute` atoms in `element_scope` are pruned to a
  fixed point by removing any atom whose `electrons_in(atom, component)` is `NotAromatic` (or fails
  `exocyclic_double_bonds_in_scope`) and re-splitting disconnected fragments, retaining only
  components that contain a complete ring from `rings` (matching `candidate_components`, so acyclic
  polyene remnants after excluding a ring atom are not evaluated as aromatic). Every surviving
  component preserves `v ∈ S`.
- **Clar:** each candidate 6-ring `R` checks `electrons_in(atom, R) == Aromatic(1)` for all 6
  carbon atoms, so Clar selects only sextets whose three localized double bonds lie inside `R`
  (preventing `ValenceMismatch` on asymmetric Kekulé naphthalene).

After `recognize_from_rings` and `check_aromatic_systems` run, `derive_from_kekule` checks each newly
perceived system's members against their asserted `#a` evidence and appends
`AromaticityInconsistency::AromaticValenceMismatch` with prospective `AromaticSystemId` starting at
`molecule.aromatic_systems().count()` when incompatible (stored systems are already checked via
`read_aromatic_valence` and `check_aromatic_systems`).

### 2.5 Perceiver naming cleanup

Keep the existing `<Method><Domain>` variant type names (`HueckelAromaticity`, `HmoAromaticity`,
`ClarAromaticity`, matching `CountsValence` and `AtomTypingValence` per the
[nomenclature guide](../docs/development/nomenclature.md)), and clean up leftover names from the
earlier `AromaticityPerception -> AromaticityPerceiver` and `*Model -> *Aromaticity` renames:

- Rename struct fields and locals holding an `AromaticityPerceiver` from `perception` to
  `perceiver` (`AromaticityResolver`, `AromaticityConformanceValidator`, `Aromatizer`, and
  `ops/aromaticity.rs` / `tests/matching/mod.rs` tests). Leave
  `AromaticityResolveConfig::perception: AromaticityConfig` unchanged (it holds the nested config
  struct inside `ResolveConfig::aromaticity`, not a perceiver).
- Replace the inconsistent variant-payload bindings (`m`, `model`, `rule`) and test fixture names
  (`daylight_model`, `mdl_model`, `permissive_model`, `hmo_model`) across `ops/aromaticity.rs`,
  `ops/aromaticity/{hueckel,hmo,clar}.rs`, and `ops/resolve/aromaticity.rs` with method names
  (`hueckel`, `hmo`, `clar`) or `perceiver`.
- Record `*Perceiver` in the Suffixes table of
  [nomenclature.md](../docs/development/nomenclature.md) and list `StereoPerceiver` alongside
  `AromaticityPerceiver` under *Perception*.

### 2.6 Reference cases

Expected `Aromatizer` system sizes:

| Molecule | SMILES | `daylight()` | `mdl()` | `permissive()` | `Hmo` (`daylight` scope) | `Clar` |
| --- | --- | --- | --- | --- | --- | --- |
| `6,7-dihydropteridine` | `C1=NC=NC2=NCCN=C12` | `[]` | `[]` | `[]` | 8-atom ring π-component (valid valence) | `ClarNonBenzenoid` |
| Quinonoid dihydropterin lactim | `N=C1N=C(O)C2=NCCN=C2N1` | `[]` | `[]` | `[]` | `HmoMissingParameters` (`(C,0)`); `[]` when `exocyclic_scope = []` | `ClarNonBenzenoid` |
| Fluoranthene | `C1=CC=C2C3=CC=CC4=CC=CC(=C43)C2=C1` | `[6, 10]` | `[6, 10]` | `[6, 10]` | `[16]` | `[12]` (2 sextets) |
| Fluorenone | `O=C1C2=CC=CC=C2C3=CC=CC=C13` | `[6, 6]` | `[6, 6]` | `[6, 6]` | `HmoMissingParameters` (`(C,0)`) | `[12]` (2 sextets) |
| Acenaphthenequinone | `O=C1C(=O)C2=CC=CC3=CC=CC1=C32` | `[10]` | `[10]` | `[10]` | `HmoMissingParameters` (`(C,0)`) | `[6]` |
| Heptafulvalene | `C1=CC=CC=CC1=C2C=CC=CC=C2` | `[]` | `[]` | `[]` | `[]` | `[]` |
| Heptafulvene | `C=C1C=CC=CC=C1` | `[]` | `[]` | `[7]` | `[]` | `[]` |
| 2-Pyridone | `O=C1C=CC=CN1` | `[6]` | `[]` | `[6]` | `HmoMissingParameters` (`(C,0)`) | `ClarNonBenzenoid` |
| Tropone | `O=C1C=CC=CC=C1` | `[7]` | `[]` | `[7]` | `HmoMissingParameters` (`(C,0)`) | `[]` |
| 2-Thiopyridone / 2-iminopyridine | `S=C1C=CC=CN1`, `N=C1C=CC=CN1` | `[6]` | `[]` | `[6]` | `HmoMissingParameters` (`(C,0)`) | `ClarNonBenzenoid` |
| Thiophene-1-oxide | `O=S1C=CC=C1` | `[]` | `[]` | `[]` | `[]` | `[]` |
| Tropylium cation | `[CH+]1C=CC=CC=C1` | `[7]` | `[7]` | `[7]` | `HmoMissingParameters` (`(C,0)`) | `[]` |
| Phenol | `OC1=CC=CC=C1` | `[6]` | `[6]` | `[6]` | `[6]` | `[6]` |
| Naphthalene (asymmetric Kekulé) | `C1=CC2=CC=CC=C2C=C1` | `[10]` | `[10]` | `[10]` | `[10]` | `[6]` |
| Pyrene | `C1=CC2=C3C(=C1)C=CC4=CC=CC(=C43)C=C2` | `[16]` | `[16]` | `[16]` | `[16]` | `[12]` (2 sextets) |

*(Note on `Hmo` + `O=C1...`: when `exocyclic_scope` admits `O`, `C1` contributes `Aromatic(0)` and
`VanCatledgeParams` has no `(C, 0)` entry, returning `AromatizeError::Setup(HmoMissingParameters)`
as before; when `exocyclic_scope` excludes `O`, `exocyclic_double_bonds_in_scope` excludes `C1`
cleanly.)*

### 2.7 Rejected alternatives

- **Pulling `ValenceModel` into `Aromatizer` or `AromaticityPerceiver`:** Forces either two models
  on `Aromatizer` (manufacturing a Python `ValenceModel` storage refactor and splitting Kekulé
  perception from `AromaticityPerceiver`), `&ChemistryModel` on component engines (breaking the
  per-sub-model precedent of `AromaticityResolver` / `AromaticityConformanceValidator`), or an
  unused `&ValenceModel` on resolver and validator — all unnecessary once Kekulé planarity is
  expressed directly via `AtomView::steric_number`.
- **Borrowing models (`Aromatizer<'a>`):** Breaks the invariant that every `Transformer` in
  `umol-graph` is a lifetime-free owned snapshot.
- **Adding `#D3` degree constraints to `default-registry.toml`:** `default-registry.toml` has zero
  `#D` constraints across 4,848 lines; `#D` denotes explicit localized degree rather than
  hybridization, and `ValenceResolver` does not discharge `#D`, so `meet(row)` would inject
  spurious `#D3` constraints into resolved molecules.
- **Atom-type-level scoping on `AromaticityModel`:** Over-granular compared to
  `AtomView::steric_number` + `AromaticityModel::{element_scope, exocyclic_scope}`.
- **Restricting `AromaticityModel::permissive().exocyclic_scope` to `[O, N, S, Se]`:** Masked the
  cyclic-partner and zero-electron-union bugs on fluoranthene instead of fixing them.
- **Forbidding adjacent `#a0` atoms in single Hückel rings:** Would break genuine `2π` aromatic
  rings such as squaric acid (`[1,1,0,0] = 2e`).
- **Removing `[C].fallback_aromatic_valences = [0]` from `mdl-valence-table.toml`:** Couples a
  frozen valence table to one aromaticity preset and breaks combining `ValenceModel::mdl()` with
  `AromaticityModel::daylight()` or `AromaticityModel::permissive()`.

## 3. Cross-crate, Python, documentation, and test consequences

### `umol-graph-ir`

- Additive public API: `AtomView::dative_degree(&self) -> NumForm` and
  `AtomView::steric_number(&self) -> Option<NumForm>` (shared with
  [268](268-stereo-model-perception-2026-12-10.md); Rust-only).

### `umol-graph`

- Breaking public API updates:
  - `AromaticityModel`: rename `pub scope` to `pub element_scope`; add `pub exocyclic_scope:
    ElementScope`; update `daylight()`, `mdl()`, `permissive()`.
  - `HueckelAromaticity`: add `pub exocyclic_scope: ElementScope`; update `HueckelAromaticity::new`.
  - `HmoAromaticity`: add `pub exocyclic_scope: ElementScope`; update `HmoAromaticity::new`.
- Additive public API updates:
  - `AromaticityPerceiver::derive_from_kekule(&self, molecule: &Molecule, config: AromaticityConfig)`.
- Unchanged public APIs: `Aromatizer`, `Transform::aromatize{,_into}`, `AromaticityResolver`,
  `AromaticityConformanceValidator`, `ValenceModel`, `AtomTypeRegistry`, `ValenceTable`.
- Internal updates: generalize `AromaticityPerceiver::{derive_from_rings, recognize_from_rings}`
  for candidate-system contributions; add `pub(super)` `exocyclic_double_bonds_in_scope`; delete
  `electrons_from_kekule`; rename `AromaticityPerceiver` fields/locals (`perception -> perceiver`)
  and variant bindings (`m`/`model`/`rule` -> `hueckel`/`hmo`/`clar`).

### `umol-py`

Following the [Python API guide](../docs/development/python-api.md):

- `AromaticityModel`: rename read-only `scope` to `element_scope`, add read-only
  `exocyclic_scope: ElementScope`, update constructor to `AromaticityModel(*, element_scope,
  exocyclic_scope, rule, tie_break=AromaticityTieBreak.Strict)` (both scopes required, since
  `ElementScope` has no default), update `__repr__`, and reflect the updated `daylight()`,
  `mdl()`, and `permissive()` presets.
- `Molecule.aromatize(model, *, config=None)`, `Molecule.aromatize_into(model, *, config=None)`,
  and `ValenceModel` remain unchanged.
- Update `umol-py/tests/`.

### Documentation and tests

- Update [operations guide](../docs/development/operations.md),
  [Python API guide](../docs/development/python-api.md), and
  [nomenclature guide](../docs/development/nomenclature.md) (`*Perceiver` in the Suffixes table;
  `StereoPerceiver` under *Perception*) for `AromaticityModel::{element_scope, exocyclic_scope}`
  and steric-number Kekulé perception.
- Unit tests in `umol-graph`: cover every reference case in §2.6, resolver/validator/aromatizer
  parity on `exocyclic_scope` (`O=c1cccc[nH]1` under `mdl()`, `C=c1cccc[nH]1` under `daylight()`
  vs. `permissive()`), vacant `#a0` (`B`, `C+`, `P+`, NHC, `B #v2 #a #t`) vs. `sp³`
  `CH2`/`C(R)4`/`SiH2`/`B(R)3·L`, hypervalent rejections (`thiophene-1-oxide`, sulfuranes),
  radicals (`phenyl`, σ-pyrrolyl), and Hückel/HMO/Clar transfer conservation.
- Property tests in `umol-graph/tests/property/transform/aromaticity.rs`: assert
  `ValenceInvariantsValidator` conformance on every aromatized output across all three rules.

## 4. Staged implementation plan

Foundation-first, additive-before-breaking. Every stage ends with a green workspace build and test
suite (`cargo test --workspace`, feature-gated property and conformance tests, and
`maturin develop` + `pytest -q umol-py/tests` under `umol-py/.venv` Python 3.13 whenever `umol-py`
is touched).

### S0 — Foundation primitive

- **S0a** *(done)* — `AtomView::steric_number` (`umol-graph-ir/src/ir/view/atom.rs`) — **additive (green)** `[dep: none]`
  - Add `pub fn dative_degree(&self) -> NumForm` (incident dative-bond count) and
    `pub fn steric_number(&self) -> Option<NumForm>` computing
    `total_degree + lone_pairs + dative_degree` (the VSEPR $m + n$ steric number: bonded σ-domains
    plus lone pairs; Sidgwick & Powell, *Proc. R. Soc. Lond. A* **176**, 153–180, 1940; Gillespie &
    Nyholm, *Q. Rev. Chem. Soc.* **11**, 339–380, 1957; Gillespie, *Molecular Geometry*, 1972;
    Gillespie & Hargittai, *The VSEPR Model of Molecular Geometry*, 1991; unpaired electrons are
    excluded because VSEPR treats them as half-domains and are checked separately by callers).
  - Add unit tests covering localized bonds, implicit hydrogens, lone pairs, multicenter bonds,
    dative bonds (`B #v2 #a #t`, `N #v2 #a #d`, `B(R)3·L`, `SiF4·NH3`), and undetermined or
    contradictory fields.
  - *(Shared foundation also consumed by [268](268-stereo-model-perception-2026-12-10.md);
    implementing it in S0 keeps 267 self-contained.)*

### S1 — `AromaticityModel` scopes, `AromaticityPerceiver` rules, and caller migration

One breaking public API surface (`AromaticityModel`, `HueckelAromaticity::new`,
`HmoAromaticity::new`) paired with full Rust and Python caller migration in the same stage.

- **S1a** *(done)* — `AromaticityModel` scopes and presets (`umol-graph/src/ops/model.rs`) — **breaking (red→green in S1)** `[dep: none]`
  - Rename `AromaticityModel::scope` to `element_scope` and add `pub exocyclic_scope: ElementScope`.
  - Update presets: `daylight()` (`AllowList([O, N, S, Se])`), `mdl()` (`AllowList([])`),
    `permissive()` (`Any`).
  - Update unit tests in `umol-graph/src/ops/model.rs`.
- **S1b** *(done)* — Perceiver exocyclic rule, Hückel union rule, system-scoped evaluation, and `derive_from_kekule` (`umol-graph/src/ops/aromaticity.rs`, `hueckel.rs`, `hmo.rs`, `clar.rs`) — **breaking (red→green in S1)** `[dep: S0a, S1a]`
  - Add shared `pub(super)` `exocyclic_double_bonds_in_scope(molecule, rings, exocyclic_scope, atom)`
    in `ops/aromaticity.rs`.
  - Add `pub exocyclic_scope: ElementScope` and update `::new` on `HueckelAromaticity` and
    `HmoAromaticity`; wire `AromaticityPerceiver::new`.
  - Enforce `exocyclic_double_bonds_in_scope` on `Aromatic(0)` atoms in `HueckelAromaticity` and
    `HmoAromaticity`; tighten `ClarAromaticity` sextet members to `Aromatic(1)`.
  - Implement Hückel's union electron-increase rule in `HueckelAromaticity` (evaluate single rings
    first, then unions in ascending atom-count order; accept `U` only when `electrons(U) >
    electrons(A)` for every already-accepted proper subset `A ⊂ U`).
  - Generalize `pub(crate)` `AromaticityPerceiver::recognize_from_rings` and rule-level
    `recognize_from_rings` to accept `(can_contribute, electrons_in)` and retire the single-caller
    `recognize_with_exclusions` wrappers (Hückel builds `eligible` rings via `can_contribute` and
    evaluates each candidate system via `electrons_in`; HMO prunes outside-partner atoms to a fixed
    point; Clar requires `electrons_in(_, ring) == Aromatic(1)`). Preserve `recognize`, `derive`,
    and `derive_from_rings` via constant wrappers.
  - Add `pub fn derive_from_kekule(&self, molecule: &Molecule, config: AromaticityConfig)` on
    `AromaticityPerceiver`, handling stored systems via `read_aromatic_valence` +
    `check_aromatic_bonds` + `check_aromatic_systems`, classifying non-stored ring atoms via
    private `KekuleContribution`, `AtomView::steric_number`, `unpaired_electrons`, and rule-scoped
    non-literal `element` checks, and checking newly perceived members' `#a` assertions against
    prospective `AromaticSystemId`s starting at `molecule.aromatic_systems().count()`.
  - Add unit tests covering `exocyclic_scope` enforcement (`O=c1cccc[nH]1` under `mdl()`,
    `C=c1cccc[nH]1` under `daylight()` vs. `permissive()`, tropylium `C+` under `mdl()`),
    zero-electron union rejection (acenaphthenequinone), `2e` single rings (cyclopropenone, squaric
    acid), and `derive_from_kekule` across Hückel, HMO, and Clar.
- **S1c** *(done)* — `AromaticityModel` caller migration across `umol-graph` and `umol-py` — **restores green for S1** `[dep: S1a, S1b]`
  - Migrate all `AromaticityModel` literals and tests in `umol-graph`
    (`ops/resolve.rs`, `ops/resolve/aromaticity.rs`, `ops/validate/aromaticity.rs`,
    `ops/transform/aromaticity/tests/aromatizer.rs`, `ingest.rs`, `parse.rs`,
    `tests/property/resolve.rs`, `tests/property/transform/aromaticity.rs`, `tests/matching/mod.rs`),
    adding resolver and validator tests for `exocyclic_scope` parity.
  - Update `umol-py/src/model/aromaticity.rs`, `umol-py/src/model.rs`, and
    `umol-py/tests/{test_model,test_molecule,test_reaction,test_resolve}.py` for
    `AromaticityModel(*, element_scope, exocyclic_scope, rule, tie_break=...)`, getters, `__repr__`,
    and presets.

### S2 — Rewire `Aromatizer` and retire `electrons_from_kekule`

Non-breaking public API; the workspace stays green after each subitem.

- **S2a** *(done)* — Delegate `Aromatizer` to `AromaticityPerceiver::derive_from_kekule` (`umol-graph/src/ops/transform/aromaticity.rs`) — **additive/internal rewire (green)** `[dep: S1b]`
  - Replace `Aromatizer::plan_transform`'s perception logic and legacy
    `aromatic_systems().count() > 0` guard with
    `self.perceiver.derive_from_kekule(molecule, self.config)`, skipping already-stored systems
    and planning edits for newly perceived systems only; delete `electrons_from_kekule`.
  - Keep `Aromatizer`'s owned struct, constructors (`new(&AromaticityModel)`,
    `with_config(&AromaticityModel, AromaticityConfig)`), `Transform::aromatize{,_into}`, and
    Python `Molecule.aromatize{,_into}` unchanged.
- **S2b** *(done)* — Reference cases, property tests, and Python regression tests (`umol-graph/src/ops/transform/aromaticity/tests/aromatizer.rs`, `umol-graph/src/ops/aromaticity/hmo.rs`, `umol-graph/src/ops/resolve/aromaticity.rs`, `umol-graph/tests/property/transform/aromaticity.rs`, `umol-py/tests/test_molecule.py`) — **additive (green)** `[dep: S1c, S2a]`
  - Fixed `HmoAromaticity::{candidate_components, recognize_from_rings}` to require a complete ring
    from `rings` inside each evaluated component (preventing acyclic polyene remnants after ring-atom
    exclusion from being marked aromatic) and updated `test_aromaticity_resolver_plan_resolve_wildcard::hmo`.
  - Add unit tests in `ops/transform/aromaticity/tests/aromatizer.rs` covering every reference case
    in §2.6 (`6,7-dihydropteridine`, quinonoid dihydropterin lactim, fluoranthene across
    Hückel/HMO/Clar, fluorenone, acenaphthenequinone, heptafulvalene, heptafulvene, 2-pyridone,
    tropone, 2-thiopyridone, 2-iminopyridine, thiophene-1-oxide, tropylium `C+`, borabenzene /
    `P+` / NHC / dative `B #v2 #a #t` & `N #v2 #a #d` vs. `sp³` `CH2`/`C(R)4`/`SiH2`/`B(R)3·L`,
    phenyl and σ-pyrrolyl radicals, phenol under Clar, asymmetric Kekulé naphthalene under
    Hückel/Clar, pyrene).
  - Update `unrelated_undetermined_fields` (`charge`/`isotope` on a ring atom plus disconnected
    `"*"`), update `later_aromatic_system_mismatch` (`"C#c+#h"` with ring double bond to trigger
    `ValenceInvariant` at `steric_number == 3`), and add tests for ring-atom undetermined
    `implicit_hydrogens` / `unpaired_electrons` / `element`, undetermined exocyclic partner
    `element`, and mixed stored + Kekulé molecules (`c1ccccc1-C2=CC=CC=C2`, non-conforming stored
    system rejection, fused stored + Kekulé rejection).
  - Extend `tests/property/transform/aromaticity.rs` to assert `ValenceInvariantsValidator`
    conformance on every aromatized output across Hückel, HMO, and Clar.
  - Add Python regression tests in `umol-py/tests/test_molecule.py` for `6,7-dihydropteridine` and
    `mdl()` vs. `daylight()` exocyclic behavior.

### S3 — Perceiver naming cleanup and normative documentation

Internal naming alignment and normative-guide updates.

- **S3a** *(done)* — Perceiver field, local, and variant-binding cleanup (`umol-graph/src/ops/{aromaticity.rs,aromaticity/{hueckel,hmo,clar}.rs,resolve/aromaticity.rs,validate/aromaticity.rs,transform/aromaticity.rs}`, `umol-graph/tests/matching/mod.rs`) — **additive/internal refactor (green)** `[dep: S1b, S2a]`
  - Rename `perception: AromaticityPerceiver` fields and test locals/parameters to `perceiver`
    (leaving `AromaticityResolveConfig::perception: AromaticityConfig` unchanged).
  - Replace inconsistent `m` / `model` / `rule` variant bindings and `*_model` test fixtures with
    `hueckel` / `hmo` / `clar` or `perceiver`.
- **S3b** *(done)* — Normative documentation updates (`docs/development/{operations,python-api,nomenclature}.md`) — **additive (green)** `[dep: S2b, S3a]`
  - Update `operations.md` for `AromaticityModel::{element_scope, exocyclic_scope}`,
    `AromaticityPerceiver::derive_from_kekule`, `Aromatizer`'s stored-system handling (replacing
    the blanket no-op description), and steric-number Kekulé perception.
  - Update `python-api.md` for `AromaticityModel` scopes.
  - Update `nomenclature.md` to add `*Perceiver` to the Suffixes table and list `StereoPerceiver`
    under *Perception*.

### Critical path and verification gate

- **Critical path:** `S0a → S1a → S1b → S1c → S2a → S2b → S3a → S3b` (`S3a` can run in parallel
  with `S2b`).
- **Stage gates:**
  - S0: `cargo test -p umol-graph-ir`.
  - S1–S3: `cargo +nightly fmt --all`, `cargo test --workspace`,
    `cargo test -p umol-graph --features proptest --test property`,
    `cargo test -p umol-graph --features conformance --test resolution`,
    `cargo clippy --workspace --all-targets -- -D warnings`, and (in `umol-py/.venv` Python 3.13)
    `maturin develop` + `pytest -q umol-py/tests`.
