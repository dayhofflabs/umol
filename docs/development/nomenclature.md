# Nomenclature guide

## Purpose

This is the living guide to terms coined or assigned a repository-specific meaning in umol. It is
normative for new public names and explanatory documentation once a term is recorded as settled. It
does not rename existing APIs by itself; a disagreement between the guide and existing code is a
separate migration task.

Prefer the established domain noun over a newly generalized synonym. Public names need not be
artificially parallel when the underlying constraints, entities, or operations have different names.
A shared name is useful only when the semantics and available operations are genuinely shared.

Use complete words in public identifiers and associated-type names; do not introduce clipped
abbreviations. In particular, a conversion trait's associated type is `Context`, not `Ctx`.
Established repository terms recorded by this guide, including `Ir`, `Dsl`, `Id`, `Config`, and
`Expr`, do not license new abbreviations by analogy.

## How to use this guide

- **Before naming something new**, check *Retired and discouraged* first. It is indexed by the wrong
  word, not the right one.
- **Every glossary entry is self-contained.** Nothing depends on the surrounding section, so landing
  mid-file by search is safe.
- **`Not:` lines name the confusable neighbours verbatim**, so searching for a near-miss term reaches
  the entry that corrects it.
- **`In code:` gives the identifiers**, which is the bridge from this prose to the API surface being
  edited.
- Headings name the **concept**. If a type is renamed, the `In code` line changes and the heading
  does not, so links and citations to this guide stay valid.

## Boundaries

Orientation, read once. The contrasts below are the ones most often collapsed; each participant has
its own glossary entry.

**Operations.** Three kinds: *resolution* fills undetermined state using a chemistry model;
*transformation* explicitly changes molecular representation or state; *validation* checks integrity,
model-independent invariants, and model-dependent conformance without mutation. Kekulization,
aromatization, charge delocalization, stereo addition/removal, and stereo enumeration are
transformations. A transformation may retain or introduce undetermined values, or choose
determined values; its input need not be fully determined. Construction and ordinary conversion
preserve the supplied representation rather than perform these changes implicitly.

**Integrity and validation tiers.** *Integrity* is the graph-IR-owned construction contract and is
enforced by an integrity check. *Invariants* are model-independent semantic properties and
*conformance* is acceptance by a selected chemistry model; both are checked by validators in
`umol-graph`. Run integrity, invariants, and conformance in that order; within conformance, run the
cheap topology-only connectivity check before valence conformance. Do not give integrity and
semantic validation one API family merely because the tiers are ordered.

**Derivation and policy.** *Perception* produces a policy-free *derivation*, which may carry
*inconsistencies*. A *policy* maps a classified inconsistency to a *recovery action*. Policies belong
to resolvers only: perception, chemistry models, and validators have none.

**Choices.** A *model* decides which result is chemically accepted. A *config* decides how an
operation is performed. A *policy* decides what happens after an inconsistency is established. An
*algorithm* selects one implementation of one algorithmic problem. These are four different things
and none is a synonym for another.

**Determinacy.** *Undetermined* is stored lattice state on a value. *Underdetermined* is an operation
outcome. The words differ by two letters and by kind; the glossary keeps them apart deliberately.

**Id-space relations.** A *correspondence* pairs some entities in two declared carriers and is a
partial bijection. A *remapping* transports every source id into another id space and is therefore
total on its source, although its image may occupy only part of a larger target. A *compaction* is
the partial old-to-new mapping produced by removal: surviving ids have dense images and removed ids
have none. Partiality from pairing and partiality from removal are different semantics.

**Position-space actions.** A *permutation* reorders positions within one participant frame; it does
not pair, relabel, or remove entities. `Permutation` is the fixed-maximum, `Copy` carrier used by
bounded stereo algebra. `DynPermutation` is the arbitrary-degree carrier used by ordinary overlay
participant frames. Both act on integer positions and are distinct from every id-space relation
above.

## Suffixes

The generative core of this guide. Each family gains members as work lands, so a new type's suffix
should be chosen here rather than by analogy with whichever neighbour was read last. Counts are
approximate.

| Suffix | Means | Count | Crates |
| --- | --- | --- | --- |
| `*Algorithm` | selects one implementation of one algorithmic problem | 36 | graph-core (primitives), graph-ir, graph |
| `*Config` | composite operational configuration | 30 | graph-ir (ops), graph, io, py — never graph-core |
| `*Selection` | open target-selection carrier restricting which entities an operation acts on | 3 | graph, py |
| `*Model` | semantic choices deciding chemical acceptance | 13 | graph |
| `*Policy` | maps a classified inconsistency to a recovery action | 11 | edn, graph, py |
| `*Kind` | unit-variant enum discriminating a closed set of alternatives | 18 | graph-ir, geometric, graph-core, msym, py |
| `*Features` | bitflag set of independently combinable switches | 1 | graph-ir |
| `*Level` | closed enum selecting one of several nested named layers | 2 | graph-ir |
| `*Constraint` | one assertable predicate over an entity | 6 | graph-ir, py |
| `*Constraints` | the container holding an entity's constraints | 9 | graph-ir, py — as `*ConstraintsForm`, because the container is lattice-shaped |
| `*Key` | identifies a constraint entry within a container | 13 | graph-ir, perm, py |
| `*View` / `*Views` / `*ViewMut` | borrowed accessor into a molecule; plural is the collection; `Mut` is the editing form | 37 / 15 / 16 | graph-ir, io, py |
| `*Delta` | an encoded change belonging to a reaction side | 18 | graph-ir, py |
| `*Update` | a field-level change applied to one entity | 10 | graph-ir |
| `*Defaults` | values used where an input states nothing | 13 | graph-ir, py |
| `*Overrides` | values that replace what an input stated | 10 | graph-ir |
| `*Entry` | one row of a table-shaped registry or format | 41 | several |
| `*Contradiction` | a semantic rejection, the `Solution::Contradictory` payload | 18 | graph-ir, graph |
| `*Mismatch` | two independently meaningful things that disagree | 3 | graph |
| `*Error` | operational or setup failure, the `Err` side | 58 | all |
| `*Validator` | validates a tier-2 invariant or tier-3 conformance property | 12 | graph after the integrity-check migration |
| `*Resolver` | fills undetermined state under a chemistry model | 5 | graph |
| `*Perceiver` | applies a chemistry model and algorithms to identify or assess structural entities without recovery policy or mutation | 2 | graph |
| `*Scratch` | opaque reusable buffer carrier for repeated-call hot loops | 2 | graph-core |
| `*Expr` | recursive expression algebra (`ArithExpr`, `PredExpr`, `PathExpr`) | 3 | graph-ir, py |
| `*Value` | computational partial value distinct from IR `*Form` and `Solution` | 1 | graph-ir |
| `*Form` / `*Dsl` | lattice-shaped graph-IR value / boundary surface | 69 / 39 | graph-ir, py |

`*Failure` has no member yet, but is named in settled vocabulary and expected to gain one.
Transformer names follow the *Transformer naming* rule below.

### Stacking order

Suffixes compose, and 93 type names carry more than one. The order is fixed and each position answers
a different question:

```
<entity kind> <role> <plurality> <representation> <mutability>
    Atom      Constraint    s          Form
    Atom      Constraint               Key
    Atom      Editor                   View            Mut
    AromaticSystem          s          View
```

- **entity kind** — which of the eight, omitted when the type is not per-kind;
- **role** — `Constraint`, `Update`, `Delta`, `Editor`, `Defaults`, `Overrides`;
- **plurality** — a trailing `s` on the role marks the container, not "several of these";
- **representation** — `Form` (implements `Lattice`), `Dsl` (boundary surface), `View` (borrowed
  accessor), `Key` (identifies an entry);
- **mutability** — `Mut`, last, only on views.

`AtomConstraintsForm` is therefore correct in every position: one atom's constraint *container*, which
is itself lattice-shaped and so carries `Form` by the same rule every other lattice type does. A new
type should be assembled in this order rather than by analogy with the nearest neighbour.

The entity-kind aggregate types are the plurality marker with no role and no representation:
`AromaticSystems`, `MulticenterBonds`, `NoncovalentBonds`, `DativeBonds`, `StereoAtoms`, and
`StereoBonds` each name the container of one entity kind. They own what their storage shape cannot
state — which factor bears the participant frame, which is a site, and the entity kind's uniqueness key —
so they take a bare plural rather than a fourth position, exactly as the rule below requires.

**Two known tensions, neither to be "fixed".** The plural is the least visible marker in the stack —
a single trailing `s` against three CamelCase words. It is not to be replaced with `Store`, `Set` or
another suffix: the names are already long, and a fourth CamelCase position costs more legibility
than the `s` costs. What makes it learnable instead is that the `s` is positional and invariant — it
attaches to the role, never elsewhere, and always means the container, never "several of these".

The length itself comes from the entity kind appearing in both the module path and the type name
(`ir::constraint::atom::AtomConstraintForm`). Dropping it from the name is the idiomatic Rust fix and
would shorten roughly ninety types, but it makes bare imports collide across kinds — `use
atom::ConstraintsForm` and `use bond::ConstraintsForm` in one scope — which is why most Rust codebases
keep the prefix and silence the lint. Recorded as a considered trade, not an oversight.

### Constraint singular and plural

`*Constraint` is one assertable predicate. `*Constraints` is the container holding an entity's
constraints. The plural is never a synonym for "several constraints" in a signature; it names the
store.

**Not:** using the plural for a `Vec<Constraint>` parameter.
**In code:** `AtomConstraintForm` against `AtomConstraintsForm`; likewise for every entity kind.

### View and Views

A **`*View`** is a record bundling an index with the underlying data, so a consumer never assembles
an `(id, data, participants)` tuple by hand. A **`*Views`** is a *namespace*, not a collection: it
groups the per-relation accessors — `count`, `ids`, `iter`, `get`, `Index` — so they do not have to
be buried on `Molecule` itself. Adding an entity kind therefore adds a `*Views` namespace rather
than five more methods on the molecule.

`*ViewMut` provides mutable entity access on a molecule; `*EditorViewMut` provides it
inside an edit session. `*EditorView` provides read-only local access inside an edit session.
Shared molecule/editor view methods have the same signatures and semantics. Views also exist
over derived things: `GraphView`, `RingView`, `RingViews`, `NeighborView`, `StereoLigandView`.

**Views are receivers, never arguments.** A function takes ids and the molecule, or takes the owned
`*Form`; it does not take a view. A view borrows its molecule and exists to be called *on*, so passing
one propagates a borrow through a signature that did not need it.

**Views are presentation facades.** A view never takes another view as an argument nor holds one
as state, and its implementation lives in functions of the molecule and entity ids beneath it — a
facade's implementation never builds another facade. Accessor chains that *return* narrower views
(`atoms().get`, `rings().atom`, `atom().constraints()`) are the namespacing mechanism: scope lives
in the receiver, not in name prefixes.

**Not:** the owned representation, which is the `*Form` type. A view does not survive its molecule.
**In code:** `AtomView`, `AtomViews`, `AtomViewMut`, `AtomEditorView`.

### Delta and Update

A `*Delta` is an encoded change belonging to a reaction side. A `*Update` is a field-level change
applied to one entity. They are not interchangeable and exist per entity kind in both families.

**Not:** each other. `AtomDelta` is reaction-side change encoding; `AtomUpdate` is an entity edit.
**In code:** `AtomDelta`, `Deltas`, `ConstraintDelta` against `AtomUpdate`, `AtomFieldChange`.

### Defaults and Overrides

`*Defaults` supplies values where an input states nothing. `*Overrides` replaces values the input did
state.

**Not:** each other. The difference is whether the input spoke.
**In code:** `MoleculeDefaults`, `AtomDefaults` against `MoleculeOverrides`, `AtomOverrides`.

### Transformer naming

Name transformers for the operation they perform: Kekulizer, Aromatizer, ChargeDelocalizer,
HydrogenFolder, HydrogenUnfolder, StereoAdder, StereoRemover, and StereoEnumerator.
Apply this convention whether configured or parameterless.

Configuration, selection, and error types use the verb stems from *Operation names*: KekulizeConfig,
KekulizeError, FoldHydrogensSelection, FoldHydrogensError, UnfoldHydrogensSelection, and
UnfoldHydrogensError.

Transformers implement Transformer. Transform is the extension trait providing named
operations on Molecule: aromatize, kekulize, delocalize_charge, fold_hydrogens,
unfold_hydrogens, add_stereo, and remove_stereo, each with its in-place _into counterpart.
Rust stereo enumeration uses StereoEnumerator's Transformer methods. Python exposes
Molecule.enumerate_stereo, returning its native iterator; transformer classes remain Rust-only.

## Argument names

Name arguments for the values supplied. Use sites for a sequence of sites; describe how
their sequence controls processing in the operation's contract.

## Module names

A module exporting a result-object noun is named that noun (`coloring`, `embedding`,
`matching`, `value`); a module defined by an operation type uses the verb
(`resolve`, `validate`, `transform`, `parse`, `edit`), with the corresponding type inside
(`resolve::Resolver`). Use verb names consistently within an operation family.

A data module may take a concise adjective when that is the most direct description of its
content (`oriented`, `dynamic`). Related modules are named recognizably alike.

**Parity.** Parity tests compare alternative implementations or execution paths of the same
operation on the same inputs. Examples include different algorithms, prepared and one-shot
operations, and streaming and tree parsers. Results must agree under the operation's documented
equivalence relation. Details the contract leaves unspecified may differ.

Name a submodule grouping these tests `parity`. When a comparison warrants a distinct test
function, use the suffix `_parity`. Keep `_equivalence` for mathematical laws such as the
equivalence of a single-bond path constraint and an adjacency requirement. Preserve domain
terms such as permutation parity and CTfile stereo parity.

## Predicate prefixes

Boolean queries use three distinct prefixes:

- **`is_*`** — state or classification of the receiver itself (`is_ground`, `is_wildcard`,
  `is_connected`, `is_vacuous`, `is_empty`).
- **`has_*`** — intrinsic structural presence inside the receiver, independent of any operation
  (`has_wildcards`, `has_constraints`, `has_ring_constraints`, `has_incident`, `has_match`).
  Prefer `has_*` over `uses_*`.
- **`needs_*`** — an operation's runtime prerequisite (auxiliary structure or work required to
  execute a pass), reserved for operation-layer state and internal helpers
  (`PreparedSubstructurePattern::needs_rings`, `pattern_needs_rings`), not IR data types. When a
  prerequisite coincides with an intrinsic structural property of a form or expression, expose
  the `has_*` predicate on the IR type instead.

## Retired and discouraged

Indexed by the word not to use. Add a row whenever an entry's `Not:` line forbids a specific
spelling.

| Do not write | Write instead | Because |
| --- | --- | --- |
| `head` for the first inherent field in an entity string | `principal field` | the term also identifies the field on the stored entity |
| `projection` for a stored constraint or the incidence category | `constraint`, `incidence constraint` | `projection` names an actual mapping between representations |
| `predicate` or `representation` for the stored object | `constraint` | the repository term for a possibly non-ground assertion |
| `undetermined` for an operation outcome | `underdetermined` | stored state versus outcome |
| `underdetermined` for stored lattice state | `undetermined` | as above |
| `config` for semantic acceptance choices | `model` | config is operational |
| `policy` for chemical acceptance | `model` | policy acts after acceptance is established |
| `validate_integrity` | `check_integrity` | tier-1 integrity is a graph-IR construction check, not semantic validation |
| `*Validator` in `umol-graph-ir` | `check_integrity` for tier 1, or move the validator to `umol-graph` for tiers 2 and 3 | validators are chemistry-layer semantic operations |
| `*Selection` for nested structural layers | `*Level` | selection does not state that the alternatives form an ordered, nested hierarchy |
| `*Features` for mutually exclusive nested presets | `*Level` | features are independently combinable switches |
| `try_*` solely because an operation returns `Option` or `Result` | the ordinary operation name | fallibility is part of the signature; `try_*` distinguishes a checked counterpart or restricted dispatch |
| `uncompact_participants` for a storage mutation | `restore_participants` | uncompaction returns translated ids or participant values without mutating storage |
| `agent` for an operation type | the specific type name; `engine` for resolvers and transformers collectively | no separate operation category is needed |
| `engine` when a transformer is specifically meant | `transformer` | use the precise operation name |
| type-name stems for errors and configs (`ResolverError`, `ValidatorError`, `KekulizerError`) | verb stem (`ResolveError`, `ValidateError`, `KekulizeError`) | name errors, configs, and state after the operation |
| operation-noun composites for run artifacts (`KekulizationConfig`) | verb stem (`KekulizeConfig`) | the operation noun names a completed act, not a run's parameters |
| `CanonicalizeLevel`, `CanonicalizationLevel` | private `DescriptionLevel` | the internal hierarchy describes represented prefixes; public canonicalization is complete-only |
| `ground` for a molecule's or entity's chemistry-level determinedness | `concrete` | ground is the lattice term (constraint coordinates included) and risks the ground-state reading |
| `uses_*` for boolean structural presence | `has_*` | `has_*` is the repository prefix for structural presence (`has_wildcards`, `has_ring_constraints`) |
| `bearer` for an atom holding implicit hydrogens or attached to an explicit hydrogen | `partner` | `partner` applies broadly across folding, unfolding, and bonded-atom relationships without introducing a narrower noun |

## Open issues

Findings raised while compiling the guide, each also stated in its entry. This index exists so they
can be reviewed without reading the whole file. Remove a row when the issue is decided; the entry
text changes at the same time.

| # | Issue | Where | Kind |
| --- | --- | --- | --- |
| 3 | One patch law, two spellings: `apply`/`diff` on `EntityPatch`, `update`/`difference_to` on the entity update surface. | *Patch algebra* | naming split |
| 6 | `*Failure` is named in settled vocabulary but has no members yet, so the convention is untested. | *Suffixes* | latent |
| 7 | Six of eleven `Solution` accessors have no call sites outside `umol-utils`: `into_determined`, `into_data`, `into_contradiction`, `is_determined`, `is_underdetermined`, `contradiction`. API surface rather than nomenclature, but cheap to trim now. | *Solution* | unused surface |
| 8 | `Derivation`, `Failure` and `Projection` have no `In code` names. | those entries | incomplete |

## Glossary

Alphabetical by concept. Entry shape: definition, optional detail, then `Not:` and `In code:`.

### Algorithm

An **algorithm** enum selects a concrete implementation of one algorithmic problem. `*Algorithm` is
the suffix for algorithm selectors: `umol-graph-core` defines the graph-algorithm primitives, and
higher layers follow the same suffix.

**Not:** config (which may *contain* an algorithm selection), model, policy.
**In code:** `*Algorithm` enums in `umol-graph-core`, e.g. `CommonSubgraphEnumerationAlgorithm`,
`RelevantCycleEnumerationAlgorithm`; also higher-layer selectors such as `SubstructureMatchAlgorithm`
and `AtomSelectionAlgorithm`.

### Application

**Application** realizes an operation against a concrete host. Edit application executes a complete
edit plan and publishes the result only when edit execution and the result's publication checks
succeed. Reaction application applies a rule at a supplied or enumerated match.
The supplied-match methods distinguish a result, ordinary non-applicability, and execution
failure through `Result<Option<T>, ApplyError>`. Non-applicability is not an error category.
The application iterator skips inapplicable matches and emits one selected output per successful
match: a product, product with correspondence, realized reaction, or reaction span.

Molecule::mutate names direct edit-batch application to a borrowed molecule.
The caller establishes applicability and successful publication in advance. Its contract
retains the per-edit and final integrity checks, returns unit, and panics on failure; unwinding
leaves an empty molecule without restoring the original. The method is safe Rust. The verb mutate
denotes mutation of its borrowed receiver and is not part of a consuming/_into pair. Existing
apply, apply_into, and edit_into retain their contracts.

**Not:** plan (which is derived without mutating), `react` (which emits product components).
**In code:** `apply`, `apply_at`, `ReactionApplicationIter`.

### Attributes

An entity's **attributes** are its complete entity form excluding identity and participants. Rust and
Python fields, constructor arguments, and pattern-matching attributes use `attributes`. The DSL map
uses `:attrs` for the same payload. Use `form` for an arbitrary lattice value and `ir` for a converted
graph-IR value; do not extend `attributes` to values that are not complete entity payloads.

**Not:** `ast`, `type`, or the entity's participants.
**In code:** `attributes` on entity views, edits, undos, and delta variants; `:attrs` in the DSL.

### Canonical and canonicalize

**Canonicalize** selects a canonical entity-id and participant frame for a complete indexed graph IR
modulo the admissible remappings. It uses canonical labeling, transports every entity and reference
through the selected frame, applies the corresponding participant actions, and normalizes the
carried forms. The operation takes an explicit canonicalization context. The selected frame is the
leaf of minimum key among the leaves of the search; backend canonical labels may guide and prune
the search but do not define the order of the keys.

**Canonical equality** compares the complete canonical forms produced under the same context. It is
the search-based counterpart of `framed_eq_under`: the caller does not supply a remapping because
canonicalization selects the frame.

The public operation is complete-only: topology, constitution, and structure are private search
prefixes, not caller-selectable canonicalization levels. For a fixed umol release and context,
canonicalization is deterministic. During the 0.x
series, its key order and canonical representatives may change between releases. A canonical form
is therefore not a persistent identifier unless a future API supplies an explicitly versioned
canonicalization profile.

A **color** is the frame-independent reading of a stored form. The internal AsColor trait
supplies as_color, including frame-independent entity constraints, and as_field_color, omitting
constraints. Its associated Color and FieldColor types have ordered comparisons and hashing.
The eight entity forms and EntitySpan share this definition; a modified span whose selected
side colors agree reads as unchanged. Stereo field colors contain the kind; full stereo colors
also contain the stereogenicity assertion. Frame-relative cosets and constraints are checked
under the remapping rather than included in the color.

The readings do not normalize their inputs. Canonicalization supplies normalized forms and uses
full colors; graph symmetry reads the supplied representation and selects constraint participation
with include_constraints. A literal and a singleton set can have different raw colors.
The common ranker orders colors within each entity kind and assigns integer equality labels,
also called colors. Incidence labels preserve participant roles and aligned electron counts.
Colors are distinct from refined partition cells and stereo classifications.

**Not:** *normalize*, which operates within an existing id and participant frame. Not *canonical
labeling* either: canonical labeling is the graph-algorithm component used to select the frame,
whereas aggregate canonicalization constructs the complete remapped graph IR.
**In code:** `Canonicalize`, `canonicalize`, `tracked_canonicalize`, `canonical_eq`.

### Class

A **class** is the stereo family a configuration belongs to: either a named permutation-group family
with its degree, or a coordination geometry whose proper-rotation group fixes the cosets. The class
determines the coset space, and therefore what a configuration index means.

Named families: `Symmetric(n)`, `Alternating(n)`, `Cyclic(n)`, `Dihedral(n)`. Geometries:
`Tetrahedral`, `CisTrans`, `Axial`, `SquarePlanar`, `TrigonalBipyramidal`, `Octahedral`.

**Not:** *kind*, which selects a parameterless semantic alternative. A stereo atom's kind is
`StereoKind`; its class is `ClassKey`.
**In code:** `ClassKey`, and the `class` field of the stereo `:attrs` payload.

### Combine

**Combine** forms the disjoint union of two structures, yielding one structure with two components.

Molecule::combine consumes its receiver and borrows the other molecule. It extends the receiver,
reusing its storage, and returns it. combine_from performs the same append in place; combine_all
borrows every input and builds one result without a receiver.

Named `join` originally; renamed to avoid collision with the lattice join. Implemented and unlikely
to gain analogues, so it is recorded rather than generative.

**Not:** *join*, which is the lattice least upper bound.
**In code:** `combine`, `combine_all`, `combine_from`.

### Compaction

A **compaction** is the partial old-to-new id mapping produced by removal. A surviving id maps to
its position in the closed-up post-removal table; a removed id has no image.

Each component declares its finite source count and derives its result count from the removed ids.
Identity requires a declared source count. `compact_vec` applies that operation to a source-sized
value column while preserving survivor order.

It is layered on both axes, matching correspondence: `Compaction<Id>` over one id space,
`GraphCompaction` pairing the node and edge spaces, and `MoleculeCompaction` carrying a typed
compaction per entity kind so every stale reference can be updated or discarded consistently.

Graph::remove deletes exactly the supplied nodes and edges; retained edges must have surviving
endpoints. Graph::try_remove checks that prerequisite before mutation. Graph::remove_cascading
also selects edges incident to removed nodes. Their tracked counterparts return the corresponding
GraphCompaction.

Relation-set remove/tracked_remove selects rows without translating their graph references.
compact_participants applies a graph compaction to retained references without selecting or
renumbering rows. It requires all retained references to survive. The operation returns unit;
row IDs and participant positions are preserved, so it has no tracked counterpart.

MoleculeEditor::remove_topology and Edit::RemoveTopology remove exactly the supplied atoms and
bonds after checking stored references. The ordinarily fallible editor method has no try_ prefix.
remove_topology_cascading and Edit::RemoveTopologyCascading additionally select incident bonds and
overlays with unavailable stored references. A MoleculeCompaction records the resulting removals;
it does not choose which entities to remove. Graph-IR compact_topology_ids names participant
transport through the graph's atom and bond ID mappings.

**`UndoCompaction`** is the inverse view of a `MoleculeCompaction` for rollback: it carries surviving
post-removal ids back into the pre-removal coordinate system, and removed entities are restored from
the explicit `Undo` payloads rather than from the mapping, because a compaction has no image for
them.

**Uncompaction** translates surviving ids from the result space back to the source space without
mutating storage. For a participant value, it returns a value with translated references and
preserves its other data. Applying those translated values to storage is a separate mutation
operation; do not name that operation `uncompact_participants`. Uncompaction does not reinsert
removed entities; that operation is restoration.

**Not:** a correspondence, whose unmatched ids remain members of their respective carriers; not a
remapping, which gives every source id an image and never expresses removal.
**In code:** `Compaction<Id>`, `GraphCompaction`, `MoleculeCompaction`, `UndoCompaction`;
`compact`, `compact_*`, `uncompact_*`.

### Completion

A **completion** is one admissible assignment for the attributes owned by a resolution phase,
produced from the chemistry model. Other fields are preserved and may remain unresolved: a valence
completion does not determine isotope composition. It is represented by the entity's form —
completion is a role an `AtomForm` plays, as pattern is a role a `Molecule` plays — never by a
dedicated primitive-valued type, which would reintroduce the retired ground/pattern type split.
The disjunction of completions for one atom is extensional, a vector of
forms; collapsing distinct completions into one form can introduce a Cartesian product of
field values and lose the coupling between them. A phase emits the set of completions that survive
narrowing; a later phase selects among them, and an underdetermined verdict reports the survivors.

**Not:** a stored assertion — completions live in solver state and are never written to the
constraint channel; not the resolution result, which is the committed outcome; not a struct of
primitive fields.
**In code:** `AtomForm` members of `AtomCompletions`, the keyed carrier.

### Concrete

An entity is **concrete** when its chemical attributes — the inherent fields — are determined;
a molecule is concrete when every entity form is. The constraint channel does not bear on
concreteness: assertions are not attributes, so a concrete molecule may carry non-ground
or unsatisfied assertions. Resolver discharge follows
[independent structural entailment](operations.md#discharge); validation checks remaining assertions
explicitly. Concreteness is the
chemistry-level determinedness of a structure; lattice groundness is the algebraic notion over
the full product including the constraint coordinates, and the two decompose per form as
`is_ground() == is_concrete() && constraints.is_ground()`. The pattern/concrete asymmetry names
this axis: patterns are permanently non-concrete descriptions.
Only the [principal field](#principal-field) determines whether an entity is a
[wildcard entity](#wildcard-entity).

**Not:** *ground* — the lattice term, which includes the constraint coordinates and stays on
`Lattice::is_ground`; *complete* — the closure/completion family; the electronic *ground state*.
**In code:** `Molecule::is_concrete`, `is_concrete` on each entity form (exhaustive destructure
with `constraints: _`); `FingerprintError::NotConcrete`.

### Config

A **config** contains operational choices controlling how an operation is performed, including
algorithm selection and iteration limits. `*Config` is the suffix for composite configuration: in
`umol-graph-ir` it belongs to ops rather than to individual methods, and it is used throughout
`umol-graph`, `umol-io`, and `umol-py`. `umol-graph-core` defines no configs; its operations take
algorithm selectors directly.

**Algorithmic transparency vs. configurability.** Transparency is universal and enforced at the
`umol-graph-core` boundary: every graph algorithm lives under its own `*Algorithm` enum with no
defaults, higher layers invoke those primitives explicitly rather than hand-rolling private
traversals, and any operation that fixes an auxiliary algorithm internally states the choice in its
rustdoc. Configurability on a higher-layer `*Config` (and in `umol-py`) is opt-in under an explicit
admission policy (parallel to `*Scratch`):

- Expose a `*Algorithm` field on a `*Config` only when the algorithm solves the operation's primary
  problem, or when benchmarks or real operational use cases establish a meaningful caller tradeoff
  on that operation.
- Keep auxiliary subroutines (such as cached component partitioning or bounded path search inside
  constraint evaluation) transparent through explicit `umol-graph-core` calls and rustdoc rather than
  hoisting them onto every composite `*Config`.

**Not:** model, policy, or target selection (which belongs in [`*Selection`](#selection), not inside
`*Config`).
**In code:** `*Config`, e.g. `ResolveConfig`, `ValidateConfig`, `SubstructureSearchConfig`,
`ConstraintValidateConfig`, `SmilesIoConfig`.

### Configuration

A **configuration** is a ligand-to-position map. Two configurations describe the same arrangement
when a proper rotation relates them, so the observable descriptor is the coset rather than the map.

**Not:** *coset*, which is the equivalence class the configuration falls into; not *conformation*,
which umol does not represent.
**In code:** `StereoConfigurationForm`; the `configuration` attribute of stereo atoms and bonds.

An explicit stereo description does not assert stereogenicity. Nonstereogenic and prostereogenic
arrangements remain representable. TetrahedralStereoForm and CisTransStereoForm instead express
frame-independent kind constraints: Undetermined, NotStereo, or Stereo, with bool literals for
the two determined values. They carry neither a configuration nor a coset.

### Conformance

**Conformance** asks whether a structure is accepted by a selected chemistry model. Conformance
validators may reuse policy-free derivations, but they convert every determined inconsistency into a
contradiction.

**Not:** integrity or an invariant. Conformance is tier-3 semantic validation in `umol-graph`.
**In code:** `validate_conformance`, `*ConformanceValidator`.

### Constitution

**Constitution** is the structural level containing topology (AB) plus the non-stereo domain (DAMN):
dative bonds, aromatic systems, multicenter bonds, and noncovalent bonds. It distinguishes
structural composition and connectivity without adding stereo configuration.

**Not:** all overlays, because stereo atoms and stereo bonds belong only to the structure level. Not
constraints, which do not contribute to structural identity.
**In code:** private `DescriptionLevel::Constitution`, `IncidenceLevel::Constitution`.

### Constraint

A **constraint** is a possibly non-ground assertion represented by the constraint forms. This is
the public repository term. A constraint restricts the states admitted by an entity or molecule but
does not contribute to its identity. It is part of the complete IR assertion: every semantic
comparison includes it, remapping transports it, and canonicalization reads an inline constraint
with the form of its entity and a molecule-level constraint in the complete search.

**Not:** `projection`, `predicate`, or `representation`, when naming the stored object or an
operation over it. Not an inherent field, which does contribute to identity.
**In code:** `AtomConstraintForm`, `AtomConstraintsForm`, and the per-entity equivalents.

### Constraints view

A **constraints view** is the constraint reading of one entity or of the molecule, reached by
accessor chaining (`molecule.atom(id).constraints()`, `molecule.constraints()`): the stored
container's read API with its meanings intact — the typed getters, `iter`, `len`, `is_empty`,
`has_ring_constraints`, and (at molecule scope) `visit_leaves` and `any_leaf` read the asserted
side — plus the reading methods `asserted`, `derived`, `evidenced`, their `_complete` counterparts,
and the comparisons `satisfies` and `is_compatible`. Scope lives in the receiver, not in name
prefixes: `atom(i).valence()` is the derived quantity, `atom(i).constraints().valence()` the
asserted payload; `Molecule::raw_constraints` exposes the underlying `&Constraints` store when raw
storage access is required. These constraint views are read-only and attach optional context
(`with_rings`, `with_components`, `with_symmetry`) via `Copy` builder methods.

**Not:** the container (`Constraints` or `*ConstraintsForm`), which holds the stored values; like every view
it is a receiver, never an argument.
**In code:** `MoleculeConstraintsView`, `AtomConstraintsView`, `BondConstraintsView`, and the views
for every entity kind, from `Molecule::constraints`, `AtomView::constraints`, and their peers.

### Contradiction

A **contradiction** is a semantic rejection represented by `Solution::Contradictory`. Validators have
no recovery policy: every determined failure or mismatch in their scope becomes a contradiction.

ValenceContradiction, AromaticityContradiction, and StereoContradiction live in their corresponding
ops domain modules: ops::valence, ops::aromaticity, and ops::stereo. ResolveContradiction aggregates
them in ops::resolve. Keep the placement consistent across these parallel APIs.

**Not:** error (operational, outside `Solution`), failure or inconsistency (policy-free
classifications that a resolver may still act on).
**In code:** `Solution::Contradictory`, `*Contradiction`.

### Correspondence

A **correspondence** is a partial bijection between two declared carriers' id spaces. It records
which entities are paired and the full size of each carrier; unmatched ids remain entities of their
own carrier rather than being interpreted as removed. A correspondence may relate a pattern and a
host, two reaction sides, or two id frames of the same semantic structure.

`MoleculeCorrespondence` holds one correspondence for each of the eight entity kinds. Its atom
component is a `Correspondence<AtomId>` aligned with the molecular graph, so the bond component can
be induced from the atom pairing and the two topologies. The remaining entity kinds carry their
own pairings.

A correspondence is **valueless** — it records pairing and nothing else. Adding values and a
direction is what lifts it to a reaction span.

Correspondences compose and reverse, which is what lets a chain of operations be followed end to
end. Reference transport consumes a correspondence directly; no correspondence-to-remapping
conversion is exposed.

**Not:** a compaction, because being unmatched does not mean that an entity was removed; not a
remapping, because a correspondence may be partial and records a relation rather than performing
transport.
**In code:** `MoleculeCorrespondence`, `Correspondence<T>`, `GraphCorrespondence`, `induce`,
`compose`, `reverse`, `left_of`, `right_of`, `is_total`, `map`, `try_map`.

### Coset

A **coset** is the observable stereo descriptor: the equivalence class of ligand-to-position maps
under the proper-rotation group of the class. Two configurations `σ` and `r∘σ` are the same
arrangement for any proper rotation `r`, so the class is the right coset `Rσ`, and the canonical
representative is its minimum-rank element.

A `CosetSpace` is `R\P` for the proper-rotation group `R` inside a parent group `P`, where `P` is the
group of realizable arrangements — `Sₙ` for the geometry classes, a partition subgroup for cis/trans,
where substituents are bonded to fixed sp² carbons. A *decomposition* numbers the cosets:
`CanonicalRank` is the generic Lehmer-minimum ordering, which reduces to the parity bit for a
two-coset space; the geometry decompositions reproduce the OpenSMILES arrangement numbers.

This is the standard group-theoretic term used in its ordinary sense. The configuration attribute
of an explicit stereo atom or bond stores a kind and coset relative to that entity's ligand frame.
The scalar #T and #C constraints carry only kind information.

**Not:** *configuration*, which is one representative map. Not *orbit* — the ligand permutation group
acts, but the stored descriptor is a coset of the rotation subgroup.
**In code:** `CosetSpace`, `coset_representative`, `observable_coset`, `orbit_representatives`; the coset index in
StereoConfigurationForm and the Th/Ct explicit stereo strings.

### Covalence

**Covalence** is the number of electrons an atom gains by sharing:

```text
covalence = valence + implicit_hydrogens + aromatic_covalence
aromatic_covalence = 1 if aromatic_valence == 1 else 0
```

The aromatic case is where the word earns its separate existence. **Aromatic valence** is what the
atom *contributes* to the π system; **aromatic covalence** is what it *gains back*. An atom
contributing one electron pairs with a neighbour's and gains one; an atom contributing a whole lone
pair — pyrrole-type nitrogen, furan oxygen — shares electrons it already owned and gains nothing.
Hence `{0, 2} → 0` and `1 → 1`.

Close to Irving Langmuir's sense, who introduced the term in 1919 as "the number of pairs of
electrons that a given atom shares with its neighbors". The two readings agree for localized bonds,
since each shared pair supplies exactly one electron from the partner, and diverge exactly where a
lone pair is donated into a delocalized system: Langmuir would still count the pair as shared, umol
counts nothing gained.

**Not:** *valence*, which counts localized bond orders and says nothing about what the atom receives.
Not *total valence* (`#V`), which sums contributions rather than gains. See *Valence* for the three
side by side.
**In code:** `AtomView::covalence`, `AtomView::aromatic_covalence`, `aromatic_covalence`;
`target_covalences` in the valence table.

### Deltas

**`Deltas`** is the resolved-delta collection carried by a reaction — the ordered transformation
applied to the left-hand side. The plural names the container, following the same convention as
`*Constraints`.

**Not:** a `Vec<Delta>` parameter. The plural type is the reaction's transformation, not any
sequence of deltas.
**In code:** `Deltas`, `Delta`.

### Derivation

**Derivation** carries two senses, and unlike *matching* this one is worth watching, because the
coined sense collides with the established one.

- **Reaction derivation** — one firing of a reaction: the two concrete molecule sides plus the
  correspondence between them. This is the standard sense in algebraic graph transformation, where a
  derivation is the result of applying a production, and it is the sense the whitepaper glossary
  uses. It describes an application, not a separate API result type; a realized application can be
  returned as a `Reaction` or `ReactionSpan`.
- **Perception derivation** — the policy-free result of perception, including candidates and exact
  inconsistencies.

**Not:** resolution (which applies policy), validation. The two senses are not related; the second
would be the one to rename if either were.
**In code:** `apply_to_reaction`, `apply_to_reaction_span`.

### Derived and asserted

A derivable constraint has an **asserted side**, read from its own stored assertion,
and a **derived side**, computed from its molecular relations or attached auxiliary data.
The six keyed readings return normalized owned forms with meet's result semantics:
`None` is bottom; `Some(undetermined(key))` is top, including absent evidence.
Typed storage getters and iterators retain the stored forms and borrow them.

`asserted(key)` reads the own assertion; `derived(key)` reads present relations or the
symmetry-derived stereo value.
`evidenced(key)` meets those readings with applicable additional evidence: an
incident bond's positive aromatic assertion contributes aromatic atom evidence.
Contradictory contributing evidence yields bottom.

The eight entity constraint containers supply `asserted` and `asserted_complete`
without molecule or ring context. Their molecule-backed views delegate these
own-assertion readings to the containers.

`asserted_complete(key)` closes top own assertions to the definite negative for
overlay keys, without reading incident bond assertions or relations.
`derived_complete(key)` closes absent overlays under the caller's claim that
relations are complete. Topology keys agree with `derived`.
`evidenced_complete(key)` uses complete derivation only when the combined evidence
is top; it preserves non-vacuous evidence and bottom. Host-side `satisfies` reads
`evidenced_complete`; `is_compatible` reads `evidenced`.
Pattern entries are own assertions; resolution admission and matching hosts use
complete evidence, while aromatization uses open evidence.

Stereo keys derive Stereogenicity, Topicity and ligand symmetry as literal forms with attached
GraphSymmetry data. Kindless stereo records have vacuous own and derived readings; raw storage
getters retain their payloads. Kinded derivation requires symmetry data. Bottom own assertions
and empty patterns retain their short circuits, and stereo completion agrees with the open reading.

These readings do not rewrite storage or change mutation fallibility. Successful molecule
normalization preserves own assertions and non-symmetry projections in the same context.
Symmetry-derived stereo readings use the supplied representation and have no general
normalization-invariance law.

**Not:** `projected` for the reading — *projection* names the operation yielding the derived
side; not a mode parameter or stored molecule state — the closure choice is per call.
**In code:** `asserted`, `asserted_complete`, `derived`, `derived_complete`,
`evidenced`, `evidenced_complete` on the constraints views; `asserted` and
`asserted_complete` on the eight entity constraint containers.

### Description level

A **description level** is one member of the cumulative graph-IR description hierarchy:
`Topology`, `Constitution`, `Structure`, and `Full`. Each level includes every lower level.

The hierarchy is internal graph-search machinery. Canonicalization selects the least prefix
containing the complete input so empty higher domains need not enlarge the incidence graph.
Public canonicalization always includes every present entity and constraint. Graph-symmetry
searches also use these internal levels; no public level selector or molecule property is exposed.

`Topology` contains the topology domain. `Constitution = Topology + NonStereo`, and
`Structure = Constitution + Stereo`. The domains are disjoint groups of entity kinds; the levels
are their cumulative prefixes. Levels select entity kinds, independently of whether their
constraints are compared. Canonicalization includes entity constraints; graph symmetry uses
include_constraints. `Full` adds molecule-level constraints, which graph symmetry never compares.

**Not:** *model*, which decides semantic acceptance; *features*, which are independently combinable
switches; *domain*, which names a compositional entity group; *scope*, which does not express the
cumulative order; *representation level*, which compares distinct models; a public
*canonicalization level*, because the public operation is complete-only.
**In code:** private `DescriptionLevel` in aggregate canonicalization.

### Determined

**Determined** is an operation outcome: the pass produced a fully resolved result.

**Not:** *ground*, which is a property of stored state rather than of an outcome. An operation may
return `Determined` with a payload that is not ground if the operation's own contract is satisfied.
**In code:** `Solution::Determined`, `is_determined`, `into_determined`.

### Discharge

**Discharge** removes a stored assertion independently entailed by the resulting structure.
The [resolver discharge contract](operations.md#discharge) defines the meet test, open reading,
and treatment of new and retained entities. The [resolver scope](operations.md#resolver-scope)
identifies which assertions each resolver handles.

**Not:** cache invalidation, constraint placement, normalization, or general constraint validation.
**In code:** ValenceResolver, AromaticityResolver, StereoResolver, Resolver::plan_constitution.

### Donor and acceptor

The two roles of a dative bond: one or more **donors** contribute the electron pair, one
**acceptor** receives it. The asymmetry is the reason a dative bond is an overlay rather than an
edge — an undirected edge cannot carry a direction.

The order attribute counts donated pairs, not per-atom contributions, which is what distinguishes a
dative bond from a multicenter bond over the same atoms.

Donors form one participant frame and the acceptor is a distinguished second factor. All atoms in
the complete dative participant sequence are pairwise distinct: donors may not repeat, and the
acceptor may not also occur as a donor. A dative bond's identity is its complete
`(acceptor, donor multiset)` key; distinct dative bonds may share individual donors or their
acceptor.

**Not:** interchangeable, and not *participants* used flatly; a diagnostic should name the role.
**In code:** `:donors`, `:acceptor`; `DativeBondForm`.

### Edit and undo

An **`Edit`** is caller-facing mutation data: the symbolic vocabulary handed to
MoleculeEditor::apply or Transaction::apply. An **`Undo`** is realized rollback data
produced by the transaction path. The two are not two views of one thing — an edit says what was
asked for, an undo says what actually has to be reversed.

The symbolic references (`AtomHandle`, `BondHandle`, …) appear only inside `Edit`. `Id(_)` names an
entity at batch entry; `New(n)` names the nth entity created in that batch's entity-kind namespace.
One edit may create several entities. Edits::push appends to the current namespace; separate apply
calls start separate namespaces. Independent batches are submitted separately to a transaction.

**Not:** *delta*, which is the reaction-side change encoding, nor `*Update`, which is a field-level
change to one entity. Edits are molecule-level application data; the transaction records undos.
**In code:** `Edit`, `Edits`, `Undo`, `UndoCompaction`; MoleculeEditor::apply,
Transaction::apply, Molecule::transact.

### Electron counts

**Electron counts** are the per-participant vector recording what each atom contributes to a
delocalized entity: π electrons for an aromatic system, shared electrons for a multicenter bond. The
vector is positional — entry *i* belongs to participant *i* — so reordering the participants must
permute it.

One leaf type serves both entity kinds rather than being duplicated per kind.

**Not:** the entity's total, which is a separate asserted constraint (`#e`) cross-checked against the
vector's sum. Not the entity's charge, which is carried on the entity and is why the five carbons of
a cyclopentadienyl ring can hold equal contributions.
**In code:** `ElectronCountsForm`, the leading `electron-counts` of an aromatic or multicenter string.

### Embedding kind

**Embedding kind** selects how strictly a correspondence must preserve non-edges, and is a required
argument to common-subgraph operations.

- **Induced** — a pair of mapped nodes is adjacent in one graph exactly when it is adjacent in the
  other. An edge present on one side and absent on the other is inadmissible.
- **Monomorphism** — edges must map to edges, but the host may carry additional edges between mapped
  nodes.

The distinction is what Raymond and Willett call maximum common *induced* subgraph against maximum
common *edge* subgraph, and it decides whether the "exactly one source edge exists" case is
admissible in the modular product. Substructure matching does not take an `EmbeddingKind`: matching
is always an open-world monomorphism, and non-adjacency is expressed per atom pair via negated
[path constraints](#path-constraint) (`Not(Path(u, v, Bond(*)))`).

**Not:** an algorithm, or a substructure-matching parameter. `EmbeddingKind` says which common-subgraph
answer is wanted; `*Algorithm` says how to compute it.
**In code:** `EmbeddingKind::Induced`, `EmbeddingKind::Monomorphism`; also `McisAlgorithm` and
`McesAlgorithm`.

### Entity

An **entity** is one of the eight kinds represented by `Entity`: atom, localized bond, dative bond,
aromatic system, multicenter bond, noncovalent bond, stereo atom, or stereo bond. Use the concrete
entity name in diagnostics and action fields when it matters which kind is affected.

**Not:** *kind*, which is the discriminant naming an entity's category rather than an instance. Not
*overlay* either: entity covers all eight kinds, overlay covers the six that are not
topology.
**In code:** `Entity`, `EntityKind`.

### Entity constraint

An **entity constraint** is the broad category of constraints stored on or addressed to an entity. It
includes ring constraints.

**Not:** a name for the non-ring subset — use *incidence constraint* for that.
**In code:** `EntityConstraint` must not be narrowed to the non-ring subset.

### Equality ladder

The equality ladder follows the normalization, reframing, and canonicalization pipeline.
`framed_eq_under` is the explicit entity-id-witness form of `framed_eq`, not another quotient
level.

- **`==`** — derived structural equality of the stored IR. Same structure, constraints, ids, and order.
  Deliberately *not* chemical identity, so it stays cheap on the hot path.
- **`normalized_eq`** — equality of normal forms in the current entity-id and participant frame.
- **`framed_eq`** — equality after normalization and participant-frame selection.
  **`framed_eq_under`** of `Molecule` and `ReactionSpan` first remaps entity ids through an
  explicitly supplied `MoleculeRemapping`, then performs framed equality.
- **`canonical_eq`** — equality of complete aggregate canonical forms under a shared context. The
  implementation finds the entity-id remapping itself rather than receiving an id witness from
  the caller.

For integrity-valid inputs whose complete canonicalization succeeds, `canonical_eq` holds exactly
when a remapping exists under which `framed_eq_under` holds. An aggregate that fails at one stage is
compared by the equality of the stage before: two failed canonicalizations compare by `framed_eq`,
two failed reframings by `normalized_eq`, and two failed normalizations by `==`.

Every equality of the ladder includes constraints. Canonicalization reads an inline constraint with
the form of its entity and a molecule-level constraint in the complete search. This is especially
important for patterns, where constraints are not redundant with the structural description.

**Not:** each other. Reaching for `==` when `normalized_eq` or `framed_eq` is meant is the common
error, because `==` exists on everything and silently answers a different question.
**In code:** `PartialEq`, `Normalize::normalized_eq`, `Reframe::framed_eq`,
`Molecule::framed_eq_under`, `ReactionSpan::framed_eq_under`, and `Canonicalize::canonical_eq`.

### Error

An **error** is an operational or setup failure outside the semantic `Solution`, such as a failed
transaction or unavailable model parameters.

**Not:** contradiction, failure, inconsistency — all of which are semantic.
**In code:** the `Err` side of `Result<Solution<_, _>, _>`. Every module error type implements
`umol_utils::UmolError`, which supplies `as_any` for downcasting; `Box<dyn UmolError>` is the
cross-module boundary form and `?` promotes into it.

### Failure

A **failure** is a policy-free derivation classification. A constraint failure means that a
non-vacuous constraint cannot produce a valid entity under the selected topology and model. An entity
failure means that a structurally readable entity is not realizable under them.

**Not:** error (operational, not semantic); contradiction (a failure is not yet one — a resolver may
be configured to retain or remove the affected input).
See [realizability failures and recovery](operations.md#realizability-failures-and-recovery) for
resolver policy semantics.
**In code:** —

### Features

A **features** type is a bitflag set of independently combinable switches. Callers may select any
meaningful subset; the values do not represent steps in a single hierarchy.

Use a domain-qualified name when the switches describe one operation's inputs. SmilesSyntaxFlags
selects accepted and emitted syntax with independently combinable bits. Graph-symmetry constraint
participation is a single bool in GraphSymmetryConfig.

**Not:** *level*, whose alternatives are mutually exclusive nested layers.
**In code:** SmilesSyntaxFlags.

### Form

A **`*Form`** is a graph-IR type that implements `Lattice`. The suffix marks exactly that property:
every Rust `*Form` implements `Lattice`, and a non-lattice type must not carry the suffix. Python
`*Form` classes bind the corresponding Rust forms and expose the same operations. Forms range from
leaf values such as `NumForm` to complete entity forms and constraint containers.

The non-lattice aggregate roots are `Molecule`, `Reaction`, and `ReactionSpan`. They use bare names
because they are complete graph-model objects, not lattice values. Role-bearing types such as
`MoleculeDsl`, `MoleculeDefaults`, `AtomUpdate`, and `AtomDelta` retain their role suffixes.

**Not:** an abstract syntax tree, a DSL boundary type, a computational [`*Value`](#value) (such as
`BooleanValue`, which uses truth order rather than `Lattice` information order), a [`Solution`](#solution)
operation verdict, or a suffix for every graph-IR value.
**In code:** `AtomForm`, `AtomConstraintsForm`, `NumForm`; `Molecule`, `Reaction`, `ReactionSpan`.

### Full

**Full** is the private terminal description level: the complete molecular structure plus
molecule-level constraints. It is not a public canonicalization selector.

`IncidenceLevel::Full` has a narrower carrier-specific use: it means every structural entity is
present in the incidence graph. Constraints are not incidence entities, so this carrier corresponds
to `DescriptionLevel::Structure`, not `DescriptionLevel::Full`.

**Not:** a chemistry model or conformance pass. The full description preserves the complete
represented assertion; it does not validate it.
**In code:** private `DescriptionLevel::Full`; private `IncidenceLevel::Full` in its
carrier-specific sense.

### Graph symmetry

GraphSymmetry is auxiliary search data computed for a molecular representation. It contains no
molecule and retains no final query answers. Molecule and GraphSymmetryView provide chirality,
proper and proper-or-mirror atom orbits, and batch stereogenic-site kinds. GraphSymmetryView
borrows the molecule and owns or borrows the auxiliary data, following RingViews.

The operations read supplied forms without normalization. include_constraints chooses entity
constraint participation, independently of entity-kind selection. Meaningful readings require
matching molecule/data context; pairing does not validate that relationship. Recompute the data
after relevant molecular changes.

**In code:** GraphSymmetry, GraphSymmetryConfig, GraphSymmetryView.

### Ground term

A **ground term** is a structure in which every inherent field holds a definite value. Groundness is
structural: it says the lattice is resolved to a bottom element, not that the structure satisfies
chemistry invariants or that its entities are mutually consistent.

`AsLit` is the exact projection out of a ground value, bound by the totality law
`value.is_ground() == value.as_lit().is_some()`. It does not normalize, apply defaults, validate,
or merge ground states that happen to have the same downstream numerical effect.

**Not:** valid, or chemically admissible. Structural groundness is separate from both. Not the chemistry-level determinedness of a molecule or entity, which is *concrete*.
**In code:** `Lattice::is_ground`, `AsLit::as_lit`, `Ground<T>` (planned).

### Graph IR

The **graph IR** is the explicit representation of the graph model. Its Rust package and public
module path are `umol-graph-ir` and `umol_graph_ir::ir`. Boundary conversions use `FromIr`,
`IntoIr`, `TryFromIr`, and `TryIntoIr`; their associated type is `Context`.

**Not:** the surface DSL, the format-level table IR, or a module retained under the renamed
crate.
**In code:** `umol_graph_ir::ir`; the `*Ir` conversion traits.

### Id, handle, and argument

Three ways to refer to an entity, at three stages.

- **`*Id`** — a resolved index into the entity table, a transparent `u32`. `AtomId`, `BondId`,
  `AromaticSystemId`.
- **`*Handle`** — a reference *within an edit batch*: either an existing `*Id`, or the Nth
  entity-creating edit earlier in the same batch. It refers to something that may not exist yet.
- **`*Arg`** — a builder argument that may create or refer: a spec creates, an integer selects by
  creation position, a name selects by name.

**Not:** each other. A `*Handle` outside a batch and an `*Arg` outside a builder are both meaningless.
**In code:** `AtomId`, `AtomHandle`, `AtomArg`; likewise per entity kind.

### Incidence

**Incidence** is the structural relationship between an entity and a relation it participates in: an
atom is incident with the bonds and overlays that name it. The word names the relationship, never the
value derived from it, and never the value's type — an incidence-derived value may be a Boolean, a
count, or a weighted sum.

The notion appears at three levels and they are the same idea:

- the `incident*` accessors on an entity view;
- the **incidence index** carried by a relation set, routed from every participant's `refs()`, which
  is what makes a relation reachable from any of its participants; in a birelation set the index
  spans both factors, so reachability does not depend on which id-space a participant belongs to;
- the **incidence graph**, where the relationship is made explicit as edges.

**Not:** *projection*, which is the operation that reads a value across an incidence. Incidence is
the relationship; projection is what you do with it.
**In code:** `incident*` methods; crate-private `IncidenceGraph`.

### Incidence constraint

An **incidence constraint** is an entity-local constraint whose value is derived from the entity's
fields and directly incident localized bonds or overlay relations, without running a separate graph
algorithm. The category includes:

- degree and valence aggregates over incident localized bonds;
- donated- and accepted-pair aggregates over incident dative bonds;
- aromatic-valence and aromatic-bond values from incident aromatic systems;
- multicenter-valence values from incident multicenter bonds;
- the corresponding directly incident stereo relations.

`Incidence` names the structural relationship, not the value type. An incidence-derived value may be
Boolean, a count, or a weighted sum.

**Not:** *relational constraint* (which has a narrower existing meaning); *projection*; a synonym for
the whole entity-constraint category.
**In code:** the incidence-constraint component of tier-2 invariants validation; the established
`incident*` methods expose the same relationship.

### Incidence graph

The **incidence graph** is a crate-private overlay-augmented graph over a molecular representation:
atoms occupy the leading nodes, localized bonds stay as direct edges between their endpoint atoms,
and only selected overlay relations become **pseudonodes** wired to their participating atoms by
role-labeled incidence edges. Because localized bonds are kept as direct edges rather than
subdivided into nodes, it is not a bipartite Levi graph. Everything defined over edge-colored simple
graphs then applies to the entity model unchanged — canonical labeling, automorphisms, subgraph
isomorphism — with no bespoke hypergraph algorithm.

Stereo entities attach via `StereoAnchor` edges to their site atom(s) (carrying virtual-ligand
flags) and `StereoLigand` edges to their distinct explicit atom ligands; for a stereo bond, the two
endpoint anchors uniquely identify the site bond on a simple graph. Bond direction is not encoded
structurally either: edge coloring separates the endpoints of a directed bond, so a dative donor
and acceptor are never automorphism-equivalent.

`IncidenceLevel` names three crate-private carrier levels, which land on the chemist's own
hierarchy: `Topology` is atoms and localized bonds (AB, with no pseudonodes), `Constitution` adds
the non-stereo domain (DAMN), and `Full` adds the stereo domain (SS). The final name means the
complete incidence carrier; constraints have no incidence nodes. The parallel description level for
this carrier is `Structure`.

**Cost, and why it is not the default.** Even without subdividing localized bonds, the incidence
graph allocates pseudonodes and incidence edges for overlays and inflates host atom degrees with
overlay attachments. So `SubstructureMatchAlgorithm::GraphAndOverlays` — match the atom-and-bond
topology directly, then verify overlays against the correspondence — is the default, and `Incidence`
is chosen when the connectivity a pattern turns on is carried by an overlay rather than by bonds.
Both return the same matches; the difference is pruning, not semantics.

**Not:** a bipartite Levi graph; the molecular topology, which is the atom-and-bond graph itself.
The incidence graph is an internal algorithmic construction over a structure, not a public
representation of one.
**In code:** crate-private `IncidenceGraph`, `IncidenceNodeId`, `IncidenceEdgeId`, `IncidenceEdge`,
`Incidence`, `IncidenceLevel`, `incidence_graph`; public `SubstructureMatchAlgorithm::Incidence`.

### Inconsistency

An **inconsistency** is the policy-free umbrella classification for a constraint failure, entity
failure, or entity/constraint mismatch found during derivation. An inconsistency does not by itself
select an authority or recovery action.

**Not:** contradiction, which is a semantic outcome rather than a derivation classification.
See [resolution](operations.md#resolution) for conflict handling and failure recovery.
**In code:** `AromaticityInconsistency`, `StereoInconsistency`, which identify the exact constraint
site and entity involved.

### Inherent field

An **inherent field** identifies an entity and is always present on it, though its value may be
undetermined.

**Not:** constraint, which restricts admitted states without contributing to identity and may be
absent.
**In code:** the non-constraint fields of each entity `*Form`.

### Integrity

**Integrity** is the tier-1 construction contract of a graph-IR representation: well-formed storage,
resolvable stored references, required parallel-collection shapes, fixed entity-relation semantics,
and kind-dependent values needed to interpret the representation. Constraint satisfaction and other
model-independent semantic conditions are invariants rather than integrity.

**Not:** an invariant or conformance. Integrity is established by construction and checked in
`umol-graph-ir`; it is not a `Solution` verdict.
**In code:** crate-private `check_integrity`, public `*IntegrityError`.

### Integrity check

An **integrity check** is the graph-IR-owned, error-valued operation that enforces tier 1. It returns
`Result<(), *IntegrityError>` and is shared by checked constructors, boundary conversions, and every
path that publishes the IR type. Trusted asserted constructors use the same implementation and
change only the failure reporting. The operation is crate-private: callers publish through the
checked or asserted boundary rather than validating an already published aggregate. There is no
public validator or `*Checker` object.

**Not:** a validator. Validators return semantic `Solution` values and belong in `umol-graph`.
**In code:** crate-private `Molecule::check_integrity`, `Reaction::check_integrity`, and
`ReactionSpan::check_integrity`; the public corresponding `*IntegrityError` types.

### Into suffix

The **`_into` suffix** names the in-place counterpart of a consuming operation. It mutably borrows
the value being transformed and preserves its entry state on rejection under the operation's
documented equivalence. The bare verb consumes that value. Recovery may use a transaction or
complete planning before mutation; the suffix does not require a rollback journal.

**Not:** the `into_` conversion prefix; the `_from` or `_with` names of in-place two-operand
operations.
**In code:** Resolver::resolve_into, Resolver::project_into, Resolver::resolve_into_with_report,
Transformer::transform_into, Transform::fold_hydrogens_into.

### Invariant

An **invariant** is a model-independent physical or mathematical condition over an otherwise
well-formed structure. Agreement between an independently meaningful stored constraint and its
model-independent derived value is also an invariant.

**Not:** integrity or conformance. Invariants are tier-2 semantic validation in `umol-graph`.
**In code:** `validate_invariants`, `*InvariantsValidator`, including
`ValenceInvariantsValidator` and `SpinInvariantsValidator`.

### Key and kind

A **kind** is a unit-variant discriminant enum naming an alternative without parameters; a
**key** is a discriminant that carries parameters. Each entity form has a `*FieldKind` enum that
enumerates its inherent fields, as `AtomFieldKind` for `AtomForm`. `AtomConstraintKey` is a key
because `RingMembership(RingScope)` carries its scope.

**Not:** interchangeable — a parameterless discriminant enum is a kind, not a key.
**In code:** `AtomFieldKind`, `BondFieldKind`, `DativeBondFieldKind`, `AromaticSystemFieldKind`,
`MulticenterBondFieldKind`, `NoncovalentBondFieldKind`, `StereoAtomFieldKind`, and
`StereoBondFieldKind`; `AtomConstraintKey` and the per-entity-kind constraint keys.

### Lattice

**Lattice** is the internal term for the partial order on attribute values under which matching,
meet, and join are defined. The whitepaper calls it the *attribute lattice*; "attribute" is a
clarification added for chemist readers and is not repository terminology.

**Not:** *attribute lattice* in code or internal documentation.
**In code:** `Lattice`, `meet`, `join`, `matches`, `is_compatible`.

### Leaf type

A **leaf type** is a lattice-valued attribute that bottoms out in a concrete domain rather than in
other forms. Every leaf follows one shape: an `Undetermined` variant as the top of the lattice, a
`Lit` variant carrying a definite value, and whatever enrichments the domain admits.

`BooleanForm` is the minimal case, `Undetermined | Lit(bool)`. `NumForm` is the richest, adding
`LitSet`, `RangeFrom`, `RangeTo`, and the two expression arms. `ElectronCountsForm` is shared by
aromatic systems and multicenter bonds rather than duplicated per kind.

A new leaf type should follow the same shape, and should implement `AsLit` so that
`is_ground() == as_lit().is_some()` holds.

**Not:** an entity type, which is a record of leaves plus a constraint store.
**In code:** `BooleanForm`, `NumForm`, `ElectronCountsForm`, `UnpairedElectronsForm`, `ElementForm`,
`IsotopeMassForm`.

### Level

A **level** is one member of a closed enum of nested named layers. Selecting a level includes every
lower layer; the alternatives cannot be combined independently.

Private `DescriptionLevel` classifies cumulative parts of the graph-IR description for complete
canonicalization. Future structural entity kinds enter the first applicable level without changing
the meanings of earlier levels; future constraint variants enter `Full`.

`IncidenceLevel` stops at `Full`, using that name for the complete structural carrier because
constraints do not occur in an incidence graph. Thus `IncidenceLevel::Full` supplies the carrier for
`DescriptionLevel::Structure`.

The corresponding disjoint entity domains are topology (AB), non-stereo (DAMN), and stereo (SS).
They form the cumulative levels `Constitution = Topology + NonStereo` and
`Structure = Constitution + Stereo`; overlays are `NonStereo + Stereo`. A domain groups the entity
kinds introduced together, whereas a level includes that domain and every preceding domain.

**Not:** *features*, which are independently combinable bitflags; *selection*, which does not express
the nested relation.
**In code:** private `DescriptionLevel`, `IncidenceLevel`.

### Ligand and site

A stereo entity has two role-distinguished participant groups.

- The **site** is the atom or bond bearing the configuration. A stereo atom's site is an atom; a
  stereo bond's site is a bond.
- The **ligands** are the ordered frame against which the configuration index is read. Order is
  significant: the coset is meaningless without it.

A ligand need not be an atom of the graph. A **virtual ligand** occupies a coordination position
without a corresponding node. ImplicitHydrogen and LonePair identify specific virtual kinds;
Virtual denotes a generic virtual substituent whose chemical identity has not been specified.
Each is borne by a named atom. These are distinct kinds under exact ligand equality and matching.
This expresses a sulfoxide or pyramidal amine without materializing a hydrogen or lone-pair atom,
and permits a complete frame to carry a generic virtual ligand before chemical identification.

Stereo views expose the ordered compound ligand identifiers through `ligand_ids()` as a borrowed
`&[StereoLigand]`. Each value identifies a ligand by its atom id and kind. `atom_ligand_ids()`
selects actual-atom ligands and yields their `AtomId` values.

A published stereo frame contains pairwise-distinct complete ligand values and at most
`MAX_DEGREE` ligands. Two equal virtual ligands with the same anchor and kind are therefore
prohibited; different virtual kinds on the same anchor remain distinct. Explicit
hydrogens are atoms and remain distinct by atom id.

**Not:** *participant* used flatly. Site and ligands are both participants, but they are not
interchangeable, and diagnostics should say which.
**In code:** `StereoLigand`, `StereoLigandKind::{Atom, ImplicitHydrogen, LonePair, Virtual}`; `:site` and
`:ligands` in the notation. Virtual kinds are written `[:h atom]`, `[:lp atom]`, and `[:virt atom]`.

### Localized bond

A **localized bond** is a σ bond between exactly two atoms, carried as an edge of the molecular
topology. Unqualified, *bond* means localized bond.

Dative, multicenter and noncovalent bonds are overlay entities and are never called *bond* without
their qualifier.

**Not:** any overlay entity. The distinction is the topology/overlay split: a localized bond is an
edge, the others are relations.
**In code:** `BondForm`, `BondId`, `:bonds`.

### Matching

**Matching** carries two senses, both standard in their own literature and neither available to be
renamed. Qualify it where context does not.

- **Graph matching** — a set of edges with no shared endpoints. This is the combinatorial object:
  maximum, perfect and bipartite matchings, used by the kekulizer to assign double bonds.
- **Pattern matching** — finding embeddings of a pattern in a host, and separately the lattice
  relation `matches` where a pattern admits a value.

`BondMatching` is the first sense — a typed wrapper over `umol_graph_core::Matching` exposing matched
bonds and matched-atom membership — while `substructure_matches` and `SubstructureMatchAlgorithm` are
the second. The two sit close together in the module tree, so a reader arriving from substructure
search will read `BondMatching` as a match result unless told otherwise.

**`satisfies`** is the receiver-inverted reading of the lattice relation:
`target.satisfies(pattern)` iff `pattern.matches(target)`. It exists because a view must be a
receiver and stands on the target side; the `Lattice` default is the definition and is never
overridden.

**Not:** interchangeable, and neither is *correspondence*, which is the *result* of pattern matching
rather than the operation.
**In code:** first sense — `Matching`, `BondMatching`, `PerfectMatchingAlgorithm`,
`MatchingEnumerationAlgorithm`; second sense — `substructure_matches`, `has_substructure_match`,
`first_substructure_match`, `count_substructure_matches`, `SubstructureMatchAlgorithm`,
`PreparedSubstructurePattern`, `PreparedSubstructureHost`, `Lattice::matches`.

### Mismatch

A **mismatch** means that a constraint and entity, or a constraint and its derived value, are each
independently meaningful but disagree.

**Not:** failure (where one side is not realizable at all).
See [refinement and conflicts](operations.md#refinement-and-conflicts) for resolver rejection.
**In code:** concrete names in diagnostic variants and config fields, such as
`AromaticValenceMismatch`, `CisTransStereoMismatch`.

### Model

A **model** contains semantic choices defining which result is chemically accepted. Named preset
constructors freeze a format's reading — `ValenceModel::smiles()` (the umol-owned SMILES table
with the `MostSaturated` tie-break), `ValenceModel::mdl()` (the frozen MDL table, likewise),
`AromaticityModel::daylight()` and `::mdl()`. Preset tables are frozen releases whose revisions
are new names; the living defaults promise only candidate-set monotonicity under additions.

**Not:** config, policy, algorithm.
**In code:** `ChemistryModel`, `ValenceModel`, `AromaticityModel`, `StereoModel`, `RingModel`.

### Molecular structure

A **molecular structure** is a molecular topology together with its overlay entities.

**Not:** molecular topology, which excludes them.
**In code:** `Molecule::is_concrete` reads the structure's determinedness.

### Molecular topology

The **molecular topology** is the attributed undirected simple graph of atoms and localized bonds,
carrying no aromatic, stereo, or coordination information.

**Not:** molecular structure, which includes the overlay entities.
**In code:** —

### Molecule atom

A **molecule atom** is an atom addressed within its molecule, passed as `&Molecule` plus `AtomId`
per the view rule. Operation names distinguish it from the owned form: `*_molecule_atom` takes the
molecule and the id, while bare `*_atom` takes an `AtomForm` outside any molecule context. The
pairs `check_atom`/`check_molecule_atom`, `for_atom`/`for_molecule_atom`, and
`resolve_atom`/`resolve_molecule_atom` follow this convention, which extends to every entity kind.

**Not:** "standalone atom" or "free-standing atom" for the form-level case — the bare operation
name with its `AtomForm` parameter already carries it.
**In code:** `*_molecule_atom` operations; bare `*_atom` operations on `AtomForm`.

### Narrow and widen

**Narrowing** moves a value down the attribute lattice and **widening** moves it up: the in-place
meet and the in-place join. Narrowing is what resolution does, and it returns whether the value
actually changed; widening returns `Err(NoJoinError)` where no join exists.

These are the plain English words for descending and ascending an order of admitted-value sets, and
they are the right ones. `meet_with` and `join_with` would name the operation rather than its effect;
`refine_with` would collide with refinement, which is the order relation itself; `restrict` and
`relax` are vaguer; `intersect` and `union` are wrong for lattices that are not sets.

**Note for readers arriving from abstract interpretation.** That field uses both words for specific
operators that are *not* the lattice operations: widening (∇) deliberately over-approximates the join
so that iteration over an infinite-height lattice terminates, and narrowing (Δ) is the bounded descent
that recovers precision afterwards. Neither applies here — there is no fixpoint iteration and no
termination problem — so `widen_with` really is the join and `narrow_from` really is the meet.

**Not:** the abstract-interpretation operators of the same names. Not *refinement*, which is the order
relation rather than an operation.
**In code:** `Lattice::narrow_from`, `Lattice::widen_with`, `meet`, `join`.

### Noncovalent kind

The **kind** of a noncovalent bond is its interaction type, and it is the entity's only inherent
attribute beyond charge and spin: `HydrogenBond`, `HalogenBond`, `ChalcogenBond`, `Ionic`,
`VanDerWaals`.

**Not:** an order or a strength. Noncovalent bonds carry no order, which is one reason they are
overlays despite their binary shape.
**In code:** `NoncovalentBondKind`, `NoncovalentBondKindForm`; the notation literals `Hbd`, `Xbd`,
`Ybd`, `Ion`, `Vdw`.

### Non-stereo

**Non-stereo** is the DAMN entity domain: dative bonds, aromatic systems, multicenter bonds, and
noncovalent bonds. It excludes topology (AB) and stereo entities (SS). Constitution is topology plus
non-stereo; overlays are non-stereo plus stereo.

**Not:** constitution, which also includes topology; overlays, which also include stereo.
**In code:** no dedicated name; `DescriptionLevel::Constitution` and
`IncidenceLevel::Constitution` add this domain to topology.

### Normalize

**Normalize** puts a form into a deterministic normal form without changing entity ids or
participant frames. It folds value expressions, normalizes set representations, flattens and
deduplicates logical constraints, normalizes entity fields and constraints, and normalizes
fixed-frame transformation values such as `Deltas`. It is context-free, idempotent on satisfiable
values, and returns `Err(Contradiction)` for an unsatisfiable represented value.

**Normalized equality** is `normalized_eq`: two values are equal in the current frame when their
normal forms are structurally equal.

**Not:** aggregate canonicalization, which selects an entity and participant frame and requires an
explicit context. Not chemical standardization, resolution, validation, or repair.
**In code:** `Normalize`, `normalize`, `Normalize::normalized_eq`.

### Normalizer

The allowed permutation carrying a ligand frame to its least presentation. In code:
`CosetSpace::normalizer`, with `CosetSpace::allows` testing membership in the parent group. The
name refers to the returned permutation; this frame selection belongs to reframing despite the
shared stem with *normalize*. **Not:** the group-theoretic normalizer
subgroup `N_P(R)`, which does not occur in code.

### Operation names

Engine is the broader term for a resolver or transformer. Use the specific term when it is known.

Choose names according to what they describe:

- Types that perform operations use names such as Resolver, ValenceResolver, and
  ConstraintValidator. A selector names what it selects, as in ParserType.
- Use the **verb stem** for configs, state, reports, errors, and contradictions:
  `ResolveConfig`, `ResolveState`, `ResolveReport`,
  `ResolveError`, `ParseError`, `ValidateConfig`, `KekulizeConfig`. This is the default for
  operation-adjacent types.
- The **operation noun** is reserved for prose and for result objects that name a completed act
  as data (`AromaticityDerivation`); when the result object has a more specific name
  (`ResolveReport`, a coloring, a matching), prefer it.

Implementations qualified by a method use `<Method><Domain>`: `CountsValence`,
`AtomTypingValence`, `HueckelAromaticity`, `HmoAromaticity`, `ClarAromaticity`.
The method and domain identify the implementation without an additional suffix.

**Not:** type-name stems for errors and configs (`ResolverError`, `ValidatorError`,
`KekulizerError`); operation nouns in config names (`KekulizationConfig`); redundant
implementation suffixes (`HueckelAromaticityPerceiver`).
**In code:** `Resolver`/`ResolveConfig`/`ResolveState`/`ResolveReport`, `ValidateError`,
`KekulizeConfig`, `AromaticityPerceiver`, `CountsValence`.

### Overlay

An **overlay** is one of the six entity kinds that are not molecular topology: the non-stereo DAMN
entities plus the stereo SS entities. Atoms and localized bonds are the topology (AB) and are not
overlays.

**Not:** *relation* or *hyperedge*, which are whitepaper framings for the same thing and appear in
source comments descriptively; overlay is the repository term. Not *entity*, which is the umbrella
over all eight kinds.
**In code:** `GraphAndOverlays`, `verify_overlays`, `RemovedOverlays`.

### Participant

A **participant** is an entity referenced by an overlay entity — the atoms of an aromatic system, the
donors and acceptor of a dative bond, the site and ligands of a stereo element.

The word carries the same idea at two layers. In `umol-graph-core` a participant is a typed value
occupying a relation factor, routed through the incidence index; in the entity model it is the atom
or bond an overlay refers to. The lower layer is the mechanism for the upper one.

**Not:** member, constituent, or argument.
**In code:** `ParticipantPosition`, `RelationParticipant`.

### Partner

A **partner** is the atom bonded to an explicit substituent (such as a foldable hydrogen) or
carrying implicit hydrogens to be unfolded into explicit hydrogen neighbors.

Use `partner` / `partners` across hydrogen folding, unfolding, and similar atom-to-substituent
relationships rather than separate nouns for each direction.

**Not:** *bearer*, which is narrower and not part of the public vocabulary; *site*, which names
the focal atom or bond of a stereo entity.
**In code:** `UnfoldHydrogensSelection::partners`, `FoldHydrogensError::NonConcretePartnerHydrogenCount`.

### Path constraint

A **path constraint** is a molecule-scope predicate relating two atoms (`start`, `end`) by the
existence of a simple path (no repeated vertices) over localized bonds whose bond-label sequence
satisfies a recursive `PathExpr` (steps of `Bond(BondForm)` under `Repeat { expr, count: NumForm }`).
Interior atoms of a witness path are unbound and blind to the embedding; `start == end` is valid
and admits only the trivial zero-edge path. Absence (non-adjacency, different connected components,
or minimum shortest-path separation) is expressed by wrapping the leaf in tree-level `Constraint::Not`
rather than inside `PathExpr`. In the DSL, `{:intramolecular [a b]}` (two distinct atom refs) is
parse sugar for `Path(a, b, Repeat(Bond(*), 1..))`.

**Not:** a bond entry (which is a mapped, editable topology entity), a walk (which may revisit
vertices), or an `EmbeddingKind::Induced` matching flag.
**In code:** `MoleculeConstraint::Path`, `PathExpr`, `PathExprDsl`, `:path`, `:intramolecular`.

### Patch algebra

A **delta** is the morphism between two entity states, and the pair of operations over it is a patch
algebra: `apply` carries a state forward by a delta, `diff` factors two states back into the deltas
between them.

The law is `apply(lhs, diff(lhs, rhs)) == rhs`. The entity update API states the same law as
`x.update(x.difference_to(y)) == y`. Both are read under `normalized_eq`, not `==`: a delta's payload is
compared up to normal form, so the law holds for values that are equivalent rather than identical.
Applying a delta checks its `old` against the stored state the same way.

**Naming split to resolve.** One law, two spellings — `apply`/`diff` on `EntityPatch`,
`update`/`difference_to` on the entity update surface. Pick one pair before either grows further; a
reader who learns the law under one name will not find it under the other.

**Not:** edit application, which executes a whole edit plan and publishes only on success. A patch
is an entity-level morphism; a transaction is a rollback-capable molecule-level lifecycle.
**In code:** `EntityPatch::apply`, `EntityPatch::diff`, `update`, `difference_to`.

### Perception

**Perception** applies a selected chemistry model and algorithms to identify or assess structural
entities. It produces a policy-free derivation.

**Not:** resolution (which applies policy and edits), validation.
**In code:** `AromaticityPerceiver`, `StereoPerceiver`.

### Permutation and dynamic permutation

A **permutation** is a bijective action on the integer positions of one frame. Both carriers use a
one-line image with the direction `new[i] = old[action[i]]` and composition `(f ∘ g)(x) = f(g(x))`;
`between(from, to)` derives the unique action carrying `from` to `to` and returns `None` when no
unique action exists.

`Permutation` stores up to `MAX_DEGREE` positions in a fixed array and is `Copy`. It supports the
bounded permutation-group (`PermutationGroup`, `OrientedPermutationGroup`), coset (`CosetSpace`),
and stereo algebra. `DynPermutation` owns compact `Vec<u32>` storage, has no fixed maximum degree,
and is not `Copy`; it carries actions for ordinary relation frames and arbitrary-degree permutation
groups (`DynPermutationGroup`, lazy `DynPermutationGroupIter`, `GroupOrder`, `PermutationGroupError`,
`SimsFilter`, `SchreierTree`, `StabilizerChain`, and `SubgroupGenerators`). Across the arbitrary-degree
group surface, degrees, scalar point indices, point slices, and error fields use `usize`, while compact
stored slices (`image`, `orbit`, `base`, `orbit_representatives`) return `&[u32]`. Orbit queries across
`DynPermutationGroup`, `AutomorphismGroup`, `TargetSymmetry`, and `AtomAutomorphismGroup` use complete
`representative` (`orbit_representative`, `orbit_representatives`, `is_orbit_representative`,
`same_orbit`) alongside sorted member lists (`orbit_of`, `orbits`). The two permutation names
distinguish representation and degree, not two action conventions.

The image contains participant positions, never graph or entity ids. `ParticipantPosition` remains
the graph-core storage-facing position type and does not enter either action carrier.

**Not:** a remapping, which relabels every source id into another id space; a correspondence, which
pairs ids in two declared carriers and may be partial; or a compaction, which maps surviving ids and
has no image for removals.
**In code:** `Permutation`, `DynPermutation`, `MAX_DEGREE`, `GroupOrder`, `PermutationGroupError`,
`SimsFilter`, `SchreierTree`, `StabilizerChain`, `SubgroupGenerators`, `DynPermutationGroup`,
`DynPermutationGroupIter`, `FrameTransport::Action`.

### Plan

A **plan** is the complete edit sequence derived without mutating the source object.

**Not:** application (which executes a plan).
**In code:** `plan`.

### Policy

A **policy** is operational configuration mapping a classified inconsistency to a recovery action.
Within the chemistry layer, policies belong to resolvers, not perception, derivation, chemistry
models, or validators. The suffix is also used outside that layer for the same shape of decision —
`DuplicateKeyPolicy` in `umol-edn` maps a duplicate map key to `Error` or `LastWins` — so the
resolver restriction scopes where policies may live in `umol-graph`, not what the suffix means. A policy
enum is shared when the available action set is identical; the config field supplies the concrete
constraint or entity context.

**Not:** model. A model determines chemical acceptance; a policy determines what an operation does
after acceptance or inconsistency has been established.
The [resolver recovery contract](operations.md#realizability-failures-and-recovery) defines which
classified failures admit recovery and how conflicts differ.
**In code:** `AromaticityFailurePolicy`, `StereoFailurePolicy`.

### Prepared

A **`Prepared*`** type is an immutable, snapshotted carrier that precomputes structural plans,
bitsets, predicate classes, validated/normalized deltas, or transparent lazy caches for repeated
matching or reaction application. Preparation preserves exact parity with the corresponding
one-shot operation and isolates the prepared carrier from later mutations to its source inputs.

**Not:** a `*Scratch` buffer carrier (which is mutable, stateless, and reused across arbitrary
inputs) or an unvalidated open carrier.
**In code:** `PreparedSubgraphQuery`, `PreparedSubgraphTarget`, `PreparedSubstructurePattern`,
`PreparedSubstructureHost`, `PreparedReaction`.

### Principal field

A **principal field** is the [inherent field](#inherent-field) written first in an entity's
compact DSL string.

**Not:** head.
**In code:**

| Entity form | Principal field |
| --- | --- |
| `AtomForm` | `element` |
| `BondForm`, `DativeBondForm` | `order` |
| `AromaticSystemForm`, `MulticenterBondForm` | `electrons` (per-atom counts) |
| `NoncovalentBondForm` | `kind` |
| `StereoAtomForm`, `StereoBondForm` | `configuration` (kind and coset) |

### Projection

Use **projection** for an actual mapping from one representation or indexed relation to another, as
in pullback projections, reaction-side projections, or cycle projection from a subdivision graph. It
may be used descriptively when explaining that an entity relation induces participant values.

**Not:** the public name of stored constraints, or of the incidence-constraint category.
**In code:** —

### React

**React** is the product-oriented convenience operation over reaction application. For one molecule
it applies the reaction and splits each successful right-hand side. For several molecules it first
combines them by disjoint union in input order, then performs the same apply-and-split operation. It
emits one product-component collection per successful match without application or split
correspondences.

**Not:** `apply`, which returns unsplit products; reaction construction or composition.
**In code:** `React`, `react`, `react_prepared`, `react_all`, `react_all_prepared`,
`ReactionProductsIter`.

### Reaction

A **reaction** is a left-hand-side molecule together with a resolved transformation. Everything else
— the atom map, the right-hand side, the condensed form, the reverse reaction — is *derived* from
`(lhs, deltas)` rather than stored.

The type is homoiconic in the sense the whitepaper claims: a molecule is the empty-deltas case, a
rule is a pattern left-hand side plus deltas, and applying a rule yields a concrete reaction of the
same type.

A reaction can represent either a reusable rule or its realized application to a concrete host.
**In code:** `Reaction`, `lhs`, `Deltas`.

### Reaction span

A **reaction span** is the superimposed `L ∪_K R` graph encoding a reaction's double-pushout rule
span. It carries, per atom and bond, both the before and after state plus a membership tag, and the
span `L ←K→ R` is read off those tags: `K = Unchanged ∪ Modified`, `L = K ∪ Removed`,
`R = K ∪ Added`.

`Modified` — a preserved entity relabeled across the reaction — is the relabeling-DPO reading: the
entity persists in `K` and its label is resolved per side. The tag asserts nothing beyond those two
side values. If they are `normalized_eq`, the entry is semantically a no-op whose normal form is
`Unchanged`. Raw span construction preserves an explicitly supplied tag; `normalize`, `reframe`,
and `canonicalize` collapse it, while `superimpose` may emit `Unchanged` directly because it derives
a standardized span.

A correspondence with values and a direction added is what lifts it to a span.

Raw span construction permits any valid dense union order. Spans derived by `superimpose` or from a
reaction are lhs anchored: lhs-present entities retain lhs ids and rhs-only entities are appended.
For these derived spans, the lhs projection is structurally identical to the source lhs. The rhs
projection is the source rhs reindexed into that reaction frame and is compared under the induced
total correspondence, not by structural equality when the source correspondence crosses entity
order.

**Not:** a correspondence, which is valueless pairing; not a reaction, which is the rule itself.
**In code:** `ReactionSpan`, `lhs()`, `rhs()`.

### Recovery action

A **recovery action** is a policy variant naming what an operation does about a classified
inconsistency. The current resolver actions and their meanings are defined in
[realizability failures and recovery](operations.md#realizability-failures-and-recovery).

**Not:** separate enums created solely to repeat identical variants with longer target-specific
spellings. Policy enums may be shared when they admit exactly the same action set; the config field
supplies the context.
**In code:** Error and Keep on AromaticityFailurePolicy; Error, Keep, and Remove on
StereoFailurePolicy.

### Refinement

**Refinement** names three unrelated operations. Always qualify it.

- **Lattice refinement** — the order relation on attribute values; `b` refines `a` when `a ∧ b = b`.
- **Colour refinement** — the automorphism and canonical-labelling procedure. `RefinementAlgorithm`,
  `umol-graph-core/src/algorithms/refinement.rs`.
- **Circular refinement** — the fingerprint iteration over atom environments.
  `CircularRefinementAlgorithm`, `CircularRefinementHash`.

Both graph refinements take **rounds**: `ToFixpoint` runs until the colouring stabilizes, `Fixed(n)`
runs exactly `n`. A fixed count is what makes a fingerprint reproducible; a fixpoint is what makes a
canonical form.

**Not:** any of the three used unqualified where another could be meant.
**In code:** `RefinementAlgorithm`, `CircularRefinementAlgorithm`, `RefinementRounds`,
`Lattice::matches`.

### Reframe

A **reframe** restates a frame-relative value in a different participant frame. It is the middle of
three nested quotients on a value: `normalize` reduces it, `reframe` reduces and then selects a
frame, `canonicalize` reduces, reframes and then selects ids. Their equalities nest the same way:
`==` refines `normalized_eq`, which refines `framed_eq`, which refines `canonical_eq`.

Pairwise alignment uses `DynPermutation::between` or `Permutation::between` to derive the unique
participant-frame action between two supplied frames, then applies it through
`FrameTransport::reframe_by`.
Integrity prohibits repeated complete participant values, so equal structured incidence determines
one action. `FrameTransport` is the transport-only operation for forms, form spans, delta payloads,
and constraints that can consume an action but do not select a frame. `Reframe` extends `Normalize`
for a frame-owning value, derives its representative action, and selects the frame. A reaction
removal may carry another explicit local ordering of its source incidence: reaction transport
conjugates the owning action by the derived local-to-owner alignment, preserving the relation
between the removal frame and its owner. Normalization instead aligns the removal directly with the
owner before reframing selects another frame.

An action over an entity aggregate uses the aggregate's plural name followed by singular
`FrameAction`: `DativeBondsFrameAction`, `AromaticSystemsFrameAction`,
`MulticenterBondsFrameAction`, `NoncovalentBondsFrameAction`, `StereoAtomsFrameAction`, and
`StereoBondsFrameAction`. `OverlaysFrameAction` is the complete six-component action. The plurality
belongs to the carrier being acted on; `FrameAction` remains singular because the value is one
complete action.

Aggregate actions are operation-issued witnesses with private construction. Their identity,
inverse, and composition operations preserve an exact typed id-and-degree domain, with composition
defined only for equal domains. Consumption is receiver-relative: a frame-relative receiver needs
coverage only for the values it contains and ignores irrelevant action entries. A missing action,
wrong degree, or inadmissible entity-kind subgroup returns `None`.

`representative_action` and `tracked_reframe` materialize the complete input-domain witness for
a downstream consumer. Plain aggregate `reframe` fuses local action derivation and transport and
does not allocate that complete witness merely to discard it. `OverlaysFrameAction` covers
`Molecule`, `Reaction`, and `ReactionSpan` roots and their frame-relative constraints; a bare
`Deltas` value has no complete action because its owning frames live on the reaction.

**Not:** a remapping, which relabels ids across id spaces and does not touch order; not
canonicalization, which also selects ids.
**In code:** `Reframe`, `FrameTransport`, `representative_action`, `tracked_reframe`, `reframe`,
`reframe_by`, `framed_eq`, `OverlaysFrameAction`.

### Reframe kind

A **reframe kind** classifies a field, a constraint, or a delta of an entity by its behavior under
an action on the participant frame of that entity. An `Independent` value does not refer to the
frame, and an action leaves it unchanged. A `Positional` value has one component per participant,
and an action permutes its components with the participants, as for electron counts. A `Relative`
value is stated relative to the frame, and an action restates it, as for a stereo configuration and
for the ligand-symmetry and topicity constraints of a stereo entity.

A delta that modifies a field or a constraint has the kind of that field or constraint. A delta
that adds or removes an entity carries its participant list and is `Positional`; for a stereo
entity it also carries a configuration and is `Relative`.

**Not:** a frame action, which is the permutation applied to the frame.
**In code:** `ReframeKind`; `reframe_kind` on the `*FieldKind` and `*ConstraintKey` enums and on
the deltas of the six overlay kinds.

### Relation set

A **relation set** stores n-ary relations over typed participants — `NodeId`, `EdgeId`, or an
external type implementing `RelationParticipant` — with a shared incidence index so that a relation
is reachable from any of its participants.

Three axes parameterize a set, and the vocabulary is worth keeping straight:

- **arity** — `FixedRelationSet` has compile-time-known arity; `VarRelationSet` is variable-arity;
- **factor** — a birelation set relates *two* factors, each with its own participant type and arity.
  `FixedFixedBirelationSet`, `FixedVarBirelationSet`, `VarVarBirelationSet`.

A set stores the participant sequence it is given. The multiset is the relation's identity; the
stored sequence is the coordinate frame its payload is expressed in, and only graph IR interprets
that frame.

The incidence index of a birelation set spans both factors, so a relation is reachable from a
participant regardless of which id-space it belongs to.

**Not:** a relational-database table, though the whitepaper uses that reading to explain overlays.
Not the overlay itself: an overlay entity is *stored in* a relation set.
**In code:** `FixedRelationSet`, `VarRelationSet`, `FixedFixedBirelationSet`, `RelationParticipant`.

### Relational constraint

A **relational constraint** is a molecule-scope, reference-bearing constraint relating an overlay
entity to atoms, bonds, roles, or predicates.

**Not:** a synonym for *incidence constraint*, merely because the derived value depends on a
relation.
**In code:** `RelationalConstraint`.

### Remapping

A **remapping** is a total bijective old-to-new relabeling with a dense source id space. Every
source id has exactly one image, every target id has exactly one preimage, and no entity is added or
dropped. It is semantics-preserving alpha-renaming rather than a structural edit.

`umol_graph_core::Remapping<Id>` checks that its image vector is a permutation of its dense
source space. `GraphRemapping` aggregates validated node and edge remappings, and
`MoleculeRemapping` aggregates validated remappings for all eight molecule entity kinds.
Borrowed conversions to correspondences preserve all pairings and both counts. Agreement with
an independently supplied object's id-space sizes remains a contextual consumer requirement.

A correspondence describes a semantic remapping only when it is total on both sides and both id
spaces are dense. Relabeling relation participants preserves their stored sequence, so a positional
payload stays aligned without being touched.

**Not:** a correspondence, which may be partial and only records pairing; not a compaction, which
expresses removal by leaving removed source ids without images.
**In code:** `Remapping`, `GraphRemapping`, `MoleculeRemapping`, `remap`.

### Resolution

**Resolution** determines molecular data under a selected model and stored constraints, including
refinement of unresolved attributes and construction of compatible entities. See
[resolution](operations.md#resolution) for conflict, discharge, and recovery rules, and
[data type contracts](data-types.md#resolution-projection-and-transformations) for planning,
ownership, and publication.

**Not:** validation (which does not mutate), perception (which is policy-free), ordinary conversion
(which preserves the supplied description).
**In code:** `Resolver`, `resolve`, `ResolveConfig`.

### Restoration

**Restoration** reinstates removed entities from saved entries at their original ids, returning
survivors to their original positions. Relation restoration preserves surviving participant
values and attributes. Uncompaction translates participant references without mutating storage;
applying those translated references to storage is participant-reference restoration.

**Not:** uncompaction alone, which recovers surviving ids without reconstructing removed entries;
transaction rollback, which coordinates restoration with other recorded changes.
**In code:** `Graph::restore` and relation-set `restore`/`restore_participants`; editor
`restore_topology`, `restore_atoms`, `restore_bonds`, and overlay `restore_*` methods coordinate
molecular restoration.

### Result delivery

**Result delivery** is how a multi-result operation hands results to the caller, and it is
independent of algorithm selection — the `*Algorithm` enum says how to search, the delivery prefix
says how results arrive.

- **`visit_*`** — callback delivery; the visitor returns `ControlFlow`, and `Break` terminates the
  search.
- **`enumerate_*`** — eager collection of every result. Every eager operation returning a
  collection of results carries this prefix, whether or not a visitor form exists.
- **`iter_*`** — a resumable iterator with an explicit search cursor, added only when suspension
  across calls has a consumer.

An operation returning a single value — one output struct, one set, one coloring, a count, an
`Option` — takes none of these prefixes and has no visitor form; plural-sounding names for
single-value operations, such as `automorphisms`, are not delivery prefixes. The general meaning
of `try_*` is defined under *Try prefix*. The execution contract behind the prefixes —
streamability, visitor payload, and emission order — is defined in the algorithm execution guide.

**Not:** *iterative* for visitor delivery — an implementation may remain recursive while visiting
results. Not a bare plural name for an eager collection-returning operation.
**In code:** `visit_simple_cycles`, `visit_relevant_cycles`, `visit_perfect_matchings`,
`enumerate_relevant_cycles`; per the settled migration, `enumerate_subgraph_isomorphisms` and
`visit_subgraph_isomorphisms`.

### Ring constraint

A **ring constraint** is a constraint whose value requires ring enumeration. Ring membership, ring
degree, and ring valence belong here even though they are stored in atom, bond, or dative-bond
constraint containers.

Ring constraints are separate from incidence constraints because their evaluation has an algorithmic
dependency. Their fixed molecular semantics are the Relevant ring set through size 22; the selected
relevant-cycle enumeration algorithm is operational configuration.

**Not:** incidence constraint.
**In code:** the ring-constraint component of tier-2 invariants validation in `umol-graph`.

### Scratch

A **`*Scratch`** type is an opaque, algorithm-independent reusable buffer carrier paired with a
`*_with_scratch` method counterpart.

Admission policy:

- Add a `*Scratch` type and `*_with_scratch` counterpart only when benchmarks establish that
  per-call buffer allocation is a measurable share of runtime in repeated-call loops (search trees,
  stabilizers, batch calls).
- Keep the no-scratch operation as the primary entry point on the same receiver (`Graph`).
- Keep `*Scratch` opaque and problem-scoped rather than backend-specific, reusable across arbitrary
  inputs with output identical to the no-scratch method (prior calls never affect subsequent
  results), and Rust-only unless binding benchmarks justify exposing it to Python.

**Not:** a config, an algorithm parameter, a stateful solver handle, or an observable cache.
**In code:** `AutomorphismScratch`, `SubgraphIsomorphismScratch`,
`Graph::automorphisms_with_scratch`, `Graph::canonical_labeling_with_scratch`,
`PreparedSubgraphQuery::*_with_scratch`.

### Selection

A **`*Selection`** is an open target-selection carrier restricting which entities an operation acts
on. Its optional set fields use `None` for unrestricted selection and `Some(empty)` to select
nothing, expose a pure `matches` predicate, and are validated against the input molecule by the
executing operation rather than at construction.

Target selection does not belong inside `*Config`, which governs operational execution choices
(algorithms, modes, and limits). Operations that take a target selection accept `*Selection`
directly rather than wrapping it inside a configuration struct.

**Not:** [`*Config`](#config) (operational execution), `*Level` (ordered nested structural layers).
**In code:** `FoldHydrogensSelection`, `UnfoldHydrogensSelection`, `StereoSelection`.

### Solution

**`Solution<T, C, U = T>`** represents three semantic outcomes: `Determined(T)`,
`Underdetermined(U)`, or `Contradictory(C)`. The two-parameter form uses T for both
non-contradictory outcomes. Setup and parameter failures travel separately in Result.

An operation must decide which outcomes it treats as success, and the two reasonable answers differ
precisely on `Underdetermined`: a validator accepts it (only `Contradictory` fails), a transformer
does not (it cannot rewrite a representation on partial information). State the choice when adding an
operation; it is the outcome most easily overlooked. `into_observation` and `into_decisive` encode
the two, but with 4 and 1 call sites they are conveniences rather than established vocabulary.

**Not:** `Result`, an IR [`*Form`](#form), or a computational [`*Value`](#value). `Solution` carries
the semantic verdict with domain payloads (never `Solution<(), ()>` as a substitute for
`BooleanValue`); `Result` carries operational success. Both appear in one signature and mean
different things.
**In code:** `Solution`, `umol_utils::solution`.

### Split

**Split** decomposes a structure into its connected components.

Implemented and unlikely to gain analogues; recorded rather than generative.

**Not:** a partition by any other criterion.
**In code:** `split`.

### Stereogenicity

Stereogenicity classifies one stereo atom or bond in its current molecular context. Stereogenic
means another coset gives a different molecule. Prostereogenic means the record is not
stereogenic but becomes so after one ligand is replaced by a distinct ligand. Nonstereogenic
is the remainder. The own stored coset does not decide this classification; other records are
read as supplied.

**In code:** Stereogenicity; the stereogenicity reading on stereo views.

### Stereogenic site kind

StereogenicSiteKind classifies a kinded stereo record's role in distinguishing stereoisomers
among the molecule's candidate records. Constitutional sites have constitutionally different
ligands; Configurational sites have constitutionally equal ligands but can distinguish an isomer
for some assignment of the other sites. Prostereogenic sites become stereogenic after one
ligand replacement; Nonstereogenic is the remainder. The classification is independent of
stored coset assignments and differs from Stereogenicity in the current assignment.

The literature calls a participating site a stereogenic unit. The repository uses Site for the
focus and Kind for this closed enum. The classifications are computed together and returned in
an owned vector of stereo-record Entity keys; they are not retained query results in GraphSymmetry.
StereoSelection filters by stereogenic_site_kinds.

**In code:** StereogenicSiteKind, stereogenic_site_kinds.

### Structural domain

A **structural domain** is one of three disjoint groups of entity kinds: topology (AB), non-stereo
(DAMN), or stereo (SS). The domains state which entity kinds enter the structural hierarchy
together. They are not cumulative: an atom belongs only to topology, a dative bond only to
non-stereo, and a stereo atom only to stereo.

The structure levels are cumulative prefixes of these domains:

```text
Topology     = topology
Constitution = topology + non-stereo
Structure    = topology + non-stereo + stereo
Full         = structure + molecule-level constraints
Overlays     = non-stereo + stereo
```

**Not:** a structure level. `NonStereo` excludes topology even though `Constitution` includes both;
`Stereo` excludes constitution even though `Structure` includes both.
**In code:** no dedicated type; the description levels are the cumulative prefixes of the domains.

### Structure

**Structure** is the complete structural description level: topology plus every overlay,
AB + DAMN + SS. It includes all inherent fields and typed incidences of every entity kind while
excluding constraints.

**Not:** `Full`, which additionally includes constraints; molecular topology, which excludes
overlays.
**In code:** private `DescriptionLevel::Structure`.

### Tie-break

A **tie-break** is the disposal policy for plural valence candidate survivors: a named
lexicographic key over atom fields — candidates ordered by each (field, direction) pair in
sequence, greatest selected — evaluated only after every model criterion has voted, aromaticity
selection included. `Strict` selects nothing and leaves survivors in the resolve report;
`MostSaturated` prefers max implicit hydrogens, then max lone pairs, then min unpaired
electrons. Policies are named variants only; keys are not openly constructible.

**Not:** a model criterion — it never preempts aromaticity; not a hidden preference — its use is
recorded per atom in the resolve report.
**In code:** `ValenceTieBreak`, `ValenceTieBreak::key`, `compare_by_key`; `SortingDirection` in
`umol_graph::utils`.

### Topology

**Topology** is the AB entity domain and the lowest structural level: atoms and localized bonds,
including the inherent values carried by those entities. It does not include overlay entities.

**Not:** constitution, which adds the non-stereo overlays; the incidence graph, which is an
algorithmic representation constructed from selected structure; constraints.
**In code:** private `DescriptionLevel::Topology`, `IncidenceLevel::Topology`.

### Topicity

Topicity relates two ligand positions of one stereo record under remappings fixing that record.
Homotopic ligands are related by a preserving remapping; Enantiotopic ligands require a mirror
remapping. Diastereotopic ligands have the same constitution but neither remapping exists in the
supplied stereo context. Distinct ligands differ constitutionally. Virtual positions remain fixed.

**In code:** Topicity; the topicity reading on stereo views.

### Tracked operation

A **tracked operation** returns optional entity-id or participant-frame provenance together with
the same primary result as its bare counterpart. The bare name returns only the primary result;
`tracked_<operation>` returns that result together with the operation's compaction, remapping,
correspondence, frame action, or categorical mappings. Discarding the tracked value must preserve
the ordinary output, failure or absence behavior, result ordering, and final mutable state.
For an in-place operation returning unit, the tracked form returns the mapping directly.

Use `try_tracked_<operation>` when `try_` distinguishes a checked counterpart; `try_` remains the
outermost prefix. The return type identifies the returned provenance, so do not repeat it in names
such as `_with_correspondence` or `_with_compaction`. Canonicalization and reframing follow the same
rule: `tracked_canonicalize` returns a remapping; `tracked_reframe` returns a frame action.

Do not add a tracked form when both ids and participant frames are preserved, or when the
transformation is directly recoverable from an append layout. `tracked_` names returned provenance,
not an audit journal or a promise to preserve an internal action history. For categorical operations,
the returned mappings retain their categorical direction; the prefix does not imply covariance.

**Not:** a transaction, which scopes edits and recovery; a result-delivery prefix; a general marker for
any method returning more than one value.
**In code:** `tracked_remove`, `tracked_apply`, `tracked_split`, `tracked_pushout`,
`tracked_transact`, `tracked_canonicalize`, `tracked_reframe`; `try_tracked_remove`.

### Transaction

A **transaction** scopes one or more edit batches against a mutably borrowed molecule, with
an explicit RollbackMethod. Clone edits one working copy; Journal edits the receiver and records
undo. Transaction::run and TrackedTransaction::run lend their respective handles
to callbacks and own restoration guards. Each apply executes immediately in a separate handle
namespace. Commit checks integrity and requests acceptance; the callback must also return Ok.
Application or commit failure aborts the transaction and restores its entry state. Explicit
rollback, cancellation, and callback unwinding between completed edits also restore that state.

Tracking is selected at entry by the handle type. Transaction constructs no aggregate
correspondence and its commit returns unit. TrackedTransaction initializes an identity mapping,
updates it after each successful batch independently of recovery storage, and returns it from commit.
Both run methods return the callback's value. The handles expose no conversion or mutable access
to one another.

Molecule::transact applies prepared batches and commits once through Transaction. Its tracked
counterpart uses TrackedTransaction and returns the whole transaction's entity correspondence.
Both conveniences require an explicit RollbackMethod. Python exposes these prepared-batch
operations with keyword-only rollback_method defaulting to Journal; scoped callback handles
are Rust-only. Recovery storage is private; Undo remains a public data type.

**Not:** a detached journal container; *patch algebra*, which is the entity-level `apply`/`diff` pair.
**In code:** `Transaction`, `TrackedTransaction`, `RollbackMethod`, `TransactionError`; both handles expose run,
apply, probe, commit and rollback; Molecule::transact, Molecule::tracked_transact.

### Transformation

A **transformation** explicitly changes molecular representation or state while preserving
representation integrity. Its input may contain undetermined values. Stereo addition creates
missing selected entities; removal strips selected entities and their source assertions;
enumeration chooses consistent absolute configurations on existing entities. Construction and
ordinary conversion do not perform these operations implicitly.

Transformer::transform consumes its molecule and returns the result; failure drops the input.
Both transform and transform_into derive a complete plan before mutation. Planning reports every
rejection, including representation-integrity failures; application of that plan to its unchanged
input must succeed. Transformer::transform_into applies the plan in place without a transaction
or rollback and leaves the molecule unchanged on rejection.
Transformer::transform_iter borrows its source and lazily produces independent transformed copies.

Transform supplies the corresponding named methods on Molecule, constructing a transformer and
delegating to it. A sequence of calls publishes each result independently; a later rejection
leaves earlier successful transformations applied. Python exposes these named Molecule methods:
base methods preserve the receiver and return an independent result, while _into methods mutate
the receiver and return None. Python's Molecule.enumerate_stereo returns the native iterator
over independent results, preserving order and multiplicity without symmetry deduplication.

**Not:** a resolver policy; not resolution.
**In code:** `umol-graph/src/ops/transform`.

### Try prefix

The **`try_*` prefix** distinguishes a checked operation from an unprefixed asserted or panicking
counterpart, or marks an attempt at a restricted input-domain dispatch for which the caller may use
a fallback. It does not merely announce that a method returns `Option` or `Result`. An operation
whose ordinary contract is fallible keeps its ordinary verb and expresses failure in its return
type, as `apply`, `parse`, `reverse`, and `to_reaction_span` do. Standard trait names
such as `TryFrom` and `TryInto` are unaffected.

Use checked/asserted pairs only when both public routes are useful. An internal producer that knows
a checked operation cannot fail handles that result explicitly rather than requiring a second
public method solely to avoid it.

**Not:** a general marker for fallibility.
**In code:** `map`/`try_map`, `remap`/`try_remap`, `from_entries`/`try_from_entries`.

### Underdetermined

**Underdetermined** is an operation outcome: the available input does not justify a determined answer
or a contradiction.

**Not:** *undetermined*, which is stored state. Do not use the two interchangeably.
**In code:** `Solution::Underdetermined`.

### Undetermined

**Undetermined** is stored lattice state: a form asserts no concrete value at that position. An
absent or undetermined constraint is vacuous and does not assert that an entity is missing.

**Not:** *underdetermined*, which is an operation outcome. Do not use the two interchangeably.
**In code:** `NumForm::Undetermined` and the per-type equivalents.

### Update

An entity form's **update** borrows the form and an update record and returns a new form. Omitted
fields and constraint keys retain their existing values. A per-entity constraint container's
update instead merges a borrowed same-type container into its receiver in place by key. Supplied
entries replace the corresponding entries; an undetermined entry removes its key.

**Not:** normalization or lattice meet.
**In code:** AtomForm::update with AtomUpdate; AtomConstraintsForm::update with AtomConstraintsForm,
and the corresponding operations for the other entity kinds.

### Valence

Three related counts, distinguished by what they measure.

- **Valence** — the sum of the orders of all localized bonds incident on an atom, including bonds
  to explicit hydrogen atoms.
  Excludes implicit hydrogens, dative, aromatic, multicenter and noncovalent contributions, each of
  which is a separate field. Tag `#v`.
- **Total valence** — valence plus implicit hydrogens plus aromatic valence plus multicenter
  valence. What the atom *contributes* in total. Tag `#V`, derived.
- **Covalence** — valence plus implicit hydrogens plus aromatic *covalence*. What the atom *gains*
  by sharing. No tag; it is a computed quantity rather than a constraint.

Total valence and covalence differ only in the aromatic term, and only for an atom contributing a
lone pair: pyrrole-type nitrogen has aromatic valence 2 and aromatic covalence 0.

**Not:** each other. The lowercase and uppercase tags are distinct predicates, and *covalence* is
neither. See *Covalence*.
**In code:** `#v`, `#V`, `AtomView::valence`, `AtomView::total_valence`, `AtomView::covalence`.

### Validation

**Validation** reports tier-2 invariant or tier-3 conformance outcomes without repairing or
selecting an authoritative representation. Validators live in `umol-graph`, use the
`*InvariantsValidator` or `*ConformanceValidator` suffix, and return
`Result<Solution<_, _>, _>` so non-ground semantic questions may be underdetermined.

**Not:** an integrity check, resolution, or transformation. Integrity is ordered before validation
but is enforced by graph-IR construction rather than by a validator.
**In code:** `Validator`, `validate`.

### Value

A **`*Value`** is a computational partial value carrier used by derived readings and constraint
evaluation, sitting between stored IR [`*Form`](#form) types (which carry `Lattice` information
order) and [`Solution`](#solution) verdicts (which carry validator/resolver domain payloads).
`BooleanValue` (`False < Unknown < True`) implements strong Kleene (`K₃`) three-valued logic (`not`,
`and`, `or`, `all`, `any`), keeping truth-value computation separate from `BooleanForm`'s
information lattice and from `Solution<(), ()>`.

**Not:** `*Form` (stored IR lattice representation) or `Solution` (operation verdict with domain
payloads).
**In code:** `BooleanValue`.

### Wildcard entity

A **wildcard entity** has an explicitly undetermined [principal field](#principal-field)
or an explicitly undetermined component of that field. Both `*` (undetermined stereo kind)
and `Th*` (tetrahedral kind with undetermined coset) are wildcard stereo configurations.
In `C#h*`, `#h*` leaves the hydrogen count open. The atom's element is carbon, so
`is_wildcard()` returns false. A stored set, complement, variable or expression in
the principal field also yields false.

**Not:** a synonym for *non-concrete*.
**In code:** `is_wildcard()` on each entity form. `Molecule::has_wildcards()` returns true
when any stored entity satisfies that predicate.

## Maintaining this guide

Add a term when it has a durable meaning that future code or documentation must preserve. Every
entry carries three fields:

- the definition, in one sentence where possible;
- `Not:` — the nearby terms it must not be used to mean, spelled out so a search for the wrong word
  reaches this entry;
- `In code:` — the public type or method names implied by the decision, or `—` if none yet.

Whenever a `Not:` line forbids a specific spelling, add the corresponding row to *Retired and
discouraged*.

Do not turn the guide into an inventory of every exported type. Ordinary Rust or chemistry terms need
entries only when umol narrows, distinguishes, or coordinates their meanings.

Keep the file loadable in one piece — under roughly a thousand lines. If it outgrows that, split by
domain deliberately rather than letting it sprawl past the point where a reader or an agent sees all
of it.

Record findings in *Open issues* as well as in the entry, so they can be reviewed without reading the
whole file. An entry states the issue where a reader will meet it; the index exists so nothing has to
be rediscovered. Remove the row and amend the entry together when an issue is decided.
