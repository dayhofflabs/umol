# 251 — Set semantics for reaction templates

Status: Completed
Date: 2026-11-16
Relates: [219](219-path-constraints-2026-09-01.md),
[241](241-molecular-sets-research-2026-10-26.md),
[250](250-stereo-frame-dependencies-2026-11-16.md),
[270](270-role-matching-reaction-pomsets-2026-12-22.md)

## Purpose

The primary use of the template library is metabolic network expansion.
Reaction templates for enzyme classes are to be expressed as sets of reactions.
The background is [241](241-molecular-sets-research-2026-10-26.md): its
motivating examples, the outside work it surveys, and the set semantics in its
section 5. This document records what the Rhea/EC exploration requires of
molecule and reaction sets and which questions remain for umol.

Molecular attachment points are the first piece of work. The current step is
an experiment that represents an attachment point as an undetermined atom of
the molecule, in an experimental crate with nothing changed below it. A
variant of ElementForm is recorded as the potential longer-term form of that
representation. A port table in Graph is recorded as a further option and is
not being pursued. The builder's ports and fragments served a narrower
construction task and are to be removed for the time being. The native
bond-port experiment in section 6 of 241 provides examples of the broader
requirements.

`umol-graph-set` is the working name for the proposed workspace crate that
interprets molecule and reaction set definitions and supports inference over
them. At the end of the exploration, the name will be reviewed against the
crate's medium-term responsibilities. Crate publication is deferred until
the exploration is complete. The experiment in 241 supplies
examples and bounded results for the formal design and implementation cycle.
The assessment below assumes that sets handle stereo.

The exploration owns source collection, similarity and clustering, and the
proposal and revision of template definitions as chemical evidence accumulates.
It uses umol to check what follows from each proposed definition. The boundary
of the first Rhea/EC pass remains open.

## Attachment points

A template core, a residue, and the substituent bound to a variable are
molecules that continue at one or more places. An attachment point marks such
a place. Three representations are recorded here.

- **Undetermined atoms with a list of their ids** is the current experiment.
- **A variant of ElementForm** is the potential longer-term form of the same
  representation.
- **A port table in Graph** is a further option. It is not being pursued.

### Current experiment: attachment points as undetermined atoms

In the experiment an attachment point is a port: an atom of the molecule with
an undetermined element, bonded to the atom that bears it. An ordered port
list beside the molecule names the ports, and every undetermined atom is a
port. There is no second id space, and the bond to a port is an ordinary bond
with its bond form.

The experiment is the crate `umol-fragment` under experimental/. It has two
layers. The lower one wraps Molecule and ReactionSpan together with a port
list, under the provisional names OpenMolecule and OpenReactionSpan, and
proxies the Molecule and ReactionSpan operations the experiment needs. The
upper one defines molecule and reaction sets on those wrappers. Graph, the
relation sets, Molecule storage, and umol-graph are unchanged. If the reading
holds, the wrapper operations move into graph IR and the sets into
`umol-graph-set`. The details are in
[Experiment implementation](#experiment-implementation).

#### Reading under test

- A core is a description. At a port it states that the bearing atom has one
  more bonded neighbour and says nothing further about it.
- A member is a molecule that refines the core. The substituent of a variable
  in a member is the material on the far side of the variable's boundary bonds.
- A cut replaces a bond by two ports. Each side keeps the other end with
  everything about it forgotten. Connect is the reverse: two ports are
  replaced by the bond between their bearing atoms.
- A molecule used as a pattern is open at every atom, because matching is a
  monomorphism. A molecule compared as a member is complete. A fragment is
  complete except at its ports. The port list is what says so.

#### What the experiment builds

- The two wrappers, with cut, connect, combine, split, and matching by cut,
  which is complete away from ports.
- An ordered comparison of two fragments, locant by locant.
- Sets with variables: a core, a domain for each variable, and the ports each
  variable attaches to.
- Binding: the substituent of each variable for a match of a core in a host.
- Membership of a whole value, and the member determined by given bindings.
- Reaction sets: matching and application in a concrete host, the sets of lhs
  and rhs molecules, and application to another set's core with its ports
  followed into the rhs.

The experiment is limited to fragments with at most two ports, because the
ordered comparison is exact only up to two. Fragments are obtained by cutting
molecules without ports, so no molecule with a port has to be resolved.

#### Checked on release 0.11.0

- A core with two undetermined atoms as ligands of a stereo atom matches
  (S)-butan-2-ol.
- An undetermined pattern atom matches an undetermined atom of a fragment. A
  carbon pattern atom does not.
- A fragment used as a pattern matches ethane and methanol.
- Two fragments with an undetermined atom compare equal canonically, and split
  applies to them.
- The ordered comparison gives the expected result for ○–CH2–○ with its two
  ports exchanged (equal) and for ○–CH2–O–○ with its two ports exchanged (not
  equal).

#### Stereo at the boundary

Among the in-scope reactions of Rhea release 142, 5,858 of 6,994 have a
stereocenter in the lhs molecule, and 32% of the heavy-atom bonds of the lhs
molecules touch a stereocenter. A cut next to a stereocenter is therefore the
usual case. Among the generic lhs molecules, 234 stereocenters have a wildcard
ligand, and one has two. In this representation a port is an ordinary atom
ligand of a stereo frame, so these cases need nothing further.

#### Cases

The cases use small model compounds. A Rhea record names the type of the
reaction and is not reproduced.

- Ester hydrolysis with two variables, the type of RHEA:21164, on methyl and
  ethyl acetate.
- Secondary alcohol dehydrogenation, the type of RHEA:10740, with a stereo
  atom at the carbinol carbon and both substituents variable, on
  (S)-butan-2-ol, propan-2-ol, and cyclohexanol. 1-Methylnicotinamide stands
  in for NAD+.
- Cyanohydrin cleavage, the type of RHEA:56592, whose generic lhs molecule has
  two wildcards on a stereocenter, on the two lactonitriles.
- The L-threonyl residue of RHEA:11424, on N-acetyl-L-threonine
  N-methylamide. Acetyl phosphate stands in for ATP.
- The substituent on N1 of the nicotinamide ring as a domain with two
  members, methyl and β-D-ribofuranosyl. The second is cut next to the stereo
  atom at C1'.

#### Outcome

For each case the experiment records whether membership, the substituent of
each variable, equality of two occurrences, domain checks, the member
determined by given bindings, and application to another set's core can be
stated and computed in this reading. Each failure is recorded as a requirement
on the representation.

The outcomes, by case and item. A dash marks an item that the case does not
have.

| Case | Membership | Substituents | Two occurrences of one name | Domain check | Member from bindings | Application to another set's core |
| --- | --- | --- | --- | --- | --- | --- |
| Ester hydrolysis | computed: both acetates beside water are members; acetamide beside water and methyl acetate alone are not | methyl and ethyl | computed: with one name on both ports methyl acetate is a member and ethyl acetate is not | — | rebuilt | computed on the acetoxy fragment: R2 is two bonded ports, and the rhs molecule keeps the port |
| Secondary alcohol dehydrogenation | computed for the three alternatives on the three hosts | computed; one variable on both ports is bound to pentamethylene in cyclohexanol and to two separate fragments in the other hosts | — | — | rebuilt in propan-2-ol and cyclohexanol; not in (S)-butan-2-ol, where the pattern leaves the configuration open | — |
| Cyanohydrin cleavage | computed: both lactonitriles are members, acetone cyanohydrin is not | methyl and hydrogen, exchanged between the enantiomers | — | computed: with R2 restricted to hydrogen only (S)-lactonitrile is a member | rebuilt for both enantiomers | — |
| L-threonyl residue | computed: the L compound is a member, the L-allo and D analogues are not | acetyl and methylamino | — | — | rebuilt | computed on the residue core: the rhs molecule is the O-phospho residue with its two ports at their locants |
| Domain with two members | computed | methyl, and β-D-ribofuranosyl cut next to the stereo atom at C1' | — | computed: benzyl is outside the domain | rebuilt for nicotinamide riboside | — |

Every item that a case has can be stated and computed, with one exception:
the member is not rebuilt for a host that states more than the core. The
reactions apply in every case where the design expected them to, and the rhs
molecule from application equals the member of the rhs set for the same
bindings.

#### Finding: a port is one end of a bond

Cut makes two ports from one bond, and connect makes one bond from two ports.
In both a port is one end of a bond. Matching was the one operation that used
a port as an atom: the ports of a pattern were undetermined atoms in a
monomorphism, so two ports had to land on two host atoms. A host atom that is
bonded to two bearing atoms of the pattern is then never found.

A core of two bonded carbons with a port on each has no match in cyclopropane
and eight in cyclobutane. Cutting cyclopropane at two of its bonds gives that
core and a one-atom substituent with two ports, and connecting them gives
cyclopropane back. So substitute builds a molecule that matching does not
find. Both observations come from one-off runs.

This is the first case in which the atom reading gives a wrong result. Before,
it showed as added rules: the comparison of bond counts in matching, and the
remark that two ports of a ring substituent stand for the same core atom.

For the experiment, matching has to treat a port as one end of a bond. It
becomes the inverse of substitute: the host is cut, and the pattern is found
with its ports on ports of the cut.

For the longer-term forms the finding bears on two of the three
representations. The variant of ElementForm rests on the same premise, that an
attachment point matches a concrete atom of a host and that connection is the
meet of the two atoms, so it would inherit the defect. The port table in Graph
is the model in which an opening is one end of an edge with its own id. The
two therefore differ in results and not only in form. What the atom reading
still gives is that a port can be a stereo ligand without a further decision.

The longer-term form is to be designed anew from this finding. The experiment
continues with matching by cut as a workable form, built from the operations
it has.

#### Findings from the cases

The five cases of S5 pass, and every expectation stated for them holds. Four
points came out of them. The first three follow from the semantics as they
stand. The fourth is a gap in what a match records.

**A host that states more than the core is not rebuilt.** The bindings of a
match hold the substituents and nothing else. One pattern of the alcohol
dehydrogenation has a stereo atom at the carbinol carbon with its
configuration left open. It matches (S)-butan-2-ol with methyl and ethyl, and
substitute of these bindings gives butan-2-ol with the configuration open,
which is not the host. The reaction applies there and gives the right rhs
molecule. For this reason the third check is stated for a member whose core
side equals the core.

**A stated configuration with two variables names the substituents.** When the
two ports of a stereo atom carry variables whose domains admit the same
substituents, either enantiomer of a host matches, and the frame decides only
which substituent is bound to which variable. Both enantiomers of lactonitrile
are members of the cyanohydrin set with both domains Any, with methyl and
hydrogen exchanged between R1 and R2. The frame excludes a host only where the
domains exclude the exchanged assignment: with R2 restricted to hydrogen,
(S)-lactonitrile is a member and (R)-lactonitrile is not. With a stated frame
the order of the bindings carries the configuration of the host, so substitute
rebuilds it; this holds for both enantiomers. With the configuration left
open, both assignments match each enantiomer, and the bindings no longer say
which one the host was.

**A field that the pattern states must be stated in the host.** The
dehydrogenation changes the charge of the hydroxyl hydrogen from 0 to +1, so
its lhs states the charge 0. A host that leaves that charge unstated is not
matched, because a stated value does not admit an undetermined one. This is
the matching of graph IR and is not particular to ports.

**A match does not name its alternative.** A ReactionMatch holds the span of
the pattern that matched. Two alternatives of the alcohol dehydrogenation have
the same span and differ in their attachments, R1 and R2 on the two ports or
one R on both. Their matches can be told apart only by the variable names in
the bindings. Going from a match of a Union back to its pattern, for instance
to substitute into the right rhs set, needs the alternative, and the cases
enumerate each alternative on its own. A match of a Union therefore has to
identify its alternative. The same holds for a MoleculeMatch, which holds the
core of its pattern.

#### Alternatives of one class in the same host

The alcohol dehydrogenation is a Union of three Patterns. Its hosts show how
the alternatives of one class behave on one host.

- A pattern without a stereo atom matches a host that has one. In
  (S)-butan-2-ol all three alternatives match. Only the alternative with the
  stereo atom applies; the other two would remove a ligand bond of a stereo
  atom that they keep, and application gives no result. For a chiral host it
  is application, not matching, that selects the alternative.
- In propan-2-ol the alternative with R1 and R2 and the alternative with one
  R on both ports both match and apply. Every host of the first is a host of
  the second, because a substituent may have several components.
- Each alternative that matches does so twice, with its two equivalent ports
  exchanged. The same holds for the two hydrogens of water in ester
  hydrolysis and for two oxygens of the phosphate.

The matches of a class in a host are therefore not one per reaction event. In
propan-2-ol the class has four matches, and all four give one and the same rhs
molecule, which a one-off run confirmed. The experiment does not identify
them. A consumer has to compare the rhs molecules, or the enumeration has to
reduce by the symmetry of the core and by the overlap of the alternatives.

#### Requirements on the representation

The failures and limits of the experiment, stated as requirements.

- An opening is one end of a bond. Matching must not place it on an atom of
  the host, so that two openings can end at the same atom. The experiment
  computes this by matching twice around a cut; a representation in which
  matching knows openings does it once.
- A cut and the connect that undoes it have to keep the identity of the bond.
  The experiment applies a reaction in the cut host and connects again. The
  host-to-rhs correspondence then reports every host bond under a port as
  removed, with a new bond in its place, also where the reaction leaves that
  bond alone.
- The ordered comparison of two fragments has to be exact for any number of
  ports. In the experiment it is exact up to two, and no fragment with more
  was compared.
- A match of a Union has to name its alternative.
- Rebuilding a host that states more than the core needs more than the
  bindings: the match would have to keep the core side of the host. The
  semantics as they stand give the most general member, and no case needed
  more.

#### Edge cases left to the longer-term design

- Any atom with an undetermined element is a port, whatever its other fields
  state.
- OpenReactionSpan::tracked_apply_at refuses a correspondence that maps an
  lhs atom that is not a port onto a port of the host. The check stands in
  for what a representation with openings of their own would exclude by
  construction.
- tracked_cut assigns a stereo-bond ligand that is bonded to both site
  endpoints by the first reading of the blocks that holds.
- tracked_cut panics for a bond given twice, and tracked_connect for a locant
  in two pairs.
- A cut is inapplicable at a bond that is the site of a stereo bond, and at a
  bond between two atoms of one aromatic system. A core cannot have a port
  across such a bond.
- The names OpenMolecule, OpenReactionSpan, and SetConfig are provisional.

### Longer-term alternative: an attachment-point variant of ElementForm

The mark moves from the list into the atom. ElementForm gains a variant for an
attachment point. AtomForm stays a product of fields, and its lattice stays
field-wise.

- The value describes itself wherever it goes. A fragment is a Molecule, and
  neither Molecule nor ReactionSpan needs a wrapper. Transport, canonical
  comparison, the DSL, and matching carry the mark.
- The lattice operations follow from one requirement: a core's attachment
  point has to match a concrete atom of a host. Every atom form therefore lies
  below the variant. The meet of an attachment point with an atom is the atom,
  which is connection by gluing. Their join is the attachment point, which is
  the forgetting in a cut.
- The place of the variant relative to Undetermined is provisional: above it.
  An undetermined atom then means one unknown atom, and an attachment point
  means one unknown atom where the molecule continues.
- One rule lies outside the lattice. The variant also says that the molecule
  is open at that atom, and matching that treats a fragment as complete
  elsewhere reads this from the variant.
- The cost is breadth. Every exhaustive match on ElementForm has to state what
  an attachment point means there, including the DSL, the bindings, and the
  chemistry operations. Molecules without attachment points do not change in
  size or run time.

The experiment is the prototype of this form. If its reading holds, moving the
mark from the list into the form is the next step. The reading does not hold
for matching: see
[Finding: a port is one end of a bond](#finding-a-port-is-one-end-of-a-bond).

### Option not pursued: a port table in Graph

This proposal gives Graph a table of ports with their own id space. It is
partial: it stopped at port mappings for relation participants. It is not
being pursued, because its scope is large before a clear benefit appears. It
is kept in case it is taken up later. An earlier graph-IR prototype is on
`experiment/molecule-sets` and is described in
[241, §6](241-molecular-sets-research-2026-10-26.md#6-native-bond-port-implementation-plan--2026-10-27).

#### Ownership and cost

Graph owns a flat, dense PortId space. Each open attachment has its own id,
including two openings on the same node. A port has zero or one directly
attached node. Completed edges retain their EdgeId and two NodeIds. Node
degree and adjacency describe completed edges. Graph IR calls the corresponding
id AttachmentPointId. *Open graph* is published terminology. Joyal and Kock call
the exposed ends *ports* and their set the *interface*.
[Dixon, Duncan and Kissinger, §4](https://arxiv.org/pdf/1007.3794#page=5),
[Joyal and Kock, §3](https://arxiv.org/pdf/0908.2675#page=4),
[HELM attachment points](https://doi.org/10.1021/ci3001925).

Most molecules have no ports. Among those with ports, expect one in the
usual case and occasionally two or three. The table supports larger counts.
In the existing shared Csr allocation, replace edge_count with
`Option<Box<PortTable>>` and take the edge count from the endpoint vector
length. PortTable holds `Vec<Option<NodeId>>` in PortId order. A portless graph has no port allocation or additional
reference count. Looking up ports at a node scans the port rows. A port-only
edit on a shared Graph can pay for copying the adjacency. Graph owns this
work once for Molecule and ReactionSpan. [Scratch layout trial](../scratch/graph-core-port-table/graph.rs)

GraphCompaction carries `Option<Box<Compaction<PortId>>>` and exposes it
through `ports()`. Absence means the source port domain was empty. An
identity compaction on a nonempty port domain retains its count.
GraphCorrespondence and GraphRemapping keep their node and edge components.
Callers carry `Correspondence<PortId>` or `Remapping<PortId>` separately when
pairing or reordering ports. Renumbering a node updates its id in surviving
port rows. A node match alone establishes no port pairing. Existing mutation
witness conventions apply. [Discussion 218](218-mutation-witness-2026-08-31.md#composition-across-carrier-types)

On arm64 the scratch layout kept Graph at 8 bytes and Csr at 88. The
Molecule-owned experiment, which always allocated a shared port table,
increased clone-and-drop time by 9.6% on AC power for both benzene and a
100-atom chain. A separate portless trial added an absent boxed witness to
each graph witness. Construction from prepared components cost an extra
0.38 ns for GraphCorrespondence (80 → 88 bytes) and 0.36 ns for
GraphCompaction (64 → 72 bytes). Collecting matches slowed by 1.1–1.9% on
two fixtures. Tracked removal showed no consistent slowdown across sizes.
[Measurements](../scratch/portless-witness-bench/summary.csv),
[measured patch](../scratch/portless-witness-bench/variant.patch).

#### Proposed Graph interface

| Operation | Contract |
| --- | --- |
| port_count, port_ids, contains_port, port_node, find_ports, port_degree | port_node reads the optional node of a valid port. find_ports and port_degree scan for direct incidence at a given node. |
| add_port, extend_ports | Append optional node attachments, returning the new PortId or `IdRange<PortId>` in input order. Node and edge additions preserve ports. |
| remove, remove_cascading, restore | Keep existing signatures and returns, including the checked and tracked removal forms. Exact removal rejects a node with a surviving attached port. Cascading node removal deletes its attached ports. Ordinary edge deletion creates no ports. restore translates surviving port rows back to original node ids. If the compaction records deleted ports, ordinary restore leaves the graph unchanged. |
| remove_open, tracked_remove_open, try_remove_open, try_tracked_remove_open | Exact, atomic removal with the existing node and edge vectors plus `ports: &[PortId]`, all in source ids. For valid ids a dangling reference causes the checked forms to return None before mutation. The four return types are respectively `()`, GraphCompaction, `Option<()>` and `Option<GraphCompaction>`. |
| restore_open | Takes the GraphCompaction, saved edges, and `&[(PortId, Option<NodeId>)]` of saved port rows, all in original ids. Returns `()`. A compaction identifies the removed slots. Their saved rows recover the attachments. |
| extract_open | Takes a GraphCorrespondence and a separate `Correspondence<PortId>`, both directed from result to host. A valid match determines the result numbering. Each selected port with a direct node requires that node in the extraction. Independently manipulated correspondences must be panic-free. Their result is unspecified. Argument names remain open. |
| cut_edge, cut_edges | cut_edge returns `[PortId; 2]` in edge_endpoints order, including two distinct ports for a self-loop. A batch cuts each distinct original EdgeId once in ascending id order, appending consecutive pairs. Cutting may disconnect the graph. |
| connect, try_connect | Both take `&[[PortId; 2]]`. One pair is a one-element batch. Every port must have a direct node and occur at most once across the batch. Interpret all ids before mutation. The checked form rejects an inapplicable batch atomically. Surviving ports compact in order. Append edges in pair order, returning `IdRange<EdgeId>` or `Option<IdRange<EdgeId>>`. Loops and parallel edges are valid in Graph. Reconnecting a cut pair restores adjacency with a newly appended edge. |
| combine | Proposed disjoint union. The left graph keeps its ids. Right-hand node, edge and port ids are offset by the corresponding left-hand counts. |

The suffix `_open` denotes explicit port input. The node-induced and
edge-induced subgraph methods return node/edge correspondences. Selecting
nodes does not select their ports. Graph equality and hashing include port
rows. Rebuilding adjacency, including edge subdivision, preserves surviving
attachments.

#### Consequences for the workspace

- **Graph IR** owns BondForm and connection compatibility. BondAttachmentPoint
  is the provisional name if the localized case needs a description type.
  A stereo frame names the AttachmentPointId itself. On cut, the port occupies
  the former ligand slot. On connection the supplied atom fills that same slot.
  Relations own their participant references. The graph-core table owns direct
  node attachment. Keeping one authority for each avoids duplicating incidence
  or the structural edit across layers.
- **Molecule and ReactionSpan** must transport attachments through edits,
  extraction, split, combination, remapping and projection. A cut port can
  occur on the lhs and become a completed bond on the rhs, or vice versa.
  Each projection needs its own correct bond form and relation frames.
  The native DSL must preserve this information. The experiment in 241
  handled a narrower localized case and guarded reaction-span conversion.
- **umol-graph** needs the attachment information to compute fragment valence
  and match a pattern at its boundary. **umol-graph-set** needs it to apply
  templates for network expansion. One occurrence of a set variable can
  attach through several individually identified points. These operations
  follow the formal umol design and implementation cycle. Rhea template
  collection and revision can proceed iteratively against those contracts.

#### Unsettled points of the proposal

1. **Relation transport.** How should a participant that references a port
   receive the separate correspondence or remapping while ordinary relations
   retain their existing call paths? One port may occur in many relation rows.
   Whether several relations may each use it as a position awaiting completion
   is also open. [RelationParticipant](../umol-graph-core/src/relation/participant.rs)
2. **Graph rewriting and symmetry.** Define port overlap and its witnesses for
   pushout, pushout complement and pullback. Decide when matching, canonical
   keys and automorphisms describe node/edge structure and when they must also
   distinguish the boundary. [Rewriting](../umol-graph-core/src/rewriting.rs),
   [automorphisms and canonical keys](../umol-graph-core/src/algorithms/automorphism.rs).
3. **Extraction and cut results.** Confirm the proposed node/edge-only scope
   of ordinary extract on a graph with ports. Graph extraction uses result
   numbering from a valid match. Molecule extraction preserves host order.
   The current Graph::extract panics on a missing endpoint match, a host edge
   outside the graph, or sparse result node ids used as endpoints. Correct
   those paths under the panic-free rule above. The batch cut return is
   undecided between `IdRange<PortId>` and `Vec<[PortId; 2]>`. The range
   avoids allocating a vector. The pairs can be passed directly to connect. [Graph extraction](../umol-graph-core/src/graph.rs),
   [molecule extraction](../umol-graph-ir/src/ir/molecule.rs).
4. **Chemical interpretation and boundaries.** Settle how valence counts an
   opening, how molecular and reaction DSLs encode attachment roles, and which
   operations can faithfully carry them through external formats and the
   high-level Python API. Keep port identity available for future relation
   roles, such as an open dative acceptor, without introducing a port type
   for every molecular structure.

### Other placements considered

| Placement | Own id space for openings | Graph-core change | Stereo and other relations | Valence at the opening |
| --- | --- | --- | --- | --- |
| Port table in Graph | yes | table, operations, witnesses | separate decision | graph IR adds a form per port |
| OpenGraph beside Graph | yes | new type | separate decision | graph IR adds a form per port |
| Relation set in Molecule | yes, in graph IR | none | separate decision | the form is the row payload |
| OpenMolecule: a molecule plus a port set | yes, outside Molecule | none | not reachable | not available |
| Attachment point as an atom of the molecule | no | none | ordinary atom ligand or participant | its bond counts as it is |

Where openings have their own id space, a relation participant that names a
port, including a port as a stereo ligand, is a separate decision. Where an
attachment point is an atom, the question does not arise.

## Network expansion

The Pickaxe rule set examined in the earlier exploration is the baseline to
improve on. Its templates were judged too coarse for network generation.
The published ATLAS work provides a methodological precedent for curating
the chemical scope of rules and evaluating the resulting network. The umol
exploration will develop its templates independently from Rhea reactions,
using EC classifications and evidence from M-CSA and the primary literature.
The 2020 ATLAS update reported that 107 reactions predicted in the
earlier network subsequently appeared in KEGG. The 2022 ATLASx study used
489 bidirectional BNICE.ch rules assigned to EC level 3.
[ATLAS update](https://doi.org/10.1021/acssynbio.0c00052),
[ATLASx](https://doi.org/10.1038/s41467-022-29238-z).

The medium-term umol operation is application of a reaction family to a
family of reactants to obtain a family of possible products. The products
of each application belong together. For ester hydrolysis, each resulting
acid and alcohol must come from the same ester. A network can use either
product in a later reaction and still identify the whole reaction that
produced it.

Each exploration selects the templates it will apply from a shared library.
The library records known inclusions between templates, their EC labels,
and supporting evidence from M-CSA and the primary literature. These can
inform a selection. The selected templates together admit the union of
their reaction sets.

An overly broad template can introduce an unsupported reaction whose products
then become substrates for further expansion. An exploration can therefore
select a child while using its broader parent only for classification.
Selecting both a parent and its child admits the same reactions as selecting
the parent alone. The child can still identify the narrower chemistry and
the evidence that supports it for a particular reaction.

## Template requirements

- The source is Rhea, grouped by EC level-3 class. The proposed first pass
  covers EC 1 to EC 6, excluding classes with 99 in the second or third
  position. This gives 217 classes with 7,276 master reactions in Rhea release
  143. The original exploration also calls for EC 7 and consideration of the
  99 classes where the reactions share a sufficiently well-known mechanism.
- Coverage means that each assigned whole reaction belongs to its template.
  Where a source record denotes a family of reactions, coverage means inclusion
  of that family in the template. A source assignment identifies the claim to
  check. Using that same assignment as a premise would make the check circular.
- The hierarchy should account for the known reactions, the distinctions made
  at the relevant EC level, and the functional groups implicated by the
  available chemistry. The aim is to limit overlap between classes where
  their chemistry supports a distinction.
- Substrate and co-reagent roles follow the EC nomenclature. Representations
  are not limited to the ones Rhea gives.
- Sets distinguish macromolecule substrates from small-molecule substrates.
- Templates may write the reacting hydrogens as atoms, and they state stereo
  changes in their deltas. [250](250-stereo-frame-dependencies-2026-11-16.md)
  covers application at sites with implicit-hydrogen ligands.

## Generalization and the template hierarchy

Coverage sets a lower bound on the reactions a template must admit. A
minimal condensed graph of reaction (CGR) can cut through a functional
group. Expanding the CGR by a fixed bond radius retains neighbors at the
same distance regardless of their roles. In ester hydrolysis, for example,
the carbonyl oxygen helps define the reacting ester even when its bond is
unchanged, while the substituent attached to the acyl carbon can vary.
Choosing the definition requires a chemical judgment about which features
to retain and which to admit through a molecular domain.

Mechanism descriptions from M-CSA and the primary literature are supporting
evidence. Of the 217 classes, 164 have at least one M-CSA entry. Several
mechanisms may support one net reaction template. Each description applies to
the enzyme and reactions for which there is evidence. Revision of the
hierarchy is warranted when new evidence changes which net reactions a
template should admit. Where evidence is missing, a mechanistic hypothesis
can justify retaining a functional group. Two definitions may cover every
recorded example and differ on an unobserved reaction. With few strict
negatives, that difference identifies a prediction on which the definitions
can be compared.

Clustering by similarity of reactions or templates can propose families.
The similarity measure and the choice among chemically plausible
generalizations remain open. One EC class can contain several families,
and a family may have a parent shared across EC classes. For this exploration
a template may have several parents. Each parent relation asserts inclusion
of whole reactions, including unobserved members. A child may specialize both
a donor-defined and an acceptor-defined family and impose additional
restrictions of its own. Those inclusions alone say nothing about other
donor–acceptor pairings.

There are two grounds for using an inclusion in inference. It may follow
from the definitions, or a curator may accept it as a premise. The result
must identify any accepted premises it uses. In either case, membership
in the child entails membership in each parent. A parent proposed from
similarity or agreement on the observed reactions remains a hypothesis.

Adding a restriction to a template entails inclusion in the original
template. For example, restricting amide hydrolysis to a peptide environment
at the same cleaved C–N bond gives a subset directly. If the two templates
were drawn independently, establishing inclusion requires comparing their
reaction cores, the changes at that bond, and the aligned restrictions. The
structural reaction comparison in 241 handles a shared native core. The new
design must specify what can be established across different cores and
distinguish an unresolved comparison from a checked counterexample.

## What the semantics of 241 cover

Section 5 of 241 defines MoleculeSet and ReactionSet, their Any, Members,
Named, Union, and Pattern alternatives, ports and attachments, the fact
containers, and the four operations: membership, match enumeration,
restriction, and inclusion. The terms below are used as defined there.

- A class can be a Named ReactionSet. A Union of Patterns with separate
  variable scopes can express alternative net transformations or alternatives
  that name or omit a stereo entity at one center.
- A role from an EC heading is a Named MoleculeSet aligned to a part of the
  core. In EC 1 the 105 classes use 23 level-2 headings, and 75 classes pair
  their level-2 heading with one of eight acceptor headings: NAD(P)+, a
  cytochrome, oxygen, a disulfide, a quinone, an iron-sulfur protein, a flavin,
  or a copper protein. Each such co-reagent set is defined once.
- A macromolecule substrate is a residue core with ports whose domains are
  Named sets. The reacting part is local, so no repetition construct is needed.
  In the Rhea RXN files, 1,220 of the 7,276 reactions have a participant marked
  as a residue of a macromolecule.
- The fact relations express inclusion for nested classes and identity for
  classes known to denote the same reaction set.
- Reproduction of a Rhea reaction is match enumeration on the combined
  reactants, followed by reaction application and comparison of the products.
  This compares endpoints without a source atom mapping. Whole-reaction
  membership also checks the transformation. Different atom correspondences
  can yield the same endpoints.

## Overlap

The four operations do not directly test whether two sets are disjoint or
intersect only in part. A common child with a known member already establishes
overlap between its parents. A reaction that belongs to both classes is a
witness even when neither class includes the other. Measuring overlap on the
Rhea data uses whole-reaction membership for the observed cases. Finding no
shared example leaves disjointness open. Which further overlap operations
the first cut needs remains to be decided.

## Product-side conditions

Restrictions in the reaction Pattern of 241 are aligned to the lhs only. Rhea
master reactions are undirected, and some uses run a class in reverse. A
condition held in the core or in a variable domain carries over when the
reaction is reversed, because bound material is preserved by the reaction. A
restriction that overlaps the changed atoms does not carry over.

Two representations are under consideration.

- Both directions are stored as Reaction values. Each direction keeps
  lhs-aligned restrictions. Reaction::reverse re-anchors ids to the product's
  compacted id space, so port attachments and restriction alignments written
  for one direction do not carry over by id and are stated for each direction.
- The core is a ReactionSpan. It holds both sides in one union id frame, with
  lhs and rhs as projections. Attachments on preserved atoms are stated once. A
  restriction says which side it reads. An undirected Rhea master reaction is
  one object, and each direction is obtained by conversion to a Reaction.

The choice between them is not made.

## Composition

The set semantics of 241 support Union. Reusing donor and acceptor halves
within a set definition would also require composing the transformations.
Supporting a template with a cited mechanism is possible before umol can
compose a sequence of elementary steps and check its net reaction.

### Forms used in enzymattic

The earlier enzymattic project defines three forms over named rules. They nest,
and an enzyme class is one such expression.

- Alternative is a union of rules or expressions.
- Combination applies its rules to disjoint subsets of the reactants and joins
  the products. It is meant for half-reactions.
- Sequence feeds the products of one member to the next.

Its test for alcohol dehydrogenase is an Alternative of two Combinations:
alcohol dehydrogenation with NAD hydrogenation, and carbonyl reduction with
NADH dehydrogenation. The EC class files of that project use flat Alternatives
only. A rule there also carries the name of its reverse rule, a stoichiometric
coefficient, named coenzymes and cosubstrates that are supplied automatically,
and a symbolic form for species without a structure.

### Reaction::compose

Alternative corresponds to Union. Reaction::compose covers the other two forms.
It returns one sequential composite for each admissible overlap of the first
reaction's product with the second reaction's reactant, including the empty
overlap.

A donor half and an acceptor half were composed on release 0.11.0. The acceptor
is a generic iminium that stands in for the nicotinamide ring.

    {:lhs {:atoms ["C" "H#c0#n0" "O#c0#n2" "H#c0#n0"]
           :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"]]}
     :deltas [{:bond {:remove 0}} {:bond {:remove 2}}
              {:bond {:modify [1 "2"]}}
              {:atom {:modify [1 "#c-#n1"]}}
              {:atom {:modify [3 "#c+"]}}]}

    {:lhs {:atoms ["C" "N#c+#n0" "H#c-#n1"] :bonds [[0 1 "2"]]}
     :deltas [{:bond {:modify [0 "1"]}}
              {:atom {:modify [1 "#c0#n1"]}}
              {:bond {:add [0 2 "1#c0#u0#s"]}}
              {:atom {:modify [2 "#c0#n0"]}}]}

The result has four composites.

- The empty overlap has a seven-atom lhs that still contains a free hydride.
  It corresponds to Combination.
- The overlap on the hydride has a six-atom lhs. It moves the hydrogen from the
  donor carbon to the acceptor carbon directly and corresponds to Sequence.
- Two further overlaps identify the donor carbon with the acceptor carbon, with
  and without the hydride.

A set-level composition therefore has to name the species that the parts share.

Classes with mixed chemistry are candidates for the sequential form. In the
Rhea 142 extraction, 250 of the 449 templated EC 1.1.1 reactions have the
alcohol and NAD(P) bond changes alone, and 20 combine them with loss of carbon
dioxide, as in RHEA:10116. These reactions share an oxidation. A parent
covering both groups must admit the complete transformations, including
decarboxylation in the second group.

## Beyond the first cut

Three sources extend the work: the Rhea reactions without an EC label, the
M-CSA mechanisms, and the mechanism extraction from textbooks. Rhea counts are
from release 142 and its extraction in scratch/rhea-template-library, M-CSA
counts from its entry API, and extraction counts from the reaction-mechanisms
repository.

### Rhea reactions without an EC label

10,940 of the 18,611 master reactions carry no EC label.

| Unlabelled reactions | Count |
| --- | ---: |
| Templated in the extraction | 6,418 |
| No saved atom mapping | 2,832 |
| Identical sides: transport or no net change | 1,257 |
| Other extraction outcomes | 355 |
| No structure | 78 |

2,478 of the unlabelled reactions contain wildcards.

Of the 6,418 templated reactions, 5,100 share their set of bond changes with a
labelled reaction, and 3,205 share the exact template. The other 1,318 spread
over 852 sets of bond changes; the largest group has 21 reactions.

- A shared set of bond changes suggests classes to test. Membership establishes
  which classes admit the whole reaction. Several assignments can be valid,
  including inherited membership in more than one parent.
- The 1,318 reactions with other sets of bond changes are candidates for
  families without an EC parallel.
- An endpoint comparison can suggest candidate transformations. Where several
  correspondences explain the same endpoints, the atom identities that matter
  for class membership may require additional evidence.
- Ring-forming classes need a rule to say that its two reacting sites lie in
  one molecule. [219](219-path-constraints-2026-09-01.md) proposes the
  constraint. Among the labelled classes this concerns 5.5.1 (47 reactions),
  the cyclo-ligases 6.1.3 and 6.3.3 (11), and the cyclizations within 4.2.3.

### M-CSA

M-CSA has 1,003 entries. 734 have a detailed mechanism, which gives 887
detailed mechanisms with 4,575 steps. 123 entries have more than one
mechanism. The step file inspected is a Marvin document with one state:
explicit lone pairs, radicals, charges, residue labels, and electron-flow
arrows. That is the input the extraction's electron-flow script lowers to one
umol reaction per step.

- A reader for the Marvin step files, and the arrow lowering as shared
  machinery.
- Enzyme residues as participants, with the same residue cores and ports as
  Rhea's macromolecule participants.
- A mechanism object: ordered steps whose composition, projected onto the
  substrates, is checked against the class template. This is the composition
  with named shared species described above.
- Steps outside two-electron chemistry on organic atoms: 129 mechanisms have a
  radical, homolysis, or electron-transfer step, and 95 have coordination to a
  metal ion.

### Textbook extraction

The extraction holds chemical facts from 30 page ranges and writes book
reaction classes as umol reactions. Its two stated needs from umol are met by
this direction. Reacting hydrogens written as atoms remove the repetition per
hydrogen count; March's hydroboration is 27 rules today. A condition on a whole
group becomes a MoleculeSet domain, which is the workload 241 was written for.

- Correlated scope rows as Unions of whole Patterns.
- Class relations across books as inclusion and identity facts.
- The same mechanism object, with intermediates and with evidence claims
  attached.
- Selectivity claims that compare two sites, such as Markovnikov orientation.
  How those are stated has not been examined.

### Shared needs

All three sources can use the same molecule and reaction set definitions.
Residue cores and path constraints address structural scope where the chemistry
requires them. Executable step sequences additionally need a representation
for intermediates and composition. Mechanisms supplied as electron-flow
arrows also need lowering to reaction steps.

## First cut

The first cut as discussed so far is the scope in the template requirements:
217 classes of EC 1 to EC 6 with 7,276 reactions. Set aside are the 26 classes
with a 99 (348 reactions), the 11 translocase classes (88 reactions), the
unlabelled reactions, mechanisms as step sequences, and the textbook
extraction.

What the first cut can rest on differs by requirement.

- Reaction values with matching and application already give endpoint
  reproduction. A co-reagent or a residue context can be written as atoms of
  the lhs. Coverage requires whole-reaction membership for a concrete source
  reaction and set inclusion for a generic source family.
- Mechanistic evidence can guide the first cut, including choices about
  functional groups, before executable mechanism descriptions are available.
- Roles as named sets shared between classes, inclusion between a class and
  its macromolecule special case, set operations for overlap, reversal with
  conditions on the product side, and composition from halves need the set
  design.
- Classes whose templates form rings over a variable tether need path
  constraints.
- Application at a stereo site with an implicit-hydrogen ligand needs the
  correction in 250, unless the reacting hydrogens are written as atoms.

The boundary of the first cut is not decided.

## Experiment implementation

This section records the semantics, interfaces, and names of the experiment in
`umol-fragment`. Type names are provisional. The implementation plan follows
once these are settled.

### Crate

- The crate is `umol-fragment` at experimental/fragment, outside the workspace
  and with its own lockfile.
- It depends on `umol-graph-ir` and `umol-utils`. Tests also use
  `umol-graph-core`, for the algorithm selectors of the configs they pass and
  for literal correspondences.
- It has four modules, one file each: `open_molecule`, `open_reaction_span`,
  `molecule_set`, and `reaction_set`. The two set modules use the two wrapper
  modules and never the reverse, so that the wrapper operations can move into
  graph IR and the sets into `umol-graph-set` separately.
- It has no Python surface.

### Terms

- A **port** is an undetermined atom of a wrapped molecule that is named in
  the port list. It represents an attachment point.
- The **bearing atom** of a port is the atom the port is bonded to.
- The **locant** of a port is its index in the port list. Pairing and
  attachments name ports by locant.
- A **substituent** is the OpenMolecule bound to a variable.
- An element of a set is a **member**. The two sides of a reaction are its
  **lhs** and **rhs**.

### Hydrogens

Only the hydrogens involved in a match are atoms: those the reaction moves,
and those a port can stand for. Every other hydrogen is left to the hydrogen
count of its atom, which is stated where a test reads it. Hosts, cores, and
substituents are written as the tests of `umol-graph-ir` write molecules: the
heavy-atom skeleton with its bonds.

### OpenMolecule

An OpenMolecule holds a Molecule and an ordered port list of atom ids. It is
complete except at its ports.

Construction establishes that every listed id names an atom of the molecule,
that no id is listed twice, that every listed atom has an undetermined
element, and that every atom with an undetermined element is listed. A
molecule without undetermined atoms has an empty port list. A concrete host is
passed in that form, so matching has one host type.

For the experiment any atom with an undetermined element is a port, whatever
its other fields state. This reading has no bearing on the longer-term design.
The ordered comparison is exact for at most two ports. A value with more ports
is accepted and compared as stated under
[Ordered comparison](#ordered-comparison).

| Operation | Proxies | Adds |
| --- | --- | --- |
| try_new and new from the two parts; molecule, ports; into_parts | none | the checks above; the error carries the offending atom id |
| substructure_matches | Molecule::substructure_matches, with Molecule::tracked_extract and tracked_cut | finds the pattern in the host cut under the ports of the pattern |
| canonical_eq | Molecule::tracked_canonicalize and the proper-orbit query | the ordered comparison |
| tracked_split | Molecule::tracked_split | carries the port list into each component, keeping relative order |
| combine | Molecule::combine | appends the second port list |
| tracked_cut | Molecule edits | replaces bonds by pairs of ports |
| tracked_connect | Molecule edits | replaces pairs of ports by bonds |

Extraction, renumbering, and reversal are not provided. No case needs them.

### OpenReactionSpan

An OpenReactionSpan holds a ReactionSpan and an ordered port list of atom ids
in the union frame. Construction establishes the same four properties as for
OpenMolecule, and that every port is present on both sides. An atom of the
span counts as undetermined when its element is undetermined on a side where
it is present, so both projections satisfy the properties of OpenMolecule. A
reaction neither creates nor consumes a port, and both ends of every changed
bond are atoms of the core. The two notes on OpenMolecule hold here as well:
any atom with an undetermined element is a port, and the ordered comparison of
a projection is exact for at most two ports.

| Operation | Proxies | Adds |
| --- | --- | --- |
| try_new and new from the two parts; span, ports | none | the id checks |
| lhs, rhs | ReactionSpan::lhs, ReactionSpan::rhs | returns an OpenMolecule with the port list projected to that side |
| tracked_apply_at | Reaction::tracked_apply_at | the ports of the rhs molecule are the host's ports, followed through the host-to-rhs correspondence |

tracked_apply_at is called with the cut host of a match from
substructure_matches of the lhs, and with the correspondence of that match
into the cut host. The loop over matches belongs to ReactionSet. A
correspondence that maps an lhs atom that is not a port onto a port of the
host is not a match and gives ApplyError::CorrespondenceMismatch. The proxied
application removes an atom without comparing it with the host atom, so
without this check it could remove a port. The span is converted to a
Reaction on each call; the Reaction is not stored.

### Wrapper interfaces

The signatures follow the proxied operations and the conventions of Reaction:
new asserts and try_new checks, a tracked operation returns its witness, and a
single ordinary absence is an Option. Ids and locants outside their range
are caller errors and panic, as for direct editor calls.

    impl OpenMolecule {
        pub fn new(molecule: Molecule, ports: Vec<AtomId>) -> Self;
        pub fn try_new(
            molecule: Molecule,
            ports: Vec<AtomId>,
        ) -> Result<Self, OpenMoleculeIntegrityError>;
        pub fn molecule(&self) -> &Molecule;
        pub fn ports(&self) -> &[AtomId];
        pub fn into_parts(self) -> (Molecule, Vec<AtomId>);

        pub fn substructure_matches(
            &self,
            host: &OpenMolecule,
            config: SubstructureMatchConfig,
        ) -> Result<
            Vec<(OpenMolecule, MoleculeCorrespondence, MoleculeCorrespondence)>,
            SubstructureMatchError,
        >;
        pub fn canonical_eq(
            &self,
            other: &OpenMolecule,
            context: &CanonicalizeContext,
            symmetry: &GraphSymmetryConfig,
        ) -> bool;
        pub fn tracked_split(&self) -> Vec<(OpenMolecule, MoleculeCorrespondence)>;
        pub fn combine(self, other: &OpenMolecule) -> OpenMolecule;
        pub fn tracked_cut(
            &self,
            bonds: &[BondId],
        ) -> Option<(OpenMolecule, MoleculeCorrespondence)>;
        pub fn tracked_connect(
            &self,
            pairs: &[[PortLocant; 2]],
        ) -> Option<(OpenMolecule, MoleculeCorrespondence)>;
    }

    impl OpenReactionSpan {
        pub fn new(span: ReactionSpan, ports: Vec<AtomId>) -> Self;
        pub fn try_new(
            span: ReactionSpan,
            ports: Vec<AtomId>,
        ) -> Result<Self, OpenReactionSpanIntegrityError>;
        pub fn span(&self) -> &ReactionSpan;
        pub fn ports(&self) -> &[AtomId];
        pub fn lhs(&self) -> OpenMolecule;
        pub fn rhs(&self) -> OpenMolecule;
        pub fn tracked_apply_at(
            &self,
            host: &OpenMolecule,
            correspondence: &MoleculeCorrespondence,
        ) -> Result<Option<(OpenMolecule, MoleculeCorrespondence)>, ApplyError>;
    }

PortLocant is a u32 newtype for the locant of a port. Both integrity
errors carry the offending atom id. The absence returned by tracked_cut and
tracked_connect is the inapplicable case described below.

### Ordered comparison

OpenMolecule::canonical_eq compares two values locant by locant.

1. Canonicalize both molecules with tracking and map each port list into the
   canonical numbering.
2. If the canonical molecules differ, the values differ.
3. Otherwise the values are equal when, at every locant, the two ports lie
   in the same proper symmetry orbit of the canonical molecule.

The comparison is exact for values with one or two ports. With three or more
it can report equality where no single symmetry performs the whole reordering.
Port numbers stay in the port list. They are never written into an atom.

The comparison is total, as Molecule::canonical_eq is. Two values whose
molecules both fail to canonicalize are equal when the molecules are equal
under framed_eq and the port lists are equal. A value whose molecule
canonicalizes is unequal to one whose molecule does not.

### Cut

- The input is a set of bonds of the wrapped molecule.
- The result is one OpenMolecule, not yet split. Each cut bond a–b becomes
  a–x and y–b, where x and y are new undetermined atoms and both new bonds
  carry the form of the cut bond.
- Existing ports keep their locants. The new ports are appended in pairs in
  the order of the given bonds, with the port on the first endpoint's side
  first.
- A stereo atom at a that listed b lists x in the same slot, and likewise at
  b. A stereo bond with a ligand across the cut is rewritten the same way.
  The rewrite is one ReplaceStereoAtomLigands or ReplaceStereoBondLigands edit
  per affected entity, in the batch that adds the port atoms.
- In a stereo bond the ligand is rewritten when it lies in the block of the
  site endpoint that the cut bond is on. The two blocks are assigned to the
  endpoints as reaction application reads them: in the order of the site
  endpoints when that reading holds, and exchanged otherwise.
- A cut bond may end at an existing port, which leaves that port bonded to a
  new port. Matching relies on this for a host with ports.
- The new ports are the last atoms of the result, two consecutive atoms for
  each cut bond, in the order of the bonds given.
- Two behaviors are edge cases whose disposition is left to the longer-term
  design. The rustdoc of tracked_cut notes them. A stereo-bond ligand that is
  bonded to both site endpoints is assigned by the first reading of the blocks
  that holds. A bond given twice panics.
- tracked_cut returns the old-to-new correspondence, because bond ids shift.
- The cut is inapplicable when the cut bond is the site of a stereo bond, or
  when it joins two members of one aromatic system. Both follow what reaction
  application does for a removed bond.

Splitting into components is a separate step through tracked_split.

### Connect

Connect works inside one OpenMolecule and is the inverse of cut. Two open
molecules are joined by combine first. A ring substituent has two ports that
both stand for the same core atom, so it is connected like any other
pair.

- The input is a list of pairs of port locants, with each port in at most
  one pair.
- For a pair x on a and y on b, the two ports and their bonds are removed and
  a bond a–b is added that carries the meet of the two bond forms.
- A stereo frame at a that listed x lists b in the same slot, and likewise at
  b, through the same two edits.
- The remaining ports keep their relative order.
- tracked_connect returns the old-to-new correspondence, because atom and
  bond ids shift.
- The domain of connect is what a cut can produce. A cut makes no difference
  between a port and any other atom at the ends of the cut bond, so connect
  makes none at a bearing atom. For O–x and y–p, where p is a port, the pair
  (x, y) gives O–p, and p stays a port at its place in the port list.
- Connect is inapplicable where no such molecule exists: when a paired port
  does not have exactly one bond, when the two bearing atoms are the same
  atom or are already bonded, when a bearing atom is itself a paired port of
  the same call and so is removed by it, or when the two bond forms have no
  meet. It is also inapplicable when two pairs join the same two bearing
  atoms, and when a paired port takes part in a relation other than as an
  atom ligand of a stereo frame.
- The roundtrip of cut and connect is the contract for this domain. A
  condition of connect that excludes a result of a cut is a defect, and the
  roundtrip test has a row for each kind of cut bond, including one that ends
  at a port.
- A locant in two pairs panics. The rustdoc of tracked_connect notes this for
  disposition in the longer-term design.

### Matching

A match is defined through the cut, so that matching is the inverse of
substitute. A pattern occurs in a host when the host, cut at some of its
bonds, contains the pattern with every port of the pattern on a port that the
cut created. A port of the pattern is never placed on an atom of the host, so
two ports may end at the same host atom.

OpenMolecule::substructure_matches computes the matches from existing
operations.

1. The pattern without its ports is matched in the host by
   Molecule::substructure_matches. A candidate is kept when every atom of it
   has as many bonds in the full pattern as its image has in the host.
2. For a candidate, the host is cut by tracked_cut at every bond of the image
   of a bearing atom that the candidate does not use. A candidate whose cut
   is inapplicable gives no match.
3. The full pattern is matched in the cut host by
   Molecule::substructure_matches, with its ports as undetermined atoms. A
   result is kept when it agrees with the candidate on every atom that is not
   a port.

A match is returned as three values: the cut host, the correspondence from the
host to the cut host, and the correspondence from the pattern to the cut host.
The first two are what tracked_cut returns. All three come from tracked
operations.

- Every bond at the image of a non-port atom of the pattern is the image of a
  bond of the pattern: of a bond between two non-port atoms, or of the bond
  of a port. The host cannot carry anything further there.
- A port of the pattern that has no bond to an atom that is not a port has no
  bearing atom whose bond could be cut. A pattern with such a port has no
  match.
- The bond of a port may land on a host bond that ends at a port of the host.
  The cut then leaves that host port bonded to the far-side port.
- Two ports of the pattern may land on the two ports of one cut bond. The
  match is returned; binding rejects it, because nothing lies between the two
  ports.
- A stereo frame of the pattern that lists a port is compared in step 3 by
  the matcher, with the frame that the cut rewrote in the host.
- A non-port pattern atom is determined, so its form already refuses an
  undetermined host atom.
- Other components of the host, and the material beyond a port, need not be
  matched.

The error is that of Molecule::substructure_matches. The pattern is matched
once without its ports and once for each candidate. Only localized bonds are
counted. Extra dative, multicenter, or noncovalent incidence at a matched atom
is not checked. A hydrogen that is not an atom is not a bond; it is compared
through the hydrogen counts of the two atoms where the pattern states one.

### MoleculeSet

The names follow 241 where the role is the same. The experiment has no fact
containers and no solver type; the operations are methods of the set types.

A MoleculeSet is an enum with four variants:

- Any;
- Members, a list of OpenMolecule values;
- Union, a list of MoleculeSet values, each with its own variables;
- Pattern, a MoleculePattern.

A MoleculePattern has a core (an OpenMolecule), `domains` (variable name to
MoleculeSet), and `attachments` (a list of a variable name with the locants
of the core ports it attaches to, in order). Its fields are private and its
constructors check the attachments, so the enum itself needs no guard.

A core port belongs to at most one attachment. Ports in no attachment stay
open. A name used in several attachments stands for separate copies of one
substituent, and its domain is stated once.

**Binding**, for one match of the core in a host:

1. The match holds the host cut at the bond under every port of the core,
   whether the port belongs to an attachment or not. The port that a core
   port lies on is its near-side port, and the other port of the same cut
   bond is its far-side port.
2. Split the cut host. The components that hold images of non-port core atoms
   are the core side.
3. The substituent of an attachment is the part of the cut host on the
   components that hold the far-side ports of its ports. Those ports head its
   port list, in the attachment's port order. A substituent may have several
   components: binding imposes no connectedness on it, as nothing else does.
   A requirement that a substituent is connected would be a separate
   molecule-level constraint.
4. Reject the match if such a component also holds a core atom, a far-side
   port of another attachment, or the far-side port of a core port in no
   attachment. The host then is not the core with a separate substituent at
   each attachment. This includes a relation that spans a boundary, other
   than a stereo frame rewritten by the cut: Molecule::tracked_split never
   separates the participants of a relation, so both sides stay in one
   component. It also includes two core ports on the two ports of one cut
   bond, where the far-side port of each is on the core side.
5. Attachments with the same name must have equal substituents under the
   ordered comparison.
6. Each substituent must lie in its domain. For Members that means equal to one
   member under the ordered comparison.

| Operation | Result |
| --- | --- |
| enumerate_matches, with a host | one MoleculeMatch per successful binding. For a Union it is the matches of all alternatives. A member of Members matches as a core without variables |
| is_member, with a candidate OpenMolecule | whether some match binds successfully with every candidate atom the image of a core atom, part of a substituent, or a port of the candidate that bears the far-side port of a core port in no attachment. For a Union, whether some alternative has the candidate as a member |
| substitute, with MoleculeBindings | the member those bindings determine: the core combined with one copy of the substituent per attachment and connected by locant. It has no result for Any, Members, and Union, when a name is not bound, when a substituent lies outside its domain or has fewer ports than its attachment has locants, or when a connect is inapplicable |

The result of substitute is an OpenMolecule because it can still have ports:
core ports in no attachment, and ports that a substituent carries itself.

The operation is named substitute because it is the inverse of matching.
Matching finds the bindings under which a pattern gives the host, and
substitute applies bindings to the pattern. Member stays the word for an
element of a set.

### ReactionSet

A ReactionSet is an enum with two variants:

- Pattern, a ReactionPattern, which has a core (an OpenReactionSpan),
  `domains`, and `attachments`, as a MoleculePattern has;
- Union, a list of ReactionSet values, for the alternatives of one class.

| Operation | Result |
| --- | --- |
| lhs, rhs | the MoleculeSet of the lhs molecules, or of the rhs molecules, of the member reactions. For a Pattern it is that side of the core with the same `domains` and `attachments`, so one set of bindings picks the lhs member and the rhs member of the same reaction. For a Union it is the Union of the alternatives' sets in the same order, so alternative i keeps its lhs and rhs at index i |
| enumerate_matches, with a host | one ReactionMatch per successful binding of the lhs set in the host |
| tracked_apply_at, with a ReactionMatch | the core's reaction applied in the cut host of the match through OpenReactionSpan::tracked_apply_at, after which the two ports of every cut bond are connected again: the rhs molecule and the host-to-rhs correspondence. Composing a substituent's correspondence with it says where the substituent sits in the rhs molecule |

The host may be concrete, or it may be the core of another Pattern. In the
second case the other set's ports are followed into the rhs molecule and keep
their locants, so that set's `domains` and `attachments` apply to the rhs
molecule unchanged. The caller forms the resulting Pattern; the experiment has
no set-level operation for it. A rule that would have to reach into one of
that set's variables finds no match there. A host with ports stands for every
member of its set, so an empty result on such a host is unresolved, not a
negative. The caller reads that from the ports of the host.

### Set interfaces

The records hold what a match establishes and nothing else. They are owned
values without a reference to the set: a record holds a clone of the core
that matched, which shares the storage of the original. The substituent of
an attachment sits in the host through a correspondence from the substituent
into the host: an atom or bond of the substituent that the host has is paired
with it, and the ports and bonds that the cut created are unpaired, as 241
states for new ports. Two ports of a ring substituent stand for the same core
atom, so a port cannot be paired with that atom. A SubgraphMatch names the
variable of its attachment beside that correspondence. The port mapping of
241's SubgraphMatch is not needed, because the ports of a substituent follow
the locants of its attachment.

    pub struct MoleculeBindings(BTreeMap<String, OpenMolecule>);

    impl MoleculeBindings {
        pub fn new(substituents: BTreeMap<String, OpenMolecule>) -> Self;
        pub fn substituent(&self, name: &str) -> Option<&OpenMolecule>;
    }

    pub struct SubgraphMatch {
        variable: String,
        correspondence: MoleculeCorrespondence,
    }

    pub struct MoleculeMatch {
        core: OpenMolecule,
        cut: OpenMolecule,
        host_to_cut: MoleculeCorrespondence,
        correspondence: MoleculeCorrespondence,
        bindings: MoleculeBindings,
        matches: Vec<SubgraphMatch>,
    }

    pub struct ReactionMatch {
        core: OpenReactionSpan,
        cut: OpenMolecule,
        host_to_cut: MoleculeCorrespondence,
        correspondence: MoleculeCorrespondence,
        bindings: MoleculeBindings,
        matches: Vec<SubgraphMatch>,
    }

In a MoleculeMatch `core` is the core of the Pattern that matched, or the
member of Members that matched. In a ReactionMatch it is the span of the
Pattern that matched. `cut` is the host cut under the ports of the core, and
`host_to_cut` is the correspondence of that cut. `correspondence` maps the
core into the cut host, for a ReactionMatch the lhs of the core; a port of the
core lies on a port of the cut and has no counterpart in the host. `matches`
has one SubgraphMatch per attachment, in attachment order. The fields are read
through accessors of the same names. They are private, except that the fields
of a MoleculeMatch are visible inside the crate, so that enumerate_matches of
a ReactionSet can move them into a ReactionMatch. MoleculeBindings is an open
carrier: substitute checks it against the Pattern it is used with.

    pub struct SetConfig {
        pub matching: SubstructureMatchConfig,
        pub canonicalization: CanonicalizeContext,
        pub symmetry: GraphSymmetryConfig,
    }

    pub enum MoleculeSet {
        Any,
        Members(Vec<OpenMolecule>),
        Union(Vec<MoleculeSet>),
        Pattern(MoleculePattern),
    }

    impl MoleculePattern {
        pub fn new(
            core: OpenMolecule,
            domains: BTreeMap<String, MoleculeSet>,
            attachments: Vec<(String, Vec<PortLocant>)>,
        ) -> Self;
        pub fn try_new(
            core: OpenMolecule,
            domains: BTreeMap<String, MoleculeSet>,
            attachments: Vec<(String, Vec<PortLocant>)>,
        ) -> Result<Self, SetDefinitionError>;
        pub fn core(&self) -> &OpenMolecule;
        pub fn domains(&self) -> &BTreeMap<String, MoleculeSet>;
        pub fn attachments(&self) -> &[(String, Vec<PortLocant>)];
    }

    impl MoleculeSet {
        pub fn enumerate_matches(
            &self,
            host: &OpenMolecule,
            config: &SetConfig,
        ) -> Result<Vec<MoleculeMatch>, SubstructureMatchError>;
        pub fn is_member(
            &self,
            value: &OpenMolecule,
            config: &SetConfig,
        ) -> Result<bool, SubstructureMatchError>;
        pub fn substitute(
            &self,
            bindings: &MoleculeBindings,
            config: &SetConfig,
        ) -> Result<Option<OpenMolecule>, SubstructureMatchError>;
    }

    pub enum ReactionSet {
        Union(Vec<ReactionSet>),
        Pattern(ReactionPattern),
    }

    impl ReactionPattern {
        pub fn new(
            core: OpenReactionSpan,
            domains: BTreeMap<String, MoleculeSet>,
            attachments: Vec<(String, Vec<PortLocant>)>,
        ) -> Self;
        pub fn try_new(
            core: OpenReactionSpan,
            domains: BTreeMap<String, MoleculeSet>,
            attachments: Vec<(String, Vec<PortLocant>)>,
        ) -> Result<Self, SetDefinitionError>;
        pub fn core(&self) -> &OpenReactionSpan;
        pub fn domains(&self) -> &BTreeMap<String, MoleculeSet>;
        pub fn attachments(&self) -> &[(String, Vec<PortLocant>)];
    }

    impl ReactionSet {
        pub fn lhs(&self) -> MoleculeSet;
        pub fn rhs(&self) -> MoleculeSet;
        pub fn enumerate_matches(
            &self,
            host: &OpenMolecule,
            config: &SetConfig,
        ) -> Result<Vec<ReactionMatch>, SubstructureMatchError>;
        pub fn tracked_apply_at(
            &self,
            reaction_match: &ReactionMatch,
        ) -> Result<Option<(OpenMolecule, MoleculeCorrespondence)>, ApplyError>;
    }

- `try_new` of MoleculePattern and of ReactionPattern rejects an attachment
  whose name has no domain, an attachment without a locant, a locant outside
  the core's port list, and a port named twice. `new` asserts the same.
  SetDefinitionError carries the offending name or locant. An attachment
  without a locant is rejected because binding finds a substituent by the
  ports that the cut creates for its attachment.
- SetConfig bundles the three operation configs that the proxied operations
  take. Its name is provisional.
- enumerate_matches returns the matches found and reports no outcome beyond
  the list. Any has no core and gives no match.
- is_member is always decided in the experiment, because there are no named
  sets without a definition.
- substitute takes the config because it checks each substituent against
  its domain, and it returns the error of that check.

### Checks

Each case of the experiment runs the first, third, and fourth. The second runs
in the unit tests of binding, on hosts that are the core with its substituents
and nothing else; in a case it follows from the first and the third.

- Cutting and then connecting the same pairs recovers the value under the
  ordered comparison.
- After the cuts of a binding, the core side equals the core under the ordered
  comparison.
- For a member with its bindings, substitute of the same bindings gives that
  member, when the core side of the member equals the core. A member that
  refines the core, for instance by a stereo atom that the core does not
  state, is not rebuilt.
- For a concrete host and a match, the rhs molecule from application equals
  the member of the rhs set for the same bindings.

## Staged implementation plan

The plan implements the design of
[Experiment implementation](#experiment-implementation) in the crate
`umol-fragment` at experimental/fragment. Nothing in the workspace changes.
Every subitem is additive except the corrections S2b, S3d, and S3e, and the
crate is green after each one.

Work proceeds one subitem at a time. After each subitem the tests of the crate
run and work stops for review. Each subitem reports its changed files and a
suggested commit message; no git command is run. A point that a subitem does
not state is settled before its code is written and is recorded in the
subitem.

The source directory is flat. `src/lib.rs` declares `open_molecule`,
`open_reaction_span`, `molecule_set`, and `reaction_set`, and each module uses
only the modules before it. Unit tests are an inline `tests` module at the end
of each file, as in the flat modules of the workspace. They follow the
test-writing skill and sit in source order. The cases of S5 use the public
interface only and are in `tests/cases.rs`.

Fixtures are real compounds, or fragments that a cut of one gives, written in
the DSL in the test module that uses them, as the tests of `umol-graph-ir`
write molecules: the heavy-atom skeleton with its bonds. A hydrogen is an atom
where a reaction moves it or a port stands for it. A hydrogen count, a charge,
or a stereo entity is stated where a test reads it. A test of one operation
takes its input as a literal and not from another operation of the wrappers.

Every operation of the crate determines the ids of its result. A test that
states the result of one operation therefore asserts structural equality with
a literal molecule, port list, and correspondence. A test asserts the ordered
comparison only where the statement under test is equality up to renumbering:
the four checks of the design and the tests of `canonical_eq` itself.

### S0 — Crate and wrapper types

#### S0a — Crate **Done**

**Module:** `Cargo.toml`, `.gitignore`, `Cargo.lock`, `src/lib.rs`, and the
four module files.

Add the package `umol-fragment`, version 0.0.0 and unpublished, with an empty
`[workspace]` table, which makes it its own workspace root. Dependencies by
path: `umol-graph-ir` and `umol-utils`. Dev-dependencies: `rstest` and
`pretty_assertions`. The clippy lints `absolute_paths` and
`mod_module_files` are set as in the workspace crates. `src/lib.rs` declares
the four public modules, each empty. Additive (green). [dep: none]

**Tests:** none. The crate builds.

The root `.gitignore` ignores `target/` everywhere and every `Cargo.lock`
below the root. The crate's `.gitignore` holds `!Cargo.lock`, so its lockfile
is under version control and the gate can use `--locked`. The lockfile started
as a copy of the workspace lockfile, so shared dependencies have the same
versions. Builds use the shared Cargo target directory. `thiserror` joined the
dependencies in S0c and `umol-graph-core` the dev-dependencies in S1b.

#### S0b — `PortLocant` **Done**

**Module:** `open_molecule.rs`.

Add `pub struct PortLocant(pub u32)` with `pub fn index(self) -> usize`. It
derives Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, and Ord, as
AtomPosition does. Additive (green). [dep: S0a]

**Tests:** none. `index` is a one-line conversion, and S2c and S3 use the
type.

#### S0c — `OpenMolecule` **Done**

**Module:** `open_molecule.rs`, `Cargo.toml`.

Add OpenMolecule with the private fields `molecule: Molecule` and
`ports: Vec<AtomId>`, deriving Clone, Debug, PartialEq, and Eq.

    pub fn new(molecule: Molecule, ports: Vec<AtomId>) -> Self;
    pub fn try_new(
        molecule: Molecule,
        ports: Vec<AtomId>,
    ) -> Result<Self, OpenMoleculeIntegrityError>;
    pub fn molecule(&self) -> &Molecule;
    pub fn ports(&self) -> &[AtomId];
    pub fn into_parts(self) -> (Molecule, Vec<AtomId>);

An atom is undetermined when its stored element is ElementForm::Undetermined.
The form is read as stored, without normalization, and no other field of the
atom is read. `try_new` checks the port list in list order and then the atoms
in id order, and returns the first violation. `new` panics on the same
violations. Both store the molecule and the order of the list as supplied.

OpenMoleculeIntegrityError derives Clone, Debug, PartialEq, Eq, and Error. It
has one variant per violated property, each with the field `atom: AtomId`:

| Variant | Violation |
| --- | --- |
| InvalidReference | a listed id outside the molecule |
| DuplicatePort | an id listed twice |
| InvalidPort | a listed atom with a determined element |
| MissingPort | an atom with an undetermined element that the list omits |

Additive (green). [dep: S0b]

**Tests:** `test_open_molecule_try_new`, `test_open_molecule_try_new_error`,
and `test_open_molecule_into_parts`. The expected value of the first is a
struct literal. Each error row violates one property.

`test_open_molecule_try_new` has three rows: methanol without ports, the
methyl fragment with one port, and the ester group ○–C(=O)–O–○ with its two
ports listed against id order. `test_open_molecule_try_new_error` has four
rows on the methyl fragment and the ester group, one per variant.
`test_open_molecule_into_parts` has one row. `new` and the two accessors are
one-line delegations and have no test of their own. `thiserror` 2.0 was added
to the dependencies. The eight cases pass.

#### S0d — `OpenReactionSpan` **Done**

**Module:** `open_reaction_span.rs`.

Add OpenReactionSpan with the private fields `span: ReactionSpan` and
`ports: Vec<AtomId>`, the atom ids of the union frame. It derives Clone,
Debug, PartialEq, and Eq.

    pub fn new(span: ReactionSpan, ports: Vec<AtomId>) -> Self;
    pub fn try_new(
        span: ReactionSpan,
        ports: Vec<AtomId>,
    ) -> Result<Self, OpenReactionSpanIntegrityError>;
    pub fn span(&self) -> &ReactionSpan;
    pub fn ports(&self) -> &[AtomId];
    pub fn lhs(&self) -> OpenMolecule;
    pub fn rhs(&self) -> OpenMolecule;

An atom of the span counts as undetermined when its stored element is
undetermined on a side where it is present. A port is present on both sides
and undetermined on both. OpenReactionSpanIntegrityError has the four variants
of S0c and `OneSidedPort`, for a listed atom that the reaction adds or
removes. `InvalidPort` covers a listed atom that is determined on either
side, and `MissingPort` an unlisted atom that is undetermined on either side.
A listed atom is checked for its reference, then for duplication, then for
presence on both sides, then for its element.

`lhs` and `rhs` project the span with ReactionSpan::lhs and ReactionSpan::rhs.
A projection keeps the atoms present on its side in union order, so each port
is renumbered to the number of such atoms before it. Locants are unchanged.
Both construct their result through OpenMolecule::new. Additive (green).
[dep: S0c]

**Tests:** `test_open_reaction_span_try_new`,
`test_open_reaction_span_try_new_error`, `test_open_reaction_span_lhs`, and
`test_open_reaction_span_rhs`. The projection tests include a span in which an
atom absent on that side precedes a port, so that the projected id differs
from the union id.

The spans are ester hydrolysis to the acid and the alcohol, with ports for the
two substituents; the dissociation of water, without ports; an ester that
loses or gains its alkyl port; an ester whose alkyl port becomes a carbon;
the protonation of a carboxylate, which adds a hydrogen before the port; and
the deprotonation of a carboxylic acid, which removes one. The error test has
eight rows: the five variants, a removed and an added port for `OneSidedPort`,
a port determined on the rhs only, and an atom undetermined on the lhs only
and not listed. The fourteen cases pass.

Stage gate of S0: the tests pass, and the format check and clippy are clean.

### S1 — Wrapper operations that proxy

#### S1a — `tracked_split` and `combine` **Done**

**Module:** `open_molecule.rs`.

    pub fn tracked_split(&self) -> Vec<(OpenMolecule, MoleculeCorrespondence)>;
    pub fn combine(self, other: &OpenMolecule) -> OpenMolecule;

`tracked_split` returns the components and correspondences of
Molecule::tracked_split, in its order. Each component holds the ports it
contains, in their relative order; a component without ports has an empty
list. `combine` appends `other` as Molecule::combine does. The ports of `self`
keep their locants, and the ports of `other` follow with their atom ids offset
by the atom count of `self`. Both build their result directly: every
undetermined atom of a result comes from a listed port, so the port check is
not repeated. Additive (green). [dep: S0c]

**Tests:** `test_open_molecule_tracked_split` and
`test_open_molecule_combine`.

The split test has three rows: the methyl and hydroxyl fragments with one port
each; the methyl fragment beside water, which has no port; and the ester group
with its two ports listed against id order beside the methyl fragment, with a
port of the other component between them in the list. Components, port
lists, and correspondences are asserted against literals. The combine test
has three rows, asserted against literals:
methyl with hydroxyl, hydroxyl with the ester group, and water without ports
with methyl. The six cases pass.

#### S1b — `substructure_matches` **Done**

**Module:** `open_molecule.rs`, `Cargo.toml`.

    pub fn substructure_matches(
        &self,
        host: &OpenMolecule,
        config: SubstructureMatchConfig,
    ) -> Result<Vec<MoleculeCorrespondence>, SubstructureMatchError>;

Call Molecule::substructure_matches on the two wrapped molecules and keep a
match when every pattern atom that is not a port has as many bonds as its
image. Only localized bonds are counted. The ports of the host do not enter
the filter. The error is that of the proxied method. Additive (green).
[dep: S0c]

**Tests:** `test_open_molecule_substructure_matches`, with a row for each line
of the matching rule. Each kept match is asserted as the list of host atoms
that the pattern atoms map to, and the matches are sorted, because the proxied
operation does not fix their order.

| Pattern | Host | Kept |
| --- | --- | --- |
| ether oxygen ○–O–○ | diethyl ether | 2 |
| ether oxygen | trimethyloxonium | 0 |
| ether oxygen | methoxy fragment with a port | 2 |
| two hydrogen atoms | dihydrogen | 0 |
| ether oxygen | dimethyl ether beside methane | 2 |
| hydrogen chloride | chloro fragment with a port | 0 |

The plain matcher returns six matches for the second row and two for the
fourth, so the filter rejects them. It returns none for the last row, where
the hydrogen of the pattern would have to map to the host port. The test
config names algorithm selectors of
`umol-graph-core`, which `umol-graph-ir` does not re-export, so that crate was
added to the dev-dependencies. The six cases pass.

#### S1c — `canonical_eq` **Done**

**Module:** `open_molecule.rs`.

    pub fn canonical_eq(
        &self,
        other: &OpenMolecule,
        context: &CanonicalizeContext,
        symmetry: &GraphSymmetryConfig,
    ) -> bool;

The ordered comparison of the design. Structurally equal values are equal.
Otherwise both molecules are canonicalized with tracking and both port lists
are mapped into the canonical numbering. Different canonical molecules give
false. Equal mapped port lists give true without a symmetry computation.
Otherwise the result is whether, at every locant, the two ports lie in the
same proper orbit of the graph symmetry of the canonical molecule. The
comparison is total, as Molecule::canonical_eq is: two values whose molecules
both fail to canonicalize are equal when the molecules are equal under
framed_eq and the port lists are equal, and a value whose molecule
canonicalizes is unequal to one whose molecule does not. Additive (green).
[dep: S0c]

**Tests:** `test_open_molecule_canonical_eq`.

| Pair | Result |
| --- | --- |
| methylene ○–CH2–○, ports exchanged | equal |
| oxymethylene ○–CH2–O–○, ports exchanged | not equal |
| oxymethylene under another numbering | equal |
| the same, ports exchanged | not equal |
| methylene and oxymethylene | not equal |
| methylene with two ports, methyl with one | not equal |
| methyl with one port under another numbering | equal |
| hydroxymethylene ○–CH(OH)–○, ports exchanged | equal |
| hydroxymethylene as a stereo atom, ports exchanged | not equal |
| the stereo atom under another numbering | equal |
| the stereo atom with its configuration inverted | not equal |
| configuration inverted and ports exchanged | equal |
| a cyclopropenyl cation that fails to canonicalize, against itself with one carbon written as a singleton set | equal |
| the same, against the cyclopropenyl cation that canonicalizes | not equal |

The four rows before the last two show that the comparison reads a
configuration relative to the locants. The last two reach the rule for failed
canonicalization: the aromatic system of the first cation states two electron
counts for three atoms. The fourteen cases pass.

#### S1d — `OpenReactionSpan::tracked_apply_at` **Done**

**Module:** `open_reaction_span.rs`.

    pub fn tracked_apply_at(
        &self,
        host: &OpenMolecule,
        correspondence: &MoleculeCorrespondence,
    ) -> Result<Option<(OpenMolecule, MoleculeCorrespondence)>, ApplyError>;

Convert the span with ReactionSpan::to_reaction and call
Reaction::tracked_apply_at on the molecule of the host. The correspondence
maps the molecule of `lhs` into the molecule of the host. The ports of the
result are the ports of the host followed through the returned host-to-rhs
correspondence, so they keep their locants. Before applying, a correspondence
that maps an lhs atom that is not a port onto a port of the host gives
ApplyError::CorrespondenceMismatch with that lhs atom; the proxied method
removes an atom without comparing it with the host atom, so it could
otherwise remove a port. `Ok(None)` and the other errors are those of the
proxied method. The span is converted on every call. Additive (green).
[dep: S0d]

**Tests:** `test_open_reaction_span_tracked_apply_at` and
`test_open_reaction_span_tracked_apply_at_error`. Each row gives the host atom
of every lhs atom, and the test builds the supplied correspondence with
MoleculeCorrespondence::induce, so no row depends on the matcher. The rhs
molecule, its ports, and the host-to-rhs correspondence are asserted against
literals.

| Reaction | Host | Result |
| --- | --- | --- |
| secondary alcohol to ketone and dihydrogen | propan-2-ol | acetone and dihydrogen, no ports |
| the same | 1-hydroxyethyl fragment | acetyl fragment and dihydrogen, port at its atom id |
| carboxylic acid deprotonation | carboxymethyl fragment | port renumbered from 5 to 4 |
| recombination of two hydrogen atoms | dihydrogen | `None` |

The first reaction removes no atom, so its port keeps its id; the third row
was added because it removes an atom before the port. The error test has two
rows, both expecting ApplyError::CorrespondenceMismatch: a match found in
propan-2-ol applied to butan-2-ol, and the deprotonation with its removed
hydrogen mapped onto the port of the acetoxy fragment. The six cases pass.

Stage gate of S1: the tests pass, and the format check, clippy, and the doc
build are clean.

### S2 — Cut and connect

#### S2a — `tracked_cut` **Done**

**Module:** `open_molecule.rs`.

    pub fn tracked_cut(
        &self,
        bonds: &[BondId],
    ) -> Option<(OpenMolecule, MoleculeCorrespondence)>;

One edit batch through Molecule::tracked_apply, in this order: add two wholly
undetermined atoms per bond; add the two new bonds per bond, each stored
bearing atom first and port second, with the form of the cut bond; rewrite
the affected stereo frames; remove the cut bonds with exact removal. For the
bond at index i of `bonds`, with atoms `first` and `second` in stored order,
the port on `first` is the new atom 2i and the port on `second` the new atom
2i+1. Existing ports keep their locants and the new ports follow in that
order. An empty list returns the molecule unchanged with the identity
correspondence.

A stereo atom at a bearing atom that lists the far atom as an atom ligand
lists the port at the same position. A stereo bond with the bearing atom as a
site endpoint does likewise when that ligand lies in the block of the bearing
atom. The private function `block_endpoint` assigns the two blocks to the site
endpoints as reaction application reads them: in the order of the endpoints
when that reading holds, and exchanged otherwise. Replacements are collected
per stereo entity and written as one ReplaceStereoAtomLigands or
ReplaceStereoBondLigands edit each, so two cuts at one stereo atom give one
edit.

Returns `None` when a bond is the site of a stereo bond or joins two atoms of
one aromatic system. Panics if a bond id is outside the molecule or is given
twice. A cut bond may end at an existing port; the far-side component is then
two bonded ports. Additive (green). [dep: S0c]

**Tests:** `test_open_molecule_tracked_cut`,
`test_open_molecule_tracked_cut_identity`, and
`test_open_molecule_tracked_cut_inapplicable`. Each row of the first asserts
the whole result: a literal molecule, a literal port list, and a
correspondence built from the row's literal bond pairs, with the identity on
atoms and on the six other entity kinds.

| Row | Checks |
| --- | --- |
| ethanol at C–O | one cut; ports appended; bond ids shift |
| methyl acetate at two bonds, given against id order | ports follow the order of the given bonds |
| 1,2-dichloro-1,2-difluoroethane between its two stereo atoms | both frames rewritten |
| the same at two ligand bonds of one stereo atom | two ligands replaced by one edit |
| (E)-but-2-ene at each methyl bond | the stereo-bond ligand of the first and of the second block |
| 1-hydroxyethyl fragment with a port | the existing port keeps locant 0 |
| toluene at its methyl bond | one endpoint in the aromatic system is allowed |

The identity test has ethanol and the 1-hydroxyethyl fragment. The
inapplicable test has (E)-but-2-ene at its double bond and benzene at a ring
bond. The twelve cases pass.

#### S2b — Corrections to S0, S1, and S2a **Done**

**Module:** `open_molecule.rs`, `open_reaction_span.rs`, `Cargo.toml`.

- In both integrity errors, rename `DeterminedPort` to `InvalidPort` and
  `UnlistedUndeterminedAtom` to `MissingPort`.
- In the rustdoc of OpenMolecule and of OpenReactionSpan, state that any atom
  with an undetermined element is a port in this crate, whatever its other
  fields state, and that the ordered comparison is exact for at most two
  ports.
- `OpenReactionSpan::tracked_apply_at` returns
  ApplyError::CorrespondenceMismatch, with the lhs atom, when the supplied
  correspondence maps an lhs atom that is not a port onto a port of the host.
  The check precedes the application.
- In the rustdoc of `tracked_cut`, note the three edge cases whose disposition
  is left to the longer-term design: a cut bond that ends at an existing
  port, a stereo-bond ligand bonded to both site endpoints, and the panic for
  a bond given twice.
- Rewrite the fixtures of all tests as heavy-atom skeletons, with a hydrogen
  as an atom only where a reaction moves it or a port stands for it.
- Assert literal correspondences in `test_open_molecule_tracked_split` and
  `test_open_reaction_span_tracked_apply_at`, as
  `test_open_molecule_tracked_cut` does.
- Remove the dev-dependency `umol-graph`, which no test uses.

The rename is breaking for the tests of the crate (red→green); the other
changes are additive. [dep: S2a]

**Tests:** every existing test keeps its rows, with the fixtures rewritten.
In `test_open_molecule_substructure_matches` two rows change their compound,
because the carbons of dimethyl ether have no further bonds in a skeleton:
the host with further bonds at the image of a port becomes diethyl ether, and
the unmatched second component becomes methane. New rows:

- `test_open_molecule_canonical_eq`, for molecules that fail to canonicalize,
  with the cyclopropenyl cation whose aromatic system states two electron
  counts for three atoms: that molecule against the same molecule with one
  carbon written as a singleton set, which is equal; and against the
  cyclopropenyl cation with three counts, which is not.
- `test_open_reaction_span_tracked_apply_at_error`: the deprotonation with a
  correspondence that maps its removed hydrogen onto the port of the acetoxy
  fragment.

All seven changes are made, and the records of S0 to S2a above describe the
result. The skeleton form changed three more fixtures than the two named
above. The cut row for a bond with one aromatic endpoint uses toluene at its
methyl bond, because skeleton benzene has no C–H bond. The error row for a
correspondence of another host applies a match found in propan-2-ol to
butan-2-ol, because the skeletons of propan-2-ol and of the 1-hydroxyethyl
fragment have the same number of atoms. The spans of ester hydrolysis and of
the dissociation of water keep as an atom only the hydrogen that moves.

`test_open_molecule_tracked_split` and
`test_open_reaction_span_tracked_apply_at` give their expected atom pairs and
bond pairs as separate case parameters, and the second gives the host and its
ports as one, which keeps both within the clippy limits on type complexity
and argument count. The 66 tests pass, and the format check, clippy, and the
doc build are clean.

#### S2c — `tracked_connect` **Done**

**Module:** `open_molecule.rs`.

    pub fn tracked_connect(
        &self,
        pairs: &[[PortLocant; 2]],
    ) -> Option<(OpenMolecule, MoleculeCorrespondence)>;

For a pair of ports x and y with bearing atoms a and b, one edit batch
through Molecule::tracked_apply, in this order: add the bond a–b, stored a
first, with the meet of the forms of the bonds a–x and b–y, by Lattice::meet;
rewrite the stereo frames that list a paired port; remove the paired ports
and their bonds with exact removal. A stereo atom at a that lists x lists b
at the same position. A stereo bond with a as a site endpoint that lists x
lists b at the same position; x has no other neighbor, so it lies in the
block of a. The same holds at b with y and a. Replacements are collected per
stereo entity and written as one edit each, as in S2a. The ports of the
result are the unpaired ports in their relative order, followed through the
returned correspondence. An empty list returns the molecule unchanged with
the identity correspondence.

Returns `None` when:

- a paired port does not have exactly one bond;
- a bearing atom is itself a port;
- the two bearing atoms of a pair are one atom or are already bonded, or two
  pairs join the same two bearing atoms;
- the two bond forms have no meet;
- a paired port takes part in a relation other than as an atom ligand of a
  stereo frame: it is the site of a stereo atom, its bond is the site of a
  stereo bond, or it is a participant of a dative bond, an aromatic system, a
  multicenter bond, or a noncovalent bond. Exact removal of the port would
  leave that relation without a participant.

Panics if a locant is outside the port list or occurs in two pairs. The
rustdoc notes the second panic for disposition in the longer-term design.
Additive (green). [dep: S1a, S2b]

**Tests:** `test_open_molecule_tracked_connect`,
`test_open_molecule_tracked_connect_identity`, and
`test_open_molecule_tracked_connect_inapplicable`. The first asserts the whole
result as S2a does, with literal atom and bond pairs for the correspondence.

- Connect: the methyl and hydroxyl fragments in one molecule, to methanol;
  pentamethylene and the carbinol group ○–CH(OH)–○ with two pairs, to
  cyclohexanol; the two halves of 1,2-dichloro-1,2-difluoroethane, each a
  stereo atom that lists its port; the methyl and propenyl fragments of
  (E)-but-2-ene, whose stereo bond lists its port; the ester group beside the
  methyl fragment with one pair, where the unpaired port moves to locant 0;
  and two ports whose bonds have the forms `"1"` and `"*"`, which gives a
  bond `"1"`.
- Identity: the ester group and methanol, with no pair.
- Inapplicable, one row per condition: a lone port without a bond; a port
  with two bonds; the two ports of methylene; the two ports of
  ethane-1,2-diyl, whose bearing atoms are bonded; two methylenes with two
  pairs between the same two carbons; a port bonded to a port; bonds `"1"`
  and `"2"`; and a port that is an endpoint of a noncovalent bond.

Built as stated. The connect test has six rows, the identity test two, and
the inapplicable test eight. In each inapplicable row every earlier condition
holds, so the row fails on the condition it names. The row for the
noncovalent bond is a hydroxyl fragment whose hydrogen is hydrogen-bonded to
the port of a methyl fragment. The rustdoc calls the panic for a locant in two
pairs provisional. The sixteen cases pass.

#### S2d — Cut and connect roundtrip **Done**

**Module:** the tests of `open_molecule.rs`.

The first check of the design. No production code. [dep: S1c, S2a, S2c]

**Tests:** `test_open_molecule_tracked_connect_roundtrip`. Each row cuts the
given bonds of a molecule, connects the created pairs, and compares the result
with the input by `canonical_eq`: ethyl acetate at its acyl and its alkyl
bond; (S)-butan-2-ol at the bond from the stereo atom to the ethyl group;
cyclohexanol at both ring bonds of the carbinol carbon; and (E)-but-2-ene at
a methyl bond.

Built as stated, with four rows. The reconnected bond is the last bond of the
result, so no row is structurally equal to its input and each reaches the
canonical comparison. The butan-2-ol fixture is the (S) enantiomer: its
skeleton matches the molecule that the SMILES of (S)-butan-2-ol gives, and
the skeleton of the other configuration does not. The four cases pass.

Stage gate of S2: the 86 tests pass, and the format check, clippy, and the
doc build are clean.

### S3 — Molecule sets

#### S3a — `SetConfig`, `SetDefinitionError`, and `MoleculeBindings` **Done**

**Module:** `molecule_set.rs`.

Add SetConfig with the public fields `matching: SubstructureMatchConfig`,
`canonicalization: CanonicalizeContext`, and `symmetry: GraphSymmetryConfig`,
deriving Clone, Copy, Debug, PartialEq, and Eq.

Add SetDefinitionError, deriving Clone, Debug, PartialEq, Eq, and Error:

| Variant | Violation |
| --- | --- |
| MissingDomain { name: String } | an attachment names a variable without a domain |
| EmptyAttachment { name: String } | an attachment lists no locant |
| InvalidReference { locant: PortLocant } | a locant outside the port list of the core |
| DuplicatePort { locant: PortLocant } | a locant named in two attachments or twice in one |

An attachment without a locant is rejected because binding finds a
substituent by the ports that the cut creates for its attachment, and such an
attachment has none.

Add MoleculeBindings, a struct over `BTreeMap<String, OpenMolecule>` deriving
Clone, Debug, PartialEq, and Eq, with `new(substituents)` and
`substituent(&self, name: &str) -> Option<&OpenMolecule>`. Additive (green).
[dep: S0c]

**Tests:** `test_molecule_bindings_substituent`, with a name that is bound
and one that is not. The error variants are exercised in S3b.

Built as stated. MoleculeBindings is a tuple struct. The bound substituent of
the test is the methyl fragment. The two cases pass; 88 tests in all.

#### S3b — `MoleculeSet` and `MoleculePattern` **Done**

**Module:** `molecule_set.rs`.

Add MoleculeSet, a public enum with the variants Any,
`Members(Vec<OpenMolecule>)`, `Union(Vec<MoleculeSet>)`, and
`Pattern(MoleculePattern)`. Add MoleculePattern with the private fields
`core: OpenMolecule`,
`domains: BTreeMap<String, MoleculeSet>`, and
`attachments: Vec<(String, Vec<PortLocant>)>`. Both derive Clone, Debug,
PartialEq, and Eq. The checks belong to the pattern, so the pattern is the
type that guards them and the enum is an ordinary one.

    pub fn new(
        core: OpenMolecule,
        domains: BTreeMap<String, MoleculeSet>,
        attachments: Vec<(String, Vec<PortLocant>)>,
    ) -> Self;
    pub fn try_new(
        core: OpenMolecule,
        domains: BTreeMap<String, MoleculeSet>,
        attachments: Vec<(String, Vec<PortLocant>)>,
    ) -> Result<Self, SetDefinitionError>;
    pub fn core(&self) -> &OpenMolecule;
    pub fn domains(&self) -> &BTreeMap<String, MoleculeSet>;
    pub fn attachments(&self) -> &[(String, Vec<PortLocant>)];

`try_new` checks the attachments in order and returns the first violation:
for each attachment its domain, then that it lists a locant, then each locant
for its range and for an earlier use. `new` panics on the same violations. A
domain without an attachment is accepted. A core port in an attachment is not
checked for its bonds; a port that does not have exactly one bond, to an atom
that is not a port, gives no binding in S3c and no member in S3f. Additive
(green). [dep: S3a]

**Tests:** `test_molecule_pattern_try_new`, with the ester group and one
attachment, two attachments of one name, a port in no attachment, and a
domain without an attachment, each compared with a struct literal; and
`test_molecule_pattern_try_new_error`, with one row per variant and a row for
a locant repeated within one attachment. `new` and the three accessors are
one-line functions and have no test of their own.

Built as stated. The core of both tests is the ester group, as a fixture.
The nine cases pass; 97 tests in all. A first version wrapped a private enum
in a struct with four constructor functions; it was replaced by this shape
before S3c.

#### S3c — `MoleculeMatch`, `enumerate_matches`, and `is_member` **Done**

**Module:** `molecule_set.rs`.

`enumerate_matches` and `is_member` call each other through the domain check,
so they are one subitem.

Rename `MoleculeBindings::value` of S3a to `substituent`, with its test, so
that the accessor carries the term of the design.

Add SubgraphMatch and MoleculeMatch, both owned, with an accessor of the same
name for each field. Both derive Clone, Debug, PartialEq, and Eq. The fields
of SubgraphMatch are private. Those of MoleculeMatch are `pub(crate)`:
`ReactionSet::enumerate_matches` of S4b is in another module and moves them
into a ReactionMatch.

    pub struct SubgraphMatch {
        variable: String,
        correspondence: MoleculeCorrespondence,
    }

    pub struct MoleculeMatch {
        pub(crate) core: OpenMolecule,
        pub(crate) correspondence: MoleculeCorrespondence,
        pub(crate) bindings: MoleculeBindings,
        pub(crate) matches: Vec<SubgraphMatch>,
    }

`core` is a clone of the core of the Pattern that matched, or of the member
that matched; the clone shares the storage of the original. `correspondence`
maps `core` into the host. `matches` holds one SubgraphMatch per attachment,
in attachment order: the name of its variable, and the correspondence from
the substituent into the host, in which an atom or bond of the substituent
that the host has is paired with it and the ports and bonds that the cut
created are unpaired. For a member, `bindings` and `matches` are empty.

    pub fn enumerate_matches(
        &self,
        host: &OpenMolecule,
        config: &SetConfig,
    ) -> Result<Vec<MoleculeMatch>, SubstructureMatchError>;
    pub fn is_member(
        &self,
        value: &OpenMolecule,
        config: &SetConfig,
    ) -> Result<bool, SubstructureMatchError>;

`enumerate_matches`, by alternative:

- Any has no core and gives no match.
- Members gives, for each member in order, one match per result of
  `substructure_matches` of the member in the host.
- Union gives the matches of its alternatives in order.
- Pattern gives one match per result of `substructure_matches` of the core in
  the host that binds.

Binding is two private functions. `extract_substituents` covers steps 1 to 4
of the design for one match of a core:

1. The boundary bond of a core port in an attachment is the host bond that
   the correspondence gives for the port's one bond. A core port in an
   attachment that does not have exactly one bond, or whose neighbor is a
   port, gives no result.
2. Cut the host at all boundary bonds with `tracked_cut`; an inapplicable cut
   gives no result. Of the two ports of a boundary bond, the one on the
   image of the bearing atom is the near-side port and the other the far-side
   port.
3. Split the cut host with `tracked_split`. A component that holds the image
   of a core atom that is not a port is a core-side component.
4. The substituent of an attachment is the part of the cut host on the atoms
   of the components that hold its far-side ports, extracted with
   Molecule::tracked_extract, so its atoms and bonds keep host order. A
   substituent may have several components. Its port list starts with the
   far-side ports in the order of the attachment's locants, and the other
   ports of those components follow in host order. A component of a
   substituent that is a core-side component, or that holds a far-side port
   of another attachment, gives no result.

`extract_substituents` returns the core side, the substituent of each
attachment, and each substituent's correspondence into the host. The core
side is the part of the cut host on the atoms of the core-side components,
extracted likewise. Its port list starts, in the order of the core's locants,
with the port that stands for each core port: the near-side port for a port
in an attachment, and the image of the port for another port when that image
is a host port. The other host ports of the core-side components follow.
Extraction is used because a match holds the correspondence from each
substituent into the host: the compaction that extraction returns, composed
with the correspondence of the cut, gives it for every entity kind, and
`combine` returns no correspondence.

`bind` covers steps 5 and 6: attachments of one name must have substituents
that are equal under `canonical_eq`, and the substituent of each name must
satisfy `is_member` of its domain. It returns the bindings and the
correspondences of the substituents.

`is_member`, by alternative:

- Any holds every value.
- Members holds a value that is equal to a member under `canonical_eq`.
- Union holds a value that an alternative holds.
- Pattern holds a value when some match of the core in it binds, the core
  side has as many atoms as the core, every component of the cut value is a
  core-side component or part of the substituent of an attachment, and every
  core port in no attachment maps to a port of the value.

Additive (green). [dep: S1a, S1b, S1c, S2a, S3b]

**Tests:** `test_extract_substituents`,
`test_molecule_set_enumerate_matches`, and `test_molecule_set_is_member`.

`test_extract_substituents` asserts, for a core, its attachments, a host, and
a supplied match, the core side and the substituents against literals. Its
rows are hosts that are the core with substituents and nothing else, so each
also asserts that the core side equals the core under `canonical_eq`, which is
the second check of the design: the ester group in methyl acetate; the
carbinol stereo atom ○–CH(OH)–○ in (S)-butan-2-ol; and the carbinol group with
one attachment on both ports in cyclohexanol.

`test_molecule_set_enumerate_matches` asserts, for each match, the image of
the core atoms and the substituent of each name against a literal fragment:

| Set | Host | Result |
| --- | --- | --- |
| acetoxy core CH3–C(=O)–O–○, R on its port | methyl acetate | matches, each with methyl as R |
| ester group, R1 and R2 | ethyl acetate | one match, methyl and ethyl |
| ester group, R on both ports as two attachments | methyl acetate | one match |
| the same | ethyl acetate | none: the two substituents differ |
| acetoxy core, R in Members of methyl | methyl acetate | matches |
| the same | ethyl acetate | none: outside the domain |
| carbinol group, R on both ports as one attachment | cyclohexanol | matches, R is pentamethylene with two ports |
| the same | propan-2-ol | matches, R is two methyl fragments |
| carbinol group, R1 and R2 | cyclohexanol | none: one component holds both far-side ports |
| hydroxymethyl core ○–CH2–OH, R on its port | 2-aminoethanol with a hydrogen bond from the hydroxyl to the nitrogen | none: a relation spans the boundary |
| Union of the acetoxy Pattern and Members of water | methyl acetate beside water | the matches of both, in order |
| Members of water | water beside methanol | one match |
| Any | water | no match |
| acetoxy core, R on its port | the acetoxy core itself | a match, R is two bonded ports |

`test_molecule_set_is_member`:

| Set | Value | Result |
| --- | --- | --- |
| ester group, R1 and R2 | methyl acetate | true |
| the same | methyl acetate beside water | false: a component is neither on the core side nor part of a substituent |
| ether oxygen ○–O–○, R1 and R2 | trimethyloxonium | false: no match |
| ester group, R1 on the acyl port only | the acetoxy core | true: the open port maps to a port |
| the same | methyl acetate | false: the open port maps to an atom |
| acetoxy core, R in the Pattern ○–CH2–○ with its second port attached | ethyl acetate | true |
| the same | isopropyl acetate | false: outside the domain |
| Union of Members of methyl and Members of ethyl | ethyl fragment | true |
| Members of methyl | methyl under another numbering | true |
| the same | ethyl fragment | false |
| Any | water | true |

Built with two departures from the test plan above.

- `test_extract_substituents` takes the supplied match as the host atom and
  host bond of each core atom and bond. It asserts the whole result: the core
  side, each substituent with its port list, and each correspondence into the
  host by its atom pairs and bond pairs. It then asserts the second check on
  the returned core side. With the config it has eight parameters, one more
  than clippy allows, so the test module carries
  `#[allow(clippy::too_many_arguments)]`. The allowance is on the module
  because rstest moves the attributes of a test function to the cases it
  generates.
- `test_molecule_set_enumerate_matches` asserts four things for each match:
  the core that matched, the host atom of each core atom, the bindings against
  literal fragments, and for each attachment its variable with the host atoms
  of its substituent. It does not assert the bond pairs of the
  correspondences; those are asserted in `test_extract_substituents` only.

The acetoxy core has one match in methyl acetate. The carbinol group with one
attachment on both ports has two matches in cyclohexanol and two in
propan-2-ol, which exchange the two ports; their substituents differ in bond
order and so are separate literals. The hydrogen bond of its row is a
noncovalent bond of kind `Hbd` between the hydroxyl oxygen and the nitrogen;
no hydrogen is an atom there. In that row the core matches the host once and
`extract_substituents` gives no result; without the noncovalent bond it gives
one. This was checked in a one-off run that is not kept.

The 28 cases pass: 3, 14, and 11 in the three tests; 125 tests in all.

#### S3d — Correction to `tracked_connect` **Done**

**Module:** `open_molecule.rs`.

As built in S2c, `tracked_connect` gives no result when a bearing atom is a
port. A cut makes no such difference: cutting the bond to the port of the
acetoxy core and connecting the same pair gives no result, which a one-off run
showed, and the substituent of two bonded ports that binding finds in such a
host cannot be connected. Remove the test for a port at a bearing atom. In its
place, connect gives no result when a bearing atom of a pair is itself a
paired port of the call, because the call removes it. The rustdoc states the
domain as the design does: what a cut can produce. Changes the behavior of a
finished operation (green). [dep: S2c, S2d]

**Tests:** the tests of S2c and S2d change.

- `test_open_molecule_tracked_connect` gets a row that connects one of two
  bonded ports with the port of the methyl fragment. The result is a methyl
  fragment whose port is the other of the two.
- In `test_open_molecule_tracked_connect_inapplicable` that row is replaced
  by two bonded ports beside the methyl and hydroxyl fragments, with each of
  the two paired with the port of one fragment, so that a bearing atom is a
  paired port.
- `test_open_molecule_tracked_connect_roundtrip` takes the port list of its
  input and gets a row for the acetoxy core cut at the bond to its port.

Built as stated. The condition is checked after all pairs are read, because
whether a bearing atom is removed depends on every pair of the call. The
connect test has seven rows, the inapplicable test eight, and the roundtrip
test five; 127 tests in all.

#### S3e — Matching by cut, and binding on the cut host **Done**

**Module:** `open_molecule.rs`, `molecule_set.rs`.

Replace `OpenMolecule::substructure_matches` of S1b by the matching of the
design, and move its two callers of S3c to the new result. The two changes are
one subitem because the crate does not build between them.

    pub fn substructure_matches(
        &self,
        host: &OpenMolecule,
        config: SubstructureMatchConfig,
    ) -> Result<
        Vec<(OpenMolecule, MoleculeCorrespondence, MoleculeCorrespondence)>,
        SubstructureMatchError,
    >;

A match is the cut host, the correspondence from the host to the cut host, and
the correspondence from the pattern to the cut host.

1. A pattern with a port that has no bond to an atom that is not a port has
   no match.
2. Extract the pattern without its ports with Molecule::tracked_extract. Its
   matches in the host by Molecule::substructure_matches are the candidates.
   Keep a candidate when every atom has as many bonds in the full pattern as
   its image has in the host.
3. For a candidate, collect the bonds at the image of every bearing atom that
   are not images of bonds of the candidate, each bond once, in ascending id.
   Cut the host at them with `tracked_cut`. A candidate whose cut is
   inapplicable is dropped.
4. Match the full pattern in the cut host with Molecule::substructure_matches
   and keep a result when every atom that is not a port has the image that
   the candidate gives it. Each kept result is one match, with the cut host
   and the correspondence of the cut.

Matches are in the order of the candidates and, for one candidate, in the
order of step 4. The rustdoc states the definition of the design, the three
returned values, and that the pattern is matched once without its ports and
once for each candidate.

In `molecule_set.rs`, MoleculeMatch gains two fields, and `correspondence`
changes its target:

    pub struct MoleculeMatch {
        pub(crate) core: OpenMolecule,
        pub(crate) cut: OpenMolecule,
        pub(crate) host_to_cut: MoleculeCorrespondence,
        pub(crate) correspondence: MoleculeCorrespondence,
        pub(crate) bindings: MoleculeBindings,
        pub(crate) matches: Vec<SubgraphMatch>,
    }

`cut` is the cut host of the match and `host_to_cut` the correspondence of
that cut. `correspondence` maps `core` into the cut host. Each of the two new
fields has an accessor of its name. A SubgraphMatch maps a substituent into
the host, as before.

    fn extract_substituents(
        core: &OpenMolecule,
        attachments: &[(String, Vec<PortLocant>)],
        cut: &OpenMolecule,
        host_to_cut: &MoleculeCorrespondence,
        correspondence: &MoleculeCorrespondence,
    ) -> Option<(OpenMolecule, Vec<(OpenMolecule, MoleculeCorrespondence)>)>;

`extract_substituents` no longer cuts. The near-side port of a core port is
its image under `correspondence`. The far-side port is the other port of the
same cut bond: `tracked_cut` adds the two ports of a bond as consecutive atoms
after the atoms of the host, and the host has as many atoms as `host_to_cut`
pairs. Steps 1 and 2 of S3c fall away, and its steps 3 and 4 stand with two
changes:

- A component that holds a far-side port of an attachment gives no result
  when it also holds the far-side port of a core port in no attachment.
- The port list of the core side is the near-side ports in the order of the
  core's locants, followed by any other port of the cut host in the
  core-side components.

`bind` is unchanged. `enumerate_matches` gives, for a Pattern, one match per
match of its core in the host that binds, and for Members one match per match
of a member. In both, `cut`, `host_to_cut`, and `correspondence` are those of
the match of the core or member.

`is_member` holds a candidate for a Pattern when, for some match of the core
in it, all of the following hold:

- the far-side port of every core port in no attachment has a port of the
  candidate as its bearing atom;
- `extract_substituents` gives a result;
- the core side has as many atoms as the core;
- the atoms of the core side and of the substituents, with two for every core
  port in no attachment, add up to the atoms of the cut host;
- `bind` succeeds.

Breaking: the return type of `substructure_matches` and the fields of
MoleculeMatch change, and every caller is moved in this subitem (green).
[dep: S1b, S2a, S3c]

**Tests:** the tests of S1b and S3c are restated.

`test_open_molecule_substructure_matches` asserts every match against
literals, in the order the method returns them: the cut host with its port
list, the correspondence of the cut by its bond pairs, and the correspondence
of the pattern by the image of each of its atoms and bonds in the cut host.

| Pattern | Host | Matches |
| --- | --- | --- |
| ether oxygen ○–O–○ | diethyl ether | two, which exchange the ports; both C–O bonds are cut |
| the same | trimethyloxonium | none |
| the same | methoxy fragment with a port | two; one cut bond ends at the port of the host |
| two hydrogen atoms | dihydrogen | none |
| ether oxygen ○–O–○ | dimethyl ether beside methane | two |
| hydrogen chloride | chloro fragment with a port | none |
| two bonded carbons with a port on each | cyclopropane | six; the two ports end at the same host atom |
| three bonded carbons with a port at each end | cyclopropane | six; the two ports lie on the two ports of one cut bond |
| acetoxy core | the acetoxy core | one; the cut bond ends at the port of the host |
| methane beside a port without a bond | ethane | none |

`test_extract_substituents` keeps its three rows and its assertions. The
supplied match of a row is now a literal: the cut host with its port list,
the bond pairs of the host-to-cut correspondence, and the image of each core
atom and bond in the cut host. A fourth row is the ester group with R1 only
in methyl acetate, where the core side keeps the near-side port of the port
in no attachment.

`test_molecule_set_enumerate_matches` keeps its fourteen rows; the image of
each core atom is now an atom of the cut host. Three rows are added:

| Set | Host | Result |
| --- | --- | --- |
| two bonded carbons with a port on each, R on both ports | cyclopropane | six matches, R is a carbon with two ports |
| three bonded carbons with a port at each end, R on both ports | cyclopropane | none: nothing lies between the two ports |
| carbinol group, R1 on one port and the other port in no attachment | cyclohexanol | none: the substituent reaches the far side of the other port |

`test_molecule_set_is_member` keeps its eleven rows and gets one: two bonded
carbons with a port on each and R on both ports holds cyclopropane.

Built as stated, with these points settled in the code.

- Step 3 of the matching collects the unused bonds at the image of every atom
  of the candidate, not only of bearing atoms. The set is the same, because
  the bond counts leave no unused bond at any other image.
- The far-side port is found by a private function `cut_partner`, which
  `extract_substituents` and `is_member` both use. The host atom count is the
  left count of `host_to_cut`.
- The rustdoc of `tracked_cut` and the design note on the cut now state that
  the new ports are the last atoms of the result, two consecutive atoms for
  each bond, and that a cut bond may end at a port. That case is no longer
  listed as provisional.

In the tests, the three cyclopropane rows have six matches each. Their
expected matches were derived by hand as a set, and their order was taken
from a run after each returned match was found in that set. Because the cut is
made once for a candidate, in ascending bond id, the two matches of the
carbinol group in cyclohexanol and in propan-2-ol now have the same
substituent molecule and differ in its port order.

The matching test has ten rows with nineteen matches, `test_extract_substituents`
four rows, `test_molecule_set_enumerate_matches` seventeen, and
`test_molecule_set_is_member` twelve; 136 tests in all.

#### S3f — `substitute` **Done**

**Module:** `molecule_set.rs`.

    pub fn substitute(
        &self,
        bindings: &MoleculeBindings,
        config: &SetConfig,
    ) -> Result<Option<OpenMolecule>, SubstructureMatchError>;

For a Pattern: combine the core with one copy of the bound substituent per
attachment, in attachment order, and connect by `tracked_connect` the core
port at the j-th locant of each attachment with the j-th port of its copy.
The ports of the result are the core ports in no attachment, followed by the
ports of each copy beyond those of its attachment.

Returns `Ok(None)` for Any, Members, and Union; when a name of an attachment
is not bound; when a substituent has fewer ports than its attachment has
locants; when a substituent does not satisfy `is_member` of its domain; and
when the connect is inapplicable. The error is that of the domain check.
Additive (green). [dep: S3d, S3e]

**Tests:** `test_molecule_set_substitute`,
`test_molecule_set_substitute_absent`, and
`test_molecule_set_substitute_roundtrip`.

- Result, compared with a literal: the ester group with
  methyl and ethyl, to ethyl acetate; the ester group with R twice, to methyl
  acetate; the carbinol group with pentamethylene on both ports, to
  cyclohexanol; the ester group with R1 only, to the acetoxy core, whose port
  stays; and the acetoxy core with methylene ○–CH2–○ as R, whose second port
  stays.
- Absent, one row per condition: the three other alternatives; a name that is
  not bound; a substituent with one port for an attachment with two locants;
  a substituent outside a Members domain; and a lone port without a bond as
  substituent.
- Roundtrip, the third check of the design: `substitute` of the bindings of
  each match equals the host under `canonical_eq`. The rows are methyl
  acetate and ethyl acetate with the ester group and R1 and R2;
  (S)-butan-2-ol with the carbinol stereo atom and R1 and R2; cyclohexanol
  with the carbinol group and R on both ports; cyclopropane with two bonded
  carbons and R on both ports; and the acetoxy core, a host with a port, with
  the acetoxy core and R on its port.

Built as stated. The domain of a variable named in several attachments is
checked once. Each roundtrip row also states its number of matches, so that a
row without a match cannot pass: one each for the two acetates, one for
(S)-butan-2-ol, where the configuration fixes which port is which, two for
cyclohexanol, six for cyclopropane, and one for the acetoxy core. The
substitute test has five rows, the absent test seven, and the roundtrip test
six; 154 tests in all.

Stage gate of S3: the tests, the format check, clippy, and the doc build.

### S4 — Reaction sets

#### S4a — `ReactionSet`, `ReactionPattern`, `lhs`, and `rhs` **Done**

**Module:** `reaction_set.rs`.

Add ReactionSet, a public enum with the variants `Union(Vec<ReactionSet>)`
and `Pattern(ReactionPattern)`. Add ReactionPattern with the private fields
`core: OpenReactionSpan`, `domains`, and `attachments` as in S3b, and the
same five functions as MoleculePattern, with `core` returning the span. Both
types derive Clone, Debug, PartialEq, and Eq.

    impl ReactionSet {
        pub fn lhs(&self) -> MoleculeSet;
        pub fn rhs(&self) -> MoleculeSet;
    }

`ReactionPattern::try_new` makes the checks of `MoleculePattern::try_new`
against the port list of the span. For a Pattern, `lhs` is the molecule
Pattern of `core.lhs()` with the same domains and attachments, built with
`MoleculePattern::new`, and `rhs` likewise; a port has the same locant in the
span and in both projections, so the construction cannot fail. For a Union,
`lhs` and `rhs` are the Union of the alternatives' sets in the same order.
The bond of a port may differ between the sides, as when a variable group
moves from one atom to another. Additive (green). [dep: S0d, S3b]

**Tests:** `test_reaction_pattern_try_new` and
`test_reaction_pattern_try_new_error` on the ester hydrolysis span, as in
S3b; `test_reaction_set_lhs` and `test_reaction_set_rhs`, each with a Pattern
compared with the molecule Pattern built from the literal side, and a Union
of two Patterns.

Built as stated. The checks of the attachments are one crate-visible function
in `molecule_set.rs`, `check_attachments`, which `MoleculePattern::try_new`
and `ReactionPattern::try_new` both call with the port count of their core.
The Union of the two projection tests is ester hydrolysis with the
protonation of a carboxylate. The thirteen cases pass; 167 tests in all.

#### S4b — `ReactionMatch` and `enumerate_matches` **Done**

**Module:** `reaction_set.rs`.

    pub struct ReactionMatch {
        core: OpenReactionSpan,
        cut: OpenMolecule,
        host_to_cut: MoleculeCorrespondence,
        correspondence: MoleculeCorrespondence,
        bindings: MoleculeBindings,
        matches: Vec<SubgraphMatch>,
    }

    pub fn enumerate_matches(
        &self,
        host: &OpenMolecule,
        config: &SetConfig,
    ) -> Result<Vec<ReactionMatch>, SubstructureMatchError>;

ReactionMatch is owned and derives Clone, Debug, PartialEq, and Eq. Its fields
are private, with an accessor of the same name for each. `core` is a clone of
the span of the Pattern that matched. `cut`, `host_to_cut`, `bindings`, and
`matches` are those of the molecule match, and `correspondence` maps the
molecule of `core.lhs()` into the cut host. For a Pattern the matches are
those of its `lhs` set in the host, each rebuilt as a ReactionMatch from the
`pub(crate)` fields of the molecule match, with the span as `core`. For a
Union they are the matches of its alternatives in order. Additive (green).
[dep: S3e, S4a]

**Tests:** `test_reaction_set_enumerate_matches`: ester hydrolysis with R1 and
R2 on methyl acetate beside water, with the two matches that exchange the
hydrogens of water and their substituents; a Union of that Pattern and the
dehydrogenation of a secondary alcohol to the ketone and dihydrogen on
propan-2-ol, where one alternative matches; and ester hydrolysis on the
acetoxy core beside water, a host with a port.

Built as stated. The ester hydrolysis of the test has both hydrogens of water
as atoms, so that water with two hydrogen atoms matches twice. The test
asserts, for each match, the span, the image of each lhs atom in the cut
host, the bindings, and for each attachment its variable with the host atoms
of its substituent, as the test of S3c does. In propan-2-ol the
dehydrogenation matches twice, with the two ports exchanged. In the acetoxy
core R2 is two bonded ports. The three cases pass; 170 tests in all.

#### S4c — `tracked_apply_at` **Done**

**Module:** `reaction_set.rs`.

    pub fn tracked_apply_at(
        &self,
        reaction_match: &ReactionMatch,
    ) -> Result<Option<(OpenMolecule, MoleculeCorrespondence)>, ApplyError>;

Apply the span in the cut host of the match and connect the cut again.

1. Call OpenReactionSpan::tracked_apply_at of the match's `core` with its
   `cut` and its `correspondence`. An inapplicable application gives
   `Ok(None)`.
2. The result has the ports of the cut host at the same locants. Connect the
   two ports of every cut bond with `tracked_connect`: they are the last
   ports of the list, two for each cut bond, and the cut host has two atoms
   more than the host for each cut bond. An inapplicable connect gives
   `Ok(None)`.
3. Return the connected molecule with the composition of `host_to_cut`, the
   correspondence of the application, and the correspondence of the connect.

The host is not an argument, because the match holds its cut. Additive
(green). [dep: S1d, S3d, S3f, S4b]

**Tests:** `test_reaction_set_tracked_apply_at` and
`test_reaction_set_tracked_apply_at_roundtrip`.

- Apply: ester hydrolysis on methyl acetate beside water, with the rhs
  molecule against a literal; the place of R2 in the rhs molecule, by
  composing the correspondence of its SubgraphMatch with the host-to-rhs
  correspondence; ester hydrolysis on the acetoxy core beside water, where the
  cut bond ends at the port of the host and the rhs molecule is acetic acid
  beside a hydroxyl fragment with that port; and the recombination of two
  hydrogen atoms on dihydrogen, which gives `None`.
- Roundtrip, the fourth check of the design: for ester hydrolysis on methyl
  acetate and on ethyl acetate beside water, and the dehydrogenation on
  propan-2-ol, the rhs molecule equals `substitute` of the `rhs` set for the
  bindings of the match under `canonical_eq`.

Built as stated, with one consequence that the plan did not state and one
departure in the tests.

- A host bond under a port of the lhs is cut and connected again, so the
  host-to-rhs correspondence does not pair it with the bond that the connect
  adds. In ester hydrolysis on methyl acetate the two bonds to the methyl
  groups are unpaired, although the rhs molecule has them. Applying the span
  in the host itself, as S1d does, paired them. Pairing them here would need
  a correspondence assembled by hand. The rustdoc states the behavior, and it
  is an outcome for S5f.
- The place of R2 in the rhs molecule is asserted in the roundtrip test, for
  every match and attachment, and not in the apply test. The apply test
  builds its match as a literal, and a SubgraphMatch cannot be built outside
  `molecule_set.rs`; the roundtrip test takes its matches from
  `enumerate_matches`.

The apply test builds each ReactionMatch from literals: the cut host, the
bond pairs of the cut, and the image of each lhs atom and bond. It asserts
the rhs molecule, its port list, and the host-to-rhs correspondence by atom
and bond pairs. The test module carries `#[allow(clippy::too_many_arguments)]`
for its eight parameters. The six cases pass; 176 tests in all.

Stage gate of S4: the tests, the format check, clippy, and the doc build.

### S5 — Cases

The cases are in `tests/cases.rs`. A test is named for the operation it
asserts and has one row per case and host. The cases use small model
compounds; a Rhea record names the type of the reaction and is not
reproduced. Hosts, cores, and substituents are written as the fixtures of S0
to S4 are. A host that several rows use is a fixture function.

Each case asserts, where it applies: membership; the substituent of each
variable; the equality of two occurrences of one name; a domain check;
`substitute` of the bindings against the host, which is the third check; the
rhs molecule against `substitute` of the `rhs` set, which is the fourth; and
application to a host with ports. Each host also passes through the roundtrip
of S2d at its boundary bonds, which is the first check. The second check is
that of `test_extract_substituents` in S3c; in a case it follows from the
first and the third.

As built, `tests/cases.rs` has five tests with one row per case and host.

- `test_molecule_set_is_member`, with 14 rows.
- `test_molecule_set_enumerate_matches`, with one row, for the residue set of
  S5d.
- `test_reaction_set_enumerate_matches`, with 14 rows. It asserts, for every
  match, its alternative and its bindings by structural equality with literal
  fragments.
- `test_reaction_set_tracked_apply_at`, with 4 rows, for the rhs molecules
  that a case states, against literals.
- `test_reaction_set_tracked_apply_at_roundtrip`, with 11 rows. For every
  match it asserts its alternative, whether it applies, and whether
  `substitute` of the lhs set rebuilds the host, which is the third check. It
  also asserts the first check on the cut host of every match and the fourth
  check on every match that applies.

The alternative of a match is found by enumerating each alternative of a Union
on its own. A ReactionMatch names its span and not its alternative, and two
alternatives of S5b have the same span. The 44 cases pass; 220 tests in all.

#### S5a — Ester hydrolysis **Done**

**Module:** `tests/cases.rs`.

The type of RHEA:21164: a carboxylic ester and water give the acid and the
alcohol. The core has a port R1 on the carbonyl carbon and a port R2 on the
ester oxygen, both with domain Any. The two hydrogens of water are atoms.
[dep: S4c]

**Tests:** hosts methyl acetate and ethyl acetate, each beside water;
acetamide beside water, which is no member; and methyl acetate alone, which is
no member. The substituents are methyl and ethyl. With one name on both ports,
methyl acetate is a member and ethyl acetate is not. The rhs molecule of
methyl acetate is acetic acid beside methanol. As a host with a port, the
acetoxy fragment beside water: R2 is two bonded ports, and the rhs molecule is
acetic acid beside a hydroxyl whose port is the port of the host.

Built as stated, and every statement above holds. Each host has two matches,
which exchange the two hydrogens of water. The first, third, and fourth checks
hold on all three hosts, including the acetoxy fragment with its port.

#### S5b — Secondary alcohol dehydrogenation **Done**

**Module:** `tests/cases.rs`.

The type of RHEA:10740, with 1-methylnicotinamide in place of NAD+: a
secondary alcohol and the pyridinium give the ketone, the 1,4-dihydropyridine,
and a proton. The hydrogen on the carbinol carbon and the hydrogen of the
hydroxyl are atoms. The core holds the carbinol group with its two ports and
the nicotinamide ring with a port X on N1, with domain Any. The reaction set
is a Union of three Patterns: a stereo atom of undetermined configuration at
the carbinol carbon, removed by the reaction, with R1 and R2; no stereo atom,
with R1 and R2; and no stereo atom, with R on both ports as one attachment.
The core has three ports. It is not itself compared by the ordered comparison,
and every substituent has at most two ports. [dep: S4c]

**Tests:** hosts (S)-butan-2-ol, propan-2-ol, and cyclohexanol, each beside
1-methylnicotinamide. For each host: which alternatives match, which of the
matches apply, and the substituents. Expected by the design: the first
alternative matches (S)-butan-2-ol only, and applies. The second matches
(S)-butan-2-ol and propan-2-ol and applies in propan-2-ol only, because in
(S)-butan-2-ol it would remove a ligand bond of a stereo atom that it keeps.
The third matches all three hosts, with pentamethylene as R in cyclohexanol
and two separate fragments as R in the others, and applies in cyclohexanol and
propan-2-ol. The third and fourth checks run for each match that applies.

Built as stated. Every statement above about matching and application holds:
the alternatives match and apply as expected, and each alternative that
matches does so twice, with the two ports on the carbinol carbon exchanged.
Two points came out of the case.

- The span changes the charge of the hydroxyl hydrogen from 0 to +1, so its
  lhs states the charge 0. A host that leaves that charge undetermined is not
  matched. The hosts state it.
- The third check does not hold for the first alternative in (S)-butan-2-ol,
  although the match applies. Its core leaves the configuration undetermined
  and the host states it, so `substitute` does not rebuild the host. This is
  the limit that the Checks paragraph states for a member that refines the
  core. The third check holds in propan-2-ol and cyclohexanol, and the fourth
  holds for every match that applies.

#### S5c — Cyanohydrin cleavage **Done**

**Module:** `tests/cases.rs`.

The type of RHEA:56592: a cyanohydrin gives the carbonyl compound and
hydrogen cyanide. The core has a stereo atom with a stated configuration at
the carbinol carbon, removed by the reaction, whose ligands are the two ports
R1 and R2, the oxygen, and the nitrile carbon. The hydrogen of the hydroxyl
moves to the nitrile carbon and is an atom. [dep: S4c]

**Tests:** hosts (S)-lactonitrile and (R)-lactonitrile, in which the hydrogen
on the stereo atom is an atom, and acetone cyanohydrin, which has no stereo
atom and is no member. With both domains Any, each enantiomer is expected to
be a member, with methyl and the hydrogen fragment exchanged between R1 and
R2. With R2 in Members of the hydrogen fragment, one enantiomer is a member
and the other is not. The rhs molecule of the member is acetaldehyde beside
hydrogen cyanide.

Built as stated, and every statement above holds. Each enantiomer has one
match, because the stated configuration fixes which port is which: R1 is
methyl and R2 the hydrogen fragment in (S)-lactonitrile, and the reverse in
(R)-lactonitrile. With R2 restricted to the hydrogen fragment, (S)-lactonitrile
is the member. The first, third, and fourth checks hold for both enantiomers.

#### S5d — L-threonyl residue **Done**

**Module:** `tests/cases.rs`.

The residue of RHEA:11424 as a molecule set: the core is the L-threonyl
residue with a port on the backbone nitrogen and one on the carbonyl carbon,
both with domain Any, and stereo atoms at its two stereocenters. The reaction
is the phosphorylation of its hydroxyl, with acetyl phosphate in place of
ATP: the residue and acetyl phosphate give the O-phospho-L-threonyl residue
and acetic acid. The hydrogen of the hydroxyl moves to acetate and is an
atom. [dep: S4c]

**Tests:** N-acetyl-L-threonine N-methylamide is a member of the residue set,
with the acetyl and the methylamino fragment as substituents; its
L-allo-threonine and D-threonine analogues are not. On N-acetyl-L-threonine
N-methylamide beside acetyl phosphate the reaction matches and applies, and
the third and fourth checks run. On the residue core beside acetyl phosphate,
a host with two ports, the reaction matches and the rhs molecule is the
O-phospho-L-threonyl residue, with the two ports at their locants, beside
acetic acid.

Built as stated, and every statement above holds. The acetyl phosphate is
written with its two hydroxyl oxygens without hydrogen atoms; the reaction
matches twice on each host, with these two oxygens exchanged. On the residue
core both substituents are two bonded ports. The first, third, and fourth
checks hold on both hosts.

#### S5e — A domain with two members **Done**

**Module:** `tests/cases.rs`.

The set of S5b with the domain of X replaced by Members of two fragments:
methyl, and β-D-ribofuranosyl, which is the fragment beyond N1 of nicotinamide
riboside. The port of the second is a ligand of the stereo atom at C1'. [dep:
S5b]

**Tests:** propan-2-ol beside 1-methylnicotinamide and beside nicotinamide
riboside match, with the corresponding member as X; beside
1-benzylnicotinamide the core matches and the binding fails, because benzyl
is outside the domain.

Built as stated, and every statement above holds. That the core matches the
benzyl compound is shown by the set of S5b, whose X has the domain Any: it
matches that host with benzyl as X. One row beyond the list above runs the
checks on nicotinamide riboside: the matches apply, and the first, third, and
fourth checks hold. There the bond to the port of the ribosyl fragment is a
ligand bond of the stereo atom at C1', and the cut and the connect rewrite its
frame.

#### S5f — Outcomes **Done**

**Module:** this document.

Record, in the experiment description, the outcome of each case for each item
of its Outcome paragraph, and each failure as a requirement on the
representation. Record what the cases show about alternatives of one class
that match the same host, and list the edge cases that S2b and S2c note for
disposition in the longer-term design. [dep: S5a, S5b, S5c, S5d, S5e]

Written as stated, in the experiment description. The table of outcomes by
case and item is under Outcome. Three sections follow the findings:
alternatives of one class in the same host, requirements on the
representation, and edge cases left to the longer-term design. The list of
edge cases also has the two places where a cut is inapplicable, which S2a
states. The first item of the list of what the experiment builds now names
matching by cut.

### Stage gate

After every stage, from the repository root:

    cargo +nightly fmt --manifest-path experimental/fragment/Cargo.toml --check
    cargo test --manifest-path experimental/fragment/Cargo.toml --locked
    cargo clippy --manifest-path experimental/fragment/Cargo.toml \
        --locked --all-targets -- -D warnings
    cargo doc --manifest-path experimental/fragment/Cargo.toml \
        --locked --no-deps

A subitem runs its own tests while it is written and the whole gate before it
is reported. The workspace gates are not needed, because no workspace crate
changes.

### Critical path

S0 → S1 → S2 → S3 → S4 → S5. S2b brings the finished subitems in line before
S2c builds on them. S2c needs `combine` of S1a for its inputs, and S3c needs
the matching, comparison, and cut of S1 and S2a. S3d corrects the connect of
S2c, and S3e replaces the matching of S1b and moves the binding of S3c to it,
before `substitute` of S3f and the application of S4c build on them. S5b
precedes S5e, which uses its set. No stage is deferrable: S5 is the
deliverable, and every earlier stage is used by it.
