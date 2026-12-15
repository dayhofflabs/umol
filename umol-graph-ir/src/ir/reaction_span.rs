//! Reaction-span graph IR: the superimposed `L ∪_K R` graph encoding a reaction's DPO rule span.
//!
//! Materialized superimposed graph carrying, per atom/bond, both its before and after state plus a
//! membership tag. The DPO span `L ←K─ R` is read off the tags — `K = Unchanged ∪ Modified`,
//! `L = K ∪ Removed`, `R = K ∪ Added` — and `rhs()` / `lhs()` project the two sides back to
//! a `Molecule`. `Modified` (a preserved entity relabeled across the reaction) is the
//! relabeling-DPO reading: the entity persists in `K`, its label resolved per side.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Debug;
use std::mem;
use std::sync::Arc;

use strum::EnumCount;
use thiserror::Error;
use umol_graph_core::{Correspondence, EdgeId, Graph, GraphError};
use umol_perm::{DynPermutation, Permutation};

use super::aromatic::{
    reframe_aromatic_system_spans_with, AromaticSystemForm, AromaticSystemSpans,
};
use super::atom::AtomForm;
use super::bond::BondForm;
use super::constraint::{
    Constraint, ConstraintFrameActionDomain, ConstraintFrameActionMap, Constraints,
};
use super::correspondence::MoleculeCorrespondence;
use super::dative::{reframe_dative_bond_spans_with, DativeBondForm, DativeBondSpans};
use super::delta::{
    apply_aromatic_system_modification, apply_atom_modification, apply_bond_modification,
    apply_dative_bond_modification, apply_multicenter_bond_modification,
    apply_noncovalent_bond_modification, apply_stereo_atom_modification,
    apply_stereo_bond_modification, AromaticSystemDelta, AtomDelta, BondDelta, ConstraintDelta,
    DativeBondDelta, Delta, Deltas, EntityFold, MulticenterBondDelta, NoncovalentBondDelta,
    StereoAtomDelta, StereoBondDelta,
};
use super::entity::{Entity, EntityKind};
use super::error::Contradiction;
use super::frame::OverlaysFrameAction;
use super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::ligand::StereoLigand;
use super::molecule::integrity::check_constraint_references;
use super::molecule::{Molecule, MoleculeEntries, MoleculeIntegrityError};
use super::multicenter::{
    reframe_multicenter_bond_spans_with, MulticenterBondForm, MulticenterBondSpans,
};
use super::noncovalent::{
    reframe_noncovalent_bond_spans_with, NoncovalentBondForm, NoncovalentBondSpans,
};
use super::reaction::{normalize_reaction_deltas, Reaction};
use super::remap::MoleculeRemapping;
use super::span::{ConstraintSpan, EntitySpan};
use super::stereo::{
    reframe_stereo_atom_spans_with, reframe_stereo_bond_spans_with, StereoAtomForm,
    StereoAtomSpans, StereoBondForm, StereoBondSpans, StereoKind,
};
use super::traits::{EntityPatch, FrameTransport, Normalize, Reframe};

mod canonicalize;
pub(crate) mod symmetry;

/// The superimposed reaction graph — the reaction's DPO rule span, materialized. Each entity kind
/// has one dense union id space. Entry construction preserves any valid union order; spans derived
/// from a reaction use lhs ids first and append right-only entities. `atoms` and `bonds` are indexed
/// parallel to the graph's nodes and edges.
///
/// Clones share storage until mutation.
///
/// # Semantic properties
///
/// Transforming one clone leaves the other unchanged.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ReactionSpan {
    graph: Graph,
    atoms: Arc<Vec<EntitySpan<AtomForm>>>,
    bonds: Arc<Vec<EntitySpan<BondForm>>>,
    dative_bonds: DativeBondSpans,
    aromatic_systems: AromaticSystemSpans,
    multicenter_bonds: MulticenterBondSpans,
    noncovalent_bonds: NoncovalentBondSpans,
    stereo_atoms: StereoAtomSpans,
    stereo_bonds: StereoBondSpans,
    constraints: Arc<Vec<ConstraintSpan>>,
}

/// Flat, independently assembled constructor input for [`ReactionSpan`]. Each [`EntitySpan`] is
/// present on at least one side by construction; a value absent from both sides has no entry
/// representation. This carrier does not establish reference or projected-molecule integrity;
/// pass it to [`ReactionSpan::try_from_entries`] or [`ReactionSpan::from_entries`] to publish a
/// span. Publication preserves the supplied span variants and side values, including an explicit
/// `Modified` whose sides are semantically equivalent.
#[derive(Clone, Debug, Default)]
pub struct ReactionSpanEntries {
    pub atoms: Vec<EntitySpan<AtomForm>>,
    pub bonds: Vec<(AtomId, AtomId, EntitySpan<BondForm>)>,
    pub dative: Vec<(Vec<AtomId>, AtomId, EntitySpan<DativeBondForm>)>,
    pub aromatic: Vec<(Vec<AtomId>, EntitySpan<AromaticSystemForm>)>,
    pub multicenter: Vec<(Vec<AtomId>, EntitySpan<MulticenterBondForm>)>,
    pub noncovalent: Vec<([AtomId; 2], EntitySpan<NoncovalentBondForm>)>,
    pub stereo_atoms: Vec<(AtomId, Vec<StereoLigand>, EntitySpan<StereoAtomForm>)>,
    pub stereo_bonds: Vec<(BondId, Vec<StereoLigand>, EntitySpan<StereoBondForm>)>,
    pub constraints: Vec<ConstraintSpan>,
}

/// One entity, one participant list, one frame: two kinded sides must agree on the kind. An
/// undetermined side asserts no geometry and so restricts nothing.
fn check_span_stereo_kind(
    entity: Entity,
    lhs: Option<StereoKind>,
    rhs: Option<StereoKind>,
) -> Result<(), ReactionSpanIntegrityError> {
    match (lhs, rhs) {
        (Some(lhs), Some(rhs)) if lhs != rhs => {
            Err(ReactionSpanIntegrityError::StereoKindModified { entity, lhs, rhs })
        }
        _ => Ok(()),
    }
}

/// Failure to construct a reaction span from structurally inconsistent entries.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ReactionSpanIntegrityError {
    #[error("reaction span entries reference unavailable {entity}")]
    InvalidReference { entity: Entity },
    #[error("bond: parallel bonds on atoms {atoms:?}")]
    ParallelBonds { atoms: [AtomId; 2] },
    #[error("reaction span lhs is not a valid molecule representation: {0}")]
    Lhs(MoleculeIntegrityError),
    #[error("reaction span rhs is not a valid molecule representation: {0}")]
    Rhs(MoleculeIntegrityError),
    #[error("{entity}: modified sides assert different stereo kinds, {lhs:?} and {rhs:?}")]
    StereoKindModified {
        entity: Entity,
        lhs: StereoKind,
        rhs: StereoKind,
    },
    #[error("constraint spans give {constraint:?} more than one state")]
    ConflictingConstraintSpans { constraint: Constraint },
}

impl ReactionSpan {
    /// Construct a reaction span from entries, asserting union-frame and projected-side molecule
    /// integrity while preserving every supplied [`EntitySpan`] variant and side value.
    ///
    /// # Panics
    ///
    /// Panics when a participant, site, ligand, or constraint references an entity absent from the
    /// union frame or from a side on which the referring entry is present, when two union bonds
    /// share the same unordered atom pair, when either projection violates molecule representation
    /// integrity, or when a modified stereo entity changes kind.
    /// Projection failures identify the invalid lhs or rhs. Use [`Self::try_from_entries`] for
    /// independently assembled or untrusted entries.
    pub fn from_entries(entries: ReactionSpanEntries) -> Self {
        Self::try_from_entries(entries)
            .unwrap_or_else(|error| panic!("invalid reaction span entries: {error}"))
    }

    /// Construct a reaction span after checking union-frame and projected-side molecule integrity,
    /// preserving every supplied [`EntitySpan`] variant and side value. In particular, an explicit
    /// [`EntitySpan::Modified`] is not collapsed when its sides are semantically equivalent.
    ///
    /// # Errors
    ///
    /// Returns [`ReactionSpanIntegrityError::InvalidReference`] when a participant, site, ligand,
    /// or constraint references an entity absent from the union frame, and
    /// [`ReactionSpanIntegrityError::ParallelBonds`] when two union bonds share the same unordered
    /// endpoint pair.
    /// [`ReactionSpanIntegrityError::Lhs`] or [`ReactionSpanIntegrityError::Rhs`] identifies a
    /// projection that violates [`Molecule`] representation integrity, including a repeated stereo
    /// ligand or a stereo frame exceeding the supported degree. A modified stereo entity carrying
    /// different kinds on its two sides returns
    /// [`ReactionSpanIntegrityError::StereoKindModified`]. Chemistry and constraint satisfiability
    /// are not validated.
    pub fn try_from_entries(
        entries: ReactionSpanEntries,
    ) -> Result<Self, ReactionSpanIntegrityError> {
        check_reaction_span_entries(&entries)?;

        let ReactionSpanEntries {
            atoms,
            bonds,
            dative,
            aromatic,
            multicenter,
            noncovalent,
            stereo_atoms,
            stereo_bonds,
            constraints,
        } = entries;
        let edges: Vec<[u32; 2]> = bonds
            .iter()
            .map(|(first, second, _)| [first.0, second.0])
            .collect();
        let graph = match Graph::try_new(atoms.len(), &edges) {
            Ok(graph) => graph,
            Err(GraphError::SelfLoop { .. }) => {
                for side in [Side::Left, Side::Right] {
                    let atom_ids: Vec<AtomId> =
                        projected_ids(atoms.iter().map(|span| entity_side(span, side).is_some()));
                    let side_atom_count = atoms
                        .iter()
                        .filter(|span| entity_side(span, side).is_some())
                        .count();
                    let mut projected_bond_index = 0usize;
                    for &(first, second, ref span) in &bonds {
                        if entity_side(span, side).is_some() {
                            if first == second {
                                let atom = atom_ids[first.index()];
                                let error = if atom.index() >= side_atom_count {
                                    MoleculeIntegrityError::InvalidReference {
                                        entity: Entity::Atom(atom),
                                    }
                                } else {
                                    MoleculeIntegrityError::DuplicateAtom {
                                        entity: Entity::Bond(BondId(projected_bond_index as u32)),
                                        atom,
                                    }
                                };
                                return Err(match side {
                                    Side::Left => ReactionSpanIntegrityError::Lhs(error),
                                    Side::Right => ReactionSpanIntegrityError::Rhs(error),
                                });
                            }
                            projected_bond_index += 1;
                        }
                    }
                }
                unreachable!("every union bond belongs to at least one side")
            }
            Err(GraphError::NodeOutOfBounds { .. } | GraphError::ParallelEdge { .. }) => {
                unreachable!("check_reaction_span_entries validated bond endpoints and uniqueness")
            }
        };
        let bond_values = bonds.into_iter().map(|(_, _, span)| span).collect();
        let dative_bonds = DativeBondSpans::new(dative);
        let aromatic_systems = AromaticSystemSpans::new(aromatic);
        let multicenter_bonds = MulticenterBondSpans::new(multicenter);
        let noncovalent_bonds = NoncovalentBondSpans::new(noncovalent);
        let stereo_atoms = StereoAtomSpans::new(stereo_atoms);
        let stereo_bonds = StereoBondSpans::new(stereo_bonds);

        let span = Self {
            graph,
            atoms: Arc::new(atoms),
            bonds: Arc::new(bond_values),
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
            constraints: Arc::new(constraints),
        };
        span.check_integrity()?;
        Ok(span)
    }

    /// Decompose this reaction span into flat [`ReactionSpanEntries`] in union-frame id order.
    ///
    /// Preserves union-frame entity ordering, supplied [`EntitySpan`] and [`ConstraintSpan`]
    /// variants (including redundant `Modified`), and side values without normalization. Each bond
    /// entry carries its undirected endpoint pair in ascending [`AtomId`] order as stored by the
    /// underlying graph.
    ///
    /// # Semantic properties
    ///
    /// `ReactionSpan::from_entries(span.clone().into_entries()) == span` holds by exact structural
    /// equality.
    pub fn into_entries(self) -> ReactionSpanEntries {
        let Self {
            graph,
            atoms,
            bonds,
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
            constraints,
        } = self;
        let bonds = Arc::unwrap_or_clone(bonds)
            .into_iter()
            .enumerate()
            .map(|(index, span)| {
                let [first, second] = graph.edge_endpoints(EdgeId(index as u32));
                (AtomId(first.0), AtomId(second.0), span)
            })
            .collect();
        ReactionSpanEntries {
            atoms: Arc::unwrap_or_clone(atoms),
            bonds,
            dative: dative_bonds.into_entries(),
            aromatic: aromatic_systems.into_entries(),
            multicenter: multicenter_bonds.into_entries(),
            noncovalent: noncovalent_bonds.into_entries(),
            stereo_atoms: stereo_atoms.into_entries(),
            stereo_bonds: stereo_bonds.into_entries(),
            constraints: Arc::unwrap_or_clone(constraints),
        }
    }

    /// Check the representation invariants required to interpret both sides of this span.
    ///
    /// Union-frame references and bond-endpoint uniqueness are established by checked construction.
    /// This check additionally materializes both projections through the authoritative molecule
    /// integrity contract.
    pub(crate) fn check_integrity(&self) -> Result<(), ReactionSpanIntegrityError> {
        Molecule::try_from_entries(self.project_entries(Side::Left))
            .map_err(ReactionSpanIntegrityError::Lhs)?;
        Molecule::try_from_entries(self.project_entries(Side::Right))
            .map_err(ReactionSpanIntegrityError::Rhs)?;
        self.check_stereo_kind_unchanged()?;
        self.check_constraint_span_states()?;
        Ok(())
    }

    /// Normalized-equal constraints share one span state; two states assert the constraint both
    /// present and absent on one side. A constraint that fails normalization is keyed by its
    /// stored form.
    fn check_constraint_span_states(&self) -> Result<(), ReactionSpanIntegrityError> {
        let mut states = BTreeMap::new();
        for span in self.constraints.iter() {
            let constraint = match span {
                ConstraintSpan::Unchanged(constraint)
                | ConstraintSpan::Added(constraint)
                | ConstraintSpan::Removed(constraint) => constraint,
            };
            let normal_form = constraint
                .clone()
                .normalize()
                .unwrap_or_else(|_| constraint.clone());
            let state = mem::discriminant(span);
            if *states.entry(normal_form).or_insert(state) != state {
                return Err(ReactionSpanIntegrityError::ConflictingConstraintSpans {
                    constraint: constraint.clone(),
                });
            }
        }
        Ok(())
    }

    /// Two determined sides of a preserved stereo entity share one kind. Distinct kinds describe
    /// different stereogenic units even at the same frame degree, so a change uses removal and
    /// addition with different ids. Each side can be valid; the per-side checks above cannot
    /// establish this agreement.
    fn check_stereo_kind_unchanged(&self) -> Result<(), ReactionSpanIntegrityError> {
        for id in self.stereo_atoms.ids() {
            if let EntitySpan::Modified { lhs, rhs } = self.stereo_atoms.attributes(id) {
                check_span_stereo_kind(
                    Entity::StereoAtom(id),
                    lhs.configuration.kind(),
                    rhs.configuration.kind(),
                )?;
            }
        }
        for id in self.stereo_bonds.ids() {
            if let EntitySpan::Modified { lhs, rhs } = self.stereo_bonds.attributes(id) {
                check_span_stereo_kind(
                    Entity::StereoBond(id),
                    lhs.configuration.kind(),
                    rhs.configuration.kind(),
                )?;
            }
        }
        Ok(())
    }

    /// Renumber every union-table entity and reference using the supplied permutations.
    ///
    /// Transports both sides and preserves participant sequences, positional payloads, and values.
    /// Does not normalize, repair, project, or reanchor the span.
    ///
    /// # Panics
    ///
    /// Panics when a component length differs from the corresponding union-table count.
    ///
    /// # Semantic properties
    ///
    /// Identity is exact, inverse permutations recover the original span, and sequential
    /// renumbering agrees with composition of the component permutations.
    pub fn remap(self, remapping: &MoleculeRemapping) -> Self {
        self.try_remap(remapping)
            .expect("reaction-span remapping requires matching entity counts")
    }

    /// Checked form of [`Self::remap`].
    ///
    /// Returns `None` when a component length differs from the corresponding union-table count.
    pub fn try_remap(self, remapping: &MoleculeRemapping) -> Option<Self> {
        let counts_match = [
            (remapping.graph().nodes().len(), self.atoms.len()),
            (remapping.graph().edges().len(), self.bonds.len()),
            (remapping.dative_bonds().len(), self.dative_bonds.count()),
            (
                remapping.aromatic_systems().len(),
                self.aromatic_systems.count(),
            ),
            (
                remapping.multicenter_bonds().len(),
                self.multicenter_bonds.count(),
            ),
            (
                remapping.noncovalent_bonds().len(),
                self.noncovalent_bonds.count(),
            ),
            (remapping.stereo_atoms().len(), self.stereo_atoms.count()),
            (remapping.stereo_bonds().len(), self.stereo_bonds.count()),
        ]
        .into_iter()
        .all(|(mapped, actual)| mapped == actual);
        if !counts_match {
            return None;
        }

        let graph_remapping = remapping.graph();

        let edges = remapping.graph().edges().remap_vec(
            self.graph
                .edge_ids()
                .map(|edge| {
                    let [first, second] = self.graph.edge_endpoints(edge);
                    [
                        graph_remapping.map_node(first).0,
                        graph_remapping.map_node(second).0,
                    ]
                })
                .collect(),
        );

        let dative_bonds = DativeBondSpans::new(
            remapping
                .dative_bonds()
                .remap_vec(self.dative_bonds.remap(graph_remapping).into_entries()),
        );
        let aromatic_systems = AromaticSystemSpans::new(
            remapping
                .aromatic_systems()
                .remap_vec(self.aromatic_systems.remap(graph_remapping).into_entries()),
        );
        let multicenter_bonds = MulticenterBondSpans::new(
            remapping
                .multicenter_bonds()
                .remap_vec(self.multicenter_bonds.remap(graph_remapping).into_entries()),
        );
        let noncovalent_bonds = NoncovalentBondSpans::new(
            remapping
                .noncovalent_bonds()
                .remap_vec(self.noncovalent_bonds.remap(graph_remapping).into_entries()),
        );
        let stereo_atoms = StereoAtomSpans::new(
            remapping
                .stereo_atoms()
                .remap_vec(self.stereo_atoms.remap(graph_remapping).into_entries()),
        );
        let stereo_bonds = StereoBondSpans::new(
            remapping
                .stereo_bonds()
                .remap_vec(self.stereo_bonds.remap(graph_remapping).into_entries()),
        );
        let correspondence = MoleculeCorrespondence::from(remapping);
        let constraints = Arc::unwrap_or_clone(self.constraints)
            .into_iter()
            .map(|span| match span {
                ConstraintSpan::Unchanged(value) => {
                    ConstraintSpan::Unchanged(value.map(&correspondence))
                }
                ConstraintSpan::Added(value) => ConstraintSpan::Added(value.map(&correspondence)),
                ConstraintSpan::Removed(value) => {
                    ConstraintSpan::Removed(value.map(&correspondence))
                }
            })
            .collect();
        let atoms = remapping
            .graph()
            .nodes()
            .remap_vec(Arc::unwrap_or_clone(self.atoms));
        let bonds = remapping
            .graph()
            .edges()
            .remap_vec(Arc::unwrap_or_clone(self.bonds));

        Some(Self {
            graph: Graph::new(atoms.len(), &edges),
            atoms: Arc::new(atoms),
            bonds: Arc::new(bonds),
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
            constraints: Arc::new(constraints),
        })
    }

    /// Complete framed equality under an entity-id remapping from `self` to `other`.
    ///
    /// Returns `false` when a component length differs from `self`'s union-table count or the
    /// remapped span lies outside `other`'s framed-equality class.
    ///
    /// Under identity this is [`Reframe::framed_eq`]. Inverting the permutations reverses the
    /// comparison, and successive remappings compose. For spans whose canonicalizations
    /// succeed, `canonical_eq` holds exactly when some remapping makes this comparison true.
    pub fn framed_eq_under(&self, other: &Self, remapping: &MoleculeRemapping) -> bool {
        self.clone()
            .try_remap(remapping)
            .is_some_and(|remapped| remapped.framed_eq(other))
    }
}

/// Dense R id → union id vector for one entity kind: matched right ids reuse their left partner;
/// right-unmatched ids are appended in ascending order after the left count.
fn union_ids<Id: Copy + Ord + From<usize> + Into<usize>>(
    correspondence: &Correspondence<Id>,
    left_count: usize,
) -> Vec<Id> {
    let right_count = correspondence.right_count();
    let mut ids = vec![Id::from(0); right_count];
    let mut matched = vec![false; right_count];
    for &(left, right) in correspondence.matched_pairs() {
        let index: usize = right.into();
        ids[index] = left;
        matched[index] = true;
    }
    let mut next_id = left_count;
    for (index, &is_matched) in matched.iter().enumerate() {
        if !is_matched {
            ids[index] = Id::from(next_id);
            next_id += 1;
        }
    }
    ids
}

enum AlignmentTarget<'a> {
    Span(&'a mut ReactionSpanEntries),
    Deltas(&'a mut Deltas),
}

fn align_sides(
    lhs: &Molecule,
    rhs: &Molecule,
    correspondence: &MoleculeCorrespondence,
    target: &mut AlignmentTarget<'_>,
) -> Option<()> {
    if !correspondence.is_compatible(lhs, rhs) {
        return None;
    }

    let atoms_corr = correspondence.atoms();
    let bonds_corr = correspondence.bonds();
    let lhs_atom_count = lhs.atoms().count();
    let lhs_bond_count = lhs.bonds().count();
    let atom_union = union_ids(atoms_corr, lhs_atom_count);
    let bond_union = union_ids(bonds_corr, lhs_bond_count);

    // Atoms
    let atom_pairs = atoms_corr.matched_pairs();
    let mut atom_cursor = 0usize;
    if let AlignmentTarget::Span(entries) = target {
        entries
            .atoms
            .reserve(lhs_atom_count + (rhs.atoms().count() - atom_pairs.len()));
    }
    for i in 0..lhs_atom_count {
        let id = AtomId(i as u32);
        let lhs_attr = lhs.atom(id).attributes();
        let rhs_id = atom_pairs.get(atom_cursor).and_then(|&(l, r)| {
            if l == id {
                atom_cursor += 1;
                Some(r)
            } else {
                None
            }
        });
        match rhs_id {
            Some(r) => {
                let rhs_attr = rhs.atom(r).attributes();
                if lhs_attr.normalized_eq(rhs_attr) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.atoms.push(EntitySpan::Unchanged(lhs_attr.clone()));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.atoms.push(EntitySpan::Modified {
                                lhs: lhs_attr.clone(),
                                rhs: rhs_attr.clone(),
                            });
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in AtomDelta::diff(id, lhs_attr, rhs_attr) {
                                deltas.push(Delta::Atom(delta));
                            }
                        }
                    }
                }
            }
            None => match target {
                AlignmentTarget::Span(entries) => {
                    entries.atoms.push(EntitySpan::Removed(lhs_attr.clone()));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::Atom(AtomDelta::Remove {
                        id,
                        attributes: lhs_attr.clone(),
                    }));
                }
            },
        }
    }
    if atom_pairs.len() < atoms_corr.right_count() {
        for (offset, r) in atoms_corr.right_unmatched().into_iter().enumerate() {
            let id = AtomId((lhs_atom_count + offset) as u32);
            let rhs_attr = rhs.atom(r).attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries.atoms.push(EntitySpan::Added(rhs_attr.clone()));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::Atom(AtomDelta::Add {
                        id,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Bonds
    let bond_pairs = bonds_corr.matched_pairs();
    let mut bond_cursor = 0usize;
    if let AlignmentTarget::Span(entries) = target {
        entries
            .bonds
            .reserve(lhs_bond_count + (rhs.bonds().count() - bond_pairs.len()));
    }
    for i in 0..lhs_bond_count {
        let id = BondId(i as u32);
        let [a, b] = lhs.raw_graph().edge_endpoints(EdgeId(i as u32));
        let first = AtomId::from(a);
        let second = AtomId::from(b);
        let lhs_attr = lhs.bond(id).attributes();
        let rhs_id = bond_pairs.get(bond_cursor).and_then(|&(l, r)| {
            if l == id {
                bond_cursor += 1;
                Some(r)
            } else {
                None
            }
        });
        match rhs_id {
            Some(r) => {
                let rhs_attr = rhs.bond(r).attributes();
                if lhs_attr.normalized_eq(rhs_attr) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.bonds.push((
                            first,
                            second,
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.bonds.push((
                                first,
                                second,
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.clone(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in BondDelta::diff(id, lhs_attr, rhs_attr) {
                                deltas.push(Delta::Bond(delta));
                            }
                        }
                    }
                }
            }
            None => match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .bonds
                        .push((first, second, EntitySpan::Removed(lhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::Bond(BondDelta::Remove {
                        id,
                        atoms: [first, second],
                        attributes: lhs_attr.clone(),
                    }));
                }
            },
        }
    }
    if bond_pairs.len() < bonds_corr.right_count() {
        for (offset, r) in bonds_corr.right_unmatched().into_iter().enumerate() {
            let [ra, rb] = rhs.raw_graph().edge_endpoints(EdgeId(r.index() as u32));
            let a = atom_union[ra.index()];
            let b = atom_union[rb.index()];
            let (first, second) = if a <= b { (a, b) } else { (b, a) };
            if first != second
                && first.index() < lhs_atom_count
                && second.index() < lhs_atom_count
                && lhs.bonds().of(first, second).is_some()
            {
                return None;
            }
            let id = BondId((lhs_bond_count + offset) as u32);
            let rhs_attr = rhs.bond(r).attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .bonds
                        .push((first, second, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::Bond(BondDelta::Add {
                        id,
                        atoms: [first, second],
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Dative bonds
    let dative_corr = correspondence.dative_bonds();
    let dative_pairs = dative_corr.matched_pairs();
    let mut dative_cursor = 0usize;
    let lhs_dative_count = lhs.dative_bonds().count();
    for view in lhs.dative_bonds().iter() {
        let id = view.id();
        let lhs_attr = view.attributes();
        let rhs_id = dative_pairs.get(dative_cursor).and_then(|&(l, r)| {
            if l == id {
                dative_cursor += 1;
                Some(r)
            } else {
                None
            }
        });
        match rhs_id {
            Some(r) => {
                let rhs_attr = rhs.dative_bond(r).attributes();
                if lhs_attr.normalized_eq(rhs_attr) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.dative.push((
                            view.donor_ids().collect(),
                            view.acceptor_id(),
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.dative.push((
                                view.donor_ids().collect(),
                                view.acceptor_id(),
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.clone(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in DativeBondDelta::diff(id, lhs_attr, rhs_attr) {
                                deltas.push(Delta::DativeBond(delta));
                            }
                        }
                    }
                }
            }
            None => {
                let donors = view.donor_ids().collect();
                let acceptor = view.acceptor_id();
                match target {
                    AlignmentTarget::Span(entries) => {
                        entries.dative.push((
                            donors,
                            acceptor,
                            EntitySpan::Removed(lhs_attr.clone()),
                        ));
                    }
                    AlignmentTarget::Deltas(deltas) => {
                        deltas.push(Delta::DativeBond(DativeBondDelta::Remove {
                            id,
                            donors,
                            acceptor,
                            attributes: lhs_attr.clone(),
                        }));
                    }
                }
            }
        }
    }
    if dative_pairs.len() < dative_corr.right_count() {
        for (offset, r) in dative_corr.right_unmatched().into_iter().enumerate() {
            let id = DativeBondId((lhs_dative_count + offset) as u32);
            let view = rhs.dative_bond(r);
            let acceptor = atom_union[view.acceptor_id().index()];
            let donors: Vec<AtomId> = view.donor_ids().map(|a| atom_union[a.index()]).collect();
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .dative
                        .push((donors, acceptor, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::DativeBond(DativeBondDelta::Add {
                        id,
                        donors,
                        acceptor,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Aromatic systems
    let aromatic_corr = correspondence.aromatic_systems();
    let aromatic_pairs = aromatic_corr.matched_pairs();
    let mut aromatic_cursor = 0usize;
    let lhs_aromatic_count = lhs.aromatic_systems().count();
    for view in lhs.aromatic_systems().iter() {
        let id = view.id();
        let lhs_attr = view.attributes();
        let rhs_id = aromatic_pairs.get(aromatic_cursor).and_then(|&(l, r)| {
            if l == id {
                aromatic_cursor += 1;
                Some(r)
            } else {
                None
            }
        });
        match rhs_id {
            Some(r) => {
                let rhs_view = rhs.aromatic_system(r);
                let rhs_attr: Cow<'_, AromaticSystemForm> = if view
                    .atom_ids()
                    .eq(rhs_view.atom_ids().map(|a| atom_union[a.index()]))
                {
                    Cow::Borrowed(rhs_view.attributes())
                } else {
                    let lhs_frame: Vec<AtomId> = view.atom_ids().collect();
                    let rhs_frame: Vec<AtomId> =
                        rhs_view.atom_ids().map(|a| atom_union[a.index()]).collect();
                    let action = DynPermutation::between(&rhs_frame, &lhs_frame)?;
                    Cow::Owned(rhs_view.attributes().clone().reframe_by(&action)?)
                };
                if lhs_attr.normalized_eq(rhs_attr.as_ref()) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.aromatic.push((
                            view.atom_ids().collect(),
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.aromatic.push((
                                view.atom_ids().collect(),
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.into_owned(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in AromaticSystemDelta::diff(id, lhs_attr, rhs_attr.as_ref())
                            {
                                deltas.push(Delta::AromaticSystem(delta));
                            }
                        }
                    }
                }
            }
            None => {
                let atoms = view.atom_ids().collect();
                match target {
                    AlignmentTarget::Span(entries) => {
                        entries
                            .aromatic
                            .push((atoms, EntitySpan::Removed(lhs_attr.clone())));
                    }
                    AlignmentTarget::Deltas(deltas) => {
                        deltas.push(Delta::AromaticSystem(AromaticSystemDelta::Remove {
                            id,
                            atoms,
                            attributes: lhs_attr.clone(),
                        }));
                    }
                }
            }
        }
    }
    if aromatic_pairs.len() < aromatic_corr.right_count() {
        for (offset, r) in aromatic_corr.right_unmatched().into_iter().enumerate() {
            let id = AromaticSystemId((lhs_aromatic_count + offset) as u32);
            let view = rhs.aromatic_system(r);
            let atoms: Vec<AtomId> = view.atom_ids().map(|a| atom_union[a.index()]).collect();
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .aromatic
                        .push((atoms, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::AromaticSystem(AromaticSystemDelta::Add {
                        id,
                        atoms,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Multicenter bonds
    let multicenter_corr = correspondence.multicenter_bonds();
    let multicenter_pairs = multicenter_corr.matched_pairs();
    let mut multicenter_cursor = 0usize;
    let lhs_multicenter_count = lhs.multicenter_bonds().count();
    for view in lhs.multicenter_bonds().iter() {
        let id = view.id();
        let lhs_attr = view.attributes();
        let rhs_id = multicenter_pairs
            .get(multicenter_cursor)
            .and_then(|&(l, r)| {
                if l == id {
                    multicenter_cursor += 1;
                    Some(r)
                } else {
                    None
                }
            });
        match rhs_id {
            Some(r) => {
                let rhs_view = rhs.multicenter_bond(r);
                let rhs_attr: Cow<'_, MulticenterBondForm> = if view
                    .atom_ids()
                    .eq(rhs_view.atom_ids().map(|a| atom_union[a.index()]))
                {
                    Cow::Borrowed(rhs_view.attributes())
                } else {
                    let lhs_frame: Vec<AtomId> = view.atom_ids().collect();
                    let rhs_frame: Vec<AtomId> =
                        rhs_view.atom_ids().map(|a| atom_union[a.index()]).collect();
                    let action = DynPermutation::between(&rhs_frame, &lhs_frame)?;
                    Cow::Owned(rhs_view.attributes().clone().reframe_by(&action)?)
                };
                if lhs_attr.normalized_eq(rhs_attr.as_ref()) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.multicenter.push((
                            view.atom_ids().collect(),
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.multicenter.push((
                                view.atom_ids().collect(),
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.into_owned(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in MulticenterBondDelta::diff(id, lhs_attr, rhs_attr.as_ref())
                            {
                                deltas.push(Delta::MulticenterBond(delta));
                            }
                        }
                    }
                }
            }
            None => {
                let atoms = view.atom_ids().collect();
                match target {
                    AlignmentTarget::Span(entries) => {
                        entries
                            .multicenter
                            .push((atoms, EntitySpan::Removed(lhs_attr.clone())));
                    }
                    AlignmentTarget::Deltas(deltas) => {
                        deltas.push(Delta::MulticenterBond(MulticenterBondDelta::Remove {
                            id,
                            atoms,
                            attributes: lhs_attr.clone(),
                        }));
                    }
                }
            }
        }
    }
    if multicenter_pairs.len() < multicenter_corr.right_count() {
        for (offset, r) in multicenter_corr.right_unmatched().into_iter().enumerate() {
            let id = MulticenterBondId((lhs_multicenter_count + offset) as u32);
            let view = rhs.multicenter_bond(r);
            let atoms: Vec<AtomId> = view.atom_ids().map(|a| atom_union[a.index()]).collect();
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .multicenter
                        .push((atoms, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::MulticenterBond(MulticenterBondDelta::Add {
                        id,
                        atoms,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Noncovalent bonds
    let noncovalent_corr = correspondence.noncovalent_bonds();
    let noncovalent_pairs = noncovalent_corr.matched_pairs();
    let mut noncovalent_cursor = 0usize;
    let lhs_noncovalent_count = lhs.noncovalent_bonds().count();
    for view in lhs.noncovalent_bonds().iter() {
        let id = view.id();
        let atoms = view.atom_ids();
        let lhs_attr = view.attributes();
        let rhs_id = noncovalent_pairs
            .get(noncovalent_cursor)
            .and_then(|&(l, r)| {
                if l == id {
                    noncovalent_cursor += 1;
                    Some(r)
                } else {
                    None
                }
            });
        match rhs_id {
            Some(r) => {
                let rhs_attr = rhs.noncovalent_bond(r).attributes();
                if lhs_attr.normalized_eq(rhs_attr) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries
                            .noncovalent
                            .push((atoms, EntitySpan::Unchanged(lhs_attr.clone())));
                    }
                } else {
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.noncovalent.push((
                                atoms,
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.clone(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in NoncovalentBondDelta::diff(id, lhs_attr, rhs_attr) {
                                deltas.push(Delta::NoncovalentBond(delta));
                            }
                        }
                    }
                }
            }
            None => match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .noncovalent
                        .push((atoms, EntitySpan::Removed(lhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::NoncovalentBond(NoncovalentBondDelta::Remove {
                        id,
                        atoms,
                        attributes: lhs_attr.clone(),
                    }));
                }
            },
        }
    }
    if noncovalent_pairs.len() < noncovalent_corr.right_count() {
        for (offset, r) in noncovalent_corr.right_unmatched().into_iter().enumerate() {
            let id = NoncovalentBondId((lhs_noncovalent_count + offset) as u32);
            let view = rhs.noncovalent_bond(r);
            let [first, second] = view.atom_ids();
            let atoms = [atom_union[first.index()], atom_union[second.index()]];
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .noncovalent
                        .push((atoms, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::NoncovalentBond(NoncovalentBondDelta::Add {
                        id,
                        atoms,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Stereo atoms
    let stereo_atom_corr = correspondence.stereo_atoms();
    let stereo_atom_pairs = stereo_atom_corr.matched_pairs();
    let mut stereo_atom_cursor = 0usize;
    let lhs_stereo_atom_count = lhs.stereo_atoms().count();
    for view in lhs.stereo_atoms().iter() {
        let id = view.id();
        let lhs_frame = view.ligand_ids();
        let lhs_attr = view.attributes();
        let rhs_id = stereo_atom_pairs
            .get(stereo_atom_cursor)
            .and_then(|&(l, r)| {
                if l == id {
                    stereo_atom_cursor += 1;
                    Some(r)
                } else {
                    None
                }
            });
        match rhs_id {
            Some(r) => {
                let rhs_view = rhs.stereo_atom(r);
                let rhs_ligands = rhs_view.ligand_ids();
                let same_frame = lhs_frame.len() == rhs_ligands.len()
                    && lhs_frame.iter().zip(rhs_ligands).all(|(l, r)| {
                        l.kind == r.kind && l.atom_id == atom_union[r.atom_id.index()]
                    });
                let rhs_attr: Cow<'_, StereoAtomForm> = if same_frame {
                    Cow::Borrowed(rhs_view.attributes())
                } else {
                    let rhs_frame: Vec<StereoLigand> = rhs_ligands
                        .iter()
                        .map(|l| StereoLigand::new(atom_union[l.atom_id.index()], l.kind))
                        .collect();
                    let action = Permutation::between(&rhs_frame, lhs_frame)?;
                    Cow::Owned(rhs_view.attributes().clone().reframe_by(&action)?)
                };
                if lhs_attr.normalized_eq(rhs_attr.as_ref()) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.stereo_atoms.push((
                            view.site_id(),
                            lhs_frame.to_vec(),
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    check_span_stereo_kind(
                        Entity::StereoAtom(id),
                        lhs_attr.configuration.kind(),
                        rhs_attr.configuration.kind(),
                    )
                    .ok()?;
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.stereo_atoms.push((
                                view.site_id(),
                                lhs_frame.to_vec(),
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.into_owned(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in StereoAtomDelta::diff(id, lhs_attr, rhs_attr.as_ref()) {
                                deltas.push(Delta::StereoAtom(delta));
                            }
                        }
                    }
                }
            }
            None => match target {
                AlignmentTarget::Span(entries) => {
                    entries.stereo_atoms.push((
                        view.site_id(),
                        lhs_frame.to_vec(),
                        EntitySpan::Removed(lhs_attr.clone()),
                    ));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::StereoAtom(StereoAtomDelta::Remove {
                        id,
                        site: view.site_id(),
                        ligands: lhs_frame.to_vec(),
                        attributes: lhs_attr.clone(),
                    }));
                }
            },
        }
    }
    if stereo_atom_pairs.len() < stereo_atom_corr.right_count() {
        for (offset, r) in stereo_atom_corr.right_unmatched().into_iter().enumerate() {
            let id = StereoAtomId((lhs_stereo_atom_count + offset) as u32);
            let view = rhs.stereo_atom(r);
            let site = atom_union[view.site_id().index()];
            let ligands: Vec<StereoLigand> = view
                .ligand_ids()
                .iter()
                .map(|l| StereoLigand::new(atom_union[l.atom_id.index()], l.kind))
                .collect();
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .stereo_atoms
                        .push((site, ligands, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::StereoAtom(StereoAtomDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Stereo bonds
    let stereo_bond_corr = correspondence.stereo_bonds();
    let stereo_bond_pairs = stereo_bond_corr.matched_pairs();
    let mut stereo_bond_cursor = 0usize;
    let lhs_stereo_bond_count = lhs.stereo_bonds().count();
    for view in lhs.stereo_bonds().iter() {
        let id = view.id();
        let lhs_frame = view.ligand_ids();
        let lhs_attr = view.attributes();
        let rhs_id = stereo_bond_pairs
            .get(stereo_bond_cursor)
            .and_then(|&(l, r)| {
                if l == id {
                    stereo_bond_cursor += 1;
                    Some(r)
                } else {
                    None
                }
            });
        match rhs_id {
            Some(r) => {
                let rhs_view = rhs.stereo_bond(r);
                let rhs_ligands = rhs_view.ligand_ids();
                let same_frame = lhs_frame.len() == rhs_ligands.len()
                    && lhs_frame.iter().zip(rhs_ligands).all(|(l, r)| {
                        l.kind == r.kind && l.atom_id == atom_union[r.atom_id.index()]
                    });
                let rhs_attr: Cow<'_, StereoBondForm> = if same_frame {
                    Cow::Borrowed(rhs_view.attributes())
                } else {
                    let rhs_frame: Vec<StereoLigand> = rhs_ligands
                        .iter()
                        .map(|l| StereoLigand::new(atom_union[l.atom_id.index()], l.kind))
                        .collect();
                    let action = Permutation::between(&rhs_frame, lhs_frame)?;
                    Cow::Owned(rhs_view.attributes().clone().reframe_by(&action)?)
                };
                if lhs_attr.normalized_eq(rhs_attr.as_ref()) {
                    if let AlignmentTarget::Span(entries) = target {
                        entries.stereo_bonds.push((
                            view.site_id(),
                            lhs_frame.to_vec(),
                            EntitySpan::Unchanged(lhs_attr.clone()),
                        ));
                    }
                } else {
                    check_span_stereo_kind(
                        Entity::StereoBond(id),
                        lhs_attr.configuration.kind(),
                        rhs_attr.configuration.kind(),
                    )
                    .ok()?;
                    match target {
                        AlignmentTarget::Span(entries) => {
                            entries.stereo_bonds.push((
                                view.site_id(),
                                lhs_frame.to_vec(),
                                EntitySpan::Modified {
                                    lhs: lhs_attr.clone(),
                                    rhs: rhs_attr.into_owned(),
                                },
                            ));
                        }
                        AlignmentTarget::Deltas(deltas) => {
                            for delta in StereoBondDelta::diff(id, lhs_attr, rhs_attr.as_ref()) {
                                deltas.push(Delta::StereoBond(delta));
                            }
                        }
                    }
                }
            }
            None => match target {
                AlignmentTarget::Span(entries) => {
                    entries.stereo_bonds.push((
                        view.site_id(),
                        lhs_frame.to_vec(),
                        EntitySpan::Removed(lhs_attr.clone()),
                    ));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::StereoBond(StereoBondDelta::Remove {
                        id,
                        site: view.site_id(),
                        ligands: lhs_frame.to_vec(),
                        attributes: lhs_attr.clone(),
                    }));
                }
            },
        }
    }
    if stereo_bond_pairs.len() < stereo_bond_corr.right_count() {
        for (offset, r) in stereo_bond_corr.right_unmatched().into_iter().enumerate() {
            let id = StereoBondId((lhs_stereo_bond_count + offset) as u32);
            let view = rhs.stereo_bond(r);
            let site = bond_union[view.site_id().index()];
            let ligands: Vec<StereoLigand> = view
                .ligand_ids()
                .iter()
                .map(|l| StereoLigand::new(atom_union[l.atom_id.index()], l.kind))
                .collect();
            let rhs_attr = view.attributes();
            match target {
                AlignmentTarget::Span(entries) => {
                    entries
                        .stereo_bonds
                        .push((site, ligands, EntitySpan::Added(rhs_attr.clone())));
                }
                AlignmentTarget::Deltas(deltas) => {
                    deltas.push(Delta::StereoBond(StereoBondDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes: rhs_attr.clone(),
                    }));
                }
            }
        }
    }

    // Molecule constraints
    if !lhs.raw_constraints().is_empty() || !rhs.raw_constraints().is_empty() {
        let lhs_constraints: BTreeSet<Constraint> = lhs
            .constraints()
            .iter()
            .cloned()
            .map(Normalize::normalize)
            .collect::<Result<_, _>>()
            .ok()?;
        let rhs_constraints: BTreeSet<Constraint> = if rhs.raw_constraints().is_empty() {
            BTreeSet::new()
        } else {
            let union_correspondence = MoleculeCorrespondence::new(
                Correspondence::from_images(
                    &atom_union,
                    lhs_atom_count + (atoms_corr.right_count() - atom_pairs.len()),
                ),
                Correspondence::from_images(
                    &bond_union,
                    lhs_bond_count + (bonds_corr.right_count() - bond_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(dative_corr, lhs_dative_count),
                    lhs_dative_count + (dative_corr.right_count() - dative_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(aromatic_corr, lhs_aromatic_count),
                    lhs_aromatic_count + (aromatic_corr.right_count() - aromatic_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(multicenter_corr, lhs_multicenter_count),
                    lhs_multicenter_count
                        + (multicenter_corr.right_count() - multicenter_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(noncovalent_corr, lhs_noncovalent_count),
                    lhs_noncovalent_count
                        + (noncovalent_corr.right_count() - noncovalent_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(stereo_atom_corr, lhs_stereo_atom_count),
                    lhs_stereo_atom_count
                        + (stereo_atom_corr.right_count() - stereo_atom_pairs.len()),
                ),
                Correspondence::from_images(
                    &union_ids(stereo_bond_corr, lhs_stereo_bond_count),
                    lhs_stereo_bond_count
                        + (stereo_bond_corr.right_count() - stereo_bond_pairs.len()),
                ),
            );
            rhs.constraints()
                .iter()
                .cloned()
                .map(|c| c.map(&union_correspondence))
                .map(Normalize::normalize)
                .collect::<Result<_, _>>()
                .ok()?
        };
        for constraint in lhs_constraints.union(&rhs_constraints) {
            match (
                lhs_constraints.contains(constraint),
                rhs_constraints.contains(constraint),
            ) {
                (true, true) => {
                    if let AlignmentTarget::Span(entries) = target {
                        entries
                            .constraints
                            .push(ConstraintSpan::Unchanged(constraint.clone()));
                    }
                }
                (true, false) => match target {
                    AlignmentTarget::Span(entries) => {
                        entries
                            .constraints
                            .push(ConstraintSpan::Removed(constraint.clone()));
                    }
                    AlignmentTarget::Deltas(deltas) => {
                        deltas.push(Delta::Constraint(ConstraintDelta::Remove(
                            constraint.clone(),
                        )));
                    }
                },
                (false, true) => match target {
                    AlignmentTarget::Span(entries) => {
                        entries
                            .constraints
                            .push(ConstraintSpan::Added(constraint.clone()));
                    }
                    AlignmentTarget::Deltas(deltas) => {
                        deltas.push(Delta::Constraint(ConstraintDelta::Add(constraint.clone())));
                    }
                },
                (false, false) => unreachable!("union elements come from lhs or rhs"),
            }
        }
    }

    Some(())
}

/// Recover one entity-kind correspondence from its span column (union order): each `Unchanged`/`Modified`
/// pairs the running left/right ids, `Removed` advances only left, `Added` only right.
fn recover_correspondence<'a, Id, T: 'a>(
    column: impl Iterator<Item = &'a EntitySpan<T>>,
) -> Correspondence<Id>
where
    Id: Copy + Ord + From<usize>,
{
    let mut matched_pairs = Vec::new();
    let (mut left, mut right) = (0usize, 0usize);
    for span in column {
        match span {
            EntitySpan::Unchanged(_) | EntitySpan::Modified { .. } => {
                matched_pairs.push((Id::from(left), Id::from(right)));
                left += 1;
                right += 1;
            }
            EntitySpan::Removed(_) => left += 1,
            EntitySpan::Added(_) => right += 1,
        }
    }
    Correspondence::new(matched_pairs, left, right)
        .unwrap_or_else(|_| panic!("recovered entity spans preserve partial-bijection invariants"))
}

impl Molecule {
    /// The deltas transforming `self` (`L`) into `rhs` (`R`) under the per-entity correspondence
    /// `correspondence`, matching `ReactionSpan::superimpose(self, rhs, correspondence)` lowered to
    /// its operational reaction. Returns `None` when the correspondence is not compatible with the
    /// supplied molecules or the aligned sides do not form a valid span.
    ///
    /// # Semantic properties
    ///
    /// Applying a returned delta collection to `self` reconstructs `rhs` in the lhs-anchored
    /// reaction frame: preserved entities retain their lhs ids and rhs-only entities are appended.
    /// The result is equivalent to `rhs` under the induced total correspondence, but need not be
    /// structurally equal when the supplied correspondence changes entity order.
    pub fn difference_to(
        &self,
        rhs: &Molecule,
        correspondence: &MoleculeCorrespondence,
    ) -> Option<Deltas> {
        let mut deltas = Deltas::new();
        align_sides(
            self,
            rhs,
            correspondence,
            &mut AlignmentTarget::Deltas(&mut deltas),
        )?;
        Some(deltas)
    }
}

fn contains_entry(entries: &ReactionSpanEntries, entity: Entity) -> bool {
    match entity {
        Entity::Atom(id) => id.index() < entries.atoms.len(),
        Entity::Bond(id) => id.index() < entries.bonds.len(),
        Entity::DativeBond(id) => id.index() < entries.dative.len(),
        Entity::AromaticSystem(id) => id.index() < entries.aromatic.len(),
        Entity::MulticenterBond(id) => id.index() < entries.multicenter.len(),
        Entity::NoncovalentBond(id) => id.index() < entries.noncovalent.len(),
        Entity::StereoAtom(id) => id.index() < entries.stereo_atoms.len(),
        Entity::StereoBond(id) => id.index() < entries.stereo_bonds.len(),
    }
}

fn check_reaction_span_entries(
    entries: &ReactionSpanEntries,
) -> Result<(), ReactionSpanIntegrityError> {
    let check_reference = |entity| {
        contains_entry(entries, entity)
            .then_some(())
            .ok_or(ReactionSpanIntegrityError::InvalidReference { entity })
    };

    for (first, second, _) in &entries.bonds {
        check_reference(Entity::Atom(*first))?;
        check_reference(Entity::Atom(*second))?;
    }
    for (donors, acceptor, _) in &entries.dative {
        check_reference(Entity::Atom(*acceptor))?;
        for &donor in donors {
            check_reference(Entity::Atom(donor))?;
        }
    }
    for (atoms, _) in &entries.aromatic {
        for &atom in atoms {
            check_reference(Entity::Atom(atom))?;
        }
    }
    for (atoms, _) in &entries.multicenter {
        for &atom in atoms {
            check_reference(Entity::Atom(atom))?;
        }
    }
    for (atoms, _) in &entries.noncovalent {
        for &atom in atoms {
            check_reference(Entity::Atom(atom))?;
        }
    }
    for (site, ligands, _) in &entries.stereo_atoms {
        check_reference(Entity::Atom(*site))?;
        for ligand in ligands {
            check_reference(Entity::Atom(ligand.atom_id))?;
        }
    }
    for (site, ligands, _) in &entries.stereo_bonds {
        check_reference(Entity::Bond(*site))?;
        for ligand in ligands {
            check_reference(Entity::Atom(ligand.atom_id))?;
        }
    }

    let contains = |entity| contains_entry(entries, entity);
    for span in &entries.constraints {
        for constraint in [span.lhs(), span.rhs()].into_iter().flatten() {
            check_constraint_references(constraint, &contains)
                .map_err(|entity| ReactionSpanIntegrityError::InvalidReference { entity })?;
        }
    }

    let mut bond_pairs = HashSet::with_capacity(entries.bonds.len());
    for &(first, second, _) in &entries.bonds {
        if first == second {
            continue;
        }
        let atoms = if first <= second {
            [first, second]
        } else {
            [second, first]
        };
        if !bond_pairs.insert(atoms) {
            return Err(ReactionSpanIntegrityError::ParallelBonds { atoms });
        }
    }
    Ok(())
}

/// Map every union id into one projected id space. Present entities occupy the valid dense prefix;
/// absent entities follow it, so a surviving reference to one is retained but rejected by the
/// molecule-entry validator.
fn projected_ids<Id>(presence: impl IntoIterator<Item = bool>) -> Vec<Id>
where
    Id: From<usize>,
{
    let presence: Vec<bool> = presence.into_iter().collect();
    let mut next_present = 0;
    let mut next_absent = presence.iter().filter(|&&present| present).count();
    presence
        .into_iter()
        .map(|present| {
            let projected = if present {
                let id = next_present;
                next_present += 1;
                id
            } else {
                let id = next_absent;
                next_absent += 1;
                id
            };
            Id::from(projected)
        })
        .collect()
}

#[allow(clippy::type_complexity)]
impl ReactionSpan {
    /// Superimpose two molecules over their correspondence into the reaction span. Matched entities
    /// become `Unchanged(lhs)` when their values are semantically equivalent and `Modified`
    /// otherwise; entities unmatched on the lhs become `Removed`, those unmatched on the rhs
    /// `Added`. Lhs-anchored: lhs ids kept, right-unmatched entities appended, rhs participants and
    /// constraints remapped into that union frame. Returns `None` when any correspondence component
    /// declares counts different from the supplied molecules or a matched bond, overlay, or stereo
    /// entity has incompatible incidence under the atom correspondence, and when the resulting span fails its
    /// representation-integrity contract — such as a matched pair of stereo entities asserting
    /// different stereo kinds, or an unmatched bond pair on matched endpoints producing parallel
    /// union bonds. A compatible correspondence may leave otherwise matchable overlays unmatched;
    /// they are represented as removals and additions.
    ///
    /// # Semantic properties
    ///
    /// For a compatible correspondence, the lhs projection has the same structural entities as
    /// `lhs` and canonically equal constraint-set semantics. The rhs
    /// projection is `rhs` reindexed into the lhs-anchored reaction frame: preserved entities retain
    /// lhs ids and rhs-only entities are appended. It is equivalent to `rhs` under the induced total
    /// correspondence, but need not be structurally equal when matched pairs cross entity order.
    /// The correspondence recovered from the span relates these normalized projections and
    /// therefore need not equal the source correspondence.
    pub fn superimpose(
        lhs: &Molecule,
        rhs: &Molecule,
        correspondence: &MoleculeCorrespondence,
    ) -> Option<ReactionSpan> {
        let mut entries = ReactionSpanEntries::default();
        align_sides(
            lhs,
            rhs,
            correspondence,
            &mut AlignmentTarget::Span(&mut entries),
        )?;
        ReactionSpan::try_from_entries(entries).ok()
    }

    /// Recover the per-entity-kind correspondence between the two side projections, forgetting the
    /// values. Superimposing those projections with the recovered correspondence preserves their
    /// semantics but may standardize a redundant `Modified` entry to `Unchanged`. A source
    /// correspondence used to construct the span is not retained when it assigns a different rhs
    /// entity order.
    pub fn correspondence(&self) -> MoleculeCorrespondence {
        MoleculeCorrespondence::new(
            recover_correspondence(self.atoms.iter()),
            recover_correspondence(self.bonds.iter()),
            recover_correspondence(
                self.dative_bonds
                    .ids()
                    .map(|r| self.dative_bonds.attributes(r)),
            ),
            recover_correspondence(
                self.aromatic_systems
                    .ids()
                    .map(|r| self.aromatic_systems.attributes(r)),
            ),
            recover_correspondence(
                self.multicenter_bonds
                    .ids()
                    .map(|r| self.multicenter_bonds.attributes(r)),
            ),
            recover_correspondence(
                self.noncovalent_bonds
                    .ids()
                    .map(|r| self.noncovalent_bonds.attributes(r)),
            ),
            recover_correspondence(
                self.stereo_atoms
                    .ids()
                    .map(|r| self.stereo_atoms.attributes(r)),
            ),
            recover_correspondence(
                self.stereo_bonds
                    .ids()
                    .map(|r| self.stereo_bonds.attributes(r)),
            ),
        )
    }

    pub fn graph(&self) -> &Graph {
        &self.graph
    }

    pub fn atoms(&self) -> &[EntitySpan<AtomForm>] {
        &self.atoms
    }

    pub fn bonds(&self) -> &[EntitySpan<BondForm>] {
        &self.bonds
    }

    /// Dative-bond entities in union-frame id order.
    pub fn dative_bonds(&self) -> &DativeBondSpans {
        &self.dative_bonds
    }

    /// Aromatic-system entities in union-frame id order.
    pub fn aromatic_systems(&self) -> &AromaticSystemSpans {
        &self.aromatic_systems
    }

    /// Multicenter-bond entities in union-frame id order.
    pub fn multicenter_bonds(&self) -> &MulticenterBondSpans {
        &self.multicenter_bonds
    }

    /// Noncovalent-bond entities in union-frame id order.
    pub fn noncovalent_bonds(&self) -> &NoncovalentBondSpans {
        &self.noncovalent_bonds
    }

    /// Stereo-atom entities in union-frame id order.
    pub fn stereo_atoms(&self) -> &StereoAtomSpans {
        &self.stereo_atoms
    }

    /// Stereo-bond entities in union-frame id order.
    pub fn stereo_bonds(&self) -> &StereoBondSpans {
        &self.stereo_bonds
    }

    pub fn constraints(&self) -> &[ConstraintSpan] {
        &self.constraints
    }

    /// Number of entities of each kind in the union frame, indexed by `EntityKind as usize`.
    pub fn entity_counts(&self) -> [usize; EntityKind::COUNT] {
        [
            self.atoms.len(),
            self.bonds.len(),
            self.dative_bonds.count(),
            self.aromatic_systems.count(),
            self.multicenter_bonds.count(),
            self.noncovalent_bonds.count(),
            self.stereo_atoms.count(),
            self.stereo_bonds.count(),
        ]
    }

    /// Swap the lhs (`L`) and rhs (`R`) sides of this span within its union frame.
    ///
    /// Preserves union-frame entity ids, entity ordering, and redundant `Modified` variants without
    /// re-anchoring to `rhs` (unlike [`Reaction::reverse`], which compacts and re-anchors to the
    /// product).
    ///
    /// # Semantic properties
    ///
    /// Exact involution: `span.clone().reverse().reverse() == span`. For `reversed =
    /// span.clone().reverse()`, `reversed.lhs() == span.rhs()`, `reversed.rhs() == span.lhs()`,
    /// `reversed.correspondence() == span.correspondence().reverse()`, and
    /// `reversed.entity_counts() == span.entity_counts()`.
    pub fn reverse(self) -> Self {
        let Self {
            graph,
            atoms,
            bonds,
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
            constraints,
        } = self;

        let dative_bonds = dative_bonds
            .into_entries()
            .into_iter()
            .map(|(donors, acceptor, span)| (donors, acceptor, span.reverse()))
            .collect();
        let aromatic_systems = aromatic_systems
            .into_entries()
            .into_iter()
            .map(|(atoms, span)| (atoms, span.reverse()))
            .collect();
        let multicenter_bonds = multicenter_bonds
            .into_entries()
            .into_iter()
            .map(|(atoms, span)| (atoms, span.reverse()))
            .collect();
        let noncovalent_bonds = noncovalent_bonds
            .into_entries()
            .into_iter()
            .map(|(atoms, span)| (atoms, span.reverse()))
            .collect();
        let stereo_atoms = stereo_atoms
            .into_entries()
            .into_iter()
            .map(|(site, ligands, span)| (site, ligands, span.reverse()))
            .collect();
        let stereo_bonds = stereo_bonds
            .into_entries()
            .into_iter()
            .map(|(site, ligands, span)| (site, ligands, span.reverse()))
            .collect();

        Self {
            graph,
            atoms: Arc::new(
                Arc::unwrap_or_clone(atoms)
                    .into_iter()
                    .map(EntitySpan::reverse)
                    .collect(),
            ),
            bonds: Arc::new(
                Arc::unwrap_or_clone(bonds)
                    .into_iter()
                    .map(EntitySpan::reverse)
                    .collect(),
            ),
            dative_bonds: DativeBondSpans::new(dative_bonds),
            aromatic_systems: AromaticSystemSpans::new(aromatic_systems),
            multicenter_bonds: MulticenterBondSpans::new(multicenter_bonds),
            noncovalent_bonds: NoncovalentBondSpans::new(noncovalent_bonds),
            stereo_atoms: StereoAtomSpans::new(stereo_atoms),
            stereo_bonds: StereoBondSpans::new(stereo_bonds),
            constraints: Arc::new(
                Arc::unwrap_or_clone(constraints)
                    .into_iter()
                    .map(ConstraintSpan::reverse)
                    .collect(),
            ),
        }
    }

    /// The left-hand molecule: every entity present on the left, in a compacted id space (created
    /// entities dropped).
    pub fn lhs(&self) -> Molecule {
        self.project(Side::Left)
    }

    /// The right-hand molecule: every entity present on the right, in a compacted id space (deleted
    /// entities dropped).
    pub fn rhs(&self) -> Molecule {
        self.project(Side::Right)
    }

    /// Recover the operational `Reaction` from the span — the inverse of
    /// `Reaction::to_reaction_span`, up to delta normal form. The reaction's `lhs` is `self.lhs()`,
    /// whose ids follow the order of lhs-present entries in this span. Each entity's `EntitySpan`
    /// yields its delta, a `Modified` one via a form difference of its left/right values.
    ///
    /// # Semantic properties
    ///
    /// Converting the result back to a span and then to a reaction is idempotent by exact
    /// structural equality. Converting the returned reaction back to a span reproduces `self`
    /// exactly when `self` is lhs anchored, uses canonical set-difference semantics for
    /// constraints, and contains no redundant equivalent `Modified` entry. Otherwise the result
    /// is an lhs-anchored normal form that preserves both side semantics.
    pub fn to_reaction(&self) -> Reaction {
        let atom_ids: Vec<AtomId> =
            projected_ids(self.atoms.iter().map(|span| span.lhs().is_some()));
        let bond_ids: Vec<BondId> =
            projected_ids(self.bonds.iter().map(|span| span.lhs().is_some()));
        let dative_ids: Vec<DativeBondId> =
            projected_ids((0..self.dative_bonds.count()).map(|index| {
                self.dative_bonds
                    .attributes(DativeBondId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let aromatic_ids: Vec<AromaticSystemId> =
            projected_ids((0..self.aromatic_systems.count()).map(|index| {
                self.aromatic_systems
                    .attributes(AromaticSystemId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let multicenter_ids: Vec<MulticenterBondId> =
            projected_ids((0..self.multicenter_bonds.count()).map(|index| {
                self.multicenter_bonds
                    .attributes(MulticenterBondId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let noncovalent_ids: Vec<NoncovalentBondId> =
            projected_ids((0..self.noncovalent_bonds.count()).map(|index| {
                self.noncovalent_bonds
                    .attributes(NoncovalentBondId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let stereo_atom_ids: Vec<StereoAtomId> =
            projected_ids((0..self.stereo_atoms.count()).map(|index| {
                self.stereo_atoms
                    .attributes(StereoAtomId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let stereo_bond_ids: Vec<StereoBondId> =
            projected_ids((0..self.stereo_bonds.count()).map(|index| {
                self.stereo_bonds
                    .attributes(StereoBondId(index as u32))
                    .lhs()
                    .is_some()
            }));
        let correspondence = self
            .constraints
            .iter()
            .any(|span| !matches!(span, ConstraintSpan::Unchanged(_)))
            .then(|| {
                MoleculeCorrespondence::new(
                    Correspondence::from_images(&atom_ids, self.atoms.len()),
                    Correspondence::from_images(&bond_ids, self.bonds.len()),
                    Correspondence::from_images(&dative_ids, self.dative_bonds.count()),
                    Correspondence::from_images(&aromatic_ids, self.aromatic_systems.count()),
                    Correspondence::from_images(&multicenter_ids, self.multicenter_bonds.count()),
                    Correspondence::from_images(&noncovalent_ids, self.noncovalent_bonds.count()),
                    Correspondence::from_images(&stereo_atom_ids, self.stereo_atoms.count()),
                    Correspondence::from_images(&stereo_bond_ids, self.stereo_bonds.count()),
                )
            });

        let mut deltas = Deltas::new();
        AtomDelta::append_deltas_from_states(
            &self.atoms,
            |index| atom_ids[index],
            |_| (),
            &mut deltas,
        );
        BondDelta::append_deltas_from_states(
            &self.bonds,
            |index| bond_ids[index],
            |edge| {
                let [a, b] = self.graph.edge_endpoints(EdgeId(edge as u32));
                [atom_ids[a.index()], atom_ids[b.index()]]
            },
            &mut deltas,
        );
        let dative_states: Vec<EntitySpan<DativeBondForm>> = (0..self.dative_bonds.count())
            .map(|i| self.dative_bonds.attributes(DativeBondId(i as u32)).clone())
            .collect();
        DativeBondDelta::append_deltas_from_states(
            &dative_states,
            |index| dative_ids[index],
            |index| {
                let id = DativeBondId(index as u32);
                (
                    self.dative_bonds
                        .donors(id)
                        .map(|donor| atom_ids[donor.index()])
                        .collect(),
                    atom_ids[self.dative_bonds.acceptor(id).index()],
                )
            },
            &mut deltas,
        );
        let aromatic_states: Vec<EntitySpan<AromaticSystemForm>> =
            (0..self.aromatic_systems.count())
                .map(|i| {
                    self.aromatic_systems
                        .attributes(AromaticSystemId(i as u32))
                        .clone()
                })
                .collect();
        AromaticSystemDelta::append_deltas_from_states(
            &aromatic_states,
            |index| aromatic_ids[index],
            |index| {
                self.aromatic_systems
                    .atoms(AromaticSystemId(index as u32))
                    .map(|atom| atom_ids[atom.index()])
                    .collect()
            },
            &mut deltas,
        );
        let multicenter_states: Vec<EntitySpan<MulticenterBondForm>> =
            (0..self.multicenter_bonds.count())
                .map(|i| {
                    self.multicenter_bonds
                        .attributes(MulticenterBondId(i as u32))
                        .clone()
                })
                .collect();
        MulticenterBondDelta::append_deltas_from_states(
            &multicenter_states,
            |index| multicenter_ids[index],
            |index| {
                self.multicenter_bonds
                    .atoms(MulticenterBondId(index as u32))
                    .map(|atom| atom_ids[atom.index()])
                    .collect()
            },
            &mut deltas,
        );
        let noncovalent_states: Vec<EntitySpan<NoncovalentBondForm>> =
            (0..self.noncovalent_bonds.count())
                .map(|i| {
                    self.noncovalent_bonds
                        .attributes(NoncovalentBondId(i as u32))
                        .clone()
                })
                .collect();
        NoncovalentBondDelta::append_deltas_from_states(
            &noncovalent_states,
            |index| noncovalent_ids[index],
            |index| {
                let [a, b] = self
                    .noncovalent_bonds
                    .atoms(NoncovalentBondId(index as u32));
                [atom_ids[a.index()], atom_ids[b.index()]]
            },
            &mut deltas,
        );
        // Stereo overlays have no `EntityFold`, so recover their deltas here: `Removed`/`Added` carry
        // the relation's site + ligand frame; `Modified` is the field/constraint diff. Site/ligand
        // ids are transported from the union frame into the LHS-anchored reaction frame.
        for i in 0..self.stereo_atoms.count() {
            let rid = StereoAtomId(i as u32);
            let id = stereo_atom_ids[rid.index()];
            let site = atom_ids[self.stereo_atoms.site(rid).index()];
            let ligands = self
                .stereo_atoms
                .ligands(rid)
                .iter()
                .map(|ligand| StereoLigand::new(atom_ids[ligand.atom_id.index()], ligand.kind))
                .collect();
            match self.stereo_atoms.attributes(rid) {
                EntitySpan::Unchanged(_) => {}
                EntitySpan::Added(attributes) => {
                    deltas.push(Delta::StereoAtom(StereoAtomDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes: attributes.clone(),
                    }))
                }
                EntitySpan::Removed(attributes) => {
                    deltas.push(Delta::StereoAtom(StereoAtomDelta::Remove {
                        id,
                        site,
                        ligands,
                        attributes: attributes.clone(),
                    }))
                }
                EntitySpan::Modified {
                    lhs: left,
                    rhs: right,
                } => {
                    for delta in StereoAtomDelta::diff(id, left, right) {
                        deltas.push(Delta::StereoAtom(delta));
                    }
                }
            }
        }
        for i in 0..self.stereo_bonds.count() {
            let rid = StereoBondId(i as u32);
            let id = stereo_bond_ids[rid.index()];
            let site = bond_ids[self.stereo_bonds.site(rid).index()];
            let ligands = self
                .stereo_bonds
                .ligands(rid)
                .iter()
                .map(|ligand| StereoLigand::new(atom_ids[ligand.atom_id.index()], ligand.kind))
                .collect();
            match self.stereo_bonds.attributes(rid) {
                EntitySpan::Unchanged(_) => {}
                EntitySpan::Added(attributes) => {
                    deltas.push(Delta::StereoBond(StereoBondDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes: attributes.clone(),
                    }))
                }
                EntitySpan::Removed(attributes) => {
                    deltas.push(Delta::StereoBond(StereoBondDelta::Remove {
                        id,
                        site,
                        ligands,
                        attributes: attributes.clone(),
                    }))
                }
                EntitySpan::Modified {
                    lhs: left,
                    rhs: right,
                } => {
                    for delta in StereoBondDelta::diff(id, left, right) {
                        deltas.push(Delta::StereoBond(delta));
                    }
                }
            }
        }
        if let Some(correspondence) = &correspondence {
            // One delta per normal form: normalized-equal removed constraints share one Remove.
            let mut emitted = BTreeSet::new();
            for span in self.constraints.iter() {
                let (constraint, added) = match span {
                    ConstraintSpan::Added(c) => (c, true),
                    ConstraintSpan::Removed(c) => (c, false),
                    ConstraintSpan::Unchanged(_) => continue,
                };
                let normal_form = constraint
                    .clone()
                    .normalize()
                    .unwrap_or_else(|_| constraint.clone());
                if !emitted.insert((normal_form, added)) {
                    continue;
                }
                let constraint = constraint.clone().map(correspondence);
                deltas.push(Delta::Constraint(if added {
                    ConstraintDelta::Add(constraint)
                } else {
                    ConstraintDelta::Remove(constraint)
                }));
            }
        }
        Reaction::new(self.lhs(), deltas)
    }

    /// Project one `Side` into flat molecule entries. Every selected entity is retained. References
    /// to an entity absent from the side map beyond the valid dense prefix so the molecule-entry
    /// validator reports them rather than silently dropping the referring entry.
    fn project_entries(&self, side: Side) -> MoleculeEntries {
        let atom_ids: Vec<AtomId> = projected_ids(
            self.atoms
                .iter()
                .map(|span| entity_side(span, side).is_some()),
        );
        let bond_ids: Vec<BondId> = projected_ids(
            self.bonds
                .iter()
                .map(|span| entity_side(span, side).is_some()),
        );
        let dative_ids: Vec<DativeBondId> =
            projected_ids((0..self.dative_bonds.count()).map(|i| {
                entity_side(self.dative_bonds.attributes(DativeBondId(i as u32)), side).is_some()
            }));
        let aromatic_ids: Vec<AromaticSystemId> =
            projected_ids((0..self.aromatic_systems.count()).map(|i| {
                entity_side(
                    self.aromatic_systems.attributes(AromaticSystemId(i as u32)),
                    side,
                )
                .is_some()
            }));
        let multicenter_ids: Vec<MulticenterBondId> =
            projected_ids((0..self.multicenter_bonds.count()).map(|i| {
                entity_side(
                    self.multicenter_bonds
                        .attributes(MulticenterBondId(i as u32)),
                    side,
                )
                .is_some()
            }));
        let noncovalent_ids: Vec<NoncovalentBondId> =
            projected_ids((0..self.noncovalent_bonds.count()).map(|i| {
                entity_side(
                    self.noncovalent_bonds
                        .attributes(NoncovalentBondId(i as u32)),
                    side,
                )
                .is_some()
            }));
        let stereo_atom_ids: Vec<StereoAtomId> =
            projected_ids((0..self.stereo_atoms.count()).map(|i| {
                entity_side(self.stereo_atoms.attributes(StereoAtomId(i as u32)), side).is_some()
            }));
        let stereo_bond_ids: Vec<StereoBondId> =
            projected_ids((0..self.stereo_bonds.count()).map(|i| {
                entity_side(self.stereo_bonds.attributes(StereoBondId(i as u32)), side).is_some()
            }));

        let atoms = self
            .atoms
            .iter()
            .filter_map(|span| entity_side(span, side).cloned())
            .collect();
        let bonds = self
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(index, span)| {
                let attributes = entity_side(span, side)?;
                let [first, second] = self.graph.edge_endpoints(EdgeId(index as u32));
                Some((
                    atom_ids[first.index()],
                    atom_ids[second.index()],
                    attributes.clone(),
                ))
            })
            .collect();
        let dative = (0..self.dative_bonds.count())
            .filter_map(|index| {
                let id = DativeBondId(index as u32);
                let attributes = entity_side(self.dative_bonds.attributes(id), side)?;
                let donors = self
                    .dative_bonds
                    .donors(id)
                    .map(|atom| atom_ids[atom.index()])
                    .collect();
                let acceptor = atom_ids[self.dative_bonds.acceptor(id).index()];
                Some((donors, acceptor, attributes.clone()))
            })
            .collect();
        let aromatic = (0..self.aromatic_systems.count())
            .filter_map(|index| {
                let id = AromaticSystemId(index as u32);
                let attributes = entity_side(self.aromatic_systems.attributes(id), side)?;
                let atoms = self
                    .aromatic_systems
                    .atoms(id)
                    .map(|atom| atom_ids[atom.index()])
                    .collect();
                Some((atoms, attributes.clone()))
            })
            .collect();
        let multicenter = (0..self.multicenter_bonds.count())
            .filter_map(|index| {
                let id = MulticenterBondId(index as u32);
                let attributes = entity_side(self.multicenter_bonds.attributes(id), side)?;
                let atoms = self
                    .multicenter_bonds
                    .atoms(id)
                    .map(|atom| atom_ids[atom.index()])
                    .collect();
                Some((atoms, attributes.clone()))
            })
            .collect();
        let noncovalent = (0..self.noncovalent_bonds.count())
            .filter_map(|index| {
                let id = NoncovalentBondId(index as u32);
                let attributes = entity_side(self.noncovalent_bonds.attributes(id), side)?;
                let [first, second] = self.noncovalent_bonds.atoms(id);
                Some((
                    [atom_ids[first.index()], atom_ids[second.index()]],
                    attributes.clone(),
                ))
            })
            .collect();
        let remap_ligands = |ligands: &[StereoLigand]| {
            ligands
                .iter()
                .map(|ligand| StereoLigand::new(atom_ids[ligand.atom_id.index()], ligand.kind))
                .collect()
        };
        let stereo_atoms = (0..self.stereo_atoms.count())
            .filter_map(|index| {
                let id = StereoAtomId(index as u32);
                let attributes = entity_side(self.stereo_atoms.attributes(id), side)?;
                let site = atom_ids[self.stereo_atoms.site(id).index()];
                Some((
                    site,
                    remap_ligands(self.stereo_atoms.ligands(id)),
                    attributes.clone(),
                ))
            })
            .collect();
        let stereo_bonds = (0..self.stereo_bonds.count())
            .filter_map(|index| {
                let id = StereoBondId(index as u32);
                let attributes = entity_side(self.stereo_bonds.attributes(id), side)?;
                let site = bond_ids[self.stereo_bonds.site(id).index()];
                Some((
                    site,
                    remap_ligands(self.stereo_bonds.ligands(id)),
                    attributes.clone(),
                ))
            })
            .collect();

        let correspondence = self
            .constraints
            .iter()
            .any(|span| match side {
                Side::Left => span.lhs().is_some(),
                Side::Right => span.rhs().is_some(),
            })
            .then(|| {
                MoleculeCorrespondence::new(
                    Correspondence::from_images(&atom_ids, self.atoms.len()),
                    Correspondence::from_images(&bond_ids, self.bonds.len()),
                    Correspondence::from_images(&dative_ids, self.dative_bonds.count()),
                    Correspondence::from_images(&aromatic_ids, self.aromatic_systems.count()),
                    Correspondence::from_images(&multicenter_ids, self.multicenter_bonds.count()),
                    Correspondence::from_images(&noncovalent_ids, self.noncovalent_bonds.count()),
                    Correspondence::from_images(&stereo_atom_ids, self.stereo_atoms.count()),
                    Correspondence::from_images(&stereo_bond_ids, self.stereo_bonds.count()),
                )
            });
        let constraints = if let Some(correspondence) = &correspondence {
            self.constraints
                .iter()
                .filter_map(|span| match side {
                    Side::Left => span.lhs(),
                    Side::Right => span.rhs(),
                })
                .cloned()
                .map(|constraint| constraint.map(correspondence))
                .collect()
        } else {
            Default::default()
        };

        MoleculeEntries {
            atoms,
            bonds,
            dative,
            aromatic,
            multicenter,
            noncovalent,
            stereo_atoms,
            stereo_bonds,
            constraints,
        }
    }

    /// Project one side to the molecule established by the reaction-span construction invariant.
    fn project(&self, side: Side) -> Molecule {
        Molecule::from_entries(self.project_entries(side))
    }
}

fn normalize_entity_spans<T: Normalize>(
    spans: Vec<EntitySpan<T>>,
) -> Result<Vec<EntitySpan<T>>, Contradiction> {
    spans.into_iter().map(Normalize::normalize).collect()
}

/// Normalize each side as a molecule's constraints normalize, then derive each span's state
/// from the sides that contain its constraint. The lhs and rhs of the result are the normalized
/// sides.
fn normalize_constraint_spans(
    spans: Vec<ConstraintSpan>,
) -> Result<Vec<ConstraintSpan>, Contradiction> {
    let mut lhs = Vec::new();
    let mut rhs = Vec::new();
    for span in spans {
        match span {
            ConstraintSpan::Unchanged(constraint) => {
                lhs.push(constraint.clone());
                rhs.push(constraint);
            }
            ConstraintSpan::Removed(constraint) => lhs.push(constraint),
            ConstraintSpan::Added(constraint) => rhs.push(constraint),
        }
    }
    let mut lhs = Constraints::from(lhs)
        .normalize()?
        .take()
        .into_iter()
        .peekable();
    let mut rhs = Constraints::from(rhs)
        .normalize()?
        .take()
        .into_iter()
        .peekable();
    let mut spans = Vec::new();
    loop {
        let span = match (lhs.peek(), rhs.peek()) {
            (Some(left), Some(right)) => match left.cmp(right) {
                Ordering::Less => ConstraintSpan::Removed(lhs.next().unwrap()),
                Ordering::Greater => ConstraintSpan::Added(rhs.next().unwrap()),
                Ordering::Equal => {
                    rhs.next();
                    ConstraintSpan::Unchanged(lhs.next().unwrap())
                }
            },
            (Some(_), None) => ConstraintSpan::Removed(lhs.next().unwrap()),
            (None, Some(_)) => ConstraintSpan::Added(rhs.next().unwrap()),
            (None, None) => break,
        };
        spans.push(span);
    }
    Ok(spans)
}

impl Normalize for ReactionSpan {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        self.atoms = Arc::new(normalize_entity_spans(Arc::unwrap_or_clone(self.atoms))?);
        self.bonds = Arc::new(normalize_entity_spans(Arc::unwrap_or_clone(self.bonds))?);
        self.dative_bonds = self.dative_bonds.normalize()?;
        self.aromatic_systems = self.aromatic_systems.normalize()?;
        self.multicenter_bonds = self.multicenter_bonds.normalize()?;
        self.noncovalent_bonds = self.noncovalent_bonds.normalize()?;
        self.stereo_atoms = self.stereo_atoms.normalize()?;
        self.stereo_bonds = self.stereo_bonds.normalize()?;
        self.constraints = Arc::new(normalize_constraint_spans(Arc::unwrap_or_clone(
            self.constraints,
        ))?);
        Ok(self)
    }

    fn normalized_eq(&self, other: &Self) -> bool {
        self.entity_counts() == other.entity_counts()
            && (self == other
                || matches!(
                    (self.clone().normalize(), other.clone().normalize()),
                    (Ok(left), Ok(right)) if left == right
                ))
    }
}

impl FrameTransport for ReactionSpan {
    type Action = OverlaysFrameAction;

    fn reframe_by(mut self, actions: &Self::Action) -> Option<Self> {
        self.dative_bonds = self.dative_bonds.reframe_by(actions.dative_bonds())?;
        self.aromatic_systems = self
            .aromatic_systems
            .reframe_by(actions.aromatic_systems())?;
        self.multicenter_bonds = self
            .multicenter_bonds
            .reframe_by(actions.multicenter_bonds())?;
        self.noncovalent_bonds = self
            .noncovalent_bonds
            .reframe_by(actions.noncovalent_bonds())?;
        self.stereo_atoms = self.stereo_atoms.reframe_by(actions.stereo_atoms())?;
        self.stereo_bonds = self.stereo_bonds.reframe_by(actions.stereo_bonds())?;
        self.constraints = Arc::new(
            Arc::unwrap_or_clone(self.constraints)
                .into_iter()
                .map(|span| span.reframe_by(actions))
                .collect::<Option<_>>()?,
        );
        Some(self)
    }
}

impl Reframe for ReactionSpan {
    fn representative_action(&self) -> Self::Action {
        OverlaysFrameAction::new(
            self.dative_bonds.representative_action(),
            self.aromatic_systems.representative_action(),
            self.multicenter_bonds.representative_action(),
            self.noncovalent_bonds.representative_action(),
            self.stereo_atoms.representative_action(),
            self.stereo_bonds.representative_action(),
        )
    }

    fn reframe(mut self) -> Result<Self, Contradiction> {
        let mut action_domain = ConstraintFrameActionDomain::default();
        for span in self.constraints.iter() {
            span.collect_frame_action_domain(&mut action_domain);
        }

        self.atoms = Arc::new(normalize_entity_spans(Arc::unwrap_or_clone(self.atoms))?);
        self.bonds = Arc::new(normalize_entity_spans(Arc::unwrap_or_clone(self.bonds))?);
        let constraints = normalize_constraint_spans(Arc::unwrap_or_clone(self.constraints))?;

        let mut actions = ConstraintFrameActionMap::default();
        self.dative_bonds = if action_domain.count(EntityKind::DativeBond) == 0 {
            self.dative_bonds.reframe()?
        } else {
            reframe_dative_bond_spans_with(self.dative_bonds, |id, action| {
                if action_domain.contains_dative_bond(id) {
                    actions.insert_dative_bond(id, action.clone());
                }
            })?
        };
        self.aromatic_systems = if action_domain.count(EntityKind::AromaticSystem) == 0 {
            self.aromatic_systems.reframe()?
        } else {
            reframe_aromatic_system_spans_with(self.aromatic_systems, |id, action| {
                if action_domain.contains_aromatic_system(id) {
                    actions.insert_aromatic_system(id, action.clone());
                }
            })?
        };
        self.multicenter_bonds = if action_domain.count(EntityKind::MulticenterBond) == 0 {
            self.multicenter_bonds.reframe()?
        } else {
            reframe_multicenter_bond_spans_with(self.multicenter_bonds, |id, action| {
                if action_domain.contains_multicenter_bond(id) {
                    actions.insert_multicenter_bond(id, action.clone());
                }
            })?
        };
        self.noncovalent_bonds = if action_domain.count(EntityKind::NoncovalentBond) == 0 {
            self.noncovalent_bonds.reframe()?
        } else {
            reframe_noncovalent_bond_spans_with(self.noncovalent_bonds, |id, action| {
                if action_domain.contains_noncovalent_bond(id) {
                    actions.insert_noncovalent_bond(id, action.clone());
                }
            })?
        };
        self.stereo_atoms = if action_domain.count(EntityKind::StereoAtom) == 0 {
            self.stereo_atoms.reframe()?
        } else {
            reframe_stereo_atom_spans_with(self.stereo_atoms, |id, action| {
                if action_domain.contains_stereo_atom(id) {
                    actions.insert_stereo_atom(id, action);
                }
            })?
        };
        self.stereo_bonds = if action_domain.count(EntityKind::StereoBond) == 0 {
            self.stereo_bonds.reframe()?
        } else {
            reframe_stereo_bond_spans_with(self.stereo_bonds, |id, action| {
                if action_domain.contains_stereo_bond(id) {
                    actions.insert_stereo_bond(id, action);
                }
            })?
        };
        let constraints = constraints
            .into_iter()
            .map(|span| span.reframe_by_actions(&actions).map_err(|_| Contradiction))
            .collect::<Result<_, _>>()?;
        self.constraints = Arc::new(normalize_constraint_spans(constraints)?);
        Ok(self)
    }

    fn framed_eq(&self, other: &Self) -> bool {
        if self.entity_counts() != other.entity_counts() {
            return false;
        }
        if self == other {
            return true;
        }
        match (self.clone().reframe(), other.clone().reframe()) {
            (Ok(left), Ok(right)) => left == right,
            (Err(_), Err(_)) => self.normalized_eq(other),
            _ => false,
        }
    }
}

/// Which side of the span a projection reads.
#[derive(Clone, Copy)]
enum Side {
    Left,
    Right,
}

/// The side value of an entity span (`None` if the entity is absent on that side).
fn entity_side<T>(span: &EntitySpan<T>, side: Side) -> Option<&T> {
    match side {
        Side::Left => span.lhs(),
        Side::Right => span.rhs(),
    }
}

fn span_rhs_correspondence<'a, Id: Copy + Ord + From<usize> + Into<usize> + Debug, T: 'a>(
    spans: impl ExactSizeIterator<Item = &'a EntitySpan<T>>,
    added: impl Iterator<Item = Id>,
    union_count: usize,
    is_replacement: impl Fn(Id) -> bool,
) -> Correspondence<Id> {
    let lhs_count = spans.len();
    let mut source_count = lhs_count;
    let mut pairs: Vec<_> = added
        .enumerate()
        .map(|(offset, id)| {
            source_count = source_count.max(id.into() + 1);
            (id, Id::from(lhs_count + offset))
        })
        .collect();
    let mut replacement = lhs_count + pairs.len();
    for (index, span) in spans.enumerate() {
        let id = Id::from(index);
        if span.rhs().is_some() {
            pairs.push((id, id));
        } else if is_replacement(id) {
            pairs.push((id, Id::from(replacement)));
            replacement += 1;
        }
    }
    Correspondence::new(pairs, source_count, union_count)
        .expect("span construction assigns distinct rhs references")
}

impl Reaction {
    /// Materialize the superimposed reaction span. Normalizes the deltas, then annotates
    /// each `lhs` entity (in its own id space) with its before/after state — `Removed` /
    /// `Added` / `Modified` / `Unchanged` — appending created entities. A `Modified` entity's
    /// right value is its left value with the entity's field/constraint changes applied.
    ///
    /// # Errors
    ///
    /// Returns [`Contradiction`] when the deltas are internally inconsistent or inconsistent with
    /// `lhs`.
    ///
    /// # Semantic properties
    ///
    /// For every reaction `r` for which this operation succeeds, let
    /// `n = r.to_reaction_span()?.to_reaction()`. Then `n.lhs` has the same structural entities as
    /// `r.lhs` and canonically equal constraint-set semantics, `n` materializes the same span, and
    /// applying `n` or `r` to the same host at the same explicit correspondence returns the same
    /// error or non-applicability. Successful products have exactly equal entity storage and
    /// equal molecule constraints after constraint normalization; their host-to-product
    /// correspondences are exactly equal. Repeating the span/reaction conversion on `n` returns
    /// `n` by exact structural equality.
    pub fn to_reaction_span(&self) -> Result<ReactionSpan, Contradiction> {
        let deltas = normalize_reaction_deltas(self.lhs(), self.deltas().clone())?;
        let lhs = self.lhs();
        let atom_count = lhs.atoms().count();
        let bond_count = lhs.bonds().count();

        let mut removed_atoms: HashMap<AtomId, AtomForm> = HashMap::new();
        let mut added_atoms: BTreeMap<AtomId, AtomForm> = BTreeMap::new();
        let mut atom_changes: HashMap<AtomId, Vec<AtomDelta>> = HashMap::new();
        let mut removed_bonds: HashMap<BondId, BondForm> = HashMap::new();
        let mut added_bonds: BTreeMap<BondId, ([AtomId; 2], BondForm)> = BTreeMap::new();
        let mut bond_changes: HashMap<BondId, Vec<BondDelta>> = HashMap::new();
        let mut removed_aromatic: HashMap<AromaticSystemId, AromaticSystemForm> = HashMap::new();
        let mut added_aromatic: BTreeMap<AromaticSystemId, (Vec<AtomId>, AromaticSystemForm)> =
            BTreeMap::new();
        let mut aromatic_changes: HashMap<AromaticSystemId, Vec<AromaticSystemDelta>> =
            HashMap::new();
        let mut removed_dative: HashMap<DativeBondId, DativeBondForm> = HashMap::new();
        let mut added_dative: BTreeMap<DativeBondId, (Vec<AtomId>, AtomId, DativeBondForm)> =
            BTreeMap::new();
        let mut dative_changes: HashMap<DativeBondId, Vec<DativeBondDelta>> = HashMap::new();
        let mut removed_multicenter: HashMap<MulticenterBondId, MulticenterBondForm> =
            HashMap::new();
        let mut added_multicenter: BTreeMap<MulticenterBondId, (Vec<AtomId>, MulticenterBondForm)> =
            BTreeMap::new();
        let mut multicenter_changes: HashMap<MulticenterBondId, Vec<MulticenterBondDelta>> =
            HashMap::new();
        let mut removed_noncovalent: HashMap<NoncovalentBondId, NoncovalentBondForm> =
            HashMap::new();
        let mut added_noncovalent: BTreeMap<NoncovalentBondId, ([AtomId; 2], NoncovalentBondForm)> =
            BTreeMap::new();
        let mut noncovalent_changes: HashMap<NoncovalentBondId, Vec<NoncovalentBondDelta>> =
            HashMap::new();
        let mut removed_stereo_atom: HashMap<StereoAtomId, StereoAtomForm> = HashMap::new();
        let mut added_stereo_atom: BTreeMap<
            StereoAtomId,
            (AtomId, Vec<StereoLigand>, StereoAtomForm),
        > = BTreeMap::new();
        let mut stereo_atom_changes: HashMap<StereoAtomId, Vec<StereoAtomDelta>> = HashMap::new();
        let mut removed_stereo_bond: HashMap<StereoBondId, StereoBondForm> = HashMap::new();
        let mut added_stereo_bond: BTreeMap<
            StereoBondId,
            (BondId, Vec<StereoLigand>, StereoBondForm),
        > = BTreeMap::new();
        let mut stereo_bond_changes: HashMap<StereoBondId, Vec<StereoBondDelta>> = HashMap::new();
        let mut added_constraints: Vec<Constraint> = Vec::new();
        let mut removed_constraints: Vec<Constraint> = Vec::new();

        for delta in deltas.iter() {
            match delta {
                Delta::Atom(atom) => match atom {
                    AtomDelta::Remove { id, attributes } => {
                        removed_atoms.insert(*id, attributes.clone());
                    }
                    AtomDelta::Add { id, attributes } => {
                        added_atoms.insert(*id, attributes.clone());
                    }
                    AtomDelta::ModifyField { id, .. } | AtomDelta::ModifyConstraint { id, .. } => {
                        atom_changes.entry(*id).or_default().push(atom.clone());
                    }
                },
                Delta::Bond(bond) => match bond {
                    BondDelta::Remove { id, attributes, .. } => {
                        removed_bonds.insert(*id, attributes.clone());
                    }
                    BondDelta::Add {
                        id,
                        atoms,
                        attributes,
                    } => {
                        added_bonds.insert(*id, (*atoms, attributes.clone()));
                    }
                    BondDelta::ModifyField { id, .. } | BondDelta::ModifyConstraint { id, .. } => {
                        bond_changes.entry(*id).or_default().push(bond.clone());
                    }
                },
                Delta::AromaticSystem(aromatic) => match aromatic {
                    AromaticSystemDelta::Remove { id, attributes, .. } => {
                        removed_aromatic.insert(*id, attributes.clone());
                    }
                    AromaticSystemDelta::Add {
                        id,
                        atoms,
                        attributes,
                    } => {
                        added_aromatic.insert(*id, (atoms.clone(), attributes.clone()));
                    }
                    AromaticSystemDelta::ModifyField { id, .. }
                    | AromaticSystemDelta::ModifyConstraint { id, .. } => {
                        aromatic_changes
                            .entry(*id)
                            .or_default()
                            .push(aromatic.clone());
                    }
                },
                Delta::DativeBond(dative) => match dative {
                    DativeBondDelta::Remove { id, attributes, .. } => {
                        removed_dative.insert(*id, attributes.clone());
                    }
                    DativeBondDelta::Add {
                        id,
                        donors,
                        acceptor,
                        attributes,
                    } => {
                        added_dative.insert(*id, (donors.clone(), *acceptor, attributes.clone()));
                    }
                    DativeBondDelta::ModifyField { id, .. }
                    | DativeBondDelta::ModifyConstraint { id, .. } => {
                        dative_changes.entry(*id).or_default().push(dative.clone());
                    }
                },
                Delta::MulticenterBond(multicenter) => match multicenter {
                    MulticenterBondDelta::Remove { id, attributes, .. } => {
                        removed_multicenter.insert(*id, attributes.clone());
                    }
                    MulticenterBondDelta::Add {
                        id,
                        atoms,
                        attributes,
                    } => {
                        added_multicenter.insert(*id, (atoms.clone(), attributes.clone()));
                    }
                    MulticenterBondDelta::ModifyField { id, .. }
                    | MulticenterBondDelta::ModifyConstraint { id, .. } => {
                        multicenter_changes
                            .entry(*id)
                            .or_default()
                            .push(multicenter.clone());
                    }
                },
                Delta::NoncovalentBond(noncovalent) => match noncovalent {
                    NoncovalentBondDelta::Remove { id, attributes, .. } => {
                        removed_noncovalent.insert(*id, attributes.clone());
                    }
                    NoncovalentBondDelta::Add {
                        id,
                        atoms,
                        attributes,
                    } => {
                        added_noncovalent.insert(*id, (*atoms, attributes.clone()));
                    }
                    NoncovalentBondDelta::ModifyField { id, .. }
                    | NoncovalentBondDelta::ModifyConstraint { id, .. } => {
                        noncovalent_changes
                            .entry(*id)
                            .or_default()
                            .push(noncovalent.clone());
                    }
                },
                Delta::StereoAtom(stereo) => match stereo {
                    StereoAtomDelta::Remove { id, attributes, .. } => {
                        removed_stereo_atom.insert(*id, attributes.clone());
                    }
                    StereoAtomDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes,
                    } => {
                        added_stereo_atom.insert(*id, (*site, ligands.clone(), attributes.clone()));
                    }
                    StereoAtomDelta::ModifyField { id, .. }
                    | StereoAtomDelta::ModifyConstraint { id, .. } => {
                        stereo_atom_changes
                            .entry(*id)
                            .or_default()
                            .push(stereo.clone());
                    }
                },
                Delta::StereoBond(stereo) => match stereo {
                    StereoBondDelta::Remove { id, attributes, .. } => {
                        removed_stereo_bond.insert(*id, attributes.clone());
                    }
                    StereoBondDelta::Add {
                        id,
                        site,
                        ligands,
                        attributes,
                    } => {
                        added_stereo_bond.insert(*id, (*site, ligands.clone(), attributes.clone()));
                    }
                    StereoBondDelta::ModifyField { id, .. }
                    | StereoBondDelta::ModifyConstraint { id, .. } => {
                        stereo_bond_changes
                            .entry(*id)
                            .or_default()
                            .push(stereo.clone());
                    }
                },
                Delta::Constraint(ConstraintDelta::Add(c)) => added_constraints.push(c.clone()),
                Delta::Constraint(ConstraintDelta::Remove(c)) => {
                    removed_constraints.push(c.clone())
                }
            }
        }

        // Union node index keyed by atom id: lhs atoms keep their id, created atoms append.
        let mut atom_index: HashMap<AtomId, usize> =
            HashMap::with_capacity(atom_count + added_atoms.len());
        for node in 0..atom_count {
            atom_index.insert(AtomId(node as u32), node);
        }
        for (offset, &id) in added_atoms.keys().enumerate() {
            atom_index.insert(id, atom_count + offset);
        }
        // Union edge index keyed by bond id (for the stereo-bond site): lhs bonds keep their id,
        // created bonds append — same shape as `atom_index`.
        let mut bond_index: HashMap<BondId, usize> = HashMap::new();
        for edge in 0..bond_count {
            bond_index.insert(BondId(edge as u32), edge);
        }
        for (offset, &id) in added_bonds.keys().enumerate() {
            bond_index.insert(id, bond_count + offset);
        }

        let mut atoms: Vec<EntitySpan<AtomForm>> =
            Vec::with_capacity(atom_count + added_atoms.len());
        for node in 0..atom_count {
            let id = AtomId(node as u32);
            if let Some(attributes) = removed_atoms.get(&id) {
                atoms.push(EntitySpan::Removed(attributes.clone()));
            } else if let Some(changes) = atom_changes.get(&id) {
                let left = lhs.atom(id).attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_atom_modification(&mut right, change)?;
                }
                atoms.push(EntitySpan::Modified {
                    lhs: left,
                    rhs: right,
                });
            } else {
                atoms.push(EntitySpan::Unchanged(lhs.atom(id).attributes().clone()));
            }
        }
        for attributes in added_atoms.into_values() {
            atoms.push(EntitySpan::Added(attributes));
        }

        let mut bonds: Vec<(AtomId, AtomId, EntitySpan<BondForm>)> =
            Vec::with_capacity(bond_count + added_bonds.len());
        for edge in 0..bond_count {
            let id = BondId(edge as u32);
            let [a, b] = lhs.raw_graph().edge_endpoints(EdgeId(edge as u32));
            let first = AtomId::from(a);
            let second = AtomId::from(b);
            if let Some(attributes) = removed_bonds.get(&id) {
                bonds.push((first, second, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = bond_changes.get(&id) {
                let left = lhs.bond(id).attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_bond_modification(&mut right, change)?;
                }
                bonds.push((
                    first,
                    second,
                    EntitySpan::Modified {
                        lhs: left,
                        rhs: right,
                    },
                ));
            } else {
                bonds.push((
                    first,
                    second,
                    EntitySpan::Unchanged(lhs.bond(id).attributes().clone()),
                ));
            }
        }
        for (atoms, attributes) in added_bonds.into_values() {
            bonds.push((
                AtomId(atom_index[&atoms[0]] as u32),
                AtomId(atom_index[&atoms[1]] as u32),
                EntitySpan::Added(attributes),
            ));
        }

        // Overlay columns: lhs overlays tagged by their fold (Removed/Modified/Unchanged),
        // created overlays appended; participants mapped to the union id space via `atom_index`.
        let mut aromatic: Vec<(Vec<AtomId>, EntitySpan<AromaticSystemForm>)> = Vec::new();
        for view in lhs.aromatic_systems().iter() {
            let participants: Vec<AtomId> = view
                .atom_ids()
                .map(|a| AtomId(atom_index[&a] as u32))
                .collect();
            if let Some(attributes) = removed_aromatic.get(&view.id()) {
                aromatic.push((participants, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = aromatic_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_aromatic_system_modification(&mut right, change)?;
                }
                aromatic.push((
                    participants,
                    EntitySpan::Modified {
                        lhs: left,
                        rhs: right,
                    },
                ));
            } else {
                aromatic.push((
                    participants,
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for (atoms, attributes) in added_aromatic.into_values() {
            let participants = atoms.iter().map(|a| AtomId(atom_index[a] as u32)).collect();
            aromatic.push((participants, EntitySpan::Added(attributes)));
        }

        let mut multicenter: Vec<(Vec<AtomId>, EntitySpan<MulticenterBondForm>)> = Vec::new();
        for view in lhs.multicenter_bonds().iter() {
            let participants: Vec<AtomId> = view
                .atom_ids()
                .map(|a| AtomId(atom_index[&a] as u32))
                .collect();
            if let Some(attributes) = removed_multicenter.get(&view.id()) {
                multicenter.push((participants, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = multicenter_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_multicenter_bond_modification(&mut right, change)?;
                }
                multicenter.push((
                    participants,
                    EntitySpan::Modified {
                        lhs: left,
                        rhs: right,
                    },
                ));
            } else {
                multicenter.push((
                    participants,
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for (atoms, attributes) in added_multicenter.into_values() {
            let participants = atoms.iter().map(|a| AtomId(atom_index[a] as u32)).collect();
            multicenter.push((participants, EntitySpan::Added(attributes)));
        }

        let mut noncovalent: Vec<([AtomId; 2], EntitySpan<NoncovalentBondForm>)> = Vec::new();
        for view in lhs.noncovalent_bonds().iter() {
            let [a, b] = view.atom_ids();
            let first = AtomId(atom_index[&a] as u32);
            let second = AtomId(atom_index[&b] as u32);
            if let Some(attributes) = removed_noncovalent.get(&view.id()) {
                noncovalent.push(([first, second], EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = noncovalent_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_noncovalent_bond_modification(&mut right, change)?;
                }
                noncovalent.push((
                    [first, second],
                    EntitySpan::Modified {
                        lhs: left,
                        rhs: right,
                    },
                ));
            } else {
                noncovalent.push((
                    [first, second],
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for ([a, b], attributes) in added_noncovalent.into_values() {
            noncovalent.push((
                [AtomId(atom_index[&a] as u32), AtomId(atom_index[&b] as u32)],
                EntitySpan::Added(attributes),
            ));
        }

        let mut dative: Vec<(Vec<AtomId>, AtomId, EntitySpan<DativeBondForm>)> = Vec::new();
        for view in lhs.dative_bonds().iter() {
            let acceptor = AtomId(atom_index[&view.acceptor_id()] as u32);
            let donors: Vec<AtomId> = view
                .donor_ids()
                .map(|a| AtomId(atom_index[&a] as u32))
                .collect();
            if let Some(attributes) = removed_dative.get(&view.id()) {
                dative.push((donors, acceptor, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = dative_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_dative_bond_modification(&mut right, change)?;
                }
                dative.push((
                    donors,
                    acceptor,
                    EntitySpan::Modified {
                        lhs: left,
                        rhs: right,
                    },
                ));
            } else {
                dative.push((
                    donors,
                    acceptor,
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for (donors, acceptor, attributes) in added_dative.into_values() {
            let acceptor = AtomId(atom_index[&acceptor] as u32);
            let donors = donors
                .iter()
                .map(|a| AtomId(atom_index[a] as u32))
                .collect();
            dative.push((donors, acceptor, EntitySpan::Added(attributes)));
        }

        let mut next_stereo_atom = added_stereo_atom
            .keys()
            .next_back()
            .map_or(lhs.stereo_atoms().count(), |id| id.index() + 1);
        let mut next_stereo_bond = added_stereo_bond
            .keys()
            .next_back()
            .map_or(lhs.stereo_bonds().count(), |id| id.index() + 1);
        let mut has_stereo_replacement = false;

        // Stereo overlays: lhs entities tagged by their fold (Removed/Modified/Unchanged), created
        // ones appended. Site/ligand ids mapped to the union frame via `atom_index`/`bond_index`.
        let mut stereo_atoms: Vec<(AtomId, Vec<StereoLigand>, EntitySpan<StereoAtomForm>)> =
            Vec::new();
        for view in lhs.stereo_atoms().iter() {
            let site = view.site_id();
            let ligands = view.ligand_ids().to_vec();
            if let Some(attributes) = removed_stereo_atom.get(&view.id()) {
                stereo_atoms.push((site, ligands, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = stereo_atom_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_stereo_atom_modification(&mut right, change)?;
                }
                if left
                    .configuration
                    .kind()
                    .zip(right.configuration.kind())
                    .is_some_and(|(left, right)| left != right)
                {
                    stereo_atoms.push((site, ligands.clone(), EntitySpan::Removed(left)));
                    added_stereo_atom
                        .insert(StereoAtomId::from(next_stereo_atom), (site, ligands, right));
                    next_stereo_atom += 1;
                    has_stereo_replacement = true;
                } else {
                    stereo_atoms.push((
                        site,
                        ligands,
                        EntitySpan::Modified {
                            lhs: left,
                            rhs: right,
                        },
                    ));
                }
            } else {
                stereo_atoms.push((
                    site,
                    ligands,
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for (site, ligands, attributes) in added_stereo_atom.into_values() {
            let site = AtomId(atom_index[&site] as u32);
            let ligands = ligands
                .iter()
                .map(|l| StereoLigand::new(AtomId(atom_index[&l.atom_id] as u32), l.kind))
                .collect();
            stereo_atoms.push((site, ligands, EntitySpan::Added(attributes)));
        }

        let mut stereo_bonds: Vec<(BondId, Vec<StereoLigand>, EntitySpan<StereoBondForm>)> =
            Vec::new();
        for view in lhs.stereo_bonds().iter() {
            let site = view.site_id();
            let ligands = view.ligand_ids().to_vec();
            if let Some(attributes) = removed_stereo_bond.get(&view.id()) {
                stereo_bonds.push((site, ligands, EntitySpan::Removed(attributes.clone())));
            } else if let Some(changes) = stereo_bond_changes.get(&view.id()) {
                let left = view.attributes().clone();
                let mut right = left.clone();
                for change in changes {
                    apply_stereo_bond_modification(&mut right, change)?;
                }
                if left
                    .configuration
                    .kind()
                    .zip(right.configuration.kind())
                    .is_some_and(|(left, right)| left != right)
                {
                    stereo_bonds.push((site, ligands.clone(), EntitySpan::Removed(left)));
                    added_stereo_bond
                        .insert(StereoBondId::from(next_stereo_bond), (site, ligands, right));
                    next_stereo_bond += 1;
                    has_stereo_replacement = true;
                } else {
                    stereo_bonds.push((
                        site,
                        ligands,
                        EntitySpan::Modified {
                            lhs: left,
                            rhs: right,
                        },
                    ));
                }
            } else {
                stereo_bonds.push((
                    site,
                    ligands,
                    EntitySpan::Unchanged(view.attributes().clone()),
                ));
            }
        }
        for (site, ligands, attributes) in added_stereo_bond.into_values() {
            let site = BondId(bond_index[&site] as u32);
            let ligands = ligands
                .iter()
                .map(|l| StereoLigand::new(AtomId(atom_index[&l.atom_id] as u32), l.kind))
                .collect();
            stereo_bonds.push((site, ligands, EntitySpan::Added(attributes)));
        }

        let constraint_map = if has_stereo_replacement
            && (!lhs.constraints().is_empty() || !added_constraints.is_empty())
        {
            Some(MoleculeCorrespondence::new(
                span_rhs_correspondence(
                    atoms.iter().take(lhs.atoms().count()),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::Atom(AtomDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    atoms.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    bonds.iter().take(lhs.bonds().count()).map(|entry| &entry.2),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::Bond(BondDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    bonds.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    dative
                        .iter()
                        .take(lhs.dative_bonds().count())
                        .map(|entry| &entry.2),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::DativeBond(DativeBondDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    dative.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    aromatic
                        .iter()
                        .take(lhs.aromatic_systems().count())
                        .map(|entry| &entry.1),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::AromaticSystem(AromaticSystemDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    aromatic.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    multicenter
                        .iter()
                        .take(lhs.multicenter_bonds().count())
                        .map(|entry| &entry.1),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::MulticenterBond(MulticenterBondDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    multicenter.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    noncovalent
                        .iter()
                        .take(lhs.noncovalent_bonds().count())
                        .map(|entry| &entry.1),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::NoncovalentBond(NoncovalentBondDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    noncovalent.len(),
                    |_| false,
                ),
                span_rhs_correspondence(
                    stereo_atoms
                        .iter()
                        .take(lhs.stereo_atoms().count())
                        .map(|entry| &entry.2),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::StereoAtom(StereoAtomDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    stereo_atoms.len(),
                    |id| !removed_stereo_atom.contains_key(&id),
                ),
                span_rhs_correspondence(
                    stereo_bonds
                        .iter()
                        .take(lhs.stereo_bonds().count())
                        .map(|entry| &entry.2),
                    deltas.iter().filter_map(|delta| match delta {
                        Delta::StereoBond(StereoBondDelta::Add { id, .. }) => Some(*id),
                        _ => None,
                    }),
                    stereo_bonds.len(),
                    |id| !removed_stereo_bond.contains_key(&id),
                ),
            ))
        } else {
            None
        };

        let lhs_constraints = lhs
            .constraints()
            .iter()
            .cloned()
            .map(Normalize::normalize)
            .collect::<Result<BTreeSet<_>, _>>()?;
        let added_constraints = added_constraints
            .into_iter()
            .map(Normalize::normalize)
            .collect::<Result<BTreeSet<_>, _>>()?;
        let removed_constraints = removed_constraints
            .into_iter()
            .map(Normalize::normalize)
            .collect::<Result<BTreeSet<_>, _>>()?;
        if !added_constraints.is_disjoint(&lhs_constraints)
            || !removed_constraints.is_subset(&lhs_constraints)
        {
            return Err(Contradiction);
        }
        let constraints = if let Some(mapping) = constraint_map {
            let mut spans = Vec::new();
            for constraint in lhs_constraints {
                let survives = !removed_constraints.contains(&constraint)
                    && constraint.clone().try_map(&mapping).as_ref() == Some(&constraint);
                spans.push(if survives {
                    ConstraintSpan::Unchanged(constraint)
                } else {
                    ConstraintSpan::Removed(constraint)
                });
            }
            for constraint in added_constraints {
                spans.push(ConstraintSpan::Added(
                    constraint.try_map(&mapping).ok_or(Contradiction)?,
                ));
            }
            normalize_constraint_spans(spans)?
        } else {
            lhs_constraints
                .union(&added_constraints)
                .map(|constraint| {
                    if added_constraints.contains(constraint) {
                        ConstraintSpan::Added(constraint.clone())
                    } else if removed_constraints.contains(constraint) {
                        ConstraintSpan::Removed(constraint.clone())
                    } else {
                        ConstraintSpan::Unchanged(constraint.clone())
                    }
                })
                .collect()
        };

        ReactionSpan::try_from_entries(ReactionSpanEntries {
            atoms,
            bonds,
            dative,
            aromatic,
            multicenter,
            noncovalent,
            stereo_atoms,
            stereo_bonds,
            constraints,
        })
        .map_err(|_| Contradiction)
    }

    /// The reverse reaction: the product becomes the reactant and every delta is inverted and
    /// re-anchored to the product's (compacted) id space. `reverse().to_reaction_span()` swaps the
    /// sides of `self`'s span. `Err(Contradiction)` if the deltas are inconsistent.
    pub fn reverse(&self) -> Result<Reaction, Contradiction> {
        Ok(self.to_reaction_span()?.reverse().to_reaction())
    }
}

#[cfg(test)]
mod tests {
    use std::panic::catch_unwind;

    use rstest::*;
    use strum::VariantArray;
    use umol_chem::element::Element;
    use umol_graph_core::{AutomorphismAlgorithm, GraphRemapping, NodeId, Remapping};
    use umol_perm::MAX_DEGREE;

    use super::super::canonicalize::{Canonicalize, CanonicalizeContext};
    use super::super::constraint::{
        AromaticSystemConstraintForm, AtomConstraintForm, BondConstraintForm, Constraint,
        Constraints, DativeBondConstraintForm, MoleculeConstraint, MulticenterBondConstraintForm,
        NoncovalentBondConstraintForm, PathExpr, RelationalConstraint, StereoAtomConstraintForm,
        StereoBondConstraintForm, StereogenicityForm,
    };
    use super::super::delta::Deltas;
    use super::super::edit::{
        BondFieldChange, NoncovalentBondFieldChange, StereoAtomFieldChange, StereoBondFieldChange,
    };
    use super::super::ligand::{StereoLigand, StereoLigandKind};
    use super::super::noncovalent::{NoncovalentBondKind, NoncovalentBondKindForm};
    use super::super::num::NumForm;
    use super::super::stereo::{StereoConfigurationForm, StereoCoset, StereoKind, Stereogenicity};
    use super::*;
    use crate::mol_dsl;

    #[rstest]
    fn test_reaction_span_from_entries() {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Modified {
                    lhs: AtomForm::from_element(Element::C),
                    rhs: AtomForm::from_element(Element::N),
                },
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
            ],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(4),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Modified {
                        lhs: BondForm::from_order(1),
                        rhs: BondForm::from_order(2),
                    },
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(3),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
            ],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Unchanged(DativeBondForm::default()),
            )],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(4)],
                EntitySpan::Unchanged(AromaticSystemForm::default()),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(4)],
                EntitySpan::Unchanged(MulticenterBondForm::default()),
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(4)],
                EntitySpan::Unchanged(NoncovalentBondForm::default()),
            )],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                ],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            constraints: vec![
                ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
                ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(1),
                    end: AtomId(2),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
                ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(1),
                    end: AtomId(3),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
            ],
        });

        assert_eq!(
            span.lhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(1), AtomId(2), BondForm::from_order(1)),
                ],
                dative: vec![(vec![AtomId(1)], AtomId(0), DativeBondForm::default())],
                aromatic: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(3)],
                    AromaticSystemForm::default(),
                )],
                multicenter: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(3)],
                    MulticenterBondForm::default(),
                )],
                noncovalent: vec![([AtomId(0), AtomId(3)], NoncovalentBondForm::default(),)],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    ],
                    StereoAtomForm::default(),
                )],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::default(),
                )],
                constraints: Constraints::from_iter([
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(2),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                ]),
            }),
        );
        assert_eq!(
            span.rhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(1), AtomId(2), BondForm::from_order(1)),
                ],
                dative: vec![(vec![AtomId(1)], AtomId(0), DativeBondForm::default())],
                aromatic: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(3)],
                    AromaticSystemForm::default(),
                )],
                multicenter: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(3)],
                    MulticenterBondForm::default(),
                )],
                noncovalent: vec![([AtomId(0), AtomId(3)], NoncovalentBondForm::default(),)],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    ],
                    StereoAtomForm::default(),
                )],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::default(),
                )],
                constraints: Constraints::from_iter([
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(2),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                ]),
            }),
        );

        let reversed = span.clone().reverse();
        assert_eq!(reversed.lhs(), span.rhs());
        assert_eq!(reversed.rhs(), span.lhs());
        assert_eq!(reversed.reverse(), span);
    }

    #[rstest]
    fn test_reaction_span_from_entries_raw() {
        let lhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let rhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64]));
        assert_ne!(lhs_atom, rhs_atom);
        let entries = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Modified {
                    lhs: lhs_atom.clone(),
                    rhs: rhs_atom.clone(),
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Modified {
                    lhs: BondForm::default(),
                    rhs: BondForm::default(),
                },
            )],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Modified {
                    lhs: DativeBondForm::default(),
                    rhs: DativeBondForm::default(),
                },
            )],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: AromaticSystemForm::default(),
                    rhs: AromaticSystemForm::default(),
                },
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: MulticenterBondForm::default(),
                    rhs: MulticenterBondForm::default(),
                },
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: NoncovalentBondForm::default(),
                    rhs: NoncovalentBondForm::default(),
                },
            )],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Modified {
                    lhs: StereoAtomForm::default(),
                    rhs: StereoAtomForm::default(),
                },
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoBondForm::default(),
                    rhs: StereoBondForm::default(),
                },
            )],
            constraints: Vec::new(),
        };
        let checked = ReactionSpan::try_from_entries(entries.clone()).unwrap();
        let span = ReactionSpan::from_entries(entries);

        assert_eq!(span, checked);
        assert_eq!(
            span.atoms()[0],
            EntitySpan::Modified {
                lhs: lhs_atom,
                rhs: rhs_atom,
            }
        );
        assert_eq!(
            span.bonds()[0],
            EntitySpan::Modified {
                lhs: BondForm::default(),
                rhs: BondForm::default(),
            }
        );
        assert_eq!(
            span.dative_bonds().attributes(DativeBondId(0)),
            &EntitySpan::Modified {
                lhs: DativeBondForm::default(),
                rhs: DativeBondForm::default(),
            }
        );
        assert_eq!(
            span.aromatic_systems().attributes(AromaticSystemId(0)),
            &EntitySpan::Modified {
                lhs: AromaticSystemForm::default(),
                rhs: AromaticSystemForm::default(),
            }
        );
        assert_eq!(
            span.multicenter_bonds().attributes(MulticenterBondId(0)),
            &EntitySpan::Modified {
                lhs: MulticenterBondForm::default(),
                rhs: MulticenterBondForm::default(),
            }
        );
        assert_eq!(
            span.noncovalent_bonds().attributes(NoncovalentBondId(0)),
            &EntitySpan::Modified {
                lhs: NoncovalentBondForm::default(),
                rhs: NoncovalentBondForm::default(),
            }
        );
        assert_eq!(
            span.stereo_atoms().attributes(StereoAtomId(0)),
            &EntitySpan::Modified {
                lhs: StereoAtomForm::default(),
                rhs: StereoAtomForm::default(),
            }
        );
        assert_eq!(
            span.stereo_bonds().attributes(StereoBondId(0)),
            &EntitySpan::Modified {
                lhs: StereoBondForm::default(),
                rhs: StereoBondForm::default(),
            }
        );
    }

    #[rstest]
    fn test_reaction_span_into_entries(#[values(false, true)] shared: bool) {
        let input = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Modified {
                    lhs: AtomForm::from_element(Element::C),
                    rhs: AtomForm::from_element(Element::N),
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
            ],
            bonds: vec![
                (
                    AtomId(2),
                    AtomId(0),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(4),
                    AtomId(3),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(2),
                    AtomId(3),
                    EntitySpan::Modified {
                        lhs: BondForm::from_order(1),
                        rhs: BondForm::from_order(2),
                    },
                ),
            ],
            dative: vec![
                (
                    vec![AtomId(0)],
                    AtomId(2),
                    EntitySpan::Added(DativeBondForm::default().with_order(1)),
                ),
                (
                    vec![AtomId(3)],
                    AtomId(2),
                    EntitySpan::Modified {
                        lhs: DativeBondForm::default().with_order(1),
                        rhs: DativeBondForm::default().with_order(2),
                    },
                ),
            ],
            aromatic: vec![
                (
                    vec![AtomId(0), AtomId(2), AtomId(3)],
                    EntitySpan::Added(AromaticSystemForm::default().with_charge(-1)),
                ),
                (
                    vec![AtomId(1), AtomId(2), AtomId(3)],
                    EntitySpan::Removed(AromaticSystemForm::default().with_charge(1)),
                ),
            ],
            multicenter: vec![(
                vec![AtomId(2), AtomId(3), AtomId(4)],
                EntitySpan::Modified {
                    lhs: MulticenterBondForm::default().with_charge(1),
                    rhs: MulticenterBondForm::default().with_charge(-1),
                },
            )],
            noncovalent: vec![
                (
                    [AtomId(1), AtomId(4)],
                    EntitySpan::Removed(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::HydrogenBond),
                    ),
                ),
                (
                    [AtomId(3), AtomId(4)],
                    EntitySpan::Unchanged(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::Ionic),
                    ),
                ),
            ],
            stereo_atoms: vec![
                (
                    AtomId(2),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Added(StereoAtomForm::new(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(0),
                    )),
                ),
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                        rhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                    },
                ),
            ],
            stereo_bonds: vec![(
                BondId(1),
                vec![
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                ],
                EntitySpan::Unchanged(StereoBondForm::new(
                    StereoKind::CisTrans,
                    StereoCoset::Lit(0),
                )),
            )],
            constraints: vec![
                ConstraintSpan::Added(Constraint::Atom(
                    AtomId(0),
                    AtomConstraintForm::Valence(NumForm::Lit(2)),
                )),
                ConstraintSpan::Removed(Constraint::Atom(
                    AtomId(1),
                    AtomConstraintForm::Valence(NumForm::Lit(1)),
                )),
                ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(2),
                    end: AtomId(3),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
            ],
        };
        let span = ReactionSpan::from_entries(input.clone());
        let retained = shared.then(|| span.clone());

        let extracted = span.into_entries();

        assert_eq!(extracted.atoms, input.atoms);
        assert_eq!(
            extracted.bonds,
            vec![
                (
                    AtomId(0),
                    AtomId(2),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(3),
                    AtomId(4),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(2),
                    AtomId(3),
                    EntitySpan::Modified {
                        lhs: BondForm::from_order(1),
                        rhs: BondForm::from_order(2),
                    },
                ),
            ]
        );
        assert_eq!(extracted.dative, input.dative);
        assert_eq!(extracted.aromatic, input.aromatic);
        assert_eq!(extracted.multicenter, input.multicenter);
        assert_eq!(extracted.noncovalent, input.noncovalent);
        assert_eq!(extracted.stereo_atoms, input.stereo_atoms);
        assert_eq!(extracted.stereo_bonds, input.stereo_bonds);
        assert_eq!(extracted.constraints, input.constraints);
        assert_eq!(
            ReactionSpan::from_entries(extracted),
            ReactionSpan::from_entries(input.clone()),
        );
        assert_eq!(retained, shared.then(|| ReactionSpan::from_entries(input)));
    }

    #[rstest]
    fn test_reaction_span_into_entries_raw() {
        let empty = ReactionSpan::from_entries(ReactionSpanEntries::default());
        let empty_entries = empty.clone().into_entries();
        assert!(empty_entries.atoms.is_empty());
        assert!(empty_entries.bonds.is_empty());
        assert!(empty_entries.dative.is_empty());
        assert!(empty_entries.aromatic.is_empty());
        assert!(empty_entries.multicenter.is_empty());
        assert!(empty_entries.noncovalent.is_empty());
        assert!(empty_entries.stereo_atoms.is_empty());
        assert!(empty_entries.stereo_bonds.is_empty());
        assert!(empty_entries.constraints.is_empty());
        assert_eq!(ReactionSpan::from_entries(empty_entries), empty);

        let lhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let rhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64]));
        let input = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Modified {
                    lhs: lhs_atom,
                    rhs: rhs_atom,
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Modified {
                    lhs: BondForm::default(),
                    rhs: BondForm::default(),
                },
            )],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Modified {
                    lhs: DativeBondForm::default(),
                    rhs: DativeBondForm::default(),
                },
            )],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: AromaticSystemForm::default(),
                    rhs: AromaticSystemForm::default(),
                },
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: MulticenterBondForm::default(),
                    rhs: MulticenterBondForm::default(),
                },
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: NoncovalentBondForm::default(),
                    rhs: NoncovalentBondForm::default(),
                },
            )],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Modified {
                    lhs: StereoAtomForm::default(),
                    rhs: StereoAtomForm::default(),
                },
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoBondForm::default(),
                    rhs: StereoBondForm::default(),
                },
            )],
            constraints: vec![ConstraintSpan::Added(Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::Valence(NumForm::lit_set([4])),
            ))],
        };
        let span = ReactionSpan::from_entries(input.clone());
        let extracted = span.clone().into_entries();

        assert_eq!(extracted.atoms, input.atoms);
        assert_eq!(extracted.bonds, input.bonds);
        assert_eq!(extracted.dative, input.dative);
        assert_eq!(extracted.aromatic, input.aromatic);
        assert_eq!(extracted.multicenter, input.multicenter);
        assert_eq!(extracted.noncovalent, input.noncovalent);
        assert_eq!(extracted.stereo_atoms, input.stereo_atoms);
        assert_eq!(extracted.stereo_bonds, input.stereo_bonds);
        assert_eq!(extracted.constraints, input.constraints);
        assert_eq!(ReactionSpan::from_entries(extracted), span);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::added_conjunction(
        vec![ConstraintSpan::Added(Constraint::And(vec![
            Constraint::Molecule(MoleculeConstraint::Connected),
            Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
        ]))],
        vec![ConstraintSpan::Added(Constraint::And(vec![
            Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
            Constraint::Molecule(MoleculeConstraint::Connected),
        ]))],
    )]
    #[case::conjunction_overlaps_unchanged(
        vec![
            ConstraintSpan::Added(Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::Connected),
                Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
            ])),
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ],
        vec![
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
            ConstraintSpan::Added(Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
                Constraint::Molecule(MoleculeConstraint::Connected),
            ])),
        ],
    )]
    #[case::removed_conjunction_overlaps_unchanged(
        vec![
            ConstraintSpan::Removed(Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::Connected),
                Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
            ])),
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ],
        vec![
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
            ConstraintSpan::Removed(Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
                Constraint::Molecule(MoleculeConstraint::Connected),
            ])),
        ],
    )]
    #[case::empty_conjunction(
        vec![ConstraintSpan::Added(Constraint::And(Vec::new()))],
        Vec::new(),
    )]
    fn test_reaction_span_normalize_constraints(
        #[case] constraints: Vec<ConstraintSpan>,
        #[case] expected: Vec<ConstraintSpan>,
    ) {
        let span = ReactionSpan::from_entries(ReactionSpanEntries { constraints, ..Default::default() })
            .normalize()
            .unwrap();

        assert_eq!(span.constraints(), expected.as_slice());
    }

    #[rstest]
    fn test_reaction_span_normalize(#[values(false, true)] shared: bool) {
        let lhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let path = |start, end| {
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                start,
                end,
                expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
            }))
        };
        let entries = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Modified {
                    lhs: lhs_atom.clone(),
                    rhs: AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64])),
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Modified {
                    lhs: BondForm::default(),
                    rhs: BondForm::default(),
                },
            )],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Modified {
                    lhs: DativeBondForm::default(),
                    rhs: DativeBondForm::default(),
                },
            )],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: AromaticSystemForm::default(),
                    rhs: AromaticSystemForm::default(),
                },
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: MulticenterBondForm::default(),
                    rhs: MulticenterBondForm::default(),
                },
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: NoncovalentBondForm::default(),
                    rhs: NoncovalentBondForm::default(),
                },
            )],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Modified {
                    lhs: StereoAtomForm::default(),
                    rhs: StereoAtomForm::default(),
                },
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoBondForm::default(),
                    rhs: StereoBondForm::default(),
                },
            )],
            constraints: vec![path(AtomId(1), AtomId(0)), path(AtomId(0), AtomId(1))],
        };
        let source = ReactionSpan::from_entries(entries.clone());
        let retained = shared.then(|| source.clone());
        if let Some(retained) = &retained {
            assert_eq!(source.atoms().as_ptr(), retained.atoms().as_ptr());
            assert_eq!(source.bonds().as_ptr(), retained.bonds().as_ptr());
            assert_eq!(
                source.constraints().as_ptr(),
                retained.constraints().as_ptr()
            );
        }
        let expected = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(lhs_atom),
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Unchanged(DativeBondForm::default()),
            )],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(AromaticSystemForm::default()),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(MulticenterBondForm::default()),
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(NoncovalentBondForm::default()),
            )],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                ],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            constraints: vec![path(AtomId(0), AtomId(1))],
        });

        assert_eq!(source.normalize(), Ok(expected));
        assert_eq!(
            retained,
            shared.then(|| ReactionSpan::from_entries(entries))
        );
    }

    #[rstest]
    #[case::modified_equal_sides(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Modified { lhs: AtomForm::from_element(Element::C), rhs: AtomForm::from_element(Element::C) },
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        true
    )]
    #[case::different_element(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::N)),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::one_fails(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::both_fail_identical(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        true
    )]
    #[case::both_fail_different(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::N).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::both_fail_different_counts(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        false
    )]
    fn test_reaction_span_normalized_eq(
        #[case] left: ReactionSpanEntries,
        #[case] right: ReactionSpanEntries,
        #[case] expected: bool,
    ) {
        assert_eq!(
            ReactionSpan::from_entries(left).normalized_eq(&ReactionSpan::from_entries(right)),
            expected,
        );
    }

    #[rstest]
    fn test_reaction_span_reframe_by(#[values(false, true)] shared: bool) {
        let predicate = |value| Box::new(AtomConstraintForm::valence(NumForm::Lit(value)));
        let entries = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(
                    AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64])),
                ),
                EntitySpan::Unchanged(AtomForm::from_element(Element::N)),
            ],
            noncovalent: vec![(
                [AtomId(1), AtomId(0)],
                EntitySpan::Modified {
                    lhs: NoncovalentBondForm::default(),
                    rhs: NoncovalentBondForm::default(),
                },
            )],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::Relational(
                RelationalConstraint::NoncovalentBondEndsSatisfy {
                    bond: NoncovalentBondId(0),
                    predicates: [predicate(3), predicate(4)],
                },
            ))],
            ..Default::default()
        };
        let source = ReactionSpan::from_entries(entries.clone());
        let retained = shared.then(|| source.clone());
        let expected = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(
                    AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64])),
                ),
                EntitySpan::Unchanged(AtomForm::from_element(Element::N)),
            ],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                EntitySpan::Modified {
                    lhs: NoncovalentBondForm::default(),
                    rhs: NoncovalentBondForm::default(),
                },
            )],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::Relational(
                RelationalConstraint::NoncovalentBondEndsSatisfy {
                    bond: NoncovalentBondId(0),
                    predicates: [predicate(4), predicate(3)],
                },
            ))],
            ..Default::default()
        });
        let action = source.representative_action();
        let atom_buffer = source.atoms().as_ptr();

        let transported = source.reframe_by(&action).unwrap();

        assert_eq!(transported.atoms().as_ptr(), atom_buffer);
        assert_eq!(transported, expected);
        assert_eq!(
            retained,
            shared.then(|| ReactionSpan::from_entries(entries))
        );
    }

    #[rstest]
    fn test_reaction_span_reframe_by_error() {
        let source = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::N)),
            ],
            noncovalent: vec![(
                [AtomId(1), AtomId(0)],
                EntitySpan::Unchanged(NoncovalentBondForm::default()),
            )],
            ..Default::default()
        });
        let incomplete =
            ReactionSpan::from_entries(ReactionSpanEntries::default()).representative_action();

        assert_eq!(source.reframe_by(&incomplete), None);
    }

    #[rstest]
    fn test_reaction_span_reframe(#[values(false, true)] shared: bool) {
        let lhs = StereoBondForm::new(StereoKind::CisTrans, 0u32);
        let rhs = StereoBondForm::new(StereoKind::CisTrans, 1u32);
        let action = Permutation::from_image(&[3, 2, 1, 0]);
        let atoms = vec![EntitySpan::Unchanged(AtomForm::from_element(Element::C)); 6];
        let bonds = vec![
            (
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::from_order(2)),
            ),
            (
                AtomId(0),
                AtomId(5),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
            (
                AtomId(0),
                AtomId(3),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
            (
                AtomId(1),
                AtomId(4),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
            (
                AtomId(1),
                AtomId(2),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
        ];
        let mut entries = ReactionSpanEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(
                BondId(0),
                [5, 3, 4, 2]
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                EntitySpan::Modified {
                    lhs: lhs.clone(),
                    rhs: rhs.clone(),
                },
            )],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::Connected),
            ]))],
            ..Default::default()
        };
        entries.atoms[0] = EntitySpan::Modified {
            lhs: AtomForm::from_element(Element::C),
            rhs: AtomForm::from_element(Element::C),
        };
        entries.bonds[0].2 = EntitySpan::Modified {
            lhs: BondForm::from_order(2),
            rhs: BondForm::from_order(2),
        };
        let source = ReactionSpan::from_entries(entries.clone());
        let retained = shared.then(|| source.clone());
        let expected = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms,
            bonds,
            stereo_bonds: vec![(
                BondId(0),
                [2, 4, 3, 5]
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                EntitySpan::Modified {
                    lhs: lhs
                        .reframe_by(&action)
                        .expect("the block-preserving action is admissible"),
                    rhs: rhs
                        .reframe_by(&action)
                        .expect("the block-preserving action is admissible"),
                },
            )],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::Molecule(
                MoleculeConstraint::Connected,
            ))],
            ..Default::default()
        });

        assert_eq!(source.reframe(), Ok(expected));
        assert_eq!(
            retained,
            shared.then(|| ReactionSpan::from_entries(entries))
        );
    }

    #[rstest]
    #[case::aromatic_frame(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(2), AtomId(3), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(3), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(0), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1, 1, 1, 1])),
            )],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(2), AtomId(3), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(3), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(0), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
            ],
            aromatic: vec![(
                vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(0)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 2])),
            )],
            ..Default::default()
        },
        true
    )]
    #[case::different_element(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::N)),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::one_fails(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::both_fail_identical(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        true
    )]
    #[case::both_fail_equal_normal_forms(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Modified { lhs: AtomForm::from_element(Element::C), rhs: AtomForm::from_element(Element::C) },
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1])),
            )],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1])),
            )],
            ..Default::default()
        },
        true
    )]
    #[case::both_fail_different_frames(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1])),
            )],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            aromatic: vec![(
                vec![AtomId(1), AtomId(0), AtomId(2)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1])),
            )],
            ..Default::default()
        },
        false
    )]
    #[case::both_fail_different(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::N).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        false
    )]
    #[case::both_fail_different_counts(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
            ],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([]))),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            ..Default::default()
        },
        false
    )]
    fn test_reaction_span_framed_eq(
        #[case] left: ReactionSpanEntries,
        #[case] right: ReactionSpanEntries,
        #[case] expected: bool,
    ) {
        assert_eq!(
            ReactionSpan::from_entries(left).framed_eq(&ReactionSpan::from_entries(right)),
            expected,
        );
    }

    #[rstest]
    #[case::bond(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Removed(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Removed(BondForm::from_order(1)),
            )],
            ..Default::default()
        },
        Graph::new(2, &[[0, 1]]),
        vec![
            EntitySpan::Removed(AtomForm::from_element(Element::C)),
            EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
        ],
        vec![EntitySpan::Removed(BondForm::from_order(1))],
        Vec::new(),
    )]
    #[case::constraint(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Removed(AtomForm::from_element(Element::C))],
            constraints: vec![ConstraintSpan::Removed(Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::valence(NumForm::Lit(4)),
            ))],
            ..Default::default()
        },
        Graph::new(1, &[]),
        vec![EntitySpan::Removed(AtomForm::from_element(Element::C))],
        Vec::new(),
        vec![ConstraintSpan::Removed(Constraint::Atom(
            AtomId(0),
            AtomConstraintForm::valence(NumForm::Lit(4)),
        ))],
    )]
    #[case::constraint_copies(
        ReactionSpanEntries {
            constraints: vec![
                ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
                ConstraintSpan::Unchanged(Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)])),
            ],
            ..Default::default()
        },
        Graph::new(0, &[]),
        Vec::new(),
        Vec::new(),
        vec![
            ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
            ConstraintSpan::Unchanged(Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)])),
        ],
    )]
    fn test_reaction_span_try_from_entries(
        #[case] entries: ReactionSpanEntries,
        #[case] expected_graph: Graph,
        #[case] expected_atoms: Vec<EntitySpan<AtomForm>>,
        #[case] expected_bonds: Vec<EntitySpan<BondForm>>,
        #[case] expected_constraints: Vec<ConstraintSpan>,
    ) {
        let span = ReactionSpan::try_from_entries(entries).unwrap();

        assert_eq!(span.graph(), &expected_graph);
        assert_eq!(span.atoms(), expected_atoms);
        assert_eq!(span.bonds(), expected_bonds);
        assert_eq!(span.constraints(), expected_constraints);
    }

    #[rstest]
    fn test_reaction_span_remap() {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::N)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(2),
                EntitySpan::Removed(BondForm::from_order(1)),
            )],
            constraints: vec![ConstraintSpan::Removed(Constraint::Atom(
                AtomId(2),
                AtomConstraintForm::valence(NumForm::Lit(3)),
            ))],
            ..Default::default()
        });
        let correspondence = MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(vec![NodeId(2), NodeId(0), NodeId(1)]).unwrap(),
                Remapping::new(vec![EdgeId(0)]).unwrap(),
            ),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        );

        let remapped = span.clone().remap(&correspondence);

        assert_eq!(remapped.atoms()[0], span.atoms()[1]);
        assert_eq!(remapped.atoms()[1], span.atoms()[2]);
        assert_eq!(remapped.atoms()[2], span.atoms()[0]);
        assert_eq!(
            remapped.graph().edge_endpoints(EdgeId(0)),
            [NodeId(1), NodeId(2)]
        );
        assert_eq!(
            remapped.constraints(),
            &[ConstraintSpan::Removed(Constraint::Atom(
                AtomId(1),
                AtomConstraintForm::valence(NumForm::Lit(3)),
            ))]
        );
        let inverse = MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(vec![NodeId(1), NodeId(2), NodeId(0)]).unwrap(),
                Remapping::new(vec![EdgeId(0)]).unwrap(),
            ),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        );
        assert_eq!(remapped.remap(&inverse), span);
    }

    #[rstest]
    #[case::atoms(0)]
    #[case::bonds(1)]
    #[case::dative_bonds(2)]
    #[case::aromatic_systems(3)]
    #[case::multicenter_bonds(4)]
    #[case::noncovalent_bonds(5)]
    #[case::stereo_atoms(6)]
    #[case::stereo_bonds(7)]
    fn test_reaction_span_try_remap_error(#[case] kind: usize) {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::from_element(Element::C))],
            ..Default::default()
        });
        let correspondence = MoleculeRemapping::new(
            GraphRemapping::identity(1 + usize::from(kind == 0), usize::from(kind == 1)),
            Remapping::identity(usize::from(kind == 2)),
            Remapping::identity(usize::from(kind == 3)),
            Remapping::identity(usize::from(kind == 4)),
            Remapping::identity(usize::from(kind == 5)),
            Remapping::identity(usize::from(kind == 6)),
            Remapping::identity(usize::from(kind == 7)),
        );

        assert_eq!(span.try_remap(&correspondence), None);
    }

    #[fixture]
    fn fluoromethane_hydrolysis_entries() -> ReactionSpanEntries {
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Added(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(2),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
            ],
            ..Default::default()
        }
    }

    #[rstest]
    #[case::identity(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Added(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Removed(BondForm::from_order(1))),
                (AtomId(0), AtomId(2), EntitySpan::Added(BondForm::from_order(1))),
            ],
            ..Default::default()
        },
        MoleculeRemapping::new(
            GraphRemapping::identity(3, 2),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        ),
        true
    )]
    #[case::renumbered(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(2), EntitySpan::Added(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Removed(BondForm::from_order(1))),
            ],
            ..Default::default()
        },
        MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(vec![NodeId(2), NodeId(1), NodeId(0)]).unwrap(),
                Remapping::new(vec![EdgeId(1), EdgeId(0)]).unwrap(),
            ),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        ),
        true
    )]
    #[case::renumbered_identity(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(2), EntitySpan::Added(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Removed(BondForm::from_order(1))),
            ],
            ..Default::default()
        },
        MoleculeRemapping::new(
            GraphRemapping::identity(3, 2),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        ),
        false
    )]
    #[case::sulfur_added(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::S)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(2), EntitySpan::Added(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Removed(BondForm::from_order(1))),
            ],
            ..Default::default()
        },
        MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(vec![NodeId(2), NodeId(1), NodeId(0)]).unwrap(),
                Remapping::new(vec![EdgeId(1), EdgeId(0)]).unwrap(),
            ),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        ),
        false
    )]
    fn test_reaction_span_framed_eq_under(
        #[from(fluoromethane_hydrolysis_entries)] left: ReactionSpanEntries,
        #[case] right: ReactionSpanEntries,
        #[case] remapping: MoleculeRemapping,
        #[case] expected: bool,
    ) {
        assert_eq!(
            ReactionSpan::from_entries(left)
                .framed_eq_under(&ReactionSpan::from_entries(right), &remapping),
            expected,
        );
    }

    #[rstest]
    #[case::furan(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(2), AtomId(3), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(3), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(0), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![2, 1, 1, 1, 1])),
            )],
            ..Default::default()
        },
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(1), AtomId(2), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(2), AtomId(3), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(3), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
                (AtomId(0), AtomId(4), EntitySpan::Unchanged(BondForm::from_order(1))),
            ],
            aromatic: vec![(
                vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(0)],
                EntitySpan::Unchanged(AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 2])),
            )],
            ..Default::default()
        },
        MoleculeRemapping::new(
            GraphRemapping::identity(5, 5),
            Remapping::default(),
            Remapping::identity(1),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        )
    )]
    fn test_reaction_span_framed_eq_under_frame(
        #[case] left: ReactionSpanEntries,
        #[case] right: ReactionSpanEntries,
        #[case] remapping: MoleculeRemapping,
    ) {
        let left = ReactionSpan::from_entries(left);
        let right = ReactionSpan::from_entries(right);

        assert!(!left.normalized_eq(&right));
        assert!(left.framed_eq_under(&right, &remapping));
    }

    #[rstest]
    #[case::atoms(0)]
    #[case::bonds(1)]
    #[case::dative_bonds(2)]
    #[case::aromatic_systems(3)]
    #[case::multicenter_bonds(4)]
    #[case::noncovalent_bonds(5)]
    #[case::stereo_atoms(6)]
    #[case::stereo_bonds(7)]
    fn test_reaction_span_framed_eq_under_count_error(#[case] kind: usize) {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::from_element(Element::C))],
            ..Default::default()
        });
        let remapping = MoleculeRemapping::new(
            GraphRemapping::identity(1 + usize::from(kind == 0), usize::from(kind == 1)),
            Remapping::identity(usize::from(kind == 2)),
            Remapping::identity(usize::from(kind == 3)),
            Remapping::identity(usize::from(kind == 4)),
            Remapping::identity(usize::from(kind == 5)),
            Remapping::identity(usize::from(kind == 6)),
            Remapping::identity(usize::from(kind == 7)),
        );

        assert!(!span.framed_eq_under(&span, &remapping));
    }

    #[rstest]
    fn test_reaction_span_canonicalize() {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Removed(AtomForm::from_element(Element::N)),
            ],
            bonds: vec![(
                AtomId(1),
                AtomId(2),
                EntitySpan::Removed(BondForm::from_order(1)),
            )],
            ..Default::default()
        });

        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let context = CanonicalizeContext {
                automorphism_algorithm,
            };
            let canonical = span.clone().canonicalize(&context).unwrap();

            assert_eq!(
                canonical
                    .atoms()
                    .iter()
                    .take_while(|span| span.lhs().is_some())
                    .count(),
                2,
            );
            assert!(canonical
                .atoms()
                .iter()
                .skip(2)
                .all(|span| span.lhs().is_none()));
            assert_eq!(
                canonical.clone().canonicalize(&context),
                Ok(canonical.clone())
            );
            assert!(span.canonical_eq(&canonical, &context));
        }
    }

    #[rstest]
    #[case::invalid_reference(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        },
    )]
    #[case::parallel_bonds(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); 2],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Added(BondForm::from_order(2)),
                ),
            ],
            ..Default::default()
        },
        ReactionSpanIntegrityError::ParallelBonds {
            atoms: [AtomId(0), AtomId(1)],
        },
    )]
    fn test_reaction_span_from_entries_error(
        #[case] entries: ReactionSpanEntries,
        #[case] expected: ReactionSpanIntegrityError,
    ) {
        let panic = catch_unwind(|| ReactionSpan::from_entries(entries))
            .expect_err("invalid reaction span entries must panic");
        let message = panic
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| panic.downcast_ref::<&str>().copied())
            .expect("reaction span constructor panic must carry a message");

        assert_eq!(
            message,
            format!("invalid reaction span entries: {expected}")
        );
    }

    #[rstest]
    #[case::lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen);
                    2
                ],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        }),
    )]
    #[case::rhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); MAX_DEGREE + 1],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                (0..=MAX_DEGREE)
                    .map(|index| StereoLigand::new(
                        AtomId(index as u32),
                        StereoLigandKind::ImplicitHydrogen,
                    ))
                    .collect(),
                EntitySpan::Added(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::StereoFrameDegreeTooLarge {
            entity: Entity::StereoBond(StereoBondId(0)),
            degree: MAX_DEGREE + 1,
            maximum: MAX_DEGREE,
        }),
    )]
    fn test_reaction_span_from_entries_stereo_frame_error(
        #[case] entries: ReactionSpanEntries,
        #[case] expected: ReactionSpanIntegrityError,
    ) {
        let panic = catch_unwind(|| ReactionSpan::from_entries(entries))
            .expect_err("invalid reaction span entries must panic");
        let message = panic
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| panic.downcast_ref::<&str>().copied())
            .expect("reaction span constructor panic must carry a message");

        assert_eq!(
            message,
            format!("invalid reaction span entries: {expected}")
        );
    }

    #[rstest]
    #[case::bond_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            bonds: vec![(AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::default()))],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::dative_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            dative: vec![(
                vec![AtomId(1)],
                AtomId(0),
                EntitySpan::Unchanged(DativeBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::aromatic_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(AromaticSystemForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::multicenter_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(MulticenterBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::noncovalent_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            noncovalent: vec![([AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(NoncovalentBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::stereo_atom_site(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(1),
                Vec::new(),
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::stereo_atom_ligand_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::stereo_bond_site_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_bonds: vec![(
                BondId(0),
                Vec::new(),
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Bond(BondId(0)) },
    )]
    #[case::stereo_bond_ligand_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            bonds: vec![(AtomId(0), AtomId(0), EntitySpan::Unchanged(BondForm::default()))],
            stereo_bonds: vec![(
                BondId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::constraint_union(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::Molecule(
                MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::bond(BondForm::default()),
                },
            ))],
            ..Default::default()
        },
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(1)) },
    )]
    #[case::bond_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Added(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::bond_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::bond_interleaved_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Added(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(3)),
        }),
    )]
    #[case::dative_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            dative: vec![(
                vec![AtomId(0)],
                AtomId(1),
                EntitySpan::Unchanged(DativeBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::aromatic_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Added(AtomForm::default()),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(AromaticSystemForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::multicenter_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                EntitySpan::Unchanged(MulticenterBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(2)),
        }),
    )]
    #[case::noncovalent_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Added(AtomForm::default()),
            ],
            noncovalent: vec![([AtomId(0), AtomId(1)],
                EntitySpan::Unchanged(NoncovalentBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::stereo_atom_site_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Added(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(0),
                Vec::new(),
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(0)),
        }),
    )]
    #[case::stereo_atom_ligand_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Removed(BondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        }),
    )]
    #[case::stereo_bond_site_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Added(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                Vec::new(),
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Bond(BondId(0)),
        }),
    )]
    #[case::stereo_bond_site_interleaved_rhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); 3],
            bonds: vec![
                (AtomId(0), AtomId(1), EntitySpan::Unchanged(BondForm::default())),
                (AtomId(1), AtomId(2), EntitySpan::Removed(BondForm::default())),
                (AtomId(0), AtomId(2), EntitySpan::Unchanged(BondForm::default())),
            ],
            stereo_bonds: vec![(
                BondId(1),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                ],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Bond(BondId(2)),
        }),
    )]
    #[case::stereo_bond_ligand_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Removed(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            ), (
                AtomId(0),
                AtomId(2),
                EntitySpan::Removed(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                ],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(2)),
        }),
    )]
    #[case::constraint_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Added(AtomForm::default())],
            constraints: vec![ConstraintSpan::Unchanged(Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::valence(NumForm::Lit(4)),
            ))],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(0)),
        }),
    )]
    #[case::parallel_bonds_removed_and_added(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); 2],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Added(BondForm::from_order(2)),
                ),
            ],
            ..Default::default()
        },
        ReactionSpanIntegrityError::ParallelBonds {
            atoms: [AtomId(0), AtomId(1)],
        },
    )]
    #[case::parallel_bonds_reversed_endpoints(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); 2],
            bonds: vec![
                (
                    AtomId(1),
                    AtomId(0),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Added(BondForm::from_order(2)),
                ),
            ],
            ..Default::default()
        },
        ReactionSpanIntegrityError::ParallelBonds {
            atoms: [AtomId(0), AtomId(1)],
        },
    )]
    #[case::self_loop_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            bonds: vec![(
                AtomId(0),
                AtomId(0),
                EntitySpan::Removed(BondForm::from_order(1)),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::DuplicateAtom {
            entity: Entity::Bond(BondId(0)),
            atom: AtomId(0),
        }),
    )]
    #[case::self_loop_rhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            bonds: vec![(
                AtomId(0),
                AtomId(0),
                EntitySpan::Added(BondForm::from_order(1)),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::DuplicateAtom {
            entity: Entity::Bond(BondId(0)),
            atom: AtomId(0),
        }),
    )]
    #[case::parallel_bonds_unchanged(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); 2],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(0),
                    AtomId(1),
                    EntitySpan::Unchanged(BondForm::from_order(2)),
                ),
            ],
            ..Default::default()
        },
        ReactionSpanIntegrityError::ParallelBonds {
            atoms: [AtomId(0), AtomId(1)],
        },
    )]
    fn test_reaction_span_try_from_entries_error(
        #[case] entries: ReactionSpanEntries,
        #[case] expected: ReactionSpanIntegrityError,
    ) {
        assert_eq!(ReactionSpan::try_from_entries(entries), Err(expected));
    }

    #[rstest]
    #[case::atom_unchanged_duplicate_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen);
                    2
                ],
                EntitySpan::Unchanged(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        }),
    )]
    #[case::atom_added_duplicate_rhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default())],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen);
                    2
                ],
                EntitySpan::Added(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        }),
    )]
    #[case::atom_removed_maximum_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); MAX_DEGREE + 1],
            stereo_atoms: vec![(
                AtomId(0),
                (0..=MAX_DEGREE)
                    .map(|index| StereoLigand::new(
                        AtomId(index as u32),
                        StereoLigandKind::ImplicitHydrogen,
                    ))
                    .collect(),
                EntitySpan::Removed(StereoAtomForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::StereoFrameDegreeTooLarge {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            degree: MAX_DEGREE + 1,
            maximum: MAX_DEGREE,
        }),
    )]
    #[case::atom_modified_maximum_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); MAX_DEGREE + 1],
            stereo_atoms: vec![(
                AtomId(0),
                (0..=MAX_DEGREE)
                    .map(|index| StereoLigand::new(
                        AtomId(index as u32),
                        StereoLigandKind::ImplicitHydrogen,
                    ))
                    .collect(),
                EntitySpan::Modified {
                    lhs: StereoAtomForm::default(),
                    rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                },
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::StereoFrameDegreeTooLarge {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            degree: MAX_DEGREE + 1,
            maximum: MAX_DEGREE,
        }),
    )]
    #[case::bond_unchanged_duplicate_lhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen);
                    2
                ],
                EntitySpan::Unchanged(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoBond(StereoBondId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        }),
    )]
    #[case::bond_added_duplicate_rhs(
        ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::default()),
                EntitySpan::Unchanged(AtomForm::default()),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen);
                    2
                ],
                EntitySpan::Added(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Rhs(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoBond(StereoBondId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        }),
    )]
    #[case::bond_removed_maximum_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); MAX_DEGREE + 1],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                (0..=MAX_DEGREE)
                    .map(|index| StereoLigand::new(
                        AtomId(index as u32),
                        StereoLigandKind::ImplicitHydrogen,
                    ))
                    .collect(),
                EntitySpan::Removed(StereoBondForm::default()),
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::StereoFrameDegreeTooLarge {
            entity: Entity::StereoBond(StereoBondId(0)),
            degree: MAX_DEGREE + 1,
            maximum: MAX_DEGREE,
        }),
    )]
    #[case::bond_modified_maximum_lhs(
        ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::default()); MAX_DEGREE + 1],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::default()),
            )],
            stereo_bonds: vec![(
                BondId(0),
                (0..=MAX_DEGREE)
                    .map(|index| StereoLigand::new(
                        AtomId(index as u32),
                        StereoLigandKind::ImplicitHydrogen,
                    ))
                    .collect(),
                EntitySpan::Modified {
                    lhs: StereoBondForm::default(),
                    rhs: StereoBondForm::new(StereoKind::CisTrans, 0u32),
                },
            )],
            ..Default::default()
        },
        ReactionSpanIntegrityError::Lhs(MoleculeIntegrityError::StereoFrameDegreeTooLarge {
            entity: Entity::StereoBond(StereoBondId(0)),
            degree: MAX_DEGREE + 1,
            maximum: MAX_DEGREE,
        }),
    )]
    fn test_reaction_span_try_from_entries_stereo_frame_error(
        #[case] entries: ReactionSpanEntries,
        #[case] expected: ReactionSpanIntegrityError,
    ) {
        assert_eq!(ReactionSpan::try_from_entries(entries), Err(expected));
    }

    #[rstest]
    #[case::atom(
        Constraint::Atom(AtomId(0), AtomConstraintForm::valence(NumForm::Lit(4))),
        Entity::Atom(AtomId(0))
    )]
    #[case::bond(
        Constraint::Bond(BondId(0), BondConstraintForm::aromatic(false)),
        Entity::Bond(BondId(0))
    )]
    #[case::dative_bond(
        Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(false)),
        Entity::DativeBond(DativeBondId(0))
    )]
    #[case::aromatic_system(
        Constraint::AromaticSystem(
            AromaticSystemId(0),
            AromaticSystemConstraintForm::electron_count(NumForm::Lit(2)),
        ),
        Entity::AromaticSystem(AromaticSystemId(0))
    )]
    #[case::multicenter_bond(
        Constraint::MulticenterBond(
            MulticenterBondId(0),
            MulticenterBondConstraintForm::electron_count(NumForm::Lit(2)),
        ),
        Entity::MulticenterBond(MulticenterBondId(0))
    )]
    #[case::noncovalent_bond(
        Constraint::NoncovalentBond(
            NoncovalentBondId(0),
            NoncovalentBondConstraintForm::intramolecular(true),
        ),
        Entity::NoncovalentBond(NoncovalentBondId(0))
    )]
    #[case::stereo_atom(
        Constraint::StereoAtom(
            StereoAtomId(0),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined),
        ),
        Entity::StereoAtom(StereoAtomId(0))
    )]
    #[case::stereo_bond(
        Constraint::StereoBond(
            StereoBondId(0),
            StereoKind::CisTrans,
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined),
        ),
        Entity::StereoBond(StereoBondId(0))
    )]
    fn test_reaction_span_try_from_entries_constraint_error(
        #[case] constraint: Constraint,
        #[case] entity: Entity,
    ) {
        let entries = ReactionSpanEntries {
            constraints: vec![ConstraintSpan::Unchanged(constraint)],
            ..Default::default()
        };

        assert_eq!(
            ReactionSpan::try_from_entries(entries),
            Err(ReactionSpanIntegrityError::InvalidReference { entity }),
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::unchanged_added(
        ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Connected)),
    )]
    #[case::unchanged_removed(
        ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Connected)),
    )]
    #[case::added_removed(
        ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Connected)),
    )]
    #[case::unchanged_added_equivalent(
        ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Added(Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)])),
    )]
    #[case::unchanged_removed_equivalent(
        ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Removed(Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)])),
    )]
    #[case::added_removed_equivalent(
        ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Connected)),
        ConstraintSpan::Removed(Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)])),
    )]
    fn test_reaction_span_try_from_entries_constraint_state_error(
        #[case] first: ConstraintSpan,
        #[case] second: ConstraintSpan,
    ) {
        let constraint = match &second {
            ConstraintSpan::Unchanged(constraint)
            | ConstraintSpan::Added(constraint)
            | ConstraintSpan::Removed(constraint) => constraint.clone(),
        };
        let entries = ReactionSpanEntries {
            constraints: vec![first, second],
            ..Default::default()
        };

        assert_eq!(
            ReactionSpan::try_from_entries(entries),
            Err(ReactionSpanIntegrityError::ConflictingConstraintSpans { constraint }),
        );
    }

    #[rstest]
    #[case::invalid(
        ReactionSpanIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(3)) },
        "reaction span entries reference unavailable atom 3",
    )]
    #[case::parallel_bonds(
        ReactionSpanIntegrityError::ParallelBonds { atoms: [AtomId(0), AtomId(1)] },
        "bond: parallel bonds on atoms [AtomId(0), AtomId(1)]",
    )]
    #[case::conflicting_constraint_spans(
        ReactionSpanIntegrityError::ConflictingConstraintSpans {
            constraint: Constraint::Molecule(MoleculeConstraint::Connected),
        },
        "constraint spans give Molecule(Connected) more than one state",
    )]
    fn test_reaction_span_entries_error_display(
        #[case] error: ReactionSpanIntegrityError,
        #[case] expected: &str,
    ) {
        assert_eq!(error.to_string(), expected);
    }

    #[rstest]
    #[case::adjacent(1)]
    #[case::sparse(4)]
    fn test_reaction_to_reaction_span_stereo_replacement(
        #[case] added: u32,
        #[values(false, true)] explicit_constraint_removal: bool,
    ) {
        let atoms = vec![AtomForm::from_element(Element::C); 6];
        let bonds: Vec<_> = (0..6)
            .flat_map(|a| {
                ((a + 1)..6).map(move |b| (AtomId(a), AtomId(b), BondForm::from_order(1)))
            })
            .collect();
        let atom_ligands: Vec<_> = [1, 2, 3, 4]
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .to_vec();
        let bond_ligands: Vec<_> = [2, 3, 4, 5]
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .to_vec();
        let added_atom_ligands: Vec<_> = [0, 2, 3, 4]
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .to_vec();
        let added_bond_ligands: Vec<_> = [1, 3, 4, 5]
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .to_vec();
        let atom_constraint = StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(
            Stereogenicity::Stereogenic,
        ));
        let bond_constraint = StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
            Stereogenicity::Stereogenic,
        ));
        let old_constraint = Constraint::Or(vec![
            Constraint::StereoAtom(
                StereoAtomId(0),
                StereoKind::Tetrahedral,
                atom_constraint.clone(),
            ),
            Constraint::StereoBond(
                StereoBondId(0),
                StereoKind::CisTrans,
                bond_constraint.clone(),
            ),
        ]);
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(
                AtomId(0),
                atom_ligands.clone(),
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            stereo_bonds: vec![(
                BondId(0),
                bond_ligands.clone(),
                StereoBondForm::new(StereoKind::CisTrans, 0_u32),
            )],
            constraints: Constraints::from(old_constraint.clone()),
            ..Default::default()
        });
        let mut deltas = Deltas::from_iter([
            Delta::StereoAtom(StereoAtomDelta::ModifyField {
                id: StereoAtomId(0),
                change: StereoAtomFieldChange::Configuration {
                    old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32),
                    new: StereoConfigurationForm::kinded(StereoKind::Axial, 1_u32),
                },
            }),
            Delta::StereoBond(StereoBondDelta::ModifyField {
                id: StereoBondId(0),
                change: StereoBondFieldChange::Configuration {
                    old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32),
                    new: StereoConfigurationForm::kinded(StereoKind::Axial, 1_u32),
                },
            }),
            Delta::StereoAtom(StereoAtomDelta::Add {
                id: StereoAtomId(added),
                site: AtomId(1),
                ligands: added_atom_ligands.clone(),
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
            }),
            Delta::StereoBond(StereoBondDelta::Add {
                id: StereoBondId(added),
                site: BondId(1),
                ligands: added_bond_ligands.clone(),
                attributes: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
            }),
            Delta::Constraint(ConstraintDelta::Add(Constraint::Or(vec![
                Constraint::StereoAtom(StereoAtomId(0), StereoKind::Axial, atom_constraint.clone()),
                Constraint::StereoBond(StereoBondId(0), StereoKind::Axial, bond_constraint.clone()),
            ]))),
            Delta::Constraint(ConstraintDelta::Add(Constraint::Or(vec![
                Constraint::StereoAtom(
                    StereoAtomId(added),
                    StereoKind::Tetrahedral,
                    atom_constraint.clone(),
                ),
                Constraint::StereoBond(
                    StereoBondId(added),
                    StereoKind::CisTrans,
                    bond_constraint.clone(),
                ),
            ]))),
        ]);
        if explicit_constraint_removal {
            deltas.push(Delta::Constraint(ConstraintDelta::Remove(
                old_constraint.clone(),
            )));
        }
        let reaction = Reaction::new(lhs.clone(), deltas);
        let expected = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: atoms.into_iter().map(EntitySpan::Unchanged).collect(),
            bonds: bonds
                .into_iter()
                .map(|(a, b, form)| (a, b, EntitySpan::Unchanged(form)))
                .collect(),
            stereo_atoms: vec![
                (
                    AtomId(0),
                    atom_ligands.clone(),
                    EntitySpan::Removed(StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32)),
                ),
                (
                    AtomId(1),
                    added_atom_ligands,
                    EntitySpan::Added(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32)),
                ),
                (
                    AtomId(0),
                    atom_ligands,
                    EntitySpan::Added(StereoAtomForm::new(StereoKind::Axial, 1_u32)),
                ),
            ],
            stereo_bonds: vec![
                (
                    BondId(0),
                    bond_ligands.clone(),
                    EntitySpan::Removed(StereoBondForm::new(StereoKind::CisTrans, 0_u32)),
                ),
                (
                    BondId(1),
                    added_bond_ligands,
                    EntitySpan::Added(StereoBondForm::new(StereoKind::CisTrans, 1_u32)),
                ),
                (
                    BondId(0),
                    bond_ligands,
                    EntitySpan::Added(StereoBondForm::new(StereoKind::Axial, 1_u32)),
                ),
            ],
            constraints: vec![
                ConstraintSpan::Removed(old_constraint),
                ConstraintSpan::Added(Constraint::Or(vec![
                    Constraint::StereoAtom(
                        StereoAtomId(1),
                        StereoKind::Tetrahedral,
                        atom_constraint.clone(),
                    ),
                    Constraint::StereoBond(
                        StereoBondId(1),
                        StereoKind::CisTrans,
                        bond_constraint.clone(),
                    ),
                ])),
                ConstraintSpan::Added(Constraint::Or(vec![
                    Constraint::StereoAtom(StereoAtomId(2), StereoKind::Axial, atom_constraint),
                    Constraint::StereoBond(StereoBondId(2), StereoKind::Axial, bond_constraint),
                ])),
            ],
            ..Default::default()
        });
        assert_eq!(reaction.to_reaction_span(), Ok(expected.clone()));
        let occurrence = MoleculeCorrespondence::new(
            Correspondence::identity(6),
            Correspondence::identity(15),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::identity(1),
            Correspondence::identity(1),
        );
        let replay = expected.to_reaction();
        let mut expected_product = expected.rhs();
        *expected_product.constraints_mut() = expected_product
            .raw_constraints()
            .clone()
            .normalize()
            .unwrap();
        for reaction in [&reaction, &replay] {
            let (mut product, witness) = reaction
                .tracked_apply_at(&lhs, &occurrence)
                .unwrap()
                .unwrap();
            *product.constraints_mut() = product.raw_constraints().clone().normalize().unwrap();
            assert_eq!(product, expected_product);
            assert_eq!(witness, expected.correspondence());
        }
        assert_eq!(
            expected.to_reaction().to_reaction_span(),
            Ok(expected.clone())
        );
        assert_eq!(
            reaction
                .reverse()
                .unwrap()
                .to_reaction_span()
                .unwrap()
                .rhs(),
            lhs
        );
    }

    #[rstest]
    fn test_reaction_to_reaction_span() {
        assert_eq!(
            Reaction::new(
                Molecule::from_entries(MoleculeEntries {
                    atoms: vec![
                        AtomForm::from_element(Element::C),
                        AtomForm::from_element(Element::C),
                        AtomForm::from_element(Element::F),
                        AtomForm::from_element(Element::Cl),
                    ],
                    bonds: vec![
                        (AtomId(0), AtomId(3), BondForm::from_order(1)),
                        (AtomId(0), AtomId(1), BondForm::from_order(1)),
                        (AtomId(1), AtomId(2), BondForm::from_order(1)),
                    ],
                    dative: vec![(vec![AtomId(2)], AtomId(1), DativeBondForm::default(),)],
                    aromatic: vec![(
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        AromaticSystemForm::default(),
                    )],
                    multicenter: vec![(
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        MulticenterBondForm::default(),
                    )],
                    noncovalent: vec![([AtomId(0), AtomId(2)], NoncovalentBondForm::default(),)],
                    stereo_atoms: vec![(
                        AtomId(2),
                        vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        ],
                        StereoAtomForm::default(),
                    )],
                    stereo_bonds: vec![(
                        BondId(2),
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                        ],
                        StereoBondForm::default(),
                    )],
                    constraints: Constraints::from_iter([
                        Constraint::Molecule(MoleculeConstraint::Path {
                            start: AtomId(0),
                            end: AtomId(1),
                            expr: PathExpr::repeat(
                                PathExpr::bond(BondForm::default()),
                                NumForm::RangeFrom(1),
                            ),
                        }),
                        Constraint::Molecule(MoleculeConstraint::Path {
                            start: AtomId(1),
                            end: AtomId(2),
                            expr: PathExpr::repeat(
                                PathExpr::bond(BondForm::default()),
                                NumForm::RangeFrom(1),
                            ),
                        }),
                    ]),
                }),
                Deltas::from_iter([
                    Delta::Atom(AtomDelta::Remove {
                        id: AtomId(2),
                        attributes: AtomForm::from_element(Element::F),
                    }),
                    Delta::Atom(AtomDelta::Add {
                        id: AtomId(4),
                        attributes: AtomForm::from_element(Element::O),
                    }),
                    Delta::Bond(BondDelta::Remove {
                        id: BondId(2),
                        atoms: [AtomId(1), AtomId(2)],
                        attributes: BondForm::from_order(1),
                    }),
                    Delta::Bond(BondDelta::Add {
                        id: BondId(3),
                        atoms: [AtomId(1), AtomId(4)],
                        attributes: BondForm::from_order(1),
                    }),
                    Delta::DativeBond(DativeBondDelta::Remove {
                        id: DativeBondId(0),
                        donors: vec![AtomId(2)],
                        acceptor: AtomId(1),
                        attributes: DativeBondForm::default(),
                    }),
                    Delta::DativeBond(DativeBondDelta::Add {
                        id: DativeBondId(1),
                        donors: vec![AtomId(4)],
                        acceptor: AtomId(1),
                        attributes: DativeBondForm::default(),
                    }),
                    Delta::AromaticSystem(AromaticSystemDelta::Remove {
                        id: AromaticSystemId(0),
                        atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
                        attributes: AromaticSystemForm::default(),
                    }),
                    Delta::AromaticSystem(AromaticSystemDelta::Add {
                        id: AromaticSystemId(1),
                        atoms: vec![AtomId(0), AtomId(1), AtomId(4)],
                        attributes: AromaticSystemForm::default(),
                    }),
                    Delta::MulticenterBond(MulticenterBondDelta::Remove {
                        id: MulticenterBondId(0),
                        atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
                        attributes: MulticenterBondForm::default(),
                    }),
                    Delta::MulticenterBond(MulticenterBondDelta::Add {
                        id: MulticenterBondId(1),
                        atoms: vec![AtomId(0), AtomId(1), AtomId(4)],
                        attributes: MulticenterBondForm::default(),
                    }),
                    Delta::NoncovalentBond(NoncovalentBondDelta::Remove {
                        id: NoncovalentBondId(0),
                        atoms: [AtomId(0), AtomId(2)],
                        attributes: NoncovalentBondForm::default(),
                    }),
                    Delta::NoncovalentBond(NoncovalentBondDelta::Add {
                        id: NoncovalentBondId(1),
                        atoms: [AtomId(0), AtomId(4)],
                        attributes: NoncovalentBondForm::default(),
                    }),
                    Delta::StereoAtom(StereoAtomDelta::Remove {
                        id: StereoAtomId(0),
                        site: AtomId(2),
                        ligands: vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        ],
                        attributes: StereoAtomForm::default(),
                    }),
                    Delta::StereoAtom(StereoAtomDelta::Add {
                        id: StereoAtomId(1),
                        site: AtomId(4),
                        ligands: vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                        ],
                        attributes: StereoAtomForm::default(),
                    }),
                    Delta::StereoBond(StereoBondDelta::Remove {
                        id: StereoBondId(0),
                        site: BondId(2),
                        ligands: vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                        ],
                        attributes: StereoBondForm::default(),
                    }),
                    Delta::StereoBond(StereoBondDelta::Add {
                        id: StereoBondId(1),
                        site: BondId(3),
                        ligands: vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                        ],
                        attributes: StereoBondForm::default(),
                    }),
                    Delta::Constraint(ConstraintDelta::Remove(Constraint::Molecule(
                        MoleculeConstraint::Path {
                            start: AtomId(1),
                            end: AtomId(2),
                            expr: PathExpr::repeat(
                                PathExpr::bond(BondForm::default()),
                                NumForm::RangeFrom(1),
                            ),
                        },
                    ))),
                    Delta::Constraint(ConstraintDelta::Add(Constraint::Molecule(
                        MoleculeConstraint::Path {
                            start: AtomId(1),
                            end: AtomId(4),
                            expr: PathExpr::repeat(
                                PathExpr::bond(BondForm::default()),
                                NumForm::RangeFrom(1),
                            ),
                        },
                    ))),
                ]),
            )
            .to_reaction_span(),
            Ok(ReactionSpan::from_entries(ReactionSpanEntries {
                atoms: vec![
                    EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                    EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                    EntitySpan::Removed(AtomForm::from_element(Element::F)),
                    EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
                    EntitySpan::Added(AtomForm::from_element(Element::O)),
                ],
                bonds: vec![
                    (
                        AtomId(0),
                        AtomId(3),
                        EntitySpan::Unchanged(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(0),
                        AtomId(1),
                        EntitySpan::Unchanged(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(1),
                        AtomId(2),
                        EntitySpan::Removed(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(1),
                        AtomId(4),
                        EntitySpan::Added(BondForm::from_order(1)),
                    ),
                ],
                dative: vec![
                    (
                        vec![AtomId(2)],
                        AtomId(1),
                        EntitySpan::Removed(DativeBondForm::default()),
                    ),
                    (
                        vec![AtomId(4)],
                        AtomId(1),
                        EntitySpan::Added(DativeBondForm::default()),
                    ),
                ],
                aromatic: vec![
                    (
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        EntitySpan::Removed(AromaticSystemForm::default()),
                    ),
                    (
                        vec![AtomId(0), AtomId(1), AtomId(4)],
                        EntitySpan::Added(AromaticSystemForm::default()),
                    ),
                ],
                multicenter: vec![
                    (
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        EntitySpan::Removed(MulticenterBondForm::default()),
                    ),
                    (
                        vec![AtomId(0), AtomId(1), AtomId(4)],
                        EntitySpan::Added(MulticenterBondForm::default()),
                    ),
                ],
                noncovalent: vec![
                    (
                        [AtomId(0), AtomId(2)],
                        EntitySpan::Removed(NoncovalentBondForm::default()),
                    ),
                    (
                        [AtomId(0), AtomId(4)],
                        EntitySpan::Added(NoncovalentBondForm::default()),
                    ),
                ],
                stereo_atoms: vec![
                    (
                        AtomId(2),
                        vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        ],
                        EntitySpan::Removed(StereoAtomForm::default()),
                    ),
                    (
                        AtomId(4),
                        vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                        ],
                        EntitySpan::Added(StereoAtomForm::default()),
                    ),
                ],
                stereo_bonds: vec![
                    (
                        BondId(2),
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                        ],
                        EntitySpan::Removed(StereoBondForm::default()),
                    ),
                    (
                        BondId(3),
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                        ],
                        EntitySpan::Added(StereoBondForm::default()),
                    ),
                ],
                constraints: vec![
                    ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                    ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(2),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                    ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(4),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                ],
            })),
        );
    }

    #[rstest]
    #[case::constraint(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                constraints: Constraints::from(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(1),
                    attributes: AtomForm::from_element(Element::O),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
                Delta::Constraint(ConstraintDelta::Remove(Constraint::Molecule(
                    MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    },
                ))),
            ]),
        ),
        ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Removed(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Removed(BondForm::from_order(1)),
            )],
            constraints: vec![ConstraintSpan::Removed(Constraint::Molecule(
                MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                },
            ))],
            ..Default::default()
        }),
    )]
    #[case::non_normal_constraint_removed(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                constraints: Constraints::from(Constraint::And(vec![Constraint::Molecule(
                    MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    },
                )])),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Constraint(ConstraintDelta::Remove(Constraint::And(
                vec![Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })],
            )))]),
        ),
        ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            )],
            constraints: vec![ConstraintSpan::Removed(Constraint::Molecule(
                MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                },
            ))],
            ..Default::default()
        }),
    )]
    #[case::normalized_equal_constraints_removed(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C)],
                constraints: Constraints::from_iter([
                    Constraint::Molecule(MoleculeConstraint::Connected),
                    Constraint::And(vec![Constraint::Molecule(MoleculeConstraint::Connected)]),
                ]),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Constraint(ConstraintDelta::Remove(Constraint::Molecule(
                MoleculeConstraint::Connected,
            )))]),
        ),
        ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![EntitySpan::Unchanged(AtomForm::from_element(Element::C))],
            constraints: vec![ConstraintSpan::Removed(Constraint::Molecule(
                MoleculeConstraint::Connected,
            ))],
            ..Default::default()
        }),
    )]
    fn test_reaction_to_reaction_span_constraint(
        #[case] reaction: Reaction,
        #[case] expected: ReactionSpan,
    ) {
        assert_eq!(reaction.to_reaction_span(), Ok(expected));
    }

    #[rstest]
    fn test_reaction_to_reaction_span_constraint_error() {
        let constraint = Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        });
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                constraints: Constraints::from(constraint),
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(1),
                    attributes: AtomForm::from_element(Element::O),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        );

        assert_eq!(reaction.to_reaction_span(), Err(Contradiction));
    }

    #[rstest]
    #[case::bond_order_mismatch(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::ModifyField {
                id: BondId(0),
                change: BondFieldChange::Order {
                    old: NumForm::Lit(2),
                    new: NumForm::Lit(3),
                },
            })]),
        )
    )]
    #[case::removed_and_added_same_endpoints(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
                Delta::Bond(BondDelta::Add {
                    id: BondId(1),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(2),
                }),
            ]),
        )
    )]
    fn test_reaction_to_reaction_span_error(#[case] reaction: Reaction) {
        assert_eq!(reaction.to_reaction_span(), Err(Contradiction));
    }

    #[rstest]
    fn test_reaction_span_right(substitution_reaction: Reaction) {
        let span = substitution_reaction.to_reaction_span().unwrap();
        assert_eq!(
            span.atoms(),
            [
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Removed(AtomForm::from_element(Element::O)),
                EntitySpan::Added(AtomForm::from_element(Element::N)),
            ],
        );
        assert_eq!(
            span.bonds(),
            [
                EntitySpan::Removed(BondForm::from_order(1)),
                EntitySpan::Added(BondForm::from_order(1)),
            ],
        );
        assert_eq!(
            span.rhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
        );
    }

    #[rstest]
    fn test_reaction_span_left(substitution_reaction: Reaction) {
        let span = substitution_reaction.to_reaction_span().unwrap();
        assert_eq!(
            span.lhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
        );
    }

    #[rstest]
    #[case::empty(vec![], vec![], vec![])]
    #[case::unchanged(
        vec![ConstraintSpan::Unchanged(Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)))],
        vec![Constraint::Atom(AtomId(1), AtomConstraintForm::valence(3))],
        vec![Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3))],
    )]
    #[case::added(
        vec![ConstraintSpan::Added(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(3)))],
        vec![],
        vec![Constraint::Atom(AtomId(1), AtomConstraintForm::valence(3))],
    )]
    #[case::removed(
        vec![ConstraintSpan::Removed(Constraint::Atom(AtomId(3), AtomConstraintForm::valence(3)))],
        vec![Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3))],
        vec![],
    )]
    fn test_reaction_span_project_constraints(
        #[case] constraints: Vec<ConstraintSpan>,
        #[case] lhs_constraints: Vec<Constraint>,
        #[case] rhs_constraints: Vec<Constraint>,
    ) {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Added(AtomForm::from_element(Element::N)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::S)),
            ],
            constraints,
            ..Default::default()
        });

        assert_eq!(
            span.lhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::S),
                ],
                constraints: lhs_constraints.into(),
                ..Default::default()
            }),
        );
        assert_eq!(
            span.rhs(),
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                    AtomForm::from_element(Element::O),
                ],
                constraints: rhs_constraints.into(),
                ..Default::default()
            }),
        );
    }

    #[rstest]
    #[case::order_change(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::ModifyField {
                id: BondId(0),
                change: BondFieldChange::Order {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(2),
                },
            })]),
        ),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(2))],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
    )]
    #[case::substitution(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(1),
                    attributes: AtomForm::from_element(Element::O),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
                Delta::Atom(AtomDelta::Add {
                    id: AtomId(2),
                    attributes: AtomForm::from_element(Element::N),
                }),
                Delta::Bond(BondDelta::Add {
                    id: BondId(1),
                    atoms: [AtomId(2), AtomId(0)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        ),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
    )]
    #[case::stereo_atom(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                    AtomForm::from_element(Element::Br),
                    AtomForm::from_element(Element::I),
                ],
                bonds: (1..=4)
                    .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                )],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::Remove {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            })]),
        ),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
                AtomForm::from_element(Element::I),
            ],
            bonds: (1..=4)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
                AtomForm::from_element(Element::I),
            ],
            bonds: (1..=4)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        }),
    )]
    fn test_reaction_reverse(
        #[case] forward: Reaction,
        #[case] expected_reactant: Molecule,
        #[case] expected_product: Molecule,
    ) {
        // The reverse reaction's reactant is the forward product; its product is the forward
        // reactant.
        let reverse = forward.reverse().unwrap();
        let span = reverse.to_reaction_span().unwrap();
        assert_eq!(span.lhs(), expected_reactant);
        assert_eq!(span.rhs(), expected_product);
        assert_eq!(
            reverse.reverse().unwrap().to_reaction_span().unwrap(),
            forward.to_reaction_span().unwrap(),
        );
    }

    #[rstest]
    #[case::unchanged(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                constraints: Constraints::from(Constraint::Molecule(MoleculeConstraint::Connected)),
                ..Default::default()
            }),
            Deltas::new(),
        ),
        vec![ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Connected))],
    )]
    #[case::added(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Constraint(ConstraintDelta::Add(
                Constraint::Molecule(MoleculeConstraint::Connected),
            ))]),
        ),
        vec![ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Connected))],
    )]
    #[case::removed(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                constraints: Constraints::from(Constraint::Molecule(MoleculeConstraint::Connected)),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Constraint(ConstraintDelta::Remove(
                Constraint::Molecule(MoleculeConstraint::Connected),
            ))]),
        ),
        vec![ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Connected))],
    )]
    fn test_reaction_span_constraints(
        #[case] reaction: Reaction,
        #[case] expected: Vec<ConstraintSpan>,
    ) {
        assert_eq!(
            reaction.to_reaction_span().unwrap().constraints(),
            expected.as_slice(),
        );
    }

    #[rstest]
    #[case::helium(
        Reaction::new(mol_dsl!(r#"{:atoms ["He"]}"#), Deltas::default()),
        [1, 0, 0, 0, 0, 0, 0, 0]
    )]
    #[case::atom_added(
        Reaction::new(
            mol_dsl!(r#"{:atoms ["C"]}"#),
            Deltas::from_iter([Delta::Atom(AtomDelta::Add {
                id: AtomId(1),
                attributes: AtomForm::from_element(Element::O),
            })]),
        ),
        [2, 0, 0, 0, 0, 0, 0, 0]
    )]
    #[case::atom_removed(
        Reaction::new(
            mol_dsl!(r#"{:atoms ["C" "O"]}"#),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(1),
                attributes: AtomForm::from_element(Element::O),
            })]),
        ),
        [2, 0, 0, 0, 0, 0, 0, 0]
    )]
    #[case::ethane(
        Reaction::new(
            mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            Deltas::default(),
        ),
        [2, 1, 0, 0, 0, 0, 0, 0]
    )]
    #[case::ammonia_borane(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["N" "B"] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#
            ),
            Deltas::default(),
        ),
        [2, 0, 1, 0, 0, 0, 0, 0]
    )]
    #[case::benzene(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["C" "C" "C" "C" "C" "C"]
                    :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [0 5 "1"]]
                    :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}"#
            ),
            Deltas::default(),
        ),
        [6, 6, 0, 1, 0, 0, 0, 0]
    )]
    #[case::diborane(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["B" "B" "H" "H"]
                    :multicenter-bonds [{:atoms [0 2 1] :attrs "[1,1,0]"}
                                        {:atoms [0 3 1] :attrs "[0,1,1]"}]}"#
            ),
            Deltas::default(),
        ),
        [4, 0, 0, 0, 2, 0, 0, 0]
    )]
    #[case::water_dimer(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["O" "H" "H" "O" "H" "H"]
                    :bonds [[0 1 "1"] [0 2 "1"] [3 4 "1"] [3 5 "1"]]
                    :noncovalent-bonds [{:atoms [1 3] :attrs "Hbd"}]}"#
            ),
            Deltas::default(),
        ),
        [6, 4, 0, 0, 0, 1, 0, 0]
    )]
    #[case::bromochlorofluoroiodomethane(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["C" "F" "Cl" "Br" "I"]
                    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
                    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]}"#
            ),
            Deltas::default(),
        ),
        [5, 4, 0, 0, 0, 0, 1, 0]
    )]
    #[case::but_2_ene(
        Reaction::new(
            mol_dsl!(
                r#"{:atoms ["C" "C" "C" "C"]
                    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]
                    :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct1"}]}"#
            ),
            Deltas::default(),
        ),
        [4, 3, 0, 0, 0, 0, 0, 1]
    )]
    fn test_reaction_span_entity_counts(#[case] reaction: Reaction, #[case] expected: [usize; 8]) {
        assert_eq!(
            reaction.to_reaction_span().unwrap().entity_counts(),
            expected,
        );
    }

    #[rstest]
    fn test_reaction_span_reverse(#[values(false, true)] shared: bool) {
        let lhs_redundant = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let rhs_redundant =
            AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64]));
        let input = ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::O)),
                EntitySpan::Removed(AtomForm::from_element(Element::F)),
                EntitySpan::Modified {
                    lhs: AtomForm::from_element(Element::C),
                    rhs: AtomForm::from_element(Element::N),
                },
                EntitySpan::Modified {
                    lhs: lhs_redundant.clone(),
                    rhs: rhs_redundant.clone(),
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(2),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(3),
                    AtomId(4),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(2),
                    AtomId(3),
                    EntitySpan::Modified {
                        lhs: BondForm::from_order(1),
                        rhs: BondForm::from_order(2),
                    },
                ),
            ],
            dative: vec![
                (
                    vec![AtomId(0)],
                    AtomId(2),
                    EntitySpan::Added(DativeBondForm::default().with_order(1)),
                ),
                (
                    vec![AtomId(1)],
                    AtomId(2),
                    EntitySpan::Removed(DativeBondForm::default().with_order(1)),
                ),
                (
                    vec![AtomId(3)],
                    AtomId(2),
                    EntitySpan::Modified {
                        lhs: DativeBondForm::default().with_order(1),
                        rhs: DativeBondForm::default().with_order(2),
                    },
                ),
            ],
            aromatic: vec![
                (
                    vec![AtomId(0), AtomId(5)],
                    EntitySpan::Added(AromaticSystemForm::default().with_charge(-1)),
                ),
                (
                    vec![AtomId(2), AtomId(3), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: AromaticSystemForm::default().with_charge(-1),
                        rhs: AromaticSystemForm::default().with_charge(0),
                    },
                ),
                (
                    vec![AtomId(1), AtomId(5)],
                    EntitySpan::Removed(AromaticSystemForm::default().with_charge(1)),
                ),
            ],
            multicenter: vec![
                (
                    vec![AtomId(0), AtomId(2), AtomId(4)],
                    EntitySpan::Added(MulticenterBondForm::default().with_charge(1)),
                ),
                (
                    vec![AtomId(2), AtomId(3), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: MulticenterBondForm::default().with_charge(1),
                        rhs: MulticenterBondForm::default().with_charge(-1),
                    },
                ),
            ],
            noncovalent: vec![
                (
                    [AtomId(1), AtomId(4)],
                    EntitySpan::Removed(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::HydrogenBond),
                    ),
                ),
                (
                    [AtomId(2), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: NoncovalentBondForm::default()
                            .with_kind(NoncovalentBondKind::HydrogenBond),
                        rhs: NoncovalentBondForm::default().with_kind(NoncovalentBondKind::Ionic),
                    },
                ),
                (
                    [AtomId(3), AtomId(4)],
                    EntitySpan::Unchanged(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::HydrogenBond),
                    ),
                ),
            ],
            stereo_atoms: vec![
                (
                    AtomId(2),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Added(StereoAtomForm::new(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(0),
                    )),
                ),
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                        rhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                    },
                ),
                (
                    AtomId(2),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Removed(StereoAtomForm::new(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(1),
                    )),
                ),
            ],
            stereo_bonds: vec![
                (
                    BondId(1),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
                        rhs: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                    },
                ),
                (
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                    ],
                    EntitySpan::Added(StereoBondForm::new(
                        StereoKind::CisTrans,
                        StereoCoset::Lit(0),
                    )),
                ),
            ],
            constraints: vec![
                ConstraintSpan::Added(Constraint::Atom(
                    AtomId(0),
                    AtomConstraintForm::Valence(NumForm::lit_set([2])),
                )),
                ConstraintSpan::Removed(Constraint::Atom(
                    AtomId(1),
                    AtomConstraintForm::Valence(NumForm::Lit(1)),
                )),
                ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(2),
                    end: AtomId(3),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
            ],
        };
        let expected = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Removed(AtomForm::from_element(Element::O)),
                EntitySpan::Added(AtomForm::from_element(Element::F)),
                EntitySpan::Modified {
                    lhs: AtomForm::from_element(Element::N),
                    rhs: AtomForm::from_element(Element::C),
                },
                EntitySpan::Modified {
                    lhs: rhs_redundant,
                    rhs: lhs_redundant,
                },
                EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            ],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(2),
                    EntitySpan::Removed(BondForm::from_order(1)),
                ),
                (
                    AtomId(3),
                    AtomId(4),
                    EntitySpan::Unchanged(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(2),
                    AtomId(3),
                    EntitySpan::Modified {
                        lhs: BondForm::from_order(2),
                        rhs: BondForm::from_order(1),
                    },
                ),
            ],
            dative: vec![
                (
                    vec![AtomId(0)],
                    AtomId(2),
                    EntitySpan::Removed(DativeBondForm::default().with_order(1)),
                ),
                (
                    vec![AtomId(1)],
                    AtomId(2),
                    EntitySpan::Added(DativeBondForm::default().with_order(1)),
                ),
                (
                    vec![AtomId(3)],
                    AtomId(2),
                    EntitySpan::Modified {
                        lhs: DativeBondForm::default().with_order(2),
                        rhs: DativeBondForm::default().with_order(1),
                    },
                ),
            ],
            aromatic: vec![
                (
                    vec![AtomId(0), AtomId(5)],
                    EntitySpan::Removed(AromaticSystemForm::default().with_charge(-1)),
                ),
                (
                    vec![AtomId(2), AtomId(3), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: AromaticSystemForm::default().with_charge(0),
                        rhs: AromaticSystemForm::default().with_charge(-1),
                    },
                ),
                (
                    vec![AtomId(1), AtomId(5)],
                    EntitySpan::Added(AromaticSystemForm::default().with_charge(1)),
                ),
            ],
            multicenter: vec![
                (
                    vec![AtomId(0), AtomId(2), AtomId(4)],
                    EntitySpan::Removed(MulticenterBondForm::default().with_charge(1)),
                ),
                (
                    vec![AtomId(2), AtomId(3), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: MulticenterBondForm::default().with_charge(-1),
                        rhs: MulticenterBondForm::default().with_charge(1),
                    },
                ),
            ],
            noncovalent: vec![
                (
                    [AtomId(1), AtomId(4)],
                    EntitySpan::Added(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::HydrogenBond),
                    ),
                ),
                (
                    [AtomId(2), AtomId(4)],
                    EntitySpan::Modified {
                        lhs: NoncovalentBondForm::default().with_kind(NoncovalentBondKind::Ionic),
                        rhs: NoncovalentBondForm::default()
                            .with_kind(NoncovalentBondKind::HydrogenBond),
                    },
                ),
                (
                    [AtomId(3), AtomId(4)],
                    EntitySpan::Unchanged(
                        NoncovalentBondForm::default().with_kind(NoncovalentBondKind::HydrogenBond),
                    ),
                ),
            ],
            stereo_atoms: vec![
                (
                    AtomId(2),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Removed(StereoAtomForm::new(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(0),
                    )),
                ),
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                        rhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                    },
                ),
                (
                    AtomId(2),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Added(StereoAtomForm::new(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(1),
                    )),
                ),
            ],
            stereo_bonds: vec![
                (
                    BondId(1),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                        rhs: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
                    },
                ),
                (
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                    ],
                    EntitySpan::Removed(StereoBondForm::new(
                        StereoKind::CisTrans,
                        StereoCoset::Lit(0),
                    )),
                ),
            ],
            constraints: vec![
                ConstraintSpan::Removed(Constraint::Atom(
                    AtomId(0),
                    AtomConstraintForm::Valence(NumForm::lit_set([2])),
                )),
                ConstraintSpan::Added(Constraint::Atom(
                    AtomId(1),
                    AtomConstraintForm::Valence(NumForm::Lit(1)),
                )),
                ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(2),
                    end: AtomId(3),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                })),
            ],
        });
        let original = ReactionSpan::from_entries(input.clone());
        let source = ReactionSpan::from_entries(input.clone());
        let retained = shared.then(|| source.clone());

        let reversed = source.reverse();

        assert_eq!(reversed, expected);
        assert_eq!(reversed.lhs(), original.rhs());
        assert_eq!(reversed.rhs(), original.lhs());
        assert_eq!(
            reversed.correspondence(),
            original.correspondence().reverse()
        );
        assert_eq!(reversed.entity_counts(), original.entity_counts());
        assert_eq!(reversed.reverse(), original);
        assert_eq!(retained, shared.then(|| ReactionSpan::from_entries(input)));
    }

    #[rstest]
    #[case::add_present(ConstraintDelta::Add(Constraint::Molecule(
        MoleculeConstraint::Connected,
    )))]
    #[case::remove_absent(ConstraintDelta::Remove(Constraint::Molecule(
        MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(0),
        },
    )))]
    fn test_reaction_to_reaction_span_constraint_continuity(#[case] delta: ConstraintDelta) {
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C)],
                constraints: Constraints::from(Constraint::Molecule(MoleculeConstraint::Connected)),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Constraint(delta)]),
        );

        assert_eq!(reaction.to_reaction_span(), Err(Contradiction));
    }

    #[rstest]
    #[case::unchanged_constraint(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraints::from(Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::valence(3),
            )),
            ..Default::default()
        }),
        Deltas::new(),
    ))]
    #[case::add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Constraint(ConstraintDelta::Add(
            Constraint::Molecule(MoleculeConstraint::Connected),
        ))]),
    ))]
    #[case::remove(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            constraints: Constraints::from(Constraint::Molecule(MoleculeConstraint::Connected)),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Constraint(ConstraintDelta::Remove(
            Constraint::Molecule(MoleculeConstraint::Connected),
        ))]),
    ))]
    #[case::dative_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::B),
                AtomForm::from_element(Element::N),
            ],
            bonds: vec![],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0),
            donors: vec![AtomId(0), AtomId(2)],
            acceptor: AtomId(1),
            attributes: DativeBondForm::from_order(1),
        })]),
    ))]
    #[case::aromatic_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
            bonds: vec![],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::AromaticSystem(AromaticSystemDelta::Add {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 2]),
        })]),
    ))]
    #[case::multicenter_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::B),
                AtomForm::from_element(Element::H),
                AtomForm::from_element(Element::B),
            ],
            bonds: vec![],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::MulticenterBond(MulticenterBondDelta::Add {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![3, 5, 7]),
        })]),
    ))]
    #[case::noncovalent_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            bonds: vec![],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::NoncovalentBond(NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        })]),
    ))]
    #[case::noncovalent_remove(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::NoncovalentBond(NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        })]),
    ))]
    #[case::noncovalent_modify(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::NoncovalentBond(NoncovalentBondDelta::ModifyField {
            id: NoncovalentBondId(0),
            change: NoncovalentBondFieldChange::Kind {
                old: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
                new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::Ionic),
            },
        })]),
    ))]
    #[case::stereo_atom_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
                AtomForm::from_element(Element::I),
            ],
            bonds: (1..=4)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        })]),
    ))]
    #[case::stereo_atom_remove(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
                AtomForm::from_element(Element::I),
            ],
            bonds: (1..=4)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        })]),
    ))]
    #[case::stereo_atom_modify(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
                AtomForm::from_element(Element::I),
            ],
            bonds: (1..=4)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::ModifyField {
            id: StereoAtomId(0),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        })]),
    ))]
    #[case::stereo_bond_add(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(2)),
                (AtomId(2), AtomId(3), BondForm::from_order(1)),
            ],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0),
            site: BondId(1),
            ligands: vec![
                StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
            ],
            attributes: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
        })]),
    ))]
    fn test_reaction_span_to_reaction(#[case] reaction: Reaction) {
        assert_eq!(
            reaction.clone().to_reaction_span().unwrap().to_reaction(),
            reaction,
        );
    }

    #[rstest]
    fn test_reaction_span_to_reaction_equivalent_modified() {
        let lhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let rhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64]));
        let source = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![EntitySpan::Modified {
                lhs: lhs_atom.clone(),
                rhs: rhs_atom,
            }],
            ..Default::default()
        });
        let source_rhs = source.rhs();

        let reaction = source.to_reaction();
        let roundtrip = reaction.to_reaction_span().unwrap();

        assert_eq!(reaction.lhs(), &source.lhs());
        assert_eq!(roundtrip.atoms(), &[EntitySpan::Unchanged(lhs_atom)]);
        assert_eq!(roundtrip.lhs(), source.lhs());
        assert!(roundtrip.rhs().normalized_eq(&source_rhs));
        assert_eq!(roundtrip.to_reaction(), reaction);
    }

    #[rstest]
    fn test_reaction_span_to_reaction_reordered() {
        let span = ReactionSpan::from_entries(ReactionSpanEntries {
            atoms: vec![
                EntitySpan::Added(AtomForm::from_element(Element::N)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
            ],
            bonds: vec![
                (
                    AtomId(1),
                    AtomId(0),
                    EntitySpan::Added(BondForm::from_order(1)),
                ),
                (
                    AtomId(1),
                    AtomId(2),
                    EntitySpan::Unchanged(BondForm::from_order(2)),
                ),
            ],
            ..Default::default()
        });
        let reaction = span.to_reaction();

        assert_eq!(
            reaction.lhs(),
            &Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(2))],
                ..Default::default()
            }),
        );
        assert_eq!(
            reaction.deltas(),
            &Deltas::from_iter([
                Delta::Atom(AtomDelta::Add {
                    id: AtomId(2),
                    attributes: AtomForm::from_element(Element::N),
                }),
                Delta::Bond(BondDelta::Add {
                    id: BondId(1),
                    atoms: [AtomId(2), AtomId(0)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        );
        assert_eq!(
            reaction.to_reaction_span().unwrap(),
            ReactionSpan::from_entries(ReactionSpanEntries {
                atoms: vec![
                    EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                    EntitySpan::Unchanged(AtomForm::from_element(Element::O)),
                    EntitySpan::Added(AtomForm::from_element(Element::N)),
                ],
                bonds: vec![
                    (
                        AtomId(0),
                        AtomId(1),
                        EntitySpan::Unchanged(BondForm::from_order(2)),
                    ),
                    (
                        AtomId(0),
                        AtomId(2),
                        EntitySpan::Added(BondForm::from_order(1)),
                    ),
                ],
                ..Default::default()
            }),
        );
    }

    #[rstest]
    #[case::unchanged(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
                noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::new(),
        ),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
            constraints: Constraints::new(),
            ..Default::default()
        }),
    )]
    #[case::added(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
                bonds: vec![],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::NoncovalentBond(NoncovalentBondDelta::Add {
                id: NoncovalentBondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            })]),
        ),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            bonds: vec![],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
            constraints: Constraints::new(),
            ..Default::default()
        }),
    )]
    fn test_reaction_span_project_overlay(
        #[case] reaction: Reaction,
        #[case] expected_left: Molecule,
        #[case] expected_right: Molecule,
    ) {
        // An unchanged overlay carries through both projections; an added overlay is absent on the
        // left, present on the right.
        let span = reaction.to_reaction_span().unwrap();
        assert_eq!(span.lhs(), expected_left);
        assert_eq!(span.rhs(), expected_right);
    }

    // C-O with atom 1 (O) and its bond removed, replaced by a new N (atom 2) bonded to C.
    #[fixture]
    fn substitution_reaction() -> Reaction {
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(1),
                    attributes: AtomForm::from_element(Element::O),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
                Delta::Atom(AtomDelta::Add {
                    id: AtomId(2),
                    attributes: AtomForm::from_element(Element::N),
                }),
                Delta::Bond(BondDelta::Add {
                    id: BondId(1),
                    atoms: [AtomId(0), AtomId(2)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        )
    }

    #[rstest]
    fn test_reaction_span_superimpose() {
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(1)),
            ],
            dative: vec![(vec![AtomId(2)], AtomId(1), DativeBondForm::default())],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::default(),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::default(),
            )],
            noncovalent: vec![([AtomId(0), AtomId(2)], NoncovalentBondForm::default())],
            stereo_atoms: vec![(
                AtomId(2),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoAtomForm::default(),
            )],
            stereo_bonds: vec![(
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                ],
                StereoBondForm::default(),
            )],
            constraints: Constraints::from_iter([
                Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                }),
                Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(1),
                    end: AtomId(2),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                }),
            ]),
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(3), BondForm::from_order(1)),
            ],
            dative: vec![(vec![AtomId(3)], AtomId(1), DativeBondForm::default())],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(3)],
                AromaticSystemForm::default(),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(3)],
                MulticenterBondForm::default(),
            )],
            noncovalent: vec![([AtomId(0), AtomId(3)], NoncovalentBondForm::default())],
            stereo_atoms: vec![(
                AtomId(3),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoAtomForm::default(),
            )],
            stereo_bonds: vec![(
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                ],
                StereoBondForm::default(),
            )],
            constraints: Constraints::from_iter([
                Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                }),
                Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(1),
                    end: AtomId(3),
                    expr: PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    ),
                }),
            ]),
        });
        let atoms = Correspondence::new(
            vec![
                (AtomId(0), AtomId(0)),
                (AtomId(1), AtomId(1)),
                (AtomId(3), AtomId(2)),
            ],
            4,
            4,
        )
        .expect("correspondence producer preserves partial-bijection invariants");
        let correspondence = MoleculeCorrespondence::new(
            atoms,
            Correspondence::new(vec![(BondId(0), BondId(0)), (BondId(1), BondId(1))], 3, 3)
                .unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
        );
        let span = ReactionSpan::superimpose(&left, &right, &correspondence).unwrap();
        assert_eq!(span.correspondence(), correspondence);

        assert_eq!(
            span,
            ReactionSpan::from_entries(ReactionSpanEntries {
                atoms: vec![
                    EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                    EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
                    EntitySpan::Removed(AtomForm::from_element(Element::F)),
                    EntitySpan::Unchanged(AtomForm::from_element(Element::Cl)),
                    EntitySpan::Added(AtomForm::from_element(Element::O)),
                ],
                bonds: vec![
                    (
                        AtomId(0),
                        AtomId(3),
                        EntitySpan::Unchanged(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(0),
                        AtomId(1),
                        EntitySpan::Unchanged(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(1),
                        AtomId(2),
                        EntitySpan::Removed(BondForm::from_order(1)),
                    ),
                    (
                        AtomId(1),
                        AtomId(4),
                        EntitySpan::Added(BondForm::from_order(1)),
                    ),
                ],
                dative: vec![
                    (
                        vec![AtomId(2)],
                        AtomId(1),
                        EntitySpan::Removed(DativeBondForm::default()),
                    ),
                    (
                        vec![AtomId(4)],
                        AtomId(1),
                        EntitySpan::Added(DativeBondForm::default()),
                    ),
                ],
                aromatic: vec![
                    (
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        EntitySpan::Removed(AromaticSystemForm::default()),
                    ),
                    (
                        vec![AtomId(0), AtomId(1), AtomId(4)],
                        EntitySpan::Added(AromaticSystemForm::default()),
                    ),
                ],
                multicenter: vec![
                    (
                        vec![AtomId(0), AtomId(1), AtomId(2)],
                        EntitySpan::Removed(MulticenterBondForm::default()),
                    ),
                    (
                        vec![AtomId(0), AtomId(1), AtomId(4)],
                        EntitySpan::Added(MulticenterBondForm::default()),
                    ),
                ],
                noncovalent: vec![
                    (
                        [AtomId(0), AtomId(2)],
                        EntitySpan::Removed(NoncovalentBondForm::default()),
                    ),
                    (
                        [AtomId(0), AtomId(4)],
                        EntitySpan::Added(NoncovalentBondForm::default()),
                    ),
                ],
                stereo_atoms: vec![
                    (
                        AtomId(2),
                        vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                        ],
                        EntitySpan::Removed(StereoAtomForm::default()),
                    ),
                    (
                        AtomId(4),
                        vec![
                            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                        ],
                        EntitySpan::Added(StereoAtomForm::default()),
                    ),
                ],
                stereo_bonds: vec![
                    (
                        BondId(2),
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                        ],
                        EntitySpan::Removed(StereoBondForm::default()),
                    ),
                    (
                        BondId(3),
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
                            StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
                        ],
                        EntitySpan::Added(StereoBondForm::default()),
                    ),
                ],
                constraints: vec![
                    ConstraintSpan::Unchanged(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                    ConstraintSpan::Removed(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(2),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                    ConstraintSpan::Added(Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(1),
                        end: AtomId(4),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    })),
                ],
            }),
        );
    }

    #[rstest]
    fn test_reaction_span_superimpose_equivalent_pair() {
        let lhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1));
        let rhs_atom = AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1_i64]));
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: vec![lhs_atom.clone()],
            ..Default::default()
        });
        let rhs = Molecule::from_entries(MoleculeEntries {
            atoms: vec![rhs_atom],
            ..Default::default()
        });
        let correspondence = MoleculeCorrespondence::induce(
            &lhs,
            &rhs,
            Correspondence::from_images(&[AtomId(0)], 1),
        )
        .expect("the identity atom correspondence describes the molecule pair");

        let span = ReactionSpan::superimpose(&lhs, &rhs, &correspondence).unwrap();

        assert_eq!(span.atoms(), &[EntitySpan::Unchanged(lhs_atom)]);
        assert_eq!(span.lhs(), lhs);
        let remapping = MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(vec![NodeId(0)]).unwrap(),
                Remapping::default(),
            ),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
            Remapping::default(),
        );
        assert!(span.rhs().framed_eq_under(&rhs, &remapping));
    }

    #[rstest]
    fn test_reaction_span_superimpose_constraint_set() {
        let constraint = Constraint::Molecule(MoleculeConstraint::Connected);
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraints::from_iter([constraint.clone(), constraint.clone()]),
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraints::from(constraint.clone()),
            ..Default::default()
        });
        let correspondence = MoleculeCorrespondence::induce(
            &left,
            &right,
            Correspondence::new(vec![(AtomId(0), AtomId(0))], 1, 1).unwrap(),
        )
        .unwrap();

        assert_eq!(
            ReactionSpan::superimpose(&left, &right, &correspondence)
                .unwrap()
                .constraints(),
            &[ConstraintSpan::Unchanged(constraint)],
        );
    }

    #[rstest]
    #[case::count(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            ..Default::default()
        }),
        MoleculeCorrespondence::empty(),
    )]
    #[case::bond(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(2), BondForm::from_order(1))],
            ..Default::default()
        }),
        MoleculeCorrespondence::new(
            Correspondence::new(
                vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))],
                2,
                3,
            )
            .unwrap(),
            Correspondence::new(vec![(BondId(0), BondId(0))], 1, 1).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
        ),
    )]
    #[case::aromatic_system(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::default(),
            )],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(2)],
                AromaticSystemForm::default(),
            )],
            ..Default::default()
        }),
        MoleculeCorrespondence::new(
            Correspondence::new(
                vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))],
                2,
                3,
            )
            .unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(
                vec![(AromaticSystemId(0), AromaticSystemId(0))],
                1,
                1,
            )
            .unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
        ),
    )]
    #[case::stereo_atom(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                StereoAtomForm::default(),
            )],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![(AtomId(0), AtomId(2), BondForm::from_order(1))],
            stereo_atoms: vec![(
                AtomId(0),
                vec![StereoLigand::new(AtomId(2), StereoLigandKind::Atom)],
                StereoAtomForm::default(),
            )],
            ..Default::default()
        }),
        MoleculeCorrespondence::new(
            Correspondence::new(
                vec![
                    (AtomId(0), AtomId(0)),
                    (AtomId(1), AtomId(1)),
                    (AtomId(2), AtomId(2)),
                ],
                3,
                3,
            )
            .unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![(StereoAtomId(0), StereoAtomId(0))], 1, 1).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
        ),
    )]
    fn test_reaction_span_superimpose_invalid_context(
        #[case] lhs: Molecule,
        #[case] rhs: Molecule,
        #[case] correspondence: MoleculeCorrespondence,
    ) {
        assert_eq!(ReactionSpan::superimpose(&lhs, &rhs, &correspondence), None,);
        assert_eq!(lhs.difference_to(&rhs, &correspondence), None);
    }

    /// A dense identity correspondence over `count` entities of one kind.
    fn identity_pairs<Id: Copy + Ord + From<usize>>(count: usize) -> Correspondence<Id> {
        Correspondence::from_images(&(0..count).map(Id::from).collect::<Vec<_>>(), count)
    }

    /// One stereocenter over four distinct ligands, tetrahedral on the left and axial on the right.
    /// Each side is a valid molecule on its own: both kinds are admissible on an atom at degree 4,
    /// so nothing separates them until the two are paired.
    #[fixture]
    fn stereo_kind_change_sides() -> (Molecule, Molecule) {
        let side = |kind: StereoKind| {
            Molecule::from_entries(MoleculeEntries {
                atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                    .into_iter()
                    .map(AtomForm::from_element)
                    .collect(),
                bonds: (1..=4)
                    .map(|ligand| (AtomId(0), AtomId(ligand), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(
                    AtomId(0),
                    (1..=4)
                        .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                        .collect(),
                    StereoAtomForm::new(kind, 0u32),
                )],
                ..Default::default()
            })
        };
        (side(StereoKind::Tetrahedral), side(StereoKind::Axial))
    }

    /// Leaving the stereo-atom correspondence unmatched says the two stereocenters are different entities,
    /// which is the encoding the pair rule directs. Superposition then succeeds on the same two
    /// molecules, representing the change as a removal and an addition.
    #[rstest]
    fn test_reaction_span_superimpose_stereo_kind_change(
        stereo_kind_change_sides: (Molecule, Molecule),
    ) {
        let (lhs, rhs) = stereo_kind_change_sides;
        let unmatched = MoleculeCorrespondence::new(
            identity_pairs(5),
            identity_pairs(4),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            Correspondence::new(vec![], 1, 1).expect("an empty correspondence over one entity"),
            identity_pairs(0),
        );

        let span = ReactionSpan::superimpose(&lhs, &rhs, &unmatched)
            .expect("unmatched stereo atoms superimpose as a removal and an addition");

        assert_eq!(
            span.stereo_atoms()
                .ids()
                .map(|id| span.stereo_atoms().attributes(id).clone())
                .collect::<Vec<_>>(),
            vec![
                EntitySpan::Removed(StereoAtomForm::new(StereoKind::Tetrahedral, 0u32)),
                EntitySpan::Added(StereoAtomForm::new(StereoKind::Axial, 0u32)),
            ],
        );
        assert_eq!(span.check_integrity(), Ok(()));
    }

    /// The two sides state one aromatic system with its members supplied in different orders,
    /// carrying their electron counts along. Nothing changed, and the span must say so.
    ///
    /// This passes while construction still sorts an `Unordered` factor and transports the payload
    /// with it, so both sides arrive in one frame. It is the guard for S5b, after which the two
    /// frames reach the span as supplied and only the explicit restatement keeps them aligned.
    #[rstest]
    fn test_reaction_span_superimpose_aromatic_reframed() {
        let side = |members: [u32; 3], electrons: [i64; 3]| {
            Molecule::from_entries(MoleculeEntries {
                atoms: (0..3).map(|_| AtomForm::from_element(Element::C)).collect(),
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(1), AtomId(2), BondForm::from_order(1)),
                ],
                aromatic: vec![(
                    members.into_iter().map(AtomId).collect(),
                    AromaticSystemForm::from_electrons(electrons.to_vec()),
                )],
                ..Default::default()
            })
        };
        let lhs = side([0, 1, 2], [10, 20, 30]);
        let rhs = side([2, 0, 1], [30, 10, 20]);
        let matched = MoleculeCorrespondence::new(
            identity_pairs(3),
            identity_pairs(2),
            identity_pairs(0),
            identity_pairs(1),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
        );

        let span = ReactionSpan::superimpose(&lhs, &rhs, &matched)
            .expect("the two sides state one aromatic system");
        assert_eq!(
            span.aromatic_systems()
                .ids()
                .map(|id| span.aromatic_systems().attributes(id).clone())
                .collect::<Vec<_>>(),
            vec![EntitySpan::Unchanged(AromaticSystemForm::from_electrons(
                vec![10, 20, 30]
            ))],
        );
        assert!(lhs
            .difference_to(&rhs, &matched)
            .expect("the two sides superimpose")
            .is_empty());
    }

    /// The two sides state one stereocenter in different ligand orders. A transposition is odd, so
    /// the flipped coset in the transposed frame is the same arrangement, and nothing changed. The
    /// span carries one frame per entity — the lhs one — so the rhs form has to be restated into it
    /// before the two are compared.
    #[rstest]
    fn test_reaction_span_superimpose_stereo_reframed() {
        let side = |ligands: [u32; 4], coset: u32| {
            Molecule::from_entries(MoleculeEntries {
                atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                    .into_iter()
                    .map(AtomForm::from_element)
                    .collect(),
                bonds: (1..=4)
                    .map(|ligand| (AtomId(0), AtomId(ligand), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(
                    AtomId(0),
                    ligands
                        .into_iter()
                        .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                        .collect(),
                    StereoAtomForm::new(StereoKind::Tetrahedral, coset),
                )],
                ..Default::default()
            })
        };
        let lhs = side([1, 2, 3, 4], 0);
        let rhs = side([2, 1, 3, 4], 1);
        let matched = MoleculeCorrespondence::new(
            identity_pairs(5),
            identity_pairs(4),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(1),
            identity_pairs(0),
        );

        let span = ReactionSpan::superimpose(&lhs, &rhs, &matched)
            .expect("the two sides state one stereocenter");
        assert_eq!(
            span.stereo_atoms()
                .ids()
                .map(|id| span.stereo_atoms().attributes(id).clone())
                .collect::<Vec<_>>(),
            vec![EntitySpan::Unchanged(StereoAtomForm::new(
                StereoKind::Tetrahedral,
                0u32
            ))],
        );
        assert!(lhs
            .difference_to(&rhs, &matched)
            .expect("the two sides superimpose")
            .is_empty());
    }

    /// Matching the two stereocenters says they are one entity that changed geometry, which no
    /// single ligand frame can carry. Both from-sides constructors decline; neither side is at
    /// fault, so the rejection belongs to the correspondence.
    #[rstest]
    fn test_reaction_span_superimpose_stereo_kind_change_error(
        stereo_kind_change_sides: (Molecule, Molecule),
    ) {
        let (lhs, rhs) = stereo_kind_change_sides;
        let matched = MoleculeCorrespondence::new(
            identity_pairs(5),
            identity_pairs(4),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(0),
            identity_pairs(1),
            identity_pairs(0),
        );

        assert_eq!(ReactionSpan::superimpose(&lhs, &rhs, &matched), None);
        assert_eq!(lhs.difference_to(&rhs, &matched), None);
    }

    /// The same pairing built directly, so the rejection is visible as its own error rather than
    /// as a `None` from a constructor that has other reasons to decline.
    #[rstest]
    fn test_reaction_span_try_from_entries_stereo_kind_error() {
        let entries = ReactionSpanEntries {
            atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                .into_iter()
                .map(|element| EntitySpan::Unchanged(AtomForm::from_element(element)))
                .collect(),
            bonds: (1..=4)
                .map(|ligand| {
                    (
                        AtomId(0),
                        AtomId(ligand),
                        EntitySpan::Unchanged(BondForm::from_order(1)),
                    )
                })
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                (1..=4)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                EntitySpan::Modified {
                    lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                    rhs: StereoAtomForm::new(StereoKind::Axial, 0u32),
                },
            )],
            ..Default::default()
        };

        assert_eq!(
            ReactionSpan::try_from_entries(entries),
            Err(ReactionSpanIntegrityError::StereoKindModified {
                entity: Entity::StereoAtom(StereoAtomId(0)),
                lhs: StereoKind::Tetrahedral,
                rhs: StereoKind::Axial,
            }),
        );
    }

    #[rstest]
    fn test_reaction_span_superimpose_narrow_correspondence() {
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let rhs = lhs.clone();
        let correspondence = MoleculeCorrespondence::new(
            Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))], 2, 2)
                .unwrap(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::new(vec![], 0, 0).unwrap(),
        );

        assert_eq!(ReactionSpan::superimpose(&lhs, &rhs, &correspondence), None,);
    }

    #[rstest]
    fn test_reaction_span_correspondence() {
        // atom 0 unchanged, 1 modified (C→N), 2 removed (left) with 2 added (right O): all four
        // EntitySpan variants in the atom column.
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let atoms = Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))], 3, 3)
            .expect("correspondence producer preserves partial-bijection invariants");
        let correspondence = MoleculeCorrespondence::induce(&left, &right, atoms)
            .expect("the atom correspondence describes the molecule pair");
        let span = ReactionSpan::superimpose(&left, &right, &correspondence).unwrap();

        // recovers the input correspondence, and inverts `superimpose`.
        assert_eq!(span.correspondence(), correspondence);
        assert_eq!(
            ReactionSpan::superimpose(&span.lhs(), &span.rhs(), &span.correspondence()),
            Some(span)
        );
    }

    #[rstest]
    fn test_molecule_difference_to() {
        // C-C (order 1) → C-C (order 2), total correspondence: a single bond-order modify.
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(2))],
            ..Default::default()
        });
        let atoms = Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))], 2, 2)
            .expect("correspondence producer preserves partial-bijection invariants");
        let correspondence = MoleculeCorrespondence::induce(&left, &right, atoms)
            .expect("the atom correspondence describes the molecule pair");
        assert_eq!(
            left.difference_to(&right, &correspondence),
            Some(Deltas::from_iter([Delta::Bond(BondDelta::ModifyField {
                id: BondId(0),
                change: BondFieldChange::Order {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(2),
                },
            })])),
        );
    }

    #[test]
    fn test_molecule_difference_to_rejects_parallel_unmatched_bond() {
        let side = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let unmatched_bond = MoleculeCorrespondence::new(
            Correspondence::identity(2),
            Correspondence::new(Vec::new(), 1, 1).expect("empty pairing on 1-bond sides"),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        );
        assert_eq!(
            ReactionSpan::superimpose(&side, &side, &unmatched_bond),
            None
        );
        assert_eq!(side.difference_to(&side, &unmatched_bond), None);
    }
}
