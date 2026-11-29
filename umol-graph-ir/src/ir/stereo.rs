//! Stereochemistry forms: the configuration value and the operator-expression
//! tree over it.
//!
//! A configuration value is a dense coset index per stereo kind, corresponds to OpenSMILES
//! numbering for SP, TB, and OH.
//! `~` and `^` are group actions on the index; the owning configuration's
//! `normalize` folds closed operator-expressions against the coset algebra.

pub(crate) mod integrity;

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::mem;
use std::sync::Arc;

use strum::VariantArray;
use umol_graph_core::{
    Compaction, EdgeId, FixedVarBirelationSet, GraphCompaction, GraphCorrespondence,
    GraphRemapping, IdRange, NodeId, ParticipantPosition, RelationId,
};
use umol_perm::{ClassKey, Permutation, MAX_DEGREE};

use super::constraint::{
    LigandPermutation, LigandSymmetryForm, OrientedLigandPermutation, StereoAtomConstraintForm,
    StereoAtomConstraintsForm, StereoBondConstraintForm, StereoBondConstraintsForm,
    StereoLigandPair, StereogenicityForm, TopicityForm,
};
use super::error::{Contradiction, NoJoinError};
use super::frame::{StereoAtomsFrameAction, StereoBondsFrameAction};
use super::id::{AtomId, BondId, StereoAtomId, StereoBondId};
use super::ligand::{StereoLigand, StereoLigandKind};
use super::num::NumForm;
use super::span::EntitySpan;
use super::traits::{AsColor, AsLit, FrameTransport, Lattice, Normalize, Reframe, ReframeKind};

/// A stereo atom's site, ligand frame, and attributes.
///
/// Normalization preserves ligand order. Reframing sorts complete ligand values
/// and transports the configuration and ligand-position constraints.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct StereoAtomEntry<'a> {
    pub(crate) site: AtomId,
    pub(crate) ligands: Cow<'a, [StereoLigand]>,
    pub(crate) attributes: Cow<'a, StereoAtomForm>,
}

impl Normalize for StereoAtomEntry<'_> {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        self.attributes = match self.attributes {
            Cow::Borrowed(attributes) => Cow::Owned(attributes.clone().normalize()?),
            Cow::Owned(attributes) => Cow::Owned(attributes.normalize()?),
        };
        Ok(self)
    }
}

impl FrameTransport for StereoAtomEntry<'_> {
    type Action = Permutation;

    fn reframe_by(mut self, action: &Self::Action) -> Option<Self> {
        if action.degree() != self.ligands.len() {
            return None;
        }
        self.attributes = Cow::Owned(self.attributes.into_owned().reframe_by(action)?);
        self.ligands = Cow::Owned(action.act(&self.ligands));
        Some(self)
    }
}

impl Reframe for StereoAtomEntry<'_> {
    /// # Panics
    ///
    /// Panics if the ligand frame exceeds the supported permutation degree.
    fn representative_action(&self) -> Self::Action {
        stereo_atom_representative_action(&self.ligands)
            .expect("stereo atom ligand frame has a supported degree")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        let action = stereo_atom_representative_action(&self.ligands).ok_or(Contradiction)?;
        self.normalize()?
            .reframe_by(&action)
            .ok_or(Contradiction)?
            .normalize()
    }

    fn framed_eq(&self, other: &Self) -> bool {
        if self == other {
            return true;
        }
        if self.site == other.site
            && other.ligands.len() <= MAX_DEGREE
            && Permutation::between(&other.ligands, &self.ligands)
                .and_then(|action| other.attributes.as_ref().clone().reframe_by(&action))
                .is_some_and(|attributes| self.attributes.normalized_eq(&attributes))
        {
            return true;
        }
        self.clone().reframe() == other.clone().reframe()
    }
}

/// The molecule's stereo atoms. The ligands bear the frame the configuration is read against; the
/// site is an atom.
///
/// Owns the frame structure its storage shape cannot state: which factor bears the participant
/// frame, and which is a site. Values are issued by checked molecule construction and trusted
/// graph-IR transformations; raw assembly is not a public construction path.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct StereoAtoms(Arc<FixedVarBirelationSet<NodeId, 1, StereoLigand, StereoAtomForm>>);

impl StereoAtoms {
    pub(crate) fn new(entries: Vec<(AtomId, Vec<StereoLigand>, StereoAtomForm)>) -> Self {
        Self(Arc::new(FixedVarBirelationSet::new(
            entries
                .into_iter()
                .map(|(site, ligands, attributes)| ([NodeId::from(site)], ligands, attributes))
                .collect(),
        )))
    }

    pub fn count(&self) -> usize {
        self.0.count()
    }

    pub fn contains(&self, id: StereoAtomId) -> bool {
        self.0.contains(RelationId::from(id))
    }

    pub fn ids(&self) -> impl ExactSizeIterator<Item = StereoAtomId> {
        self.0.ids().map(StereoAtomId::from)
    }

    /// The atom `id` is borne by.
    pub fn site(&self, id: StereoAtomId) -> AtomId {
        AtomId::from(self.0.participants_1(RelationId::from(id))[0])
    }

    /// The ligands of `id`, in the frame its configuration is read against.
    pub fn ligands(&self, id: StereoAtomId) -> &[StereoLigand] {
        self.0.participants_2(RelationId::from(id))
    }

    pub fn attributes(&self, id: StereoAtomId) -> &StereoAtomForm {
        self.0.data(RelationId::from(id))
    }

    /// The complete stereo atom value, borrowing its ligands and attributes.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not a stereo atom in this set.
    pub(crate) fn entry(&self, id: StereoAtomId) -> StereoAtomEntry<'_> {
        StereoAtomEntry {
            site: self.site(id),
            ligands: Cow::Borrowed(self.ligands(id)),
            attributes: Cow::Borrowed(self.attributes(id)),
        }
    }

    /// Ids of the stereo atoms `atom` takes part in, as site or as ligand.
    pub fn incident_ids(&self, atom: AtomId) -> impl ExactSizeIterator<Item = StereoAtomId> + '_ {
        self.0
            .incident_to_node(NodeId::from(atom))
            .iter()
            .map(|&id| StereoAtomId::from(id))
    }

    pub fn has_incident(&self, atom: AtomId) -> bool {
        self.0.has_incident_to_node(NodeId::from(atom))
    }

    /// Whether stereo atom `id` is the one on `site` over `ligands` — the known-id sibling of
    /// [`coincident_id`](Self::coincident_id).
    pub fn is_coincident(&self, id: StereoAtomId, site: AtomId, ligands: &[StereoLigand]) -> bool {
        self.0
            .is_coincident(RelationId::from(id), &[NodeId::from(site)], ligands)
    }

    /// Id of the entity coinciding with these participants — the one whose participants equal
    /// them as a multiset. The identity question, distinct from lookup.
    pub fn coincident_id(&self, site: AtomId, ligands: &[StereoLigand]) -> Option<StereoAtomId> {
        // A stereo atom's site is an atom, and integrity makes it unique, so it is the sharpest
        // node anchor available.
        self.0
            .coincident_to_node(NodeId::from(site), &[NodeId::from(site)], ligands)
            .map(StereoAtomId::from)
    }

    pub(crate) fn attributes_mut(&mut self, id: StereoAtomId) -> &mut StereoAtomForm {
        Arc::make_mut(&mut self.0).data_mut(RelationId::from(id))
    }

    pub(crate) fn attributes_iter_mut(
        &mut self,
    ) -> impl ExactSizeIterator<Item = &mut StereoAtomForm> {
        Arc::make_mut(&mut self.0)
            .iter_mut()
            .map(|(_, _, _, attributes)| attributes)
    }

    pub(crate) fn add(
        &mut self,
        site: AtomId,
        ligands: &[StereoLigand],
        attributes: StereoAtomForm,
    ) -> StereoAtomId {
        Arc::make_mut(&mut self.0)
            .add([site.into()], ligands, attributes)
            .into()
    }

    /// Append entries in input order and return their ids without retaining a borrow.
    pub(crate) fn extend(
        &mut self,
        entries: Vec<(AtomId, &[StereoLigand], StereoAtomForm)>,
    ) -> IdRange<StereoAtomId> {
        let start = self.count();
        if !entries.is_empty() {
            let entries = entries
                .into_iter()
                .map(|(site, ligands, attributes)| ([NodeId::from(site)], ligands, attributes))
                .collect();
            Arc::make_mut(&mut self.0).extend(entries);
        }
        IdRange::new(start, self.count())
    }

    pub(crate) fn remove(&mut self, ids: &[StereoAtomId]) {
        if ids.is_empty() {
            return;
        }
        let mut ids: Vec<RelationId> = ids.iter().copied().map(RelationId::from).collect();
        let remove_all = ids.len() >= self.count() && Arc::strong_count(&self.0) > 1 && {
            ids.sort_unstable();
            ids.dedup();
            ids.len() == self.count()
        };
        if remove_all {
            Compaction::new(self.count(), ids).expect("removed relations belong to the source set");
            self.0 = Arc::default();
        } else {
            Arc::make_mut(&mut self.0).remove(ids);
        }
    }

    pub(crate) fn tracked_remove(&mut self, ids: &[StereoAtomId]) -> Compaction<StereoAtomId> {
        if ids.is_empty() {
            return Compaction::identity(self.count());
        }
        let mut ids: Vec<RelationId> = ids.iter().copied().map(RelationId::from).collect();
        let remove_all = ids.len() >= self.count() && Arc::strong_count(&self.0) > 1 && {
            ids.sort_unstable();
            ids.dedup();
            ids.len() == self.count()
        };
        let compaction = if remove_all {
            let compaction = Compaction::new(self.count(), ids)
                .expect("removed relations belong to the source set");
            self.0 = Arc::default();
            compaction
        } else {
            Arc::make_mut(&mut self.0).tracked_remove(ids)
        };
        let (source_count, removed) = compaction.into_parts();
        Compaction::new(
            source_count,
            removed.into_iter().map(StereoAtomId::from).collect(),
        )
        .expect("relation compaction contains valid stereo atom ids")
    }

    /// Reinsert saved entries at their original ids after restoring surviving topology ids.
    pub(crate) fn restore(
        &mut self,
        compaction: &Compaction<StereoAtomId>,
        removed: Vec<(StereoAtomId, AtomId, Vec<StereoLigand>, StereoAtomForm)>,
    ) {
        if compaction.removed().is_empty() {
            return;
        }
        let relations = Compaction::new(
            compaction.source_count(),
            compaction
                .removed()
                .iter()
                .copied()
                .map(RelationId::from)
                .collect(),
        )
        .expect("stereo atom compaction contains valid relation ids");
        let removed = removed
            .into_iter()
            .map(|(id, site, ligands, attributes)| {
                (
                    RelationId::from(id),
                    [NodeId::from(site)],
                    ligands,
                    attributes,
                )
            })
            .collect();
        Arc::make_mut(&mut self.0).restore(&relations, removed);
    }

    /// Restore the original atom ids in sites and ligands, preserving entry ids and attributes.
    pub(crate) fn restore_topology_ids(&mut self, compaction: &GraphCompaction) {
        if compaction.nodes().removed().is_empty() && compaction.edges().removed().is_empty() {
            return;
        }
        Arc::make_mut(&mut self.0).restore_participants(compaction);
    }

    pub(crate) fn replace_site(&mut self, id: StereoAtomId, site: AtomId) {
        Arc::make_mut(&mut self.0).replace_participants_1(id.into(), [site.into()]);
    }

    pub(crate) fn replace_ligands(&mut self, id: StereoAtomId, ligands: &[StereoLigand]) {
        Arc::make_mut(&mut self.0).replace_participants_2(id.into(), ligands);
    }

    pub(crate) fn replace_ligand(
        &mut self,
        id: StereoAtomId,
        position: usize,
        ligand: StereoLigand,
    ) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).replace_participant_2(id.into(), position, ligand);
    }

    pub(crate) fn insert_ligand(
        &mut self,
        id: StereoAtomId,
        position: usize,
        ligand: StereoLigand,
    ) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).insert_participant_2(id.into(), position, ligand);
    }

    pub(crate) fn remove_ligand(&mut self, id: StereoAtomId, position: usize) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).remove_participant_2(id.into(), position);
    }

    /// Translate surviving references without changing row ids, participant order, or attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_topology_ids(&mut self, topology: &GraphCompaction) {
        if topology.nodes().removed().is_empty() || self.count() == 0 {
            return;
        }
        Arc::make_mut(&mut self.0).compact_participants(topology);
    }

    /// Map participant references, preserving entity ids, row order, attributes, and frames.
    ///
    /// # Panics
    /// Panics if a referenced node or edge has no image in `correspondence`.
    pub fn map(self, correspondence: &GraphCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every participant reference")
    }

    /// Map participant references, or return `None` if any reference has no image.
    /// Unreferenced nodes and edges need not have images. No entity is dropped.
    pub fn try_map(self, correspondence: &GraphCorrespondence) -> Option<Self> {
        Some(Self(Arc::new(self.0.try_map(correspondence)?)))
    }

    pub(crate) fn remap(self, remapping: &GraphRemapping) -> Self {
        Self(Arc::new(self.0.remap(remapping)))
    }

    /// Glue `right`, relabelled into this molecule's id space, onto `self`: a coinciding entry has
    /// its configuration reframed into the retained `self` ligand frame and then meets, a
    /// non-coinciding entry is carried in its own frame. `None` when a reframing is inadmissible or
    /// a coincident meet is bottom.
    pub(crate) fn glue(&self, right: &Self, correspondence: &GraphCorrespondence) -> Option<Self> {
        self.0
            .pushout(
                &right.clone().map(correspondence).0,
                // A stereo atom's site is an atom, unique by integrity: the sharpest node anchor.
                |set, site, ligands| {
                    site.first()
                        .and_then(|&node| set.coincident_to_node(node, site, ligands))
                },
                |(_, left_ligands, left), (_, right_ligands, right)| {
                    let action = Permutation::between(right_ligands, left_ligands)?;
                    right.clone().reframe_by(&action)?.meet(left)
                },
            )
            .map(|object| Self(Arc::new(object)))
    }

    pub(crate) fn into_entries(self) -> Vec<(AtomId, Vec<StereoLigand>, StereoAtomForm)> {
        Arc::try_unwrap(self.0)
            .unwrap_or_else(|shared| (*shared).clone())
            .into_entries()
            .into_iter()
            .map(|(site, ligands, attributes)| (AtomId::from(site[0]), ligands, attributes))
            .collect()
    }
}

pub(crate) fn reframe_stereo_atoms_with(
    mut stereo_atoms: StereoAtoms,
    mut visit: impl FnMut(StereoAtomId, Permutation),
) -> Result<StereoAtoms, Contradiction> {
    let set = Arc::make_mut(&mut stereo_atoms.0);
    for relation_id in set.ids().collect::<Vec<_>>() {
        let id = StereoAtomId::from(relation_id);
        let action = stereo_atom_representative_action(set.participants_2(relation_id))
            .ok_or(Contradiction)?;
        let attributes = mem::take(set.data_mut(relation_id)).normalize()?;
        *set.data_mut(relation_id) = attributes
            .reframe_by(&action)
            .ok_or(Contradiction)?
            .normalize()?;
        set.permute_participants_2(relation_id, &participant_order(action));
        visit(id, action);
    }
    Ok(stereo_atoms)
}

pub(crate) fn stereo_atom_representative_action(frame: &[StereoLigand]) -> Option<Permutation> {
    let mut image: Vec<usize> = (0..frame.len()).collect();
    image.sort_by(|&left, &right| frame[left].cmp(&frame[right]).then(left.cmp(&right)));
    Permutation::try_from(image.as_slice()).ok()
}

pub(crate) fn stereo_bond_representative_action(frame: &[StereoLigand]) -> Option<Permutation> {
    ClassKey::CisTrans.space().normalizer(frame)
}

fn participant_order(action: Permutation) -> Vec<ParticipantPosition> {
    (0..action.degree())
        .map(|position| ParticipantPosition(action.apply(position) as u32))
        .collect()
}

impl Normalize for StereoAtoms {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        for attributes in self.attributes_iter_mut() {
            *attributes = mem::take(attributes).normalize()?;
        }
        Ok(self)
    }
}

impl FrameTransport for StereoAtoms {
    type Action = StereoAtomsFrameAction;

    fn reframe_by(mut self, actions: &Self::Action) -> Option<Self> {
        let set = Arc::make_mut(&mut self.0);
        for relation_id in set.ids().collect::<Vec<_>>() {
            let action = actions.action(StereoAtomId::from(relation_id))?;
            if action.degree() != set.participants_2(relation_id).len() {
                return None;
            }
            *set.data_mut(relation_id) = mem::take(set.data_mut(relation_id)).reframe_by(action)?;
            set.permute_participants_2(relation_id, &participant_order(*action));
        }
        Some(self)
    }
}

impl Reframe for StereoAtoms {
    fn representative_action(&self) -> Self::Action {
        let actions = self
            .ids()
            .map(|id| {
                stereo_atom_representative_action(self.ligands(id))
                    .expect("integrity-valid stereo-atom frames fit the bounded action")
            })
            .collect();
        StereoAtomsFrameAction::from_vec(actions)
            .expect("every bounded permutation is a stereo-atom action")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        reframe_stereo_atoms_with(self, |_, _| {})
    }
}

/// A stereo bond's site, ligand frame, and attributes.
///
/// Normalization preserves ligand order. Reframing sorts ligands within each
/// endpoint block and orders the blocks, transporting the configuration and
/// ligand-position constraints.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct StereoBondEntry<'a> {
    pub(crate) site: BondId,
    pub(crate) ligands: Cow<'a, [StereoLigand]>,
    pub(crate) attributes: Cow<'a, StereoBondForm>,
}

impl Normalize for StereoBondEntry<'_> {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        self.attributes = match self.attributes {
            Cow::Borrowed(attributes) => Cow::Owned(attributes.clone().normalize()?),
            Cow::Owned(attributes) => Cow::Owned(attributes.normalize()?),
        };
        Ok(self)
    }
}

impl FrameTransport for StereoBondEntry<'_> {
    type Action = Permutation;

    fn reframe_by(mut self, action: &Self::Action) -> Option<Self> {
        if action.degree() != self.ligands.len() {
            return None;
        }
        self.attributes = Cow::Owned(self.attributes.into_owned().reframe_by(action)?);
        self.ligands = Cow::Owned(action.act(&self.ligands));
        Some(self)
    }
}

impl Reframe for StereoBondEntry<'_> {
    /// # Panics
    ///
    /// Panics if the ligand frame does not contain two blocks of two ligands.
    fn representative_action(&self) -> Self::Action {
        stereo_bond_representative_action(&self.ligands)
            .expect("stereo bond ligand frame has two endpoint blocks")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        let action = stereo_bond_representative_action(&self.ligands).ok_or(Contradiction)?;
        self.normalize()?
            .reframe_by(&action)
            .ok_or(Contradiction)?
            .normalize()
    }

    fn framed_eq(&self, other: &Self) -> bool {
        if self == other {
            return true;
        }
        if self.site == other.site
            && other.ligands.len() == 4
            && Permutation::between(&other.ligands, &self.ligands)
                .and_then(|action| other.attributes.as_ref().clone().reframe_by(&action))
                .is_some_and(|attributes| self.attributes.normalized_eq(&attributes))
        {
            return true;
        }
        self.clone().reframe() == other.clone().reframe()
    }
}

/// The molecule's stereo bonds. The ligands bear the frame the configuration is read against; the
/// site is a bond.
///
/// Owns the frame structure its storage shape cannot state: which factor bears the participant
/// frame, and which is a site. Values are issued by checked molecule construction and trusted
/// graph-IR transformations; raw assembly is not a public construction path.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct StereoBonds(Arc<FixedVarBirelationSet<EdgeId, 1, StereoLigand, StereoBondForm>>);

impl StereoBonds {
    pub(crate) fn new(entries: Vec<(BondId, Vec<StereoLigand>, StereoBondForm)>) -> Self {
        Self(Arc::new(FixedVarBirelationSet::new(
            entries
                .into_iter()
                .map(|(site, ligands, attributes)| ([EdgeId::from(site)], ligands, attributes))
                .collect(),
        )))
    }

    pub fn count(&self) -> usize {
        self.0.count()
    }

    pub fn contains(&self, id: StereoBondId) -> bool {
        self.0.contains(RelationId::from(id))
    }

    pub fn ids(&self) -> impl ExactSizeIterator<Item = StereoBondId> {
        self.0.ids().map(StereoBondId::from)
    }

    /// The bond `id` is borne by.
    pub fn site(&self, id: StereoBondId) -> BondId {
        BondId::from(self.0.participants_1(RelationId::from(id))[0])
    }

    /// The ligands of `id`, in the frame its configuration is read against.
    pub fn ligands(&self, id: StereoBondId) -> &[StereoLigand] {
        self.0.participants_2(RelationId::from(id))
    }

    pub fn attributes(&self, id: StereoBondId) -> &StereoBondForm {
        self.0.data(RelationId::from(id))
    }

    /// The complete stereo bond value, borrowing its ligands and attributes.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not a stereo bond in this set.
    pub(crate) fn entry(&self, id: StereoBondId) -> StereoBondEntry<'_> {
        StereoBondEntry {
            site: self.site(id),
            ligands: Cow::Borrowed(self.ligands(id)),
            attributes: Cow::Borrowed(self.attributes(id)),
        }
    }

    /// Ids of stereo bonds with a ligand anchored on `atom`.
    ///
    /// Includes atom and virtual ligands. A site-bond endpoint contributes only
    /// when a ligand is anchored on it.
    pub fn incident_to_atom_ids(
        &self,
        atom: AtomId,
    ) -> impl ExactSizeIterator<Item = StereoBondId> + '_ {
        self.0
            .incident_to_node(NodeId::from(atom))
            .iter()
            .map(|&id| StereoBondId::from(id))
    }

    /// Whether a stereo bond has a ligand anchored on `atom`.
    pub fn has_incident_to_atom(&self, atom: AtomId) -> bool {
        self.0.has_incident_to_node(NodeId::from(atom))
    }

    /// Ids of the stereo bonds `bond` is the site of.
    pub fn incident_to_bond_ids(
        &self,
        bond: BondId,
    ) -> impl ExactSizeIterator<Item = StereoBondId> + '_ {
        self.0
            .incident_to_edge(EdgeId::from(bond))
            .iter()
            .map(|&id| StereoBondId::from(id))
    }

    /// Whether `bond` is the site of any stereo bond.
    pub fn has_incident_to_bond(&self, bond: BondId) -> bool {
        self.0.has_incident_to_edge(EdgeId::from(bond))
    }

    /// Whether stereo bond `id` is the one on `site` over `ligands` — the known-id sibling of
    /// [`coincident_id`](Self::coincident_id).
    pub fn is_coincident(&self, id: StereoBondId, site: BondId, ligands: &[StereoLigand]) -> bool {
        self.0
            .is_coincident(RelationId::from(id), &[EdgeId::from(site)], ligands)
    }

    /// Id of the entity coinciding with these participants — the one whose participants equal
    /// them as a multiset. The identity question, distinct from lookup.
    pub fn coincident_id(&self, site: BondId, ligands: &[StereoLigand]) -> Option<StereoBondId> {
        // A stereo bond's site is a bond, so this is the one entity kind that scans the edge index.
        self.0
            .coincident_to_edge(EdgeId::from(site), &[EdgeId::from(site)], ligands)
            .map(StereoBondId::from)
    }

    pub(crate) fn attributes_mut(&mut self, id: StereoBondId) -> &mut StereoBondForm {
        Arc::make_mut(&mut self.0).data_mut(RelationId::from(id))
    }

    pub(crate) fn attributes_iter_mut(
        &mut self,
    ) -> impl ExactSizeIterator<Item = &mut StereoBondForm> {
        Arc::make_mut(&mut self.0)
            .iter_mut()
            .map(|(_, _, _, attributes)| attributes)
    }

    pub(crate) fn add(
        &mut self,
        site: BondId,
        ligands: &[StereoLigand],
        attributes: StereoBondForm,
    ) -> StereoBondId {
        Arc::make_mut(&mut self.0)
            .add([site.into()], ligands, attributes)
            .into()
    }

    /// Append entries in input order and return their ids without retaining a borrow.
    pub(crate) fn extend(
        &mut self,
        entries: Vec<(BondId, &[StereoLigand], StereoBondForm)>,
    ) -> IdRange<StereoBondId> {
        let start = self.count();
        if !entries.is_empty() {
            let entries = entries
                .into_iter()
                .map(|(site, ligands, attributes)| ([EdgeId::from(site)], ligands, attributes))
                .collect();
            Arc::make_mut(&mut self.0).extend(entries);
        }
        IdRange::new(start, self.count())
    }

    pub(crate) fn remove(&mut self, ids: &[StereoBondId]) {
        if ids.is_empty() {
            return;
        }
        let mut ids: Vec<RelationId> = ids.iter().copied().map(RelationId::from).collect();
        let remove_all = ids.len() >= self.count() && Arc::strong_count(&self.0) > 1 && {
            ids.sort_unstable();
            ids.dedup();
            ids.len() == self.count()
        };
        if remove_all {
            Compaction::new(self.count(), ids).expect("removed relations belong to the source set");
            self.0 = Arc::default();
        } else {
            Arc::make_mut(&mut self.0).remove(ids);
        }
    }

    pub(crate) fn tracked_remove(&mut self, ids: &[StereoBondId]) -> Compaction<StereoBondId> {
        if ids.is_empty() {
            return Compaction::identity(self.count());
        }
        let mut ids: Vec<RelationId> = ids.iter().copied().map(RelationId::from).collect();
        let remove_all = ids.len() >= self.count() && Arc::strong_count(&self.0) > 1 && {
            ids.sort_unstable();
            ids.dedup();
            ids.len() == self.count()
        };
        let compaction = if remove_all {
            let compaction = Compaction::new(self.count(), ids)
                .expect("removed relations belong to the source set");
            self.0 = Arc::default();
            compaction
        } else {
            Arc::make_mut(&mut self.0).tracked_remove(ids)
        };
        let (source_count, removed) = compaction.into_parts();
        Compaction::new(
            source_count,
            removed.into_iter().map(StereoBondId::from).collect(),
        )
        .expect("relation compaction contains valid stereo bond ids")
    }

    /// Reinsert saved entries at their original ids after restoring surviving topology ids.
    pub(crate) fn restore(
        &mut self,
        compaction: &Compaction<StereoBondId>,
        removed: Vec<(StereoBondId, BondId, Vec<StereoLigand>, StereoBondForm)>,
    ) {
        if compaction.removed().is_empty() {
            return;
        }
        let relations = Compaction::new(
            compaction.source_count(),
            compaction
                .removed()
                .iter()
                .copied()
                .map(RelationId::from)
                .collect(),
        )
        .expect("stereo bond compaction contains valid relation ids");
        let removed = removed
            .into_iter()
            .map(|(id, site, ligands, attributes)| {
                (
                    RelationId::from(id),
                    [EdgeId::from(site)],
                    ligands,
                    attributes,
                )
            })
            .collect();
        Arc::make_mut(&mut self.0).restore(&relations, removed);
    }

    /// Restore the original atom and bond ids in sites and ligands, preserving entry ids and attributes.
    pub(crate) fn restore_topology_ids(&mut self, compaction: &GraphCompaction) {
        if compaction.nodes().removed().is_empty() && compaction.edges().removed().is_empty() {
            return;
        }
        Arc::make_mut(&mut self.0).restore_participants(compaction);
    }

    pub(crate) fn replace_site(&mut self, id: StereoBondId, site: BondId) {
        Arc::make_mut(&mut self.0).replace_participants_1(id.into(), [site.into()]);
    }

    pub(crate) fn replace_ligands(&mut self, id: StereoBondId, ligands: &[StereoLigand]) {
        Arc::make_mut(&mut self.0).replace_participants_2(id.into(), ligands);
    }

    pub(crate) fn replace_ligand(
        &mut self,
        id: StereoBondId,
        position: usize,
        ligand: StereoLigand,
    ) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).replace_participant_2(id.into(), position, ligand);
    }

    pub(crate) fn insert_ligand(
        &mut self,
        id: StereoBondId,
        position: usize,
        ligand: StereoLigand,
    ) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).insert_participant_2(id.into(), position, ligand);
    }

    pub(crate) fn remove_ligand(&mut self, id: StereoBondId, position: usize) {
        let position = ParticipantPosition(position as u32);
        Arc::make_mut(&mut self.0).remove_participant_2(id.into(), position);
    }

    /// Translate surviving references without changing row ids, participant order, or attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_topology_ids(&mut self, topology: &GraphCompaction) {
        if (topology.nodes().removed().is_empty() && topology.edges().removed().is_empty())
            || self.count() == 0
        {
            return;
        }
        Arc::make_mut(&mut self.0).compact_participants(topology);
    }

    /// Map participant references, preserving entity ids, row order, attributes, and frames.
    ///
    /// # Panics
    /// Panics if a referenced node or edge has no image in `correspondence`.
    pub fn map(self, correspondence: &GraphCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every participant reference")
    }

    /// Map participant references, or return `None` if any reference has no image.
    /// Unreferenced nodes and edges need not have images. No entity is dropped.
    pub fn try_map(self, correspondence: &GraphCorrespondence) -> Option<Self> {
        Some(Self(Arc::new(self.0.try_map(correspondence)?)))
    }

    pub(crate) fn remap(self, remapping: &GraphRemapping) -> Self {
        Self(Arc::new(self.0.remap(remapping)))
    }

    /// Glue `right`, relabelled into this molecule's id space, onto `self`: a coinciding entry has
    /// its configuration reframed into the retained `self` ligand frame and then meets, a
    /// non-coinciding entry is carried in its own frame. `None` when a reframing is inadmissible or
    /// a coincident meet is bottom.
    pub(crate) fn glue(&self, right: &Self, correspondence: &GraphCorrespondence) -> Option<Self> {
        self.0
            .pushout(
                &right.clone().map(correspondence).0,
                // A stereo bond's site is a bond: the one entity kind scanning the edge index.
                |set, site, ligands| {
                    site.first()
                        .and_then(|&edge| set.coincident_to_edge(edge, site, ligands))
                },
                |(_, left_ligands, left), (_, right_ligands, right)| {
                    let action = Permutation::between(right_ligands, left_ligands)?;
                    right.clone().reframe_by(&action)?.meet(left)
                },
            )
            .map(|object| Self(Arc::new(object)))
    }

    pub(crate) fn into_entries(self) -> Vec<(BondId, Vec<StereoLigand>, StereoBondForm)> {
        Arc::try_unwrap(self.0)
            .unwrap_or_else(|shared| (*shared).clone())
            .into_entries()
            .into_iter()
            .map(|(site, ligands, attributes)| (BondId::from(site[0]), ligands, attributes))
            .collect()
    }
}

pub(crate) fn reframe_stereo_bonds_with(
    mut stereo_bonds: StereoBonds,
    mut visit: impl FnMut(StereoBondId, Permutation),
) -> Result<StereoBonds, Contradiction> {
    let set = Arc::make_mut(&mut stereo_bonds.0);
    for relation_id in set.ids().collect::<Vec<_>>() {
        let id = StereoBondId::from(relation_id);
        let action = stereo_bond_representative_action(set.participants_2(relation_id))
            .ok_or(Contradiction)?;
        let attributes = mem::take(set.data_mut(relation_id)).normalize()?;
        *set.data_mut(relation_id) = attributes
            .reframe_by(&action)
            .ok_or(Contradiction)?
            .normalize()?;
        set.permute_participants_2(relation_id, &participant_order(action));
        visit(id, action);
    }
    Ok(stereo_bonds)
}

impl Normalize for StereoBonds {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        for attributes in self.attributes_iter_mut() {
            *attributes = mem::take(attributes).normalize()?;
        }
        Ok(self)
    }
}

impl FrameTransport for StereoBonds {
    type Action = StereoBondsFrameAction;

    fn reframe_by(mut self, actions: &Self::Action) -> Option<Self> {
        let set = Arc::make_mut(&mut self.0);
        for relation_id in set.ids().collect::<Vec<_>>() {
            let action = actions.action(StereoBondId::from(relation_id))?;
            if action.degree() != set.participants_2(relation_id).len() {
                return None;
            }
            *set.data_mut(relation_id) = mem::take(set.data_mut(relation_id)).reframe_by(action)?;
            set.permute_participants_2(relation_id, &participant_order(*action));
        }
        Some(self)
    }
}

impl Reframe for StereoBonds {
    fn representative_action(&self) -> Self::Action {
        let actions = self
            .ids()
            .map(|id| {
                stereo_bond_representative_action(self.ligands(id))
                    .expect("integrity-valid stereo-bond frames have four ligands")
            })
            .collect();
        StereoBondsFrameAction::from_vec(actions)
            .expect("every selected stereo-bond action is block-preserving")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        reframe_stereo_bonds_with(self, |_, _| {})
    }
}

/// The reaction span's stereo atoms, one [`EntitySpan`] per entity against a single ligand frame.
/// The `Molecule` peer is [`StereoAtoms`]. Values are issued by
/// [`ReactionSpan`](super::reaction_span::ReactionSpan).
///
/// Clones share storage until mutation.
///
/// # Semantic properties
///
/// Transforming one clone leaves the other unchanged.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct StereoAtomSpans(
    Arc<FixedVarBirelationSet<NodeId, 1, StereoLigand, EntitySpan<StereoAtomForm>>>,
);

impl StereoAtomSpans {
    pub(crate) fn into_entries(
        self,
    ) -> Vec<(AtomId, Vec<StereoLigand>, EntitySpan<StereoAtomForm>)> {
        Arc::unwrap_or_clone(self.0)
            .into_entries()
            .into_iter()
            .map(|(site, ligands, span)| (AtomId::from(site[0]), ligands, span))
            .collect()
    }

    pub(crate) fn new(
        entries: Vec<(AtomId, Vec<StereoLigand>, EntitySpan<StereoAtomForm>)>,
    ) -> Self {
        Self(Arc::new(FixedVarBirelationSet::new(
            entries
                .into_iter()
                .map(|(site, ligands, span)| ([NodeId::from(site)], ligands, span))
                .collect(),
        )))
    }

    pub fn count(&self) -> usize {
        self.0.count()
    }

    pub fn contains(&self, id: StereoAtomId) -> bool {
        self.0.contains(RelationId::from(id))
    }

    pub fn ids(&self) -> impl ExactSizeIterator<Item = StereoAtomId> {
        self.0.ids().map(StereoAtomId::from)
    }

    /// The atom `id` is borne by.
    pub fn site(&self, id: StereoAtomId) -> AtomId {
        AtomId::from(self.0.participants_1(RelationId::from(id))[0])
    }

    /// The ligands of `id`, in the frame both carried sides are read against.
    pub fn ligands(&self, id: StereoAtomId) -> &[StereoLigand] {
        self.0.participants_2(RelationId::from(id))
    }

    pub fn attributes(&self, id: StereoAtomId) -> &EntitySpan<StereoAtomForm> {
        self.0.data(RelationId::from(id))
    }

    /// Map participant references, preserving entity ids, row order, attributes, and frames.
    ///
    /// # Panics
    /// Panics if a referenced node or edge has no image in `correspondence`.
    pub fn map(self, correspondence: &GraphCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every participant reference")
    }

    /// Map participant references, or return `None` if any reference has no image.
    /// Unreferenced nodes and edges need not have images. No entity is dropped.
    pub fn try_map(self, correspondence: &GraphCorrespondence) -> Option<Self> {
        Some(Self(Arc::new(self.0.try_map(correspondence)?)))
    }

    pub(crate) fn remap(self, remapping: &GraphRemapping) -> Self {
        Self(Arc::new(self.0.remap(remapping)))
    }
}

impl Normalize for StereoAtomSpans {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        let set = Arc::make_mut(&mut self.0);
        for id in set.ids().collect::<Vec<_>>() {
            *set.data_mut(id) = mem::take(set.data_mut(id)).normalize()?;
        }
        Ok(self)
    }
}

impl FrameTransport for StereoAtomSpans {
    type Action = StereoAtomsFrameAction;

    fn reframe_by(mut self, actions: &Self::Action) -> Option<Self> {
        let set = Arc::make_mut(&mut self.0);
        for relation_id in set.ids().collect::<Vec<_>>() {
            let action = actions.action(StereoAtomId::from(relation_id))?;
            if action.degree() != set.participants_2(relation_id).len() {
                return None;
            }
            *set.data_mut(relation_id) = mem::take(set.data_mut(relation_id)).reframe_by(action)?;
            set.permute_participants_2(relation_id, &participant_order(*action));
        }
        Some(self)
    }
}

impl Reframe for StereoAtomSpans {
    fn representative_action(&self) -> Self::Action {
        let actions = self
            .ids()
            .map(|id| {
                stereo_atom_representative_action(self.ligands(id))
                    .expect("integrity-valid stereo-atom frames fit the bounded action")
            })
            .collect();
        StereoAtomsFrameAction::from_vec(actions)
            .expect("every bounded permutation is a stereo-atom action")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        reframe_stereo_atom_spans_with(self, |_, _| {})
    }
}

pub(crate) fn reframe_stereo_atom_spans_with(
    mut stereo_atoms: StereoAtomSpans,
    mut visit: impl FnMut(StereoAtomId, Permutation),
) -> Result<StereoAtomSpans, Contradiction> {
    let set = Arc::make_mut(&mut stereo_atoms.0);
    for relation_id in set.ids().collect::<Vec<_>>() {
        let id = StereoAtomId::from(relation_id);
        let action = stereo_atom_representative_action(set.participants_2(relation_id))
            .ok_or(Contradiction)?;
        let span = mem::take(set.data_mut(relation_id)).normalize()?;
        *set.data_mut(relation_id) = span.reframe_by(&action).ok_or(Contradiction)?.normalize()?;
        set.permute_participants_2(relation_id, &participant_order(action));
        visit(id, action);
    }
    Ok(stereo_atoms)
}

/// The reaction span's stereo bonds, one [`EntitySpan`] per entity against a single ligand frame.
/// The `Molecule` peer is [`StereoBonds`]. Values are issued by
/// [`ReactionSpan`](super::reaction_span::ReactionSpan).
///
/// Clones share storage until mutation.
///
/// # Semantic properties
///
/// Transforming one clone leaves the other unchanged.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct StereoBondSpans(
    Arc<FixedVarBirelationSet<EdgeId, 1, StereoLigand, EntitySpan<StereoBondForm>>>,
);

impl StereoBondSpans {
    pub(crate) fn into_entries(
        self,
    ) -> Vec<(BondId, Vec<StereoLigand>, EntitySpan<StereoBondForm>)> {
        Arc::unwrap_or_clone(self.0)
            .into_entries()
            .into_iter()
            .map(|(site, ligands, span)| (BondId::from(site[0]), ligands, span))
            .collect()
    }

    pub(crate) fn new(
        entries: Vec<(BondId, Vec<StereoLigand>, EntitySpan<StereoBondForm>)>,
    ) -> Self {
        Self(Arc::new(FixedVarBirelationSet::new(
            entries
                .into_iter()
                .map(|(site, ligands, span)| ([EdgeId::from(site)], ligands, span))
                .collect(),
        )))
    }

    pub fn count(&self) -> usize {
        self.0.count()
    }

    pub fn contains(&self, id: StereoBondId) -> bool {
        self.0.contains(RelationId::from(id))
    }

    pub fn ids(&self) -> impl ExactSizeIterator<Item = StereoBondId> {
        self.0.ids().map(StereoBondId::from)
    }

    /// The bond `id` is borne by.
    pub fn site(&self, id: StereoBondId) -> BondId {
        BondId::from(self.0.participants_1(RelationId::from(id))[0])
    }

    /// The ligands of `id`, in the frame both carried sides are read against.
    pub fn ligands(&self, id: StereoBondId) -> &[StereoLigand] {
        self.0.participants_2(RelationId::from(id))
    }

    pub fn attributes(&self, id: StereoBondId) -> &EntitySpan<StereoBondForm> {
        self.0.data(RelationId::from(id))
    }

    /// Map participant references, preserving entity ids, row order, attributes, and frames.
    ///
    /// # Panics
    /// Panics if a referenced node or edge has no image in `correspondence`.
    pub fn map(self, correspondence: &GraphCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every participant reference")
    }

    /// Map participant references, or return `None` if any reference has no image.
    /// Unreferenced nodes and edges need not have images. No entity is dropped.
    pub fn try_map(self, correspondence: &GraphCorrespondence) -> Option<Self> {
        Some(Self(Arc::new(self.0.try_map(correspondence)?)))
    }

    pub(crate) fn remap(self, remapping: &GraphRemapping) -> Self {
        Self(Arc::new(self.0.remap(remapping)))
    }
}

impl Normalize for StereoBondSpans {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        let set = Arc::make_mut(&mut self.0);
        for id in set.ids().collect::<Vec<_>>() {
            *set.data_mut(id) = mem::take(set.data_mut(id)).normalize()?;
        }
        Ok(self)
    }
}

impl FrameTransport for StereoBondSpans {
    type Action = StereoBondsFrameAction;

    fn reframe_by(mut self, actions: &Self::Action) -> Option<Self> {
        let set = Arc::make_mut(&mut self.0);
        for relation_id in set.ids().collect::<Vec<_>>() {
            let action = actions.action(StereoBondId::from(relation_id))?;
            if action.degree() != set.participants_2(relation_id).len() {
                return None;
            }
            *set.data_mut(relation_id) = mem::take(set.data_mut(relation_id)).reframe_by(action)?;
            set.permute_participants_2(relation_id, &participant_order(*action));
        }
        Some(self)
    }
}

impl Reframe for StereoBondSpans {
    fn representative_action(&self) -> Self::Action {
        let actions = self
            .ids()
            .map(|id| {
                stereo_bond_representative_action(self.ligands(id))
                    .expect("integrity-valid stereo-bond frames have four ligands")
            })
            .collect();
        StereoBondsFrameAction::from_vec(actions)
            .expect("every selected stereo-bond action is block-preserving")
    }

    fn reframe(self) -> Result<Self, Contradiction> {
        reframe_stereo_bond_spans_with(self, |_, _| {})
    }
}

pub(crate) fn reframe_stereo_bond_spans_with(
    mut stereo_bonds: StereoBondSpans,
    mut visit: impl FnMut(StereoBondId, Permutation),
) -> Result<StereoBondSpans, Contradiction> {
    let set = Arc::make_mut(&mut stereo_bonds.0);
    for relation_id in set.ids().collect::<Vec<_>>() {
        let id = StereoBondId::from(relation_id);
        let action = stereo_bond_representative_action(set.participants_2(relation_id))
            .ok_or(Contradiction)?;
        let span = mem::take(set.data_mut(relation_id)).normalize()?;
        *set.data_mut(relation_id) = span.reframe_by(&action).ok_or(Contradiction)?.normalize()?;
        set.permute_participants_2(relation_id, &participant_order(action));
        visit(id, action);
    }
    Ok(stereo_bonds)
}

/// Defines the stereo entity forms.
macro_rules! stereo_element {
    (
        $(#[doc = $doc:literal])+
        $name:ident, $constraints:ident, $constraint:ident, $allows_action:expr
    ) => {
        $(#[doc = $doc])+
        ///
        /// A stored arrangement does not assert stereogenicity; nonstereogenic and
        /// prostereogenic arrangements remain representable.
        ///
        /// Constraints derive their meaning from the configuration's kind. With an
        /// undetermined configuration they remain in raw storage but are semantically
        /// vacuous. A known kind with an undetermined coset retains its constraints.
        /// Raw equality, hashing, and mutation observe the stored payload.
        ///
        /// # Semantic properties
        ///
        /// Normalization discards kindless constraints before interpreting their contents.
        /// Lattice operations and normalized equality ignore that payload, including
        /// contradictions within it. Meeting with a kinded form cannot activate it;
        /// joining to an undetermined kind discards the result's constraints.
        #[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name {
            pub configuration: StereoConfigurationForm,
            pub constraints: $constraints,
        }

        impl Normalize for $name {
            fn normalize(self) -> Result<Self, Contradiction> {
                if self.configuration.is_undetermined() {
                    return Ok(Self::default());
                }
                Ok(Self {
                    configuration: self.configuration.normalize()?,
                    constraints: self.constraints.normalize()?,
                })
            }

            fn normalized_eq(&self, other: &Self) -> bool {
                if self == other {
                    return true;
                }
                if self.configuration.is_undetermined() {
                    return other.configuration.is_undetermined();
                }
                if other.configuration.is_undetermined() {
                    return false;
                }
                self.clone().normalize() == other.clone().normalize()
            }
        }

        impl Lattice for $name {
            fn is_undetermined(&self) -> bool {
                self.configuration.is_undetermined()
            }

            fn is_ground(&self) -> bool {
                self.configuration.is_ground() && self.constraints.is_ground()
            }

            fn meet(&self, other: &Self) -> Option<Self> {
                if self.configuration.is_undetermined() {
                    if other.configuration.is_undetermined() {
                        return Some(Self::default());
                    }
                    return other.clone().normalize().ok();
                }
                if other.configuration.is_undetermined() {
                    return self.clone().normalize().ok();
                }
                Some(Self {
                    configuration: self.configuration.meet(&other.configuration)?,
                    constraints: self.constraints.meet(&other.constraints)?,
                })
            }

            fn join(&self, other: &Self) -> Result<Self, NoJoinError> {
                let configuration = self.configuration.join(&other.configuration)?;
                let constraints = if configuration.is_undetermined()
                    || self.constraints.is_empty()
                    || other.constraints.is_empty()
                {
                    $constraints::new()
                } else {
                    self.constraints.join(&other.constraints)?
                };
                Ok(Self { configuration, constraints })
            }

            fn matches(&self, target: &Self) -> bool {
                if self.configuration.is_undetermined() {
                    return target.is_compatible(target);
                }
                self.configuration.matches(&target.configuration)
                    && self.constraints.matches(&target.constraints)
            }

            fn is_compatible(&self, other: &Self) -> bool {
                if !self.configuration.is_compatible(&other.configuration) {
                    return false;
                }
                match (
                    self.configuration.is_undetermined(),
                    other.configuration.is_undetermined(),
                ) {
                    (true, true) => true,
                    (true, false) => other.constraints.is_compatible(&other.constraints),
                    (false, true) => self.constraints.is_compatible(&self.constraints),
                    (false, false) => self.constraints.is_compatible(&other.constraints),
                }
            }
        }

        impl $name {
            /// Concrete: every inherent field is ground; the constraint
            /// channel does not bear on concreteness.
            pub fn is_concrete(&self) -> bool {
                let $name {
                    configuration,
                    constraints: _,
                } = self;
                configuration.is_ground()
            }
        }


        impl FrameTransport for $constraint {
            type Action = Permutation;

            fn reframe_by(self, action: &Self::Action) -> Option<Self> {
                if !($allows_action)(*action) {
                    return None;
                }
                let inverse = action.inverse();
                let reframe_permutation = |value: LigandPermutation| {
                    (value.0.degree() == action.degree()).then(|| {
                        LigandPermutation(inverse.compose(value.0).compose(*action))
                    })
                };
                Some(match self {
                    Self::LigandSymmetry(symmetry) => Self::LigandSymmetry(LigandSymmetryForm {
                        permutation: OrientedLigandPermutation {
                            permutation: reframe_permutation(symmetry.permutation.permutation)?,
                            orientation: symmetry.permutation.orientation,
                        },
                        invariant: symmetry.invariant,
                    }),
                    Self::Topicity(topicity) => {
                        let first = topicity.pair.first().index();
                        let second = topicity.pair.second().index();
                        if first >= action.degree() || second >= action.degree() {
                            return None;
                        }
                        Self::Topicity(TopicityForm {
                            pair: StereoLigandPair::new(
                                inverse.apply(first).into(),
                                inverse.apply(second).into(),
                            ),
                            relation: topicity.relation,
                        })
                    }
                    Self::Stereogenicity(stereogenicity) => {
                        Self::Stereogenicity(stereogenicity)
                    }
                })
            }
        }

        impl FrameTransport for $constraints {
            type Action = Permutation;

            fn reframe_by(self, action: &Self::Action) -> Option<Self> {
                if !($allows_action)(*action) {
                    return None;
                }
                self.into_iter()
                    .map(|constraint| {
                        constraint.reframe_by(action)
                    })
                    .collect()
            }
        }

        /// Configuration, permutation-valued constraints, and topicity positions move together.
        /// `None` when the permutation is not an action of the configured stereo kind or its degree
        /// is incompatible with a frame-relative constraint.
        impl FrameTransport for $name {
            type Action = Permutation;

            fn reframe_by(self, action: &Self::Action) -> Option<Self> {
                if !($allows_action)(*action) {
                    return None;
                }
                let Self {
                    configuration,
                    constraints,
                } = self;
                Some(Self {
                    configuration: configuration.reframe_by(action)?,
                    constraints: constraints.reframe_by(action)?,
                })
            }
        }

        impl From<&str> for $name {
            fn from(s: &str) -> Self {
                s.parse()
                    .expect(concat!("invalid ", stringify!($name), " string"))
            }
        }

        impl $name {
            pub fn new(kind: StereoKind, coset: impl Into<StereoCoset>) -> Self {
                Self {
                    configuration: StereoConfigurationForm::kinded(kind, coset),
                    constraints: $constraints::new(),
                }
            }

            /// Add a single constraint, replacing any existing entry with the same key.
            pub fn with_constraint(mut self, constraint: impl Into<$constraint>) -> Self {
                self.constraints.set(constraint.into());
                self
            }

            /// Add each constraint from iterator.
            pub fn with_constraints<I>(mut self, constraints: I) -> Self
            where
                I: IntoIterator,
                I::Item: Into<$constraint>,
            {
                self.constraints.extend(constraints.into_iter().map(Into::into));
                self
            }

            /// Returns true when the stored stereo kind or coset is undetermined.
            pub fn is_wildcard(&self) -> bool {
                matches!(
                    self.configuration,
                    StereoConfigurationForm::Undetermined
                        | StereoConfigurationForm::Kinded(_, StereoCoset::Undetermined)
                )
            }

            /// Retain the description unchanged; stereo configurations have no concrete default.
            pub fn into_concrete(self) -> Self {
                self
            }

            /// Apply a ligand-position permutation to the configuration in its current frame.
            /// Frame-relative constraints are unchanged; use [`FrameTransport::reframe_by`] when the
            /// stored ligand frame itself is reordered.
            pub fn apply(&self, permutation: Permutation) -> Option<Self> {
                Some(Self {
                    configuration: self.configuration.apply(permutation)?,
                    constraints: self.constraints.clone(),
                })
            }

            /// The kind involution (`~`).
            pub fn swap(&self) -> Option<Self> {
                Some(Self {
                    configuration: self.configuration.swap()?,
                    constraints: self.constraints.clone(),
                })
            }

            /// The enantiomer / mirror (`'`).
            pub fn mirror(&self) -> Option<Self> {
                Some(Self {
                    configuration: self.configuration.mirror()?,
                    constraints: self.constraints.clone(),
                })
            }

        }

    };
}

stereo_element! {
    /// Stereo atom form with geometry class, configuration, and per-site constraints.
    StereoAtomForm, StereoAtomConstraintsForm, StereoAtomConstraintForm, |_: Permutation| true
}

stereo_element! {
    /// Stereo bond form with cis/trans configuration and per-site constraints.
    StereoBondForm, StereoBondConstraintsForm, StereoBondConstraintForm, |action: Permutation| {
        StereoKind::CisTrans.class_key().space().allows(action)
    }
}

/// Field discriminants of [`StereoAtomForm`], mirroring `StereoAtomFieldChange`'s variants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, VariantArray)]
pub enum StereoAtomFieldKind {
    Configuration,
}

impl StereoAtomFieldKind {
    /// The behavior of the field under an action on the participant frame of its entity.
    pub fn reframe_kind(self) -> ReframeKind {
        match self {
            Self::Configuration => ReframeKind::Relative,
        }
    }
}

/// Field discriminants of [`StereoBondForm`], mirroring `StereoBondFieldChange`'s variants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, VariantArray)]
pub enum StereoBondFieldKind {
    Configuration,
}

impl StereoBondFieldKind {
    /// The behavior of the field under an action on the participant frame of its entity.
    pub fn reframe_kind(self) -> ReframeKind {
        match self {
            Self::Configuration => ReframeKind::Relative,
        }
    }
}

/// Configuration portion of a stereo-element update.
///
/// `Unchanged` omits the field, `Undetermined` explicitly clears it, and
/// `Kinded` carries either an absolute coset or a kind-only relative update.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoConfigurationUpdate {
    #[default]
    Unchanged,
    Undetermined,
    Kinded {
        kind: StereoKind,
        coset: Option<StereoCoset>,
    },
}

impl StereoConfigurationUpdate {
    pub(crate) fn apply_to(&self, current: &StereoConfigurationForm) -> StereoConfigurationForm {
        match self {
            Self::Unchanged => current.clone(),
            Self::Undetermined => StereoConfigurationForm::Undetermined,
            Self::Kinded {
                kind,
                coset: Some(coset),
            } => StereoConfigurationForm::kinded(*kind, coset.clone()),
            Self::Kinded { kind, coset: None } => match current {
                StereoConfigurationForm::Kinded(current_kind, current_coset)
                    if current_kind == kind =>
                {
                    StereoConfigurationForm::kinded(*kind, current_coset.clone())
                }
                _ => StereoConfigurationForm::kinded(*kind, StereoCoset::Undetermined),
            },
        }
    }

    pub(crate) fn kind(&self) -> Option<StereoKind> {
        match self {
            Self::Kinded { kind, .. } => Some(*kind),
            Self::Unchanged | Self::Undetermined => None,
        }
    }
}

/// Attribute update for a stereo atom.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct StereoAtomUpdate {
    pub configuration: StereoConfigurationUpdate,
    pub constraints: StereoAtomConstraintsForm,
}

/// Attribute update for a stereo bond.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct StereoBondUpdate {
    pub configuration: StereoConfigurationUpdate,
    pub constraints: StereoBondConstraintsForm,
}

impl StereoAtomForm {
    /// Apply a raw attribute update, retaining constraints even when the result is kindless.
    pub fn update(&self, update: &StereoAtomUpdate) -> Self {
        let mut constraints = self.constraints.clone();
        constraints.update(&update.constraints);
        Self {
            configuration: update.configuration.apply_to(&self.configuration),
            constraints,
        }
    }

    /// Derive the minimal normalized attribute update carrying `self` to `other`.
    ///
    /// Constraint differences are omitted when the target is kindless.
    ///
    /// # Semantic properties
    ///
    /// For normalizable source and target forms,
    /// `self.update(&self.difference_to(other)).normalized_eq(other)` holds.
    /// This does not preserve latent kindless payload for a later kind assignment.
    pub fn difference_to(&self, other: &Self) -> StereoAtomUpdate {
        let mut constraints = StereoAtomConstraintsForm::new();
        if other.configuration.kind().is_some() {
            for new in other.constraints.iter() {
                if self
                    .constraints
                    .get(new.key())
                    .is_none_or(|old| !old.normalized_eq(new))
                {
                    constraints.set(new.clone());
                }
            }
            for old in self.constraints.iter() {
                if other.constraints.get(old.key()).is_none() {
                    constraints.set(old.as_undetermined());
                }
            }
        }
        let configuration = if self.configuration.normalized_eq(&other.configuration) {
            match self.configuration.kind() {
                Some(kind) if !constraints.is_empty() => {
                    StereoConfigurationUpdate::Kinded { kind, coset: None }
                }
                _ => StereoConfigurationUpdate::Unchanged,
            }
        } else {
            match &other.configuration {
                StereoConfigurationForm::Undetermined => StereoConfigurationUpdate::Undetermined,
                StereoConfigurationForm::Kinded(kind, coset) => StereoConfigurationUpdate::Kinded {
                    kind: *kind,
                    coset: Some(coset.clone()),
                },
            }
        };
        StereoAtomUpdate {
            configuration,
            constraints,
        }
    }
}

/// The color of a [`StereoAtomForm`]: the stereo kind and the stereogenicity constraint. The coset
/// and the other constraints are relative to the ligand frame and are not part of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct StereoAtomColor<'a> {
    kind: Option<StereoKind>,
    stereogenicity: &'a StereogenicityForm,
}

/// The field color of [`StereoAtomForm`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct StereoAtomFieldColor {
    kind: Option<StereoKind>,
}

impl AsColor for StereoAtomForm {
    type Color<'a> = StereoAtomColor<'a>;
    type FieldColor<'a> = StereoAtomFieldColor;

    fn as_color(&self) -> Self::Color<'_> {
        StereoAtomColor {
            kind: self.configuration.kind(),
            stereogenicity: self.constraints.stereogenicity(),
        }
    }

    fn as_field_color(&self) -> Self::FieldColor<'_> {
        StereoAtomFieldColor {
            kind: self.configuration.kind(),
        }
    }
}

impl StereoBondForm {
    /// Apply a raw attribute update, retaining constraints even when the result is kindless.
    pub fn update(&self, update: &StereoBondUpdate) -> Self {
        let mut constraints = self.constraints.clone();
        constraints.update(&update.constraints);
        Self {
            configuration: update.configuration.apply_to(&self.configuration),
            constraints,
        }
    }

    /// Derive the minimal normalized attribute update carrying `self` to `other`.
    ///
    /// Constraint differences are omitted when the target is kindless.
    ///
    /// # Semantic properties
    ///
    /// For normalizable source and target forms,
    /// `self.update(&self.difference_to(other)).normalized_eq(other)` holds.
    /// This does not preserve latent kindless payload for a later kind assignment.
    pub fn difference_to(&self, other: &Self) -> StereoBondUpdate {
        let mut constraints = StereoBondConstraintsForm::new();
        if other.configuration.kind().is_some() {
            for new in other.constraints.iter() {
                if self
                    .constraints
                    .get(new.key())
                    .is_none_or(|old| !old.normalized_eq(new))
                {
                    constraints.set(new.clone());
                }
            }
            for old in self.constraints.iter() {
                if other.constraints.get(old.key()).is_none() {
                    constraints.set(old.as_undetermined());
                }
            }
        }
        let configuration = if self.configuration.normalized_eq(&other.configuration) {
            match self.configuration.kind() {
                Some(kind) if !constraints.is_empty() => {
                    StereoConfigurationUpdate::Kinded { kind, coset: None }
                }
                _ => StereoConfigurationUpdate::Unchanged,
            }
        } else {
            match &other.configuration {
                StereoConfigurationForm::Undetermined => StereoConfigurationUpdate::Undetermined,
                StereoConfigurationForm::Kinded(kind, coset) => StereoConfigurationUpdate::Kinded {
                    kind: *kind,
                    coset: Some(coset.clone()),
                },
            }
        };
        StereoBondUpdate {
            configuration,
            constraints,
        }
    }
}

/// The color of a [`StereoBondForm`]: the stereo kind and the stereogenicity constraint. The coset
/// and the other constraints are relative to the ligand frame and are not part of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct StereoBondColor<'a> {
    kind: Option<StereoKind>,
    stereogenicity: &'a StereogenicityForm,
}

/// The field color of [`StereoBondForm`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct StereoBondFieldColor {
    kind: Option<StereoKind>,
}

impl AsColor for StereoBondForm {
    type Color<'a> = StereoBondColor<'a>;
    type FieldColor<'a> = StereoBondFieldColor;

    fn as_color(&self) -> Self::Color<'_> {
        StereoBondColor {
            kind: self.configuration.kind(),
            stereogenicity: self.constraints.stereogenicity(),
        }
    }

    fn as_field_color(&self) -> Self::FieldColor<'_> {
        StereoBondFieldColor {
            kind: self.configuration.kind(),
        }
    }
}

/// Stereo kind: the atom-centered coordination geometries and the bond-centered cis/trans kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, strum::EnumCount)]
pub enum StereoKind {
    Tetrahedral,
    CisTrans,
    Axial,
    SquarePlanar,
    TrigonalBipyramidal,
    Octahedral,
}

impl StereoKind {
    /// The `umol-perm` class key for this stereo kind.
    pub fn class_key(self) -> ClassKey {
        match self {
            StereoKind::Tetrahedral => ClassKey::Tetrahedral,
            StereoKind::CisTrans => ClassKey::CisTrans,
            StereoKind::Axial => ClassKey::Axial,
            StereoKind::SquarePlanar => ClassKey::SquarePlanar,
            StereoKind::TrigonalBipyramidal => ClassKey::TrigonalBipyramidal,
            StereoKind::Octahedral => ClassKey::Octahedral,
        }
    }

    /// Number of ligand positions in this stereo kind.
    pub fn degree(self) -> usize {
        self.class_key().space().degree()
    }

    /// Number of cosets/configurations in this stereo kind.
    pub fn count(self) -> usize {
        self.class_key().space().count()
    }

    /// Whether this stereo kind can encode local handedness.
    pub fn is_chiral_class(self) -> bool {
        self.class_key().space().is_chiral()
    }

    /// Kind-specific `~` involution. Chiral kinds borrow the orientation-reversing
    /// generator from umol-perm; achiral kinds use a chosen ligand swap (no improper
    /// generator to borrow — theirs is the identity):
    /// - cis/trans: swap the two configurations
    /// - square-planar: swap the diagonal ligand pair
    pub fn involution(self) -> Permutation {
        let coset_space = self.class_key().space();
        if coset_space.is_chiral() {
            coset_space.improper()
        } else {
            match self {
                StereoKind::CisTrans => Permutation::from_image(&[1, 0, 2, 3]),
                StereoKind::SquarePlanar => Permutation::from_image(&[2, 1, 0, 3]),
                _ => unreachable!("only achiral kinds reach the chosen-swap branch"),
            }
        }
    }

    /// Act on coset index `index` by `permutation`, through the class's coset algebra.
    pub fn act(self, index: u32, permutation: Permutation) -> Option<u32> {
        self.class_key().space().reindex(index, permutation)
    }

    /// The mirror (improper, μ) generator as a permutation: chiral kinds use the
    /// orientation-reversing generator; achiral kinds act trivially on cosets.
    pub fn mirror_permutation(self) -> Permutation {
        if self.is_chiral_class() {
            self.class_key().space().improper()
        } else {
            Permutation::identity(self.degree())
        }
    }

    /// Whether `g` and `h` induce the same coset permutation for this kind.
    fn coset_action_eq(self, g: Permutation, h: Permutation) -> bool {
        let s = self.class_key().space();
        (0..s.count() as u32).all(|i| s.reindex(i, g) == s.reindex(i, h))
    }

    /// Normalize coset permutation, priority `Mirror > Swap > Apply`; `None`
    /// when it acts as the identity on cosets.
    pub fn canonicalize_permutation(self, g: Permutation) -> Option<CosetOp> {
        if self.coset_action_eq(g, Permutation::identity(self.degree())) {
            None
        } else if self.is_chiral_class() && self.coset_action_eq(g, self.mirror_permutation()) {
            Some(CosetOp::Mirror)
        } else if self.coset_action_eq(g, self.involution()) {
            Some(CosetOp::Swap)
        } else {
            Some(CosetOp::Apply(g))
        }
    }
}

/// Permutation in canonical priority form, `Mirror` > `Swap` > `Apply`, kind-dependent.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CosetOp {
    Swap,
    Mirror,
    Apply(Permutation),
}

/// Topicity of two ligands of one stereo atom or stereo bond (derived ground value).
///
/// The variants are the topic relations of
/// [Mislow and Siegel (1984)](https://doi.org/10.1021/ja00323a043), Figure 1. The symmetry
/// operations are those that keep the stereo atom or stereo bond in place.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, VariantArray)]
pub enum Topicity {
    /// Ligands of the same constitution that a proper symmetry operation relates.
    Homotopic,
    /// Ligands of the same constitution that only an improper symmetry operation relates.
    Enantiotopic,
    /// Ligands of the same constitution that no symmetry operation relates.
    Diastereotopic,
    /// Ligands of different constitution, "constitutionally heterotopic" in the paper.
    Distinct,
}

/// Stereogenicity of one stereo atom or stereo bond (derived ground value).
///
/// The definitions follow [Mislow and Siegel (1984)](https://doi.org/10.1021/ja00323a043).
/// A stereogenic center is one that "can have two non-equivalent configurations" (footnote 24).
/// A prostereogenic one is a center where "replacement of a single ligand leads to a stereogenic
/// center" (p. 3326 and footnote 74). The IUPAC recommendations of
/// [1974](https://doi.org/10.1351/pac197645010011), Rule E-4.12, and of
/// [1996](https://doi.org/10.1351/pac199668122193) call such a center prochiral.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, VariantArray)]
pub enum Stereogenicity {
    /// Not stereogenic, and no replacement of a single ligand by a new one makes it stereogenic.
    Nonstereogenic,
    /// Not stereogenic, and stereogenic after one ligand is replaced by a new one.
    Prostereogenic,
    /// Another coset of its kind gives a different molecule.
    Stereogenic,
}

/// Kind of stereogenic site for one stereo atom or stereo bond.
///
/// The class is a property of the constitution, decided among the stereo atoms and stereo bonds
/// the molecule has. It does not depend on the configurations stored in them.
/// The kinds are computed together by
/// [Molecule::stereogenic_site_kinds](crate::ir::Molecule::stereogenic_site_kinds).
///
/// "Stereogenic unit" is the term of the IUPAC recommendations of
/// [1996](https://doi.org/10.1351/pac199668122193) for a focus of stereoisomerism. The two kinds
/// of stereogenic unit are those of
/// [Razinger et al. (1993)](https://doi.org/10.1021/ci00016a003) and of
/// [Perdih and Razinger (1994)](https://doi.org/10.1016/S0957-4166(00)86237-0).
/// [`Self::Prostereogenic`] is the term of
/// [Mislow and Siegel (1984)](https://doi.org/10.1021/ja00323a043), footnote 74.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum StereogenicSiteKind {
    /// A stereogenic unit whose ligands are constitutionally different: the "true-stereocenter"
    /// of Razinger et al. and the "constitutional stereogenic centre" of Perdih and Razinger.
    Constitutional,
    /// A stereogenic unit with constitutionally equal ligands, whose configuration changes the
    /// stereoisomer for some assignment of the other units: the "para-stereocenter" of Razinger
    /// et al. and the "configurational stereogenic centre" of Perdih and Razinger.
    Configurational,
    /// Not a stereogenic unit, and one after a single ligand is replaced by a new one.
    Prostereogenic,
    /// None of the other three.
    Nonstereogenic,
}

/// Element-side stereo configuration: either undetermined (geometry not yet
/// known, so no coset) or `Kinded` — a concrete geometry bound to a coset that
/// may still be open. `*` (`Undetermined`) and `Th*` (`Kinded(Tetrahedral,
/// Undetermined)`) are distinct. `normalize` folds the coset under the kind.
/// Consumers check the configuration prerequisites their operations require.
/// Neither aggregate construction nor normalization validates coset ranges.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoConfigurationForm {
    #[default]
    Undetermined,
    Kinded(StereoKind, StereoCoset),
}

impl StereoConfigurationForm {
    pub fn undetermined() -> Self {
        Self::Undetermined
    }

    pub fn kinded(kind: StereoKind, coset: impl Into<StereoCoset>) -> Self {
        Self::Kinded(kind, coset.into())
    }

    /// The coordination-geometry kind, or `None` when undetermined.
    pub fn kind(&self) -> Option<StereoKind> {
        match self {
            Self::Kinded(kind, _) => Some(*kind),
            Self::Undetermined => None,
        }
    }

    /// The coset, or `None` when undetermined.
    pub fn coset(&self) -> Option<&StereoCoset> {
        match self {
            Self::Kinded(_, coset) => Some(coset),
            Self::Undetermined => None,
        }
    }

    /// Mutable access to the coset, or `None` when undetermined.
    pub fn coset_mut(&mut self) -> Option<&mut StereoCoset> {
        match self {
            Self::Kinded(_, coset) => Some(coset),
            Self::Undetermined => None,
        }
    }

    /// Relabel the ligand positions (`^`); `Undetermined` is fixed.
    /// Returns `None` for an action incompatible with the known kind or an out-of-range literal index.
    pub fn apply(&self, permutation: Permutation) -> Option<Self> {
        self.map_kinded(|kind, coset| coset.apply(kind, permutation))
    }

    /// The kind involution (`~`).
    pub fn swap(&self) -> Option<Self> {
        self.map_kinded(|kind, coset| coset.swap(kind))
    }

    /// The enantiomer / mirror (`'`).
    pub fn mirror(&self) -> Option<Self> {
        self.map_kinded(|kind, coset| coset.mirror(kind))
    }

    fn map_kinded(
        &self,
        f: impl FnOnce(StereoKind, &StereoCoset) -> Option<StereoCoset>,
    ) -> Option<Self> {
        Some(match self {
            Self::Undetermined => Self::Undetermined,
            Self::Kinded(kind, coset) => Self::Kinded(*kind, f(*kind, coset)?),
        })
    }

    /// Overwrite with `other`, field-wise: an `Undetermined` `other` keeps `self`; a same-kind
    /// `other` with an `Undetermined` coset keeps `self`'s coset (a partial that fixes only the
    /// kind); a differing kind or a determined coset overrides wholesale.
    pub fn update(&self, other: &Self) -> Self {
        match (self, other) {
            (_, Self::Undetermined) => self.clone(),
            (Self::Kinded(ks, cs), Self::Kinded(ko, StereoCoset::Undetermined)) if ks == ko => {
                Self::Kinded(*ks, cs.clone())
            }
            (_, Self::Kinded(..)) => other.clone(),
        }
    }
}

impl From<(StereoKind, u32)> for StereoConfigurationForm {
    fn from((kind, coset): (StereoKind, u32)) -> Self {
        Self::Kinded(kind, StereoCoset::Lit(coset))
    }
}

/// Encodes Ccw/Cw as tetrahedral cosets 0/1.
impl From<TetrahedralConfiguration> for StereoConfigurationForm {
    fn from(configuration: TetrahedralConfiguration) -> Self {
        let coset = match configuration {
            TetrahedralConfiguration::Ccw => 0,
            TetrahedralConfiguration::Cw => 1,
        };
        Self::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(coset))
    }
}

/// Encodes Z/E as cis/trans cosets 0/1.
impl From<CisTransConfiguration> for StereoConfigurationForm {
    fn from(configuration: CisTransConfiguration) -> Self {
        let coset = match configuration {
            CisTransConfiguration::Z => 0,
            CisTransConfiguration::E => 1,
        };
        Self::Kinded(StereoKind::CisTrans, StereoCoset::Lit(coset))
    }
}

impl Normalize for StereoConfigurationForm {
    fn normalize(self) -> Result<Self, Contradiction> {
        Ok(match self {
            Self::Kinded(kind, coset) => Self::Kinded(kind, canon_coset(coset, kind)?),
            Self::Undetermined => Self::Undetermined,
        })
    }

    /// Delegates to the coset comparison under a shared kind; values of different kinds are
    /// equal only when both are unsatisfiable.
    fn normalized_eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Kinded(kind, a), Self::Kinded(other_kind, b)) if kind == other_kind => {
                coset_normalized_eq(a, b, *kind)
            }
            (Self::Kinded(kind, a), Self::Kinded(other_kind, b)) => {
                canon_coset(a.clone(), *kind).is_err()
                    && canon_coset(b.clone(), *other_kind).is_err()
            }
            _ => self == other,
        }
    }
}

impl AsLit for StereoConfigurationForm {
    type Lit = StereoConfiguration;

    fn as_lit(&self) -> Option<StereoConfiguration> {
        match self {
            Self::Kinded(kind, coset) => coset
                .as_lit()
                .map(|coset| StereoConfiguration { kind: *kind, coset }),
            Self::Undetermined => None,
        }
    }
}

impl FrameTransport for StereoConfigurationForm {
    type Action = Permutation;

    /// The coset under the kind's action; an undetermined configuration has no kind and carries
    /// unchanged. `None` when the permutation is not an action of the configured kind.
    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        if self.kind().is_some_and(|kind| {
            kind.degree() != action.degree() || !kind.class_key().space().allows(*action)
        }) {
            return None;
        }
        self.apply(*action)
    }
}

impl Lattice for StereoConfigurationForm {
    fn is_undetermined(&self) -> bool {
        matches!(self, Self::Undetermined)
    }

    fn is_ground(&self) -> bool {
        matches!(self, Self::Kinded(_, StereoCoset::Lit(_)))
    }

    fn is_compatible(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Undetermined, Self::Undetermined) => true,
            (Self::Undetermined, Self::Kinded(kind, coset))
            | (Self::Kinded(kind, coset), Self::Undetermined) => {
                coset_is_compatible(coset, &StereoCoset::Undetermined, *kind)
            }
            (Self::Kinded(ka, a), Self::Kinded(kb, b)) => {
                ka == kb && coset_is_compatible(a, b, *ka)
            }
        }
    }

    fn meet(&self, other: &Self) -> Option<Self> {
        let a = self.clone().normalize().ok()?;
        let b = other.clone().normalize().ok()?;
        match (&a, &b) {
            (Self::Undetermined, x) | (x, Self::Undetermined) => Some(x.clone()),
            (Self::Kinded(k1, ca), Self::Kinded(k2, cb)) => {
                if k1 != k2 {
                    return None;
                }
                Some(Self::Kinded(*k1, coset_meet(ca, cb, *k1)?))
            }
        }
    }

    fn join(&self, other: &Self) -> Result<Self, NoJoinError> {
        let a = self.clone().normalize().unwrap_or(Self::Undetermined);
        let b = other.clone().normalize().unwrap_or(Self::Undetermined);
        Ok(match (&a, &b) {
            (Self::Undetermined, _) | (_, Self::Undetermined) => Self::Undetermined,
            (Self::Kinded(k1, ca), Self::Kinded(k2, cb)) => {
                if k1 != k2 {
                    Self::Undetermined
                } else {
                    Self::Kinded(*k1, coset_join(ca, cb, *k1))
                }
            }
        })
    }
}

/// Named tetrahedral configurations and their canonical coset indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum TetrahedralConfiguration {
    Ccw,
    Cw,
}

/// Named cis/trans configurations and their canonical coset indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CisTransConfiguration {
    Z,
    E,
}

macro_rules! stereo_site {
    ($name:ident) => {
        /// A frame-independent stereo constraint for a fixed kind.
        #[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum $name {
            #[default]
            Undetermined,
            NotStereo,
            Stereo,
        }

        impl $name {
            pub fn undetermined() -> Self {
                Self::Undetermined
            }

            pub fn not_stereo() -> Self {
                Self::NotStereo
            }

            pub fn stereo() -> Self {
                Self::Stereo
            }

            pub fn is_stereo(&self) -> bool {
                matches!(self, Self::Stereo)
            }
        }

        impl From<bool> for $name {
            fn from(stereo: bool) -> Self {
                if stereo {
                    Self::Stereo
                } else {
                    Self::NotStereo
                }
            }
        }

        impl Normalize for $name {
            fn normalize(self) -> Result<Self, Contradiction> {
                Ok(self)
            }

            fn normalized_eq(&self, other: &Self) -> bool {
                self == other
            }
        }

        impl AsLit for $name {
            type Lit = bool;

            fn as_lit(&self) -> Option<bool> {
                match self {
                    Self::Undetermined => None,
                    Self::NotStereo => Some(false),
                    Self::Stereo => Some(true),
                }
            }
        }

        impl Lattice for $name {
            fn is_undetermined(&self) -> bool {
                matches!(self, Self::Undetermined)
            }

            fn is_ground(&self) -> bool {
                !self.is_undetermined()
            }

            fn is_compatible(&self, other: &Self) -> bool {
                self.is_undetermined() || other.is_undetermined() || self == other
            }

            fn meet(&self, other: &Self) -> Option<Self> {
                match (self, other) {
                    (Self::Undetermined, value) | (value, Self::Undetermined) => {
                        Some(value.clone())
                    }
                    _ => (self == other).then(|| self.clone()),
                }
            }

            fn join(&self, other: &Self) -> Result<Self, NoJoinError> {
                Ok(if self == other {
                    self.clone()
                } else {
                    Self::Undetermined
                })
            }
        }
    };
}

stereo_site! { TetrahedralStereoForm }
stereo_site! { CisTransStereoForm }

/// Operator-expression term: a `Var` (with optional finite domain), a literal
/// `Lit`/`LitSet` base, or one of these under the permutation-action operators
/// `~` (swap), `'` (mirror), `^` (apply). Kind-relative — **no
/// `Lattice`/`Normalize`** (structural `Eq` only); the owning configuration
/// normalizes it under its concrete kind. For compatible actions, normalization composes the
/// operator word into one net permutation: over a literal base it folds to a concrete
/// coset; over a `Var` it leaves at most one operator layer.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoTerm {
    Var(Box<(String, Option<BTreeSet<u32>>)>),
    Lit(u32),
    LitSet(BTreeSet<u32>),
    Swap(Box<StereoTerm>),
    Mirror(Box<StereoTerm>),
    Apply(Box<StereoTerm>, Permutation),
}

impl StereoTerm {
    /// A free coset variable `?name`.
    pub fn var(name: impl Into<String>) -> Self {
        Self::Var(Box::new((name.into(), None)))
    }

    /// A variable restricted to a finite coset domain `?name :: {…}`.
    pub fn var_in(name: impl Into<String>, domain: impl IntoIterator<Item = u32>) -> Self {
        Self::Var(Box::new((name.into(), Some(domain.into_iter().collect()))))
    }

    /// A finite literal-set base `{…}` (folds under the owner's kind).
    pub fn lit_set(values: impl IntoIterator<Item = u32>) -> Self {
        Self::LitSet(values.into_iter().collect())
    }

    /// `~inner` — the kind involution applied to `inner`.
    pub fn swap(inner: Self) -> Self {
        Self::Swap(Box::new(inner))
    }

    /// `'inner` — the enantiomer (mirror) of `inner`.
    pub fn mirror(inner: Self) -> Self {
        Self::Mirror(Box::new(inner))
    }

    /// `inner ^ permutation` — the group action of `permutation` on `inner`.
    pub fn apply(inner: Self, permutation: Permutation) -> Self {
        Self::Apply(Box::new(inner), permutation)
    }
}

/// Dense coset-index expression (0-indexed per stereo kind): undetermined, a
/// single index, a finite set, or an operator `Term` over a variable.
/// Kind-relative — no `Lattice` or `Normalize`; the owning configuration
/// normalizes it under its kind.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoCoset {
    #[default]
    Undetermined,
    Lit(u32),
    LitSet(BTreeSet<u32>),
    Term(Box<StereoTerm>),
}

impl StereoCoset {
    pub fn lit_set(values: impl IntoIterator<Item = u32>) -> Self {
        Self::LitSet(values.into_iter().collect())
    }

    pub fn term(term: StereoTerm) -> Self {
        Self::Term(Box::new(term))
    }

    /// Relabel the ligand positions (the `^` op): move each literal coset index through the kind's
    /// coset algebra, eager on `Lit`/`LitSet`; an open `Term` keeps the operator layer.
    fn apply(&self, kind: StereoKind, permutation: Permutation) -> Option<Self> {
        if !kind.class_key().space().allows(permutation) {
            return None;
        }
        self.map_index(
            |c| kind.act(c, permutation),
            |t| StereoTerm::apply(t, permutation),
        )
    }

    /// The kind involution (the `~` op).
    fn swap(&self, kind: StereoKind) -> Option<Self> {
        self.map_index(|c| kind.act(c, kind.involution()), StereoTerm::swap)
    }

    /// The enantiomer / mirror (the `'` op).
    fn mirror(&self, kind: StereoKind) -> Option<Self> {
        self.map_index(
            |c| kind.act(c, kind.mirror_permutation()),
            StereoTerm::mirror,
        )
    }

    /// Map each literal index by `lit`; an open `Term` is wrapped by `term` (the only case that keeps
    /// an operator layer — a bare variable cannot be evaluated). `Undetermined` is fixed.
    fn map_index(
        &self,
        lit: impl Fn(u32) -> Option<u32>,
        term: impl FnOnce(StereoTerm) -> StereoTerm,
    ) -> Option<Self> {
        Some(match self {
            Self::Undetermined => Self::Undetermined,
            Self::Lit(c) => Self::Lit(lit(*c)?),
            Self::LitSet(s) => Self::LitSet(s.iter().map(|&c| lit(c)).collect::<Option<_>>()?),
            Self::Term(t) => Self::term(term((**t).clone())),
        })
    }
}

impl From<u32> for StereoCoset {
    fn from(index: u32) -> Self {
        Self::Lit(index)
    }
}

impl AsLit for StereoCoset {
    type Lit = u32;

    /// The single coset index, only when literal. Kind-independent — so it lives on
    /// the bare coset, unlike the kind-aware folding ops.
    #[inline]
    fn as_lit(&self) -> Option<u32> {
        match self {
            Self::Lit(i) => Some(*i),
            _ => None,
        }
    }
}

/// A ground stereo configuration: a concrete geometry plus its coset index. The
/// `AsLit` target of `StereoConfigurationForm` and the per-kind site types.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct StereoConfiguration {
    pub kind: StereoKind,
    pub coset: u32,
}

/// The literal coset-index set a positive coset denotes; `None` for the wildcard
/// `Undetermined` and the symbolic `Term`. Used by `coset_meet`/`coset_join`
/// after those two cases are handled.
fn coset_to_set(coset: &StereoCoset) -> Option<BTreeSet<u32>> {
    match coset {
        StereoCoset::Lit(i) => Some(BTreeSet::from([*i])),
        StereoCoset::LitSet(s) => Some(s.clone()),
        StereoCoset::Undetermined | StereoCoset::Term(_) => None,
    }
}

/// Walk a term's operator word into one net coset permutation (composed inner →
/// outer), returning the base leaf (`Var`/`Lit`/`LitSet`) and that permutation.
/// Returns `None` when an explicit action is incompatible with the kind.
fn compose_term(term: &StereoTerm, kind: StereoKind) -> Option<(&StereoTerm, Permutation)> {
    let output = match term {
        StereoTerm::Swap(inner) => {
            let (base, g) = compose_term(inner, kind)?;
            (base, g.compose(kind.involution()))
        }
        StereoTerm::Mirror(inner) => {
            let (base, g) = compose_term(inner, kind)?;
            (base, g.compose(kind.mirror_permutation()))
        }
        StereoTerm::Apply(inner, p) => {
            if !kind.class_key().space().allows(*p) {
                return None;
            }
            let (base, g) = compose_term(inner, kind)?;
            (base, g.compose(*p))
        }
        base => (base, Permutation::identity(kind.degree())),
    };
    Some(output)
}

/// Normalize a coset under `kind`. A `Term` over a `Var` renders by priority
/// Mirror > Swap > Apply (canonicalizing the domain); every other form reduces to
/// a literal index set that folds: ∅ → `Err` (the bottom `meet` uses to signal
/// incompatible cosets), singleton → `Lit`, else `LitSet`. No universe folding
/// (`full → Undetermined`). Plain literal indices are not range-checked.
/// An incompatible action leaves the original term unchanged.
pub(crate) fn canon_coset(
    coset: StereoCoset,
    kind: StereoKind,
) -> Result<StereoCoset, Contradiction> {
    let s = kind.class_key().space();
    let set: BTreeSet<u32> = match &coset {
        StereoCoset::Undetermined | StereoCoset::Lit(_) => return Ok(coset),
        StereoCoset::LitSet(values) => values.clone(),
        StereoCoset::Term(t) => {
            let Some((base, g)) = compose_term(t, kind) else {
                return Ok(coset);
            };
            match base {
                StereoTerm::Var(v) => {
                    let n = kind.count() as u32;
                    let domain = match &v.1 {
                        Some(set) if set.is_empty() => return Err(Contradiction),
                        Some(set)
                            if set.len() == n as usize
                                && set.last().is_some_and(|&index| index < n) =>
                        {
                            None
                        }
                        Some(set) => Some(set.clone()),
                        None => None,
                    };
                    let var = StereoTerm::Var(Box::new((v.0.clone(), domain)));
                    let term = match kind.canonicalize_permutation(g) {
                        None => var,
                        Some(CosetOp::Mirror) => StereoTerm::Mirror(Box::new(var)),
                        Some(CosetOp::Swap) => StereoTerm::Swap(Box::new(var)),
                        Some(CosetOp::Apply(g)) => StereoTerm::Apply(Box::new(var), g),
                    };
                    return Ok(StereoCoset::term(term));
                }
                StereoTerm::Lit(i) => BTreeSet::from([s.reindex(*i, g).ok_or(Contradiction)?]),
                StereoTerm::LitSet(values) => values
                    .iter()
                    .map(|i| s.reindex(*i, g).ok_or(Contradiction))
                    .collect::<Result<_, _>>()?,
                StereoTerm::Swap(_) | StereoTerm::Mirror(_) | StereoTerm::Apply(..) => {
                    unreachable!("compose_term returns a base leaf")
                }
            }
        }
    };
    if set.is_empty() {
        Err(Contradiction)
    } else if set.len() == 1 {
        Ok(StereoCoset::Lit(set.into_iter().next().unwrap()))
    } else {
        Ok(StereoCoset::LitSet(set))
    }
}

/// Equal normal forms under `kind`, or both unsatisfiable. `Undetermined` and `Lit` are normal
/// under every kind and compare structurally.
pub(crate) fn coset_normalized_eq(a: &StereoCoset, b: &StereoCoset, kind: StereoKind) -> bool {
    match (a, b) {
        (
            StereoCoset::Undetermined | StereoCoset::Lit(_),
            StereoCoset::Undetermined | StereoCoset::Lit(_),
        ) => a == b,
        _ => a == b || canon_coset(a.clone(), kind) == canon_coset(b.clone(), kind),
    }
}

/// Greatest lower bound of two cosets under `kind` (canonicalizing operands);
/// `Term` meets only an equal normalized `Term`.
pub(crate) fn coset_meet(
    a: &StereoCoset,
    b: &StereoCoset,
    kind: StereoKind,
) -> Option<StereoCoset> {
    let ca = canon_coset(a.clone(), kind).ok()?;
    let cb = canon_coset(b.clone(), kind).ok()?;
    use StereoCoset::{Lit, Term, Undetermined};
    match (&ca, &cb) {
        (Undetermined, _) => Some(cb),
        (_, Undetermined) => Some(ca),
        (Lit(a), Lit(b)) => (a == b).then_some(ca),
        (Term(_), Term(_)) => (ca == cb).then_some(ca),
        (Term(_), _) | (_, Term(_)) => None,
        _ => {
            let sa = coset_to_set(&ca).unwrap();
            let sb = coset_to_set(&cb).unwrap();
            canon_coset(
                StereoCoset::LitSet(sa.intersection(&sb).copied().collect()),
                kind,
            )
            .ok()
        }
    }
}

fn coset_is_compatible(a: &StereoCoset, b: &StereoCoset, kind: StereoKind) -> bool {
    match (a, b) {
        (StereoCoset::Undetermined, StereoCoset::Undetermined | StereoCoset::Lit(_))
        | (StereoCoset::Lit(_), StereoCoset::Undetermined) => true,
        (StereoCoset::Undetermined, StereoCoset::LitSet(s))
        | (StereoCoset::LitSet(s), StereoCoset::Undetermined) => !s.is_empty(),
        (StereoCoset::Lit(a), StereoCoset::Lit(b)) => a == b,
        (StereoCoset::Lit(value), StereoCoset::LitSet(s))
        | (StereoCoset::LitSet(s), StereoCoset::Lit(value)) => s.contains(value),
        (StereoCoset::LitSet(a), StereoCoset::LitSet(b)) => !a.is_disjoint(b),
        _ => coset_meet(a, b, kind).is_some(),
    }
}

/// Least upper bound of two cosets under `kind`.
pub(crate) fn coset_join(a: &StereoCoset, b: &StereoCoset, kind: StereoKind) -> StereoCoset {
    let ca = canon_coset(a.clone(), kind).unwrap_or(StereoCoset::Undetermined);
    let cb = canon_coset(b.clone(), kind).unwrap_or(StereoCoset::Undetermined);
    use StereoCoset::{Term, Undetermined};
    match (&ca, &cb) {
        (Undetermined, _) | (_, Undetermined) => StereoCoset::Undetermined,
        (Term(_), Term(_)) if ca == cb => ca,
        (Term(_), _) | (_, Term(_)) => StereoCoset::Undetermined,
        _ => {
            let sa = coset_to_set(&ca).unwrap();
            let sb = coset_to_set(&cb).unwrap();
            canon_coset(StereoCoset::LitSet(sa.union(&sb).copied().collect()), kind)
                .unwrap_or(StereoCoset::Undetermined)
        }
    }
}

/// Apply a ligand-order permutation to the outer coset form under `kind`.
///
/// Literals and set members are carried directly, preserving the set variant. A term is kept
/// unchanged when the action fixes every coset; otherwise `Apply` wraps the whole supplied term.
/// No existing operator or variable domain is normalized. Returns `None` for an incompatible
/// action or an out-of-range literal or set member.
pub(crate) fn coset_apply_permutation(
    coset: &StereoCoset,
    permutation: Permutation,
    kind: StereoKind,
) -> Option<StereoCoset> {
    let s = kind.class_key().space();
    if !s.allows(permutation) {
        return None;
    }
    match coset {
        StereoCoset::Undetermined => Some(StereoCoset::Undetermined),
        StereoCoset::Lit(i) if permutation == Permutation::identity(kind.degree()) => {
            s.unindex(*i)?;
            Some(StereoCoset::Lit(*i))
        }
        StereoCoset::Lit(i) => Some(StereoCoset::Lit(s.reindex(*i, permutation)?)),
        StereoCoset::LitSet(set) => Some(StereoCoset::LitSet(
            set.iter()
                .map(|i| s.reindex(*i, permutation))
                .collect::<Option<_>>()?,
        )),
        StereoCoset::Term(t) => {
            let identity = Permutation::identity(kind.degree());
            Some(
                if permutation == identity || kind.coset_action_eq(permutation, identity) {
                    coset.clone()
                } else {
                    StereoCoset::term(StereoTerm::apply((**t).clone(), permutation))
                },
            )
        }
    }
}

// TODO: replace with StereoInvariantsValidator once tier-2 invariants move to umol-graph-ir.
#[allow(dead_code)]
pub(crate) fn check_stereo_virtual_ligands(
    ligands: &[StereoLigand],
    atom: AtomId,
    implicit_hydrogens: &NumForm,
    lone_pairs: &NumForm,
) -> bool {
    let mut implicit_h_count = 0usize;
    let mut lone_pair_count = 0usize;
    let mut virtual_count = 0usize;
    for ligand in ligands {
        if ligand.atom_id != atom {
            continue;
        }
        match ligand.kind {
            StereoLigandKind::Atom => {}
            StereoLigandKind::ImplicitHydrogen => implicit_h_count += 1,
            StereoLigandKind::LonePair => lone_pair_count += 1,
            StereoLigandKind::Virtual => virtual_count += 1,
        }
    }
    if implicit_h_count > 1
        || lone_pair_count > 1
        || virtual_count > 1
        || implicit_h_count + lone_pair_count + virtual_count > 2
    {
        return false;
    }
    let one = NumForm::Lit(1);
    match (
        implicit_h_count == 1,
        lone_pair_count == 1,
        virtual_count == 1,
    ) {
        (false, false, false) => true,
        (true, false, false) => implicit_hydrogens.is_compatible(&one),
        (false, true, false) => lone_pairs.is_compatible(&one),
        (true, true, false) | (true, false, true) | (false, true, true) => {
            implicit_hydrogens.is_compatible(&one) && lone_pairs.is_compatible(&one)
        }
        (false, false, true) => {
            implicit_hydrogens.is_compatible(&one) || lone_pairs.is_compatible(&one)
        }
        (true, true, true) => unreachable!("checked virtual ligand count bound above"),
    }
}

#[cfg(test)]
mod tests {
    mod stereo_atom;
    mod stereo_bond;

    use std::collections::BTreeSet;
    use std::ptr;

    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_graph_core::Correspondence;
    use umol_perm::{Orientation, PermutationGroup};

    use super::super::boolean::BooleanForm;
    use super::super::constraint::{StereogenicityForm, TopicityRelationForm};
    use super::super::id::{AtomId, StereoLigandPosition};
    use super::super::ligand::StereoLigandKind;
    use super::super::num::{ArithExpr, PredExpr};
    use super::super::operators::RelOp;
    use super::*;

    #[rstest]
    #[case::singleton(StereoCoset::lit_set([1]), Ok(StereoCoset::Lit(1)))]
    #[case::contradiction(StereoCoset::lit_set([]), Err(Contradiction))]
    fn test_stereo_atom_entry_normalize(
        #[case] coset: StereoCoset,
        #[case] expected: Result<StereoCoset, Contradiction>,
        #[values(false, true)] owned: bool,
    ) {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, coset);
        let entry = StereoAtomEntry {
            site: AtomId(0),
            ligands: if owned {
                Cow::Owned(ligands.to_vec())
            } else {
                Cow::Borrowed(&ligands)
            },
            attributes: if owned {
                Cow::Owned(attributes.clone())
            } else {
                Cow::Borrowed(&attributes)
            },
        };
        assert_eq!(
            entry,
            StereoAtomEntry {
                site: AtomId(0),
                ligands: Cow::Borrowed(&ligands),
                attributes: Cow::Borrowed(&attributes)
            }
        );
        let expected = expected.map(|coset| StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, coset)),
        });
        let normalized = entry.normalize();
        assert_eq!(normalized, expected);
        if let Ok(normalized) = normalized {
            assert_eq!(normalized.clone().normalize(), Ok(normalized));
        }
    }

    #[rstest]
    #[case::literal(StereoCoset::Lit(0))]
    #[case::uninterpreted_index(StereoCoset::Lit(2))]
    fn test_stereo_atom_entry_normalize_identity(#[case] coset: StereoCoset) {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let entry = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, coset)),
        };
        assert_eq!(entry.clone().normalize(), Ok(entry));
    }

    #[rstest]
    #[case::swap([1, 0, 2, 3], 1, [1, 2])]
    #[case::cycle([1, 2, 0, 3], 0, [1, 2])]
    fn test_stereo_atom_entry_reframe_by(
        #[case] image: [usize; 4],
        #[case] coset: u32,
        #[case] pair: [u32; 2],
    ) {
        let ligands = [
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        ];
        let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32).with_constraint(
            StereoAtomConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
            }),
        );
        let entry = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Borrowed(&attributes),
        };
        let action = Permutation::from_image(&image);
        let expected = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Owned(image.map(|i| ligands[i]).to_vec()),
            attributes: Cow::Owned(
                StereoAtomForm::new(StereoKind::Tetrahedral, coset).with_constraint(
                    StereoAtomConstraintForm::Topicity(TopicityForm {
                        pair: StereoLigandPair::new(
                            StereoLigandPosition(pair[0]),
                            StereoLigandPosition(pair[1]),
                        ),
                        relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                    }),
                ),
            ),
        };
        assert_eq!(
            entry.clone().reframe_by(&Permutation::identity(4)),
            Some(entry.clone())
        );
        let transformed = entry.clone().reframe_by(&action).unwrap();
        assert_eq!(transformed, expected);
        assert!(entry.framed_eq(&transformed));
        assert_eq!(
            transformed.reframe_by(&action.inverse()),
            Some(entry.clone())
        );
        let second = Permutation::from_image(&[1, 0, 2, 3]);
        assert_eq!(
            entry
                .clone()
                .reframe_by(&action)
                .unwrap()
                .reframe_by(&second),
            entry.reframe_by(&action.compose(second))
        );
    }

    #[rstest]
    #[case::short(3)]
    #[case::long(5)]
    fn test_stereo_atom_entry_reframe_by_error(#[case] degree: usize) {
        let ligands = [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let entry = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoAtomForm::default()),
        };
        assert_eq!(entry.reframe_by(&Permutation::identity(degree)), None);
    }

    #[rstest]
    fn test_stereo_atom_entry_reframe() {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::lit_set([0]));
        let entry = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Borrowed(&attributes),
        };
        let expected = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Owned(
                [1, 2, 3, 4]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32)),
        };
        let action = Permutation::from_image(&[1, 0, 2, 3]);
        assert_eq!(entry.representative_action(), action);
        assert_eq!(entry.clone().reframe(), Ok(expected.clone()));
        assert_eq!(entry.tracked_reframe(), Ok((expected.clone(), action)));
        assert_eq!(expected.clone().reframe(), Ok(expected));
    }

    #[rstest]
    #[case::kind_degree(3, StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32))]
    #[case::oversized_frame(7, StereoAtomForm::default())]
    fn test_stereo_atom_entry_reframe_error(
        #[case] length: u32,
        #[case] attributes: StereoAtomForm,
    ) {
        let malformed = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Owned(
                (1..=length)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(attributes),
        };
        let valid = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Owned(
                [1, 2, 3, 4]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoAtomForm::default()),
        };
        assert!(!valid.framed_eq(&malformed));
        assert_eq!(malformed.reframe(), Err(Contradiction));
    }

    #[rstest]
    #[case::stored(AtomId(0), [1, 2, 3, 4], 0, true, true)]
    #[case::other_coset(AtomId(0), [1, 2, 3, 4], 1, false, false)]
    #[case::transposed_same_coset(AtomId(0), [2, 1, 3, 4], 0, false, false)]
    #[case::transposed_other_coset(AtomId(0), [2, 1, 3, 4], 1, false, true)]
    #[case::membership(AtomId(0), [1, 2, 3, 5], 0, false, false)]
    #[case::site(AtomId(5), [1, 2, 3, 4], 0, false, false)]
    fn test_stereo_atom_entry_framed_eq(
        #[case] site: AtomId,
        #[case] ids: [u32; 4],
        #[case] coset: u32,
        #[case] normalized: bool,
        #[case] framed: bool,
    ) {
        let ligands = [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let left = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32)),
        };
        let right = StereoAtomEntry {
            site,
            ligands: Cow::Owned(
                ids.map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, coset)),
        };
        assert_eq!(left.normalized_eq(&right), normalized);
        assert_eq!(left.framed_eq(&right), framed);
        assert_eq!(right.framed_eq(&left), framed);
        assert_eq!(
            left.framed_eq(&right),
            left == right || left.reframe() == right.reframe()
        );
    }

    #[rstest]
    #[case::stored(vec![1, 2, 3, 4], vec![1, 2, 3, 4])]
    #[case::transposed(vec![1, 2, 3, 4], vec![2, 1, 3, 4])]
    #[case::middle_transposed(vec![1, 2, 3, 4], vec![1, 3, 2, 4])]
    #[case::membership(vec![1, 2, 3, 4], vec![1, 2, 3, 5])]
    #[case::kind_degree(vec![1, 2, 3], vec![2, 1, 3])]
    #[case::oversized_frame(vec![1, 2, 3, 4, 5, 6, 7], vec![2, 1, 3, 4, 5, 6, 7])]
    #[case::duplicate_ligands(vec![1, 1, 3, 4], vec![1, 3, 1, 4])]
    fn test_stereo_atom_entry_framed_eq_definition(
        #[case] left_ids: Vec<u32>,
        #[case] right_ids: Vec<u32>,
        #[values(AtomId(0), AtomId(5))] site: AtomId,
        #[values(
            StereoCoset::Undetermined,
            StereoCoset::Lit(0),
            StereoCoset::Lit(1),
            StereoCoset::Lit(2),
            StereoCoset::LitSet(BTreeSet::new())
        )]
        left_coset: StereoCoset,
        #[values(
            StereoCoset::Undetermined,
            StereoCoset::Lit(0),
            StereoCoset::Lit(1),
            StereoCoset::Lit(2),
            StereoCoset::LitSet(BTreeSet::new())
        )]
        right_coset: StereoCoset,
    ) {
        let left = StereoAtomEntry {
            site: AtomId(0),
            ligands: Cow::Owned(
                left_ids
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, left_coset)),
        };
        let right = StereoAtomEntry {
            site,
            ligands: Cow::Owned(
                right_ids
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(StereoAtomForm::new(StereoKind::Tetrahedral, right_coset)),
        };
        let expected = left == right || left.clone().reframe() == right.clone().reframe();
        assert_eq!(left.framed_eq(&right), expected);
        assert_eq!(right.framed_eq(&left), expected);
    }

    #[rstest]
    fn test_stereo_atoms_entry(stereo_atoms: StereoAtoms) {
        let before = stereo_atoms.clone();
        let entry = stereo_atoms.entry(StereoAtomId(0));
        assert_eq!(entry.site, AtomId(2));
        assert_eq!(
            entry.ligands.as_ref(),
            &[
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ]
        );
        assert_eq!(
            entry.attributes.as_ref(),
            &StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32).with_constraint(
                StereoAtomConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                    relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                }),
            )
        );
        assert!(
            matches!(entry.ligands, Cow::Borrowed(ligands) if ptr::eq(ligands, stereo_atoms.ligands(StereoAtomId(0))))
        );
        assert!(
            matches!(entry.attributes, Cow::Borrowed(attributes) if ptr::eq(attributes, stereo_atoms.attributes(StereoAtomId(0))))
        );
        let reframed = entry.reframe().unwrap();
        assert_eq!(
            reframed.ligands.as_ref(),
            &[
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ]
        );
        assert_eq!(stereo_atoms, before);
    }

    #[rstest]
    #[should_panic]
    fn test_stereo_atoms_entry_error() {
        StereoAtoms::default().entry(StereoAtomId(0));
    }

    #[fixture]
    fn stereo_atoms() -> StereoAtoms {
        StereoAtoms::new(vec![(
            AtomId(2),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ],
            StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32).with_constraint(
                StereoAtomConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                    relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                }),
            ),
        )])
    }

    #[rstest]
    #[case::atom(StereoLigandKind::Atom)]
    #[case::hydrogen(StereoLigandKind::ImplicitHydrogen)]
    #[case::lone_pair(StereoLigandKind::LonePair)]
    fn test_stereo_atoms_add(mut stereo_atoms: StereoAtoms, #[case] kind: StereoLigandKind) {
        let original = stereo_atoms.clone();
        let ligand = StereoLigand::new(AtomId(6), kind);
        let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32);
        let id = stereo_atoms.add(AtomId(5), &[ligand, ligand], attributes.clone());

        assert_eq!(id, StereoAtomId(1));
        assert_eq!(
            stereo_atoms,
            StereoAtoms::new(vec![
                (
                    AtomId(2),
                    original.ligands(StereoAtomId(0)).to_vec(),
                    original.attributes(StereoAtomId(0)).clone()
                ),
                (AtomId(5), vec![ligand, ligand], attributes),
            ])
        );
        assert_eq!(
            stereo_atoms.incident_ids(AtomId(6)).collect::<Vec<_>>(),
            vec![id]
        );
        assert_eq!(original.count(), 1);
    }

    #[rstest]
    #[case::empty(vec![], vec![StereoAtomId(0), StereoAtomId(1), StereoAtomId(2)])]
    #[case::populated(vec![(AtomId(0), vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)], StereoAtomForm::default())], vec![StereoAtomId(1), StereoAtomId(2), StereoAtomId(3)])]
    fn test_stereo_atoms_extend(
        #[case] initial: Vec<(AtomId, Vec<StereoLigand>, StereoAtomForm)>,
        #[case] expected_ids: Vec<StereoAtomId>,
        #[values(false, true)] shared: bool,
    ) {
        let mut stereo_atoms = StereoAtoms::new(initial.clone());
        let original = shared.then(|| stereo_atoms.clone());
        let mut expected = initial.clone();
        expected.extend([
            (
                AtomId(4),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
            ),
            (AtomId(5), vec![], StereoAtomForm::default()),
            (
                AtomId(6),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            ),
        ]);
        let mut ids = {
            let first = [
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ];
            let last = [StereoLigand::new(AtomId(1), StereoLigandKind::Atom)];
            stereo_atoms.extend(vec![
                (
                    AtomId(4),
                    &first,
                    StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
                ),
                (AtomId(5), &[], StereoAtomForm::default()),
                (
                    AtomId(6),
                    &last,
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                ),
            ])
        };

        assert_eq!(stereo_atoms, StereoAtoms::new(expected.clone()));
        for atom in (0..8).map(AtomId) {
            let expected_ids: Vec<_> = expected
                .iter()
                .enumerate()
                .filter(|(_, (site, ligands, _))| {
                    *site == atom || ligands.iter().any(|ligand| ligand.atom_id == atom)
                })
                .map(|(index, _)| StereoAtomId::from(index))
                .collect();
            assert_eq!(
                stereo_atoms.incident_ids(atom).collect::<Vec<_>>(),
                expected_ids
            );
            assert_eq!(stereo_atoms.has_incident(atom), !expected_ids.is_empty());
        }

        if let Some(original) = original {
            assert_eq!(original, StereoAtoms::new(initial));
        }
        drop(stereo_atoms);
        assert_eq!(ids.len(), 3);
        assert_eq!(ids.next(), Some(expected_ids[0]));
        assert_eq!(ids.len(), 2);
        assert_eq!(ids.collect::<Vec<_>>(), expected_ids[1..]);
    }

    #[rstest]
    #[case::empty(StereoAtoms::default())]
    #[case::populated(StereoAtoms::new(vec![(AtomId(0), vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)], StereoAtomForm::default())]))]
    fn test_stereo_atoms_extend_identity(#[case] original: StereoAtoms) {
        let mut stereo_atoms = original.clone();
        let mut ids = stereo_atoms.extend(vec![]);

        assert_eq!(stereo_atoms, original);
        assert!(Arc::ptr_eq(&stereo_atoms.0, &original.0));
        assert_eq!(ids.len(), 0);
        assert_eq!(ids.next(), None);
    }

    #[rstest]
    fn test_stereo_atoms_tracked_remove(stereo_atoms: StereoAtoms) {
        let original = StereoAtoms::new(vec![
            (AtomId(1), vec![], StereoAtomForm::default()),
            (
                AtomId(2),
                stereo_atoms.ligands(StereoAtomId(0)).to_vec(),
                stereo_atoms.attributes(StereoAtomId(0)).clone(),
            ),
            (AtomId(4), vec![], StereoAtomForm::default()),
        ]);
        let mut elements = original.clone();
        let rows = elements.tracked_remove(&[StereoAtomId(2), StereoAtomId(0)]);
        let mut plain = original.clone();
        plain.remove(&[StereoAtomId(0), StereoAtomId(2)]);

        assert_eq!(
            rows,
            Compaction::new(3, vec![StereoAtomId(0), StereoAtomId(2)]).unwrap()
        );
        assert_eq!(elements, stereo_atoms);
        assert_eq!(elements, plain);
        assert_eq!(
            elements.incident_ids(AtomId(2)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
        elements.restore(
            &rows,
            vec![
                (
                    StereoAtomId(2),
                    AtomId(4),
                    vec![],
                    StereoAtomForm::default(),
                ),
                (
                    StereoAtomId(0),
                    AtomId(1),
                    vec![],
                    StereoAtomForm::default(),
                ),
            ],
        );
        assert_eq!(elements, original);
    }

    #[rstest]
    #[case::shared_index(AtomId(4))]
    #[case::other(AtomId(5))]
    fn test_stereo_atoms_replace_site(mut stereo_atoms: StereoAtoms, #[case] site: AtomId) {
        let original = stereo_atoms.clone();
        stereo_atoms.replace_site(StereoAtomId(0), site);

        assert_eq!(
            stereo_atoms,
            StereoAtoms::new(vec![(
                site,
                original.ligands(StereoAtomId(0)).to_vec(),
                original.attributes(StereoAtomId(0)).clone()
            ),])
        );
        assert_eq!(original.site(StereoAtomId(0)), AtomId(2));
        assert_eq!(
            stereo_atoms.incident_ids(AtomId(2)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
        assert_eq!(
            stereo_atoms.incident_ids(site).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
    }

    #[rstest]
    #[case::permuted(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
    ])]
    #[case::repeated(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
    ])]
    #[case::empty(vec![])]
    fn test_stereo_atoms_replace_ligands(
        mut stereo_atoms: StereoAtoms,
        #[case] ligands: Vec<StereoLigand>,
    ) {
        let original = stereo_atoms.clone();
        stereo_atoms.replace_ligands(StereoAtomId(0), &ligands);

        assert_eq!(
            stereo_atoms,
            StereoAtoms::new(vec![(
                AtomId(2),
                ligands,
                original.attributes(StereoAtomId(0)).clone()
            ),])
        );
        assert_eq!(original.ligands(StereoAtomId(0)).len(), 4);
        assert_eq!(
            stereo_atoms.incident_ids(AtomId(2)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
    }

    #[rstest]
    #[case::atom(StereoLigandKind::Atom)]
    #[case::hydrogen(StereoLigandKind::ImplicitHydrogen)]
    #[case::lone_pair(StereoLigandKind::LonePair)]
    fn test_stereo_atoms_replace_ligand(
        mut stereo_atoms: StereoAtoms,
        #[case] kind: StereoLigandKind,
    ) {
        let original = stereo_atoms.clone();
        let replacement = StereoLigand::new(AtomId(3), kind);
        stereo_atoms.replace_ligand(StereoAtomId(0), 1, replacement);

        assert_eq!(
            stereo_atoms,
            StereoAtoms::new(vec![(
                AtomId(2),
                vec![
                    original.ligands(StereoAtomId(0))[0],
                    replacement,
                    original.ligands(StereoAtomId(0))[2],
                    original.ligands(StereoAtomId(0))[3]
                ],
                original.attributes(StereoAtomId(0)).clone(),
            )])
        );
        assert!(!stereo_atoms.has_incident(AtomId(1)));
        assert_eq!(
            stereo_atoms.incident_ids(AtomId(3)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
    }

    #[rstest]
    fn test_stereo_atoms_insert_ligand(mut stereo_atoms: StereoAtoms) {
        let original = stereo_atoms.clone();
        let inserted = StereoLigand::new(AtomId(3), StereoLigandKind::LonePair);
        stereo_atoms.insert_ligand(StereoAtomId(0), 1, inserted);
        let before = original.ligands(StereoAtomId(0));

        assert_eq!(
            stereo_atoms,
            StereoAtoms::new(vec![(
                AtomId(2),
                vec![before[0], inserted, before[1], before[2], before[3]],
                original.attributes(StereoAtomId(0)).clone(),
            )])
        );
        assert_eq!(
            stereo_atoms.incident_ids(AtomId(3)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
    }

    #[rstest]
    #[case::shared_anchor(vec![StereoLigand::new(AtomId(2), StereoLigandKind::LonePair)])]
    #[case::last(vec![])]
    fn test_stereo_atoms_remove_ligand(
        stereo_atoms: StereoAtoms,
        #[case] remaining: Vec<StereoLigand>,
    ) {
        let mut ligands = vec![StereoLigand::new(
            AtomId(2),
            StereoLigandKind::ImplicitHydrogen,
        )];
        ligands.extend_from_slice(&remaining);
        let attributes = stereo_atoms.attributes(StereoAtomId(0)).clone();
        let mut elements = StereoAtoms::new(vec![(AtomId(2), ligands, attributes.clone())]);
        elements.remove_ligand(StereoAtomId(0), 0);
        assert_eq!(
            elements.incident_ids(AtomId(2)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
        assert_eq!(
            elements,
            StereoAtoms::new(vec![(AtomId(2), remaining, attributes)])
        );
    }

    #[rstest]
    #[case::empty(StereoAtoms::default(), vec![NodeId(0)], vec![EdgeId(0)])]
    #[case::identity(StereoAtoms::new(vec![(AtomId(2), vec![StereoLigand::new(AtomId(4), StereoLigandKind::Atom), StereoLigand::new(AtomId(1), StereoLigandKind::Atom), StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen), StereoLigand::new(AtomId(2), StereoLigandKind::LonePair)], StereoAtomForm::new(StereoKind::Tetrahedral, 1u32))]), vec![], vec![])]
    #[case::bond_only(StereoAtoms::new(vec![(AtomId(2), vec![StereoLigand::new(AtomId(4), StereoLigandKind::Atom), StereoLigand::new(AtomId(1), StereoLigandKind::Atom), StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen), StereoLigand::new(AtomId(2), StereoLigandKind::LonePair)], StereoAtomForm::new(StereoKind::Tetrahedral, 1u32))]), vec![], vec![EdgeId(0)])]
    fn test_stereo_atoms_compact_topology_ids_identity(
        #[case] original: StereoAtoms,
        #[case] nodes: Vec<NodeId>,
        #[case] edges: Vec<EdgeId>,
    ) {
        let mut elements = original.clone();
        elements.compact_topology_ids(&GraphCompaction::new(
            Compaction::new(6, nodes).unwrap(),
            Compaction::new(4, edges).unwrap(),
        ));
        assert_eq!(elements, original);
        assert!(Arc::ptr_eq(&elements.0, &original.0));
    }

    #[rstest]
    fn test_stereo_atoms_compact_topology_ids_roundtrip(stereo_atoms: StereoAtoms) {
        let attributes = stereo_atoms.attributes(StereoAtomId(0)).clone();
        let ligands = vec![
            StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
        ];
        let removed_ligand = StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen);
        let last_ligand = StereoLigand::new(AtomId(3), StereoLigandKind::Atom);
        let original = StereoAtoms::new(vec![
            (AtomId(4), ligands.clone(), attributes.clone()),
            (AtomId(1), vec![], StereoAtomForm::default()),
            (AtomId(3), vec![removed_ligand], StereoAtomForm::default()),
            (AtomId(5), vec![last_ligand], StereoAtomForm::default()),
        ]);
        let graph = GraphCompaction::new(
            Compaction::new(6, vec![NodeId(1)]).unwrap(),
            Compaction::identity(0),
        );
        let removed = original.incident_ids(AtomId(1)).collect::<Vec<_>>();
        let mut compacted = original.clone();
        let rows = compacted.tracked_remove(&removed);
        compacted.compact_topology_ids(&graph);

        assert_eq!(
            rows,
            Compaction::new(4, vec![StereoAtomId(1), StereoAtomId(2)]).unwrap()
        );
        assert_eq!(
            compacted,
            StereoAtoms::new(vec![
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    attributes.clone()
                ),
                (
                    AtomId(4),
                    vec![StereoLigand::new(AtomId(2), StereoLigandKind::Atom)],
                    StereoAtomForm::default()
                ),
            ])
        );
        assert_eq!(
            compacted.incident_ids(AtomId(3)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
        assert_eq!(
            compacted.incident_ids(AtomId(4)).collect::<Vec<_>>(),
            vec![StereoAtomId(0), StereoAtomId(1)]
        );

        compacted.restore_topology_ids(&graph);
        assert_eq!(
            compacted,
            StereoAtoms::new(vec![
                (AtomId(4), ligands, attributes),
                (AtomId(5), vec![last_ligand], StereoAtomForm::default()),
            ])
        );
        assert_eq!(
            compacted.incident_ids(AtomId(4)).collect::<Vec<_>>(),
            vec![StereoAtomId(0)]
        );
        assert_eq!(
            compacted.incident_ids(AtomId(5)).collect::<Vec<_>>(),
            vec![StereoAtomId(0), StereoAtomId(1)]
        );
        compacted.restore(
            &rows,
            vec![
                (
                    StereoAtomId(2),
                    AtomId(3),
                    vec![removed_ligand],
                    StereoAtomForm::default(),
                ),
                (
                    StereoAtomId(1),
                    AtomId(1),
                    vec![],
                    StereoAtomForm::default(),
                ),
            ],
        );
        assert_eq!(compacted, original);
    }

    #[rstest]
    #[case::covered(None, None)]
    #[case::missing_atom_0(Some(NodeId(0)), None)]
    #[case::missing_atom_2(Some(NodeId(2)), None)]
    #[case::missing_atom_4(Some(NodeId(4)), None)]
    #[case::missing_atom_6(Some(NodeId(6)), None)]

    fn test_stereo_atoms_try_map(
        #[case] missing_node: Option<NodeId>,
        #[case] missing_edge: Option<EdgeId>,
    ) {
        let input = StereoAtoms::new(vec![
            (
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
            ),
            (
                AtomId(6),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
            ),
        ]);
        let correspondence = GraphCorrespondence::new(
            Correspondence::new(
                vec![
                    (NodeId(0), NodeId(5)),
                    (NodeId(2), NodeId(1)),
                    (NodeId(4), NodeId(7)),
                    (NodeId(6), NodeId(3)),
                ]
                .into_iter()
                .filter(|(id, _)| Some(*id) != missing_node)
                .collect(),
                8,
                9,
            )
            .unwrap(),
            Correspondence::new(
                vec![(EdgeId(0), EdgeId(4)), (EdgeId(2), EdgeId(1))]
                    .into_iter()
                    .filter(|(id, _)| Some(*id) != missing_edge)
                    .collect(),
                4,
                6,
            )
            .unwrap(),
        );
        let expected = if missing_node.is_none() && missing_edge.is_none() {
            Some(StereoAtoms::new(vec![
                (
                    AtomId(5),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(5), StereoLigandKind::LonePair),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
                ),
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
                ),
            ]))
        } else {
            None
        };
        assert_eq!(input.clone().try_map(&correspondence), expected);
        if let Some(expected) = expected {
            assert_eq!(input.map(&correspondence), expected);
        }
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every participant reference")]
    fn test_stereo_atoms_map_error() {
        let input = StereoAtoms::new(vec![
            (
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
            ),
            (
                AtomId(6),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
            ),
        ]);
        input.map(&GraphCorrespondence::new(
            Correspondence::empty(),
            Correspondence::empty(),
        ));
    }

    #[rstest]
    #[case::covered(None, None)]
    #[case::missing_atom_0(Some(NodeId(0)), None)]
    #[case::missing_atom_2(Some(NodeId(2)), None)]
    #[case::missing_atom_4(Some(NodeId(4)), None)]
    #[case::missing_atom_6(Some(NodeId(6)), None)]

    fn test_stereo_atom_spans_try_map(
        #[case] missing_node: Option<NodeId>,
        #[case] missing_edge: Option<EdgeId>,
    ) {
        let input = StereoAtomSpans::new(vec![
            (
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
                    rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
                },
            ),
            (
                AtomId(6),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Added(StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32)),
            ),
        ]);
        let correspondence = GraphCorrespondence::new(
            Correspondence::new(
                vec![
                    (NodeId(0), NodeId(5)),
                    (NodeId(2), NodeId(1)),
                    (NodeId(4), NodeId(7)),
                    (NodeId(6), NodeId(3)),
                ]
                .into_iter()
                .filter(|(id, _)| Some(*id) != missing_node)
                .collect(),
                8,
                9,
            )
            .unwrap(),
            Correspondence::new(
                vec![(EdgeId(0), EdgeId(4)), (EdgeId(2), EdgeId(1))]
                    .into_iter()
                    .filter(|(id, _)| Some(*id) != missing_edge)
                    .collect(),
                4,
                6,
            )
            .unwrap(),
        );
        let expected = if missing_node.is_none() && missing_edge.is_none() {
            Some(StereoAtomSpans::new(vec![
                (
                    AtomId(5),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(5), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
                        rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
                    },
                ),
                (
                    AtomId(3),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Added(StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32)),
                ),
            ]))
        } else {
            None
        };
        assert_eq!(input.clone().try_map(&correspondence), expected);
        if let Some(expected) = expected {
            assert_eq!(input.map(&correspondence), expected);
        }
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every participant reference")]
    fn test_stereo_atom_spans_map_error() {
        let input = StereoAtomSpans::new(vec![
            (
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
                    rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32),
                },
            ),
            (
                AtomId(6),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Added(StereoAtomForm::new(StereoKind::Tetrahedral, 2_u32)),
            ),
        ]);
        input.map(&GraphCorrespondence::new(
            Correspondence::empty(),
            Correspondence::empty(),
        ));
    }

    #[rstest]
    #[case::singleton(StereoCoset::lit_set([1]), Ok(StereoCoset::Lit(1)))]
    #[case::contradiction(StereoCoset::lit_set([]), Err(Contradiction))]
    fn test_stereo_bond_entry_normalize(
        #[case] coset: StereoCoset,
        #[case] expected: Result<StereoCoset, Contradiction>,
        #[values(false, true)] owned: bool,
    ) {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let attributes = StereoBondForm::new(StereoKind::CisTrans, coset);
        let entry = StereoBondEntry {
            site: BondId(0),
            ligands: if owned {
                Cow::Owned(ligands.to_vec())
            } else {
                Cow::Borrowed(&ligands)
            },
            attributes: if owned {
                Cow::Owned(attributes.clone())
            } else {
                Cow::Borrowed(&attributes)
            },
        };
        assert_eq!(
            entry,
            StereoBondEntry {
                site: BondId(0),
                ligands: Cow::Borrowed(&ligands),
                attributes: Cow::Borrowed(&attributes)
            }
        );
        let expected = expected.map(|coset| StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, coset)),
        });
        let normalized = entry.normalize();
        assert_eq!(normalized, expected);
        if let Ok(normalized) = normalized {
            assert_eq!(normalized.clone().normalize(), Ok(normalized));
        }
    }

    #[rstest]
    #[case::literal(StereoCoset::Lit(0))]
    #[case::uninterpreted_index(StereoCoset::Lit(2))]
    fn test_stereo_bond_entry_normalize_identity(#[case] coset: StereoCoset) {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let entry = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, coset)),
        };
        assert_eq!(entry.clone().normalize(), Ok(entry));
    }

    #[rstest]
    #[case::swap([1, 0, 2, 3], 1, [1, 2])]
    #[case::block_swap([2, 3, 0, 1], 0, [0, 2])]
    fn test_stereo_bond_entry_reframe_by(
        #[case] image: [usize; 4],
        #[case] coset: u32,
        #[case] pair: [u32; 2],
    ) {
        let ligands = [
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        ];
        let attributes = StereoBondForm::new(StereoKind::CisTrans, 0_u32).with_constraint(
            StereoBondConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
            }),
        );
        let entry = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Borrowed(&attributes),
        };
        let action = Permutation::from_image(&image);
        let expected = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Owned(image.map(|i| ligands[i]).to_vec()),
            attributes: Cow::Owned(
                StereoBondForm::new(StereoKind::CisTrans, coset).with_constraint(
                    StereoBondConstraintForm::Topicity(TopicityForm {
                        pair: StereoLigandPair::new(
                            StereoLigandPosition(pair[0]),
                            StereoLigandPosition(pair[1]),
                        ),
                        relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                    }),
                ),
            ),
        };
        assert_eq!(
            entry.clone().reframe_by(&Permutation::identity(4)),
            Some(entry.clone())
        );
        let transformed = entry.clone().reframe_by(&action).unwrap();
        assert_eq!(transformed, expected);
        assert!(entry.framed_eq(&transformed));
        assert_eq!(
            transformed.reframe_by(&action.inverse()),
            Some(entry.clone())
        );
        let second = Permutation::from_image(&[1, 0, 2, 3]);
        assert_eq!(
            entry
                .clone()
                .reframe_by(&action)
                .unwrap()
                .reframe_by(&second),
            entry.reframe_by(&action.compose(second))
        );
    }

    #[rstest]
    #[case::short(Permutation::identity(3))]
    #[case::long(Permutation::identity(5))]
    #[case::across_blocks(Permutation::from_image(&[0, 2, 1, 3]))]
    fn test_stereo_bond_entry_reframe_by_error(
        #[case] action: Permutation,
        #[values(false, true)] determined: bool,
    ) {
        let ligands = [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let entry = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(if determined {
                StereoBondForm::new(StereoKind::CisTrans, 0_u32)
            } else {
                StereoBondForm::default()
            }),
        };
        assert_eq!(entry.reframe_by(&action), None);
    }

    #[rstest]
    fn test_stereo_bond_entry_reframe() {
        let ligands = [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let attributes = StereoBondForm::new(StereoKind::CisTrans, StereoCoset::lit_set([0]));
        let entry = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Borrowed(&attributes),
        };
        let expected = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Owned(
                [1, 2, 3, 4]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, 1_u32)),
        };
        let action = Permutation::from_image(&[1, 0, 2, 3]);
        assert_eq!(entry.representative_action(), action);
        assert_eq!(entry.clone().reframe(), Ok(expected.clone()));
        assert_eq!(entry.tracked_reframe(), Ok((expected.clone(), action)));
        assert_eq!(expected.clone().reframe(), Ok(expected));
    }

    #[rstest]
    #[case::kind_degree(3, StereoBondForm::new(StereoKind::CisTrans, 0_u32))]
    #[case::oversized_frame(7, StereoBondForm::default())]
    fn test_stereo_bond_entry_reframe_error(
        #[case] length: u32,
        #[case] attributes: StereoBondForm,
    ) {
        let malformed = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Owned(
                (1..=length)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(attributes),
        };
        let valid = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Owned(
                [1, 2, 3, 4]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoBondForm::default()),
        };
        assert!(!valid.framed_eq(&malformed));
        assert_eq!(malformed.reframe(), Err(Contradiction));
    }

    #[rstest]
    #[case::stored(BondId(0), [1, 2, 3, 4], 0, true, true)]
    #[case::other_coset(BondId(0), [1, 2, 3, 4], 1, false, false)]
    #[case::transposed_same_coset(BondId(0), [2, 1, 3, 4], 0, false, false)]
    #[case::transposed_other_coset(BondId(0), [2, 1, 3, 4], 1, false, true)]
    #[case::block_swap(BondId(0), [3, 4, 1, 2], 0, false, true)]
    #[case::across_blocks(BondId(0), [1, 3, 2, 4], 0, false, false)]
    #[case::membership(BondId(0), [1, 2, 3, 5], 0, false, false)]
    #[case::site(BondId(5), [1, 2, 3, 4], 0, false, false)]
    fn test_stereo_bond_entry_framed_eq(
        #[case] site: BondId,
        #[case] ids: [u32; 4],
        #[case] coset: u32,
        #[case] normalized: bool,
        #[case] framed: bool,
    ) {
        let ligands = [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let left = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, 0_u32)),
        };
        let right = StereoBondEntry {
            site,
            ligands: Cow::Owned(
                ids.map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, coset)),
        };
        assert_eq!(left.normalized_eq(&right), normalized);
        assert_eq!(left.framed_eq(&right), framed);
        assert_eq!(right.framed_eq(&left), framed);
        assert_eq!(
            left.framed_eq(&right),
            left == right || left.reframe() == right.reframe()
        );
    }

    #[rstest]
    #[case::stored(BondId(0), [2, 3, 4, 5], true)]
    #[case::within_endpoint(BondId(0), [3, 2, 4, 5], true)]
    #[case::endpoint_block_swap(BondId(0), [4, 5, 2, 3], true)]
    #[case::across_endpoints(BondId(0), [2, 4, 3, 5], false)]
    #[case::different_ligand(BondId(0), [2, 3, 4, 6], false)]
    #[case::different_site(BondId(1), [2, 3, 4, 5], false)]
    fn test_stereo_bond_entry_framed_eq_undetermined(
        #[case] site: BondId,
        #[case] ids: [u32; 4],
        #[case] expected: bool,
    ) {
        let ligands = [2, 3, 4, 5].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom));
        let attributes = StereoBondForm::default();
        let left = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Borrowed(&ligands),
            attributes: Cow::Borrowed(&attributes),
        };
        let right = StereoBondEntry {
            site,
            ligands: Cow::Owned(
                ids.map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
            ),
            attributes: Cow::Borrowed(&attributes),
        };
        assert_eq!(left.framed_eq(&right), expected);
        assert_eq!(right.framed_eq(&left), expected);
    }

    #[rstest]
    #[case::stored(vec![1, 2, 3, 4], vec![1, 2, 3, 4])]
    #[case::within_endpoint(vec![1, 2, 3, 4], vec![2, 1, 3, 4])]
    #[case::across_endpoints(vec![1, 2, 3, 4], vec![1, 3, 2, 4])]
    #[case::membership(vec![1, 2, 3, 4], vec![1, 2, 3, 5])]
    #[case::kind_degree(vec![1, 2, 3], vec![2, 1, 3])]
    #[case::oversized_frame(vec![1, 2, 3, 4, 5, 6, 7], vec![2, 1, 3, 4, 5, 6, 7])]
    #[case::duplicate_ligands(vec![1, 1, 3, 4], vec![1, 3, 1, 4])]
    fn test_stereo_bond_entry_framed_eq_definition(
        #[case] left_ids: Vec<u32>,
        #[case] right_ids: Vec<u32>,
        #[values(BondId(0), BondId(5))] site: BondId,
        #[values(
            StereoCoset::Undetermined,
            StereoCoset::Lit(0),
            StereoCoset::Lit(1),
            StereoCoset::Lit(2),
            StereoCoset::LitSet(BTreeSet::new())
        )]
        left_coset: StereoCoset,
        #[values(
            StereoCoset::Undetermined,
            StereoCoset::Lit(0),
            StereoCoset::Lit(1),
            StereoCoset::Lit(2),
            StereoCoset::LitSet(BTreeSet::new())
        )]
        right_coset: StereoCoset,
    ) {
        let left = StereoBondEntry {
            site: BondId(0),
            ligands: Cow::Owned(
                left_ids
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, left_coset)),
        };
        let right = StereoBondEntry {
            site,
            ligands: Cow::Owned(
                right_ids
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
            ),
            attributes: Cow::Owned(StereoBondForm::new(StereoKind::CisTrans, right_coset)),
        };
        let expected = left == right || left.clone().reframe() == right.clone().reframe();
        assert_eq!(left.framed_eq(&right), expected);
        assert_eq!(right.framed_eq(&left), expected);
    }

    #[rstest]
    fn test_stereo_bonds_entry(stereo_bonds: StereoBonds) {
        let before = stereo_bonds.clone();
        let entry = stereo_bonds.entry(StereoBondId(0));
        assert_eq!(entry.site, BondId(2));
        assert_eq!(
            entry.ligands.as_ref(),
            &[
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ]
        );
        assert_eq!(
            entry.attributes.as_ref(),
            &StereoBondForm::new(StereoKind::CisTrans, 1_u32).with_constraint(
                StereoBondConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                    relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                }),
            )
        );
        assert!(
            matches!(entry.ligands, Cow::Borrowed(ligands) if ptr::eq(ligands, stereo_bonds.ligands(StereoBondId(0))))
        );
        assert!(
            matches!(entry.attributes, Cow::Borrowed(attributes) if ptr::eq(attributes, stereo_bonds.attributes(StereoBondId(0))))
        );
        let reframed = entry.reframe().unwrap();
        assert_eq!(
            reframed.ligands.as_ref(),
            &[
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ]
        );
        assert_eq!(stereo_bonds, before);
    }

    #[rstest]
    #[should_panic]
    fn test_stereo_bonds_entry_error() {
        StereoBonds::default().entry(StereoBondId(0));
    }

    #[fixture]
    fn stereo_bonds() -> StereoBonds {
        StereoBonds::new(vec![(
            BondId(2),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ],
            StereoBondForm::new(StereoKind::CisTrans, 1_u32).with_constraint(
                StereoBondConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                    relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
                }),
            ),
        )])
    }

    #[rstest]
    #[case::atom(StereoLigandKind::Atom)]
    #[case::hydrogen(StereoLigandKind::ImplicitHydrogen)]
    #[case::lone_pair(StereoLigandKind::LonePair)]
    fn test_stereo_bonds_add(mut stereo_bonds: StereoBonds, #[case] kind: StereoLigandKind) {
        let original = stereo_bonds.clone();
        let ligand = StereoLigand::new(AtomId(6), kind);
        let attributes = StereoBondForm::new(StereoKind::CisTrans, 0_u32);
        let id = stereo_bonds.add(BondId(5), &[ligand, ligand], attributes.clone());

        assert_eq!(id, StereoBondId(1));
        assert_eq!(
            stereo_bonds,
            StereoBonds::new(vec![
                (
                    BondId(2),
                    original.ligands(StereoBondId(0)).to_vec(),
                    original.attributes(StereoBondId(0)).clone()
                ),
                (BondId(5), vec![ligand, ligand], attributes),
            ])
        );
        assert_eq!(
            stereo_bonds
                .incident_to_atom_ids(AtomId(6))
                .collect::<Vec<_>>(),
            vec![id]
        );
        assert_eq!(original.count(), 1);
    }

    #[rstest]
    #[case::empty(vec![], vec![StereoBondId(0), StereoBondId(1), StereoBondId(2)])]
    #[case::populated(vec![(BondId(0), vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)], StereoBondForm::default())], vec![StereoBondId(1), StereoBondId(2), StereoBondId(3)])]
    fn test_stereo_bonds_extend(
        #[case] initial: Vec<(BondId, Vec<StereoLigand>, StereoBondForm)>,
        #[case] expected_ids: Vec<StereoBondId>,
        #[values(false, true)] shared: bool,
    ) {
        let mut stereo_bonds = StereoBonds::new(initial.clone());
        let original = shared.then(|| stereo_bonds.clone());
        let mut expected = initial.clone();
        expected.extend([
            (
                BondId(4),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 1_u32),
            ),
            (BondId(5), vec![], StereoBondForm::default()),
            (
                BondId(6),
                vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                StereoBondForm::new(StereoKind::CisTrans, 0_u32),
            ),
        ]);
        let mut ids = {
            let first = [
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ];
            let last = [StereoLigand::new(AtomId(1), StereoLigandKind::Atom)];
            stereo_bonds.extend(vec![
                (
                    BondId(4),
                    &first,
                    StereoBondForm::new(StereoKind::CisTrans, 1_u32),
                ),
                (BondId(5), &[], StereoBondForm::default()),
                (
                    BondId(6),
                    &last,
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                ),
            ])
        };

        assert_eq!(stereo_bonds, StereoBonds::new(expected.clone()));
        for atom in (0..8).map(AtomId) {
            let expected_ids: Vec<_> = expected
                .iter()
                .enumerate()
                .filter(|(_, (_, ligands, _))| ligands.iter().any(|ligand| ligand.atom_id == atom))
                .map(|(index, _)| StereoBondId::from(index))
                .collect();
            assert_eq!(
                stereo_bonds.incident_to_atom_ids(atom).collect::<Vec<_>>(),
                expected_ids
            );
            assert_eq!(
                stereo_bonds.has_incident_to_atom(atom),
                !expected_ids.is_empty()
            );
        }

        for bond in (0..8).map(BondId) {
            let expected_ids: Vec<_> = expected
                .iter()
                .enumerate()
                .filter(|(_, (site, _, _))| *site == bond)
                .map(|(index, _)| StereoBondId::from(index))
                .collect();
            assert_eq!(
                stereo_bonds.incident_to_bond_ids(bond).collect::<Vec<_>>(),
                expected_ids
            );
            assert_eq!(
                stereo_bonds.has_incident_to_bond(bond),
                !expected_ids.is_empty()
            );
        }

        if let Some(original) = original {
            assert_eq!(original, StereoBonds::new(initial));
        }
        drop(stereo_bonds);
        assert_eq!(ids.len(), 3);
        assert_eq!(ids.next(), Some(expected_ids[0]));
        assert_eq!(ids.len(), 2);
        assert_eq!(ids.collect::<Vec<_>>(), expected_ids[1..]);
    }

    #[rstest]
    #[case::empty(StereoBonds::default())]
    #[case::populated(StereoBonds::new(vec![(BondId(0), vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)], StereoBondForm::default())]))]
    fn test_stereo_bonds_extend_identity(#[case] original: StereoBonds) {
        let mut stereo_bonds = original.clone();
        let mut ids = stereo_bonds.extend(vec![]);

        assert_eq!(stereo_bonds, original);
        assert!(Arc::ptr_eq(&stereo_bonds.0, &original.0));
        assert_eq!(ids.len(), 0);
        assert_eq!(ids.next(), None);
    }

    #[rstest]
    fn test_stereo_bonds_tracked_remove(stereo_bonds: StereoBonds) {
        let original = StereoBonds::new(vec![
            (BondId(1), vec![], StereoBondForm::default()),
            (
                BondId(2),
                stereo_bonds.ligands(StereoBondId(0)).to_vec(),
                stereo_bonds.attributes(StereoBondId(0)).clone(),
            ),
            (BondId(4), vec![], StereoBondForm::default()),
        ]);
        let mut elements = original.clone();
        let rows = elements.tracked_remove(&[StereoBondId(2), StereoBondId(0)]);
        let mut plain = original.clone();
        plain.remove(&[StereoBondId(0), StereoBondId(2)]);

        assert_eq!(
            rows,
            Compaction::new(3, vec![StereoBondId(0), StereoBondId(2)]).unwrap()
        );
        assert_eq!(elements, stereo_bonds);
        assert_eq!(elements, plain);
        assert_eq!(
            elements.incident_to_atom_ids(AtomId(2)).collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
        elements.restore(
            &rows,
            vec![
                (
                    StereoBondId(2),
                    BondId(4),
                    vec![],
                    StereoBondForm::default(),
                ),
                (
                    StereoBondId(0),
                    BondId(1),
                    vec![],
                    StereoBondForm::default(),
                ),
            ],
        );
        assert_eq!(elements, original);
    }

    #[rstest]
    #[case::shared_index(BondId(4))]
    #[case::other(BondId(5))]
    fn test_stereo_bonds_replace_site(mut stereo_bonds: StereoBonds, #[case] site: BondId) {
        let original = stereo_bonds.clone();
        stereo_bonds.replace_site(StereoBondId(0), site);

        assert_eq!(
            stereo_bonds,
            StereoBonds::new(vec![(
                site,
                original.ligands(StereoBondId(0)).to_vec(),
                original.attributes(StereoBondId(0)).clone()
            ),])
        );
        assert_eq!(original.site(StereoBondId(0)), BondId(2));
        assert_eq!(
            stereo_bonds
                .incident_to_atom_ids(AtomId(2))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
        assert!(!stereo_bonds.has_incident_to_bond(BondId(2)));
        assert_eq!(
            stereo_bonds.incident_to_bond_ids(site).collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
    }

    #[rstest]
    #[case::permuted(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
    ])]
    #[case::repeated(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
    ])]
    #[case::empty(vec![])]
    fn test_stereo_bonds_replace_ligands(
        mut stereo_bonds: StereoBonds,
        #[case] ligands: Vec<StereoLigand>,
    ) {
        let original = stereo_bonds.clone();
        stereo_bonds.replace_ligands(StereoBondId(0), &ligands);

        assert_eq!(
            stereo_bonds,
            StereoBonds::new(vec![(
                BondId(2),
                ligands,
                original.attributes(StereoBondId(0)).clone()
            ),])
        );
        assert_eq!(original.ligands(StereoBondId(0)).len(), 4);
        assert_eq!(
            stereo_bonds
                .incident_to_bond_ids(BondId(2))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
    }

    #[rstest]
    #[case::atom(StereoLigandKind::Atom)]
    #[case::hydrogen(StereoLigandKind::ImplicitHydrogen)]
    #[case::lone_pair(StereoLigandKind::LonePair)]
    fn test_stereo_bonds_replace_ligand(
        mut stereo_bonds: StereoBonds,
        #[case] kind: StereoLigandKind,
    ) {
        let original = stereo_bonds.clone();
        let replacement = StereoLigand::new(AtomId(3), kind);
        stereo_bonds.replace_ligand(StereoBondId(0), 1, replacement);

        assert_eq!(
            stereo_bonds,
            StereoBonds::new(vec![(
                BondId(2),
                vec![
                    original.ligands(StereoBondId(0))[0],
                    replacement,
                    original.ligands(StereoBondId(0))[2],
                    original.ligands(StereoBondId(0))[3]
                ],
                original.attributes(StereoBondId(0)).clone(),
            )])
        );
        assert!(!stereo_bonds.has_incident_to_atom(AtomId(1)));
        assert_eq!(
            stereo_bonds
                .incident_to_atom_ids(AtomId(3))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
    }

    #[rstest]
    fn test_stereo_bonds_insert_ligand(mut stereo_bonds: StereoBonds) {
        let original = stereo_bonds.clone();
        let inserted = StereoLigand::new(AtomId(3), StereoLigandKind::LonePair);
        stereo_bonds.insert_ligand(StereoBondId(0), 1, inserted);
        let before = original.ligands(StereoBondId(0));

        assert_eq!(
            stereo_bonds,
            StereoBonds::new(vec![(
                BondId(2),
                vec![before[0], inserted, before[1], before[2], before[3]],
                original.attributes(StereoBondId(0)).clone(),
            )])
        );
        assert_eq!(
            stereo_bonds
                .incident_to_atom_ids(AtomId(3))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
    }

    #[rstest]
    #[case::shared_anchor(vec![StereoLigand::new(AtomId(2), StereoLigandKind::LonePair)])]
    #[case::last(vec![])]
    fn test_stereo_bonds_remove_ligand(
        stereo_bonds: StereoBonds,
        #[case] remaining: Vec<StereoLigand>,
    ) {
        let mut ligands = vec![StereoLigand::new(
            AtomId(2),
            StereoLigandKind::ImplicitHydrogen,
        )];
        ligands.extend_from_slice(&remaining);
        let attributes = stereo_bonds.attributes(StereoBondId(0)).clone();
        let mut elements = StereoBonds::new(vec![(BondId(2), ligands, attributes.clone())]);
        elements.remove_ligand(StereoBondId(0), 0);
        assert_eq!(
            elements.has_incident_to_atom(AtomId(2)),
            !remaining.is_empty()
        );
        assert_eq!(
            elements.incident_to_bond_ids(BondId(2)).collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
        assert_eq!(
            elements,
            StereoBonds::new(vec![(BondId(2), remaining, attributes)])
        );
    }

    #[rstest]
    #[case::empty(StereoBonds::default(), vec![NodeId(0)], vec![EdgeId(0)])]
    #[case::identity(StereoBonds::new(vec![(BondId(2), vec![StereoLigand::new(AtomId(4), StereoLigandKind::Atom), StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen), StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen), StereoLigand::new(AtomId(3), StereoLigandKind::Atom)], StereoBondForm::new(StereoKind::CisTrans, 1u32))]), vec![], vec![])]
    fn test_stereo_bonds_compact_topology_ids_identity(
        #[case] original: StereoBonds,
        #[case] nodes: Vec<NodeId>,
        #[case] edges: Vec<EdgeId>,
    ) {
        let mut elements = original.clone();
        elements.compact_topology_ids(&GraphCompaction::new(
            Compaction::new(6, nodes).unwrap(),
            Compaction::new(4, edges).unwrap(),
        ));
        assert_eq!(elements, original);
        assert!(Arc::ptr_eq(&elements.0, &original.0));
    }

    #[rstest]
    fn test_stereo_bonds_compact_topology_ids_roundtrip(stereo_bonds: StereoBonds) {
        let attributes = stereo_bonds.attributes(StereoBondId(0)).clone();
        let ligands = vec![
            StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(4), StereoLigandKind::LonePair),
        ];
        let removed_ligand = StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen);
        let first_ligand = StereoLigand::new(AtomId(0), StereoLigandKind::Atom);
        let last_ligand = StereoLigand::new(AtomId(0), StereoLigandKind::LonePair);
        let original = StereoBonds::new(vec![
            (BondId(3), ligands.clone(), attributes.clone()),
            (BondId(1), vec![first_ligand], StereoBondForm::default()),
            (BondId(0), vec![removed_ligand], StereoBondForm::default()),
            (BondId(2), vec![last_ligand], StereoBondForm::default()),
        ]);
        let graph = GraphCompaction::new(
            Compaction::new(6, vec![NodeId(1)]).unwrap(),
            Compaction::new(4, vec![EdgeId(1)]).unwrap(),
        );
        let removed = original
            .incident_to_atom_ids(AtomId(1))
            .chain(original.incident_to_bond_ids(BondId(1)))
            .collect::<Vec<_>>();
        let mut compacted = original.clone();
        let rows = compacted.tracked_remove(&removed);
        compacted.compact_topology_ids(&graph);

        assert_eq!(
            rows,
            Compaction::new(4, vec![StereoBondId(1), StereoBondId(2)]).unwrap()
        );
        assert_eq!(
            compacted,
            StereoBonds::new(vec![
                (
                    BondId(2),
                    vec![
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    attributes.clone()
                ),
                (BondId(1), vec![last_ligand], StereoBondForm::default()),
            ])
        );
        assert_eq!(
            compacted
                .incident_to_atom_ids(AtomId(3))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
        assert_eq!(
            compacted
                .incident_to_bond_ids(BondId(1))
                .collect::<Vec<_>>(),
            vec![StereoBondId(1)]
        );

        compacted.restore_topology_ids(&graph);
        assert_eq!(
            compacted,
            StereoBonds::new(vec![
                (BondId(3), ligands, attributes),
                (BondId(2), vec![last_ligand], StereoBondForm::default()),
            ])
        );
        assert_eq!(
            compacted
                .incident_to_atom_ids(AtomId(4))
                .collect::<Vec<_>>(),
            vec![StereoBondId(0)]
        );
        assert_eq!(
            compacted
                .incident_to_bond_ids(BondId(2))
                .collect::<Vec<_>>(),
            vec![StereoBondId(1)]
        );
        compacted.restore(
            &rows,
            vec![
                (
                    StereoBondId(2),
                    BondId(0),
                    vec![removed_ligand],
                    StereoBondForm::default(),
                ),
                (
                    StereoBondId(1),
                    BondId(1),
                    vec![first_ligand],
                    StereoBondForm::default(),
                ),
            ],
        );
        assert_eq!(compacted, original);
    }

    #[rstest]
    #[case::covered(None, None)]
    #[case::missing_atom_0(Some(NodeId(0)), None)]
    #[case::missing_atom_2(Some(NodeId(2)), None)]
    #[case::missing_atom_4(Some(NodeId(4)), None)]
    #[case::missing_atom_6(Some(NodeId(6)), None)]
    #[case::missing_bond_0(None, Some(EdgeId(0)))]
    #[case::missing_bond_2(None, Some(EdgeId(2)))]
    fn test_stereo_bonds_try_map(
        #[case] missing_node: Option<NodeId>,
        #[case] missing_edge: Option<EdgeId>,
    ) {
        let input = StereoBonds::new(vec![
            (
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 1_u32),
            ),
            (
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 2_u32),
            ),
        ]);
        let correspondence = GraphCorrespondence::new(
            Correspondence::new(
                vec![
                    (NodeId(0), NodeId(5)),
                    (NodeId(2), NodeId(1)),
                    (NodeId(4), NodeId(7)),
                    (NodeId(6), NodeId(3)),
                ]
                .into_iter()
                .filter(|(id, _)| Some(*id) != missing_node)
                .collect(),
                8,
                9,
            )
            .unwrap(),
            Correspondence::new(
                vec![(EdgeId(0), EdgeId(4)), (EdgeId(2), EdgeId(1))]
                    .into_iter()
                    .filter(|(id, _)| Some(*id) != missing_edge)
                    .collect(),
                4,
                6,
            )
            .unwrap(),
        );
        let expected = if missing_node.is_none() && missing_edge.is_none() {
            Some(StereoBonds::new(vec![
                (
                    BondId(4),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 1_u32),
                ),
                (
                    BondId(1),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 2_u32),
                ),
            ]))
        } else {
            None
        };
        assert_eq!(input.clone().try_map(&correspondence), expected);
        if let Some(expected) = expected {
            assert_eq!(input.map(&correspondence), expected);
        }
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every participant reference")]
    fn test_stereo_bonds_map_error() {
        let input = StereoBonds::new(vec![
            (
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 1_u32),
            ),
            (
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 2_u32),
            ),
        ]);
        input.map(&GraphCorrespondence::new(
            Correspondence::empty(),
            Correspondence::empty(),
        ));
    }

    #[rstest]
    #[case::covered(None, None)]
    #[case::missing_atom_0(Some(NodeId(0)), None)]
    #[case::missing_atom_2(Some(NodeId(2)), None)]
    #[case::missing_atom_4(Some(NodeId(4)), None)]
    #[case::missing_atom_6(Some(NodeId(6)), None)]
    #[case::missing_bond_0(None, Some(EdgeId(0)))]
    #[case::missing_bond_2(None, Some(EdgeId(2)))]
    fn test_stereo_bond_spans_try_map(
        #[case] missing_node: Option<NodeId>,
        #[case] missing_edge: Option<EdgeId>,
    ) {
        let input = StereoBondSpans::new(vec![
            (
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
                    rhs: StereoBondForm::new(StereoKind::CisTrans, 2_u32),
                },
            ),
            (
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Added(StereoBondForm::new(StereoKind::CisTrans, 2_u32)),
            ),
        ]);
        let correspondence = GraphCorrespondence::new(
            Correspondence::new(
                vec![
                    (NodeId(0), NodeId(5)),
                    (NodeId(2), NodeId(1)),
                    (NodeId(4), NodeId(7)),
                    (NodeId(6), NodeId(3)),
                ]
                .into_iter()
                .filter(|(id, _)| Some(*id) != missing_node)
                .collect(),
                8,
                9,
            )
            .unwrap(),
            Correspondence::new(
                vec![(EdgeId(0), EdgeId(4)), (EdgeId(2), EdgeId(1))]
                    .into_iter()
                    .filter(|(id, _)| Some(*id) != missing_edge)
                    .collect(),
                4,
                6,
            )
            .unwrap(),
        );
        let expected = if missing_node.is_none() && missing_edge.is_none() {
            Some(StereoBondSpans::new(vec![
                (
                    BondId(4),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Modified {
                        lhs: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
                        rhs: StereoBondForm::new(StereoKind::CisTrans, 2_u32),
                    },
                ),
                (
                    BondId(1),
                    vec![
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::LonePair),
                    ],
                    EntitySpan::Added(StereoBondForm::new(StereoKind::CisTrans, 2_u32)),
                ),
            ]))
        } else {
            None
        };
        assert_eq!(input.clone().try_map(&correspondence), expected);
        if let Some(expected) = expected {
            assert_eq!(input.map(&correspondence), expected);
        }
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every participant reference")]
    fn test_stereo_bond_spans_map_error() {
        let input = StereoBondSpans::new(vec![
            (
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Modified {
                    lhs: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
                    rhs: StereoBondForm::new(StereoKind::CisTrans, 2_u32),
                },
            ),
            (
                BondId(2),
                vec![
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(6), StereoLigandKind::LonePair),
                ],
                EntitySpan::Added(StereoBondForm::new(StereoKind::CisTrans, 2_u32)),
            ),
        ]);
        input.map(&GraphCorrespondence::new(
            Correspondence::empty(),
            Correspondence::empty(),
        ));
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral, ClassKey::Tetrahedral)]
    #[case::cis_trans(StereoKind::CisTrans, ClassKey::CisTrans)]
    #[case::axial(StereoKind::Axial, ClassKey::Axial)]
    #[case::square_planar(StereoKind::SquarePlanar, ClassKey::SquarePlanar)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal, ClassKey::TrigonalBipyramidal)]
    #[case::octahedral(StereoKind::Octahedral, ClassKey::Octahedral)]
    fn test_stereo_kind_class_key(#[case] kind: StereoKind, #[case] expected: ClassKey) {
        assert_eq!(kind.class_key(), expected);
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral, 4)]
    #[case::cis_trans(StereoKind::CisTrans, 4)]
    #[case::axial(StereoKind::Axial, 4)]
    #[case::square_planar(StereoKind::SquarePlanar, 4)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal, 5)]
    #[case::octahedral(StereoKind::Octahedral, 6)]
    fn test_stereo_kind_degree(#[case] kind: StereoKind, #[case] expected: usize) {
        assert_eq!(kind.degree(), expected);
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral, 2)]
    #[case::cis_trans(StereoKind::CisTrans, 2)]
    #[case::axial(StereoKind::Axial, 2)]
    #[case::square_planar(StereoKind::SquarePlanar, 3)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal, 20)]
    #[case::octahedral(StereoKind::Octahedral, 30)]
    fn test_stereo_kind_count(#[case] kind: StereoKind, #[case] expected: usize) {
        assert_eq!(kind.count(), expected);
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral, true)]
    #[case::cis_trans(StereoKind::CisTrans, false)]
    #[case::axial(StereoKind::Axial, true)]
    #[case::square_planar(StereoKind::SquarePlanar, false)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal, true)]
    #[case::octahedral(StereoKind::Octahedral, true)]
    fn test_stereo_kind_is_chiral_class(#[case] kind: StereoKind, #[case] expected: bool) {
        assert_eq!(kind.is_chiral_class(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::tetrahedral((StereoKind::Tetrahedral, 1), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)))]
    #[case::octahedral((StereoKind::Octahedral, 5), StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::Lit(5)))]
    fn test_stereo_configuration_form_from(#[case] input: (StereoKind, u32), #[case] expected: StereoConfigurationForm) {
        assert_eq!(StereoConfigurationForm::from(input), expected);
    }

    #[rstest]
    #[case::ccw(
        TetrahedralConfiguration::Ccw,
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0))
    )]
    #[case::cw(
        TetrahedralConfiguration::Cw,
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1))
    )]
    fn test_stereo_configuration_form_from_tetrahedral_configuration(
        #[case] configuration: TetrahedralConfiguration,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(StereoConfigurationForm::from(configuration), expected);
    }

    #[rstest]
    #[case::z(
        CisTransConfiguration::Z,
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Lit(0))
    )]
    #[case::e(
        CisTransConfiguration::E,
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Lit(1))
    )]
    fn test_stereo_configuration_form_from_cis_trans_configuration(
        #[case] configuration: CisTransConfiguration,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(StereoConfigurationForm::from(configuration), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::term_swap_folds_to_lit(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0)))), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)))]
    #[case::full_variable_domain(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", [0, 1]))),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var("x")))
    )]
    fn test_stereo_configuration_form_normalize(#[case] input: StereoConfigurationForm, #[case] expected: StereoConfigurationForm) {
        assert_eq!(input.normalize(), Ok(expected));
    }

    #[rstest]
    #[case::undetermined(StereoConfigurationForm::Undetermined)]
    #[case::kind_lit(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral,
        StereoCoset::Lit(0)
    ))]
    #[case::kind_open(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral,
        StereoCoset::Undetermined
    ))]
    // Multi-element / full coset sets are preserved (no complement or full→Undetermined fold).
    #[case::multi_element_set(StereoConfigurationForm::Kinded(StereoKind::SquarePlanar, StereoCoset::lit_set([0, 1])))]
    #[case::full_set(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::lit_set([0, 1])))]
    #[case::out_of_range_literal(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral,
        StereoCoset::Lit(2)
    ))]
    #[case::out_of_range_set(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral, StereoCoset::lit_set([0, 2])
    ))]
    #[case::same_size_variable_domain(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", [0, 9]))
    ))]
    #[case::oversized_variable_domain(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", [0, 1, 2]))
    ))]
    #[case::partial_variable_domain(StereoConfigurationForm::Kinded(
        StereoKind::SquarePlanar, StereoCoset::term(StereoTerm::var_in("x", [0, 1]))
    ))]
    #[case::wrong_degree_action(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral,
        StereoCoset::term(StereoTerm::apply(StereoTerm::Lit(0), Permutation::identity(3)))
    ))]
    #[case::nested_wrong_degree_action(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral,
        StereoCoset::term(StereoTerm::mirror(StereoTerm::swap(StereoTerm::apply(
            StereoTerm::var_in("x", [0, 1]), Permutation::identity(3)
        ))))
    ))]
    #[case::disallowed_action(StereoConfigurationForm::Kinded(
        StereoKind::CisTrans,
        StereoCoset::term(StereoTerm::apply(
            StereoTerm::Lit(0), Permutation::from_image(&[1, 2, 0, 3])
        ))
    ))]
    #[case::cancelling_disallowed_actions(StereoConfigurationForm::Kinded(
        StereoKind::CisTrans,
        StereoCoset::term(StereoTerm::apply(
            StereoTerm::apply(StereoTerm::Lit(0), Permutation::from_image(&[1, 2, 0, 3])),
            Permutation::from_image(&[2, 0, 1, 3])
        ))
    ))]
    fn test_stereo_configuration_form_normalize_identity(#[case] input: StereoConfigurationForm) {
        assert_eq!(input.clone().normalize(), Ok(input));
    }

    #[rstest]
    #[case::empty_set(StereoConfigurationForm::Kinded(
        StereoKind::SquarePlanar,
        StereoCoset::LitSet(BTreeSet::new())
    ))]
    #[case::empty_variable_domain(StereoConfigurationForm::Kinded(
        StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", []))
    ))]
    fn test_stereo_configuration_form_normalize_error(#[case] input: StereoConfigurationForm) {
        assert_eq!(input.normalize(), Err(Contradiction));
    }

    #[rustfmt::skip]
    #[rstest]
    fn test_stereo_configuration_form_normalized_eq_default(
        #[values(StereoConfigurationForm::Undetermined, StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0)))), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var("x"))), StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::Lit(1)), StereoConfigurationForm::Kinded(StereoKind::SquarePlanar, StereoCoset::LitSet(BTreeSet::new())), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", []))))] left: StereoConfigurationForm,
        #[values(StereoConfigurationForm::Undetermined, StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0)))), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var("x"))), StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::Lit(1)), StereoConfigurationForm::Kinded(StereoKind::SquarePlanar, StereoCoset::LitSet(BTreeSet::new())), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var_in("x", []))))] right: StereoConfigurationForm,
    ) {
        assert_eq!(left.normalized_eq(&right), left.clone().normalize() == right.clone().normalize());
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::kind_lit(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)), Some(StereoConfiguration { kind: StereoKind::Tetrahedral, coset: 1 }))]
    #[case::undetermined(StereoConfigurationForm::Undetermined, None)]
    #[case::kind_open(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), None)]
    fn test_stereo_configuration_form_as_lit(#[case] config: StereoConfigurationForm, #[case] expected: Option<StereoConfiguration>) {
        assert_eq!(config.as_lit(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::undetermined(StereoConfigurationForm::Undetermined, true)]
    #[case::kind_open(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), false)]
    #[case::kind_lit(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), false)]
    fn test_stereo_configuration_form_is_undetermined(#[case] config: StereoConfigurationForm, #[case] expected: bool) {
        assert_eq!(config.is_undetermined(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::kind_lit(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), true)]
    #[case::undetermined(StereoConfigurationForm::Undetermined, false)]
    #[case::kind_open(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), false)]
    fn test_stereo_configuration_form_is_ground(#[case] config: StereoConfigurationForm, #[case] expected: bool) {
        assert_eq!(config.is_ground(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::undetermined_narrows(StereoConfigurationForm::Undetermined, StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), Some(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0))))]
    #[case::coset_same(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), Some(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0))))]
    #[case::open_narrows(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), Some(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0))))]
    #[case::coset_conflict(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 1)), None)]
    #[case::kind_conflict(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::CisTrans, 0)), None)]
    fn test_stereo_configuration_form_meet(#[case] a: StereoConfigurationForm, #[case] b: StereoConfigurationForm, #[case] expected: Option<StereoConfigurationForm>) {
        assert_eq!(a.meet(&b), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::undetermined_absorbs(StereoConfigurationForm::Undetermined, StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::Undetermined)]
    #[case::coset_same(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)))]
    #[case::coset_widens(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 1)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::lit_set([0, 1])))]
    #[case::kind_conflict(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::CisTrans, 0)), StereoConfigurationForm::Undetermined)]
    fn test_stereo_configuration_form_join(#[case] a: StereoConfigurationForm, #[case] b: StereoConfigurationForm, #[case] expected: StereoConfigurationForm) {
        assert_eq!(a.join(&b), Ok(expected));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::undetermined_matches_any(StereoConfigurationForm::Undetermined, StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), true)]
    #[case::open_matches_lit(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), true)]
    #[case::specific_vs_undetermined(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::Undetermined, false)]
    #[case::coset_match(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), true)]
    #[case::coset_mismatch(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::Tetrahedral, 1)), false)]
    #[case::kind_mismatch(StereoConfigurationForm::from((StereoKind::Tetrahedral, 0)), StereoConfigurationForm::from((StereoKind::CisTrans, 0)), false)]
    #[case::set_member(StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::lit_set([1, 3])), StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::Lit(3)), true)]
    #[case::set_nonmember(StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::lit_set([1, 3])), StereoConfigurationForm::Kinded(StereoKind::Octahedral, StereoCoset::Lit(2)), false)]
    #[case::specific_vs_open(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined), false)]
    fn test_stereo_configuration_form_matches(#[case] pattern: StereoConfigurationForm, #[case] target: StereoConfigurationForm, #[case] expected: bool) {
        assert_eq!(pattern.matches(&target), expected);
    }

    #[rstest]
    #[case::negative(false, TetrahedralStereoForm::NotStereo)]
    #[case::positive(true, TetrahedralStereoForm::Stereo)]
    fn test_tetrahedral_stereo_form_from(
        #[case] value: bool,
        #[case] expected: TetrahedralStereoForm,
    ) {
        assert_eq!(TetrahedralStereoForm::from(value), expected);
    }

    #[rstest]
    #[case::undetermined(TetrahedralStereoForm::Undetermined)]
    #[case::negative(TetrahedralStereoForm::NotStereo)]
    #[case::positive(TetrahedralStereoForm::Stereo)]
    fn test_tetrahedral_stereo_form_normalize_identity(#[case] value: TetrahedralStereoForm) {
        assert_eq!(value.clone().normalize(), Ok(value));
    }

    #[rstest]
    #[case::undetermined(TetrahedralStereoForm::Undetermined, None)]
    #[case::negative(TetrahedralStereoForm::NotStereo, Some(false))]
    #[case::positive(TetrahedralStereoForm::Stereo, Some(true))]
    fn test_tetrahedral_stereo_form_as_lit(
        #[case] value: TetrahedralStereoForm,
        #[case] expected: Option<bool>,
    ) {
        assert_eq!(value.as_lit(), expected);
        assert_eq!(value.is_ground(), expected.is_some());
        assert_eq!(value.is_undetermined(), expected.is_none());
        assert_eq!(value.is_stereo(), expected == Some(true));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::open_open(TetrahedralStereoForm::Undetermined, TetrahedralStereoForm::Undetermined, Some(TetrahedralStereoForm::Undetermined), TetrahedralStereoForm::Undetermined, true)]
    #[case::open_negative(TetrahedralStereoForm::Undetermined, TetrahedralStereoForm::NotStereo, Some(TetrahedralStereoForm::NotStereo), TetrahedralStereoForm::Undetermined, true)]
    #[case::open_positive(TetrahedralStereoForm::Undetermined, TetrahedralStereoForm::Stereo, Some(TetrahedralStereoForm::Stereo), TetrahedralStereoForm::Undetermined, true)]
    #[case::negative_open(TetrahedralStereoForm::NotStereo, TetrahedralStereoForm::Undetermined, Some(TetrahedralStereoForm::NotStereo), TetrahedralStereoForm::Undetermined, false)]
    #[case::negative_negative(TetrahedralStereoForm::NotStereo, TetrahedralStereoForm::NotStereo, Some(TetrahedralStereoForm::NotStereo), TetrahedralStereoForm::NotStereo, true)]
    #[case::negative_positive(TetrahedralStereoForm::NotStereo, TetrahedralStereoForm::Stereo, None, TetrahedralStereoForm::Undetermined, false)]
    #[case::positive_open(TetrahedralStereoForm::Stereo, TetrahedralStereoForm::Undetermined, Some(TetrahedralStereoForm::Stereo), TetrahedralStereoForm::Undetermined, false)]
    #[case::positive_negative(TetrahedralStereoForm::Stereo, TetrahedralStereoForm::NotStereo, None, TetrahedralStereoForm::Undetermined, false)]
    #[case::positive_positive(TetrahedralStereoForm::Stereo, TetrahedralStereoForm::Stereo, Some(TetrahedralStereoForm::Stereo), TetrahedralStereoForm::Stereo, true)]
    fn test_tetrahedral_stereo_form_lattice(
        #[case] left: TetrahedralStereoForm,
        #[case] right: TetrahedralStereoForm,
        #[case] expected_meet: Option<TetrahedralStereoForm>,
        #[case] expected_join: TetrahedralStereoForm,
        #[case] expected_matches: bool,
    ) {
        assert_eq!(left.is_compatible(&right), expected_meet.is_some());
        assert_eq!(left.meet(&right), expected_meet);
        assert_eq!(left.join(&right), Ok(expected_join));
        assert_eq!(left.matches(&right), expected_matches);
        assert_eq!(left.normalized_eq(&right), left == right);
    }

    #[rstest]
    #[case::negative(false, CisTransStereoForm::NotStereo)]
    #[case::positive(true, CisTransStereoForm::Stereo)]
    fn test_cis_trans_stereo_form_from(#[case] value: bool, #[case] expected: CisTransStereoForm) {
        assert_eq!(CisTransStereoForm::from(value), expected);
    }

    #[rstest]
    #[case::undetermined(CisTransStereoForm::Undetermined)]
    #[case::negative(CisTransStereoForm::NotStereo)]
    #[case::positive(CisTransStereoForm::Stereo)]
    fn test_cis_trans_stereo_form_normalize_identity(#[case] value: CisTransStereoForm) {
        assert_eq!(value.clone().normalize(), Ok(value));
    }

    #[rstest]
    #[case::undetermined(CisTransStereoForm::Undetermined, None)]
    #[case::negative(CisTransStereoForm::NotStereo, Some(false))]
    #[case::positive(CisTransStereoForm::Stereo, Some(true))]
    fn test_cis_trans_stereo_form_as_lit(
        #[case] value: CisTransStereoForm,
        #[case] expected: Option<bool>,
    ) {
        assert_eq!(value.as_lit(), expected);
        assert_eq!(value.is_ground(), expected.is_some());
        assert_eq!(value.is_undetermined(), expected.is_none());
        assert_eq!(value.is_stereo(), expected == Some(true));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::open_open(CisTransStereoForm::Undetermined, CisTransStereoForm::Undetermined, Some(CisTransStereoForm::Undetermined), CisTransStereoForm::Undetermined, true)]
    #[case::open_negative(CisTransStereoForm::Undetermined, CisTransStereoForm::NotStereo, Some(CisTransStereoForm::NotStereo), CisTransStereoForm::Undetermined, true)]
    #[case::open_positive(CisTransStereoForm::Undetermined, CisTransStereoForm::Stereo, Some(CisTransStereoForm::Stereo), CisTransStereoForm::Undetermined, true)]
    #[case::negative_open(CisTransStereoForm::NotStereo, CisTransStereoForm::Undetermined, Some(CisTransStereoForm::NotStereo), CisTransStereoForm::Undetermined, false)]
    #[case::negative_negative(CisTransStereoForm::NotStereo, CisTransStereoForm::NotStereo, Some(CisTransStereoForm::NotStereo), CisTransStereoForm::NotStereo, true)]
    #[case::negative_positive(CisTransStereoForm::NotStereo, CisTransStereoForm::Stereo, None, CisTransStereoForm::Undetermined, false)]
    #[case::positive_open(CisTransStereoForm::Stereo, CisTransStereoForm::Undetermined, Some(CisTransStereoForm::Stereo), CisTransStereoForm::Undetermined, false)]
    #[case::positive_negative(CisTransStereoForm::Stereo, CisTransStereoForm::NotStereo, None, CisTransStereoForm::Undetermined, false)]
    #[case::positive_positive(CisTransStereoForm::Stereo, CisTransStereoForm::Stereo, Some(CisTransStereoForm::Stereo), CisTransStereoForm::Stereo, true)]
    fn test_cis_trans_stereo_form_lattice(
        #[case] left: CisTransStereoForm,
        #[case] right: CisTransStereoForm,
        #[case] expected_meet: Option<CisTransStereoForm>,
        #[case] expected_join: CisTransStereoForm,
        #[case] expected_matches: bool,
    ) {
        assert_eq!(left.is_compatible(&right), expected_meet.is_some());
        assert_eq!(left.meet(&right), expected_meet);
        assert_eq!(left.join(&right), Ok(expected_join));
        assert_eq!(left.matches(&right), expected_matches);
        assert_eq!(left.normalized_eq(&right), left == right);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::lit(StereoCoset::Lit(2), Some(2))]
    #[case::undetermined(StereoCoset::Undetermined, None)]
    #[case::lit_set(StereoCoset::lit_set([1, 3]), None)]
    #[case::term(StereoCoset::term(StereoTerm::var("o")), None)]
    fn test_stereo_coset_as_lit(#[case] coset: StereoCoset, #[case] expected: Option<u32>) {
        assert_eq!(coset.as_lit(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::lit_identity(StereoCoset::Lit(1), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::swap_lit_even(StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0))), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::swap_lit_odd(StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(1))), StereoKind::Tetrahedral, StereoCoset::Lit(0))]
    #[case::mirror_chiral(StereoCoset::term(StereoTerm::mirror(StereoTerm::Lit(0))), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::mirror_achiral_noop(StereoCoset::term(StereoTerm::mirror(StereoTerm::Lit(0))), StereoKind::CisTrans, StereoCoset::Lit(0))]
    #[case::apply_lit(StereoCoset::term(StereoTerm::apply(StereoTerm::Lit(0), Permutation::from_image(&[1, 0, 2, 3]))), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::sp_swap_four(StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(1))), StereoKind::SquarePlanar, StereoCoset::Lit(2))]
    #[case::swap_var_chiral_to_mirror(StereoCoset::term(StereoTerm::swap(StereoTerm::var("o"))), StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::mirror(StereoTerm::var("o"))))]
    #[case::swap_var_achiral_stays(StereoCoset::term(StereoTerm::swap(StereoTerm::var("o"))), StereoKind::CisTrans, StereoCoset::term(StereoTerm::swap(StereoTerm::var("o"))))]
    #[case::multi_element_set_preserved(StereoCoset::lit_set([0, 1]), StereoKind::SquarePlanar, StereoCoset::lit_set([0, 1]))]
    #[case::singleton_set_to_lit(StereoCoset::lit_set([1]), StereoKind::Octahedral, StereoCoset::Lit(1))]
    fn test_canon_coset(#[case] coset: StereoCoset, #[case] kind: StereoKind, #[case] expected: StereoCoset) {
        assert_eq!(canon_coset(coset, kind), Ok(expected));
    }

    #[rstest]
    #[case::empty_set(StereoCoset::LitSet(BTreeSet::new()), StereoKind::SquarePlanar)]
    fn test_canon_coset_error(#[case] coset: StereoCoset, #[case] kind: StereoKind) {
        assert_eq!(canon_coset(coset, kind), Err(Contradiction));
    }

    #[rustfmt::skip]
    #[rstest]
    fn test_coset_normalized_eq_default(
        #[values(StereoCoset::Undetermined, StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::lit_set([1]), StereoCoset::lit_set([0, 1]), StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0))), StereoCoset::term(StereoTerm::var("x")), StereoCoset::LitSet(BTreeSet::new()), StereoCoset::term(StereoTerm::var_in("x", [])))] a: StereoCoset,
        #[values(StereoCoset::Undetermined, StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::lit_set([1]), StereoCoset::lit_set([0, 1]), StereoCoset::term(StereoTerm::swap(StereoTerm::Lit(0))), StereoCoset::term(StereoTerm::var("x")), StereoCoset::LitSet(BTreeSet::new()), StereoCoset::term(StereoTerm::var_in("x", [])))] b: StereoCoset,
        #[values(StereoKind::Tetrahedral, StereoKind::Octahedral)] kind: StereoKind,
    ) {
        assert_eq!(coset_normalized_eq(&a, &b, kind), canon_coset(a.clone(), kind) == canon_coset(b.clone(), kind));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::wildcard(StereoCoset::Undetermined, StereoCoset::Lit(1), StereoKind::Tetrahedral, Some(StereoCoset::Lit(1)))]
    #[case::lit_same(StereoCoset::Lit(1), StereoCoset::Lit(1), StereoKind::Tetrahedral, Some(StereoCoset::Lit(1)))]
    #[case::lit_disjoint(StereoCoset::Lit(0), StereoCoset::Lit(1), StereoKind::Tetrahedral, None)]
    #[case::set_intersect(StereoCoset::lit_set([1, 3]), StereoCoset::lit_set([3, 5]), StereoKind::Octahedral, Some(StereoCoset::Lit(3)))]
    #[case::term_equal(StereoCoset::term(StereoTerm::var("o")), StereoCoset::term(StereoTerm::var("o")), StereoKind::Tetrahedral, Some(StereoCoset::term(StereoTerm::var("o"))))]
    #[case::term_distinct(StereoCoset::term(StereoTerm::var("o")), StereoCoset::term(StereoTerm::var("p")), StereoKind::Tetrahedral, None)]
    fn test_coset_meet(#[case] a: StereoCoset, #[case] b: StereoCoset, #[case] kind: StereoKind, #[case] expected: Option<StereoCoset>) {
        assert_eq!(coset_meet(&a, &b, kind), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::wildcard(StereoCoset::Undetermined, StereoCoset::Lit(1), StereoKind::Tetrahedral, StereoCoset::Undetermined)]
    #[case::lit_same(StereoCoset::Lit(1), StereoCoset::Lit(1), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::lit_union(StereoCoset::Lit(0), StereoCoset::Lit(1), StereoKind::Tetrahedral, StereoCoset::lit_set([0, 1]))]
    #[case::set_union(StereoCoset::lit_set([1, 3]), StereoCoset::lit_set([3, 5]), StereoKind::Octahedral, StereoCoset::lit_set([1, 3, 5]))]
    fn test_coset_join(#[case] a: StereoCoset, #[case] b: StereoCoset, #[case] kind: StereoKind, #[case] expected: StereoCoset) {
        assert_eq!(coset_join(&a, &b, kind), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::lit(StereoCoset::Lit(0), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::singleton(StereoCoset::lit_set([0]), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::lit_set([1]))]
    #[case::term_literal(StereoCoset::term(StereoTerm::Lit(0)), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::Term(Box::new(StereoTerm::Apply(Box::new(StereoTerm::Lit(0)), Permutation::from_image(&[1, 0, 2, 3])))))]
    #[case::term_set(StereoCoset::term(StereoTerm::lit_set([0, 1])), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::Term(Box::new(StereoTerm::Apply(Box::new(StereoTerm::LitSet([0, 1].into())), Permutation::from_image(&[1, 0, 2, 3])))))]
    #[case::full_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [0, 1])), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::Term(Box::new(StereoTerm::Apply(Box::new(StereoTerm::Var(Box::new(("x".into(), Some([0, 1].into()))))), Permutation::from_image(&[1, 0, 2, 3])))))]
    #[case::empty_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [])), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral, StereoCoset::Term(Box::new(StereoTerm::Apply(Box::new(StereoTerm::Var(Box::new(("x".into(), Some([].into()))))), Permutation::from_image(&[1, 0, 2, 3])))))]
    #[case::nested(
        StereoCoset::term(StereoTerm::mirror(StereoTerm::mirror(StereoTerm::var("x")))),
        Permutation::from_image(&[1, 0, 2, 3]),
        StereoKind::Tetrahedral,
        StereoCoset::Term(Box::new(StereoTerm::Apply(
            Box::new(StereoTerm::Mirror(Box::new(StereoTerm::Mirror(Box::new(
                StereoTerm::Var(Box::new(("x".into(), None))),
            ))))),
            Permutation::from_image(&[1, 0, 2, 3]),
        ))),
    )]
    fn test_coset_apply_permutation(#[case] coset: StereoCoset, #[case] permutation: Permutation, #[case] kind: StereoKind, #[case] expected: StereoCoset) {
        assert_eq!(coset_apply_permutation(&coset, permutation, kind), Some(expected));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::tetrahedral(StereoCoset::Lit(1), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::cis_trans(StereoCoset::Lit(0), Permutation::identity(4), StereoKind::CisTrans)]
    #[case::axial(StereoCoset::Lit(1), Permutation::identity(4), StereoKind::Axial)]
    #[case::square_planar(StereoCoset::Lit(2), Permutation::identity(4), StereoKind::SquarePlanar)]
    #[case::trigonal_bipyramidal(StereoCoset::Lit(19), Permutation::identity(5), StereoKind::TrigonalBipyramidal)]
    #[case::octahedral(StereoCoset::Lit(29), Permutation::identity(6), StereoKind::Octahedral)]
    #[case::undetermined(StereoCoset::Undetermined, Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral)]
    #[case::empty_set(StereoCoset::lit_set([]), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral)]
    #[case::singleton(StereoCoset::lit_set([0]), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::set(StereoCoset::lit_set([0, 1]), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral)]
    #[case::term_literal(StereoCoset::term(StereoTerm::Lit(2)), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::term_set(StereoCoset::term(StereoTerm::lit_set([0, 2])), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::empty_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [])), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::full_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [0, 1])), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::singleton_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [0])), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::out_of_range_variable_domain(StereoCoset::term(StereoTerm::var_in("x", [2])), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::nested_mirror(StereoCoset::term(StereoTerm::mirror(StereoTerm::mirror(StereoTerm::var("x")))), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::nested_apply(StereoCoset::term(StereoTerm::swap(StereoTerm::apply(StereoTerm::var_in("x", [0, 1]), Permutation::identity(3)))), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::tetrahedral_kernel(StereoCoset::term(StereoTerm::mirror(StereoTerm::var_in("x", [0, 1]))), Permutation::from_image(&[1, 2, 0, 3]), StereoKind::Tetrahedral)]
    #[case::cis_trans_kernel(StereoCoset::term(StereoTerm::var("x")), Permutation::from_image(&[2, 3, 0, 1]), StereoKind::CisTrans)]
    fn test_coset_apply_permutation_identity(#[case] coset: StereoCoset, #[case] permutation: Permutation, #[case] kind: StereoKind) {
        assert_eq!(
            coset_apply_permutation(&coset, permutation, kind),
            Some(coset),
        );
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral)]
    #[case::cis_trans(StereoKind::CisTrans)]
    #[case::axial(StereoKind::Axial)]
    #[case::square_planar(StereoKind::SquarePlanar)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal)]
    #[case::octahedral(StereoKind::Octahedral)]
    fn test_coset_apply_permutation_algebra(#[case] kind: StereoKind) {
        let actions = PermutationGroup::symmetric(kind.degree())
            .elements()
            .iter()
            .copied()
            .filter(|action| kind.class_key().space().allows(*action))
            .collect::<Vec<_>>();
        let mut values = vec![
            StereoCoset::Undetermined,
            StereoCoset::lit_set([]),
            StereoCoset::lit_set([0]),
            StereoCoset::lit_set([0, kind.count() as u32 - 1]),
            StereoCoset::lit_set(0..kind.count() as u32),
        ];
        values.extend((0..kind.count() as u32).map(StereoCoset::Lit));
        for value in &values {
            for &action in &actions {
                let image = coset_apply_permutation(value, action, kind).unwrap();
                assert_eq!(
                    coset_apply_permutation(&image, action.inverse(), kind),
                    Some(value.clone()),
                );
                assert_eq!(
                    StereoConfigurationForm::kinded(kind, image.clone()),
                    StereoConfigurationForm::kinded(kind, value.clone())
                        .apply(action)
                        .unwrap(),
                );
                for &partner in actions.iter().take(8) {
                    assert_eq!(
                        coset_apply_permutation(&image, partner, kind),
                        coset_apply_permutation(value, action.compose(partner), kind),
                    );
                }
            }
        }
    }

    #[rstest]
    #[case::variable(StereoTerm::var_in("x", [0]))]
    #[case::literal(StereoTerm::Lit(0))]
    #[case::nested(StereoTerm::mirror(StereoTerm::mirror(StereoTerm::var("x"))))]
    fn test_coset_apply_permutation_symbolic(
        #[case] term: StereoTerm,
        #[values(
            StereoKind::Tetrahedral,
            StereoKind::CisTrans,
            StereoKind::Axial,
            StereoKind::SquarePlanar,
            StereoKind::TrigonalBipyramidal,
            StereoKind::Octahedral
        )]
        kind: StereoKind,
    ) {
        let action = kind.involution();
        let source = StereoCoset::term(term.clone());
        let image = coset_apply_permutation(&source, action, kind).unwrap();
        assert_eq!(
            image,
            StereoCoset::Term(Box::new(StereoTerm::Apply(Box::new(term.clone()), action))),
        );
        let restored = coset_apply_permutation(&image, action.inverse(), kind).unwrap();
        assert_eq!(
            restored,
            StereoCoset::Term(Box::new(StereoTerm::Apply(
                Box::new(StereoTerm::Apply(Box::new(term), action)),
                action.inverse(),
            ))),
        );
        assert_eq!(
            coset_apply_permutation(&source, action.compose(action.inverse()), kind),
            Some(source.clone()),
        );
        assert_eq!(canon_coset(restored, kind), canon_coset(source, kind));
    }

    #[rstest]
    #[case::tetrahedral(StereoKind::Tetrahedral)]
    #[case::cis_trans(StereoKind::CisTrans)]
    #[case::axial(StereoKind::Axial)]
    #[case::square_planar(StereoKind::SquarePlanar)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal)]
    #[case::octahedral(StereoKind::Octahedral)]
    fn test_coset_apply_permutation_normalized(#[case] kind: StereoKind) {
        let values = [
            StereoCoset::Undetermined,
            StereoCoset::Lit(0),
            StereoCoset::lit_set([0]),
            StereoCoset::lit_set([0, kind.count() as u32 - 1]),
            StereoCoset::term(StereoTerm::var("x")),
            StereoCoset::term(StereoTerm::var_in("x", 0..kind.count() as u32)),
            StereoCoset::term(StereoTerm::mirror(StereoTerm::swap(StereoTerm::var("x")))),
            StereoCoset::term(StereoTerm::apply(StereoTerm::Lit(0), kind.involution())),
        ]
        .into_iter()
        .map(|value| {
            StereoConfigurationForm::kinded(kind, value)
                .normalize()
                .unwrap()
        })
        .collect::<Vec<_>>();
        for &action in PermutationGroup::symmetric(kind.degree()).elements() {
            if !kind.class_key().space().allows(action) {
                continue;
            }
            for source in &values {
                for mirror in [false, true] {
                    let expected = if mirror {
                        source.mirror().unwrap().reframe_by(&action).unwrap()
                    } else {
                        source.clone().reframe_by(&action).unwrap()
                    };
                    let configuration_action = if mirror {
                        kind.mirror_permutation().compose(action)
                    } else {
                        action
                    };
                    let actual = StereoConfigurationForm::kinded(
                        kind,
                        coset_apply_permutation(
                            source.coset().unwrap(),
                            configuration_action,
                            kind,
                        )
                        .unwrap(),
                    );
                    assert!(actual.normalized_eq(&expected));
                    for target in &values {
                        assert_eq!(actual.normalized_eq(target), expected.normalized_eq(target),);
                    }
                }
            }
        }
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::literal(StereoCoset::Lit(2), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::set(StereoCoset::lit_set([0, 2]), Permutation::identity(4), StereoKind::Tetrahedral)]
    #[case::literal_action(StereoCoset::Lit(2), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral)]
    #[case::set_action(StereoCoset::lit_set([0, 2]), Permutation::from_image(&[1, 0, 2, 3]), StereoKind::Tetrahedral)]
    #[case::wrong_degree_literal(StereoCoset::Lit(0), Permutation::identity(3), StereoKind::Tetrahedral)]
    #[case::wrong_degree_set(StereoCoset::lit_set([0]), Permutation::identity(3), StereoKind::Tetrahedral)]
    #[case::wrong_degree_empty_set(StereoCoset::lit_set([]), Permutation::identity(3), StereoKind::Tetrahedral)]
    #[case::wrong_degree_undetermined(StereoCoset::Undetermined, Permutation::identity(3), StereoKind::Tetrahedral)]
    #[case::wrong_degree_term(StereoCoset::term(StereoTerm::var("x")), Permutation::identity(3), StereoKind::Tetrahedral)]
    #[case::outside_parent_literal(StereoCoset::Lit(0), Permutation::from_image(&[1, 2, 0, 3]), StereoKind::CisTrans)]
    #[case::outside_parent_set(StereoCoset::lit_set([0]), Permutation::from_image(&[1, 2, 0, 3]), StereoKind::CisTrans)]
    #[case::outside_parent_empty_set(StereoCoset::lit_set([]), Permutation::from_image(&[1, 2, 0, 3]), StereoKind::CisTrans)]
    #[case::outside_parent_undetermined(StereoCoset::Undetermined, Permutation::from_image(&[1, 2, 0, 3]), StereoKind::CisTrans)]
    #[case::outside_parent_term(StereoCoset::term(StereoTerm::var("x")), Permutation::from_image(&[1, 2, 0, 3]), StereoKind::CisTrans)]
    fn test_coset_apply_permutation_error(#[case] coset: StereoCoset, #[case] permutation: Permutation, #[case] kind: StereoKind) {
        assert_eq!(
            coset_apply_permutation(&coset, permutation, kind),
            None,
        );
    }

    #[rstest]
    #[case::identity(StereoKind::Tetrahedral, 0, Permutation::identity(4), 0)]
    #[case::involution(StereoKind::Tetrahedral, 0, StereoKind::Tetrahedral.involution(), 1)]
    #[case::involution_back(StereoKind::Tetrahedral, 1, StereoKind::Tetrahedral.involution(), 0)]
    fn test_stereo_kind_act(
        #[case] kind: StereoKind,
        #[case] index: u32,
        #[case] permutation: Permutation,
        #[case] expected: u32,
    ) {
        assert_eq!(kind.act(index, permutation), Some(expected));
    }

    #[rstest]
    #[case::coset_out_of_range(StereoKind::Tetrahedral, 2, Permutation::identity(4))]
    #[case::outside_parent_group(StereoKind::CisTrans, 0, Permutation::from_image(&[1, 2, 0, 3]))]
    #[case::wrong_degree(StereoKind::Tetrahedral, 0, Permutation::identity(3))]
    fn test_stereo_kind_act_error(
        #[case] kind: StereoKind,
        #[case] index: u32,
        #[case] permutation: Permutation,
    ) {
        assert_eq!(kind.act(index, permutation), None);
    }

    #[rstest]
    #[case::kinded(
        StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32),
        Permutation::from_image(&[1, 0, 2, 3]),
        Some(StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32)),
    )]
    #[case::undetermined(
        StereoConfigurationForm::Undetermined,
        Permutation::identity(3),
        Some(StereoConfigurationForm::Undetermined)
    )]
    #[case::outside_parent_group(
        StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32),
        Permutation::from_image(&[1, 2, 0, 3]),
        None,
    )]
    #[case::kinded_undetermined_outside_parent_group(
        StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Undetermined),
        Permutation::from_image(&[1, 2, 0, 3]),
        None,
    )]
    fn test_stereo_configuration_form_reframe_by(
        #[case] input: StereoConfigurationForm,
        #[case] action: Permutation,
        #[case] expected: Option<StereoConfigurationForm>,
    ) {
        assert_eq!(input.reframe_by(&action), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::ligand_symmetry(
        StereoAtomConstraintForm::LigandSymmetry(LigandSymmetryForm {
            permutation: OrientedLigandPermutation { permutation: LigandPermutation(Permutation::from_image(&[0, 2, 1, 3])), orientation: Orientation::Improper },
            invariant: BooleanForm::Lit(true),
        }),
        Permutation::from_image(&[1, 0, 2, 3]),
        StereoAtomConstraintForm::LigandSymmetry(LigandSymmetryForm {
            permutation: OrientedLigandPermutation { permutation: LigandPermutation(Permutation::from_image(&[2, 1, 0, 3])), orientation: Orientation::Improper },
            invariant: BooleanForm::Lit(true),
        }),
    )]
    #[case::topicity(
        StereoAtomConstraintForm::Topicity(TopicityForm {
            pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
            relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
        }),
        Permutation::from_image(&[1, 0, 2, 3]),
        StereoAtomConstraintForm::Topicity(TopicityForm {
            pair: StereoLigandPair::new(StereoLigandPosition(1), StereoLigandPosition(2)),
            relation: TopicityRelationForm::Lit(Topicity::Diastereotopic),
        }),
    )]
    #[case::stereogenicity(
        StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Prostereogenic)),
        Permutation::identity(3),
        StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Prostereogenic)),
    )]
    fn test_stereo_atom_constraint_form_reframe_by(
        #[case] input: StereoAtomConstraintForm,
        #[case] action: Permutation,
        #[case] expected: StereoAtomConstraintForm,
    ) {
        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::permutation_degree(StereoAtomConstraintForm::LigandSymmetry(LigandSymmetryForm { permutation: OrientedLigandPermutation { permutation: LigandPermutation(Permutation::identity(4)), orientation: Orientation::Proper }, invariant: BooleanForm::Lit(true) }))]
    #[case::topicity_position(StereoAtomConstraintForm::Topicity(TopicityForm {
        pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(3)),
        relation: TopicityRelationForm::Lit(Topicity::Homotopic),
    }))]
    fn test_stereo_atom_constraint_form_reframe_by_error(
        #[case] input: StereoAtomConstraintForm,
    ) {
        let action = Permutation::identity(3);
        assert_eq!(input.reframe_by(&action), None);
    }

    #[rstest]
    #[case::within_endpoint(
        Permutation::from_image(&[1, 0, 2, 3]),
        Some(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
            Stereogenicity::Stereogenic,
        ))),
    )]
    #[case::across_endpoints(
        Permutation::from_image(&[1, 2, 0, 3]),
        None,
    )]
    fn test_stereo_bond_constraint_frame_transport_domain(
        #[case] action: Permutation,
        #[case] expected: Option<StereoBondConstraintForm>,
    ) {
        assert_eq!(
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            ))
            .reframe_by(&action),
            expected,
        );
    }

    #[rstest]
    #[case::undetermined(
        StereoCoset::Undetermined,
        StereoKind::Tetrahedral,
        Permutation::identity(4),
        StereoCoset::Undetermined
    )]
    #[case::lit_identity(
        StereoCoset::Lit(0),
        StereoKind::Tetrahedral,
        Permutation::identity(4),
        StereoCoset::Lit(0)
    )]
    #[case::lit_involution(StereoCoset::Lit(0), StereoKind::Tetrahedral, StereoKind::Tetrahedral.involution(), StereoCoset::Lit(1))]
    #[case::lit_set(StereoCoset::lit_set([0]), StereoKind::Tetrahedral, StereoKind::Tetrahedral.involution(), StereoCoset::lit_set([1]))]
    #[case::term_layers(
        StereoCoset::term(StereoTerm::var("x")),
        StereoKind::Tetrahedral,
        Permutation::identity(4),
        StereoCoset::term(StereoTerm::apply(StereoTerm::var("x"), Permutation::identity(4)))
    )]
    fn test_stereo_coset_apply(
        #[case] coset: StereoCoset,
        #[case] kind: StereoKind,
        #[case] permutation: Permutation,
        #[case] expected: StereoCoset,
    ) {
        assert_eq!(coset.apply(kind, permutation), Some(expected));
    }

    #[rstest]
    #[case::undetermined(
        StereoCoset::Undetermined,
        StereoKind::Tetrahedral,
        StereoCoset::Undetermined
    )]
    #[case::tetrahedral_0(StereoCoset::Lit(0), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::tetrahedral_1(StereoCoset::Lit(1), StereoKind::Tetrahedral, StereoCoset::Lit(0))]
    #[case::cis_trans(StereoCoset::Lit(0), StereoKind::CisTrans, StereoCoset::Lit(1))]
    #[case::term_layers(
        StereoCoset::term(StereoTerm::var("x")),
        StereoKind::Tetrahedral,
        StereoCoset::term(StereoTerm::swap(StereoTerm::var("x")))
    )]
    fn test_stereo_coset_swap(
        #[case] coset: StereoCoset,
        #[case] kind: StereoKind,
        #[case] expected: StereoCoset,
    ) {
        assert_eq!(coset.swap(kind), Some(expected));
    }

    #[rstest]
    #[case::undetermined(
        StereoCoset::Undetermined,
        StereoKind::Tetrahedral,
        StereoCoset::Undetermined
    )]
    #[case::chiral(StereoCoset::Lit(0), StereoKind::Tetrahedral, StereoCoset::Lit(1))]
    #[case::achiral_noop(StereoCoset::Lit(0), StereoKind::CisTrans, StereoCoset::Lit(0))]
    #[case::term_layers(
        StereoCoset::term(StereoTerm::var("x")),
        StereoKind::Tetrahedral,
        StereoCoset::term(StereoTerm::mirror(StereoTerm::var("x")))
    )]
    fn test_stereo_coset_mirror(
        #[case] coset: StereoCoset,
        #[case] kind: StereoKind,
        #[case] expected: StereoCoset,
    ) {
        assert_eq!(coset.mirror(kind), Some(expected));
    }

    #[rstest]
    #[case::undetermined(
        StereoConfigurationForm::Undetermined,
        Permutation::identity(4),
        StereoConfigurationForm::Undetermined
    )]
    #[case::kinded(StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)), StereoKind::Tetrahedral.involution(), StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)))]
    fn test_stereo_configuration_form_apply(
        #[case] config: StereoConfigurationForm,
        #[case] permutation: Permutation,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(config.apply(permutation), Some(expected));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::wrong_degree_literal(StereoKind::Tetrahedral, StereoCoset::Lit(0), Permutation::identity(3))]
    #[case::wrong_degree_set(StereoKind::Tetrahedral, StereoCoset::lit_set([0, 1]), Permutation::identity(3))]
    #[case::wrong_degree_symbolic(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var("x")), Permutation::identity(3))]
    #[case::wrong_degree_undetermined(StereoKind::Tetrahedral, StereoCoset::Undetermined, Permutation::identity(3))]
    #[case::disallowed_literal(StereoKind::CisTrans, StereoCoset::Lit(0), Permutation::from_image(&[1, 2, 0, 3]))]
    #[case::disallowed_set(StereoKind::CisTrans, StereoCoset::lit_set([0, 1]), Permutation::from_image(&[1, 2, 0, 3]))]
    #[case::disallowed_symbolic(StereoKind::CisTrans, StereoCoset::term(StereoTerm::var("x")), Permutation::from_image(&[1, 2, 0, 3]))]
    #[case::disallowed_undetermined(StereoKind::CisTrans, StereoCoset::Undetermined, Permutation::from_image(&[1, 2, 0, 3]))]
    fn test_stereo_configuration_form_apply_error(
        #[case] kind: StereoKind,
        #[case] coset: StereoCoset,
        #[case] permutation: Permutation,
    ) {
        let configuration = StereoConfigurationForm::Kinded(kind, coset);
        assert_eq!(configuration.apply(permutation), None);
    }

    #[rstest]
    #[case::undetermined(
        StereoConfigurationForm::Undetermined,
        StereoConfigurationForm::Undetermined
    )]
    #[case::kinded(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1))
    )]
    fn test_stereo_configuration_form_swap(
        #[case] config: StereoConfigurationForm,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(config.swap(), Some(expected));
    }

    #[rstest]
    #[case::undetermined(
        StereoConfigurationForm::Undetermined,
        StereoConfigurationForm::Undetermined
    )]
    #[case::chiral(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1))
    )]
    #[case::achiral_noop(
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Lit(0))
    )]
    fn test_stereo_configuration_form_mirror(
        #[case] config: StereoConfigurationForm,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(config.mirror(), Some(expected));
    }

    #[rstest]
    #[case::other_undetermined_keeps_self(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        StereoConfigurationForm::Undetermined,
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1))
    )]
    #[case::same_kind_undetermined_coset_keeps_coset(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1))
    )]
    #[case::same_kind_determined_coset_overrides(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0))
    )]
    #[case::different_kind_overrides(
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Undetermined),
        StereoConfigurationForm::Kinded(StereoKind::CisTrans, StereoCoset::Undetermined)
    )]
    #[case::self_undetermined_takes_other(
        StereoConfigurationForm::Undetermined,
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined),
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Undetermined)
    )]
    fn test_stereo_configuration_form_update(
        #[case] base: StereoConfigurationForm,
        #[case] other: StereoConfigurationForm,
        #[case] expected: StereoConfigurationForm,
    ) {
        assert_eq!(base.update(&other), expected);
    }

    /// A `Modified` span holds two configurations against one ligand frame, so one action carries
    /// both. Integrity guarantees the sides share a kind, hence a parent group, hence one candidate
    /// set.
    #[rstest]
    fn test_stereo_atom_spans_reframe() {
        let frame: Vec<StereoLigand> = [2, 1, 3, 4]
            .into_iter()
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .collect();
        let spans = StereoAtomSpans::new(vec![(
            AtomId(0),
            frame.clone(),
            EntitySpan::Modified {
                lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
            },
        )]);

        let original = StereoAtomSpans::new(spans.clone().into_entries());
        let source = spans.clone();
        assert!(Arc::ptr_eq(&spans.0, &source.0));
        let (reframed, actions) = spans.tracked_reframe().expect("the forms are satisfiable");
        let action = actions
            .action(StereoAtomId(0))
            .expect("the dense action covers the stereo atom");

        assert_eq!(
            reframed.ligands(StereoAtomId(0)),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect::<Vec<_>>(),
        );
        // The same action carried both sides: neither was reframed independently.
        assert_eq!(
            reframed.attributes(StereoAtomId(0)),
            &EntitySpan::Modified {
                lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32)
                    .reframe_by(action)
                    .expect("a parent-group action"),
                rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32)
                    .reframe_by(action)
                    .expect("a parent-group action"),
            },
        );
        assert_eq!(source.clone().reframe(), Ok(reframed.clone()));
        assert_eq!(source.clone().reframe_by(&actions), Some(reframed));
        assert_eq!(source, original);
    }

    #[rstest]
    fn test_stereo_atom_spans_normalize(#[values(false, true)] shared: bool) {
        let entries = vec![(
            AtomId(0),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            EntitySpan::Modified {
                lhs: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::lit_set([1])),
                rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
            },
        )];
        let spans = StereoAtomSpans::new(entries.clone());
        let retained = shared.then(|| spans.clone());

        let normalized = spans.normalize().expect("the forms are satisfiable");

        assert_eq!(
            normalized,
            StereoAtomSpans::new(vec![(
                AtomId(0),
                [1, 2, 3, 4]
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                EntitySpan::Unchanged(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32)),
            )]),
        );
        assert_eq!(retained, shared.then(|| StereoAtomSpans::new(entries)));
    }

    #[rstest]
    fn test_stereo_atom_spans_reframe_identity() {
        let spans = StereoAtomSpans::new(vec![(
            AtomId(0),
            [4, 2, 3, 1]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            EntitySpan::Modified {
                lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
            },
        )]);
        let once = spans.reframe().expect("the forms are satisfiable");
        let twice = once.clone().reframe().expect("the forms are satisfiable");
        assert_eq!(twice, once);
    }

    /// One side declining takes the whole span: a single action serves both, so there is no partial
    /// result to keep. Here the rhs asserts a coset outside its kind's coset space.
    #[rstest]
    fn test_stereo_atom_spans_reframe_error() {
        let spans = StereoAtomSpans::new(vec![(
            AtomId(0),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            EntitySpan::Modified {
                lhs: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                rhs: StereoAtomForm::new(StereoKind::Tetrahedral, 5u32),
            },
        )]);
        assert_eq!(spans.reframe(), Err(Contradiction));
    }

    /// The ligands are an `Ordered` factor, so the supplied frame is the stored frame and no
    /// fixture surgery is needed to obtain an unselected one.
    #[rstest]
    fn test_stereo_atoms_reframe() {
        let atoms = StereoAtoms::new(vec![(
            AtomId(0),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            ],
            StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        )]);

        let reframed = atoms.reframe().expect("the form is satisfiable");

        assert_eq!(
            reframed.ligands(StereoAtomId(0)),
            [
                StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ],
        );
        assert_eq!(reframed.site(StereoAtomId(0)), AtomId(0));
    }

    #[rstest]
    fn test_stereo_atoms_reframe_identity() {
        let atoms = StereoAtoms::new(vec![(
            AtomId(0),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            ],
            StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
        )]);
        let once = atoms.reframe().expect("the form is satisfiable");
        let twice = once.clone().reframe().expect("the form is satisfiable");
        assert_eq!(twice, once);
    }

    #[rstest]
    fn test_stereo_atoms_tracked_reframe() {
        let atoms = StereoAtoms::new(vec![(
            AtomId(0),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            ],
            StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        )]);

        let (reframed, actions) = atoms
            .clone()
            .tracked_reframe()
            .expect("the form is satisfiable");

        let action = actions
            .action(StereoAtomId(0))
            .expect("the dense action covers the stereo atom");
        assert_eq!(action, &Permutation::from_image(&[3, 2, 1, 0]));
        assert_eq!(atoms.reframe_by(&actions), Some(reframed));
    }

    #[rstest]
    fn test_stereo_atoms_normalize() {
        let atoms = StereoAtoms::new(vec![(
            AtomId(0),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::lit_set([1])),
        )]);

        let normalized = atoms.normalize().expect("the form is satisfiable");

        assert_eq!(
            normalized.attributes(StereoAtomId(0)),
            &StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
        );
    }

    #[rstest]
    fn test_stereo_atoms_framed_eq_distinct_frames() {
        let frame = [2, 1, 3, 4]
            .into_iter()
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .collect::<Vec<_>>();
        let presentation = Permutation::from_image(&[1, 0, 3, 2]);
        let form = StereoAtomForm::new(StereoKind::Tetrahedral, 1u32);
        let stored = StereoAtoms::new(vec![(AtomId(0), frame.clone(), form.clone())]);
        let restated = StereoAtoms::new(vec![(
            AtomId(0),
            presentation.act(&frame),
            form.reframe_by(&presentation)
                .expect("a parent-group action"),
        )]);

        assert!(stored.framed_eq(&restated));

        let other_coset = StereoAtoms::new(vec![(
            AtomId(0),
            frame,
            StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        )]);
        assert!(!stored.framed_eq(&other_coset));
    }

    /// A cis/trans span keeps each endpoint's ligands in its own block, so the partitioned parent
    /// group sorts within blocks; one action still carries both sides.
    #[rstest]
    fn test_stereo_bond_spans_reframe() {
        let frame: Vec<StereoLigand> = [5, 3, 4, 2]
            .into_iter()
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .collect();
        let spans = StereoBondSpans::new(vec![(
            BondId(0),
            frame,
            EntitySpan::Modified {
                lhs: StereoBondForm::new(StereoKind::CisTrans, 0u32),
                rhs: StereoBondForm::new(StereoKind::CisTrans, 1u32),
            },
        )]);

        let original = StereoBondSpans::new(spans.clone().into_entries());
        let source = spans.clone();
        assert!(Arc::ptr_eq(&spans.0, &source.0));
        let (reframed, actions) = spans.tracked_reframe().expect("the forms are satisfiable");
        let action = actions
            .action(StereoBondId(0))
            .expect("the dense action covers the stereo bond");

        assert_eq!(
            reframed.ligands(StereoBondId(0)),
            [2, 4, 3, 5]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect::<Vec<_>>(),
        );
        assert_eq!(
            reframed.attributes(StereoBondId(0)),
            &EntitySpan::Modified {
                lhs: StereoBondForm::new(StereoKind::CisTrans, 0u32)
                    .reframe_by(action)
                    .expect("a parent-group action"),
                rhs: StereoBondForm::new(StereoKind::CisTrans, 1u32)
                    .reframe_by(action)
                    .expect("a parent-group action"),
            },
        );
        assert_eq!(source.clone().reframe(), Ok(reframed.clone()));
        assert_eq!(source.clone().reframe_by(&actions), Some(reframed));
        assert_eq!(source, original);
    }

    #[rstest]
    fn test_stereo_bond_spans_normalize(#[values(false, true)] shared: bool) {
        let entries = vec![(
            BondId(0),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            EntitySpan::Modified {
                lhs: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::lit_set([1])),
                rhs: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
            },
        )];
        let spans = StereoBondSpans::new(entries.clone());
        let retained = shared.then(|| spans.clone());

        let normalized = spans.normalize().expect("the forms are satisfiable");

        assert_eq!(
            normalized,
            StereoBondSpans::new(vec![(
                BondId(0),
                [1, 2, 3, 4]
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                EntitySpan::Unchanged(StereoBondForm::new(StereoKind::CisTrans, 1_u32)),
            )]),
        );
        assert_eq!(retained, shared.then(|| StereoBondSpans::new(entries)));
    }

    #[rstest]
    fn test_stereo_bond_spans_reframe_identity() {
        let spans = StereoBondSpans::new(vec![(
            BondId(0),
            [4, 2, 5, 3]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            EntitySpan::Modified {
                lhs: StereoBondForm::new(StereoKind::CisTrans, 0u32),
                rhs: StereoBondForm::new(StereoKind::CisTrans, 1u32),
            },
        )]);
        let once = spans.reframe().expect("the forms are satisfiable");
        let twice = once.clone().reframe().expect("the forms are satisfiable");
        assert_eq!(twice, once);
    }

    /// A cis/trans frame keeps each endpoint's two ligands in its own block, so the partitioned
    /// parent group sorts within blocks and orders the blocks rather than sorting outright.
    #[rstest]
    fn test_stereo_bonds_reframe() {
        let bonds = StereoBonds::new(vec![(
            BondId(0),
            vec![
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            ],
            StereoBondForm::new(StereoKind::CisTrans, 0u32),
        )]);

        let reframed = bonds.reframe().expect("the form is satisfiable");

        assert_eq!(
            reframed.ligands(StereoBondId(0)),
            [
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
            ],
        );
        assert_eq!(reframed.site(StereoBondId(0)), BondId(0));
    }

    #[rstest]
    fn test_stereo_bonds_reframe_identity() {
        let bonds = StereoBonds::new(vec![(
            BondId(0),
            vec![
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            ],
            StereoBondForm::new(StereoKind::CisTrans, 1u32),
        )]);
        let once = bonds.reframe().expect("the form is satisfiable");
        let twice = once.clone().reframe().expect("the form is satisfiable");
        assert_eq!(twice, once);
    }

    #[rstest]
    fn test_stereo_bonds_tracked_reframe() {
        let bonds = StereoBonds::new(vec![(
            BondId(0),
            vec![
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            ],
            StereoBondForm::new(StereoKind::CisTrans, 0u32),
        )]);

        let (reframed, actions) = bonds
            .clone()
            .tracked_reframe()
            .expect("the form is satisfiable");

        let action = actions
            .action(StereoBondId(0))
            .expect("the dense action covers the stereo bond");
        assert_eq!(action, &Permutation::from_image(&[3, 2, 1, 0]));
        assert_eq!(bonds.reframe_by(&actions), Some(reframed));
    }

    #[rstest]
    fn test_stereo_bonds_normalize() {
        let bonds = StereoBonds::new(vec![(
            BondId(0),
            [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            StereoBondForm::new(StereoKind::CisTrans, StereoCoset::lit_set([1])),
        )]);

        let normalized = bonds.normalize().expect("the form is satisfiable");

        assert_eq!(
            normalized.attributes(StereoBondId(0)),
            &StereoBondForm::new(StereoKind::CisTrans, 1_u32),
        );
    }

    #[rstest]
    fn test_stereo_bonds_framed_eq_distinct_frames() {
        let frame = [2, 4, 3, 5]
            .into_iter()
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .collect::<Vec<_>>();
        let presentation = Permutation::from_image(&[1, 0, 3, 2]);
        let form = StereoBondForm::new(StereoKind::CisTrans, 1u32);
        let stored = StereoBonds::new(vec![(BondId(0), frame.clone(), form.clone())]);
        let restated = StereoBonds::new(vec![(
            BondId(0),
            presentation.act(&frame),
            form.reframe_by(&presentation)
                .expect("a parent-group action"),
        )]);

        assert!(stored.framed_eq(&restated));

        let other_coset = StereoBonds::new(vec![(
            BondId(0),
            frame,
            StereoBondForm::new(StereoKind::CisTrans, 0u32),
        )]);
        assert!(!stored.framed_eq(&other_coset));
    }

    #[rstest]
    #[case::no_virtual_ligands(
        vec![
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        ],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(2),
        true,
    )]
    #[case::virtual_on_other_atom_ignored(
        vec![
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
        ],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_lit_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(2),
        true,
    )]
    #[case::implicit_h_lit_zero(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_lit_two(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::Lit(2),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_lit_negative(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::Lit(-1),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_singleton_set_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::lit_set([1]),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_singleton_set_zero(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::lit_set([0]),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_empty_set(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::lit_set([]),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_set_with_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::lit_set([0, 1]),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_set_without_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::lit_set([0, 2]),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_range_from_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::RangeFrom(1),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_range_from_two(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::RangeFrom(2),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_range_to_two(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::RangeTo(2),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_range_to_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::RangeTo(1),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_undetermined(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::Undetermined,
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_arith_folds_to_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::arith_expr(ArithExpr::Sum(vec![ArithExpr::Lit(1), ArithExpr::Lit(0)])),
        NumForm::Lit(0),
        true,
    )]
    #[case::implicit_h_arith_folds_to_two(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::arith_expr(ArithExpr::Sum(vec![ArithExpr::Lit(1), ArithExpr::Lit(1)])),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_pred_unsatisfiable(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::pred_expr(PredExpr::Rel(ArithExpr::Lit(0), RelOp::Eq, ArithExpr::Lit(1))),
        NumForm::Lit(0),
        false,
    )]
    #[case::implicit_h_pred_tautology(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
        AtomId(0),
        NumForm::pred_expr(PredExpr::Rel(ArithExpr::Lit(1), RelOp::Eq, ArithExpr::Lit(1))),
        NumForm::Lit(0),
        true,
    )]
    #[case::lone_pair_lit_one(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::LonePair)],
        AtomId(0),
        NumForm::Lit(2),
        NumForm::Lit(1),
        true,
    )]
    #[case::lone_pair_lit_zero(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::LonePair)],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(0),
        false,
    )]
    #[case::lone_pair_lit_two(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::LonePair)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(2),
        false,
    )]
    #[case::lone_pair_undetermined(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::LonePair)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Undetermined,
        true,
    )]
    #[case::both_h_and_lp_compatible(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(1),
        true,
    )]
    #[case::both_h_and_lp_one_incompatible(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        ],
        AtomId(0),
        NumForm::Undetermined,
        NumForm::Lit(0),
        false,
    )]
    #[case::both_h_and_lp_open(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Undetermined,
        true,
    )]
    #[case::virtual_alone_backed_by_h(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::Virtual)],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(0),
        true,
    )]
    #[case::virtual_alone_backed_by_lp(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::Virtual)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(1),
        true,
    )]
    #[case::virtual_alone_backed_by_both(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::Virtual)],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(1),
        true,
    )]
    #[case::virtual_alone_both_incompatible(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::Virtual)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Lit(2),
        false,
    )]
    #[case::virtual_alone_one_open(
        vec![StereoLigand::new(AtomId(0), StereoLigandKind::Virtual)],
        AtomId(0),
        NumForm::Lit(0),
        NumForm::Undetermined,
        true,
    )]
    #[case::virtual_with_h_compatible(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(1),
        true,
    )]
    #[case::virtual_with_h_lp_incompatible(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(0),
        false,
    )]
    #[case::virtual_with_h_lp_open(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Undetermined,
        true,
    )]
    #[case::virtual_with_lp_h_incompatible(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::Lit(2),
        NumForm::Lit(1),
        false,
    )]
    #[case::virtual_with_lp_h_open(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::lit_set([0, 1]),
        NumForm::Lit(1),
        true,
    )]
    #[case::all_three_virtual_kinds(
        vec![
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
        ],
        AtomId(0),
        NumForm::Lit(1),
        NumForm::Lit(1),
        false,
    )]
    fn test_check_stereo_virtual_ligands(
        #[case] ligands: Vec<StereoLigand>,
        #[case] atom: AtomId,
        #[case] implicit_hydrogens: NumForm,
        #[case] lone_pairs: NumForm,
        #[case] expected: bool,
    ) {
        assert_eq!(
            check_stereo_virtual_ligands(&ligands, atom, &implicit_hydrogens, &lone_pairs),
            expected,
        );
    }
}
