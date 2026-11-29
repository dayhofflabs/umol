//! Molecule graph IR.

use std::collections::{HashMap, HashSet};
use std::hash::Hash;
use std::sync::Arc;
use std::{iter, mem};

pub use build::MoleculeBuilder;
pub use editor::MoleculeEditor;
pub use fragment::{Fragment, Port, PortArg};
pub use integrity::MoleculeIntegrityError;
pub use pushout::MoleculePushoutCorrespondence;
pub use spec::{AtomArg, MoleculeSpec, MoleculeSpecTerm};
use strum::EnumCount;
pub use symmetry::{GraphSymmetry, GraphSymmetryConfig};
pub use transact::{RollbackMethod, TrackedTransaction, Transaction, TransactionError};
use umol_graph_core::{
    Compaction, Correspondence, EdgeId, Graph, GraphCompaction, GraphCorrespondence, GraphError,
    IdRange, NodeId, UnionFind,
};

use super::aromatic::{reframe_aromatic_systems_with, AromaticSystemForm, AromaticSystems};
use super::atom::AtomForm;
use super::bond::BondForm;
use super::compact::MoleculeCompaction;
use super::constraint::{
    Constraint, ConstraintFrameActionMap, Constraints, MoleculeConstraint, RelationalConstraint,
};
use super::correspondence::MoleculeCorrespondence;
use super::dative::{reframe_dative_bonds_with, DativeBondForm, DativeBonds};
use super::edit::{AtomHandle, BondHandle, CascadedConstraints, Edits, RemovedAtom, RemovedBond};
use super::entity::{Entity, EntityKind};
use super::error::{Contradiction, MoleculeApplyError};
use super::frame::OverlaysFrameAction;
use super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::ligand::StereoLigand;
use super::multicenter::{reframe_multicenter_bonds_with, MulticenterBondForm, MulticenterBonds};
use super::noncovalent::{reframe_noncovalent_bonds_with, NoncovalentBondForm, NoncovalentBonds};
use super::remap::MoleculeRemapping;
use super::ring::{RingConfig, RingModel, RingSet};
use super::stereo::{
    reframe_stereo_atoms_with, reframe_stereo_bonds_with, StereoAtomForm, StereoAtoms,
    StereoBondForm, StereoBonds,
};
use super::traits::{FrameTransport, Lattice, Normalize, Reframe};
use super::view::{
    AromaticSystemEditorViewMut, AromaticSystemView, AromaticSystemViewMut, AromaticSystemViews,
    AtomEditorViewMut, AtomView, AtomViewMut, AtomViews, BondEditorViewMut, BondView, BondViewMut,
    BondViews, DativeBondEditorViewMut, DativeBondView, DativeBondViewMut, DativeBondViews,
    GraphView, MulticenterBondEditorViewMut, MulticenterBondView, MulticenterBondViewMut,
    MulticenterBondViews, NeighborView, NoncovalentBondEditorViewMut, NoncovalentBondView,
    NoncovalentBondViewMut, NoncovalentBondViews, PathView, RingViews, StereoAtomEditorViewMut,
    StereoAtomView, StereoAtomViewMut, StereoAtomViews, StereoBondEditorViewMut, StereoBondView,
    StereoBondViewMut, StereoBondViews,
};

mod apply;
mod build;
mod canonicalize;
mod editor;
mod fragment;
pub(crate) mod integrity;
mod pushout;
mod remap;
pub mod spec;
pub(crate) mod symmetry;
mod transact;

/// Molecule graph IR: atom-bond topology, overlays (typed hyperedges), and constraints.
///
/// Entity attributes and entity-level constraints are mutable through entity views.
/// Structural edits and molecule-level constraint changes go through `MoleculeEditor` via
/// [`Molecule::edit`], or [`Molecule::mutate`] for batches known to apply successfully.
///
/// Clones share storage until mutation.
///
/// # Semantic properties
///
/// Editing or transforming one clone leaves the other unchanged, including its
/// molecule-level constraints.
#[derive(Debug, Default, Clone, PartialEq, Eq, Hash)]
pub struct Molecule {
    graph: Graph,
    atoms: Arc<Vec<AtomForm>>,
    bonds: Arc<Vec<BondForm>>,
    dative_bonds: DativeBonds,
    aromatic_systems: AromaticSystems,
    multicenter_bonds: MulticenterBonds,
    noncovalent_bonds: NoncovalentBonds,
    stereo_atoms: StereoAtoms,
    stereo_bonds: StereoBonds,
    constraints: Arc<Constraints>,
}

/// Constructor input for [`Molecule::from_entries`].
#[derive(Debug, Default, Clone)]
pub struct MoleculeEntries {
    pub atoms: Vec<AtomForm>,
    pub bonds: Vec<(AtomId, AtomId, BondForm)>,
    pub dative: Vec<(Vec<AtomId>, AtomId, DativeBondForm)>,
    pub aromatic: Vec<(Vec<AtomId>, AromaticSystemForm)>,
    pub multicenter: Vec<(Vec<AtomId>, MulticenterBondForm)>,
    pub noncovalent: Vec<([AtomId; 2], NoncovalentBondForm)>,
    pub stereo_atoms: Vec<(AtomId, Vec<StereoLigand>, StereoAtomForm)>,
    pub stereo_bonds: Vec<(BondId, Vec<StereoLigand>, StereoBondForm)>,
    pub constraints: Constraints,
}

#[derive(Default)]
struct RemovedOverlayIds {
    dative_bonds: Vec<DativeBondId>,
    aromatic_systems: Vec<AromaticSystemId>,
    multicenter_bonds: Vec<MulticenterBondId>,
    noncovalent_bonds: Vec<NoncovalentBondId>,
    stereo_atoms: Vec<StereoAtomId>,
    stereo_bonds: Vec<StereoBondId>,
}

struct MutationGuard<'a> {
    molecule: &'a mut Molecule,
    complete: bool,
}

impl Drop for MutationGuard<'_> {
    fn drop(&mut self) {
        if !self.complete {
            *self.molecule = Molecule::new();
        }
    }
}

impl Molecule {
    /// Empty molecule: zero atoms, zero bonds, zero overlays, zero constraints.
    pub fn new() -> Self {
        Self::default()
    }

    /// Start an empty [`MoleculeBuilder`] for programmatic construction.
    /// Use [`Self::edit`] to start from an existing molecule.
    pub fn builder() -> MoleculeBuilder {
        MoleculeBuilder::new()
    }

    /// Full structural constructor from a flat [`MoleculeEntries`]: every entity-type field is
    /// supplied directly. The topology-only case fills just `atoms` and `bonds`; relations and
    /// molecule-level constraints go in the remaining fields.
    ///
    /// # Panics
    ///
    /// Panics if an entry references an unavailable entity or otherwise violates molecule
    /// representation integrity. Use [`Self::try_from_entries`] for untrusted input.
    pub fn from_entries(entries: MoleculeEntries) -> Self {
        Self::try_from_entries(entries)
            .unwrap_or_else(|error| panic!("invalid molecule entries: {error}"))
    }

    /// Checked form of [`Self::from_entries`]. Validates molecule representation integrity,
    /// including the fixed simple-relation semantics of every entity kind, but does not enforce
    /// chemistry or constraint satisfiability.
    pub fn try_from_entries(entries: MoleculeEntries) -> Result<Self, MoleculeIntegrityError> {
        integrity::check_entry_references(&entries)?;
        let MoleculeEntries {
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
        let node_count = atoms.len();
        let edges: Vec<[u32; 2]> = bonds
            .iter()
            .map(|(first, second, _)| [first.0, second.0])
            .collect();
        let bond_data: Vec<BondForm> = bonds.into_iter().map(|(_, _, d)| d).collect();
        let graph = Graph::try_new(node_count, &edges)
            .map_err(|error| map_bond_graph_error(error, &edges, 0))?;

        Self::try_from_arcs(
            graph,
            Arc::new(atoms),
            Arc::new(bond_data),
            DativeBonds::new(dative),
            AromaticSystems::new(aromatic),
            MulticenterBonds::new(multicenter),
            NoncovalentBonds::new(noncovalent),
            StereoAtoms::new(stereo_atoms),
            StereoBonds::new(stereo_bonds),
            Arc::new(constraints),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn try_from_arcs(
        graph: Graph,
        atoms: Arc<Vec<AtomForm>>,
        bonds: Arc<Vec<BondForm>>,
        dative_bonds: DativeBonds,
        aromatic_systems: AromaticSystems,
        multicenter_bonds: MulticenterBonds,
        noncovalent_bonds: NoncovalentBonds,
        stereo_atoms: StereoAtoms,
        stereo_bonds: StereoBonds,
        constraints: Arc<Constraints>,
    ) -> Result<Self, MoleculeIntegrityError> {
        let molecule = Self {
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
        };
        molecule.check_integrity()?;
        Ok(molecule)
    }

    /// AtomId/BondId-typed adapter exposing the pure-graph algorithms.
    pub fn graph(&self) -> GraphView<'_> {
        GraphView::new(&self.graph)
    }

    /// Raw underlying graph with `NodeId` / `EdgeId` types. Escape hatch
    /// for code that needs the graph-core API directly; use [`Self::graph`]
    /// for AtomId/BondId-typed access.
    pub fn raw_graph(&self) -> &Graph {
        &self.graph
    }

    /// Underlying dative-bond set.
    pub fn raw_dative_bonds(&self) -> &DativeBonds {
        &self.dative_bonds
    }

    /// Underlying aromatic-system set.
    pub fn raw_aromatic_systems(&self) -> &AromaticSystems {
        &self.aromatic_systems
    }

    /// Underlying multicenter-bond set.
    pub fn raw_multicenter_bonds(&self) -> &MulticenterBonds {
        &self.multicenter_bonds
    }

    /// Underlying noncovalent-bond set.
    pub fn raw_noncovalent_bonds(&self) -> &NoncovalentBonds {
        &self.noncovalent_bonds
    }

    /// Underlying stereo-atom set.
    pub fn raw_stereo_atoms(&self) -> &StereoAtoms {
        &self.stereo_atoms
    }

    /// Underlying stereo-bond set.
    pub fn raw_stereo_bonds(&self) -> &StereoBonds {
        &self.stereo_bonds
    }

    /// Complete framed equality under an entity-id remapping from `self` to `other`.
    ///
    /// Returns `false` when a component length differs from `self`'s entity count or the
    /// remapped molecule lies outside `other`'s framed-equality class.
    ///
    /// Under identity this is [`Reframe::framed_eq`]. Inverting the permutations reverses the
    /// comparison, and successive remappings compose. For molecules whose canonicalizations
    /// succeed, `canonical_eq` holds exactly when some remapping makes this comparison true.
    pub fn framed_eq_under(&self, other: &Self, remapping: &MoleculeRemapping) -> bool {
        self.clone()
            .try_remap(remapping)
            .is_some_and(|remapped| remapped.framed_eq(other))
    }

    /// Neighbors of atom `id`, ordered by ascending neighbor atom id.
    pub fn neighbors(&self, id: AtomId) -> impl ExactSizeIterator<Item = NeighborView<'_>> {
        self.graph
            .neighbors(NodeId::from(id))
            .iter()
            .map(move |n| NeighborView::new(AtomId::from(n.node), BondId::from(n.edge), self))
    }

    // Slices have to store node/edge ids, otherwise need owned vectors.
    pub fn atoms(&self) -> AtomViews<'_> {
        AtomViews::new(self, &self.atoms)
    }

    /// View of the atom with `id`.
    ///
    /// Panics if `id` is not an atom in this molecule. Use
    /// `self.atoms().get(id)` for checked lookup.
    pub fn atom(&self, id: AtomId) -> AtomView<'_> {
        self.atoms()
            .get(id)
            .expect("atom id must refer to an atom in this molecule")
    }

    pub fn bonds(&self) -> BondViews<'_> {
        BondViews::new(self, &self.bonds)
    }

    /// View of the bond with `id`.
    ///
    /// Panics if `id` is not a bond in this molecule. Use
    /// `self.bonds().get(id)` for checked lookup.
    pub fn bond(&self, id: BondId) -> BondView<'_> {
        self.bonds()
            .get(id)
            .expect("bond id must refer to a bond in this molecule")
    }

    pub fn dative_bonds(&self) -> DativeBondViews<'_> {
        DativeBondViews::new(self)
    }

    /// View of the dative bond with `id`.
    ///
    /// Panics if `id` is not a dative bond in this molecule. Use
    /// `self.dative_bonds().get(id)` for checked lookup.
    pub fn dative_bond(&self, id: DativeBondId) -> DativeBondView<'_> {
        self.dative_bonds()
            .get(id)
            .expect("dative bond id must refer to a dative bond in this molecule")
    }

    pub fn aromatic_systems(&self) -> AromaticSystemViews<'_> {
        AromaticSystemViews::new(self)
    }

    /// View of the aromatic system with `id`.
    ///
    /// Panics if `id` is not an aromatic system in this molecule. Use
    /// `self.aromatic_systems().get(id)` for checked lookup.
    pub fn aromatic_system(&self, id: AromaticSystemId) -> AromaticSystemView<'_> {
        self.aromatic_systems()
            .get(id)
            .expect("aromatic system id must refer to an aromatic system in this molecule")
    }

    pub fn multicenter_bonds(&self) -> MulticenterBondViews<'_> {
        MulticenterBondViews::new(self)
    }

    /// View of the multicenter bond with `id`.
    ///
    /// Panics if `id` is not a multicenter bond in this molecule. Use
    /// `self.multicenter_bonds().get(id)` for checked lookup.
    pub fn multicenter_bond(&self, id: MulticenterBondId) -> MulticenterBondView<'_> {
        self.multicenter_bonds()
            .get(id)
            .expect("multicenter bond id must refer to a multicenter bond in this molecule")
    }

    pub fn noncovalent_bonds(&self) -> NoncovalentBondViews<'_> {
        NoncovalentBondViews::new(self)
    }

    /// View of the noncovalent bond with `id`.
    ///
    /// Panics if `id` is not a noncovalent bond in this molecule. Use
    /// `self.noncovalent_bonds().get(id)` for checked lookup.
    pub fn noncovalent_bond(&self, id: NoncovalentBondId) -> NoncovalentBondView<'_> {
        self.noncovalent_bonds()
            .get(id)
            .expect("noncovalent bond id must refer to a noncovalent bond in this molecule")
    }

    pub fn stereo_atoms(&self) -> StereoAtomViews<'_> {
        StereoAtomViews::new(self)
    }

    /// View of the stereo atom with `id`.
    ///
    /// Panics if `id` is not a stereo atom in this molecule. Use
    /// `self.stereo_atoms().get(id)` for checked lookup.
    pub fn stereo_atom(&self, id: StereoAtomId) -> StereoAtomView<'_> {
        self.stereo_atoms()
            .get(id)
            .expect("stereo atom id must refer to a stereo atom in this molecule")
    }

    pub fn stereo_bonds(&self) -> StereoBondViews<'_> {
        StereoBondViews::new(self)
    }

    /// View of the stereo bond with `id`.
    ///
    /// Panics if `id` is not a stereo bond in this molecule. Use
    /// `self.stereo_bonds().get(id)` for checked lookup.
    pub fn stereo_bond(&self, id: StereoBondId) -> StereoBondView<'_> {
        self.stereo_bonds()
            .get(id)
            .expect("stereo bond id must refer to a stereo bond in this molecule")
    }

    /// The subgraph induced by `atoms` (deduplicated, host order preserved), as an injective
    /// sub→host [`MoleculeCorrespondence`]: sub entity `i` maps to its host id. `extract` / `edits`
    /// materialize it. A bond/overlay is included iff all its participants are in `atoms`.
    pub fn induced_subgraph(&self, atoms: &[AtomId]) -> MoleculeCorrespondence {
        let mut host_atoms: Vec<AtomId> = Vec::with_capacity(atoms.len());
        let mut atom_set: HashSet<AtomId> = HashSet::with_capacity(atoms.len());
        for &a in atoms {
            if atom_set.insert(a) {
                host_atoms.push(a);
            }
        }

        let host_bonds: Vec<BondId> = self
            .bonds()
            .iter()
            .filter(|b| {
                let [a, b_end] = b.atom_ids();
                atom_set.contains(&a) && atom_set.contains(&b_end)
            })
            .map(|b| b.id())
            .collect();
        let host_dative_bonds: Vec<DativeBondId> = self
            .dative_bonds()
            .iter()
            .filter(|v| v.atom_ids().all(|a| atom_set.contains(&a)))
            .map(|v| v.id())
            .collect();
        let host_aromatic_systems: Vec<AromaticSystemId> = self
            .aromatic_systems()
            .iter()
            .filter(|v| v.atom_ids().all(|a| atom_set.contains(&a)))
            .map(|v| v.id())
            .collect();
        let host_multicenter_bonds: Vec<MulticenterBondId> = self
            .multicenter_bonds()
            .iter()
            .filter(|v| v.atom_ids().all(|a| atom_set.contains(&a)))
            .map(|v| v.id())
            .collect();
        let host_noncovalent_bonds: Vec<NoncovalentBondId> = self
            .noncovalent_bonds()
            .iter()
            .filter(|v| {
                let [a, b] = v.atom_ids();
                atom_set.contains(&a) && atom_set.contains(&b)
            })
            .map(|v| v.id())
            .collect();
        let host_stereo_atoms: Vec<StereoAtomId> = self
            .stereo_atoms()
            .iter()
            .filter(|v| v.atom_ids().all(|a| atom_set.contains(&a)))
            .map(|v| v.id())
            .collect();
        let host_stereo_bonds: Vec<StereoBondId> = self
            .stereo_bonds()
            .iter()
            .filter(|v| v.atom_ids().all(|a| atom_set.contains(&a)))
            .map(|v| v.id())
            .collect();

        MoleculeCorrespondence::new(
            Correspondence::from_images(&host_atoms, self.atoms().count()),
            Correspondence::from_images(&host_bonds, self.bonds().count()),
            Correspondence::from_images(&host_dative_bonds, self.dative_bonds().count()),
            Correspondence::from_images(&host_aromatic_systems, self.aromatic_systems().count()),
            Correspondence::from_images(&host_multicenter_bonds, self.multicenter_bonds().count()),
            Correspondence::from_images(&host_noncovalent_bonds, self.noncovalent_bonds().count()),
            Correspondence::from_images(&host_stereo_atoms, self.stereo_atoms().count()),
            Correspondence::from_images(&host_stereo_bonds, self.stereo_bonds().count()),
        )
    }

    /// Materialize an induced-subgraph correspondence `sub` (over `self` as host) as a standalone
    /// molecule: drop every host atom/bond absent from `sub`. Host order preserved, gaps compacted;
    /// removals cascade to dependent overlays and molecule-level constraints.
    pub fn extract(&self, sub: &MoleculeCorrespondence) -> Molecule {
        self.tracked_extract(sub).0
    }

    /// Extract the same molecule as [`Self::extract`] together with its host-to-result compaction.
    ///
    /// The right-hand atom ids of `sub` select host atoms. Result ids follow host order, not
    /// the selection's left-hand numbering. The compaction covers all eight entity kinds,
    /// including cascaded removals; its source counts are those of this molecule.
    pub fn tracked_extract(&self, sub: &MoleculeCorrespondence) -> (Molecule, MoleculeCompaction) {
        let kept: HashSet<AtomId> = sub
            .atoms()
            .matched_pairs()
            .iter()
            .map(|&(_, host)| host)
            .collect();
        let remove_atoms: Vec<AtomId> = (0..self.atoms().count())
            .map(AtomId::from)
            .filter(|a| !kept.contains(a))
            .collect();
        let mut builder = self.clone().edit();
        let compaction = builder.tracked_remove_topology_cascading(&remove_atoms, &[]);
        (
            builder
                .finish()
                .expect("extraction preserves molecule integrity"),
            compaction,
        )
    }

    /// Edits transforming `self` into the extracted subgraph `sub`: one `RemoveTopologyCascading` over the
    /// host atoms/bonds not in `sub` (empty when `sub` covers the whole molecule).
    pub fn edits(&self, sub: &MoleculeCorrespondence) -> Edits {
        let kept: HashSet<AtomId> = sub
            .atoms()
            .matched_pairs()
            .iter()
            .map(|&(_, host)| host)
            .collect();
        let kept_bonds: HashSet<BondId> = sub
            .bonds()
            .matched_pairs()
            .iter()
            .map(|&(_, host)| host)
            .collect();
        let removed_atoms: Vec<AtomHandle> = (0..self.atoms().count())
            .map(AtomId::from)
            .filter(|a| !kept.contains(a))
            .map(AtomHandle::Id)
            .collect();
        let removed_bonds: Vec<BondHandle> = (0..self.bonds().count())
            .map(BondId::from)
            .filter(|b| !kept_bonds.contains(b))
            .map(BondHandle::Id)
            .collect();
        if removed_atoms.is_empty() && removed_bonds.is_empty() {
            return Edits::new();
        }
        let mut edits = Edits::new();
        edits.remove_topology_cascading(removed_atoms, removed_bonds);
        edits
    }

    /// Concreteness: all entities have ground inherent fields.
    pub fn is_concrete(&self) -> bool {
        self.atoms.iter().all(|atom| atom.is_concrete())
            && self.bonds.iter().all(|bond| bond.is_concrete())
            && self
                .dative_bonds
                .ids()
                .all(|id| self.dative_bonds.attributes(id).is_concrete())
            && self
                .aromatic_systems
                .ids()
                .all(|id| self.aromatic_systems.attributes(id).is_concrete())
            && self
                .multicenter_bonds
                .ids()
                .all(|id| self.multicenter_bonds.attributes(id).is_concrete())
            && self
                .noncovalent_bonds
                .ids()
                .all(|id| self.noncovalent_bonds.attributes(id).is_concrete())
            && self
                .stereo_atoms
                .ids()
                .all(|id| self.stereo_atoms.attributes(id).is_concrete())
            && self
                .stereo_bonds
                .ids()
                .all(|id| self.stereo_bonds.attributes(id).is_concrete())
    }

    /// Returns true if any stored entity has an undetermined principal field or component.
    ///
    /// The principal field is the element for atoms, the order for localized and dative bonds,
    /// the electron counts for aromatic systems and multicenter bonds, and the interaction kind
    /// for noncovalent bonds. For stereo atoms and bonds, either the kind or the coset can be
    /// undetermined. The scan stops at the first wildcard. An empty molecule returns false.
    pub fn has_wildcards(&self) -> bool {
        self.atoms.iter().any(AtomForm::is_wildcard)
            || self.bonds.iter().any(BondForm::is_wildcard)
            || self
                .dative_bonds
                .ids()
                .any(|id| self.dative_bonds.attributes(id).is_wildcard())
            || self
                .aromatic_systems
                .ids()
                .any(|id| self.aromatic_systems.attributes(id).is_wildcard())
            || self
                .multicenter_bonds
                .ids()
                .any(|id| self.multicenter_bonds.attributes(id).is_wildcard())
            || self
                .noncovalent_bonds
                .ids()
                .any(|id| self.noncovalent_bonds.attributes(id).is_wildcard())
            || self
                .stereo_atoms
                .ids()
                .any(|id| self.stereo_atoms.attributes(id).is_wildcard())
            || self
                .stereo_bonds
                .ids()
                .any(|id| self.stereo_bonds.attributes(id).is_wildcard())
    }

    /// Rings selected by `model` and computed using `config`.
    ///
    /// Each call enumerates an owned ring set while borrowing this molecule.
    /// Extract it with [`RingViews::into_ring_set`] and reuse it through
    /// [`RingViews::from_ring_set`] while covalent topology and ids are unchanged.
    pub fn rings(&self, model: RingModel, config: RingConfig) -> RingViews<'_> {
        RingViews::new(self, RingSet::enumerate(&self.graph, model, config))
    }

    /// View of simple-path predicates between `start` and `end` over localized bonds.
    ///
    /// Identical endpoints (`start == end`) are permitted and admit only the trivial
    /// 0-edge simple path.
    ///
    /// # Panics
    ///
    /// Panics if `start` or `end` is not an atom in this molecule.
    pub fn path(&self, start: AtomId, end: AtomId) -> PathView<'_> {
        assert!(
            self.atoms().contains(start),
            "start atom id must refer to an atom in this molecule",
        );
        assert!(
            self.atoms().contains(end),
            "end atom id must refer to an atom in this molecule",
        );
        PathView::new(self, start, end)
    }

    /// Borrow atom attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn atom_mut(&mut self, id: AtomId) -> AtomViewMut<'_> {
        let attributes = &mut Arc::make_mut(&mut self.atoms)[id.index()];
        AtomViewMut::new(id, attributes)
    }

    pub(crate) fn atom_view_mut(&mut self, id: AtomId) -> AtomEditorViewMut<'_> {
        let attributes = &mut Arc::make_mut(&mut self.atoms)[id.index()];
        AtomEditorViewMut::new(id, attributes)
    }

    /// Borrow bond attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn bond_mut(&mut self, id: BondId) -> BondViewMut<'_> {
        let [s, t] = self.graph.edge_endpoints(id.into());
        let atoms = [AtomId::from(s), AtomId::from(t)];
        let attributes = &mut Arc::make_mut(&mut self.bonds)[id.index()];
        BondViewMut::new(id, atoms, attributes)
    }

    pub(crate) fn bond_view_mut(&mut self, id: BondId) -> BondEditorViewMut<'_> {
        let [s, t] = self.graph.edge_endpoints(id.into());
        let atoms = [AtomId::from(s), AtomId::from(t)];
        let attributes = &mut Arc::make_mut(&mut self.bonds)[id.index()];
        BondEditorViewMut::new(id, atoms, attributes)
    }

    /// Borrow dative bond attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn dative_bond_mut(&mut self, id: DativeBondId) -> DativeBondViewMut<'_> {
        assert!(self.dative_bonds.contains(id), "invalid dative bond id");
        DativeBondViewMut::new(&mut self.dative_bonds, id)
    }

    pub(crate) fn dative_bond_view_mut(&mut self, id: DativeBondId) -> DativeBondEditorViewMut<'_> {
        assert!(self.dative_bonds.contains(id), "invalid dative bond id");
        DativeBondEditorViewMut::new(&mut self.dative_bonds, id)
    }

    /// Borrow aromatic system attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn aromatic_system_mut(&mut self, id: AromaticSystemId) -> AromaticSystemViewMut<'_> {
        assert!(
            self.aromatic_systems.contains(id),
            "invalid aromatic system id"
        );
        AromaticSystemViewMut::new(&mut self.aromatic_systems, id)
    }

    pub(crate) fn aromatic_system_view_mut(
        &mut self,
        id: AromaticSystemId,
    ) -> AromaticSystemEditorViewMut<'_> {
        assert!(
            self.aromatic_systems.contains(id),
            "invalid aromatic system id"
        );
        AromaticSystemEditorViewMut::new(&mut self.aromatic_systems, id)
    }

    /// Borrow multicenter bond attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn multicenter_bond_mut(&mut self, id: MulticenterBondId) -> MulticenterBondViewMut<'_> {
        assert!(
            self.multicenter_bonds.contains(id),
            "invalid multicenter bond id"
        );
        MulticenterBondViewMut::new(&mut self.multicenter_bonds, id)
    }

    pub(crate) fn multicenter_bond_view_mut(
        &mut self,
        id: MulticenterBondId,
    ) -> MulticenterBondEditorViewMut<'_> {
        assert!(
            self.multicenter_bonds.contains(id),
            "invalid multicenter bond id"
        );
        MulticenterBondEditorViewMut::new(&mut self.multicenter_bonds, id)
    }

    /// Borrow noncovalent bond attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn noncovalent_bond_mut(&mut self, id: NoncovalentBondId) -> NoncovalentBondViewMut<'_> {
        assert!(
            self.noncovalent_bonds.contains(id),
            "invalid noncovalent bond id"
        );
        NoncovalentBondViewMut::new(&mut self.noncovalent_bonds, id)
    }

    pub(crate) fn noncovalent_bond_view_mut(
        &mut self,
        id: NoncovalentBondId,
    ) -> NoncovalentBondEditorViewMut<'_> {
        assert!(
            self.noncovalent_bonds.contains(id),
            "invalid noncovalent bond id"
        );
        NoncovalentBondEditorViewMut::new(&mut self.noncovalent_bonds, id)
    }

    /// Borrow stereo atom attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn stereo_atom_mut(&mut self, id: StereoAtomId) -> StereoAtomViewMut<'_> {
        assert!(self.stereo_atoms.contains(id), "invalid stereo atom id");
        StereoAtomViewMut::new(&mut self.stereo_atoms, id)
    }

    pub(crate) fn stereo_atom_view_mut(&mut self, id: StereoAtomId) -> StereoAtomEditorViewMut<'_> {
        assert!(self.stereo_atoms.contains(id), "invalid stereo atom id");
        StereoAtomEditorViewMut::new(&mut self.stereo_atoms, id)
    }

    /// Borrow stereo bond attributes for mutation.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range.
    pub fn stereo_bond_mut(&mut self, id: StereoBondId) -> StereoBondViewMut<'_> {
        assert!(self.stereo_bonds.contains(id), "invalid stereo bond id");
        StereoBondViewMut::new(&mut self.stereo_bonds, id)
    }

    pub(crate) fn stereo_bond_view_mut(&mut self, id: StereoBondId) -> StereoBondEditorViewMut<'_> {
        assert!(self.stereo_bonds.contains(id), "invalid stereo bond id");
        StereoBondEditorViewMut::new(&mut self.stereo_bonds, id)
    }

    pub fn constraints(&self) -> &Constraints {
        &self.constraints
    }

    pub(crate) fn constraints_mut(&mut self) -> &mut Constraints {
        Arc::make_mut(&mut self.constraints)
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Number of entities of each kind, indexed by `EntityKind as usize`.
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

    /// True if the molecule-scope `Constraints` tree is non-empty.
    /// Per-entity constraint stores are not consulted.
    pub fn has_constraints(&self) -> bool {
        !self.constraints.is_empty()
    }

    pub fn has_dative_bonds(&self) -> bool {
        self.dative_bonds.count() > 0
    }

    pub fn has_aromatic_systems(&self) -> bool {
        self.aromatic_systems.count() > 0
    }

    pub fn has_multicenter_bonds(&self) -> bool {
        self.multicenter_bonds.count() > 0
    }

    pub fn has_noncovalent_bonds(&self) -> bool {
        self.noncovalent_bonds.count() > 0
    }

    pub fn has_stereo_atoms(&self) -> bool {
        self.stereo_atoms.count() > 0
    }

    pub fn has_stereo_bonds(&self) -> bool {
        self.stereo_bonds.count() > 0
    }

    /// Drain every entity's inline `constraints` store into `self.constraints`
    /// as `Constraint::Atom` / `Bond` / `DativeBond` / `AromaticSystem` /
    /// `MulticenterBond` / `NoncovalentBond` / `StereoAtom` / `StereoBond`
    /// entries. The order of inserted
    /// entries in `self.constraints` is unspecified.
    pub fn lift_constraints(mut self) -> Self {
        let atom_count = self.atoms().count();
        let bond_count = self.bonds().count();
        let dative_count = self.dative_bonds().count();
        let aromatic_count = self.aromatic_systems().count();
        let multicenter_count = self.multicenter_bonds().count();
        let noncovalent_count = self.noncovalent_bonds().count();
        let stereo_atom_count = self.stereo_atoms().count();
        let stereo_bond_count = self.stereo_bonds().count();

        let mut additions: Vec<Constraint> = Vec::new();
        for i in 0..atom_count {
            let id = AtomId::from(i);
            for c in self.atom_mut(id).attributes_mut().constraints.take() {
                additions.push(Constraint::Atom(id, c));
            }
        }
        for i in 0..bond_count {
            let id = BondId::from(i);
            for c in self.bond_mut(id).attributes_mut().constraints.take() {
                additions.push(Constraint::Bond(id, c));
            }
        }
        for i in 0..dative_count {
            let id = DativeBondId::from(i);
            for c in self.dative_bond_mut(id).attributes_mut().constraints.take() {
                additions.push(Constraint::DativeBond(id, c));
            }
        }
        for i in 0..aromatic_count {
            let id = AromaticSystemId::from(i);
            for c in self
                .aromatic_system_mut(id)
                .attributes_mut()
                .constraints
                .take()
            {
                additions.push(Constraint::AromaticSystem(id, c));
            }
        }
        for i in 0..multicenter_count {
            let id = MulticenterBondId::from(i);
            for c in self
                .multicenter_bond_mut(id)
                .attributes_mut()
                .constraints
                .take()
            {
                additions.push(Constraint::MulticenterBond(id, c));
            }
        }
        for i in 0..noncovalent_count {
            let id = NoncovalentBondId::from(i);
            for c in self
                .noncovalent_bond_mut(id)
                .attributes_mut()
                .constraints
                .take()
            {
                additions.push(Constraint::NoncovalentBond(id, c));
            }
        }
        for i in 0..stereo_atom_count {
            let id = StereoAtomId::from(i);
            let kind = self
                .stereo_atom_mut(id)
                .attributes_mut()
                .configuration
                .kind()
                .expect("molecule stereo atom has a concrete kind");
            for c in self.stereo_atom_mut(id).attributes_mut().constraints.take() {
                additions.push(Constraint::StereoAtom(id, kind, c));
            }
        }
        for i in 0..stereo_bond_count {
            let id = StereoBondId::from(i);
            let kind = self
                .stereo_bond_mut(id)
                .attributes_mut()
                .configuration
                .kind()
                .expect("molecule stereo bond has a concrete kind");
            for c in self.stereo_bond_mut(id).attributes_mut().constraints.take() {
                additions.push(Constraint::StereoBond(id, kind, c));
            }
        }
        self.extend_constraints(additions);
        self
    }

    /// Push every entity constraint from `self.constraints` into the targeted
    /// entity's inline `constraints` store, removing it from the molecule
    /// list. A leaf colliding with a stored entry of the same key, including
    /// one inlined earlier in the same pass, combines by meet; a meet to `⊥`
    /// is a contradiction. Combinator subtrees, `Relational`, and `Molecule`
    /// entries are left in place.
    pub fn inline_constraints(mut self) -> Result<Self, Contradiction> {
        for c in self.constraints_mut().take() {
            match c {
                Constraint::Atom(id, inner) => {
                    let mut entity = self.atom_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::Bond(id, inner) => {
                    let mut entity = self.bond_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::DativeBond(id, inner) => {
                    let mut entity = self.dative_bond_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::AromaticSystem(id, inner) => {
                    let mut entity = self.aromatic_system_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::MulticenterBond(id, inner) => {
                    let mut entity = self.multicenter_bond_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::NoncovalentBond(id, inner) => {
                    let mut entity = self.noncovalent_bond_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                // The carried kind is dropped here; kind/degree consistency
                // against the element is the C4 validator's job.
                Constraint::StereoAtom(id, _kind, inner) => {
                    let mut entity = self.stereo_atom_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                Constraint::StereoBond(id, _kind, inner) => {
                    let mut entity = self.stereo_bond_mut(id);
                    let store = &mut entity.attributes_mut().constraints;
                    let met = match store.get(inner.key()) {
                        Some(existing) => existing.meet(&inner).ok_or(Contradiction)?,
                        None => inner,
                    };
                    store.set(met);
                }
                c @ (Constraint::Relational(_)
                | Constraint::Molecule(_)
                | Constraint::And(_)
                | Constraint::Or(_)
                | Constraint::Not(_)) => self.constraints_mut().push(c),
            }
        }
        Ok(self)
    }

    pub(crate) fn add_atom(&mut self, attributes: AtomForm) -> AtomId {
        let id = self.graph.add_node();
        Arc::make_mut(&mut self.atoms).push(attributes);
        AtomId::from(id)
    }

    pub(crate) fn add_atoms(&mut self, atoms: Vec<AtomForm>) -> IdRange<AtomId> {
        self.add_topology(atoms, Vec::new()).0
    }

    pub(crate) fn add_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        attributes: BondForm,
    ) -> BondId {
        let id = self.graph.add_edge(first.into(), second.into());
        Arc::make_mut(&mut self.bonds).push(attributes);
        BondId::from(id)
    }

    pub(crate) fn add_bonds(&mut self, bonds: Vec<([AtomId; 2], BondForm)>) -> IdRange<BondId> {
        self.add_topology(Vec::new(), bonds).1
    }

    pub(crate) fn try_add_bonds(
        &mut self,
        bonds: Vec<([AtomId; 2], BondForm)>,
    ) -> Result<IdRange<BondId>, MoleculeIntegrityError> {
        let edges: Vec<_> = bonds
            .iter()
            .map(|(atoms, _)| atoms.map(NodeId::from))
            .collect();
        let bond_start = self.bonds.len();
        self.graph.try_extend(0, &edges).map_err(|error| {
            let raw_edges: Vec<[u32; 2]> = edges.iter().map(|&[a, b]| [a.0, b.0]).collect();
            map_bond_graph_error(error, &raw_edges, bond_start)
        })?;
        if !bonds.is_empty() {
            Arc::make_mut(&mut self.bonds)
                .extend(bonds.into_iter().map(|(_, attributes)| attributes));
        }
        Ok(IdRange::new(bond_start, self.bonds.len()))
    }

    pub(crate) fn add_topology(
        &mut self,
        atoms: Vec<AtomForm>,
        bonds: Vec<([AtomId; 2], BondForm)>,
    ) -> (IdRange<AtomId>, IdRange<BondId>) {
        let edges: Vec<_> = bonds
            .iter()
            .map(|(atoms, _)| atoms.map(NodeId::from))
            .collect();
        let atom_start = self.atoms.len();
        let bond_start = self.bonds.len();
        self.graph.extend(atoms.len(), &edges);
        if !atoms.is_empty() {
            Arc::make_mut(&mut self.atoms).extend(atoms);
        }
        if !bonds.is_empty() {
            Arc::make_mut(&mut self.bonds)
                .extend(bonds.into_iter().map(|(_, attributes)| attributes));
        }
        (
            IdRange::new(atom_start, self.atoms.len()),
            IdRange::new(bond_start, self.bonds.len()),
        )
    }

    pub(crate) fn add_dative_bond(
        &mut self,
        donors: &[AtomId],
        acceptor: AtomId,
        attributes: DativeBondForm,
    ) -> DativeBondId {
        self.dative_bonds.add(donors, acceptor, attributes)
    }

    pub(crate) fn add_dative_bonds(
        &mut self,
        entries: Vec<(&[AtomId], AtomId, DativeBondForm)>,
    ) -> IdRange<DativeBondId> {
        self.dative_bonds.extend(entries)
    }

    pub(crate) fn add_aromatic_system(
        &mut self,
        atoms: &[AtomId],
        attributes: AromaticSystemForm,
    ) -> AromaticSystemId {
        self.aromatic_systems.add(atoms, attributes)
    }

    pub(crate) fn add_aromatic_systems(
        &mut self,
        entries: Vec<(&[AtomId], AromaticSystemForm)>,
    ) -> IdRange<AromaticSystemId> {
        self.aromatic_systems.extend(entries)
    }

    pub(crate) fn add_multicenter_bond(
        &mut self,
        atoms: &[AtomId],
        attributes: MulticenterBondForm,
    ) -> MulticenterBondId {
        self.multicenter_bonds.add(atoms, attributes)
    }

    pub(crate) fn add_multicenter_bonds(
        &mut self,
        entries: Vec<(&[AtomId], MulticenterBondForm)>,
    ) -> IdRange<MulticenterBondId> {
        self.multicenter_bonds.extend(entries)
    }

    pub(crate) fn add_noncovalent_bond(
        &mut self,
        atoms: [AtomId; 2],
        attributes: NoncovalentBondForm,
    ) -> NoncovalentBondId {
        self.noncovalent_bonds.add(atoms, attributes)
    }

    pub(crate) fn add_noncovalent_bonds(
        &mut self,
        entries: Vec<([AtomId; 2], NoncovalentBondForm)>,
    ) -> IdRange<NoncovalentBondId> {
        self.noncovalent_bonds.extend(entries)
    }

    pub(crate) fn add_stereo_atom(
        &mut self,
        site: AtomId,
        ligands: &[StereoLigand],
        attributes: StereoAtomForm,
    ) -> StereoAtomId {
        self.stereo_atoms.add(site, ligands, attributes)
    }

    pub(crate) fn add_stereo_atoms(
        &mut self,
        entries: Vec<(AtomId, &[StereoLigand], StereoAtomForm)>,
    ) -> IdRange<StereoAtomId> {
        self.stereo_atoms.extend(entries)
    }

    pub(crate) fn add_stereo_bond(
        &mut self,
        site: BondId,
        ligands: &[StereoLigand],
        attributes: StereoBondForm,
    ) -> StereoBondId {
        self.stereo_bonds.add(site, ligands, attributes)
    }

    pub(crate) fn add_stereo_bonds(
        &mut self,
        entries: Vec<(BondId, &[StereoLigand], StereoBondForm)>,
    ) -> IdRange<StereoBondId> {
        self.stereo_bonds.extend(entries)
    }

    /// Remove exactly the supplied atoms and bonds, compacting their attributes.
    /// Overlays and constraints are unchanged.
    ///
    /// # Assumes
    ///
    /// Every retained bond has surviving endpoints.
    ///
    /// # Panics
    ///
    /// Panics if an atom or bond id is outside the current topology.
    pub(crate) fn remove_topology(&mut self, atoms: &[AtomId], bonds: &[BondId]) {
        self.tracked_remove_topology(atoms, bonds);
    }

    /// Remove topology and return its source-to-result compaction.
    /// Overlays and constraints are unchanged.
    ///
    /// # Assumes
    ///
    /// Every retained bond has surviving endpoints.
    ///
    /// # Panics
    ///
    /// Panics if an atom or bond id is outside the current topology.
    pub(crate) fn tracked_remove_topology(
        &mut self,
        atoms: &[AtomId],
        bonds: &[BondId],
    ) -> GraphCompaction {
        let nodes: Vec<_> = atoms.iter().copied().map(NodeId::from).collect();
        let edges: Vec<_> = bonds.iter().copied().map(EdgeId::from).collect();
        let compaction = self.graph.tracked_remove(nodes, edges);
        self.atoms = Arc::new(compaction.nodes().compact_vec(&self.atoms));
        self.bonds = Arc::new(compaction.edges().compact_vec(&self.bonds));
        compaction
    }

    fn assert_topology_ids(&self, atoms: &[AtomId], bonds: &[BondId]) {
        assert!(
            atoms.iter().all(|id| id.index() < self.atoms.len()),
            "atom id out of range"
        );
        assert!(
            bonds.iter().all(|id| id.index() < self.bonds.len()),
            "bond id out of range"
        );
    }

    // Bond ids are sorted by the caller.
    fn retained_bond_at_removed_atom(
        &self,
        atoms: &[AtomId],
        bonds: &[BondId],
    ) -> Option<(AtomId, BondId)> {
        atoms.iter().find_map(|&atom| {
            self.neighbors(atom)
                .map(|neighbor| neighbor.bond_id())
                .find(|bond| bonds.binary_search(bond).is_err())
                .map(|bond| (atom, bond))
        })
    }

    // Bond ids are sorted by the caller. Checks only references needed by transport.
    fn check_topology_removal(
        &self,
        atoms: &[AtomId],
        bonds: &[BondId],
    ) -> Result<(), TransactionError> {
        self.assert_topology_ids(atoms, bonds);
        let mut participants = self
            .dative_bonds()
            .iter()
            .flat_map(|view| view.atom_ids())
            .chain(
                self.aromatic_systems()
                    .iter()
                    .flat_map(|view| view.atom_ids()),
            )
            .chain(
                self.multicenter_bonds()
                    .iter()
                    .flat_map(|view| view.atom_ids()),
            )
            .chain(
                self.noncovalent_bonds()
                    .iter()
                    .flat_map(|view| view.atom_ids()),
            )
            .chain(self.stereo_atoms().iter().flat_map(|view| view.atom_ids()))
            .chain(
                self.stereo_bonds()
                    .iter()
                    .flat_map(|view| view.ligand_ids().iter().map(|ligand| ligand.atom_id)),
            );
        if let Some(atom) = participants.find(|id| id.index() >= self.atoms.len()) {
            return Err(TransactionError::InvalidReference {
                entity: Entity::Atom(atom),
            });
        }
        if let Some(bond) = self
            .stereo_bonds()
            .iter()
            .map(|view| view.site_id())
            .find(|id| id.index() >= self.bonds.len())
        {
            return Err(TransactionError::InvalidReference {
                entity: Entity::Bond(bond),
            });
        }
        if let Some((atom, bond)) = self.retained_bond_at_removed_atom(atoms, bonds) {
            return Err(TransactionError::DanglingReference {
                removed: Entity::Atom(atom),
                dependent: Entity::Bond(bond),
            });
        }
        for &atom in atoms {
            let dependent = self
                .dative_bonds
                .incident_ids(atom)
                .next()
                .map(Entity::DativeBond)
                .or_else(|| {
                    self.aromatic_systems
                        .incident_ids(atom)
                        .next()
                        .map(Entity::AromaticSystem)
                })
                .or_else(|| {
                    self.multicenter_bonds
                        .incident_ids(atom)
                        .next()
                        .map(Entity::MulticenterBond)
                })
                .or_else(|| {
                    self.noncovalent_bonds
                        .incident_ids(atom)
                        .next()
                        .map(Entity::NoncovalentBond)
                })
                .or_else(|| {
                    self.stereo_atoms
                        .incident_ids(atom)
                        .next()
                        .map(Entity::StereoAtom)
                })
                .or_else(|| {
                    self.stereo_bonds
                        .incident_to_atom_ids(atom)
                        .next()
                        .map(Entity::StereoBond)
                });
            if let Some(dependent) = dependent {
                return Err(TransactionError::DanglingReference {
                    removed: Entity::Atom(atom),
                    dependent,
                });
            }
        }
        for &bond in bonds {
            if let Some(id) = self.stereo_bonds.incident_to_bond_ids(bond).next() {
                return Err(TransactionError::DanglingReference {
                    removed: Entity::Bond(bond),
                    dependent: Entity::StereoBond(id),
                });
            }
        }
        Ok(())
    }

    fn select_topology_cascade(
        &self,
        atoms: &mut [AtomId],
        bonds: &mut Vec<BondId>,
    ) -> RemovedOverlayIds {
        self.assert_topology_ids(atoms, bonds);
        atoms.sort_unstable();
        for &atom in atoms.iter() {
            bonds.extend(self.neighbors(atom).map(|neighbor| neighbor.bond_id()));
        }
        bonds.sort_unstable();
        bonds.dedup();
        let removed_atom =
            |id: AtomId| id.index() >= self.atoms.len() || atoms.binary_search(&id).is_ok();
        let removed_bond =
            |id: BondId| id.index() >= self.bonds.len() || bonds.binary_search(&id).is_ok();
        RemovedOverlayIds {
            dative_bonds: self
                .dative_bonds()
                .iter()
                .filter(|view| view.atom_ids().any(removed_atom))
                .map(|view| view.id())
                .collect(),
            aromatic_systems: self
                .aromatic_systems()
                .iter()
                .filter(|view| view.atom_ids().any(removed_atom))
                .map(|view| view.id())
                .collect(),
            multicenter_bonds: self
                .multicenter_bonds()
                .iter()
                .filter(|view| view.atom_ids().any(removed_atom))
                .map(|view| view.id())
                .collect(),
            noncovalent_bonds: self
                .noncovalent_bonds()
                .iter()
                .filter(|view| view.atom_ids().into_iter().any(removed_atom))
                .map(|view| view.id())
                .collect(),
            stereo_atoms: self
                .stereo_atoms()
                .iter()
                .filter(|view| view.atom_ids().any(removed_atom))
                .map(|view| view.id())
                .collect(),
            stereo_bonds: self
                .stereo_bonds()
                .iter()
                .filter(|view| {
                    removed_bond(view.site_id())
                        || view
                            .ligand_ids()
                            .iter()
                            .any(|ligand| removed_atom(ligand.atom_id))
                })
                .map(|view| view.id())
                .collect(),
        }
    }

    // The caller has checked that every surviving stored reference has a surviving image.
    fn remove_selected_topology(
        &mut self,
        atoms: &[AtomId],
        bonds: &[BondId],
        overlays: RemovedOverlayIds,
    ) -> MoleculeCompaction {
        let dative_bonds = self.tracked_remove_dative_bonds(&overlays.dative_bonds);
        let aromatic_systems = self.tracked_remove_aromatic_systems(&overlays.aromatic_systems);
        let multicenter_bonds = self.tracked_remove_multicenter_bonds(&overlays.multicenter_bonds);
        let noncovalent_bonds = self.tracked_remove_noncovalent_bonds(&overlays.noncovalent_bonds);
        let stereo_atoms = self.tracked_remove_stereo_atoms(&overlays.stereo_atoms);
        let stereo_bonds = self.tracked_remove_stereo_bonds(&overlays.stereo_bonds);
        let graph = self.tracked_remove_topology(atoms, bonds);
        self.compact_dative_bond_topology_ids(&graph);
        self.compact_aromatic_system_topology_ids(&graph);
        self.compact_multicenter_bond_topology_ids(&graph);
        self.compact_noncovalent_bond_topology_ids(&graph);
        self.compact_stereo_atom_topology_ids(&graph);
        self.compact_stereo_bond_topology_ids(&graph);
        MoleculeCompaction::new(
            graph,
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
        )
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_dative_bonds(&mut self, ids: &[DativeBondId]) {
        self.dative_bonds.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_dative_bonds(
        &mut self,
        ids: &[DativeBondId],
    ) -> Compaction<DativeBondId> {
        self.dative_bonds.tracked_remove(ids)
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_aromatic_systems(&mut self, ids: &[AromaticSystemId]) {
        self.aromatic_systems.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_aromatic_systems(
        &mut self,
        ids: &[AromaticSystemId],
    ) -> Compaction<AromaticSystemId> {
        self.aromatic_systems.tracked_remove(ids)
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_multicenter_bonds(&mut self, ids: &[MulticenterBondId]) {
        self.multicenter_bonds.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_multicenter_bonds(
        &mut self,
        ids: &[MulticenterBondId],
    ) -> Compaction<MulticenterBondId> {
        self.multicenter_bonds.tracked_remove(ids)
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_noncovalent_bonds(&mut self, ids: &[NoncovalentBondId]) {
        self.noncovalent_bonds.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_noncovalent_bonds(
        &mut self,
        ids: &[NoncovalentBondId],
    ) -> Compaction<NoncovalentBondId> {
        self.noncovalent_bonds.tracked_remove(ids)
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_stereo_atoms(&mut self, ids: &[StereoAtomId]) {
        self.stereo_atoms.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_stereo_atoms(
        &mut self,
        ids: &[StereoAtomId],
    ) -> Compaction<StereoAtomId> {
        self.stereo_atoms.tracked_remove(ids)
    }

    /// Remove entries only from the owning set; constraints are unchanged.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn remove_stereo_bonds(&mut self, ids: &[StereoBondId]) {
        self.stereo_bonds.remove(ids);
    }

    /// Remove entries only from the owning set and return its compaction.
    ///
    /// # Panics
    ///
    /// Panics if an id is outside the current set.
    pub(crate) fn tracked_remove_stereo_bonds(
        &mut self,
        ids: &[StereoBondId],
    ) -> Compaction<StereoBondId> {
        self.stereo_bonds.tracked_remove(ids)
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_dative_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.dative_bonds.compact_topology_ids(topology);
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_aromatic_system_topology_ids(&mut self, topology: &GraphCompaction) {
        self.aromatic_systems.compact_topology_ids(topology);
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_multicenter_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.multicenter_bonds.compact_topology_ids(topology);
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_noncovalent_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.noncovalent_bonds.compact_topology_ids(topology);
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_stereo_atom_topology_ids(&mut self, topology: &GraphCompaction) {
        self.stereo_atoms.compact_topology_ids(topology);
    }

    /// Translate this store's references, preserving row ids, frames, and attributes.
    ///
    /// # Assumes
    ///
    /// Every stored reference is in the corresponding source domain and has a surviving image.
    pub(crate) fn compact_stereo_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.stereo_bonds.compact_topology_ids(topology);
    }

    pub(crate) fn push_constraint(&mut self, constraint: Constraint) {
        self.constraints_mut().push(constraint);
    }

    pub(crate) fn extend_constraints(&mut self, constraints: Vec<Constraint>) {
        self.constraints_mut().extend(constraints);
    }

    /// Remove a constraint at its stored position.
    ///
    /// # Panics
    ///
    /// Panics if the position is outside the current constraints.
    pub(crate) fn remove_constraint_at(&mut self, position: usize) -> Constraint {
        self.constraints_mut().remove_at(position)
    }

    pub(crate) fn compact_constraints(&mut self, compaction: &MoleculeCompaction) {
        let constraints = self.constraints_mut();
        *constraints = mem::take(constraints).compact(compaction);
    }

    pub(crate) fn tracked_compact_constraints(
        &mut self,
        compaction: &MoleculeCompaction,
    ) -> CascadedConstraints {
        let constraints = self.constraints_mut();
        let (compacted, update) = mem::take(constraints).tracked_compact(compaction);
        *constraints = compacted;
        update
    }

    /// Restore graph topology and atom/bond attributes from matching removal data.
    ///
    /// Surviving attributes retain their current values. Overlays and constraints are unchanged.
    /// Manipulated history does not panic; its resulting state is unspecified.
    pub(crate) fn restore_topology(
        &mut self,
        compaction: &GraphCompaction,
        mut atoms: Vec<RemovedAtom>,
        mut bonds: Vec<RemovedBond>,
    ) {
        if compaction.nodes().removed().is_empty() && compaction.edges().removed().is_empty() {
            return;
        }
        if self.atoms.len() != compaction.nodes().result_count()
            || self.bonds.len() != compaction.edges().result_count()
        {
            return;
        }
        let endpoints: Vec<_> = bonds
            .iter()
            .map(|removed| {
                (
                    EdgeId::from(removed.id),
                    removed.endpoints.map(NodeId::from),
                )
            })
            .collect();
        self.graph.restore(compaction, &endpoints);

        if !compaction.nodes().removed().is_empty() {
            atoms.sort_unstable_by_key(|entry| entry.id);
            let storage = Arc::make_mut(&mut self.atoms);
            let mut attributes = Vec::with_capacity(storage.len() + atoms.len());
            let mut survivors = mem::take(storage).into_iter();
            let mut removed = atoms.into_iter().peekable();
            for index in 0..compaction.nodes().source_count() {
                let Some(atom) = removed
                    .next_if(|entry| entry.id.index() == index)
                    .map(|entry| entry.attributes)
                    .or_else(|| survivors.next())
                else {
                    break;
                };
                attributes.push(atom);
            }
            *storage = attributes;
        }

        if !compaction.edges().removed().is_empty() {
            bonds.sort_unstable_by_key(|entry| entry.id);
            let storage = Arc::make_mut(&mut self.bonds);
            let mut attributes = Vec::with_capacity(storage.len() + bonds.len());
            let mut survivors = mem::take(storage).into_iter();
            let mut removed = bonds.into_iter().peekable();
            for index in 0..compaction.edges().source_count() {
                let Some(bond) = removed
                    .next_if(|entry| entry.id.index() == index)
                    .map(|entry| entry.attributes)
                    .or_else(|| survivors.next())
                else {
                    break;
                };
                attributes.push(bond);
            }
            *storage = attributes;
        }
    }

    /// Reinsert saved dative bonds at their original ids.
    pub(crate) fn restore_dative_bonds(
        &mut self,
        rows: &Compaction<DativeBondId>,
        removed: Vec<(DativeBondId, Vec<AtomId>, AtomId, DativeBondForm)>,
    ) {
        self.dative_bonds.restore(rows, removed);
    }

    /// Restore topology ids in surviving dative bonds.
    pub(crate) fn restore_dative_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.dative_bonds.restore_topology_ids(topology);
    }

    /// Reinsert saved aromatic systems at their original ids.
    pub(crate) fn restore_aromatic_systems(
        &mut self,
        rows: &Compaction<AromaticSystemId>,
        removed: Vec<(AromaticSystemId, Vec<AtomId>, AromaticSystemForm)>,
    ) {
        self.aromatic_systems.restore(rows, removed);
    }

    /// Restore topology ids in surviving aromatic systems.
    pub(crate) fn restore_aromatic_system_topology_ids(&mut self, topology: &GraphCompaction) {
        self.aromatic_systems.restore_topology_ids(topology);
    }

    /// Reinsert saved multicenter bonds at their original ids.
    pub(crate) fn restore_multicenter_bonds(
        &mut self,
        rows: &Compaction<MulticenterBondId>,
        removed: Vec<(MulticenterBondId, Vec<AtomId>, MulticenterBondForm)>,
    ) {
        self.multicenter_bonds.restore(rows, removed);
    }

    /// Restore topology ids in surviving multicenter bonds.
    pub(crate) fn restore_multicenter_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.multicenter_bonds.restore_topology_ids(topology);
    }

    /// Reinsert saved noncovalent bonds at their original ids.
    pub(crate) fn restore_noncovalent_bonds(
        &mut self,
        rows: &Compaction<NoncovalentBondId>,
        removed: Vec<(NoncovalentBondId, [AtomId; 2], NoncovalentBondForm)>,
    ) {
        self.noncovalent_bonds.restore(rows, removed);
    }

    /// Restore topology ids in surviving noncovalent bonds.
    pub(crate) fn restore_noncovalent_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.noncovalent_bonds.restore_topology_ids(topology);
    }

    /// Reinsert saved stereo atoms at their original ids.
    pub(crate) fn restore_stereo_atoms(
        &mut self,
        rows: &Compaction<StereoAtomId>,
        removed: Vec<(StereoAtomId, AtomId, Vec<StereoLigand>, StereoAtomForm)>,
    ) {
        self.stereo_atoms.restore(rows, removed);
    }

    /// Restore topology ids in surviving stereo atoms.
    pub(crate) fn restore_stereo_atom_topology_ids(&mut self, topology: &GraphCompaction) {
        self.stereo_atoms.restore_topology_ids(topology);
    }

    /// Reinsert saved stereo bonds at their original ids.
    pub(crate) fn restore_stereo_bonds(
        &mut self,
        rows: &Compaction<StereoBondId>,
        removed: Vec<(StereoBondId, BondId, Vec<StereoLigand>, StereoBondForm)>,
    ) {
        self.stereo_bonds.restore(rows, removed);
    }

    /// Restore topology ids in surviving stereo bonds.
    pub(crate) fn restore_stereo_bond_topology_ids(&mut self, topology: &GraphCompaction) {
        self.stereo_bonds.restore_topology_ids(topology);
    }

    /// Restore molecule constraints from their saved positions and values.
    pub(crate) fn restore_constraints(&mut self, changes: &CascadedConstraints) {
        self.constraints_mut().restore(changes);
    }

    /// Consume the molecule and move its storage into an editor.
    ///
    /// Direct changes and edit batches may be interleaved. Use MoleculeEditor::probe
    /// for checked read access and MoleculeEditor::finish to publish the result.
    /// Editing has no rollback guarantee; clone explicitly to retain an independent input.
    pub fn edit(self) -> MoleculeEditor {
        MoleculeEditor::from_parts(
            self.graph,
            self.atoms,
            self.bonds,
            self.dative_bonds,
            self.aromatic_systems,
            self.multicenter_bonds,
            self.noncovalent_bonds,
            self.stereo_atoms,
            self.stereo_bonds,
            self.constraints,
        )
    }

    /// Edit a working copy and install it after successful callback return and publication.
    ///
    /// Clones the receiver once and lends its editor to the callback without recording undo.
    /// After the callback returns Ok, checks molecule integrity and installs the result before
    /// returning the callback's value. The callback does not call MoleculeEditor::finish.
    ///
    /// # Errors
    ///
    /// Returns callback errors unchanged. Converts publication failure through
    /// MoleculeApplyError::Integrity and E.
    ///
    /// # Semantic properties
    ///
    /// Error or callback unwinding preserves the receiver under structural equality (`==`).
    /// Success establishes the same integrity contract as construction. Editor application
    /// errors retain their completed prefix without aborting the scope: the callback may catch
    /// an error, repair the working state, and return Ok for publication.
    pub fn edit_into<T, E>(
        &mut self,
        f: impl FnOnce(&mut MoleculeEditor) -> Result<T, E>,
    ) -> Result<T, E>
    where
        E: From<MoleculeApplyError>,
    {
        let mut editor = self.clone().edit();
        let value = f(&mut editor)?;
        *self = editor.finish().map_err(MoleculeApplyError::from)?;
        Ok(value)
    }

    /// Consume the molecule, apply an edit batch, and publish the checked result.
    ///
    /// # Errors
    ///
    /// Returns [`MoleculeApplyError::Transaction`] when an edit handle, precondition, or shape is
    /// invalid for the evolving draft. Returns [`MoleculeApplyError::Integrity`] when the modified
    /// draft cannot be published as a representation-integral molecule.
    ///
    /// # Semantic properties
    ///
    /// Success establishes the same integrity contract as construction. Failure drops the input
    /// and any applied changes. No molecule copy or undo journal is created for recovery.
    pub fn apply(self, edits: Edits) -> Result<Self, MoleculeApplyError> {
        let mut editor = self.edit();
        editor.apply(edits)?;
        Ok(editor.finish()?)
    }

    /// Apply a batch to a working copy and install the checked result in this molecule.
    ///
    /// Uses Self::edit_into with one receiver clone and no undo journal.
    ///
    /// # Errors
    ///
    /// Returns the same transaction or integrity error as Self::apply. The batch is consumed
    /// on either outcome.
    ///
    /// # Semantic properties
    ///
    /// Success installs the same molecule as consuming Self::apply on an equal input.
    /// Failure preserves the receiver under structural equality (`==`).
    pub fn apply_into(&mut self, edits: Edits) -> Result<(), MoleculeApplyError> {
        self.edit_into(|editor| editor.apply(edits))
    }

    /// Apply an edit batch directly to the borrowed molecule without recovery storage.
    ///
    /// The caller establishes that the batch applies to this molecule and preserves representation
    /// integrity. Per-edit checks and the final integrity check still run. Use [`Self::apply_into`]
    /// when rejection must return an error and preserve the original molecule.
    ///
    /// # Panics
    ///
    /// Panics if an edit cannot be applied or the result fails its integrity check. During unwinding,
    /// the receiver is replaced by an empty molecule; the original state is not restored.
    ///
    /// # Semantic properties
    ///
    /// Successful application agrees under structural equality (`==`) with [`Self::apply`] on an
    /// equal input. Empty batches leave the receiver unchanged. Retained clones remain independent.
    pub fn mutate(&mut self, edits: Edits) {
        if edits.is_empty() {
            return;
        }
        let mut guard = MutationGuard {
            molecule: self,
            complete: false,
        };
        {
            let mut state = apply::ApplicationState::new(guard.molecule);
            for edit in edits {
                guard
                    .molecule
                    .apply_edit(edit, &mut state)
                    .expect("edit batch applies to its input");
            }
        }
        guard
            .molecule
            .check_integrity()
            .expect("edit batch preserves molecule integrity");
        guard.complete = true;
    }

    /// Apply a batch and return the resulting molecule with its source-to-result correspondence.
    ///
    /// # Errors
    ///
    /// Returns the same transaction or integrity error as Self::apply, consuming the input
    /// on failure.
    ///
    /// # Semantic properties
    ///
    /// Discarding the correspondence gives the same molecule as the plain operation.
    pub fn tracked_apply(
        self,
        edits: Edits,
    ) -> Result<(Self, MoleculeCorrespondence), MoleculeApplyError> {
        let mut editor = self.edit();
        let correspondence = editor.tracked_apply(edits)?;
        Ok((editor.finish()?, correspondence))
    }

    /// Combine molecules by disjoint concatenation. Input order determines each entity kind's
    /// id ranges in the result: each input's entities follow all preceding inputs' entities of
    /// the same kind, preserving their order. No entities are identified or removed.
    pub fn combine_all<'a>(molecules: impl IntoIterator<Item = &'a Molecule>) -> Molecule {
        let molecules: Vec<&Molecule> = molecules.into_iter().collect();
        let atom_count = molecules.iter().map(|m| m.atoms().count()).sum();
        let bond_count = molecules.iter().map(|m| m.bonds().count()).sum();
        let dative_count = molecules.iter().map(|m| m.dative_bonds().count()).sum();
        let aromatic_count = molecules.iter().map(|m| m.aromatic_systems().count()).sum();
        let multicenter_count = molecules
            .iter()
            .map(|m| m.multicenter_bonds().count())
            .sum();
        let noncovalent_count = molecules
            .iter()
            .map(|m| m.noncovalent_bonds().count())
            .sum();
        let stereo_atom_count = molecules.iter().map(|m| m.stereo_atoms().count()).sum();
        let stereo_bond_count = molecules.iter().map(|m| m.stereo_bonds().count()).sum();

        let mut entries = MoleculeEntries {
            atoms: Vec::with_capacity(atom_count),
            bonds: Vec::with_capacity(bond_count),
            dative: Vec::with_capacity(dative_count),
            aromatic: Vec::with_capacity(aromatic_count),
            multicenter: Vec::with_capacity(multicenter_count),
            noncovalent: Vec::with_capacity(noncovalent_count),
            stereo_atoms: Vec::with_capacity(stereo_atom_count),
            stereo_bonds: Vec::with_capacity(stereo_bond_count),
            constraints: Constraints::new(),
        };
        let mut atom_offset = 0;
        let mut bond_offset = 0;
        let mut dative_offset = 0;
        let mut aromatic_offset = 0;
        let mut multicenter_offset = 0;
        let mut noncovalent_offset = 0;
        let mut stereo_atom_offset = 0;
        let mut stereo_bond_offset = 0;

        for molecule in molecules {
            let molecule_atom_count = molecule.atoms().count();
            let molecule_bond_count = molecule.bonds().count();
            let molecule_dative_count = molecule.dative_bonds().count();
            let molecule_aromatic_count = molecule.aromatic_systems().count();
            let molecule_multicenter_count = molecule.multicenter_bonds().count();
            let molecule_noncovalent_count = molecule.noncovalent_bonds().count();
            let molecule_stereo_atom_count = molecule.stereo_atoms().count();
            let molecule_stereo_bond_count = molecule.stereo_bonds().count();
            let shift_atom = |id: AtomId| AtomId(id.0 + atom_offset as u32);

            entries.atoms.extend(
                molecule
                    .atoms()
                    .iter()
                    .map(|atom| atom.attributes().clone()),
            );
            entries.bonds.extend(molecule.bonds().iter().map(|bond| {
                let [first, second] = bond.atom_ids();
                (
                    shift_atom(first),
                    shift_atom(second),
                    bond.attributes().clone(),
                )
            }));
            entries
                .dative
                .extend(molecule.dative_bonds().iter().map(|bond| {
                    (
                        bond.donors().map(|donor| shift_atom(donor.id())).collect(),
                        shift_atom(bond.acceptor_id()),
                        bond.attributes().clone(),
                    )
                }));
            entries
                .aromatic
                .extend(molecule.aromatic_systems().iter().map(|system| {
                    (
                        system.atom_ids().map(shift_atom).collect(),
                        system.attributes().clone(),
                    )
                }));
            entries
                .multicenter
                .extend(molecule.multicenter_bonds().iter().map(|bond| {
                    (
                        bond.atom_ids().map(shift_atom).collect(),
                        bond.attributes().clone(),
                    )
                }));
            entries
                .noncovalent
                .extend(molecule.noncovalent_bonds().iter().map(|bond| {
                    let [first, second] = bond.atom_ids();
                    (
                        [shift_atom(first), shift_atom(second)],
                        bond.attributes().clone(),
                    )
                }));
            for id in molecule.stereo_atoms.ids() {
                let site = shift_atom(molecule.stereo_atoms.site(id));
                let ligands = molecule
                    .stereo_atoms
                    .ligands(id)
                    .iter()
                    .map(|ligand| StereoLigand::new(shift_atom(ligand.atom_id), ligand.kind))
                    .collect();
                entries.stereo_atoms.push((
                    site,
                    ligands,
                    molecule.stereo_atoms.attributes(id).clone(),
                ));
            }
            for id in molecule.stereo_bonds.ids() {
                let site = BondId(molecule.stereo_bonds.site(id).0 + bond_offset as u32);
                let ligands = molecule
                    .stereo_bonds
                    .ligands(id)
                    .iter()
                    .map(|ligand| StereoLigand::new(shift_atom(ligand.atom_id), ligand.kind))
                    .collect();
                entries.stereo_bonds.push((
                    site,
                    ligands,
                    molecule.stereo_bonds.attributes(id).clone(),
                ));
            }

            let correspondence = MoleculeCorrespondence::new(
                offset_correspondence(atom_offset, molecule_atom_count, atom_count),
                offset_correspondence(bond_offset, molecule_bond_count, bond_count),
                offset_correspondence(dative_offset, molecule_dative_count, dative_count),
                offset_correspondence(aromatic_offset, molecule_aromatic_count, aromatic_count),
                offset_correspondence(
                    multicenter_offset,
                    molecule_multicenter_count,
                    multicenter_count,
                ),
                offset_correspondence(
                    noncovalent_offset,
                    molecule_noncovalent_count,
                    noncovalent_count,
                ),
                offset_correspondence(
                    stereo_atom_offset,
                    molecule_stereo_atom_count,
                    stereo_atom_count,
                ),
                offset_correspondence(
                    stereo_bond_offset,
                    molecule_stereo_bond_count,
                    stereo_bond_count,
                ),
            );
            for constraint in molecule.constraints.iter() {
                entries
                    .constraints
                    .push(constraint.clone().map(&correspondence));
            }

            atom_offset += molecule_atom_count;
            bond_offset += molecule_bond_count;
            dative_offset += molecule_dative_count;
            aromatic_offset += molecule_aromatic_count;
            multicenter_offset += molecule_multicenter_count;
            noncovalent_offset += molecule_noncovalent_count;
            stereo_atom_offset += molecule_stereo_atom_count;
            stereo_bond_offset += molecule_stereo_bond_count;
        }

        Molecule::from_entries(entries)
    }

    /// Combine `self` and `other` by disjoint concatenation. For every entity kind,
    /// `self` keeps its ids as the prefix and `other` follows in its original order.
    pub fn combine(mut self, other: &Molecule) -> Molecule {
        self.combine_from(other);
        self
    }

    /// Append `other` by disjoint concatenation. For every entity kind, existing ids remain
    /// unchanged and `other` follows in its original order.
    pub fn combine_from(&mut self, other: &Molecule) {
        let atom_offset = self.atoms().count();
        let bond_offset = self.bonds().count();
        let dative_offset = self.dative_bonds().count();
        let aromatic_offset = self.aromatic_systems().count();
        let multicenter_offset = self.multicenter_bonds().count();
        let noncovalent_offset = self.noncovalent_bonds().count();
        let stereo_atom_offset = self.stereo_atoms().count();
        let stereo_bond_offset = self.stereo_bonds().count();
        let shift_atom = |id: AtomId| AtomId(id.0 + atom_offset as u32);

        self.add_topology(
            other
                .atoms()
                .iter()
                .map(|atom| atom.attributes().clone())
                .collect(),
            other
                .bonds()
                .iter()
                .map(|bond| {
                    let [first, second] = bond.atom_ids();
                    (
                        [shift_atom(first), shift_atom(second)],
                        bond.attributes().clone(),
                    )
                })
                .collect(),
        );
        let donors: Vec<Vec<AtomId>> = other
            .dative_bonds()
            .iter()
            .map(|bond| bond.donors().map(|donor| shift_atom(donor.id())).collect())
            .collect();
        self.add_dative_bonds(
            other
                .dative_bonds()
                .iter()
                .zip(&donors)
                .map(|(bond, donors)| {
                    (
                        donors.as_slice(),
                        shift_atom(bond.acceptor_id()),
                        bond.attributes().clone(),
                    )
                })
                .collect(),
        );
        let aromatic_atoms: Vec<Vec<AtomId>> = other
            .aromatic_systems()
            .iter()
            .map(|system| system.atom_ids().map(shift_atom).collect())
            .collect();
        self.add_aromatic_systems(
            other
                .aromatic_systems()
                .iter()
                .zip(&aromatic_atoms)
                .map(|(system, atoms)| (atoms.as_slice(), system.attributes().clone()))
                .collect(),
        );
        let multicenter_atoms: Vec<Vec<AtomId>> = other
            .multicenter_bonds()
            .iter()
            .map(|bond| bond.atom_ids().map(shift_atom).collect())
            .collect();
        self.add_multicenter_bonds(
            other
                .multicenter_bonds()
                .iter()
                .zip(&multicenter_atoms)
                .map(|(bond, atoms)| (atoms.as_slice(), bond.attributes().clone()))
                .collect(),
        );
        self.add_noncovalent_bonds(
            other
                .noncovalent_bonds()
                .iter()
                .map(|bond| {
                    let [first, second] = bond.atom_ids();
                    (
                        [shift_atom(first), shift_atom(second)],
                        bond.attributes().clone(),
                    )
                })
                .collect(),
        );

        let participant_correspondence = GraphCorrespondence::new(
            offset_correspondence(
                atom_offset,
                other.atoms().count(),
                atom_offset + other.atoms().count(),
            ),
            offset_correspondence(
                bond_offset,
                other.bonds().count(),
                bond_offset + other.bonds().count(),
            ),
        );
        let stereo_atom_ligands: Vec<Vec<StereoLigand>> = other
            .stereo_atoms
            .ids()
            .map(|id| {
                other
                    .stereo_atoms
                    .ligands(id)
                    .iter()
                    .map(|ligand| ligand.map(&participant_correspondence))
                    .collect()
            })
            .collect();
        self.add_stereo_atoms(
            other
                .stereo_atoms
                .ids()
                .zip(&stereo_atom_ligands)
                .map(|(id, ligands)| {
                    (
                        shift_atom(other.stereo_atoms.site(id)),
                        ligands.as_slice(),
                        other.stereo_atoms.attributes(id).clone(),
                    )
                })
                .collect(),
        );
        let stereo_bond_ligands: Vec<Vec<StereoLigand>> = other
            .stereo_bonds
            .ids()
            .map(|id| {
                other
                    .stereo_bonds
                    .ligands(id)
                    .iter()
                    .map(|ligand| ligand.map(&participant_correspondence))
                    .collect()
            })
            .collect();
        self.add_stereo_bonds(
            other
                .stereo_bonds
                .ids()
                .zip(&stereo_bond_ligands)
                .map(|(id, ligands)| {
                    (
                        BondId(other.stereo_bonds.site(id).0 + bond_offset as u32),
                        ligands.as_slice(),
                        other.stereo_bonds.attributes(id).clone(),
                    )
                })
                .collect(),
        );

        let correspondence = MoleculeCorrespondence::new(
            offset_correspondence(
                atom_offset,
                other.atoms().count(),
                atom_offset + other.atoms().count(),
            ),
            offset_correspondence(
                bond_offset,
                other.bonds().count(),
                bond_offset + other.bonds().count(),
            ),
            offset_correspondence(
                dative_offset,
                other.dative_bonds().count(),
                dative_offset + other.dative_bonds().count(),
            ),
            offset_correspondence(
                aromatic_offset,
                other.aromatic_systems().count(),
                aromatic_offset + other.aromatic_systems().count(),
            ),
            offset_correspondence(
                multicenter_offset,
                other.multicenter_bonds().count(),
                multicenter_offset + other.multicenter_bonds().count(),
            ),
            offset_correspondence(
                noncovalent_offset,
                other.noncovalent_bonds().count(),
                noncovalent_offset + other.noncovalent_bonds().count(),
            ),
            offset_correspondence(
                stereo_atom_offset,
                other.stereo_atoms().count(),
                stereo_atom_offset + other.stereo_atoms().count(),
            ),
            offset_correspondence(
                stereo_bond_offset,
                other.stereo_bonds().count(),
                stereo_bond_offset + other.stereo_bonds().count(),
            ),
        );
        self.extend_constraints(
            other
                .constraints
                .iter()
                .map(|constraint| constraint.clone().map(&correspondence))
                .collect(),
        );
        self.check_integrity()
            .expect("disjoint combination preserves molecule integrity");
    }

    /// Decompose into connected components — a conservative partition where every relation keeps its
    /// atoms in one component (a spanning overlay prevents the split rather than being dropped). Each
    /// component is a fresh, compactly-renumbered molecule. Components are ordered by their lowest
    /// original atom; each entity kind retains source order within its component.
    pub fn split(&self) -> Vec<Molecule> {
        self.tracked_split()
            .into_iter()
            .map(|(component, _)| component)
            .collect()
    }

    /// Split into conservatively connected components, paired with correspondences from
    /// this molecule to each component. Ordering and components are identical to [`Self::split`].
    /// Each entity correspondence has this molecule's full source count and the component's
    /// result count. Every result entity is matched; source entities in other components are unmatched.
    pub fn tracked_split(&self) -> Vec<(Molecule, MoleculeCorrespondence)> {
        let atom_count = self.atoms().count();
        let mut uf = UnionFind::new(atom_count);
        for bond in self.bonds().iter() {
            let [a, b] = bond.atom_ids();
            uf.union(a.index(), b.index());
        }
        for dative in self.dative_bonds().iter() {
            union_participants(&mut uf, dative.atom_ids());
        }
        for system in self.aromatic_systems().iter() {
            union_participants(&mut uf, system.atom_ids());
        }
        for bond in self.multicenter_bonds().iter() {
            union_participants(&mut uf, bond.atom_ids());
        }
        for bond in self.noncovalent_bonds().iter() {
            let [a, b] = bond.atom_ids();
            uf.union(a.index(), b.index());
        }
        for rid in self.stereo_atoms.ids() {
            let site = self.stereo_atoms.site(rid);
            for ligand in self.stereo_atoms.ligands(rid) {
                uf.union(site.index(), ligand.atom_id.index());
            }
        }
        for rid in self.stereo_bonds.ids() {
            let [a, b] = self.bond(BondId(self.stereo_bonds.site(rid).0)).atom_ids();
            uf.union(a.index(), b.index());
            for ligand in self.stereo_bonds.ligands(rid) {
                uf.union(a.index(), ligand.atom_id.index());
            }
        }
        for constraint in self.constraints.iter() {
            union_participants(&mut uf, self.constraint_atoms(constraint));
        }

        // Each atom's component and its id within that component.
        let mut component_atoms: Vec<Vec<AtomId>> = Vec::new();
        let mut index_of_root: HashMap<usize, usize> = HashMap::new();
        let atom_placements: Vec<(usize, AtomId)> = (0..atom_count)
            .map(|idx| {
                let root = uf.find(idx);
                let component = *index_of_root.entry(root).or_insert_with(|| {
                    component_atoms.push(Vec::new());
                    component_atoms.len() - 1
                });
                let component_atom = AtomId::from(component_atoms[component].len());
                component_atoms[component].push(AtomId(idx as u32));
                (component, component_atom)
            })
            .collect();
        let component_of = |a: AtomId| atom_placements[a.index()].0;
        let map_atom = |a: AtomId| atom_placements[a.index()].1;

        component_atoms
            .iter()
            .enumerate()
            .map(|(component, atoms)| {
                let mut editor = Molecule::new().edit();
                let bonds: Vec<_> = self
                    .bonds()
                    .iter()
                    .filter(|bond| component_of(bond.atom_ids()[0]) == component)
                    .collect();
                let (added_atoms, added_bonds) = editor.add_topology(
                    atoms
                        .iter()
                        .map(|atom| self.atom(*atom).attributes().clone())
                        .collect(),
                    bonds
                        .iter()
                        .map(|bond| {
                            let [a, b] = bond.atom_ids();
                            ([map_atom(a), map_atom(b)], bond.attributes().clone())
                        })
                        .collect(),
                );
                let atom_pairs = atoms.iter().copied().zip(added_atoms).collect();
                let atom_correspondence = Correspondence::new(atom_pairs, atom_count, atoms.len())
                    .expect("split assigns each selected source atom a component id");
                let bond_pairs: Vec<_> = bonds
                    .iter()
                    .map(|bond| bond.id())
                    .zip(added_bonds)
                    .collect();
                let component_bond_count = bond_pairs.len();
                let bond_correspondence =
                    Correspondence::new(bond_pairs, self.bonds().count(), component_bond_count)
                        .expect("split assigns each selected source bond a component id");
                let participant_correspondence = GraphCorrespondence::new(
                    Correspondence::new(
                        atom_correspondence
                            .matched_pairs()
                            .iter()
                            .map(|&(source, target)| (NodeId::from(source), NodeId::from(target)))
                            .collect(),
                        atom_count,
                        atoms.len(),
                    )
                    .expect("component node pairs are injective"),
                    Correspondence::new(
                        bond_correspondence
                            .matched_pairs()
                            .iter()
                            .map(|&(source, target)| (EdgeId::from(source), EdgeId::from(target)))
                            .collect(),
                        self.bonds().count(),
                        component_bond_count,
                    )
                    .expect("component edge pairs are injective"),
                );
                let datives: Vec<_> = self
                    .dative_bonds()
                    .iter()
                    .filter(|dative| component_of(dative.acceptor_id()) == component)
                    .collect();
                let dative_donors: Vec<Vec<AtomId>> = datives
                    .iter()
                    .map(|dative| dative.donors().map(|d| map_atom(d.id())).collect())
                    .collect();
                let added_datives = editor.add_dative_bonds(
                    datives
                        .iter()
                        .zip(&dative_donors)
                        .map(|(dative, donors)| {
                            (
                                donors.as_slice(),
                                map_atom(dative.acceptor_id()),
                                dative.attributes().clone(),
                            )
                        })
                        .collect(),
                );
                let dative_pairs = datives
                    .iter()
                    .map(|dative| dative.id())
                    .zip(added_datives)
                    .collect();
                let systems: Vec<_> = self
                    .aromatic_systems()
                    .iter()
                    .filter(|system| {
                        system
                            .atom_ids()
                            .next()
                            .is_some_and(|a| component_of(a) == component)
                    })
                    .collect();
                let system_atoms: Vec<Vec<AtomId>> = systems
                    .iter()
                    .map(|system| system.atom_ids().map(map_atom).collect())
                    .collect();
                let added_systems = editor.add_aromatic_systems(
                    systems
                        .iter()
                        .zip(&system_atoms)
                        .map(|(system, members)| (members.as_slice(), system.attributes().clone()))
                        .collect(),
                );
                let aromatic_pairs = systems
                    .iter()
                    .map(|system| system.id())
                    .zip(added_systems)
                    .collect();
                let multicenters: Vec<_> = self
                    .multicenter_bonds()
                    .iter()
                    .filter(|bond| {
                        bond.atom_ids()
                            .next()
                            .is_some_and(|a| component_of(a) == component)
                    })
                    .collect();
                let multicenter_atoms: Vec<Vec<AtomId>> = multicenters
                    .iter()
                    .map(|bond| bond.atom_ids().map(map_atom).collect())
                    .collect();
                let added_multicenters = editor.add_multicenter_bonds(
                    multicenters
                        .iter()
                        .zip(&multicenter_atoms)
                        .map(|(bond, members)| (members.as_slice(), bond.attributes().clone()))
                        .collect(),
                );
                let multicenter_pairs = multicenters
                    .iter()
                    .map(|bond| bond.id())
                    .zip(added_multicenters)
                    .collect();
                let noncovalents: Vec<_> = self
                    .noncovalent_bonds()
                    .iter()
                    .filter(|bond| component_of(bond.atom_ids()[0]) == component)
                    .collect();
                let added_noncovalents = editor.add_noncovalent_bonds(
                    noncovalents
                        .iter()
                        .map(|bond| {
                            let [a, b] = bond.atom_ids();
                            ([map_atom(a), map_atom(b)], bond.attributes().clone())
                        })
                        .collect(),
                );
                let noncovalent_pairs = noncovalents
                    .iter()
                    .map(|bond| bond.id())
                    .zip(added_noncovalents)
                    .collect();
                let stereo_atoms: Vec<StereoAtomId> = self
                    .stereo_atoms
                    .ids()
                    .filter(|&rid| component_of(self.stereo_atoms.site(rid)) == component)
                    .collect();
                let stereo_atom_ligands: Vec<Vec<StereoLigand>> = stereo_atoms
                    .iter()
                    .map(|&rid| {
                        self.stereo_atoms
                            .ligands(rid)
                            .iter()
                            .map(|ligand| ligand.map(&participant_correspondence))
                            .collect()
                    })
                    .collect();
                let added_stereo_atoms = editor.add_stereo_atoms(
                    stereo_atoms
                        .iter()
                        .zip(&stereo_atom_ligands)
                        .map(|(&rid, ligands)| {
                            (
                                map_atom(self.stereo_atoms.site(rid)),
                                ligands.as_slice(),
                                self.stereo_atoms.attributes(rid).clone(),
                            )
                        })
                        .collect(),
                );
                let stereo_atom_pairs = stereo_atoms
                    .iter()
                    .copied()
                    .zip(added_stereo_atoms)
                    .collect();
                let stereo_bonds: Vec<StereoBondId> = self
                    .stereo_bonds
                    .ids()
                    .filter(|&rid| {
                        let [a, _] = self.bond(BondId(self.stereo_bonds.site(rid).0)).atom_ids();
                        component_of(a) == component
                    })
                    .collect();
                let stereo_bond_ligands: Vec<Vec<StereoLigand>> = stereo_bonds
                    .iter()
                    .map(|&rid| {
                        self.stereo_bonds
                            .ligands(rid)
                            .iter()
                            .map(|ligand| ligand.map(&participant_correspondence))
                            .collect()
                    })
                    .collect();
                let added_stereo_bonds = editor.add_stereo_bonds(
                    stereo_bonds
                        .iter()
                        .zip(&stereo_bond_ligands)
                        .map(|(&rid, ligands)| {
                            (
                                bond_correspondence
                                    .right_of(BondId(self.stereo_bonds.site(rid).0))
                                    .expect("the component contains the routed stereo-bond site"),
                                ligands.as_slice(),
                                self.stereo_bonds.attributes(rid).clone(),
                            )
                        })
                        .collect(),
                );
                let stereo_bond_pairs = stereo_bonds
                    .iter()
                    .copied()
                    .zip(added_stereo_bonds)
                    .collect();
                let entities = editor
                    .finish()
                    .expect("component extraction preserves molecule integrity");

                let correspondence = MoleculeCorrespondence::new(
                    atom_correspondence,
                    bond_correspondence,
                    Correspondence::new(
                        dative_pairs,
                        self.dative_bonds().count(),
                        entities.dative_bonds().count(),
                    )
                    .expect("split assigns each selected source dative bond a component id"),
                    Correspondence::new(
                        aromatic_pairs,
                        self.aromatic_systems().count(),
                        entities.aromatic_systems().count(),
                    )
                    .expect("split assigns each selected source aromatic system a component id"),
                    Correspondence::new(
                        multicenter_pairs,
                        self.multicenter_bonds().count(),
                        entities.multicenter_bonds().count(),
                    )
                    .expect("split assigns each selected source multicenter bond a component id"),
                    Correspondence::new(
                        noncovalent_pairs,
                        self.noncovalent_bonds().count(),
                        entities.noncovalent_bonds().count(),
                    )
                    .expect("split assigns each selected source noncovalent bond a component id"),
                    Correspondence::new(
                        stereo_atom_pairs,
                        self.stereo_atoms().count(),
                        entities.stereo_atoms().count(),
                    )
                    .expect("split assigns each selected source stereo atom a component id"),
                    Correspondence::new(
                        stereo_bond_pairs,
                        self.stereo_bonds().count(),
                        entities.stereo_bonds().count(),
                    )
                    .expect("split assigns each selected source stereo bond a component id"),
                );

                // Route each constraint to the component holding its atoms. The conservative union
                // guarantees that all its references are present in the component correspondence.
                let mut editor = entities.edit();
                for constraint in self.constraints.iter() {
                    if self
                        .constraint_atoms(constraint)
                        .first()
                        .is_some_and(|a| component_of(*a) == component)
                    {
                        editor
                            .constraints_mut()
                            .push(constraint.clone().map(&correspondence));
                    }
                }
                let entities = editor
                    .finish()
                    .expect("component extraction preserves molecule integrity");
                (entities, correspondence)
            })
            .collect()
    }

    /// Every atom a constraint transitively references — the conservative binding set `split` unions
    /// and the connectivity validator checks (mirrors the ids each `Constraint` arm carries, resolved
    /// to atoms; a `None`-scoped molecule constraint binds the whole molecule).
    pub fn constraint_atoms(&self, constraint: &Constraint) -> Vec<AtomId> {
        let all_atoms = || {
            (0..self.atoms().count() as u32)
                .map(AtomId)
                .collect::<Vec<_>>()
        };
        match constraint {
            Constraint::Atom(id, _) => vec![*id],
            Constraint::Bond(id, _) => self.bond(*id).atom_ids().to_vec(),
            Constraint::DativeBond(id, _) => self.dative_bond(*id).atom_ids().collect(),
            Constraint::AromaticSystem(id, _) => self.aromatic_system(*id).atom_ids().collect(),
            Constraint::MulticenterBond(id, _) => self.multicenter_bond(*id).atom_ids().collect(),
            Constraint::NoncovalentBond(id, _) => self.noncovalent_bond(*id).atom_ids().to_vec(),
            Constraint::StereoAtom(id, _, _) => {
                let view = self.stereo_atom(*id);
                iter::once(view.site_id())
                    .chain(view.ligands().map(|ligand| ligand.atom_id()))
                    .collect()
            }
            Constraint::StereoBond(id, _, _) => {
                let view = self.stereo_bond(*id);
                let [a, b] = self.bond(view.site_id()).atom_ids();
                [a, b]
                    .into_iter()
                    .chain(view.ligands().map(|ligand| ligand.atom_id()))
                    .collect()
            }
            Constraint::Relational(relational) => self.relational_constraint_atoms(relational),
            Constraint::Molecule(molecule) => match molecule {
                MoleculeConstraint::ChargeSum { atoms, .. }
                | MoleculeConstraint::UnpairedElectronCoupling { atoms, .. } => {
                    atoms.clone().unwrap_or_else(all_atoms)
                }
                MoleculeConstraint::BondOrderSum { bonds, .. } => match bonds {
                    Some(bonds) => bonds
                        .iter()
                        .flat_map(|b| self.bond(*b).atom_ids())
                        .collect(),
                    None => all_atoms(),
                },
                MoleculeConstraint::Connected => all_atoms(),
                MoleculeConstraint::Path { start, end, .. } => vec![*start, *end],
            },
            Constraint::And(constraints) | Constraint::Or(constraints) => constraints
                .iter()
                .flat_map(|c| self.constraint_atoms(c))
                .collect(),
            Constraint::Not(constraint) => self.constraint_atoms(constraint),
        }
    }

    /// A relational constraint's atoms: its primary entity's atoms plus any explicit atom operands.
    fn relational_constraint_atoms(&self, constraint: &RelationalConstraint) -> Vec<AtomId> {
        let dative = |id, extra: &[AtomId]| {
            self.dative_bond(id)
                .atom_ids()
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        let aromatic = |id, extra: &[AtomId]| {
            self.aromatic_system(id)
                .atom_ids()
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        let multicenter = |id, extra: &[AtomId]| {
            self.multicenter_bond(id)
                .atom_ids()
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        let noncovalent = |id, extra: &[AtomId]| {
            self.noncovalent_bond(id)
                .atom_ids()
                .into_iter()
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        let stereo_atom = |id, extra: &[AtomId]| {
            let view = self.stereo_atom(id);
            iter::once(view.site_id())
                .chain(view.ligands().map(|ligand| ligand.atom_id()))
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        let stereo_bond = |id, extra: &[AtomId]| {
            let view = self.stereo_bond(id);
            let [a, b] = self.bond(view.site_id()).atom_ids();
            [a, b]
                .into_iter()
                .chain(view.ligands().map(|ligand| ligand.atom_id()))
                .chain(extra.iter().copied())
                .collect::<Vec<_>>()
        };
        match constraint {
            RelationalConstraint::DativeBondDonors { bond, atoms } => dative(*bond, atoms),
            RelationalConstraint::DativeBondDonor { bond, atom } => dative(*bond, &[*atom]),
            RelationalConstraint::DativeBondContainsAllDonors { bond, atoms } => {
                dative(*bond, atoms)
            }
            RelationalConstraint::DativeBondAllDonors { bond, .. } => dative(*bond, &[]),
            RelationalConstraint::DativeBondAnyDonor { bond, .. } => dative(*bond, &[]),
            RelationalConstraint::DativeBondAcceptor { bond, atom } => dative(*bond, &[*atom]),
            RelationalConstraint::DativeBondAcceptorSatisfies { bond, .. } => dative(*bond, &[]),
            RelationalConstraint::DativeBondParallels {
                dative: id,
                parallel,
            } => dative(*id, &self.bond(*parallel).atom_ids()),
            RelationalConstraint::AromaticSystemAtoms { system, atoms } => aromatic(*system, atoms),
            RelationalConstraint::AromaticSystemContains { system, atom } => {
                aromatic(*system, &[*atom])
            }
            RelationalConstraint::AromaticSystemContainsAll { system, atoms } => {
                aromatic(*system, atoms)
            }
            RelationalConstraint::AromaticSystemAllAtoms { system, .. } => aromatic(*system, &[]),
            RelationalConstraint::AromaticSystemAnyAtom { system, .. } => aromatic(*system, &[]),
            RelationalConstraint::MulticenterBondAtoms { bond, atoms } => multicenter(*bond, atoms),
            RelationalConstraint::MulticenterBondContains { bond, atom } => {
                multicenter(*bond, &[*atom])
            }
            RelationalConstraint::MulticenterBondContainsAll { bond, atoms } => {
                multicenter(*bond, atoms)
            }
            RelationalConstraint::MulticenterBondAllAtoms { bond, .. } => multicenter(*bond, &[]),
            RelationalConstraint::MulticenterBondAnyAtom { bond, .. } => multicenter(*bond, &[]),
            RelationalConstraint::NoncovalentBondEnds { bond, atoms } => noncovalent(*bond, atoms),
            RelationalConstraint::NoncovalentBondContains { bond, atom } => {
                noncovalent(*bond, &[*atom])
            }
            RelationalConstraint::NoncovalentBondEndsSatisfy { bond, .. } => {
                noncovalent(*bond, &[])
            }
            RelationalConstraint::StereoAtomSite {
                stereo_atom: id,
                atom,
            } => stereo_atom(*id, &[*atom]),
            RelationalConstraint::StereoAtomContains {
                stereo_atom: id,
                atom,
            } => stereo_atom(*id, &[*atom]),
            RelationalConstraint::StereoAtomLigands {
                stereo_atom: id,
                atoms,
            } => stereo_atom(*id, atoms),
            RelationalConstraint::StereoAtomAllLigands {
                stereo_atom: id, ..
            } => stereo_atom(*id, &[]),
            RelationalConstraint::StereoAtomAnyLigand {
                stereo_atom: id, ..
            } => stereo_atom(*id, &[]),
            RelationalConstraint::StereoBondSite {
                stereo_bond: id,
                bond,
            } => stereo_bond(*id, &self.bond(*bond).atom_ids()),
            RelationalConstraint::StereoBondContains {
                stereo_bond: id,
                atom,
            } => stereo_bond(*id, &[*atom]),
            RelationalConstraint::StereoBondLigands {
                stereo_bond: id,
                atoms,
            } => stereo_bond(*id, atoms),
            RelationalConstraint::StereoBondAllLigands {
                stereo_bond: id, ..
            } => stereo_bond(*id, &[]),
            RelationalConstraint::StereoBondAnyLigand {
                stereo_bond: id, ..
            } => stereo_bond(*id, &[]),
        }
    }
}

impl Normalize for Molecule {
    fn normalize(mut self) -> Result<Self, Contradiction> {
        for attributes in Arc::make_mut(&mut self.atoms) {
            *attributes = mem::take(attributes).normalize()?;
        }
        for attributes in Arc::make_mut(&mut self.bonds) {
            *attributes = mem::take(attributes).normalize()?;
        }
        self.dative_bonds = mem::take(&mut self.dative_bonds).normalize()?;
        self.aromatic_systems = mem::take(&mut self.aromatic_systems).normalize()?;
        self.multicenter_bonds = mem::take(&mut self.multicenter_bonds).normalize()?;
        self.noncovalent_bonds = mem::take(&mut self.noncovalent_bonds).normalize()?;
        self.stereo_atoms = mem::take(&mut self.stereo_atoms).normalize()?;
        self.stereo_bonds = mem::take(&mut self.stereo_bonds).normalize()?;
        let constraints = self.constraints_mut();
        *constraints = mem::take(constraints).normalize()?;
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

impl FrameTransport for Molecule {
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
        self.constraints = Arc::new(Arc::unwrap_or_clone(self.constraints).reframe_by(actions)?);
        Some(self)
    }
}

impl Reframe for Molecule {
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
        let action_domain = self.constraints.frame_action_domain();
        for attributes in Arc::make_mut(&mut self.atoms) {
            *attributes = mem::take(attributes).normalize()?;
        }
        for attributes in Arc::make_mut(&mut self.bonds) {
            *attributes = mem::take(attributes).normalize()?;
        }
        let constraints = Arc::unwrap_or_clone(self.constraints).normalize()?;

        let mut actions = ConstraintFrameActionMap::default();
        self.dative_bonds = if action_domain.count(EntityKind::DativeBond) == 0 {
            mem::take(&mut self.dative_bonds).reframe()?
        } else {
            reframe_dative_bonds_with(mem::take(&mut self.dative_bonds), |id, action| {
                if action_domain.contains_dative_bond(id) {
                    actions.insert_dative_bond(id, action.clone());
                }
            })?
        };
        self.aromatic_systems = if action_domain.count(EntityKind::AromaticSystem) == 0 {
            mem::take(&mut self.aromatic_systems).reframe()?
        } else {
            reframe_aromatic_systems_with(mem::take(&mut self.aromatic_systems), |id, action| {
                if action_domain.contains_aromatic_system(id) {
                    actions.insert_aromatic_system(id, action.clone());
                }
            })?
        };
        self.multicenter_bonds = if action_domain.count(EntityKind::MulticenterBond) == 0 {
            mem::take(&mut self.multicenter_bonds).reframe()?
        } else {
            reframe_multicenter_bonds_with(mem::take(&mut self.multicenter_bonds), |id, action| {
                if action_domain.contains_multicenter_bond(id) {
                    actions.insert_multicenter_bond(id, action.clone());
                }
            })?
        };
        self.noncovalent_bonds = if action_domain.count(EntityKind::NoncovalentBond) == 0 {
            mem::take(&mut self.noncovalent_bonds).reframe()?
        } else {
            reframe_noncovalent_bonds_with(mem::take(&mut self.noncovalent_bonds), |id, action| {
                if action_domain.contains_noncovalent_bond(id) {
                    actions.insert_noncovalent_bond(id, action.clone());
                }
            })?
        };
        self.stereo_atoms = if action_domain.count(EntityKind::StereoAtom) == 0 {
            mem::take(&mut self.stereo_atoms).reframe()?
        } else {
            reframe_stereo_atoms_with(mem::take(&mut self.stereo_atoms), |id, action| {
                if action_domain.contains_stereo_atom(id) {
                    actions.insert_stereo_atom(id, action);
                }
            })?
        };
        self.stereo_bonds = if action_domain.count(EntityKind::StereoBond) == 0 {
            mem::take(&mut self.stereo_bonds).reframe()?
        } else {
            reframe_stereo_bonds_with(mem::take(&mut self.stereo_bonds), |id, action| {
                if action_domain.contains_stereo_bond(id) {
                    actions.insert_stereo_bond(id, action);
                }
            })?
        };
        self.constraints = Arc::new(
            constraints
                .reframe_by_actions(&actions)
                .map_err(|_| Contradiction)?
                .normalize()?,
        );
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

/// The correspondence mapping one input entity set's ids to their offset ids in a combined set.
fn offset_correspondence<Id: Copy + Ord + From<usize>>(
    offset: usize,
    input_count: usize,
    combined_count: usize,
) -> Correspondence<Id> {
    let images: Vec<Id> = (0..input_count).map(|k| Id::from(offset + k)).collect();
    Correspondence::from_images(&images, combined_count)
}

/// Union every atom of a relation into one component (all participants share the first's set).
fn union_participants(uf: &mut UnionFind, atoms: impl IntoIterator<Item = AtomId>) {
    let mut atoms = atoms.into_iter();
    if let Some(first) = atoms.next() {
        for atom in atoms {
            uf.union(first.index(), atom.index());
        }
    }
}

fn map_bond_graph_error(
    error: GraphError,
    edges: &[[u32; 2]],
    bond_offset: usize,
) -> MoleculeIntegrityError {
    match error {
        GraphError::SelfLoop { node } => {
            let index = edges
                .iter()
                .position(|&[first, second]| first == node && second == node)
                .expect("self-loop error matches an input edge");
            MoleculeIntegrityError::DuplicateAtom {
                entity: Entity::Bond(BondId((bond_offset + index) as u32)),
                atom: AtomId(node),
            }
        }
        GraphError::ParallelEdge {
            endpoints: [first, second],
        } => MoleculeIntegrityError::ParallelBonds {
            atoms: [AtomId(first), AtomId(second)],
        },
        GraphError::NodeOutOfBounds { .. } => {
            unreachable!("bond endpoints were validated before graph construction")
        }
    }
}

#[cfg(test)]
mod tests;
