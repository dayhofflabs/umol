//! Atom views.

use umol_chem::element::Element;
use umol_graph_core::NodeId;

use super::super::atom::{AtomForm, ElementForm, IsotopeMassForm};
use super::super::constraint::AtomConstraintsForm;
use super::super::electrons::ElectronCountsForm;
use super::super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId,
};
use super::super::molecule::Molecule;
use super::super::num::NumForm;
use super::super::ring::RingSet;
use super::super::spin::UnpairedElectronsForm;
use super::super::stereo::{StereoKind, TetrahedralStereoForm};
use super::super::traits::{Lattice, Normalize};
use super::aromatic::AromaticSystemView;
use super::constraints::AtomConstraintsView;
use super::dative::DativeBondView;
use super::multicenter::MulticenterBondView;
use super::neighbor::NeighborView;
use super::noncovalent::NoncovalentBondView;
use super::read_num;
use super::ring::{atom_ring_degree, atom_ring_membership, atom_ring_valence};
use super::stereo::StereoAtomView;
use crate::ir::{
    AromaticValenceForm, AtomConstraintForm, AtomConstraintKey, MulticenterValenceForm,
};

/// Namespace accessor for atom views on a `Molecule`.
#[derive(Clone, Copy)]
pub struct AtomViews<'a> {
    molecule: &'a Molecule,
    atoms: &'a [AtomForm],
}

impl<'a> AtomViews<'a> {
    pub(crate) fn new(molecule: &'a Molecule, atoms: &'a [AtomForm]) -> Self {
        Self { molecule, atoms }
    }

    pub fn count(&self) -> usize {
        self.molecule.raw_graph().node_count()
    }

    pub fn ids(&self) -> impl ExactSizeIterator<Item = AtomId> {
        self.molecule.raw_graph().node_ids().map(AtomId::from)
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = AtomView<'a>> {
        let molecule = self.molecule;
        let atoms = self.atoms;
        let graph = molecule.raw_graph();
        graph.node_ids().map(move |id| AtomView {
            molecule,
            id: AtomId::from(id),
            attributes: &atoms[id.index()],
        })
    }

    pub fn contains(&self, id: AtomId) -> bool {
        self.molecule.raw_graph().contains_node(NodeId::from(id))
    }

    pub fn get(&self, id: AtomId) -> Option<AtomView<'a>> {
        if !self.contains(id) {
            return None;
        }
        Some(AtomView {
            molecule: self.molecule,
            id,
            attributes: &self.atoms[id.index()],
        })
    }
}

/// Borrowed access to an atom's attributes and its relations in a molecule.
/// Numeric projections returning `Option<NumForm>` interpret contributing forms
/// before arithmetic: `None` is bottom, and `Some(Undetermined)` is top.
/// Storage accessors retain the stored forms and borrow them.
#[derive(Clone, Copy, Debug)]
pub struct AtomView<'a> {
    molecule: &'a Molecule,
    id: AtomId,
    attributes: &'a AtomForm,
}

impl<'a> AtomView<'a> {
    #[inline]
    pub fn id(&self) -> AtomId {
        self.id
    }

    /// The stored atom attributes.
    #[inline]
    pub fn attributes(&self) -> &'a AtomForm {
        self.attributes
    }

    #[inline]
    pub fn element(&self) -> &'a ElementForm {
        &self.attributes.element
    }

    #[inline]
    pub fn isotope_mass(&self) -> &'a IsotopeMassForm {
        &self.attributes.isotope_mass
    }

    #[inline]
    pub fn charge(&self) -> &'a NumForm {
        &self.attributes.charge
    }

    #[inline]
    pub fn implicit_hydrogens(&self) -> &'a NumForm {
        &self.attributes.implicit_hydrogens
    }

    #[inline]
    pub fn lone_pairs(&self) -> &'a NumForm {
        &self.attributes.lone_pairs
    }

    #[inline]
    pub fn unpaired_electrons(&self) -> &'a UnpairedElectronsForm {
        &self.attributes.unpaired_electrons
    }

    /// Constraint reading of this atom: the container's read API (asserted
    /// side, meanings intact) plus the keyed `asserted`/`derived`/
    /// `derived_complete` accessors. Mutation stays on the stored container.
    #[inline]
    pub fn constraints(&self) -> AtomConstraintsView<'a> {
        AtomConstraintsView::new(self.molecule, self.id)
    }

    /// Iterator over incident bonds and their neighbor atoms. Equivalent to
    /// `self.molecule.neighbors(self.id)` but exposed on the view so closures
    /// that take `&AtomView` (e.g. perception electron-counting) can inspect
    /// bonds without reaching back to the molecule.
    /// Incident neighbors, ordered by ascending neighbor atom id.
    pub fn neighbors(&self) -> impl ExactSizeIterator<Item = NeighborView<'a>> {
        self.molecule.neighbors(self.id)
    }

    /// Ids of incident bonds, in iteration order of `neighbors`.
    pub fn bond_ids(&self) -> impl ExactSizeIterator<Item = BondId> + 'a {
        self.molecule.neighbors(self.id).map(|n| n.bond_id())
    }

    /// Localized valence: sum of normalized incident localized bond orders,
    /// including bonds to explicit hydrogens. Implicit hydrogens are excluded.
    /// Returns top if an order remains non-literal, or `None` if an order is bottom.
    pub fn valence(&self) -> Option<NumForm> {
        valence(self.molecule, self.id)
    }

    /// Sum of `order` over incident binary dative bonds where this atom is the
    /// sole donor. Multi-donor entries are skipped. No contributions gives
    /// `Some(Lit(0))`; a normalized non-literal order gives top, and a
    /// contradictory order gives `None`.
    pub fn donated_pairs(&self) -> Option<NumForm> {
        donated_pairs(self.molecule, self.id)
    }

    /// Sum of `order` over incident dative bonds where this atom is the
    /// acceptor. No contributions gives `Some(Lit(0))`; a normalized
    /// non-literal order gives top, and a contradictory order gives `None`.
    /// Validation does not use the multi-donor contribution.
    pub fn accepted_pairs(&self) -> Option<NumForm> {
        accepted_pairs(self.molecule, self.id)
    }

    /// Count of incident dative bonds, each weighted 1. Always `Lit`.
    pub fn dative_degree(&self) -> NumForm {
        NumForm::Lit(self.dative_bonds().len() as i64)
    }

    /// Electron contribution from the aromatic system this atom belongs to.
    /// `NumForm::Lit(0)` if the atom is not in any aromatic system;
    /// `Undetermined` if the system's per-atom electron count is non-`Lit` or missing.
    /// Counts beyond the atom list do not contribute.
    pub fn aromatic_valence(&self) -> NumForm {
        aromatic_valence(self.molecule, self.id)
    }

    /// Electrons gained from aromatic system this atom belongs to.
    pub fn aromatic_covalence(&self) -> NumForm {
        match self.aromatic_valence() {
            NumForm::Lit(1) => NumForm::Lit(1),
            NumForm::Lit(_) => NumForm::Lit(0),
            _ => NumForm::Undetermined,
        }
    }

    /// Count of multicenter co-participants across all incident multicenter
    /// bonds. Per the no-overlap structural rule these are not localized-
    /// bond neighbors. Always `Lit`.
    pub fn multicenter_degree(&self) -> NumForm {
        multicenter_degree(self.molecule, self.id)
    }

    /// Sum of per-atom contributions across incident multicenter bonds.
    /// `NumForm::Lit(0)` when not in any multicenter bond; collapses to
    /// `Undetermined` if any contribution is non-`Lit` or missing.
    /// Counts beyond each atom list do not contribute.
    pub fn multicenter_valence(&self) -> NumForm {
        multicenter_valence(self.molecule, self.id)
    }

    /// Count of incident localized bonds, each weighted 1. Always `Lit`.
    pub fn degree(&self) -> NumForm {
        degree(self.molecule, self.id)
    }

    /// `degree` + `implicit_hydrogens` + `multicenter_degree`. Collapses to
    /// `Undetermined` if a normalized term is non-`Lit`; contradiction is `None`.
    pub fn total_degree(&self) -> Option<NumForm> {
        total_degree(self.molecule, self.id)
    }

    /// Count of incident localized bonds whose neighbor is not a literal
    /// hydrogen atom after normalization. Non-literal neighbor elements count
    /// as heavy; a contradictory element returns `None`.
    pub fn heavy_atom_degree(&self) -> Option<NumForm> {
        let mut count = 0;
        for n in self.neighbors() {
            if read_element(n.atom().element())? != ElementForm::Lit(Element::H) {
                count += 1;
            }
        }
        Some(NumForm::Lit(count))
    }

    /// `valence` over incident bonds whose neighbor is not a literal
    /// hydrogen. Collapses to `Undetermined` if any contributing bond order
    /// remains non-`Lit` after normalization; contradiction returns `None`.
    pub fn heavy_atom_valence(&self) -> Option<NumForm> {
        let mut sum = NumForm::Lit(0);
        for n in self.neighbors() {
            if read_element(n.atom().element())? != ElementForm::Lit(Element::H) {
                sum = sum + read_num(n.bond().order())?;
            }
        }
        Some(sum)
    }

    /// Explicit hydrogens (incident neighbors with `Element::H`) plus
    /// `implicit_hydrogens`. Sources are interpreted before addition; unknown
    /// neighbor elements contribute top, contradictory sources return `None`.
    pub fn total_hydrogens(&self) -> Option<NumForm> {
        total_hydrogens(self.molecule, self.id)
    }

    /// Full electron-sharing sum at this atom:
    /// `valence + implicit_hydrogens + aromatic_valence + multicenter_valence`.
    /// Diverges from SMARTS `v<n>` for aromatic lone-pair donors (pyrrole N,
    /// furan O) which contribute the donated pair via `aromatic_valence`.
    pub fn total_valence(&self) -> Option<NumForm> {
        total_valence(self.molecule, self.id)
    }

    /// Covalence, count of electrons gained by atom from electron sharing.
    /// `valence + implicit_hydrogens + aromatic_covalence`.
    pub fn covalence(&self) -> Option<NumForm> {
        Some(self.valence()? + read_num(self.implicit_hydrogens())? + self.aromatic_covalence())
    }

    /// VSEPR electron-domain count (steric number, `m + n` in AX_mE_n):
    /// `total_degree + lone_pairs + dative_degree`.
    ///
    /// Unpaired electrons are excluded (treated as half-domains in VSEPR) and checked separately.
    /// Collapses to `Undetermined` if a normalized term is non-`Lit`; contradiction is `None`.
    pub fn steric_number(&self) -> Option<NumForm> {
        Some(self.total_degree()? + read_num(self.lone_pairs())? + self.dative_degree())
    }

    pub fn is_in_dative_bond(&self) -> bool {
        self.molecule.dative_bonds().has_incident(self.id)
    }

    pub fn dative_bonds(&self) -> impl ExactSizeIterator<Item = DativeBondView<'a>> + 'a {
        self.molecule.dative_bonds().incident(self.id)
    }

    pub fn dative_bond_ids(&self) -> impl ExactSizeIterator<Item = DativeBondId> + 'a {
        self.molecule.dative_bonds().incident_ids(self.id)
    }

    pub fn is_in_aromatic_system(&self) -> bool {
        self.molecule.aromatic_systems().has_incident(self.id)
    }

    /// The aromatic system containing this atom, if any.
    pub fn aromatic_system(&self) -> Option<AromaticSystemView<'a>> {
        self.aromatic_system_id()
            .map(|id| self.molecule.aromatic_system(id))
    }

    pub fn aromatic_system_id(&self) -> Option<AromaticSystemId> {
        self.molecule
            .aromatic_systems()
            .incident_ids(self.id)
            .next()
    }

    pub fn is_in_multicenter_bond(&self) -> bool {
        self.molecule.multicenter_bonds().has_incident(self.id)
    }

    pub fn multicenter_bonds(&self) -> impl ExactSizeIterator<Item = MulticenterBondView<'a>> + 'a {
        self.molecule.multicenter_bonds().incident(self.id)
    }

    pub fn multicenter_bond_ids(&self) -> impl ExactSizeIterator<Item = MulticenterBondId> + 'a {
        self.molecule.multicenter_bonds().incident_ids(self.id)
    }

    pub fn is_in_noncovalent_bond(&self) -> bool {
        self.molecule.noncovalent_bonds().has_incident(self.id)
    }

    pub fn noncovalent_bonds(&self) -> impl ExactSizeIterator<Item = NoncovalentBondView<'a>> + 'a {
        self.molecule.noncovalent_bonds().incident(self.id)
    }

    pub fn noncovalent_bond_ids(&self) -> impl ExactSizeIterator<Item = NoncovalentBondId> + 'a {
        self.molecule.noncovalent_bonds().incident_ids(self.id)
    }

    pub fn is_stereo_atom(&self) -> bool {
        self.stereo_atom().is_some()
    }

    pub fn stereo_atom_id(&self) -> Option<StereoAtomId> {
        self.stereo_atom().map(|s| s.id())
    }

    /// The stereo atom sited on this atom, if any — any coordination geometry. An
    /// atom is the site of at most one stereo atom.
    pub fn stereo_atom(&self) -> Option<StereoAtomView<'a>> {
        self.molecule.stereo_atoms().at(self.id)
    }

    /// Is atom ground
    pub fn is_ground(&self) -> bool {
        self.attributes.is_ground()
    }

    /// Is atom undetermined
    pub fn is_undetermined(&self) -> bool {
        self.attributes.is_undetermined()
    }
}

/// Read-only editor access to an atom.
pub struct AtomEditorView<'a> {
    id: AtomId,
    attributes: &'a AtomForm,
}

impl<'a> AtomEditorView<'a> {
    pub(crate) fn new(id: AtomId, attributes: &'a AtomForm) -> Self {
        Self { id, attributes }
    }

    #[inline]
    pub fn id(&self) -> AtomId {
        self.id
    }

    #[inline]
    pub fn attributes(&self) -> &'a AtomForm {
        self.attributes
    }

    #[inline]
    pub fn element(&self) -> &'a ElementForm {
        &self.attributes.element
    }

    #[inline]
    pub fn isotope_mass(&self) -> &'a IsotopeMassForm {
        &self.attributes.isotope_mass
    }

    #[inline]
    pub fn charge(&self) -> &'a NumForm {
        &self.attributes.charge
    }

    #[inline]
    pub fn implicit_hydrogens(&self) -> &'a NumForm {
        &self.attributes.implicit_hydrogens
    }

    #[inline]
    pub fn lone_pairs(&self) -> &'a NumForm {
        &self.attributes.lone_pairs
    }

    #[inline]
    pub fn unpaired_electrons(&self) -> &'a UnpairedElectronsForm {
        &self.attributes.unpaired_electrons
    }
}

/// Mutable attribute access to an atom.
#[derive(Debug)]
pub struct AtomViewMut<'a> {
    id: AtomId,
    attributes: &'a mut AtomForm,
}

impl<'a> AtomViewMut<'a> {
    pub(crate) fn new(id: AtomId, attributes: &'a mut AtomForm) -> Self {
        Self { id, attributes }
    }

    #[inline]
    pub fn id(&self) -> AtomId {
        self.id
    }

    #[inline]
    pub fn attributes(&self) -> &AtomForm {
        self.attributes
    }

    #[inline]
    pub fn attributes_mut(&mut self) -> &mut AtomForm {
        self.attributes
    }

    #[inline]
    pub fn element(&self) -> &ElementForm {
        &self.attributes.element
    }

    #[inline]
    pub fn isotope_mass(&self) -> &IsotopeMassForm {
        &self.attributes.isotope_mass
    }

    #[inline]
    pub fn charge(&self) -> &NumForm {
        &self.attributes.charge
    }

    #[inline]
    pub fn implicit_hydrogens(&self) -> &NumForm {
        &self.attributes.implicit_hydrogens
    }

    #[inline]
    pub fn lone_pairs(&self) -> &NumForm {
        &self.attributes.lone_pairs
    }

    #[inline]
    pub fn unpaired_electrons(&self) -> &UnpairedElectronsForm {
        &self.attributes.unpaired_electrons
    }

    #[inline]
    pub fn constraints(&self) -> &AtomConstraintsForm {
        &self.attributes().constraints
    }
}

/// Mutable editor access to an atom.
#[derive(Debug)]
pub struct AtomEditorViewMut<'a> {
    id: AtomId,
    attributes: &'a mut AtomForm,
}

impl<'a> AtomEditorViewMut<'a> {
    pub(crate) fn new(id: AtomId, attributes: &'a mut AtomForm) -> Self {
        Self { id, attributes }
    }

    #[inline]
    pub fn id(&self) -> AtomId {
        self.id
    }

    #[inline]
    pub fn attributes(&self) -> &AtomForm {
        self.attributes
    }

    #[inline]
    pub fn attributes_mut(&mut self) -> &mut AtomForm {
        self.attributes
    }

    #[inline]
    pub fn element(&self) -> &ElementForm {
        &self.attributes.element
    }

    #[inline]
    pub fn isotope_mass(&self) -> &IsotopeMassForm {
        &self.attributes.isotope_mass
    }

    #[inline]
    pub fn charge(&self) -> &NumForm {
        &self.attributes.charge
    }

    #[inline]
    pub fn implicit_hydrogens(&self) -> &NumForm {
        &self.attributes.implicit_hydrogens
    }

    #[inline]
    pub fn lone_pairs(&self) -> &NumForm {
        &self.attributes.lone_pairs
    }

    #[inline]
    pub fn unpaired_electrons(&self) -> &UnpairedElectronsForm {
        &self.attributes.unpaired_electrons
    }

    #[inline]
    pub fn constraints(&self) -> &AtomConstraintsForm {
        &self.attributes().constraints
    }
}

fn read_element(value: &ElementForm) -> Option<ElementForm> {
    match value {
        ElementForm::Undetermined | ElementForm::Lit(_) => Some(value.clone()),
        _ => value.clone().normalize().ok(),
    }
}

/// Stored constraint container of `id`.
pub(crate) fn atom_asserted_constraints(molecule: &Molecule, id: AtomId) -> &AtomConstraintsForm {
    &molecule.atom(id).attributes().constraints
}

/// Localized valence of `id`: sum of incident bond orders.
pub(crate) fn valence(molecule: &Molecule, id: AtomId) -> Option<NumForm> {
    molecule.neighbors(id).try_fold(NumForm::Lit(0), |sum, n| {
        Some(sum + read_num(n.bond().order())?)
    })
}

/// Donated-pair sum of `id` over single-donor dative bonds (doc 117 stub for
/// multi-donor entries).
pub(crate) fn donated_pairs(molecule: &Molecule, id: AtomId) -> Option<NumForm> {
    let mut sum = NumForm::Lit(0);
    for view in molecule.dative_bonds().incident(id) {
        let donor_ids: Vec<AtomId> = view.donor_ids().collect();
        if donor_ids.len() != 1 || donor_ids[0] != id {
            continue;
        }
        sum = sum + read_num(&view.attributes().order)?;
    }
    Some(sum)
}

/// Accepted-pair sum of `id` over incident dative bonds.
pub(crate) fn accepted_pairs(molecule: &Molecule, id: AtomId) -> Option<NumForm> {
    let mut sum = NumForm::Lit(0);
    for view in molecule.dative_bonds().incident(id) {
        if view.acceptor_id() != id {
            continue;
        }
        sum = sum + read_num(&view.attributes().order)?;
    }
    Some(sum)
}

/// Electron contribution of `id` to its aromatic system; `Lit(0)` outside
/// any system.
pub(crate) fn aromatic_valence(molecule: &Molecule, id: AtomId) -> NumForm {
    let Some(aromatic_system_id) = molecule.aromatic_systems().incident_ids(id).next() else {
        return NumForm::Lit(0);
    };
    let aromatic_system = molecule.aromatic_system(aromatic_system_id);
    let Some(pos) = aromatic_system.atom_ids().position(|atom_id| atom_id == id) else {
        return NumForm::Undetermined;
    };
    match &aromatic_system.attributes().electrons {
        ElectronCountsForm::Lit(counts) => counts
            .get(pos)
            .map(|&n| NumForm::Lit(n))
            .unwrap_or(NumForm::Undetermined),
        ElectronCountsForm::Undetermined => NumForm::Undetermined,
    }
}

/// Multicenter co-participant count of `id`. Always `Lit`.
pub(crate) fn multicenter_degree(molecule: &Molecule, id: AtomId) -> NumForm {
    let count: usize = molecule
        .multicenter_bonds()
        .incident(id)
        .map(|mc| mc.atom_count().saturating_sub(1))
        .sum();
    NumForm::Lit(count as i64)
}

/// Per-atom contribution sum of `id` over incident multicenter bonds.
pub(crate) fn multicenter_valence(molecule: &Molecule, id: AtomId) -> NumForm {
    let mut sum = NumForm::Lit(0);
    for view in molecule.multicenter_bonds().incident(id) {
        let Some(pos) = view.atom_ids().position(|atom_id| atom_id == id) else {
            return NumForm::Undetermined;
        };
        let term = match &view.attributes().electrons {
            ElectronCountsForm::Lit(counts) => counts
                .get(pos)
                .map(|&n| NumForm::Lit(n))
                .unwrap_or(NumForm::Undetermined),
            ElectronCountsForm::Undetermined => NumForm::Undetermined,
        };
        sum = sum + term;
    }
    sum
}

/// Incident localized-bond count of `id`. Always `Lit`.
pub(crate) fn degree(molecule: &Molecule, id: AtomId) -> NumForm {
    NumForm::Lit(molecule.neighbors(id).count() as i64)
}

/// `degree` + implicit hydrogens + `multicenter_degree` of `id`.
pub(crate) fn total_degree(molecule: &Molecule, id: AtomId) -> Option<NumForm> {
    Some(
        degree(molecule, id)
            + read_num(molecule.atom(id).implicit_hydrogens())?
            + multicenter_degree(molecule, id),
    )
}

/// Explicit hydrogen neighbors plus implicit hydrogens of `id`. A neighbor
/// with a non-literal element may be a hydrogen, so it contributes
/// `Undetermined`.
pub(crate) fn total_hydrogens(molecule: &Molecule, id: AtomId) -> Option<NumForm> {
    let mut sum = read_num(molecule.atom(id).implicit_hydrogens())?;
    for neighbor in molecule.neighbors(id) {
        sum = sum
            + match read_element(neighbor.atom().element())? {
                ElementForm::Lit(Element::H) => NumForm::Lit(1),
                ElementForm::Lit(_) => NumForm::Lit(0),
                _ => NumForm::Undetermined,
            };
    }
    Some(sum)
}

/// `valence` + implicit hydrogens + `aromatic_valence` + `multicenter_valence`
/// of `atom`.
pub(crate) fn total_valence(molecule: &Molecule, atom: AtomId) -> Option<NumForm> {
    Some(
        valence(molecule, atom)?
            + read_num(molecule.atom(atom).implicit_hydrogens())?
            + aromatic_valence(molecule, atom)
            + multicenter_valence(molecule, atom),
    )
}

/// Projection from relations, with absent overlays closed when `complete`.
/// Ring keys require `rings`; bottom in a contributing source returns `None`.
pub(crate) fn atom_derived_constraint(
    molecule: &Molecule,
    id: AtomId,
    rings: Option<&RingSet>,
    key: AtomConstraintKey,
    complete: bool,
) -> Option<AtomConstraintForm> {
    match key {
        AtomConstraintKey::Valence => Some(AtomConstraintForm::valence(valence(molecule, id)?)),
        AtomConstraintKey::DonatedPairs => {
            if molecule.dative_bonds().has_incident(id) || complete {
                donated_pairs(molecule, id).map(AtomConstraintForm::donated_pairs)
            } else {
                Some(AtomConstraintForm::undetermined(key))
            }
        }
        AtomConstraintKey::AcceptedPairs => {
            if molecule.dative_bonds().has_incident(id) || complete {
                accepted_pairs(molecule, id).map(AtomConstraintForm::accepted_pairs)
            } else {
                Some(AtomConstraintForm::undetermined(key))
            }
        }
        AtomConstraintKey::AromaticValence => {
            // Derived reads relations only: bond-carried aromatic marks are
            // assertions and enter the `evidenced` reading.
            if molecule.aromatic_systems().has_incident(id) {
                Some(AtomConstraintForm::aromatic_valence(
                    AromaticValenceForm::aromatic(aromatic_valence(molecule, id)),
                ))
            } else if complete {
                Some(AtomConstraintForm::aromatic_valence(
                    AromaticValenceForm::NotAromatic,
                ))
            } else {
                Some(AtomConstraintForm::undetermined(key))
            }
        }
        AtomConstraintKey::MulticenterValence => {
            if molecule.multicenter_bonds().has_incident(id) {
                Some(AtomConstraintForm::multicenter_valence(
                    MulticenterValenceForm::multicenter(multicenter_valence(molecule, id)),
                ))
            } else if complete {
                Some(AtomConstraintForm::multicenter_valence(
                    MulticenterValenceForm::NotMulticenter,
                ))
            } else {
                Some(AtomConstraintForm::undetermined(key))
            }
        }
        AtomConstraintKey::TetrahedralStereo => {
            let value = match molecule.stereo_atoms().at(id) {
                Some(stereo) => match stereo.attributes().configuration.kind() {
                    Some(StereoKind::Tetrahedral) => TetrahedralStereoForm::Stereo,
                    Some(_) => TetrahedralStereoForm::NotStereo,
                    None => TetrahedralStereoForm::Undetermined,
                },
                None if complete => TetrahedralStereoForm::NotStereo,
                None => TetrahedralStereoForm::Undetermined,
            };
            Some(AtomConstraintForm::tetrahedral_stereo(value))
        }
        AtomConstraintKey::Degree => Some(AtomConstraintForm::degree(degree(molecule, id))),
        AtomConstraintKey::TotalDegree => Some(AtomConstraintForm::total_degree(total_degree(
            molecule, id,
        )?)),
        AtomConstraintKey::TotalValence => Some(AtomConstraintForm::total_valence(total_valence(
            molecule, id,
        )?)),
        AtomConstraintKey::TotalHydrogens => Some(AtomConstraintForm::total_hydrogens(
            total_hydrogens(molecule, id)?,
        )),
        AtomConstraintKey::RingDegree => {
            let rings = rings.expect("ring constraint key requires ring context (with_rings)");
            Some(AtomConstraintForm::ring_degree(atom_ring_degree(
                molecule, rings, id,
            )))
        }
        AtomConstraintKey::RingValence => {
            let rings = rings.expect("ring constraint key requires ring context (with_rings)");
            Some(AtomConstraintForm::ring_valence(atom_ring_valence(
                molecule, rings, id,
            )?))
        }
        AtomConstraintKey::RingMembership(scope) => {
            let rings = rings.expect("ring constraint key requires ring context (with_rings)");
            Some(AtomConstraintForm::ring_membership(
                scope,
                atom_ring_membership(rings, id, scope),
            ))
        }
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_chem::element::Element;

    use super::super::tests::assert_exact_size_by;
    use crate::ir::aromatic::AromaticSystemForm;
    use crate::ir::atom::{AtomForm, ElementForm, IsotopeMassForm};
    use crate::ir::bond::BondForm;
    use crate::ir::constraint::{
        AromaticValenceForm, AtomConstraintForm, AtomConstraintKey, MulticenterValenceForm,
    };
    use crate::ir::dative::DativeBondForm;
    use crate::ir::electrons::ElectronCountsForm;
    use crate::ir::id::{
        AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
        StereoAtomId,
    };
    use crate::ir::ligand::{StereoLigand, StereoLigandKind};
    use crate::ir::molecule::{Molecule, MoleculeEntries};
    use crate::ir::multicenter::MulticenterBondForm;
    use crate::ir::noncovalent::{NoncovalentBondForm, NoncovalentBondKind};
    use crate::ir::num::NumForm;
    use crate::ir::spin::UnpairedElectronsForm;
    use crate::ir::stereo::{StereoAtomForm, StereoCoset, StereoKind};
    use crate::mol_dsl;

    #[fixture]
    fn molecule() -> Molecule {
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(2)),
                (AtomId(2), AtomId(3), BondForm::from_order(1)),
            ],
            dative: vec![(vec![AtomId(2)], AtomId(3), DativeBondForm::from_order(1))],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::default(),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::default(),
            )],
            noncovalent: vec![(
                [AtomId(0), AtomId(3)],
                NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        })
    }

    #[fixture]
    fn attributes() -> AtomForm {
        AtomForm {
            element: ElementForm::Lit(Element::N),
            isotope_mass: IsotopeMassForm::Lit(15),
            charge: NumForm::Lit(-1),
            implicit_hydrogens: NumForm::Lit(2),
            lone_pairs: NumForm::Lit(3),
            unpaired_electrons: UnpairedElectronsForm {
                count: NumForm::Lit(1),
                multiplicity: NumForm::Lit(2),
            },
            ..Default::default()
        }
    }

    #[rstest]
    fn test_atom_views_count(molecule: Molecule) {
        assert_eq!(molecule.atoms().count(), 4);
    }

    #[rstest]
    fn test_atom_views_ids(molecule: Molecule) {
        assert_exact_size_by(Molecule::default().atoms().ids(), vec![], |id| id);
        assert_exact_size_by(
            molecule.atoms().ids(),
            vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3)],
            |id| id,
        );
    }

    #[rstest]
    fn test_atom_views_iter(molecule: Molecule) {
        assert_exact_size_by(Molecule::default().atoms().iter(), vec![], |view| {
            (view.id(), view.attributes().clone())
        });
        assert_exact_size_by(
            molecule.atoms().iter(),
            vec![
                (AtomId(0), AtomForm::from_element(Element::C)),
                (AtomId(1), AtomForm::from_element(Element::C)),
                (AtomId(2), AtomForm::from_element(Element::N)),
                (AtomId(3), AtomForm::from_element(Element::O)),
            ],
            |view| (view.id(), view.attributes().clone()),
        );
    }

    #[rstest]
    #[case::present(AtomId(2), true)]
    #[case::absent(AtomId(999), false)]
    fn test_atom_views_contains(molecule: Molecule, #[case] id: AtomId, #[case] expected: bool) {
        assert_eq!(molecule.atoms().contains(id), expected);
    }

    #[rstest]
    fn test_atom_views_get(molecule: Molecule) {
        let res = molecule.atoms().get(AtomId(2));
        assert!(res.is_some());
        let atom = res.unwrap();
        assert_eq!(atom.id(), AtomId(2));
        assert_eq!(atom.attributes(), &AtomForm::from_element(Element::N));
    }

    #[rstest]
    fn test_atom_views_get_none(molecule: Molecule) {
        let res = molecule.atoms().get(AtomId(999));
        assert!(res.is_none());
    }

    #[rstest]
    fn test_atom_view_neighbors(molecule: Molecule) {
        let isolated = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            ..Default::default()
        });
        assert_exact_size_by(isolated.atom(AtomId(0)).neighbors(), vec![], |neighbor| {
            neighbor.atom_id()
        });

        let view = molecule.atom(AtomId(1));
        assert_exact_size_by(
            view.neighbors(),
            vec![
                (BondId(0), AtomId(0), BondForm::from_order(1)),
                (BondId(1), AtomId(2), BondForm::from_order(2)),
            ],
            |neighbor| {
                (
                    neighbor.bond_id(),
                    neighbor.atom_id(),
                    neighbor.bond().attributes().clone(),
                )
            },
        );
    }

    #[rstest]
    fn test_atom_view_bond_ids(molecule: Molecule) {
        let isolated = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            ..Default::default()
        });
        assert_exact_size_by(isolated.atom(AtomId(0)).bond_ids(), vec![], |id| id);
        assert_exact_size_by(
            molecule.atom(AtomId(1)).bond_ids(),
            vec![BondId(0), BondId(1)],
            |id| id,
        );
    }

    #[rstest]
    #[case::no_incident(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(3),
        NumForm::Lit(0),
    )]
    #[case::single(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        NumForm::Lit(1),
    )]
    #[case::three_around_center(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(1),
        NumForm::Lit(3),
    )]
    #[case::double(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(2),
        NumForm::Lit(2),
    )]
    #[case::hydrogen_pair(
        mol_dsl!(r#"{:atoms ["H" "H"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(1),
    )]
    #[case::mixed_neighbors(
        mol_dsl!(r#"{:atoms ["C" "C" "H"] :bonds [[0 1 "2"] [0 2 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(3),
    )]
    #[case::implicit_hydrogens(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomId(0),
        NumForm::Lit(0),
    )]
    #[case::undetermined_bond(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        AtomId(0),
        NumForm::Undetermined,
    )]
    fn test_atom_view_valence(
        #[case] molecule: Molecule,
        #[case] center: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(molecule.atom(center).valence(), Some(expected));
    }

    #[rstest]
    #[case::with_constraint(Some(AtomConstraintForm::valence(4)), NumForm::Lit(4))]
    #[case::absent(None, NumForm::Undetermined)]
    fn test_atom_view_valence_constraint(
        #[case] constraint: Option<AtomConstraintForm>,
        #[case] expected: NumForm,
    ) {
        let mut atom = AtomForm::from_element(Element::C);
        if let Some(c) = constraint {
            atom.constraints.set(c);
        }
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(molecule.atom(AtomId(0)).constraints().valence(), &expected);
    }

    #[rstest]
    #[case::donor(AtomId(0), NumForm::Lit(1))]
    #[case::acceptor(AtomId(1), NumForm::Lit(0))]
    fn test_atom_view_donated_pairs(#[case] atom: AtomId, #[case] expected: NumForm) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        });
        assert_eq!(molecule.atom(atom).donated_pairs(), Some(expected));
    }

    #[rstest]
    fn test_atom_view_donated_pairs_constraint() {
        let mut atom = AtomForm::from_element(Element::N);
        atom.constraints.set(AtomConstraintForm::donated_pairs(1));
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().donated_pairs(),
            &NumForm::Lit(1),
        );
    }

    #[rstest]
    #[case::donor(AtomId(0), NumForm::Lit(0))]
    #[case::acceptor(AtomId(1), NumForm::Lit(1))]
    fn test_atom_view_accepted_pairs(#[case] atom: AtomId, #[case] expected: NumForm) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        });
        assert_eq!(molecule.atom(atom).accepted_pairs(), Some(expected));
    }

    #[rstest]
    fn test_atom_view_accepted_pairs_constraint() {
        let mut atom = AtomForm::from_element(Element::C);
        atom.constraints.set(AtomConstraintForm::accepted_pairs(2));
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().accepted_pairs(),
            &NumForm::Lit(2),
        );
    }

    #[rstest]
    fn test_atom_view_aromatic_valence_not_in_system() {
        let molecule = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        assert_eq!(molecule.atom(AtomId(0)).aromatic_valence(), NumForm::Lit(0));
    }

    #[rstest]
    #[case::not_in_system(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            ..Default::default()
        }),
        NumForm::Lit(0),
    )]
    #[case::aromatic_one(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(
                vec![AtomId(0)],
                AromaticSystemForm::from_electrons(vec![1]),
            )],
            ..Default::default()
        }),
        NumForm::Lit(1),
    )]
    #[case::aromatic_zero(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(
                vec![AtomId(0)],
                AromaticSystemForm::from_electrons(vec![0]),
            )],
            ..Default::default()
        }),
        NumForm::Lit(0),
    )]
    #[case::aromatic_two(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(
                vec![AtomId(0)],
                AromaticSystemForm::from_electrons(vec![2]),
            )],
            ..Default::default()
        }),
        NumForm::Lit(0),
    )]
    #[case::undetermined(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(vec![AtomId(0)], AromaticSystemForm::default())],
            ..Default::default()
        }),
        NumForm::Undetermined,
    )]
    fn test_atom_view_aromatic_covalence(#[case] molecule: Molecule, #[case] expected: NumForm) {
        assert_eq!(molecule.atom(AtomId(0)).aromatic_covalence(), expected);
    }

    #[rstest]
    #[case::in_system(AtomId(0), true)]
    #[case::not_in_system(AtomId(3), false)]
    fn test_atom_view_is_in_aromatic_system(
        molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: bool,
    ) {
        assert_eq!(molecule.atom(atom).is_in_aromatic_system(), expected);
    }

    #[rstest]
    #[case::participant(AtomId(0), Some(AromaticSystemId(0)))]
    #[case::not_participant(AtomId(3), None)]
    fn test_atom_view_aromatic_system(
        molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Option<AromaticSystemId>,
    ) {
        let id = molecule.atom(atom).aromatic_system().map(|v| v.id());
        assert_eq!(id, expected);
    }

    #[rstest]
    #[case::donor(AtomId(2), vec![DativeBondId(0)])]
    #[case::acceptor(AtomId(3), vec![DativeBondId(0)])]
    #[case::uninvolved(AtomId(0), vec![])]
    fn test_atom_view_dative_bonds(
        molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Vec<DativeBondId>,
    ) {
        assert_exact_size_by(
            molecule.atom(atom).dative_bonds(),
            expected.clone(),
            |view| view.id(),
        );
        assert_exact_size_by(molecule.atom(atom).dative_bond_ids(), expected, |id| id);
    }

    #[rstest]
    #[case::participant(AtomId(0), vec![MulticenterBondId(0)])]
    #[case::uninvolved(AtomId(3), vec![])]
    fn test_atom_view_multicenter_bonds(
        molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Vec<MulticenterBondId>,
    ) {
        assert_exact_size_by(
            molecule.atom(atom).multicenter_bonds(),
            expected.clone(),
            |view| view.id(),
        );
        assert_exact_size_by(molecule.atom(atom).multicenter_bond_ids(), expected, |id| {
            id
        });
    }

    #[rstest]
    #[case::endpoint_0(AtomId(0), vec![NoncovalentBondId(0)])]
    #[case::endpoint_3(AtomId(3), vec![NoncovalentBondId(0)])]
    #[case::uninvolved(AtomId(1), vec![])]
    fn test_atom_view_noncovalent_bonds(
        molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Vec<NoncovalentBondId>,
    ) {
        assert_exact_size_by(
            molecule.atom(atom).noncovalent_bonds(),
            expected.clone(),
            |view| view.id(),
        );
        assert_exact_size_by(molecule.atom(atom).noncovalent_bond_ids(), expected, |id| {
            id
        });
    }

    #[fixture]
    fn stereo_molecule() -> Molecule {
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 10],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(4), BondForm::from_order(1)),
                (AtomId(5), AtomId(6), BondForm::from_order(1)),
                (AtomId(5), AtomId(7), BondForm::from_order(1)),
                (AtomId(5), AtomId(8), BondForm::from_order(1)),
                (AtomId(5), AtomId(9), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![
                (
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                ),
                (
                    AtomId(5),
                    vec![
                        StereoLigand::new(AtomId(6), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(9), StereoLigandKind::Atom),
                    ],
                    StereoAtomForm::new(StereoKind::SquarePlanar, StereoCoset::Lit(1)),
                ),
            ],
            ..Default::default()
        })
    }

    #[rstest]
    #[case::tetrahedral_site(AtomId(0), true)]
    #[case::square_planar_site(AtomId(5), true)]
    #[case::ligand(AtomId(1), false)]
    fn test_atom_view_is_stereo_atom(
        stereo_molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: bool,
    ) {
        assert_eq!(stereo_molecule.atom(atom).is_stereo_atom(), expected);
    }

    #[rstest]
    #[case::tetrahedral_site(AtomId(0), Some(StereoAtomId(0)))]
    #[case::square_planar_site(AtomId(5), Some(StereoAtomId(1)))]
    #[case::ligand(AtomId(1), None)]
    fn test_atom_view_stereo_atom_id(
        stereo_molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Option<StereoAtomId>,
    ) {
        assert_eq!(stereo_molecule.atom(atom).stereo_atom_id(), expected);
    }

    #[rstest]
    fn test_atom_view_stereo_atom(stereo_molecule: Molecule) {
        // kind-generic: returns the sited stereo atom of any coordination geometry
        let tetrahedral = stereo_molecule.atom(AtomId(0)).stereo_atom().unwrap();
        assert_eq!(tetrahedral.id(), StereoAtomId(0));
        assert_eq!(tetrahedral.kind(), StereoKind::Tetrahedral);
        let square_planar = stereo_molecule.atom(AtomId(5)).stereo_atom().unwrap();
        assert_eq!(square_planar.id(), StereoAtomId(1));
        assert_eq!(square_planar.kind(), StereoKind::SquarePlanar);
        assert!(stereo_molecule.atom(AtomId(1)).stereo_atom().is_none());
    }

    #[rstest]
    fn test_atom_view_aromatic_valence_constraint() {
        let mut atom = AtomForm::from_element(Element::C);
        atom.constraints.set(AtomConstraintForm::aromatic_valence(
            AromaticValenceForm::Aromatic(NumForm::Lit(1)),
        ));
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().aromatic_valence(),
            &AromaticValenceForm::Aromatic(NumForm::Lit(1)),
        );
    }

    #[rstest]
    #[case::single_bond(
        vec![(vec![AtomId(0), AtomId(1)], ElectronCountsForm::Lit(vec![2, 2]))],
        NumForm::Lit(2),
    )]
    #[case::two_bonds(
        vec![
            (vec![AtomId(0), AtomId(1)], ElectronCountsForm::Lit(vec![2, 2])),
            (vec![AtomId(0), AtomId(2)], ElectronCountsForm::Lit(vec![1, 1])),
        ],
        NumForm::Lit(3),
    )]
    #[case::undetermined_aborts(
        vec![(vec![AtomId(0), AtomId(1)], ElectronCountsForm::Undetermined)],
        NumForm::Undetermined,
    )]
    fn test_atom_view_multicenter_valence(
        #[case] bonds: Vec<(Vec<AtomId>, ElectronCountsForm)>,
        #[case] expected: NumForm,
    ) {
        let multicenter: Vec<_> = bonds
            .into_iter()
            .map(|(parts, electrons)| (parts, MulticenterBondForm::new(electrons)))
            .collect();
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            multicenter,
            ..Default::default()
        });
        assert_eq!(molecule.atom(AtomId(0)).multicenter_valence(), expected);
    }

    #[rstest]
    fn test_atom_view_multicenter_valence_constraint() {
        let mut atom = AtomForm::from_element(Element::C);
        atom.constraints
            .set(AtomConstraintForm::multicenter_valence(
                MulticenterValenceForm::Multicenter(NumForm::Lit(2)),
            ));
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().multicenter_valence(),
            &MulticenterValenceForm::Multicenter(NumForm::Lit(2)),
        );
    }

    #[rstest]
    #[case::none(mol_dsl!(r#"{:atoms ["C" "N"] :bonds [[0 1 "1"]]}"#), AtomId(0), NumForm::Lit(0))]
    #[case::donor(
        mol_dsl!(r#"{:atoms ["N#h3" "B#h3"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        AtomId(0),
        NumForm::Lit(1),
    )]
    #[case::acceptor(
        mol_dsl!(r#"{:atoms ["N#h3" "B#h3"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        AtomId(1),
        NumForm::Lit(1),
    )]
    #[case::multiple(
        mol_dsl!(r#"{:atoms ["Pt" "N#h3" "N#h3"] :bonds []
            :dative-bonds [{:donors [1] :acceptor 0 :attrs "1"}
                           {:donors [2] :acceptor 0 :attrs "1"}]}"#),
        AtomId(0),
        NumForm::Lit(2),
    )]
    #[case::higher_order(
        mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "2"}]}"#),
        AtomId(1),
        NumForm::Lit(1),
    )]
    fn test_atom_view_dative_degree(
        #[case] mol: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(mol.atom(atom).dative_degree(), expected);
    }

    #[rstest]
    #[case::ethane_carbon(mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#), AtomId(0), NumForm::Lit(1))]
    #[case::ethene_carbon(mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#), AtomId(0), NumForm::Lit(1))]
    #[case::three_bonds(mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#), AtomId(0), NumForm::Lit(3))]
    fn test_atom_view_degree(
        #[case] mol: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(mol.atom(atom).degree(), expected);
    }

    #[rstest]
    #[case::lit(mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#), NumForm::Lit(4))]
    #[case::undetermined(mol_dsl!(r#"{:atoms ["C#h*"] :bonds []}"#), NumForm::Undetermined)]
    fn test_atom_view_total_degree(#[case] molecule: Molecule, #[case] expected: NumForm) {
        assert_eq!(molecule.atom(AtomId(0)).total_degree(), Some(expected));
    }

    #[rstest]
    #[case::all_heavy(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(2),
    )]
    #[case::one_h_neighbor(
        mol_dsl!(r#"{:atoms ["C" "C" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(1),
    )]
    fn test_atom_view_heavy_atom_degree(
        #[case] mol: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(mol.atom(atom).heavy_atom_degree(), Some(expected));
    }

    #[rstest]
    #[case::all_heavy(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [0 2 "2"]]}"#),
        AtomId(0),
        NumForm::Lit(3),
    )]
    #[case::skips_h(
        mol_dsl!(r#"{:atoms ["C" "C" "H"] :bonds [[0 1 "2"] [0 2 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(2),
    )]
    fn test_atom_view_heavy_atom_valence(
        #[case] mol: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(mol.atom(atom).heavy_atom_valence(), Some(expected));
    }

    #[rstest]
    #[case::implicit_only(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomId(0),
        NumForm::Lit(4),
    )]
    #[case::implicit_and_explicit(
        mol_dsl!(r#"{:atoms ["C#h2" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        AtomId(0),
        NumForm::Lit(4),
    )]
    #[case::implicit_undetermined(
        mol_dsl!(r#"{:atoms ["C#h*"] :bonds []}"#),
        AtomId(0),
        NumForm::Undetermined,
    )]
    fn test_atom_view_total_hydrogens(
        #[case] mol: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(mol.atom(atom).total_hydrogens(), Some(expected));
    }

    #[rstest]
    #[case::lit(mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#), NumForm::Lit(4))]
    #[case::undetemined(mol_dsl!(r#"{:atoms ["C#h*"] :bonds []}"#), NumForm::Undetermined)]
    fn test_atom_view_total_valence_sum_of_terms(
        #[case] molecule: Molecule,
        #[case] expected: NumForm,
    ) {
        assert_eq!(molecule.atom(AtomId(0)).total_valence(), Some(expected));
    }

    #[rstest]
    #[case::ch4(mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#), NumForm::Lit(4))]
    #[case::undetermined_h(mol_dsl!(r#"{:atoms ["C#h*"] :bonds []}"#), NumForm::Undetermined)]
    fn test_atom_view_covalence_non_aromatic(
        #[case] molecule: Molecule,
        #[case] expected: NumForm,
    ) {
        assert_eq!(molecule.atom(AtomId(0)).covalence(), Some(expected));
    }

    #[fixture]
    fn aromatic_ring() -> Molecule {
        // 3-membered C ring, each with 0 implicit H (valence 2 from two ring
        // bonds), aromatic system electrons [1, 2, 0].
        let carbon = AtomForm::from_element(Element::C).with_implicit_hydrogens(0_i64);
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![carbon.clone(), carbon.clone(), carbon],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(1)),
                (AtomId(2), AtomId(0), BondForm::from_order(1)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::from_electrons(vec![1, 2, 0]),
            )],
            ..Default::default()
        })
    }

    #[rstest]
    #[case::standard(AtomId(0), NumForm::Lit(3))] // av=1 → +1
    #[case::donor(AtomId(1), NumForm::Lit(2))] // av=2 (donated pair) → +0
    #[case::acceptor(AtomId(2), NumForm::Lit(2))] // av=0 → +0
    fn test_atom_view_covalence_aromatic(
        aromatic_ring: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(aromatic_ring.atom(atom).covalence(), Some(expected));
    }

    #[fixture]
    fn dative_pair() -> Molecule {
        // H₃N→BH₃: N (3 H) donates a pair to B (3 H). Localized valence plus
        // implicit hydrogens plus aromatic covalence is 3 for both; the dative
        // bond (donated on N, accepted on B) is excluded.
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N).with_implicit_hydrogens(3_i64),
                AtomForm::from_element(Element::B).with_implicit_hydrogens(3_i64),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        })
    }

    #[rstest]
    #[case::donor(AtomId(0), NumForm::Lit(3))] // donated pair excluded → v+h = 3
    #[case::acceptor(AtomId(1), NumForm::Lit(3))] // accepted pair excluded → v+h = 3
    fn test_atom_view_covalence_dative(
        dative_pair: Molecule,
        #[case] atom: AtomId,
        #[case] expected: NumForm,
    ) {
        assert_eq!(dative_pair.atom(atom).covalence(), Some(expected));
    }

    #[rstest]
    #[case::methane(mol_dsl!(r#"{:atoms ["C#h4#n0"]}"#), AtomId(0), Some(NumForm::Lit(4)))]
    #[case::ammonia(mol_dsl!(r#"{:atoms ["N#h3#n"]}"#), AtomId(0), Some(NumForm::Lit(4)))]
    #[case::water(mol_dsl!(r#"{:atoms ["O#h2#n2"]}"#), AtomId(0), Some(NumForm::Lit(4)))]
    #[case::ethene(
        mol_dsl!(r#"{:atoms ["C#h2#n0" "C#h2#n0"] :bonds [[0 1 "2"]]}"#),
        AtomId(0),
        Some(NumForm::Lit(3)),
    )]
    #[case::pyrrole_kekule(
        mol_dsl!(r#"{:atoms ["N#h#n" "C#h#n0" "C#h#n0"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        AtomId(0),
        Some(NumForm::Lit(4)),
    )]
    #[case::borane(mol_dsl!(r#"{:atoms ["B#h3#n0"]}"#), AtomId(0), Some(NumForm::Lit(3)))]
    #[case::radical_unpaired_excluded(
        mol_dsl!(r#"{:atoms ["C#h3#n0#u"]}"#),
        AtomId(0),
        Some(NumForm::Lit(3)),
    )]
    #[case::dative_donor(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::B)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        AtomId(0),
        Some(NumForm::Lit(4)),
    )]
    #[case::dative_acceptor(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::B)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        AtomId(1),
        Some(NumForm::Lit(4)),
    )]
    #[case::dative_ring_boron(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::B)
                    .with_implicit_hydrogens(0)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(1)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(1)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::N)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
            ],
            dative: vec![(vec![AtomId(3)], AtomId(0), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        AtomId(0),
        Some(NumForm::Lit(3)),
    )]
    #[case::hypervalent_dative_adduct(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::Si)
                    .with_implicit_hydrogens(0)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::N)
                    .with_implicit_hydrogens(3)
                    .with_lone_pairs(0),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(4), BondForm::from_order(1)),
            ],
            dative: vec![(vec![AtomId(5)], AtomId(0), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        AtomId(0),
        Some(NumForm::Lit(5)),
    )]
    #[case::multicenter_bond(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(0)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::from_electrons(vec![2, 2, 2]),
            )],
            ..Default::default()
        }),
        AtomId(0),
        Some(NumForm::Lit(2)),
    )]
    #[case::singleton_sets_normalized(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm {
                    element: ElementForm::Lit(Element::N),
                    implicit_hydrogens: NumForm::lit_set([2]),
                    lone_pairs: NumForm::lit_set([1]),
                    ..Default::default()
                },
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        AtomId(0),
        Some(NumForm::Lit(4)),
    )]
    #[case::undetermined_hydrogens(
        mol_dsl!(r#"{:atoms ["C#h*#n0"]}"#),
        AtomId(0),
        Some(NumForm::Undetermined),
    )]
    #[case::undetermined_lone_pairs(
        mol_dsl!(r#"{:atoms ["C#h3#n*"]}"#),
        AtomId(0),
        Some(NumForm::Undetermined),
    )]
    #[case::contradictory_hydrogens(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm {
                element: ElementForm::Lit(Element::C),
                implicit_hydrogens: NumForm::lit_set([]),
                lone_pairs: NumForm::Lit(0),
                ..Default::default()
            }],
            ..Default::default()
        }),
        AtomId(0),
        None,
    )]
    #[case::undetermined_hydrogens_contradictory_lone_pairs(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm {
                element: ElementForm::Lit(Element::C),
                implicit_hydrogens: NumForm::Undetermined,
                lone_pairs: NumForm::lit_set([]),
                ..Default::default()
            }],
            ..Default::default()
        }),
        AtomId(0),
        None,
    )]
    fn test_atom_view_steric_number(
        #[case] molecule: Molecule,
        #[case] atom: AtomId,
        #[case] expected: Option<NumForm>,
    ) {
        assert_eq!(molecule.atom(atom).steric_number(), expected);
    }

    #[rstest]
    fn test_atom_view_multicenter_degree() {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::from_electrons(vec![2, 2, 2]),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).multicenter_degree(),
            NumForm::Lit(2),
        );
    }

    #[rstest]
    fn test_atom_editor_view_attributes(attributes: AtomForm) {
        let editor = Molecule::from_entries(MoleculeEntries {
            atoms: vec![attributes.clone()],
            ..Default::default()
        })
        .edit();
        let fields = {
            let view = editor.atom(AtomId(0));
            (
                view.element(),
                view.isotope_mass(),
                view.charge(),
                view.implicit_hydrogens(),
                view.lone_pairs(),
                view.unpaired_electrons(),
            )
        };
        assert_eq!(
            fields,
            (
                &attributes.element,
                &attributes.isotope_mass,
                &attributes.charge,
                &attributes.implicit_hydrogens,
                &attributes.lone_pairs,
                &attributes.unpaired_electrons,
            )
        );
    }

    #[rstest]
    fn test_atom_view_mut_attributes_mut(mut molecule: Molecule, attributes: AtomForm) {
        {
            let mut view = molecule.atom_mut(AtomId(0));
            for expected in [attributes, AtomForm::default()] {
                *view.attributes_mut() = expected.clone();
                assert_eq!(
                    (
                        view.element(),
                        view.isotope_mass(),
                        view.charge(),
                        view.implicit_hydrogens(),
                        view.lone_pairs(),
                        view.unpaired_electrons()
                    ),
                    (
                        &expected.element,
                        &expected.isotope_mass,
                        &expected.charge,
                        &expected.implicit_hydrogens,
                        &expected.lone_pairs,
                        &expected.unpaired_electrons
                    ),
                );
            }
        }
        assert_eq!(molecule.atom(AtomId(0)).attributes(), &AtomForm::default());
    }

    #[rstest]
    fn test_atom_editor_view_mut_attributes_mut(molecule: Molecule, attributes: AtomForm) {
        let mut editor = molecule.edit();
        {
            let mut view = editor.atom_mut(AtomId(0));
            for expected in [attributes, AtomForm::default()] {
                *view.attributes_mut() = expected.clone();
                assert_eq!(
                    (
                        view.element(),
                        view.isotope_mass(),
                        view.charge(),
                        view.implicit_hydrogens(),
                        view.lone_pairs(),
                        view.unpaired_electrons()
                    ),
                    (
                        &expected.element,
                        &expected.isotope_mass,
                        &expected.charge,
                        &expected.implicit_hydrogens,
                        &expected.lone_pairs,
                        &expected.unpaired_electrons
                    ),
                );
            }
        }
        assert_eq!(editor.atom(AtomId(0)).attributes(), &AtomForm::default());
    }

    #[rstest]
    #[case::singleton(vec![NumForm::lit_set([2])], Some(NumForm::Lit(2)))]
    #[case::empty(vec![], Some(NumForm::Lit(0)))]
    #[case::unknown(vec![NumForm::Undetermined], Some(NumForm::Undetermined))]
    #[case::bottom(vec![NumForm::lit_set([])], None)]
    #[case::unknown_then_bottom(vec![NumForm::Undetermined, NumForm::lit_set([])], None)]
    #[case::bottom_then_unknown(vec![NumForm::lit_set([]), NumForm::Undetermined], None)]
    fn test_atom_view_valence_normalization(
        #[case] orders: Vec<NumForm>,
        #[case] expected: Option<NumForm>,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); orders.len() + 1],
            bonds: orders
                .into_iter()
                .enumerate()
                .map(|(i, order)| {
                    (
                        AtomId(0),
                        AtomId(i as u32 + 1),
                        BondForm {
                            order,
                            ..Default::default()
                        },
                    )
                })
                .collect(),
            ..Default::default()
        });
        let atom = molecule.atom(AtomId(0));
        assert_eq!(atom.valence(), expected);
        assert_eq!(
            atom.constraints().derived(AtomConstraintKey::Valence),
            expected.map(AtomConstraintForm::Valence)
        );
    }

    #[rstest]
    #[case::hydrogen(ElementForm::lit_set([Element::H]), Some(NumForm::Lit(0)), Some(NumForm::Lit(1)))]
    #[case::unknown(
        ElementForm::Undetermined,
        Some(NumForm::Lit(1)),
        Some(NumForm::Undetermined)
    )]
    #[case::bottom(ElementForm::lit_set([]), None, None)]
    fn test_atom_view_heavy_atom_degree_normalization(
        #[case] neighbor: ElementForm,
        #[case] heavy: Option<NumForm>,
        #[case] hydrogens: Option<NumForm>,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C).with_implicit_hydrogens(0),
                AtomForm {
                    element: neighbor,
                    ..Default::default()
                },
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let atom = molecule.atom(AtomId(0));
        assert_eq!(atom.heavy_atom_degree(), heavy);
        assert_eq!(atom.heavy_atom_valence(), heavy);
        assert_eq!(atom.total_hydrogens(), hydrogens);
    }
}
