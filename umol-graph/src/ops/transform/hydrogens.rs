//! Transformations between explicit and implicit hydrogen representations.

use std::collections::BTreeSet;
use std::iter;

use thiserror::Error;
use umol_chem::element::Element;
use umol_graph_ir::ir::{
    AddBond, AtomConstraintForm, AtomConstraintKey, AtomForm, AtomHandle, AtomId, BondForm,
    BondHandle, BondId, Constraint, Edit, Edits, ElementForm, Entity, Lattice, Molecule,
    MoleculeConstraint, NumForm, RelationalConstraint, StereoAtomHandle, StereoBondHandle,
    StereoLigand, StereoLigandKind,
};

use crate::ops::transform::Transformer;

/// Explicit hydrogen-atom filter for hydrogen folding.
///
/// `None` is unrestricted; an empty set selects nothing. Sets do not specify
/// processing order.
///
/// This is an open selection value. Construction does not check atom ids against
/// a molecule. The executing transformer checks them before indexing or mutation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FoldHydrogensSelection {
    pub hydrogens: Option<BTreeSet<AtomId>>,
}

impl FoldHydrogensSelection {
    /// Whether the supplied atom id satisfies this selection.
    ///
    /// This predicate does not look up ids in a molecule or check hydrogen
    /// eligibility.
    ///
    /// # Semantic properties
    ///
    /// `None` accepts every atom id. An empty set rejects every atom id.
    pub fn matches(&self, atom: AtomId) -> bool {
        self.hydrogens
            .as_ref()
            .is_none_or(|hydrogens| hydrogens.contains(&atom))
    }
}

/// A hydrogen collapse that cannot preserve its affected count or stereo frame.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum FoldHydrogensError {
    #[error("hydrogen selection references unavailable atom {atom}")]
    InvalidAtom { atom: AtomId },
    #[error("atom {atom} is not an eligible ordinary hydrogen to fold")]
    IneligibleHydrogen { atom: AtomId },
    #[error("partner {partner} of hydrogen {hydrogen} has a non-concrete implicit-hydrogen count")]
    NonConcretePartnerHydrogenCount {
        hydrogen: AtomId,
        partner: AtomId,
        value: NumForm,
    },
    #[error("atom {atom} has negative implicit-hydrogen count {count}")]
    NegativeImplicitHydrogenCount { atom: AtomId, count: i64 },
    #[error("folding hydrogen {hydrogen} would repeat an implicit-hydrogen ligand in {entity}")]
    StereoHydrogenConflict { entity: Entity, hydrogen: AtomId },
}

/// Folds ordinary explicit hydrogens into their partners' implicit-hydrogen counts.
///
/// An eligible hydrogen has concrete default attributes, one ordinary single bond,
/// a known non-hydrogen partner, and no constraints or non-stereo relation membership.
/// Isotope labels, non-default atom or bond state, stereo sites, and explicit
/// molecule-constraint references prevent collapse. With an unrestricted selection,
/// non-hydrogens, ineligible hydrogens, and hydrogens on partners with non-literal
/// counts remain unchanged. With an explicit hydrogen set, every named atom id must
/// exist and be an eligible ordinary hydrogen with a concrete partner count.
///
/// Localized valence and degree assertions decrease with the removed bonds, using
/// the existing numeric-form arithmetic. Total and ring assertions are unchanged.
/// Actual stereo ligands become virtual hydrogens in their stored positions;
/// configurations and stereo constraints are preserved. Scalar stereo assertions
/// are unchanged.
/// Molecule-level predicates receive reference compaction only.
///
/// # Errors
///
/// With an explicit selection, reports out-of-range atom ids, explicitly named
/// atoms that are not eligible ordinary hydrogens, and explicitly named eligible
/// hydrogens whose partners have non-literal counts. For any affected partner,
/// reports a negative literal count or a fold that would require repeated
/// implicit-hydrogen ligands in a stereo frame.
/// All rejections precede mutation. Consuming failure drops the input; in-place
/// failure leaves it unchanged. Iteration lazily yields one independent result
/// on success and no result on rejection.
///
/// # Semantic properties
///
/// Every successful result preserves molecule representation integrity. Unrestricted
/// folding is unchanged by another application under exact representation equality;
/// explicit selections are not generally idempotent because removing hydrogens
/// compacts atom ids.
/// With literal elements and hydrogen counts, the number of hydrogen atoms plus
/// the sum of implicit-hydrogen counts is conserved. Retained atoms preserve their
/// total valence, degree, and hydrogen readings under the surviving atom correspondence.
///
/// Atom and bond identities are removed, so no general inverse or lossless
/// roundtrip with hydrogen unfolding is promised.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HydrogenFolder {
    selection: FoldHydrogensSelection,
}

impl HydrogenFolder {
    /// Store an explicit hydrogen selection for folding.
    ///
    /// Atom ids are checked against each input molecule during transformation.
    pub fn new(selection: FoldHydrogensSelection) -> Self {
        Self { selection }
    }

    fn plan_transform(&self, molecule: &Molecule) -> Result<Edits, FoldHydrogensError> {
        if let Some(selected) = &self.selection.hydrogens {
            let atom_count = molecule.atoms().count();
            for &atom in selected {
                if atom.index() >= atom_count {
                    return Err(FoldHydrogensError::InvalidAtom { atom });
                }
            }
            if selected.is_empty() {
                return Ok(Edits::new());
            }
        }

        let mut protected_atoms = Vec::new();
        let mut protected_bonds = Vec::new();
        for constraint in molecule.constraints().iter() {
            collect_topology_references(constraint, &mut protected_atoms, &mut protected_bonds);
        }
        protected_atoms.sort_unstable();
        protected_atoms.dedup();
        protected_bonds.sort_unstable();
        protected_bonds.dedup();

        let ordinary_hydrogen = AtomForm::from_element(Element::H).into_concrete();
        let ordinary_bond = BondForm::from_order(1).into_concrete();

        if let Some(selected) = &self.selection.hydrogens {
            for &hydrogen in selected {
                let mut neighbors = molecule.atom(hydrogen).neighbors();
                let (Some(neighbor), None) = (neighbors.next(), neighbors.next()) else {
                    return Err(FoldHydrogensError::IneligibleHydrogen { atom: hydrogen });
                };
                let partner = neighbor.atom_id();
                let bond = neighbor.bond_id();
                if !is_eligible_hydrogen(
                    molecule,
                    hydrogen,
                    bond,
                    &ordinary_hydrogen,
                    &ordinary_bond,
                    &protected_atoms,
                    &protected_bonds,
                ) || !is_foldable_partner_element(molecule.atom(partner).element())
                {
                    return Err(FoldHydrogensError::IneligibleHydrogen { atom: hydrogen });
                }
                let partner_hydrogens = molecule.atom(partner).implicit_hydrogens();
                if !matches!(partner_hydrogens, NumForm::Lit(_)) {
                    return Err(FoldHydrogensError::NonConcretePartnerHydrogenCount {
                        hydrogen,
                        partner,
                        value: partner_hydrogens.clone(),
                    });
                }
            }
        }

        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut counts = Vec::new();
        let mut valences = Vec::new();
        let mut degrees = Vec::new();
        for atom in molecule.atoms().iter() {
            if !is_foldable_partner_element(atom.element()) {
                continue;
            }
            let NumForm::Lit(count) = atom.implicit_hydrogens() else {
                continue;
            };
            let start = atoms.len();
            for neighbor in atom.neighbors() {
                let hydrogen = neighbor.atom_id();
                let bond = neighbor.bond_id();
                if !self.selection.matches(hydrogen)
                    || !is_eligible_hydrogen(
                        molecule,
                        hydrogen,
                        bond,
                        &ordinary_hydrogen,
                        &ordinary_bond,
                        &protected_atoms,
                        &protected_bonds,
                    )
                {
                    continue;
                }
                atoms.push(hydrogen);
                bonds.push(BondHandle::Id(bond));
            }
            let added = (atoms.len() - start) as i64;
            if added == 0 {
                continue;
            }
            if *count < 0 {
                return Err(FoldHydrogensError::NegativeImplicitHydrogenCount {
                    atom: atom.id(),
                    count: *count,
                });
            }
            if count + added > 1 {
                let entity = molecule
                    .stereo_atoms()
                    .at_id(atom.id())
                    .map(Entity::StereoAtom)
                    .or_else(|| {
                        molecule
                            .stereo_bonds()
                            .incident_as_site_ids(atom.id())
                            .next()
                            .map(Entity::StereoBond)
                    });
                if let Some(entity) = entity {
                    return Err(FoldHydrogensError::StereoHydrogenConflict {
                        entity,
                        hydrogen: atoms[start],
                    });
                }
            }
            counts.push((
                AtomHandle::Id(atom.id()),
                NumForm::Lit(*count),
                NumForm::Lit(count + added),
            ));
            let constraints = &atom.attributes().constraints;
            if let Some(old @ AtomConstraintForm::Valence(value)) =
                constraints.get(AtomConstraintKey::Valence)
            {
                valences.push((
                    AtomHandle::Id(atom.id()),
                    Some(old.clone()),
                    Some(AtomConstraintForm::valence(value - added)),
                ));
            }
            if let Some(old @ AtomConstraintForm::Degree(value)) =
                constraints.get(AtomConstraintKey::Degree)
            {
                degrees.push((
                    AtomHandle::Id(atom.id()),
                    Some(old.clone()),
                    Some(AtomConstraintForm::degree(value - added)),
                ));
            }
        }
        let mut edits = Edits::new();
        if atoms.is_empty() {
            return Ok(edits);
        }
        atoms.sort_unstable();
        edits.modify_atom_implicit_hydrogens(counts);
        for (key, changes) in [
            (AtomConstraintKey::Valence, valences),
            (AtomConstraintKey::Degree, degrees),
        ] {
            if !changes.is_empty() {
                edits.modify_atom_constraints(key, changes);
            }
        }
        for stereo in molecule.stereo_atoms().iter() {
            if let Some(new) = fold_ligands(
                molecule,
                Entity::StereoAtom(stereo.id()),
                stereo.ligand_ids(),
                &atoms,
            )? {
                edits.push(Edit::ReplaceStereoAtomLigands {
                    id: StereoAtomHandle::Id(stereo.id()),
                    old: stereo
                        .ligand_ids()
                        .iter()
                        .map(|l| (AtomHandle::Id(l.atom_id), l.kind))
                        .collect(),
                    new,
                });
            }
        }
        for stereo in molecule.stereo_bonds().iter() {
            if let Some(new) = fold_ligands(
                molecule,
                Entity::StereoBond(stereo.id()),
                stereo.ligand_ids(),
                &atoms,
            )? {
                edits.push(Edit::ReplaceStereoBondLigands {
                    id: StereoBondHandle::Id(stereo.id()),
                    old: stereo
                        .ligand_ids()
                        .iter()
                        .map(|l| (AtomHandle::Id(l.atom_id), l.kind))
                        .collect(),
                    new,
                });
            }
        }
        edits.remove_topology(atoms.into_iter().map(AtomHandle::Id).collect(), bonds);
        Ok(edits)
    }
}

impl Transformer for HydrogenFolder {
    type Error = FoldHydrogensError;

    fn transform(&self, molecule: Molecule) -> Result<Molecule, Self::Error> {
        let edits = self.plan_transform(&molecule)?;
        if edits.is_empty() {
            return Ok(molecule);
        }
        Ok(molecule
            .apply(edits)
            .expect("hydrogen folding plan applies and preserves molecule integrity"))
    }

    fn transform_into(&self, molecule: &mut Molecule) -> Result<(), Self::Error> {
        let edits = self.plan_transform(molecule)?;
        if !edits.is_empty() {
            molecule.mutate(edits);
        }
        Ok(())
    }

    fn transform_iter<'a>(&'a self, molecule: &'a Molecule) -> impl Iterator<Item = Molecule> + 'a {
        iter::once_with(move || self.transform(molecule.clone()).ok()).flatten()
    }
}

fn is_foldable_partner_element(element: &ElementForm) -> bool {
    match element {
        ElementForm::Undetermined | ElementForm::Lit(Element::H) => false,
        ElementForm::Lit(_) => true,
        element => ElementForm::not(Element::H).matches(element),
    }
}

fn is_eligible_hydrogen(
    molecule: &Molecule,
    hydrogen: AtomId,
    bond: BondId,
    ordinary_hydrogen: &AtomForm,
    ordinary_bond: &BondForm,
    protected_atoms: &[AtomId],
    protected_bonds: &[BondId],
) -> bool {
    let atom = molecule.atom(hydrogen);
    atom.attributes() == ordinary_hydrogen
        && molecule.bond(bond).attributes() == ordinary_bond
        && atom.neighbors().len() == 1
        && protected_atoms.binary_search(&hydrogen).is_err()
        && protected_bonds.binary_search(&bond).is_err()
        && !molecule.dative_bonds().has_incident(hydrogen)
        && !molecule.aromatic_systems().has_incident(hydrogen)
        && !molecule.multicenter_bonds().has_incident(hydrogen)
        && !molecule.noncovalent_bonds().has_incident(hydrogen)
        && !molecule.stereo_atoms().is_at(hydrogen)
        && !molecule.stereo_bonds().is_at(bond)
}

fn fold_ligands(
    molecule: &Molecule,
    entity: Entity,
    ligands: &[StereoLigand],
    removed: &[AtomId],
) -> Result<Option<Vec<(AtomHandle, StereoLigandKind)>>, FoldHydrogensError> {
    if !ligands
        .iter()
        .any(|l| l.kind == StereoLigandKind::Atom && removed.binary_search(&l.atom_id).is_ok())
    {
        return Ok(None);
    }
    let mut new = Vec::with_capacity(ligands.len());
    for ligand in ligands {
        if ligand.kind != StereoLigandKind::Atom || removed.binary_search(&ligand.atom_id).is_err()
        {
            new.push((AtomHandle::Id(ligand.atom_id), ligand.kind));
            continue;
        }
        let partner = molecule
            .atom(ligand.atom_id)
            .neighbors()
            .next()
            .expect("eligible hydrogen has one neighbor")
            .atom_id();
        let replacement = (AtomHandle::Id(partner), StereoLigandKind::ImplicitHydrogen);
        if new.contains(&replacement)
            || ligands.contains(&StereoLigand::new(
                partner,
                StereoLigandKind::ImplicitHydrogen,
            ))
        {
            return Err(FoldHydrogensError::StereoHydrogenConflict {
                entity,
                hydrogen: ligand.atom_id,
            });
        }
        new.push(replacement);
    }
    Ok(Some(new))
}

fn collect_topology_references(
    constraint: &Constraint,
    atoms: &mut Vec<AtomId>,
    bonds: &mut Vec<BondId>,
) {
    match constraint {
        Constraint::Atom(atom, _) => atoms.push(*atom),
        Constraint::Bond(bond, _) => bonds.push(*bond),
        Constraint::And(items) | Constraint::Or(items) => {
            for item in items {
                collect_topology_references(item, atoms, bonds);
            }
        }
        Constraint::Not(item) => collect_topology_references(item, atoms, bonds),
        Constraint::Molecule(item) => match item {
            MoleculeConstraint::ChargeSum {
                atoms: Some(ids), ..
            }
            | MoleculeConstraint::UnpairedElectronCoupling {
                atoms: Some(ids), ..
            } => atoms.extend(ids),
            MoleculeConstraint::Path { start, end, .. } => atoms.extend([*start, *end]),
            MoleculeConstraint::BondOrderSum {
                bonds: Some(ids), ..
            } => bonds.extend(ids),
            MoleculeConstraint::ChargeSum { atoms: None, .. }
            | MoleculeConstraint::UnpairedElectronCoupling { atoms: None, .. }
            | MoleculeConstraint::Connected
            | MoleculeConstraint::BondOrderSum { bonds: None, .. } => {}
        },
        Constraint::Relational(item) => match item {
            RelationalConstraint::DativeBondDonors { atoms: ids, .. }
            | RelationalConstraint::DativeBondContainsAllDonors { atoms: ids, .. }
            | RelationalConstraint::AromaticSystemAtoms { atoms: ids, .. }
            | RelationalConstraint::AromaticSystemContainsAll { atoms: ids, .. }
            | RelationalConstraint::MulticenterBondAtoms { atoms: ids, .. }
            | RelationalConstraint::MulticenterBondContainsAll { atoms: ids, .. }
            | RelationalConstraint::StereoAtomLigands { atoms: ids, .. }
            | RelationalConstraint::StereoBondLigands { atoms: ids, .. } => atoms.extend(ids),
            RelationalConstraint::NoncovalentBondEnds { atoms: ids, .. } => atoms.extend(ids),
            RelationalConstraint::DativeBondDonor { atom, .. }
            | RelationalConstraint::DativeBondAcceptor { atom, .. }
            | RelationalConstraint::AromaticSystemContains { atom, .. }
            | RelationalConstraint::MulticenterBondContains { atom, .. }
            | RelationalConstraint::NoncovalentBondContains { atom, .. }
            | RelationalConstraint::StereoAtomSite { atom, .. }
            | RelationalConstraint::StereoAtomContains { atom, .. }
            | RelationalConstraint::StereoBondContains { atom, .. } => atoms.push(*atom),
            RelationalConstraint::DativeBondParallels { parallel: bond, .. }
            | RelationalConstraint::StereoBondSite { bond, .. } => bonds.push(*bond),
            RelationalConstraint::DativeBondAllDonors { .. }
            | RelationalConstraint::DativeBondAnyDonor { .. }
            | RelationalConstraint::DativeBondAcceptorSatisfies { .. }
            | RelationalConstraint::AromaticSystemAllAtoms { .. }
            | RelationalConstraint::AromaticSystemAnyAtom { .. }
            | RelationalConstraint::MulticenterBondAllAtoms { .. }
            | RelationalConstraint::MulticenterBondAnyAtom { .. }
            | RelationalConstraint::NoncovalentBondEndsSatisfy { .. }
            | RelationalConstraint::StereoAtomAllLigands { .. }
            | RelationalConstraint::StereoAtomAnyLigand { .. }
            | RelationalConstraint::StereoBondAllLigands { .. }
            | RelationalConstraint::StereoBondAnyLigand { .. } => {}
        },
        Constraint::DativeBond(..)
        | Constraint::AromaticSystem(..)
        | Constraint::MulticenterBond(..)
        | Constraint::NoncovalentBond(..)
        | Constraint::StereoAtom(..)
        | Constraint::StereoBond(..) => {}
    }
}

/// Partner-atom filter for hydrogen unfolding.
///
/// `None` is unrestricted; an empty set selects nothing. Sets do not specify
/// processing order.
///
/// This is an open selection value. Construction does not check atom ids against
/// a molecule. The executing transformer checks them before indexing or mutation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UnfoldHydrogensSelection {
    pub partners: Option<BTreeSet<AtomId>>,
}

impl UnfoldHydrogensSelection {
    /// Whether the supplied partner atom id satisfies this selection.
    ///
    /// This predicate does not look up ids in a molecule or read hydrogen counts.
    ///
    /// # Semantic properties
    ///
    /// `None` accepts every atom id. An empty set rejects every atom id.
    pub fn matches(&self, atom: AtomId) -> bool {
        self.partners
            .as_ref()
            .is_none_or(|partners| partners.contains(&atom))
    }
}

/// A hydrogen expansion that cannot preserve its affected count or stereo frame.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
pub enum UnfoldHydrogensError {
    #[error("hydrogen selection references unavailable atom {atom}")]
    InvalidAtom { atom: AtomId },
    #[error("atom {atom} has a non-concrete implicit-hydrogen count")]
    NonConcreteHydrogenCount { atom: AtomId, value: NumForm },
    #[error("atom {atom} has negative implicit-hydrogen count {count}")]
    NegativeImplicitHydrogenCount { atom: AtomId, count: i64 },
    #[error("implicit-hydrogen ligand on atom {atom} in {entity} has a non-concrete count")]
    NonConcreteStereoHydrogenCount {
        entity: Entity,
        atom: AtomId,
        value: NumForm,
    },
    #[error(
        "atom {atom} has implicit-hydrogen count {implicit_hydrogens} but {virtual_hydrogens} virtual hydrogens in {entity}"
    )]
    StereoHydrogenCountMismatch {
        entity: Entity,
        atom: AtomId,
        implicit_hydrogens: i64,
        virtual_hydrogens: usize,
    },
}

/// Expands literal implicit-hydrogen counts into ordinary hydrogen atoms and single bonds.
///
/// Each selected partner with a positive literal count produces that many concrete
/// default hydrogens and bonds, appended in partner-atom order, and becomes literal zero.
/// Selected partners with literal count zero remain unchanged. With an unrestricted
/// selection, non-literal counts remain unchanged unless they back a virtual hydrogen
/// in a stereo frame. With an explicit partner set, every named atom id must exist and
/// have a concrete literal count.
/// All existing entities retain their identities; unrelated fields are unchanged.
///
/// Localized valence and degree assertions increase with the added bonds, using
/// the existing numeric-form arithmetic. Total and ring assertions are unchanged.
/// Virtual hydrogen ligands on selected partners become actual ligands in the same
/// stored positions; configurations and frame-relative constraints are preserved.
/// Unselected endpoints of a stereo bond retain their virtual hydrogen ligands.
/// Scalar stereo assertions and molecule-level predicates are unchanged.
///
/// # Errors
///
/// With an explicit selection, reports out-of-range atom ids and explicitly named
/// partners with non-literal counts. Within the selected partners, reports any
/// negative literal implicit-hydrogen count, a non-literal count backing a virtual
/// hydrogen, or a disagreement between a selected stereo partner's literal count
/// and the number of virtual hydrogen ligands at that stereo-atom site or
/// stereo-bond endpoint.
/// All rejections precede mutation. Consuming failure drops the input; in-place
/// failure leaves it unchanged. Iteration lazily yields one independent result
/// on success and no result on rejection.
///
/// # Semantic properties
///
/// Every successful result preserves molecule representation integrity and is
/// unchanged by another application with the same selection under exact
/// representation equality.
/// With literal elements and hydrogen counts, the number of hydrogen atoms plus
/// the sum of implicit-hydrogen counts is conserved. Existing atoms preserve their
/// total valence, degree, and hydrogen readings at their original ids.
///
/// Unfolding followed by folding restores the exact stored representation when
/// no explicit hydrogen is initially eligible for folding, all hydrogen counts
/// are nonnegative literals, positive counts belong to known non-hydrogen partners,
/// affected localized valence/degree assertions are literal or absent, and stereo
/// frames and assertions are compatible with the hydrogen counts.
/// No general inverse or lossless roundtrip with hydrogen folding is promised.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HydrogenUnfolder {
    selection: UnfoldHydrogensSelection,
}

impl HydrogenUnfolder {
    /// Store an explicit partner selection for unfolding.
    ///
    /// Atom ids are checked against each input molecule during transformation.
    pub fn new(selection: UnfoldHydrogensSelection) -> Self {
        Self { selection }
    }

    fn plan_transform(&self, molecule: &Molecule) -> Result<Edits, UnfoldHydrogensError> {
        if let Some(selected) = &self.selection.partners {
            let atom_count = molecule.atoms().count();
            for &atom in selected {
                if atom.index() >= atom_count {
                    return Err(UnfoldHydrogensError::InvalidAtom { atom });
                }
            }
            if selected.is_empty() {
                return Ok(Edits::new());
            }
        }

        let ordinary_hydrogen = AtomForm::from_element(Element::H).into_concrete();
        let ordinary_bond = BondForm::from_order(1).into_concrete();
        let has_stereo = molecule.has_stereo_atoms() || molecule.has_stereo_bonds();
        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut hydrogens = Vec::new();
        let mut counts = Vec::new();
        let mut valences = Vec::new();
        let mut degrees = Vec::new();
        let mut first_non_concrete: Option<(AtomId, NumForm)> = None;
        for atom in molecule.atoms().iter() {
            if !self.selection.matches(atom.id()) {
                continue;
            }
            let NumForm::Lit(count) = atom.implicit_hydrogens() else {
                if self.selection.partners.is_some() && first_non_concrete.is_none() {
                    first_non_concrete = Some((atom.id(), atom.implicit_hydrogens().clone()));
                }
                continue;
            };
            if *count < 0 {
                return Err(UnfoldHydrogensError::NegativeImplicitHydrogenCount {
                    atom: atom.id(),
                    count: *count,
                });
            }
            if *count == 0 {
                continue;
            }
            if has_stereo && *count == 1 {
                hydrogens.push((atom.id(), atoms.len()));
            }
            for _ in 0..*count {
                bonds.push(AddBond {
                    endpoints: [AtomHandle::Id(atom.id()), AtomHandle::New(atoms.len())],
                    attributes: ordinary_bond.clone(),
                });
                atoms.push(ordinary_hydrogen.clone());
            }
            counts.push((
                AtomHandle::Id(atom.id()),
                NumForm::Lit(*count),
                NumForm::Lit(0),
            ));
            let constraints = &atom.attributes().constraints;
            if let Some(old @ AtomConstraintForm::Valence(value)) =
                constraints.get(AtomConstraintKey::Valence)
            {
                valences.push((
                    AtomHandle::Id(atom.id()),
                    Some(old.clone()),
                    Some(AtomConstraintForm::valence(value + *count)),
                ));
            }
            if let Some(old @ AtomConstraintForm::Degree(value)) =
                constraints.get(AtomConstraintKey::Degree)
            {
                degrees.push((
                    AtomHandle::Id(atom.id()),
                    Some(old.clone()),
                    Some(AtomConstraintForm::degree(value + *count)),
                ));
            }
        }
        let mut edits = Edits::new();
        if !atoms.is_empty() {
            edits.push(Edit::AddAtoms { atoms });
            edits.push(Edit::AddBonds { bonds });
            edits.modify_atom_implicit_hydrogens(counts);
            for (key, changes) in [
                (AtomConstraintKey::Valence, valences),
                (AtomConstraintKey::Degree, degrees),
            ] {
                if !changes.is_empty() {
                    edits.modify_atom_constraints(key, changes);
                }
            }
        }
        for stereo in molecule.stereo_atoms().iter() {
            if let Some(new) = unfold_ligands(
                molecule,
                Entity::StereoAtom(stereo.id()),
                &[stereo.site_id()],
                stereo.ligand_ids(),
                &self.selection,
                &hydrogens,
            )? {
                edits.push(Edit::ReplaceStereoAtomLigands {
                    id: StereoAtomHandle::Id(stereo.id()),
                    old: stereo
                        .ligand_ids()
                        .iter()
                        .map(|l| (AtomHandle::Id(l.atom_id), l.kind))
                        .collect(),
                    new,
                });
            }
        }
        for stereo in molecule.stereo_bonds().iter() {
            if let Some(new) = unfold_ligands(
                molecule,
                Entity::StereoBond(stereo.id()),
                &stereo.site().atom_ids(),
                stereo.ligand_ids(),
                &self.selection,
                &hydrogens,
            )? {
                edits.push(Edit::ReplaceStereoBondLigands {
                    id: StereoBondHandle::Id(stereo.id()),
                    old: stereo
                        .ligand_ids()
                        .iter()
                        .map(|l| (AtomHandle::Id(l.atom_id), l.kind))
                        .collect(),
                    new,
                });
            }
        }
        if let Some((atom, value)) = first_non_concrete {
            return Err(UnfoldHydrogensError::NonConcreteHydrogenCount { atom, value });
        }
        Ok(edits)
    }
}

impl Transformer for HydrogenUnfolder {
    type Error = UnfoldHydrogensError;

    fn transform(&self, molecule: Molecule) -> Result<Molecule, Self::Error> {
        let edits = self.plan_transform(&molecule)?;
        if edits.is_empty() {
            return Ok(molecule);
        }
        Ok(molecule
            .apply(edits)
            .expect("hydrogen unfolding plan applies and preserves molecule integrity"))
    }

    fn transform_into(&self, molecule: &mut Molecule) -> Result<(), Self::Error> {
        let edits = self.plan_transform(molecule)?;
        if !edits.is_empty() {
            molecule.mutate(edits);
        }
        Ok(())
    }

    fn transform_iter<'a>(&'a self, molecule: &'a Molecule) -> impl Iterator<Item = Molecule> + 'a {
        iter::once_with(move || self.transform(molecule.clone()).ok()).flatten()
    }
}

fn unfold_ligands(
    molecule: &Molecule,
    entity: Entity,
    sites: &[AtomId],
    ligands: &[StereoLigand],
    selection: &UnfoldHydrogensSelection,
    hydrogens: &[(AtomId, usize)],
) -> Result<Option<Vec<(AtomHandle, StereoLigandKind)>>, UnfoldHydrogensError> {
    let mut changed = false;
    for &atom in sites {
        if !selection.matches(atom) {
            continue;
        }
        let virtual_hydrogens = ligands
            .iter()
            .filter(|l| l.atom_id == atom && l.kind == StereoLigandKind::ImplicitHydrogen)
            .count();
        let value = molecule.atom(atom).implicit_hydrogens();
        match value {
            NumForm::Lit(count) if *count != virtual_hydrogens as i64 => {
                return Err(UnfoldHydrogensError::StereoHydrogenCountMismatch {
                    entity,
                    atom,
                    implicit_hydrogens: *count,
                    virtual_hydrogens,
                });
            }
            NumForm::Lit(_) => {}
            _ if virtual_hydrogens != 0 => {
                return Err(UnfoldHydrogensError::NonConcreteStereoHydrogenCount {
                    entity,
                    atom,
                    value: value.clone(),
                });
            }
            _ => {}
        }
        changed |= virtual_hydrogens != 0;
    }
    if !changed {
        return Ok(None);
    }
    Ok(Some(
        ligands
            .iter()
            .map(|ligand| {
                if ligand.kind == StereoLigandKind::ImplicitHydrogen
                    && selection.matches(ligand.atom_id)
                {
                    let index = hydrogens
                        .binary_search_by_key(&ligand.atom_id, |&(atom, _)| atom)
                        .expect("each selected virtual hydrogen has a planned replacement");
                    (AtomHandle::New(hydrogens[index].1), StereoLigandKind::Atom)
                } else {
                    (AtomHandle::Id(ligand.atom_id), ligand.kind)
                }
            })
            .collect(),
    ))
}

#[cfg(test)]
mod tests;
