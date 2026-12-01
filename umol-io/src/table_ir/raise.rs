//! TableIR → `umol_graph_ir::Molecule` raise.
//!
//! Implements `TryIntoIr<Molecule> for &Molecule` (and the per-atom and
//! per-bond analogues). Table IR fields copy to `Lit` / `Undetermined`; IO
//! raise applies fixed IO ground semantics for resolution.
//! Non-aromatic atom assertions are emitted only next to aromatic table bonds.
//! Single covalent bonds between aromatic table atoms carry non-aromatic assertions.
//! Standalone atom conversion has no bond context and emits only positive
//! aromatic assertions.
//! Explicit frames, MOL wedges, and bond configurations become stereo entities.
//! Missing ligand kinds remain Virtual; raw MOL parity is ignored.

use std::any::Any;
use std::cell::OnceCell;
use std::collections::HashSet;

use smallvec::SmallVec;
use thiserror::Error;
use umol_graph_ir::ir::{
    AromaticValenceForm, AtomConstraintForm, AtomForm, AtomId, BondConstraintForm, BondForm,
    BondId, BooleanForm, Constraints, DativeBondForm, ElementForm, IsotopeMassForm, Lattice,
    Molecule, MoleculeEntries, MoleculeIntegrityError, MulticenterBondForm, NoncovalentBondForm,
    NumForm, StereoAtomForm, StereoBondForm, StereoCoset, StereoKind, StereoLigand,
    StereoLigandKind, TryIntoIr, UnpairedElectronsForm,
};
use umol_perm::{ClassKey, Permutation};
use umol_utils::error::UmolError;

use crate::table_ir::atom::Atom as TableAtom;
use crate::table_ir::bond::{
    Bond as TableBond, BondDonation as TableBondDonation, BondOrder as TableBondOrder,
};
use crate::table_ir::raise::utils::coset_from_wedge_winding;
use crate::table_ir::{
    AtomNeighbors, BondConfiguration, BondRelation, Molecule as TableMolecule, StereoBond,
    StereoLigand as TableStereoLigand, Winding,
};

mod utils;

use utils::{
    double_bond_partner, has_either_wedge, noncovalent_kind, tetrahedral_ligand_ordering,
    validate_tetrahedral_geometry, wedge_bond_neighbors,
};

/// Error variants for TableIR -> Molecule raise.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum RaiseError {
    #[error(transparent)]
    MoleculeEntries(#[from] MoleculeIntegrityError),
    #[error("tetrahedral stereo at atom {atom} with {count} ligands, expected 3 or 4 ligands")]
    TetrahedralLigandCount { atom: usize, count: usize },
    #[error("stereo bond index {bond} is out of bounds")]
    StereoBondIndexOutOfBounds { bond: u32 },
    #[error("unsupported stereo bond site {bond}")]
    UnsupportedStereoBond { bond: u32 },
    #[error("invalid reference atom {atom} for stereo bond {bond}")]
    InvalidStereoBondReference { bond: u32, atom: u32 },
    #[error("duplicate stereo bond site {bond}")]
    DuplicateStereoBond { bond: u32 },
    #[error("inconsistent wedge bonds at atom {atom}")]
    WedgeConflict { atom: usize },
    #[error("wedge coordinates at atom {atom} do not determine a configuration")]
    DegenerateWedgeGeometry { atom: usize },
}

impl UmolError for RaiseError {
    fn as_any(&self) -> &dyn Any {
        self
    }
}

impl TryIntoIr<Molecule> for &TableMolecule {
    type Context = ();
    type Error = RaiseError;

    fn try_into_ir(self, context: &Self::Context) -> Result<Molecule, RaiseError> {
        let neighbors = OnceCell::new();
        let has_wedges = self.bonds.iter().any(|bond| bond.wedge.is_some());
        let mut frames: Vec<_> = self.stereo_bonds.iter().collect();
        frames.sort_unstable_by_key(|frame| frame.bond);
        let mut frames = frames.into_iter().peekable();
        let mut stereo_atoms = Vec::new();
        let mut atoms: Vec<AtomForm> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(atom_idx, table_atom)| {
                let atom = table_atom.try_into_ir(context)?;
                if has_wedges {
                    if let Some((ligands, stereo)) =
                        raise_tetrahedral_stereo(self, &neighbors, atom_idx)?
                    {
                        stereo_atoms.push((AtomId::from(atom_idx), ligands, stereo));
                    }
                }
                Ok(atom)
            })
            .collect::<Result<_, RaiseError>>()?;

        let mut bonds = Vec::new();
        let mut dative_bonds: Vec<(Vec<AtomId>, AtomId, DativeBondForm)> = Vec::new();
        let mut noncovalent_bonds = Vec::new();
        let mut stereo_bonds = Vec::new();
        for (bond_idx, b) in self.bonds.iter().enumerate() {
            let stereo =
                if let Some(frame) = frames.next_if(|frame| frame.bond as usize == bond_idx) {
                    let stereo = raise_cis_trans_stereo(self, &neighbors, frame)?;
                    if frames.peek().is_some_and(|next| next.bond == frame.bond) {
                        return Err(RaiseError::DuplicateStereoBond { bond: frame.bond });
                    }
                    Some(stereo)
                } else {
                    None
                };
            let a_idx = AtomId(b.atoms.first());
            let b_idx = AtomId(b.atoms.second());
            if b.order == TableBondOrder::Aromatic {
                for id in [a_idx, b_idx] {
                    let index = usize::from(id);
                    if self
                        .atoms
                        .get(index)
                        .is_some_and(|atom| atom.aromatic == Some(false))
                    {
                        atoms[index]
                            .constraints
                            .set(AtomConstraintForm::AromaticValence(
                                AromaticValenceForm::NotAromatic,
                            ));
                    }
                }
            }
            if let Some(kind) = b.noncovalent.map(noncovalent_kind) {
                noncovalent_bonds.push(([a_idx, b_idx], NoncovalentBondForm::from_kind(kind)));
            } else if let Some(
                donation @ (TableBondDonation::Donating | TableBondDonation::Accepting),
            ) = b.donation
            {
                let (donor, acceptor) = if donation == TableBondDonation::Donating {
                    (a_idx, b_idx)
                } else {
                    (b_idx, a_idx)
                };
                let dative_bond = DativeBondForm::new(raise_bond_order(b.order));
                dative_bonds.push((vec![donor], acceptor, dative_bond));
            } else {
                let mut bond_form = b.try_into_ir(context)?;
                if b.order == TableBondOrder::Single
                    && [a_idx, b_idx].into_iter().all(|id| {
                        self.atoms
                            .get(usize::from(id))
                            .is_some_and(|atom| atom.aromatic == Some(true))
                    })
                {
                    bond_form
                        .constraints
                        .set(BondConstraintForm::Aromatic(BooleanForm::Lit(false)));
                }
                if let Some((ligands, stereo)) = stereo {
                    stereo_bonds.push((BondId::from(bonds.len()), ligands, stereo));
                }
                bonds.push((a_idx, b_idx, bond_form));
            }
        }

        if let Some(frame) = frames.next() {
            return Err(RaiseError::StereoBondIndexOutOfBounds { bond: frame.bond });
        }

        let multicenter_bond: Vec<(Vec<AtomId>, MulticenterBondForm)> = self
            .multicenter_bonds
            .iter()
            .map(|mc| {
                let mut seen = HashSet::new();
                let atoms: Vec<AtomId> = mc
                    .all_atoms()
                    .into_iter()
                    .filter(|a| seen.insert(*a))
                    .map(AtomId)
                    .collect();
                (atoms, MulticenterBondForm::default())
            })
            .collect();

        stereo_atoms.extend(self.stereo_atoms.iter().map(|frame| {
            let ligands = frame
                .ligands
                .iter()
                .map(|ligand| {
                    let (atom, kind) = match ligand {
                        TableStereoLigand::Atom(atom) => (*atom, StereoLigandKind::Atom),
                        TableStereoLigand::ImplicitHydrogen => {
                            (frame.atom, StereoLigandKind::ImplicitHydrogen)
                        }
                        TableStereoLigand::LonePair => (frame.atom, StereoLigandKind::LonePair),
                    };
                    StereoLigand::new(AtomId(atom), kind)
                })
                .collect();
            let coset = match frame.winding {
                Winding::CounterClockwise => 0,
                Winding::Clockwise => 1,
            };
            (
                AtomId(frame.atom),
                ligands,
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(coset)),
            )
        }));
        let constraints = Constraints::new();

        Molecule::try_from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_atoms,
            stereo_bonds,
            dative: dative_bonds,
            multicenter: multicenter_bond,
            noncovalent: noncovalent_bonds,
            constraints,
            ..Default::default()
        })
        .map_err(Into::into)
    }
}

impl TryIntoIr<AtomForm> for &TableAtom {
    type Context = ();
    type Error = RaiseError;

    fn try_into_ir(self, _context: &Self::Context) -> Result<AtomForm, RaiseError> {
        let mut atom = AtomForm {
            element: match self.element {
                Some(element) => ElementForm::Lit(element),
                None => ElementForm::Undetermined,
            },
            isotope_mass: match self.isotope_mass {
                Some(m) => IsotopeMassForm::Lit(m),
                None => IsotopeMassForm::Undetermined,
            },
            charge: match self.charge {
                Some(c) => NumForm::Lit(c as i64),
                None => NumForm::Undetermined,
            },
            implicit_hydrogens: match self.implicit_hydrogens {
                Some(n) => NumForm::Lit(n as i64),
                None => NumForm::Undetermined,
            },
            lone_pairs: match self.lone_pairs {
                Some(n) => NumForm::Lit(n as i64),
                None => NumForm::Undetermined,
            },
            unpaired_electrons: UnpairedElectronsForm {
                count: match self.unpaired_electrons {
                    Some(unpaired_electrons) => NumForm::Lit(unpaired_electrons as i64),
                    None => NumForm::Undetermined,
                },
                multiplicity: match self.multiplicity {
                    Some(multiplicity) => NumForm::Lit(u8::from(multiplicity) as i64),
                    None => NumForm::Undetermined,
                },
            },
            constraints: Default::default(),
        };
        if self.aromatic == Some(true) {
            atom.constraints.set(AtomConstraintForm::AromaticValence(
                AromaticValenceForm::Aromatic(NumForm::Undetermined),
            ));
        }
        // IO ground defaults for atoms with an element when the table left fields unset.
        // Unknown atoms (element == None) keep omitted fields undetermined.
        if self.element.is_some() {
            if matches!(atom.isotope_mass, IsotopeMassForm::Undetermined) {
                atom.isotope_mass = IsotopeMassForm::Natural;
            }
            if matches!(atom.charge, NumForm::Undetermined) {
                atom.charge = NumForm::Lit(0);
            }
            // Closed shell is implied only where the notation owns the hydrogen
            // count (implicit-valence atoms); an explicit hydrogen count leaves
            // the shell open for resolution ([H], [CH3] resolve as radicals).
            if matches!(atom.unpaired_electrons.count, NumForm::Undetermined)
                && self.implicit_hydrogens.is_none()
            {
                atom.unpaired_electrons.count = NumForm::Lit(0);
            }
        }
        atom.constraints.retain(|c| !c.is_undetermined());
        Ok(atom)
    }
}

impl TryIntoIr<BondForm> for &TableBond {
    type Context = ();
    type Error = RaiseError;

    fn try_into_ir(self, _context: &Self::Context) -> Result<BondForm, RaiseError> {
        let mut bond = BondForm::new(raise_bond_order(self.order));
        bond.charge = match self.charge {
            Some(c) => NumForm::Lit(c as i64),
            None => NumForm::Undetermined,
        };
        if matches!(self.order, TableBondOrder::Aromatic) {
            bond.constraints
                .set(BondConstraintForm::Aromatic(BooleanForm::Lit(true)));
        }
        Ok(bond)
    }
}

fn raise_bond_order(order: TableBondOrder) -> NumForm {
    match order {
        TableBondOrder::Zero => NumForm::Lit(0),
        TableBondOrder::Single => NumForm::Lit(1),
        TableBondOrder::Double => NumForm::Lit(2),
        TableBondOrder::Triple => NumForm::Lit(3),
        TableBondOrder::Quadruple => NumForm::Lit(4),
        TableBondOrder::Quintuple => NumForm::Lit(5),
        TableBondOrder::Sextuple => NumForm::Lit(6),
        // Definite-aromatic: localized bond order is 1 by Kekulé convention;
        // the aromatic flag is added separately as `BondConstraintForm::Aromatic`.
        // Renders as `1#a`.
        TableBondOrder::Aromatic => NumForm::Lit(1),
        // Fuzzy orders: no concrete bond order can be assigned; raise to
        // `Undetermined`. Aromatic-flag setting (where applicable) is left
        // off — the chemistry of these is too ambiguous for the raise.
        // TODO: Convert to LitSet.
        TableBondOrder::SingleOrDouble
        | TableBondOrder::SingleOrAromatic
        | TableBondOrder::DoubleOrAromatic
        | TableBondOrder::Any => NumForm::Undetermined,
    }
}

/// Raise a wedge-derived tetrahedral frame at `atom_idx`.
fn raise_tetrahedral_stereo(
    mol: &TableMolecule,
    neighbors: &OnceCell<AtomNeighbors>,
    atom_idx: usize,
) -> Result<Option<(Vec<StereoLigand>, StereoAtomForm)>, RaiseError> {
    if mol
        .stereo_atoms
        .iter()
        .any(|frame| frame.atom as usize == atom_idx)
    {
        return Ok(None);
    }
    let neighbors = neighbors.get_or_init(|| mol.atom_neighbors());
    let wedged = wedge_bond_neighbors(mol, neighbors, atom_idx);
    let indefinite = has_either_wedge(mol, neighbors, atom_idx)
        && double_bond_partner(mol, neighbors, atom_idx).is_none();
    if indefinite && !wedged.is_empty() {
        return Err(RaiseError::WedgeConflict { atom: atom_idx });
    }
    if !indefinite && wedged.is_empty() {
        return Ok(None);
    }
    validate_tetrahedral_geometry(neighbors, atom_idx)?;
    let ordering = tetrahedral_ligand_ordering(neighbors, atom_idx);
    let coset = if indefinite {
        StereoCoset::Undetermined
    } else {
        let positions = mol
            .positions
            .as_ref()
            .ok_or(RaiseError::DegenerateWedgeGeometry { atom: atom_idx })?;
        let winding = |neighbor_idx, outofplane| {
            coset_from_wedge_winding(atom_idx, &ordering, neighbor_idx, positions, outofplane)
                .ok_or(RaiseError::DegenerateWedgeGeometry { atom: atom_idx })
        };
        let (neighbor_idx, outofplane) = wedged[0];
        let source_coset = winding(neighbor_idx, outofplane)?;
        for &(neighbor_idx, outofplane) in &wedged[1..] {
            if winding(neighbor_idx, outofplane)? != source_coset {
                return Err(RaiseError::WedgeConflict { atom: atom_idx });
            }
        }
        StereoCoset::Lit(source_coset as u32)
    };
    let ligands = ordering
        .into_iter()
        .map(|ligand| {
            let (atom, kind) = match ligand {
                utils::StereoLigand::Atom(atom) => (atom, StereoLigandKind::Atom),
                utils::StereoLigand::Virtual(atom) => (atom, StereoLigandKind::Virtual),
            };
            StereoLigand::new(AtomId::from(atom), kind)
        })
        .collect();
    Ok(Some((
        ligands,
        StereoAtomForm::new(StereoKind::Tetrahedral, coset),
    )))
}

/// Transport a table configuration to a complete frame with sorted endpoint blocks.
fn raise_cis_trans_stereo(
    mol: &TableMolecule,
    neighbors: &OnceCell<AtomNeighbors>,
    frame: &StereoBond,
) -> Result<(Vec<StereoLigand>, StereoBondForm), RaiseError> {
    let bond_idx = frame.bond as usize;
    let bond = mol
        .bonds
        .get(bond_idx)
        .ok_or(RaiseError::StereoBondIndexOutOfBounds { bond: frame.bond })?;
    let unsupported = || RaiseError::UnsupportedStereoBond { bond: frame.bond };
    if bond.order != TableBondOrder::Double || bond.donation.is_some() || bond.noncovalent.is_some()
    {
        return Err(unsupported());
    }
    let endpoints = [bond.atoms.first(), bond.atoms.second()];
    if endpoints[0] == endpoints[1]
        || endpoints
            .iter()
            .any(|&atom| atom as usize >= mol.atoms.len())
    {
        return Err(unsupported());
    }
    let references = match frame.configuration {
        BondConfiguration::Either => None,
        BondConfiguration::Framed { references, .. } => Some(references),
    };
    let neighbors = neighbors.get_or_init(|| mol.atom_neighbors());
    let mut action = [0, 1, 2, 3];
    let mut blocks = [SmallVec::<[u32; 2]>::new(), SmallVec::<[u32; 2]>::new()];
    for (side, &endpoint) in endpoints.iter().enumerate() {
        let ligands = &mut blocks[side];
        let mut excess = false;
        let mut reference_found = false;
        for neighbor in neighbors.neighbors(endpoint) {
            let bond = &mol.bonds[neighbor.bond as usize];
            if neighbor.atom == endpoints[1 - side]
                || bond.donation.is_some()
                || bond.noncovalent.is_some()
            {
                continue;
            }
            reference_found |=
                references.is_some_and(|references| neighbor.atom == references[side]);
            if !ligands.contains(&neighbor.atom) {
                if ligands.len() == 2 {
                    excess = true;
                } else {
                    ligands.push(neighbor.atom);
                }
            }
        }
        if let Some(references) = references {
            if !reference_found {
                return Err(RaiseError::InvalidStereoBondReference {
                    bond: frame.bond,
                    atom: references[side],
                });
            }
        }
        if ligands.is_empty()
            || excess
            || ligands.contains(&endpoint)
            || neighbors.neighbors(endpoint).iter().any(|neighbor| {
                neighbor.bond as usize != bond_idx
                    && mol.bonds[neighbor.bond as usize].order == TableBondOrder::Double
            })
        {
            return Err(unsupported());
        }
        ligands.sort_unstable();
        if references.is_some_and(|references| ligands[0] != references[side]) {
            action.swap(2 * side, 2 * side + 1);
        }
    }
    if blocks[0].iter().any(|atom| blocks[1].contains(atom)) {
        return Err(unsupported());
    }
    let coset = match frame.configuration {
        BondConfiguration::Either => StereoCoset::Undetermined,
        BondConfiguration::Framed { relation, .. } => {
            let source = match relation {
                BondRelation::SameSide => 0,
                BondRelation::OppositeSide => 1,
            };
            StereoCoset::Lit(
                ClassKey::CisTrans
                    .space()
                    .reindex(source, Permutation::from_image(&action))
                    .expect("endpoint-local swaps preserve the cis/trans space"),
            )
        }
    };
    let mut ligands = Vec::with_capacity(4);
    for (endpoint, block) in endpoints.into_iter().zip(blocks) {
        let virtual_ligand = block.len() == 1;
        ligands.extend(
            block
                .into_iter()
                .map(|atom| StereoLigand::new(AtomId(atom), StereoLigandKind::Atom)),
        );
        if virtual_ligand {
            ligands.push(StereoLigand::new(
                AtomId(endpoint),
                StereoLigandKind::Virtual,
            ));
        }
    }
    Ok((ligands, StereoBondForm::new(StereoKind::CisTrans, coset)))
}

#[cfg(test)]
mod tests {
    use rstest::*;
    use umol_chem::element::Element;
    use umol_chem::spin::SpinMultiplicity;
    use umol_geometric_core::Point3D;
    use umol_graph_core::{EdgeId, GraphRemapping, NodeId, Remapping};
    use umol_graph_ir::ir::{
        AtomConstraintsForm, CisTransStereoForm, Entity, MoleculeRemapping, NoncovalentBondKind,
        StereoAtomId, StereoConfigurationForm, TetrahedralStereoForm,
    };

    use super::*;
    use crate::ctfile::parser::parse_mol_bytes_to_table_ir;
    use crate::ctfile::{parse_mol_bytes_to_ir, parse_mol_to_ir};
    use crate::smiles::{parse_extended_smiles_bytes, Smiles, SmilesIoConfig};
    use crate::table_ir::atom::Atom as TableAtom;
    use crate::table_ir::bond::{Bond as TableBond, BondOrder as TableBondOrder};
    use crate::table_ir::{
        AtomPair, BondNoncovalent, Chirality, ExtendedMolecule, Molecule as TableMolecule,
        SourceFormat, StereoAtom,
    };

    #[fixture]
    fn methane() -> TableMolecule {
        let mut atom = TableAtom::from_element(Element::C);
        atom.implicit_hydrogens = Some(4);
        let mut mol = TableMolecule::empty();
        mol.atoms.push(atom);
        mol
    }

    #[fixture]
    fn carbon() -> TableMolecule {
        let mut mol = TableMolecule::empty();
        mol.atoms.push(TableAtom::from_element(Element::C));
        mol
    }

    #[fixture]
    fn diatomic(#[default(TableBondOrder::Single)] order: TableBondOrder) -> TableMolecule {
        let mut mol = TableMolecule::empty();
        mol.atoms.push(TableAtom::from_element(Element::C));
        mol.atoms.push(TableAtom::from_element(Element::C));
        mol.bonds.push(TableBond::new(0, 1, order));
        mol
    }

    const METHANE_MOL: &str = "Methane\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    1.2345    2.3456    3.4567 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";

    const BENZENE_AROMATIC_MOL: &str = "benzene\n\n\n  6  6  0  0  0  0  0  0  0  0999 V2000\n    0.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.8660    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.8660   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.8660   -0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.8660    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  4  0  0  0  0\n  2  3  4  0  0  0  0\n  3  4  4  0  0  0  0\n  4  5  4  0  0  0  0\n  5  6  4  0  0  0  0\n  6  1  4  0  0  0  0\nM  END\n";

    const CARBON_H0_EXPLICIT_MOL: &str = "carbon-h0\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  1  0  0  0  0  0  0  0  0\nM  END\n";

    const WEDGE_CONFLICT_MOL: &str = "wedge-conflict\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  1  0  0  0\n  1  4  1  0  0  0  0\n  1  5  1  0  0  0  0\nM  END\n";

    const CFCLBRI_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  6        0\n  2  4  1  0        0\n  2  5  1  6        0\nM  END\n";

    const CFCLBRI_R_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  1        0\n  2  4  1  0        0\n  2  5  1  1        0\nM  END\n";

    const CFCLBRI_INCONSISTENT_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  6        0\n  2  4  1  0        0\n  2  5  1  1        0\nM  END\n";

    const CFCLBRI_SINGLE_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  1        0\nM  END\n";

    // Gives opposite coset from SMILES `C[C@@H](O)CC` example because of atom ordering swap.
    const BUTANOL_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n   -1.0643   -0.6145    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3548   -0.2048    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.3548   -0.6145    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3548    0.6145    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0643   -0.2048    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  1        0\n  3  5  1  0        0\nM  END\n";

    // Same coset as `C[C@H](N)C(O)=O` because atom ordering differs by even (3-cycle) permutation.
    const ALANINE_WEDGE_MOL: &str = "\n\n\n  6  5  0  0  1  0  0  0  0  0999 V2000\n   -0.3560   -1.0277    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0680    0.2055    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    0.3560    1.0277    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3560   -0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.3560    0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0680   -0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  4  1  2  0        0\n  4  2  1  0        0\n  5  3  1  1        0\n  5  4  1  0        0\n  6  5  1  0        0\nM  END\n";

    // Opposite coset from `C[S@@+]([O-])CC` because of atom ordering swap.
    const SULFOXIDE_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n   -1.0680   -0.6166    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3560   -0.2055    0.0000 S   0  3  0  0  0  0  0  0  0  0  0  0\n    0.3560   -0.6166    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3560    0.6166    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0\n    1.0680   -0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  1        0\n  3  5  1  0        0\nM  CHG  2   2   1   4  -1\nM  END\n";

    // 2-methyloxirane, explicit H, two consistent wedges. Opposite coset from `C[C@@]1([H])OC1`.
    const METHYLOXIRANE_WEDGE_MOL: &str = "\n\n\n  5  5  0  0  1  0  0  0  0  0999 V2000\n   -0.1738    0.0355    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.4076    0.6168    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.9889    0.1428    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.9889    0.0355    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6743   -0.6168    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  1  3  1  1        0\n  2  4  1  0        0\n  4  1  1  0        0\n  1  5  1  6        0\nM  END\n";

    const PROSTEREOGENIC_METHYLENE_WEDGE_MOL: &str = "\n\n\n  7  6  0  0  0  0  0  0  0  0999 V2000\n   -0.3009   -0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.4111    0.2055    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.4111    1.0277    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    1.1231   -0.2055    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.3009   -1.0277    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.7120    0.5065    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.1231   -0.2055    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  2  0        0\n  1  5  1  0        0\n  1  6  1  1        0\n  1  7  1  6        0\nM  END\n";

    const CFCLBRI_EITHER_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  4        0\nM  END\n";

    const CFCLBRI_MIXED_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  1        0\n  2  4  1  0        0\n  2  5  1  4        0\nM  END\n";

    const EITHER_WEDGE_TWO_LIGANDS_MOL: &str = "\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n   -0.6906    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    0.6906    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  4        0\n  2  3  1  0        0\nM  END\n";

    // Atom 1 is wedged toward atom 4, whose four neighbors make it look like a stereo site.
    const WIDE_ENDPOINT_WEDGE_MOL: &str = "\n\n\n  8  7  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -1.3812    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.6906   -1.3812    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -1.3812    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  1        0\n  5  6  1  0        0\n  5  7  1  0        0\n  5  8  1  0        0\nM  END\n";

    // Atoms 1 and 2 are each wedged toward atom 0, written as the higher-numbered first atom.
    const SHARED_WIDE_ENDPOINT_WEDGE_MOL: &str = "\n\n\n 10  9  0  0  1  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000   -1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n   -2.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0000    1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0000   -1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  1        0\n  3  1  1  6        0\n  1  4  1  0        0\n  2  5  1  0        0\n  2  6  1  0        0\n  2  7  1  0        0\n  3  8  1  0        0\n  3  9  1  0        0\n  3 10  1  0        0\nM  END\n";

    // Atom 0 is wedged toward atom 1, which has its own wedge toward atom 4; read alone, the
    // incoming wedge would give atom 1 the opposite coset.
    const INCOMING_WEDGE_MOL: &str = "\n\n\n  8  7  0  0  1  0  0  0  0  0999 V2000\n    0.6906   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.6906    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906   -0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n    1.3812   -0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.6906    0.6906    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.6906   -0.6906    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  1        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  1        0\n  1  6  1  0        0\n  1  7  1  0        0\n  1  8  1  0        0\nM  END\n";

    const DIFLUOROETHENE_E_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";
    const DIFLUOROETHENE_E_REVERSED_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  3  2  2  0        0\n  3  4  1  0        0\nM  END\n";

    const DIFLUOROETHENE_Z_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";

    const DIFLUOROETHENE_E_3D_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.0000    0.7500 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500    0.0000   -0.7500 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";

    const DIFLUOROETHENE_Z_3D_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.0000    0.7500 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500    0.0000    0.7500 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";

    const CYCLOHEXENE_MOL: &str = "\n\n\n  6  6  0  0  0  0  0  0  0  0999 V2000\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.5000    0.8660    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.5000    0.8660    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.5000   -0.8660    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.5000   -0.8660    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  6  1  0        0\n  1  2  2  0        0\n  2  3  1  0        0\n  3  4  1  0        0\n  4  5  1  0        0\n  5  6  1  0        0\nM  END\n";

    const DIFLUOROETHENE_ZERO_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";

    const DIFLUOROETHENE_COLLINEAR_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";
    const DIFLUOROETHENE_COLLINEAR_REVERSED_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  3  2  2  0        0\n  3  4  1  0        0\nM  END\n";

    const CFCLBRI_ZERO_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  1        0\nM  END\n";

    const CFCLBRI_COLLINEAR_WEDGE_MOL: &str = "\n\n\n  5  4  0  0  1  0  0  0  0  0999 V2000\n    0.6906    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3812    0.0000    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6906    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n   -1.3812    0.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  1  0        0\n  2  4  1  0        0\n  2  5  1  1        0\nM  END\n";

    const FOLDED_ALKENE_MOL: &str = "\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6500    0.2500    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n  1  3  1  0        0\n  2  3  1  0        0\n  3  4  2  0        0\n  4  5  1  0        0\nM  END\n";

    const WAVY_ALKENE_TWO_LIGANDS_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  4        0\n  2  3  2  0        0\n  3  4  1  0        0\nM  END\n";

    const WAVY_ALKENE_THREE_LIGANDS_MOL: &str = "\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.9500   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n   -0.6500   -0.7500    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  4        0\n  2  3  2  0        0\n  3  4  1  0        0\n  2  5  1  0        0\nM  END\n";

    const ALLENE_MOL: &str = "\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.6000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.2500   -0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  2  0        0\n  4  5  1  0        0\nM  END\n";

    const ISOTHIOCYANATE_MOL: &str = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n   -0.6500    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.6000    0.0000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0        0\n  2  3  2  0        0\n  3  4  2  0        0\nM  END\n";

    const CIS_TRANS_EITHER_MOL: &str = "butene\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  2  3  2  3  0  0  0\n  3  4  1  0  0  0  0\nM  END\n";

    #[rstest]
    fn test_table_molecule_try_into_ir(methane: TableMolecule) {
        let molecule: Molecule = (&methane).try_into_ir(&()).unwrap();
        assert_eq!(
            molecule,
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm {
                    element: ElementForm::Lit(Element::C),
                    isotope_mass: IsotopeMassForm::Natural,
                    charge: NumForm::Lit(0),
                    implicit_hydrogens: NumForm::Lit(4),
                    lone_pairs: NumForm::Undetermined,
                    unpaired_electrons: UnpairedElectronsForm {
                        count: NumForm::Undetermined,
                        multiplicity: NumForm::Undetermined,
                    },
                    constraints: AtomConstraintsForm::new(),
                }],
                ..Default::default()
            })
        );
    }

    #[rstest]
    #[case::empty_frame(
        parse_mol_bytes_to_table_ir(CFCLBRI_MIXED_WEDGE_MOL.as_bytes()).unwrap(),
        1, vec![], Winding::Clockwise, vec![], 1
    )]
    #[case::five_ligands(
        parse_mol_bytes_to_table_ir(CFCLBRI_MIXED_WEDGE_MOL.as_bytes()).unwrap(),
        1, vec![TableStereoLigand::Atom(0), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4), TableStereoLigand::ImplicitHydrogen], Winding::Clockwise,
        vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom), (4, StereoLigandKind::Atom), (1, StereoLigandKind::ImplicitHydrogen)], 1
    )]
    #[case::actual(
        Smiles::parse("[C@](F)(Cl)(Br)I").unwrap().into_table_ir(), 0,
        vec![TableStereoLigand::Atom(4), TableStereoLigand::Atom(2), TableStereoLigand::Atom(1), TableStereoLigand::Atom(3)], Winding::Clockwise,
        vec![(4, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (1, StereoLigandKind::Atom), (3, StereoLigandKind::Atom)], 1
    )]
    #[case::hydrogen(
        Smiles::parse("C.[C@@H](F)(Cl)Br").unwrap().into_table_ir(), 1,
        vec![TableStereoLigand::Atom(4), TableStereoLigand::ImplicitHydrogen, TableStereoLigand::Atom(2), TableStereoLigand::Atom(3)], Winding::CounterClockwise,
        vec![(4, StereoLigandKind::Atom), (1, StereoLigandKind::ImplicitHydrogen), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom)], 0
    )]
    #[case::lone_pair(
        Smiles::parse("[N@@](C)(F)Cl").unwrap().into_table_ir(), 0,
        vec![TableStereoLigand::Atom(1), TableStereoLigand::LonePair, TableStereoLigand::Atom(3), TableStereoLigand::Atom(2)], Winding::CounterClockwise,
        vec![(1, StereoLigandKind::Atom), (0, StereoLigandKind::LonePair), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Atom)], 0
    )]
    #[case::mixed_wedges(
        parse_mol_bytes_to_table_ir(CFCLBRI_MIXED_WEDGE_MOL.as_bytes()).unwrap(), 1,
        vec![TableStereoLigand::Atom(4), TableStereoLigand::Atom(0), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3)], Winding::Clockwise,
        vec![(4, StereoLigandKind::Atom), (0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom)], 1
    )]
    fn test_table_molecule_try_into_ir_frame(
        #[case] mut table: TableMolecule,
        #[case] atom: u32,
        #[case] ligands: Vec<TableStereoLigand>,
        #[case] winding: Winding,
        #[case] expected_ligands: Vec<(u32, StereoLigandKind)>,
        #[case] coset: u32,
    ) {
        table.stereo_atoms = vec![StereoAtom {
            atom,
            ligands,
            winding,
        }];
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: table
                .atoms
                .iter()
                .map(|atom| atom.try_into_ir(&()).unwrap())
                .collect(),
            bonds: table
                .bonds
                .iter()
                .map(|bond| {
                    (
                        AtomId(bond.start_atom()),
                        AtomId(bond.end_atom()),
                        bond.try_into_ir(&()).unwrap(),
                    )
                })
                .collect(),
            stereo_atoms: vec![(
                AtomId(atom),
                expected_ligands
                    .into_iter()
                    .map(|(atom, kind)| StereoLigand::new(AtomId(atom), kind))
                    .collect(),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(coset)),
            )],
            ..Default::default()
        });
        assert_eq!(table.try_into_ir(&()), Ok(expected));
    }

    #[rstest]
    #[case::repeated_hydrogen(1, vec![TableStereoLigand::ImplicitHydrogen, TableStereoLigand::ImplicitHydrogen, TableStereoLigand::Atom(2), TableStereoLigand::Atom(3)], 1, MoleculeIntegrityError::DuplicateStereoLigand { entity: Entity::StereoAtom(StereoAtomId(0)), ligand: StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen) })]
    #[case::missing_site(8, vec![TableStereoLigand::Atom(0), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4)], 1, MoleculeIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(8)) })]
    #[case::missing_ligand(1, vec![TableStereoLigand::Atom(8), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4)], 1, MoleculeIntegrityError::InvalidReference { entity: Entity::Atom(AtomId(8)) })]
    #[case::duplicate_site(1, vec![TableStereoLigand::Atom(0), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4)], 2, MoleculeIntegrityError::DuplicateStereoAtomSites { atom: AtomId(1) })]
    #[case::site_ligand(1, vec![TableStereoLigand::Atom(1), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4)], 1, MoleculeIntegrityError::DuplicateAtom { entity: Entity::StereoAtom(StereoAtomId(0)), atom: AtomId(1) })]
    #[case::non_neighbor(1, vec![TableStereoLigand::Atom(5), TableStereoLigand::Atom(2), TableStereoLigand::Atom(3), TableStereoLigand::Atom(4)], 1, MoleculeIntegrityError::StereoLigandIncidenceMismatch { entity: Entity::StereoAtom(StereoAtomId(0)) })]
    fn test_table_molecule_try_into_ir_frame_error(
        #[case] atom: u32,
        #[case] ligands: Vec<TableStereoLigand>,
        #[case] copies: usize,
        #[case] expected: MoleculeIntegrityError,
    ) {
        let mut table = parse_mol_bytes_to_table_ir(CFCLBRI_MIXED_WEDGE_MOL.as_bytes()).unwrap();
        table.atoms.push(TableAtom::from_element(Element::C));
        table.stereo_atoms = vec![
            StereoAtom {
                atom,
                ligands,
                winding: Winding::Clockwise
            };
            copies
        ];
        if atom != 1 {
            table.bonds.iter_mut().for_each(|bond| bond.wedge = None);
        }
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(RaiseError::MoleculeEntries(expected)));
    }

    #[rstest]
    #[case::mol(SourceFormat::MOL)]
    #[case::smiles(SourceFormat::SMILES)]
    #[case::unknown(SourceFormat::UNKNOWN)]
    fn test_table_molecule_try_into_ir_parity(#[case] source_format: SourceFormat) {
        let mut table = parse_mol_bytes_to_table_ir(METHANE_MOL.as_bytes()).unwrap();
        let expected: Molecule = table.try_into_ir(&()).unwrap();
        table.source_format = source_format;
        table.atoms[0].chirality = Some(Chirality::Clockwise);
        assert_eq!(table.try_into_ir(&()), Ok(expected));
    }

    #[rstest]
    #[case::invalid_bond_endpoint(
        {
            let mut molecule = TableMolecule::empty();
            molecule.atoms.push(TableAtom::from_element(Element::C));
            molecule.bonds.push(TableBond::new(0, 1, TableBondOrder::Single));
            molecule
        },
        RaiseError::MoleculeEntries(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        })
    )]
    #[case::invalid_aromatic_bond_endpoint(
        {
            let mut molecule = TableMolecule::empty();
            molecule.atoms.push(TableAtom::aliphatic_atom(Element::C));
            molecule.bonds.push(TableBond::new(0, 1, TableBondOrder::Aromatic));
            molecule
        },
        RaiseError::MoleculeEntries(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        })
    )]
    #[case::invalid_single_bond_aromatic_endpoint(
        {
            let mut molecule = TableMolecule::empty();
            molecule.atoms.push(TableAtom::aromatic_atom(Element::C));
            molecule.bonds.push(TableBond::new(0, 1, TableBondOrder::Single));
            molecule
        },
        RaiseError::MoleculeEntries(MoleculeIntegrityError::InvalidReference {
            entity: Entity::Atom(AtomId(1)),
        })
    )]
    #[case::repeated_virtual_tetrahedral_completion(
        Smiles::parse_bytes(b"[C@H2](F)Cl").unwrap().into_table_ir(),
        RaiseError::MoleculeEntries(MoleculeIntegrityError::DuplicateStereoLigand {
            entity: Entity::StereoAtom(StereoAtomId(0)),
            ligand: StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        })
    )]
    fn test_table_molecule_try_into_ir_error(
        #[case] molecule: TableMolecule,
        #[case] expected: RaiseError,
    ) {
        let actual: Result<Molecule, RaiseError> = (&molecule).try_into_ir(&());
        assert_eq!(actual, Err(expected));
    }

    #[rstest]
    #[case::empty("[C@]", vec![])]
    #[case::five_ligands("[C@](F)(Cl)(Br)(I)N", vec![1, 2, 3, 4, 5])]
    fn test_table_molecule_try_into_ir_stereo_attributes(
        #[case] input: &str,
        #[case] ligands: Vec<u32>,
    ) {
        let table = Smiles::parse(input).unwrap().into_table_ir();
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        let view = molecule.stereo_atom(StereoAtomId(0));
        assert_eq!(
            view.ligand_ids(),
            ligands
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect::<Vec<_>>()
        );
        assert_eq!(
            view.attributes().configuration,
            StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0u32)
        );
    }

    #[rstest]
    #[case::tetrahedral("C[C@H](N)O", Entity::Atom(AtomId(1)))]
    #[case::cis_trans("F/C=C/F", Entity::Bond(BondId(1)))]
    fn test_table_molecule_try_into_ir_stereo(#[case] input: &str, #[case] entity: Entity) {
        let smiles = Smiles::parse(input).unwrap();
        let molecule: Molecule = smiles.as_table_ir().try_into_ir(&()).unwrap();

        match entity {
            Entity::Atom(id) => {
                assert_eq!(molecule.stereo_bonds().count(), 0);
                let frames: Vec<_> = molecule
                    .stereo_atoms()
                    .iter()
                    .map(|frame| {
                        (
                            frame.site_id(),
                            frame
                                .ligands()
                                .map(|ligand| (ligand.atom_id(), ligand.kind()))
                                .collect::<Vec<_>>(),
                            frame.attributes().clone(),
                        )
                    })
                    .collect();
                assert_eq!(
                    frames,
                    vec![(
                        id,
                        vec![
                            (AtomId(0), StereoLigandKind::Atom),
                            (id, StereoLigandKind::ImplicitHydrogen),
                            (AtomId(2), StereoLigandKind::Atom),
                            (AtomId(3), StereoLigandKind::Atom)
                        ],
                        StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0))
                    )]
                );
                assert_eq!(
                    molecule
                        .atom(id)
                        .attributes()
                        .constraints
                        .tetrahedral_stereo(),
                    &TetrahedralStereoForm::Undetermined
                );
            }
            Entity::Bond(id) => {
                assert_eq!(molecule.stereo_atoms().count(), 0);
                assert_eq!(
                    molecule
                        .stereo_bonds()
                        .iter()
                        .map(|view| (
                            view.site_id(),
                            view.ligand_ids().to_vec(),
                            view.attributes().clone()
                        ))
                        .collect::<Vec<_>>(),
                    vec![(
                        id,
                        vec![
                            StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(1), StereoLigandKind::Virtual),
                            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId(2), StereoLigandKind::Virtual),
                        ],
                        StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                    )]
                );
                assert_eq!(
                    molecule.bond(id).constraints().cis_trans_stereo(),
                    &CisTransStereoForm::Undetermined
                );
            }
            _ => unreachable!("stereo constraints are raised only on atoms and bonds"),
        }
    }

    #[rstest]
    #[case::tetrahedral(CFCLBRI_SINGLE_WEDGE_MOL, Entity::Atom(AtomId(1)),
        vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom), (4, StereoLigandKind::Atom)],
        StereoCoset::Lit(1))]
    #[case::virtual_tetrahedral(BUTANOL_WEDGE_MOL, Entity::Atom(AtomId(1)),
        vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual)],
        StereoCoset::Lit(0))]
    #[case::virtual_lone_pair(SULFOXIDE_WEDGE_MOL, Entity::Atom(AtomId(1)),
        vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual)],
        StereoCoset::Lit(0))]
    #[case::indefinite_tetrahedral(CFCLBRI_EITHER_WEDGE_MOL, Entity::Atom(AtomId(1)),
        vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (3, StereoLigandKind::Atom), (4, StereoLigandKind::Atom)],
        StereoCoset::Undetermined)]
    #[case::cis_trans(CIS_TRANS_EITHER_MOL, Entity::Bond(BondId(1)),
        vec![(0, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Virtual)],
        StereoCoset::Undetermined)]
    fn test_parse_mol_to_ir_stereo(
        #[case] input: &str,
        #[case] entity: Entity,
        #[case] ligands: Vec<(u32, StereoLigandKind)>,
        #[case] coset: StereoCoset,
        #[values(false, true)] bytes: bool,
    ) {
        let molecule = if bytes {
            parse_mol_bytes_to_ir(input.as_bytes()).unwrap()
        } else {
            parse_mol_to_ir(input).unwrap()
        };
        let ligands = ligands
            .into_iter()
            .map(|(atom, kind)| StereoLigand::new(AtomId(atom), kind))
            .collect();
        match entity {
            Entity::Atom(id) => {
                assert_eq!(
                    molecule
                        .stereo_atoms()
                        .iter()
                        .map(|view| (
                            view.site_id(),
                            view.ligand_ids().to_vec(),
                            view.attributes().clone()
                        ))
                        .collect::<Vec<_>>(),
                    vec![(
                        id,
                        ligands,
                        StereoAtomForm::new(StereoKind::Tetrahedral, coset)
                    )]
                );
                assert_eq!(molecule.stereo_bonds().count(), 0);
                assert_eq!(
                    molecule.atom(id).constraints().tetrahedral_stereo(),
                    &TetrahedralStereoForm::Undetermined
                );
            }
            Entity::Bond(id) => {
                assert_eq!(
                    molecule
                        .stereo_bonds()
                        .iter()
                        .map(|view| (
                            view.site_id(),
                            view.ligand_ids().to_vec(),
                            view.attributes().clone()
                        ))
                        .collect::<Vec<_>>(),
                    vec![(
                        id,
                        ligands,
                        StereoBondForm::new(StereoKind::CisTrans, coset)
                    )]
                );
                assert_eq!(molecule.stereo_atoms().count(), 0);
                assert_eq!(
                    molecule.bond(id).constraints().cis_trans_stereo(),
                    &CisTransStereoForm::Undetermined
                );
            }
            _ => unreachable!(),
        }
    }

    #[rstest]
    #[case::alkene("F/C=C/F", 1, vec![(0, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Virtual)], Some(StereoCoset::Lit(1)))]
    #[case::azo("C/N=N/C", 1, vec![(0, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Virtual)], Some(StereoCoset::Lit(1)))]
    #[case::imine("C/C=N/O", 1, vec![(0, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Virtual)], Some(StereoCoset::Lit(1)))]
    #[case::four_actual("F/C(Cl)=C(/Br)I", 2, vec![(0, StereoLigandKind::Atom), (2, StereoLigandKind::Atom), (4, StereoLigandKind::Atom), (5, StereoLigandKind::Atom)], Some(StereoCoset::Lit(1)))]
    #[case::either("FC=CF |ctu:1|", 1, vec![(0, StereoLigandKind::Atom), (1, StereoLigandKind::Virtual), (3, StereoLigandKind::Atom), (2, StereoLigandKind::Virtual)], Some(StereoCoset::Undetermined))]
    #[case::absent("FC=CF", 1, vec![], None)]
    fn test_table_molecule_try_into_ir_bond_stereo(
        #[case] source: &str,
        #[case] bond: u32,
        #[case] ligands: Vec<(u32, StereoLigandKind)>,
        #[case] coset: Option<StereoCoset>,
    ) {
        let table = Smiles::parse_with(source, &SmilesIoConfig::chemaxon())
            .unwrap()
            .into_table_ir();
        let original = table.clone();
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        let expected = coset
            .map(|coset| {
                (
                    BondId(bond),
                    ligands
                        .into_iter()
                        .map(|(atom, kind)| StereoLigand::new(AtomId(atom), kind))
                        .collect::<Vec<_>>(),
                    StereoBondForm::new(StereoKind::CisTrans, coset),
                )
            })
            .into_iter()
            .collect::<Vec<_>>();
        assert_eq!(
            molecule
                .stereo_bonds()
                .iter()
                .map(|view| (
                    view.site_id(),
                    view.ligand_ids().to_vec(),
                    view.attributes().clone()
                ))
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(
            molecule.bond(BondId(bond)).constraints().cis_trans_stereo(),
            &CisTransStereoForm::Undetermined
        );
        assert_eq!(table, original);
    }

    #[rstest]
    #[case::missing(None)]
    #[case::empty(Some(vec![]))]
    #[case::short(Some(vec![Point3D::new(0.0, 0.0, 0.0)]))]
    fn test_table_molecule_try_into_ir_wedge_error(#[case] positions: Option<Vec<Point3D>>) {
        let mut table = parse_mol_bytes_to_table_ir(CFCLBRI_SINGLE_WEDGE_MOL.as_bytes()).unwrap();
        table.positions = positions;
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(RaiseError::DegenerateWedgeGeometry { atom: 1 }));
    }

    #[rstest]
    #[case::empty("C=C")]
    #[case::missing_endpoint("C=CF")]
    #[case::cumulated("C=C=CF")]
    #[case::shared("C1=CC1")]
    #[case::excess("C(Cl)(Br)(F)=CF")]
    fn test_table_molecule_try_into_ir_bond_indefinite_error(#[case] source: &str) {
        let mut table = Smiles::parse(source).unwrap().into_table_ir();
        let bond = table
            .bonds
            .iter()
            .position(|bond| bond.order == TableBondOrder::Double)
            .unwrap() as u32;
        table.stereo_bonds = vec![StereoBond {
            bond,
            configuration: BondConfiguration::Either,
        }];
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(RaiseError::UnsupportedStereoBond { bond }));
    }

    #[rstest]
    #[case::bare(
        None,
        None,
        None,
        None,
        None,
        None,
        AtomForm {
            element: ElementForm::Undetermined,
            isotope_mass: IsotopeMassForm::Undetermined,
            charge: NumForm::Undetermined,
            implicit_hydrogens: NumForm::Undetermined,
            lone_pairs: NumForm::Undetermined,
            unpaired_electrons: UnpairedElectronsForm {
                count: NumForm::Undetermined,
                multiplicity: NumForm::Undetermined,
            },
            constraints: AtomConstraintsForm::new(),
        }
    )]
    #[case::bracket_fields(
        Some(13),
        Some(-1),
        Some(2),
        Some(1),
        Some(2),
        Some(SpinMultiplicity::SINGLET),
        AtomForm {
            element: ElementForm::Undetermined,
            isotope_mass: IsotopeMassForm::Lit(13),
            charge: NumForm::Lit(-1),
            implicit_hydrogens: NumForm::Lit(2),
            lone_pairs: NumForm::Lit(1),
            unpaired_electrons: UnpairedElectronsForm {
                count: NumForm::Lit(2),
                multiplicity: NumForm::Lit(1),
            },
            constraints: AtomConstraintsForm::new(),
        }
    )]
    fn test_table_atom_try_into_ir(
        #[case] isotope_mass: Option<u32>,
        #[case] charge: Option<i8>,
        #[case] implicit_hydrogens: Option<u8>,
        #[case] lone_pairs: Option<u8>,
        #[case] unpaired_electrons: Option<u8>,
        #[case] multiplicity: Option<SpinMultiplicity>,
        #[case] expected: AtomForm,
    ) {
        let atom = TableAtom {
            isotope_mass,
            charge,
            implicit_hydrogens,
            lone_pairs,
            unpaired_electrons,
            multiplicity,
            ..TableAtom::wildcard()
        };
        assert_eq!(atom.try_into_ir(&()), Ok(expected));
    }

    #[rstest]
    #[case::unknown(None, AtomConstraintsForm::new())]
    #[case::non_aromatic(Some(false), AtomConstraintsForm::new())]
    #[case::aromatic(
        Some(true),
        AtomConstraintsForm::from(AtomConstraintForm::AromaticValence(
            AromaticValenceForm::Aromatic(NumForm::Undetermined)
        ))
    )]
    fn test_table_atom_try_into_ir_aromatic_wildcard(
        #[case] aromatic: Option<bool>,
        #[case] constraints: AtomConstraintsForm,
    ) {
        let atom = TableAtom {
            aromatic,
            ..TableAtom::wildcard()
        };
        assert_eq!(
            atom.try_into_ir(&()),
            Ok(AtomForm {
                element: ElementForm::Undetermined,
                isotope_mass: IsotopeMassForm::Undetermined,
                charge: NumForm::Undetermined,
                implicit_hydrogens: NumForm::Undetermined,
                lone_pairs: NumForm::Undetermined,
                unpaired_electrons: UnpairedElectronsForm {
                    count: NumForm::Undetermined,
                    multiplicity: NumForm::Undetermined,
                },
                constraints,
            })
        );
    }

    #[rstest]
    #[case::table_aromatic_none(None, AromaticValenceForm::Undetermined)]
    #[case::table_aromatic_false(Some(false), AromaticValenceForm::Undetermined)]
    #[case::table_aromatic_true(Some(true), AromaticValenceForm::Aromatic(NumForm::Undetermined))]
    fn test_table_molecule_try_into_ir_aromatic(
        mut carbon: TableMolecule,
        #[case] aromatic: Option<bool>,
        #[case] expected: AromaticValenceForm,
    ) {
        carbon.atoms[0].aromatic = aromatic;
        let molecule: Molecule = (&carbon).try_into_ir(&()).unwrap();
        assert_eq!(
            molecule
                .atom(AtomId(0))
                .attributes()
                .constraints
                .aromatic_valence(),
            &expected
        );
    }

    // A bare aromatic atom stays H-open — the hydrogen count is the valence
    // model's decision; explicit bracket H is preserved.
    #[rstest]
    #[case::aromatic_nitrogen_bare(Element::N, Some(true), None, NumForm::Undetermined)]
    #[case::aromatic_oxygen_bare(Element::O, Some(true), None, NumForm::Undetermined)]
    #[case::aromatic_nitrogen_bracket_h(Element::N, Some(true), Some(1), NumForm::Lit(1))]
    #[case::aromatic_carbon_bare(Element::C, Some(true), None, NumForm::Undetermined)]
    #[case::aliphatic_nitrogen_bare(Element::N, Some(false), None, NumForm::Undetermined)]
    fn test_table_molecule_try_into_ir_aromatic_heteroatoms(
        #[case] element: Element,
        #[case] aromatic: Option<bool>,
        #[case] hydrogens: Option<u8>,
        #[case] expected: NumForm,
    ) {
        let mut atom = TableAtom::from_element(element);
        atom.aromatic = aromatic;
        atom.implicit_hydrogens = hydrogens;
        let mut mol = TableMolecule::empty();
        mol.atoms.push(atom);
        let molecule: Molecule = (&mol).try_into_ir(&()).unwrap();
        assert_eq!(
            molecule.atom(AtomId(0)).attributes().implicit_hydrogens,
            expected
        );
    }

    #[rstest]
    fn test_table_molecule_try_into_ir_bond_order(
        #[with(TableBondOrder::Double)] diatomic: TableMolecule,
    ) {
        let molecule: Molecule = (&diatomic).try_into_ir(&()).unwrap();
        let bond = molecule.bond(BondId(0)).attributes();
        assert!(matches!(bond.order, NumForm::Lit(2)));
    }

    #[rstest]
    fn test_table_molecule_try_into_ir_aromatic_bond(
        #[with(TableBondOrder::Aromatic)] diatomic: TableMolecule,
    ) {
        let molecule: Molecule = (&diatomic).try_into_ir(&()).unwrap();
        let bond = molecule.bond(BondId(0)).attributes();
        assert!(matches!(bond.order, NumForm::Lit(1)));
        assert!(bond
            .constraints
            .iter()
            .any(|c| matches!(c, BondConstraintForm::Aromatic(BooleanForm::Lit(true)))));
        for i in 0..2 {
            assert_eq!(
                molecule
                    .atom(AtomId(i))
                    .attributes()
                    .constraints
                    .aromatic_valence(),
                &AromaticValenceForm::Undetermined
            );
        }
    }

    #[rstest]
    #[case::methane(METHANE_MOL, "C#i=#c0#u0")]
    #[case::benzene(BENZENE_AROMATIC_MOL, "C#i=#c0#u0")]
    #[case::carbon_h0(CARBON_H0_EXPLICIT_MOL, "C#i=#c0#h0")]
    fn test_parse_mol_to_ir(#[case] input: &str, #[case] expected_atom: &str) {
        let molecule = parse_mol_to_ir(input).unwrap();
        let atom = molecule.atom(AtomId(0)).attributes();
        assert_eq!(atom.charge, NumForm::Lit(0));
        assert_eq!(
            atom.constraints.aromatic_valence(),
            &AromaticValenceForm::Undetermined
        );
        assert_eq!(atom.to_string(), expected_atom);
    }

    #[rstest]
    #[case::organic("C", "C#i=#c0#u0")]
    fn test_table_molecule_try_into_ir_smiles(#[case] input: &str, #[case] expected_atom: &str) {
        let smiles = Smiles::parse(input).unwrap();
        let molecule: Molecule = smiles.as_table_ir().try_into_ir(&()).unwrap();
        let atom = molecule.atom(AtomId(0)).attributes();
        assert_eq!(atom.charge, NumForm::Lit(0));
        assert_eq!(atom.implicit_hydrogens, NumForm::Undetermined);
        assert_eq!(
            atom.constraints.aromatic_valence(),
            &AromaticValenceForm::Undetermined
        );
        assert_eq!(atom.to_string(), expected_atom);
    }

    #[rstest]
    #[case::aliphatic("CCO", vec![vec![]; 3], vec![vec![]; 2])]
    #[case::ethane("CC", vec![vec![]; 2], vec![vec![]])]
    #[case::aromatic(
        "c1ccccc1",
        vec![vec![AtomConstraintForm::AromaticValence(
            AromaticValenceForm::Aromatic(NumForm::Undetermined)
        )]; 6],
        vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]; 6]
    )]
    #[case::biphenyl(
        "c1ccccc1-c1ccccc1",
        vec![vec![AtomConstraintForm::AromaticValence(
            AromaticValenceForm::Aromatic(NumForm::Undetermined)
        )]; 12],
        {
            let mut constraints = vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]; 6];
            constraints.push(vec![BondConstraintForm::Aromatic(BooleanForm::Lit(false))]);
            constraints.extend(vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]; 6]);
            constraints
        }
    )]
    #[case::aromatic_neighbor(
        "c1ccccc1C",
        {
            let mut constraints = vec![vec![AtomConstraintForm::AromaticValence(
                AromaticValenceForm::Aromatic(NumForm::Undetermined)
            )]; 6];
            constraints.push(vec![]);
            constraints
        },
        {
            let mut constraints = vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]; 6];
            constraints.push(vec![]);
            constraints
        }
    )]
    #[case::selective_negative(
        "CC.C:C",
        vec![
            vec![],
            vec![],
            vec![AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic)],
            vec![AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic)],
        ],
        vec![vec![], vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]]
    )]
    #[case::mixed_flags(
        "C:c",
        vec![
            vec![AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic)],
            vec![AtomConstraintForm::AromaticValence(
                AromaticValenceForm::Aromatic(NumForm::Undetermined)
            )],
        ],
        vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]]
    )]
    #[case::aliphatic_neighbor(
        "Cc1ccccc1",
        {
            let mut constraints = vec![vec![]];
            constraints.extend(vec![vec![AtomConstraintForm::AromaticValence(
                AromaticValenceForm::Aromatic(NumForm::Undetermined)
            )]; 6]);
            constraints
        },
        {
            let mut constraints = vec![vec![]];
            constraints.extend(vec![vec![BondConstraintForm::Aromatic(BooleanForm::Lit(true))]; 6]);
            constraints
        }
    )]
    fn test_table_molecule_try_into_ir_smiles_aromatic(
        #[case] input: &str,
        #[case] expected_atoms: Vec<Vec<AtomConstraintForm>>,
        #[case] expected_bonds: Vec<Vec<BondConstraintForm>>,
    ) {
        let smiles = Smiles::parse(input).unwrap();
        let molecule: Molecule = smiles.as_table_ir().try_into_ir(&()).unwrap();

        assert_eq!(
            molecule
                .atoms()
                .iter()
                .map(|atom| atom
                    .attributes()
                    .constraints
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>(),
            expected_atoms
        );
        assert_eq!(
            molecule
                .bonds()
                .iter()
                .map(|bond| bond
                    .attributes()
                    .constraints
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>(),
            expected_bonds
        );
    }

    #[rstest]
    #[case::aromatic(
        [Some(true), Some(true)],
        vec![BondConstraintForm::Aromatic(BooleanForm::Lit(false))]
    )]
    #[case::first_unknown([None, Some(true)], vec![])]
    #[case::second_unknown([Some(true), None], vec![])]
    #[case::unknown([None, None], vec![])]
    fn test_table_molecule_try_into_ir_single_bond(
        mut diatomic: TableMolecule,
        #[case] aromatic: [Option<bool>; 2],
        #[case] expected: Vec<BondConstraintForm>,
        #[values(None, Some(TableBondDonation::Shared))] donation: Option<TableBondDonation>,
    ) {
        for (atom, aromatic) in diatomic.atoms.iter_mut().zip(aromatic) {
            atom.aromatic = aromatic;
        }
        diatomic.bonds[0].donation = donation;
        let molecule: Molecule = diatomic.try_into_ir(&()).unwrap();
        assert_eq!(
            molecule.bond(BondId(0)).attributes(),
            &BondForm {
                order: NumForm::Lit(1),
                constraints: expected.into(),
                ..BondForm::default()
            }
        );
    }

    #[rstest]
    #[case::bare(
        "*",
        IsotopeMassForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Undetermined
    )]
    #[case::bracket(
        "[*]",
        IsotopeMassForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Undetermined
    )]
    #[case::isotope(
        "[1*]",
        IsotopeMassForm::Lit(1),
        NumForm::Undetermined,
        NumForm::Undetermined
    )]
    #[case::stated_h0(
        "[*H0]",
        IsotopeMassForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Lit(0)
    )]
    #[case::stated_h1(
        "[*H]",
        IsotopeMassForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Lit(1)
    )]
    #[case::stated_zero_charge(
        "[*+0]",
        IsotopeMassForm::Undetermined,
        NumForm::Lit(0),
        NumForm::Undetermined
    )]
    #[case::stated_charge(
        "[*+]",
        IsotopeMassForm::Undetermined,
        NumForm::Lit(1),
        NumForm::Undetermined
    )]
    fn test_table_molecule_try_into_ir_smiles_wildcard(
        #[case] input: &str,
        #[case] isotope_mass: IsotopeMassForm,
        #[case] charge: NumForm,
        #[case] implicit_hydrogens: NumForm,
        #[values(false, true)] is_extended: bool,
    ) {
        let table = if is_extended {
            TableMolecule::try_from(parse_extended_smiles_bytes(input.as_bytes()).unwrap()).unwrap()
        } else {
            Smiles::parse(input).unwrap().into_table_ir()
        };
        let molecule: Molecule = table.try_into_ir(&()).unwrap();

        assert_eq!(
            molecule.atom(AtomId(0)).attributes(),
            &AtomForm {
                element: ElementForm::Undetermined,
                isotope_mass,
                charge,
                implicit_hydrogens,
                lone_pairs: NumForm::Undetermined,
                unpaired_electrons: UnpairedElectronsForm {
                    count: NumForm::Undetermined,
                    multiplicity: NumForm::Undetermined,
                },
                constraints: AtomConstraintsForm::new(),
            }
        );
    }

    #[test]
    fn test_table_molecule_try_into_ir_smiles_wildcard_tetrahedral_lone_pair() {
        // Without a stated H0 count, a three-neighbor tetrahedral wildcard does not invent a lone pair.
        let omitted = Smiles::parse("F[*@](Cl)Br").unwrap().into_table_ir();
        let molecule: Molecule = omitted.try_into_ir(&()).unwrap();
        let stereo = molecule.stereo_atoms().at(AtomId(1)).unwrap();
        let omitted_ligands: Vec<_> = stereo
            .ligands()
            .map(|ligand| (ligand.atom_id(), ligand.kind()))
            .collect();
        assert_eq!(
            omitted_ligands,
            vec![
                (AtomId(0), StereoLigandKind::Atom),
                (AtomId(2), StereoLigandKind::Atom),
                (AtomId(3), StereoLigandKind::Atom),
            ]
        );

        // With a stated H0 count, the bracket-H0 lone-pair rule still applies.
        let stated = Smiles::parse("F[*@H0](Cl)Br").unwrap().into_table_ir();
        let molecule: Molecule = stated.try_into_ir(&()).unwrap();
        let stereo = molecule.stereo_atoms().at(AtomId(1)).unwrap();
        let ligands: Vec<_> = stereo
            .ligands()
            .map(|ligand| (ligand.atom_id(), ligand.kind()))
            .collect();
        assert_eq!(
            ligands,
            vec![
                (AtomId(0), StereoLigandKind::Atom),
                (AtomId(1), StereoLigandKind::LonePair),
                (AtomId(2), StereoLigandKind::Atom),
                (AtomId(3), StereoLigandKind::Atom),
            ]
        );
    }

    #[rstest]
    #[case::mol_wedge_cfclbri(parse_mol_bytes_to_table_ir(CFCLBRI_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_cfclbri_r(parse_mol_bytes_to_table_ir(CFCLBRI_R_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_wedge_cfclbri_single(parse_mol_bytes_to_table_ir(CFCLBRI_SINGLE_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_wedge_butanol(parse_mol_bytes_to_table_ir(BUTANOL_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_alanine(parse_mol_bytes_to_table_ir(ALANINE_WEDGE_MOL.as_bytes()).unwrap(), 4, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_sulfoxide(parse_mol_bytes_to_table_ir(SULFOXIDE_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_methyloxirane(parse_mol_bytes_to_table_ir(METHYLOXIRANE_WEDGE_MOL.as_bytes()).unwrap(), 0, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_prostereogenic_methylene(parse_mol_bytes_to_table_ir(PROSTEREOGENIC_METHYLENE_WEDGE_MOL.as_bytes()).unwrap(), 0, Some(StereoCoset::Lit(1)))]
    #[case::mol_wedge_wide_endpoint_site(parse_mol_bytes_to_table_ir(WIDE_ENDPOINT_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_wedge_wide_endpoint(parse_mol_bytes_to_table_ir(WIDE_ENDPOINT_WEDGE_MOL.as_bytes()).unwrap(), 4, None)]
    #[case::mol_wedge_shared_wide_endpoint_first_site(parse_mol_bytes_to_table_ir(SHARED_WIDE_ENDPOINT_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_shared_wide_endpoint_second_site(parse_mol_bytes_to_table_ir(SHARED_WIDE_ENDPOINT_WEDGE_MOL.as_bytes()).unwrap(), 2, Some(StereoCoset::Lit(0)))]
    #[case::mol_wedge_shared_wide_endpoint(parse_mol_bytes_to_table_ir(SHARED_WIDE_ENDPOINT_WEDGE_MOL.as_bytes()).unwrap(), 0, None)]
    #[case::mol_wedge_incoming_site(parse_mol_bytes_to_table_ir(INCOMING_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_wedge_incoming_source(parse_mol_bytes_to_table_ir(INCOMING_WEDGE_MOL.as_bytes()).unwrap(), 0, Some(StereoCoset::Lit(0)))]
    #[case::mol_either_wedge(parse_mol_bytes_to_table_ir(CFCLBRI_EITHER_WEDGE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Undetermined))]
    #[case::mol_either_wedge_wide_endpoint(parse_mol_bytes_to_table_ir(CFCLBRI_EITHER_WEDGE_MOL.as_bytes()).unwrap(), 4, None)]
    #[case::cx_wiggly(Smiles::parse_bytes_with(b"F[C](Cl)(Br)I |w:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 1, Some(StereoCoset::Undetermined))]
    #[case::cx_wiggly_up(Smiles::parse_bytes_with(b"F[C](Cl)(Br)I |wU:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 1, Some(StereoCoset::Undetermined))]
    #[case::cx_wiggly_down(Smiles::parse_bytes_with(b"F[C](Cl)(Br)I |wD:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 1, Some(StereoCoset::Undetermined))]
    #[case::cx_wiggly_wide_endpoint(Smiles::parse_bytes_with(b"F[C](Cl)(Br)I |w:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 0, None)]
    #[case::mol_wavy_alkene_two_ligands(parse_mol_bytes_to_table_ir(WAVY_ALKENE_TWO_LIGANDS_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_wavy_alkene_three_ligands(parse_mol_bytes_to_table_ir(WAVY_ALKENE_THREE_LIGANDS_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::cx_wiggly_alkene(Smiles::parse_bytes_with(b"CC=CC |w:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 1, None)]
    #[case::no_descriptor(Smiles::parse_bytes(b"F[C@](Cl)(Br)I").unwrap().into_table_ir(), 0, None)]
    fn test_raise_tetrahedral_stereo(
        #[case] mol: TableMolecule,
        #[case] atom_idx: usize,
        #[case] expected: Option<StereoCoset>,
    ) {
        let expected = expected.map(|coset| StereoAtomForm::new(StereoKind::Tetrahedral, coset));
        assert_eq!(
            raise_tetrahedral_stereo(&mol, &OnceCell::new(), atom_idx)
                .map(|row| row.map(|(_, stereo)| stereo)),
            Ok(expected)
        );
    }

    #[rstest]
    #[case::wedge_conflict(parse_mol_bytes_to_table_ir(WEDGE_CONFLICT_MOL.as_bytes()).unwrap(), 0, RaiseError::WedgeConflict { atom: 0 })]
    #[case::cfclbri_inconsistent_wedges(parse_mol_bytes_to_table_ir(CFCLBRI_INCONSISTENT_WEDGE_MOL.as_bytes()).unwrap(), 1, RaiseError::WedgeConflict { atom: 1 })]
    #[case::cfclbri_definite_and_either_wedge(parse_mol_bytes_to_table_ir(CFCLBRI_MIXED_WEDGE_MOL.as_bytes()).unwrap(), 1, RaiseError::WedgeConflict { atom: 1 })]
    #[case::either_wedge_two_ligands(parse_mol_bytes_to_table_ir(EITHER_WEDGE_TWO_LIGANDS_MOL.as_bytes()).unwrap(), 1, RaiseError::TetrahedralLigandCount { atom: 1, count: 2 })]
    #[case::wedge_zero_coordinates(parse_mol_bytes_to_table_ir(CFCLBRI_ZERO_WEDGE_MOL.as_bytes()).unwrap(), 1, RaiseError::DegenerateWedgeGeometry { atom: 1 })]
    #[case::wedge_collinear_coordinates(parse_mol_bytes_to_table_ir(CFCLBRI_COLLINEAR_WEDGE_MOL.as_bytes()).unwrap(), 1, RaiseError::DegenerateWedgeGeometry { atom: 1 })]
    fn test_raise_tetrahedral_stereo_error(
        #[case] mol: TableMolecule,
        #[case] atom_idx: usize,
        #[case] expected: RaiseError,
    ) {
        assert_eq!(
            raise_tetrahedral_stereo(&mol, &OnceCell::new(), atom_idx),
            Err(expected)
        );
    }

    #[rstest]
    #[case::trans(Smiles::parse_bytes(b"F/C=C/F").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::cis(Smiles::parse_bytes(b"F/C=C\\F").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::fluoropropene_e(Smiles::parse_bytes(b"F/C=C/C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::fluoropropene_z(Smiles::parse_bytes(b"F/C=C\\C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::fluoropropene_z_flipped(Smiles::parse_bytes(b"F\\C=C/C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::fluoropropene_z_methyl_first(Smiles::parse_bytes(b"C/C=C\\F").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::azomethane_e(Smiles::parse_bytes(b"C/N=N/C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::azomethane_z(Smiles::parse_bytes(b"C/N=N\\C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane(Smiles::parse_bytes(b"C/C=C1CO\\1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane_both_ends(Smiles::parse_bytes(b"C/C=C/1CO\\1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane_open_only(Smiles::parse_bytes(b"C/C=C/1CO1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane_open_at_oxygen(Smiles::parse_bytes(b"C/C=C(CO\\1)1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane_open_at_oxygen_both_ends(Smiles::parse_bytes(b"C/C=C(CO\\1)/1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::ethylideneoxirane_open_at_oxygen_close_only(Smiles::parse_bytes(b"C/C=C(CO1)/1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::cyclooctene_trans(Smiles::parse_bytes(b"C1=C/CCCCCC/1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::cyclooctene_trans_open_marked(Smiles::parse_bytes(b"C\\1=C/CCCCCC1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::cyclooctene_cis(Smiles::parse_bytes(b"C1=C\\CCCCCC/1").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(0)))]
    #[case::geminal_difluoro(Smiles::parse_bytes(b"F/C(F)=C(C)\\CC").unwrap().into_table_ir(), 2, Some(StereoCoset::Lit(1)))]
    #[case::butanone_oxime(Smiles::parse_bytes(b"C/C(CC)=N\\O").unwrap().into_table_ir(), 3, Some(StereoCoset::Lit(0)))]
    #[case::fluoropropene_e_backslash(Smiles::parse_bytes(b"F\\C=C\\C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::fluoropropene_e_methyl_first(Smiles::parse_bytes(b"C/C=C/F").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::fluoropropene_e_methyl_first_backslash(Smiles::parse_bytes(b"C\\C=C\\F").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::trisubstituted(Smiles::parse_bytes(b"F/C(C)=C(Cl)/C").unwrap().into_table_ir(), 2, Some(StereoCoset::Lit(0)))]
    #[case::mol_either(parse_mol_bytes_to_table_ir(CIS_TRANS_EITHER_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Undetermined))]
    #[case::mol_coordinates_e(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_E_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_coordinates_e_reversed_bond_line(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_E_REVERSED_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_coordinates_z(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_Z_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_coordinates_e_3d(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_E_3D_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(1)))]
    #[case::mol_coordinates_z_3d(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_Z_3D_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_coordinates_ring(parse_mol_bytes_to_table_ir(CYCLOHEXENE_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Lit(0)))]
    #[case::mol_coordinates_folded(parse_mol_bytes_to_table_ir(FOLDED_ALKENE_MOL.as_bytes()).unwrap(), 2, None)]
    #[case::mol_coordinates_zero(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_ZERO_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_coordinates_collinear_substituent(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_COLLINEAR_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_coordinates_collinear_substituent_reversed_bond_line(parse_mol_bytes_to_table_ir(DIFLUOROETHENE_COLLINEAR_REVERSED_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_wavy_two_ligands(parse_mol_bytes_to_table_ir(WAVY_ALKENE_TWO_LIGANDS_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Undetermined))]
    #[case::mol_wavy_three_ligands(parse_mol_bytes_to_table_ir(WAVY_ALKENE_THREE_LIGANDS_MOL.as_bytes()).unwrap(), 1, Some(StereoCoset::Undetermined))]
    #[case::cx_wiggly_alkene(Smiles::parse_bytes_with(b"CC=CC |w:1.0|", &SmilesIoConfig::chemaxon()).unwrap().into_table_ir(), 1, Some(StereoCoset::Undetermined))]
    #[case::mol_allene_first(parse_mol_bytes_to_table_ir(ALLENE_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_allene_second(parse_mol_bytes_to_table_ir(ALLENE_MOL.as_bytes()).unwrap(), 2, None)]
    #[case::mol_isothiocyanate_n_c(parse_mol_bytes_to_table_ir(ISOTHIOCYANATE_MOL.as_bytes()).unwrap(), 1, None)]
    #[case::mol_isothiocyanate_c_s(parse_mol_bytes_to_table_ir(ISOTHIOCYANATE_MOL.as_bytes()).unwrap(), 2, None)]
    #[case::one_sided_marker(Smiles::parse_bytes(b"C(C)=C(Cl)/C").unwrap().into_table_ir(), 1, None)]
    #[case::plain_double(Smiles::parse_bytes(b"C=C").unwrap().into_table_ir(), 0, None)]
    #[case::cyclohexenone_carbonyl(Smiles::parse_bytes(b"O=C1/C=C\\CCC1").unwrap().into_table_ir(), 0, None)]
    #[case::cyclohexenone(Smiles::parse_bytes(b"O=C1/C=C\\CCC1").unwrap().into_table_ir(), 3, Some(StereoCoset::Lit(0)))]
    #[case::hexadiene_first(Smiles::parse_bytes(b"C/C=C/C=C/C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::hexadiene_second(Smiles::parse_bytes(b"C/C=C/C=C/C").unwrap().into_table_ir(), 3, Some(StereoCoset::Lit(1)))]
    #[case::hexadiene_ez_first(Smiles::parse_bytes(b"C/C=C/C=C\\C").unwrap().into_table_ir(), 1, Some(StereoCoset::Lit(1)))]
    #[case::hexadiene_ez_second(Smiles::parse_bytes(b"C/C=C/C=C\\C").unwrap().into_table_ir(), 3, Some(StereoCoset::Lit(0)))]
    fn test_raise_cis_trans_stereo(
        #[case] mol: TableMolecule,
        #[case] bond_idx: usize,
        #[case] expected: Option<StereoCoset>,
    ) {
        let expected = expected.map(|coset| StereoBondForm::new(StereoKind::CisTrans, coset));
        assert_eq!(
            mol.stereo_bonds
                .iter()
                .find(|frame| frame.bond as usize == bond_idx)
                .map(
                    |frame| raise_cis_trans_stereo(&mol, &OnceCell::new(), frame)
                        .map(|(_, stereo)| stereo)
                )
                .transpose(),
            Ok(expected)
        );
    }

    #[rstest]
    #[case::opening_closing("C[C@H]1CCCCO1", "O1CCCC[C@@H]1C", vec![6, 5, 4, 3, 2, 1, 0], vec![6, 0, 5, 4, 3, 2, 1], true)]
    #[case::mirror("C[C@H]1CCCCO1", "O1CCCC[C@H]1C", vec![6, 5, 4, 3, 2, 1, 0], vec![6, 0, 5, 4, 3, 2, 1], false)]
    #[case::ring_label("C[C@H]1CCCCO1", "C[C@H]%99CCCCO%99", vec![0, 1, 2, 3, 4, 5, 6], vec![0, 1, 2, 3, 4, 5, 6], true)]
    #[case::branch_order("N[C@H](F)Cl", "N[C@@H](Cl)F", vec![0, 1, 3, 2], vec![0, 2, 1], true)]
    #[case::root_hydrogen("[C@H](F)(Cl)Br", "F[C@@H](Cl)Br", vec![1, 0, 2, 3], vec![0, 1, 2], true)]
    #[case::lone_pair("C[S@](=O)CC", "C[S@@](CC)=O", vec![0, 1, 4, 2, 3], vec![0, 3, 1, 2], true)]
    #[case::mixed_digits("O1CCC[C@]21CCCC2", "O1CCC[C@@]12CCCC2", (0..9).collect(), (0..10).collect(), true)]
    #[case::two_closures("O1CCC2CC[C@]12F", "O1CCC2CC[C@@]21F", (0..8).collect(), (0..9).collect(), true)]
    #[case::explicit_hydrogen("C[C@]1([H])CCCCO1", "C[C@@]1(CCCCO1)[H]", vec![0, 1, 7, 2, 3, 4, 5, 6], vec![0, 1, 7, 2, 3, 4, 5, 6], true)]
    #[case::later_root("C.[C@H](F)(Cl)Br", "C.F[C@@H](Cl)Br", vec![0, 2, 1, 3, 4], vec![0, 1, 2], true)]
    fn test_table_molecule_try_into_ir_stereo_presentations(
        #[case] first: &str,
        #[case] second: &str,
        #[case] atoms: Vec<usize>,
        #[case] bonds: Vec<usize>,
        #[case] expected: bool,
        #[values(false, true)] is_extended: bool,
    ) {
        let tables = [first, second].map(|input| {
            if is_extended {
                TableMolecule::try_from(parse_extended_smiles_bytes(input.as_bytes()).unwrap())
                    .unwrap()
            } else {
                Smiles::parse(input).unwrap().into_table_ir()
            }
        });
        let first: Molecule = (&tables[0]).try_into_ir(&()).unwrap();
        let second: Molecule = (&tables[1]).try_into_ir(&()).unwrap();
        let mapping = MoleculeRemapping::new(
            GraphRemapping::new(
                Remapping::new(atoms.into_iter().map(NodeId::from).collect()).unwrap(),
                Remapping::new(bonds.into_iter().map(EdgeId::from).collect()).unwrap(),
            ),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::identity(1),
            Remapping::empty(),
        );
        assert_eq!(first.framed_eq_under(&second, &mapping), expected);
    }

    #[rstest]
    #[case::opening("C[C@H]1CCCCO1")]
    #[case::closing("O1CCCC[C@@H]1C")]
    #[case::multiple_digits("O1CCC[C@]21CCCC2")]
    #[case::lone_pair("C[S@](=O)CC")]
    #[case::alkene("F/C=C/F")]
    #[case::ring_direction("C/C=C1CO\\1")]
    #[case::conjugated("C/C=C/C=C/C")]
    fn test_table_molecule_try_into_ir_bond_storage(
        #[case] input: &str,
        #[values(false, true)] is_extended: bool,
        #[values("swap", "rotate", "reverse")] order: &str,
    ) {
        let table = if is_extended {
            TableMolecule::try_from(parse_extended_smiles_bytes(input.as_bytes()).unwrap()).unwrap()
        } else {
            Smiles::parse(input).unwrap().into_table_ir()
        };
        let mut images: Vec<_> = (0..table.bonds.len()).collect();
        match order {
            "swap" => images.swap(0, 1),
            "rotate" => images.rotate_left(1),
            "reverse" => images.reverse(),
            _ => unreachable!(),
        }
        let edges = Remapping::new(images.into_iter().map(EdgeId::from).collect()).unwrap();
        let mut reordered = table.clone();
        reordered.bonds = edges.remap_vec(reordered.bonds);
        for frame in &mut reordered.stereo_bonds {
            frame.bond = edges.map(EdgeId(frame.bond)).0;
        }
        assert_eq!(reordered.stereo_atoms, table.stereo_atoms);
        assert_eq!(
            TableMolecule::try_from(ExtendedMolecule::from(reordered.clone())).unwrap(),
            reordered
        );
        let first: Molecule = table.try_into_ir(&()).unwrap();
        let second: Molecule = (&reordered).try_into_ir(&()).unwrap();
        let stereo_bonds = Remapping::new(
            first
                .stereo_bonds()
                .iter()
                .map(|frame| {
                    let bond = edges.map(EdgeId(frame.site_id().0));
                    second
                        .stereo_bonds()
                        .at(BondId(bond.0))
                        .expect("remapped stereo site")
                        .id()
                })
                .collect(),
        )
        .unwrap();
        let mapping = MoleculeRemapping::new(
            GraphRemapping::new(Remapping::identity(table.atoms.len()), edges),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::empty(),
            Remapping::identity(table.stereo_atoms.len()),
            stereo_bonds,
        );
        assert!(first.framed_eq_under(&second, &mapping));
    }

    #[rstest]
    #[case::traversal("F/C=C/Cl", vec![Some(1)], "Cl/C=C/F", vec![Some(1)])]
    #[case::both_signs("F/C=C/Cl", vec![Some(1)], "F\\C=C\\Cl", vec![Some(1)])]
    #[case::opposite("F/C=C/Cl", vec![Some(1)], "F/C=C\\Cl", vec![Some(0)])]
    #[case::substituent("F/C(Cl)=C/Br", vec![Some(1)], "FC(/Cl)=C/Br", vec![Some(1)])]
    #[case::branch_order("F/C(Cl)=C/Br", vec![Some(1)], "Cl/C(F)=C\\Br", vec![Some(0)])]
    #[case::ring_marker("C/C=C1CO\\1", vec![Some(0)], "C/C=C/1CO1", vec![Some(0)])]
    #[case::both_ring_markers("C/C=C/1CO\\1", vec![Some(0)], "C/C=C/1CO1", vec![Some(0)])]
    #[case::conjugated("C/C=C/C=C/C", vec![Some(1), Some(1)], "C\\C=C\\C=C\\C", vec![Some(1), Some(1)])]
    #[case::conjugated_opposite("C/C=C/C=C/C", vec![Some(1), Some(1)], "C/C=C/C=C\\C", vec![Some(1), Some(0)])]
    #[case::unspecified("FC=CCl", vec![None], "F/C=CCl", vec![None])]
    #[case::partial_endpoint("F\\C=CF", vec![None], "FC=C/F", vec![None])]
    #[case::branch_viewpoint("C(/F)=C/F", vec![Some(0)], "F/C=C\\F", vec![Some(0)])]
    #[case::four_substituents("F/C(Cl)=C(/Br)I", vec![Some(1)], "F/C(/Cl)=C(/Br)\\I", vec![Some(1)])]
    #[case::opposite_branches("C(/F)(\\Cl)=C(/Br)\\I", vec![Some(0)], "F\\C(Cl)=C(/Br)I", vec![Some(0)])]
    #[case::partial_conjugated("C/C=C/C=CC", vec![Some(1), None], "CC=C/C=CC", vec![None, None])]
    #[case::separated_markers("C/C=CC=C/C", vec![None, None], "F/C=C/CC=CC", vec![Some(1), None])]
    #[case::triene("C/C=C/C=C/C=C/C", vec![Some(1), Some(1), Some(1)], "C/C=C/C=CC=C/C", vec![Some(1), None, None])]
    #[case::explicit_h_marker("C/C=C/C=CC(/[H])=C/C", vec![Some(1), None, Some(1)], "C/C=C/C=CC(\\[H])=C/C", vec![Some(1), None, Some(0)])]
    fn test_table_molecule_try_into_ir_bond_presentations(
        #[case] first: &str,
        #[case] first_cosets: Vec<Option<u32>>,
        #[case] second: &str,
        #[case] second_cosets: Vec<Option<u32>>,
    ) {
        for (input, expected) in [(first, first_cosets), (second, second_cosets)] {
            let basic = Smiles::parse(input).unwrap().into_table_ir();
            let extended = parse_extended_smiles_bytes(input.as_bytes()).unwrap();
            assert_eq!(ExtendedMolecule::from(basic.clone()), extended);
            let converted = TableMolecule::try_from(extended).unwrap();
            assert_eq!(converted, basic);
            for table in [basic, converted] {
                let molecule: Molecule = table.try_into_ir(&()).unwrap();
                let actual: Vec<_> = table
                    .bonds
                    .iter()
                    .enumerate()
                    .filter(|(_, bond)| bond.order == TableBondOrder::Double)
                    .map(|(index, _)| {
                        molecule
                            .stereo_bonds()
                            .at(BondId::from(index))
                            .map(|stereo| {
                                stereo.attributes().configuration.coset().unwrap().clone()
                            })
                    })
                    .collect();
                assert_eq!(
                    actual,
                    expected
                        .iter()
                        .map(|coset| coset.map(StereoCoset::Lit))
                        .collect::<Vec<_>>()
                );
            }
        }
    }

    #[rstest]
    #[case::absent("[F:7]C=CF", None)]
    #[case::partial("[F:7]/C=CF", None)]
    #[case::either("[F:7]C=CF |ctu:1|", Some(StereoCoset::Undetermined))]
    #[case::definite("[F:7]/C=C/F", Some(StereoCoset::Lit(1)))]
    fn test_table_molecule_try_into_ir_bond_assertion(
        #[case] input: &str,
        #[case] expected: Option<StereoCoset>,
    ) {
        let table = Smiles::parse_with(input, &SmilesIoConfig::chemaxon())
            .unwrap()
            .into_table_ir();
        assert_eq!(table.atoms[0].class, Some(7));
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        assert_eq!(
            molecule.stereo_bonds().at(BondId(1)).map(|stereo| stereo
                .attributes()
                .configuration
                .coset()
                .unwrap()
                .clone()),
            expected,
        );
    }

    #[rstest]
    #[case::alkene("F/C=C/Cl", vec![3, 2, 1, 0], vec![Some(1)])]
    #[case::opposite("F/C=C\\Cl", vec![3, 2, 1, 0], vec![Some(0)])]
    #[case::branched("F/C(Cl)=C/Br", vec![4, 3, 2, 1, 0], vec![Some(0)])]
    #[case::conjugated("C/C=C/C=C/C", vec![5, 4, 3, 2, 1, 0], vec![Some(1), Some(1)])]
    #[case::unspecified("F/C=CCl", vec![3, 2, 1, 0], vec![None])]
    #[case::one_direction("F/C=C/Cl", vec![1, 0, 2, 3], vec![Some(1)])]
    fn test_table_molecule_try_into_ir_bond_endpoints(
        #[case] input: &str,
        #[case] atoms: Vec<usize>,
        #[case] expected: Vec<Option<u32>>,
        #[values(false, true)] is_extended: bool,
    ) {
        let mut table = if is_extended {
            TableMolecule::try_from(parse_extended_smiles_bytes(input.as_bytes()).unwrap()).unwrap()
        } else {
            Smiles::parse(input).unwrap().into_table_ir()
        };
        let atoms = Remapping::new(atoms.into_iter().map(NodeId::from).collect()).unwrap();
        for frame in &mut table.stereo_bonds {
            if let BondConfiguration::Framed { references, .. } = &mut frame.configuration {
                let pair = table.bonds[frame.bond as usize].atoms;
                *references = references.map(|atom| atoms.map(NodeId(atom)).0);
                if atoms.map(NodeId(pair.first())) > atoms.map(NodeId(pair.second())) {
                    references.swap(0, 1);
                }
            }
        }
        table.atoms = atoms.remap_vec(table.atoms);
        for bond in &mut table.bonds {
            let first = atoms.map(NodeId(bond.atoms.first())).0;
            let second = atoms.map(NodeId(bond.atoms.second())).0;
            bond.atoms = AtomPair::new(first, second);
        }
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        let actual: Vec<_> = table
            .bonds
            .iter()
            .enumerate()
            .filter(|(_, bond)| bond.order == TableBondOrder::Double)
            .map(|(index, _)| {
                molecule
                    .stereo_bonds()
                    .at(BondId::from(index))
                    .map(|stereo| stereo.attributes().configuration.coset().unwrap().clone())
            })
            .collect();
        assert_eq!(
            actual,
            expected
                .into_iter()
                .map(|coset| coset.map(StereoCoset::Lit))
                .collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::first([0,4], BondRelation::SameSide, 0)]
    #[case::first_swap([2,4], BondRelation::OppositeSide, 0)]
    #[case::second_swap([0,5], BondRelation::OppositeSide, 0)]
    #[case::both_swap([2,5], BondRelation::SameSide, 0)]
    #[case::opposite([0,4], BondRelation::OppositeSide, 1)]
    fn test_table_molecule_try_into_ir_bond_references(
        #[case] references: [u32; 2],
        #[case] relation: BondRelation,
        #[case] expected: u32,
    ) {
        let mut table = Smiles::parse("FC(Cl)=C(Br)I").unwrap().into_table_ir();
        table.stereo_bonds = vec![StereoBond {
            bond: 2,
            configuration: BondConfiguration::Framed {
                references,
                relation,
            },
        }];
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        assert_eq!(
            molecule.stereo_bonds().at(BondId(2)).map(|stereo| stereo
                .attributes()
                .configuration
                .coset()
                .unwrap()
                .clone()),
            Some(StereoCoset::Lit(expected))
        );
    }

    #[rstest]
    #[case::index(vec![StereoBond { bond: 3, configuration: BondConfiguration::Either }], RaiseError::StereoBondIndexOutOfBounds { bond: 3 })]
    #[case::single(vec![StereoBond { bond: 0, configuration: BondConfiguration::Either }], RaiseError::UnsupportedStereoBond { bond: 0 })]
    #[case::reference(vec![StereoBond { bond: 1, configuration: BondConfiguration::Framed { references: [0,7], relation: BondRelation::SameSide } }], RaiseError::InvalidStereoBondReference { bond: 1, atom: 7 })]
    #[case::opposite_endpoint(vec![StereoBond { bond: 1, configuration: BondConfiguration::Framed { references: [2,3], relation: BondRelation::SameSide } }], RaiseError::InvalidStereoBondReference { bond: 1, atom: 2 })]
    #[case::duplicate(vec![StereoBond { bond: 1, configuration: BondConfiguration::Either }, StereoBond { bond: 1, configuration: BondConfiguration::Either }], RaiseError::DuplicateStereoBond { bond: 1 })]
    fn test_table_molecule_try_into_ir_bond_frames_error(
        #[case] frames: Vec<StereoBond>,
        #[case] expected: RaiseError,
    ) {
        let mut table = Smiles::parse("FC=CF").unwrap().into_table_ir();
        table.stereo_bonds = frames;
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(expected));
    }

    #[rstest]
    #[case::ordered([0,1])]
    #[case::reversed([1,0])]
    fn test_table_molecule_try_into_ir_bond_frame_order(#[case] order: [usize; 2]) {
        let mut table = TableMolecule::empty();
        table.atoms = vec![TableAtom::from_element(Element::C); 12];
        table.bonds = vec![
            TableBond {
                donation: Some(TableBondDonation::Donating),
                ..TableBond::new(8, 9, TableBondOrder::Single)
            },
            TableBond::new(0, 1, TableBondOrder::Single),
            TableBond::new(1, 2, TableBondOrder::Double),
            TableBond::new(2, 3, TableBondOrder::Single),
            TableBond {
                noncovalent: Some(BondNoncovalent::Hydrogen),
                ..TableBond::new(10, 11, TableBondOrder::Single)
            },
            TableBond::new(4, 5, TableBondOrder::Single),
            TableBond::new(5, 6, TableBondOrder::Double),
            TableBond::new(6, 7, TableBondOrder::Single),
        ];
        let frames = [
            StereoBond {
                bond: 2,
                configuration: BondConfiguration::Framed {
                    references: [0, 3],
                    relation: BondRelation::OppositeSide,
                },
            },
            StereoBond {
                bond: 6,
                configuration: BondConfiguration::Either,
            },
        ];
        table.stereo_bonds = order.map(|i| frames[i].clone()).to_vec();
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: table
                .atoms
                .iter()
                .map(|atom| atom.try_into_ir(&()).unwrap())
                .collect(),
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::new(NumForm::Lit(1))),
                (AtomId(1), AtomId(2), BondForm::new(NumForm::Lit(2))),
                (AtomId(2), AtomId(3), BondForm::new(NumForm::Lit(1))),
                (AtomId(4), AtomId(5), BondForm::new(NumForm::Lit(1))),
                (AtomId(5), AtomId(6), BondForm::new(NumForm::Lit(2))),
                (AtomId(6), AtomId(7), BondForm::new(NumForm::Lit(1))),
            ],
            stereo_bonds: vec![
                (
                    BondId(1),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::Virtual),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Virtual),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                ),
                (
                    BondId(4),
                    vec![
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::Virtual),
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(6), StereoLigandKind::Virtual),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
                ),
            ],
            dative: vec![(
                vec![AtomId(8)],
                AtomId(9),
                DativeBondForm::new(NumForm::Lit(1)),
            )],
            noncovalent: vec![(
                [AtomId(10), AtomId(11)],
                NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        });
        let original = table.clone();
        assert_eq!(table.try_into_ir(&()), Ok(expected));
        assert_eq!(table, original);
    }

    #[rstest]
    #[case::duplicate(&[3,1,3], RaiseError::DuplicateStereoBond { bond: 3 })]
    #[case::invalid(&[5,1,3], RaiseError::StereoBondIndexOutOfBounds { bond: 5 })]
    #[case::maximum_index(&[u32::MAX,3,1], RaiseError::StereoBondIndexOutOfBounds { bond: u32::MAX })]
    fn test_table_molecule_try_into_ir_bond_frame_order_error(
        #[case] sites: &[u32],
        #[case] expected: RaiseError,
    ) {
        let mut table = Smiles::parse("FC=CC=CF").unwrap().into_table_ir();
        table.stereo_bonds = sites
            .iter()
            .map(|&bond| StereoBond {
                bond,
                configuration: BondConfiguration::Either,
            })
            .collect();
        let original = table.clone();
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(expected));
        assert_eq!(table, original);
    }

    #[rstest]
    fn test_table_molecule_try_into_ir_bond_relations() {
        let mut table = Smiles::parse("N.B.FC=CF").unwrap().into_table_ir();
        let mut dative = TableBond::new(0, 1, TableBondOrder::Single);
        dative.donation = Some(TableBondDonation::Donating);
        table.bonds.insert(0, dative);
        table.stereo_bonds = vec![StereoBond {
            bond: 2,
            configuration: BondConfiguration::Framed {
                references: [2, 5],
                relation: BondRelation::OppositeSide,
            },
        }];
        let molecule: Molecule = table.try_into_ir(&()).unwrap();
        assert_eq!(
            molecule.stereo_bonds().at(BondId(1)).map(|stereo| stereo
                .attributes()
                .configuration
                .coset()
                .unwrap()
                .clone()),
            Some(StereoCoset::Lit(1))
        );
        table.stereo_bonds[0].bond = 0;
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(RaiseError::UnsupportedStereoBond { bond: 0 }));
    }

    #[rstest]
    #[case::donating(Some(TableBondDonation::Donating), None)]
    #[case::accepting(Some(TableBondDonation::Accepting), None)]
    #[case::shared(Some(TableBondDonation::Shared), None)]
    #[case::noncovalent(None, Some(BondNoncovalent::Hydrogen))]
    fn test_table_molecule_try_into_ir_bond_relations_error(
        #[case] donation: Option<TableBondDonation>,
        #[case] noncovalent: Option<BondNoncovalent>,
    ) {
        let mut table = Smiles::parse("FC=CF").unwrap().into_table_ir();
        table.bonds[1].donation = donation;
        table.bonds[1].noncovalent = noncovalent;
        table.stereo_bonds = vec![StereoBond {
            bond: 1,
            configuration: BondConfiguration::Either,
        }];
        let result: Result<Molecule, _> = table.try_into_ir(&());
        assert_eq!(result, Err(RaiseError::UnsupportedStereoBond { bond: 1 }));
    }

    #[rstest]
    #[case::one(&[2], &[4], [2,4], Ok(0))]
    #[case::two(&[3,2], &[5,4], [2,4], Ok(0))]
    #[case::duplicates(&[3,3,2,3,2], &[5,4,5,4], [2,4], Ok(0))]
    #[case::first_swap(&[3,2], &[5,4], [3,4], Ok(1))]
    #[case::second_swap(&[3,2], &[5,4], [2,5], Ok(1))]
    #[case::both_swap(&[3,2], &[5,4], [3,5], Ok(0))]
    #[case::zero(&[], &[4], [2,4], Err(RaiseError::InvalidStereoBondReference { bond: 0, atom: 2 }))]
    #[case::excess(&[2,3,5], &[4], [2,4], Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    #[case::late_reference(&[3,5,4,2], &[4], [2,4], Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    #[case::absent_reference(&[3,5,4], &[4], [2,4], Err(RaiseError::InvalidStereoBondReference { bond: 0, atom: 2 }))]
    #[case::second_excess(&[2], &[3,5,4], [2,4], Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    #[case::shared(&[2,3], &[3,4], [2,4], Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    fn test_raise_cis_trans_stereo_incidences(
        #[case] first: &[u32],
        #[case] second: &[u32],
        #[case] references: [u32; 2],
        #[case] expected: Result<u32, RaiseError>,
    ) {
        let mut table = TableMolecule::empty();
        table.atoms = vec![TableAtom::from_element(Element::C); 6];
        table
            .bonds
            .push(TableBond::new(0, 1, TableBondOrder::Double));
        for (endpoint, ligands) in [(0, first), (1, second)] {
            table.bonds.extend(
                ligands
                    .iter()
                    .map(|&atom| TableBond::new(endpoint, atom, TableBondOrder::Single)),
            );
        }
        let frame = StereoBond {
            bond: 0,
            configuration: BondConfiguration::Framed {
                references,
                relation: BondRelation::SameSide,
            },
        };
        assert_eq!(
            raise_cis_trans_stereo(&table, &OnceCell::new(), &frame).map(|(_, stereo)| stereo),
            expected
                .map(|value| StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(value))),
        );
    }

    #[rstest]
    #[case::cumulated(&[2], TableBondOrder::Double, None, None, Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    #[case::excess(&[2,3], TableBondOrder::Single, None, None, Err(RaiseError::UnsupportedStereoBond { bond: 0 }))]
    #[case::donation(&[2,3], TableBondOrder::Single, Some(TableBondDonation::Donating), None, Ok(0))]
    #[case::noncovalent(
        &[2,3],
        TableBondOrder::Single,
        None,
        Some(BondNoncovalent::Hydrogen),
        Ok(0)
    )]
    fn test_raise_cis_trans_stereo_context(
        #[case] first: &[u32],
        #[case] order: TableBondOrder,
        #[case] donation: Option<TableBondDonation>,
        #[case] noncovalent: Option<BondNoncovalent>,
        #[case] expected: Result<u32, RaiseError>,
    ) {
        let mut table = TableMolecule::empty();
        table.atoms = vec![TableAtom::from_element(Element::C); 6];
        table.bonds = vec![
            TableBond::new(0, 1, TableBondOrder::Double),
            TableBond::new(1, 4, TableBondOrder::Single),
            TableBond {
                donation,
                noncovalent,
                ..TableBond::new(0, 5, order)
            },
        ];
        table.bonds.extend(
            first
                .iter()
                .map(|&atom| TableBond::new(0, atom, TableBondOrder::Single)),
        );
        let frame = StereoBond {
            bond: 0,
            configuration: BondConfiguration::Framed {
                references: [2, 4],
                relation: BondRelation::SameSide,
            },
        };
        assert_eq!(
            raise_cis_trans_stereo(&table, &OnceCell::new(), &frame).map(|(_, stereo)| stereo),
            expected
                .map(|value| StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(value))),
        );
    }
}
