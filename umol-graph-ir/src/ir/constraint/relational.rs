//! Cross-entity relational constraints.
//!
//! A `RelationalConstraint` relates one entity kind to one or more other entity kinds
//! by reference. Every variant carries at least two indices (the outer entity
//! plus one or more inner atom/bond refs) or one index plus a delegated
//! predicate over a role position.
//!
//! Relational constraints live **only** at molecule scope — as entries in
//! `Molecule::constraints` (via `Constraint::Relational(...)`) or inside
//! `And`/`Or`/`Not` combinators. They cannot be inline on an entity form:
//! the per-entity constraint containers are narrowed to value-only
//! variants so ref-bearing constraints are unrepresentable inline.
//!
//! Two groups of relational predicates share the enum:
//! - **Role identity / set membership**: `Donor`, `Donors`, `ContainsAllDonors`,
//!   `Acceptor`, `Parallels`, `Ends`, `Atoms`, `Contains`, `ContainsAll` —
//!   constrain an atom/bond identity to a role or set membership.
//! - **Role predicate**: `AllDonors`, `AnyDonor`, `AcceptorSatisfies`,
//!   `AllAtoms`, `AnyAtom`, `EndsSatisfy` — delegate an `AtomConstraintForm` to a
//!   role position, quantified over the matching participants.

use super::super::compact::MoleculeCompaction;
use super::super::correspondence::MoleculeCorrespondence;
use super::super::entity::Entity;
use super::super::error::Contradiction;
use super::super::frame::OverlaysFrameAction;
use super::super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::super::traits::{FrameTransport, Normalize};
use super::atom::AtomConstraintForm;
use super::molecule::{ConstraintFrameActionDomain, ConstraintFrameActions};

/// Cross-entity constraint relating one overlay entity (dative bond, aromatic
/// system, multicenter bond, noncovalent bond, stereo atom, stereo bond) to
/// atoms, bonds, or atom predicates by reference. Stereo variants constrain the
/// site identity and the atom-kind ligands. Lives only at molecule scope (in
/// [`Constraint::Relational`](super::Constraint::Relational) or inside
/// `And`/`Or`/`Not`); cannot appear inline on an entity.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RelationalConstraint {
    /// Dative bond `bond` has exactly `atoms` as its donors (as a set).
    DativeBondDonors {
        bond: DativeBondId,
        atoms: Vec<AtomId>,
    },
    /// `atom` is one of the donors of dative bond `bond`.
    DativeBondDonor { bond: DativeBondId, atom: AtomId },
    /// Every atom in `atoms` is a donor of dative bond `bond` (set inclusion,
    /// not equality).
    DativeBondContainsAllDonors {
        bond: DativeBondId,
        atoms: Vec<AtomId>,
    },
    /// Every donor of dative bond `bond` satisfies `predicate`.
    DativeBondAllDonors {
        bond: DativeBondId,
        predicate: Box<AtomConstraintForm>,
    },
    /// At least one donor of dative bond `bond` satisfies `predicate`.
    DativeBondAnyDonor {
        bond: DativeBondId,
        predicate: Box<AtomConstraintForm>,
    },
    /// The acceptor of dative bond `bond` is `atom`.
    DativeBondAcceptor { bond: DativeBondId, atom: AtomId },
    /// The acceptor of dative bond `bond` satisfies `predicate`.
    DativeBondAcceptorSatisfies {
        bond: DativeBondId,
        predicate: Box<AtomConstraintForm>,
    },
    /// Dative bond `dative` is parallel to a localized bond `parallel`
    /// (same atom pair).
    DativeBondParallels {
        dative: DativeBondId,
        parallel: BondId,
    },

    /// Aromatic system `system` consists of exactly `atoms` (as a set).
    AromaticSystemAtoms {
        system: AromaticSystemId,
        atoms: Vec<AtomId>,
    },
    /// `atom` is one of the atoms participating in aromatic system `system`.
    AromaticSystemContains {
        system: AromaticSystemId,
        atom: AtomId,
    },
    /// Every atom in `atoms` participates in aromatic system `system`
    /// (set inclusion, not equality).
    AromaticSystemContainsAll {
        system: AromaticSystemId,
        atoms: Vec<AtomId>,
    },
    /// Every atom of aromatic system `system` satisfies `predicate`.
    AromaticSystemAllAtoms {
        system: AromaticSystemId,
        predicate: Box<AtomConstraintForm>,
    },
    /// At least one atom of aromatic system `system` satisfies `predicate`.
    AromaticSystemAnyAtom {
        system: AromaticSystemId,
        predicate: Box<AtomConstraintForm>,
    },

    /// Multicenter bond `bond` consists of exactly `atoms` (as a set).
    MulticenterBondAtoms {
        bond: MulticenterBondId,
        atoms: Vec<AtomId>,
    },
    /// `atom` is one of the participants in multicenter bond `bond`.
    MulticenterBondContains {
        bond: MulticenterBondId,
        atom: AtomId,
    },
    /// Every atom in `atoms` participates in multicenter bond `bond`.
    MulticenterBondContainsAll {
        bond: MulticenterBondId,
        atoms: Vec<AtomId>,
    },
    /// Every participating atom of multicenter bond `bond` satisfies
    /// `predicate`.
    MulticenterBondAllAtoms {
        bond: MulticenterBondId,
        predicate: Box<AtomConstraintForm>,
    },
    /// At least one participating atom of multicenter bond `bond` satisfies
    /// `predicate`.
    MulticenterBondAnyAtom {
        bond: MulticenterBondId,
        predicate: Box<AtomConstraintForm>,
    },

    /// Noncovalent bond `bond` connects exactly the pair `atoms` (unordered).
    NoncovalentBondEnds {
        bond: NoncovalentBondId,
        atoms: [AtomId; 2],
    },
    /// `atom` is one of the two endpoints of noncovalent bond `bond`.
    NoncovalentBondContains {
        bond: NoncovalentBondId,
        atom: AtomId,
    },
    /// The two endpoints of noncovalent bond `bond` satisfy `predicates[0]`
    /// and `predicates[1]` respectively. Order is not symmetric: the bond
    /// stores its endpoints as an unordered pair, but each predicate is
    /// associated with one specific role position.
    NoncovalentBondEndsSatisfy {
        bond: NoncovalentBondId,
        predicates: [Box<AtomConstraintForm>; 2],
    },

    /// The site of stereo atom `stereo_atom` is `atom`.
    StereoAtomSite {
        stereo_atom: StereoAtomId,
        atom: AtomId,
    },
    /// `atom` is one of the atom-kind ligands of stereo atom `stereo_atom`.
    StereoAtomContains {
        stereo_atom: StereoAtomId,
        atom: AtomId,
    },
    /// The atom-kind ligands of stereo atom `stereo_atom` are exactly `atoms`
    /// (as a set; ligand order/configuration is the inline coset's concern).
    StereoAtomLigands {
        stereo_atom: StereoAtomId,
        atoms: Vec<AtomId>,
    },
    /// Every atom-kind ligand of stereo atom `stereo_atom` satisfies `predicate`.
    StereoAtomAllLigands {
        stereo_atom: StereoAtomId,
        predicate: Box<AtomConstraintForm>,
    },
    /// At least one atom-kind ligand of stereo atom `stereo_atom` satisfies
    /// `predicate`.
    StereoAtomAnyLigand {
        stereo_atom: StereoAtomId,
        predicate: Box<AtomConstraintForm>,
    },

    /// The site of stereo bond `stereo_bond` is `bond`.
    StereoBondSite {
        stereo_bond: StereoBondId,
        bond: BondId,
    },
    /// `atom` is one of the atom-kind ligands of stereo bond `stereo_bond`.
    StereoBondContains {
        stereo_bond: StereoBondId,
        atom: AtomId,
    },
    /// The atom-kind ligands of stereo bond `stereo_bond` are exactly `atoms`
    /// (as a set).
    StereoBondLigands {
        stereo_bond: StereoBondId,
        atoms: Vec<AtomId>,
    },
    /// Every atom-kind ligand of stereo bond `stereo_bond` satisfies `predicate`.
    StereoBondAllLigands {
        stereo_bond: StereoBondId,
        predicate: Box<AtomConstraintForm>,
    },
    /// At least one atom-kind ligand of stereo bond `stereo_bond` satisfies
    /// `predicate`.
    StereoBondAnyLigand {
        stereo_bond: StereoBondId,
        predicate: Box<AtomConstraintForm>,
    },
}

impl RelationalConstraint {
    /// Whether any delegated atom predicate in this relational constraint is a ring constraint.
    pub fn has_ring_constraints(&self) -> bool {
        match self {
            Self::DativeBondAllDonors { predicate, .. }
            | Self::DativeBondAnyDonor { predicate, .. }
            | Self::DativeBondAcceptorSatisfies { predicate, .. }
            | Self::AromaticSystemAllAtoms { predicate, .. }
            | Self::AromaticSystemAnyAtom { predicate, .. }
            | Self::MulticenterBondAllAtoms { predicate, .. }
            | Self::MulticenterBondAnyAtom { predicate, .. }
            | Self::StereoAtomAllLigands { predicate, .. }
            | Self::StereoAtomAnyLigand { predicate, .. }
            | Self::StereoBondAllLigands { predicate, .. }
            | Self::StereoBondAnyLigand { predicate, .. } => predicate.key().is_ring(),
            Self::NoncovalentBondEndsSatisfy { predicates, .. } => {
                predicates.iter().any(|predicate| predicate.key().is_ring())
            }
            Self::DativeBondDonors { .. }
            | Self::DativeBondDonor { .. }
            | Self::DativeBondContainsAllDonors { .. }
            | Self::DativeBondAcceptor { .. }
            | Self::DativeBondParallels { .. }
            | Self::AromaticSystemAtoms { .. }
            | Self::AromaticSystemContains { .. }
            | Self::AromaticSystemContainsAll { .. }
            | Self::MulticenterBondAtoms { .. }
            | Self::MulticenterBondContains { .. }
            | Self::MulticenterBondContainsAll { .. }
            | Self::NoncovalentBondEnds { .. }
            | Self::NoncovalentBondContains { .. }
            | Self::StereoAtomSite { .. }
            | Self::StereoAtomContains { .. }
            | Self::StereoAtomLigands { .. }
            | Self::StereoBondSite { .. }
            | Self::StereoBondContains { .. }
            | Self::StereoBondLigands { .. } => false,
        }
    }

    /// Remap all indices this constraint carries. Returns `None` if any
    /// referenced entity has been removed by the remapping.
    pub fn compact(self, compaction: &MoleculeCompaction) -> Option<Self> {
        Some(match self {
            Self::DativeBondDonors { bond, atoms } => {
                let bond = compaction.compact_dative_bond(bond)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::DativeBondDonors {
                    bond,
                    atoms: atoms?,
                }
            }
            Self::DativeBondDonor { bond, atom } => Self::DativeBondDonor {
                bond: compaction.compact_dative_bond(bond)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::DativeBondContainsAllDonors { bond, atoms } => {
                let bond = compaction.compact_dative_bond(bond)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::DativeBondContainsAllDonors {
                    bond,
                    atoms: atoms?,
                }
            }
            Self::DativeBondAllDonors { bond, predicate } => Self::DativeBondAllDonors {
                bond: compaction.compact_dative_bond(bond)?,
                predicate,
            },
            Self::DativeBondAnyDonor { bond, predicate } => Self::DativeBondAnyDonor {
                bond: compaction.compact_dative_bond(bond)?,
                predicate,
            },
            Self::DativeBondAcceptor { bond, atom } => Self::DativeBondAcceptor {
                bond: compaction.compact_dative_bond(bond)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::DativeBondAcceptorSatisfies { bond, predicate } => {
                Self::DativeBondAcceptorSatisfies {
                    bond: compaction.compact_dative_bond(bond)?,
                    predicate,
                }
            }
            Self::DativeBondParallels { dative, parallel } => Self::DativeBondParallels {
                dative: compaction.compact_dative_bond(dative)?,
                parallel: compaction.compact_bond(parallel)?,
            },
            Self::AromaticSystemAtoms { system, atoms } => {
                let system = compaction.compact_aromatic_system(system)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::AromaticSystemAtoms {
                    system,
                    atoms: atoms?,
                }
            }
            Self::AromaticSystemContains { system, atom } => Self::AromaticSystemContains {
                system: compaction.compact_aromatic_system(system)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::AromaticSystemContainsAll { system, atoms } => {
                let system = compaction.compact_aromatic_system(system)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::AromaticSystemContainsAll {
                    system,
                    atoms: atoms?,
                }
            }
            Self::AromaticSystemAllAtoms { system, predicate } => Self::AromaticSystemAllAtoms {
                system: compaction.compact_aromatic_system(system)?,
                predicate,
            },
            Self::AromaticSystemAnyAtom { system, predicate } => Self::AromaticSystemAnyAtom {
                system: compaction.compact_aromatic_system(system)?,
                predicate,
            },
            Self::MulticenterBondAtoms { bond, atoms } => {
                let bond = compaction.compact_multicenter_bond(bond)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::MulticenterBondAtoms {
                    bond,
                    atoms: atoms?,
                }
            }
            Self::MulticenterBondContains { bond, atom } => Self::MulticenterBondContains {
                bond: compaction.compact_multicenter_bond(bond)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::MulticenterBondContainsAll { bond, atoms } => {
                let bond = compaction.compact_multicenter_bond(bond)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::MulticenterBondContainsAll {
                    bond,
                    atoms: atoms?,
                }
            }
            Self::MulticenterBondAllAtoms { bond, predicate } => Self::MulticenterBondAllAtoms {
                bond: compaction.compact_multicenter_bond(bond)?,
                predicate,
            },
            Self::MulticenterBondAnyAtom { bond, predicate } => Self::MulticenterBondAnyAtom {
                bond: compaction.compact_multicenter_bond(bond)?,
                predicate,
            },
            Self::NoncovalentBondEnds { bond, atoms } => {
                let bond = compaction.compact_noncovalent_bond(bond)?;
                let [a, b] = atoms;
                Self::NoncovalentBondEnds {
                    bond,
                    atoms: [compaction.compact_atom(a)?, compaction.compact_atom(b)?],
                }
            }
            Self::NoncovalentBondContains { bond, atom } => Self::NoncovalentBondContains {
                bond: compaction.compact_noncovalent_bond(bond)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::NoncovalentBondEndsSatisfy { bond, predicates } => {
                Self::NoncovalentBondEndsSatisfy {
                    bond: compaction.compact_noncovalent_bond(bond)?,
                    predicates,
                }
            }
            Self::StereoAtomSite { stereo_atom, atom } => Self::StereoAtomSite {
                stereo_atom: compaction.compact_stereo_atom(stereo_atom)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::StereoAtomContains { stereo_atom, atom } => Self::StereoAtomContains {
                stereo_atom: compaction.compact_stereo_atom(stereo_atom)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::StereoAtomLigands { stereo_atom, atoms } => {
                let stereo_atom = compaction.compact_stereo_atom(stereo_atom)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::StereoAtomLigands {
                    stereo_atom,
                    atoms: atoms?,
                }
            }
            Self::StereoAtomAllLigands {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAllLigands {
                stereo_atom: compaction.compact_stereo_atom(stereo_atom)?,
                predicate,
            },
            Self::StereoAtomAnyLigand {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAnyLigand {
                stereo_atom: compaction.compact_stereo_atom(stereo_atom)?,
                predicate,
            },
            Self::StereoBondSite { stereo_bond, bond } => Self::StereoBondSite {
                stereo_bond: compaction.compact_stereo_bond(stereo_bond)?,
                bond: compaction.compact_bond(bond)?,
            },
            Self::StereoBondContains { stereo_bond, atom } => Self::StereoBondContains {
                stereo_bond: compaction.compact_stereo_bond(stereo_bond)?,
                atom: compaction.compact_atom(atom)?,
            },
            Self::StereoBondLigands { stereo_bond, atoms } => {
                let stereo_bond = compaction.compact_stereo_bond(stereo_bond)?;
                let atoms: Option<Vec<_>> = atoms
                    .into_iter()
                    .map(|a| compaction.compact_atom(a))
                    .collect();
                Self::StereoBondLigands {
                    stereo_bond,
                    atoms: atoms?,
                }
            }
            Self::StereoBondAllLigands {
                stereo_bond,
                predicate,
            } => Self::StereoBondAllLigands {
                stereo_bond: compaction.compact_stereo_bond(stereo_bond)?,
                predicate,
            },
            Self::StereoBondAnyLigand {
                stereo_bond,
                predicate,
            } => Self::StereoBondAnyLigand {
                stereo_bond: compaction.compact_stereo_bond(stereo_bond)?,
                predicate,
            },
        })
    }

    /// Map every entity reference, preserving predicates and frame positions.
    ///
    /// # Panics
    /// Panics when a referenced entity has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every constraint reference")
    }

    /// Map every entity reference, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images. No constraint is dropped.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::DativeBondDonors { bond, atoms } => Self::DativeBondDonors {
                bond: correspondence.dative_bonds().right_of(bond)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::DativeBondDonor { bond, atom } => Self::DativeBondDonor {
                bond: correspondence.dative_bonds().right_of(bond)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::DativeBondContainsAllDonors { bond, atoms } => {
                Self::DativeBondContainsAllDonors {
                    bond: correspondence.dative_bonds().right_of(bond)?,
                    atoms: atoms
                        .into_iter()
                        .map(|a| correspondence.atoms().right_of(a))
                        .collect::<Option<Vec<_>>>()?,
                }
            }
            Self::DativeBondAllDonors { bond, predicate } => Self::DativeBondAllDonors {
                bond: correspondence.dative_bonds().right_of(bond)?,
                predicate,
            },
            Self::DativeBondAnyDonor { bond, predicate } => Self::DativeBondAnyDonor {
                bond: correspondence.dative_bonds().right_of(bond)?,
                predicate,
            },
            Self::DativeBondAcceptor { bond, atom } => Self::DativeBondAcceptor {
                bond: correspondence.dative_bonds().right_of(bond)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::DativeBondAcceptorSatisfies { bond, predicate } => {
                Self::DativeBondAcceptorSatisfies {
                    bond: correspondence.dative_bonds().right_of(bond)?,
                    predicate,
                }
            }
            Self::DativeBondParallels { dative, parallel } => Self::DativeBondParallels {
                dative: correspondence.dative_bonds().right_of(dative)?,
                parallel: correspondence.bonds().right_of(parallel)?,
            },
            Self::AromaticSystemAtoms { system, atoms } => Self::AromaticSystemAtoms {
                system: correspondence.aromatic_systems().right_of(system)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::AromaticSystemContains { system, atom } => Self::AromaticSystemContains {
                system: correspondence.aromatic_systems().right_of(system)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::AromaticSystemContainsAll { system, atoms } => Self::AromaticSystemContainsAll {
                system: correspondence.aromatic_systems().right_of(system)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::AromaticSystemAllAtoms { system, predicate } => Self::AromaticSystemAllAtoms {
                system: correspondence.aromatic_systems().right_of(system)?,
                predicate,
            },
            Self::AromaticSystemAnyAtom { system, predicate } => Self::AromaticSystemAnyAtom {
                system: correspondence.aromatic_systems().right_of(system)?,
                predicate,
            },
            Self::MulticenterBondAtoms { bond, atoms } => Self::MulticenterBondAtoms {
                bond: correspondence.multicenter_bonds().right_of(bond)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::MulticenterBondContains { bond, atom } => Self::MulticenterBondContains {
                bond: correspondence.multicenter_bonds().right_of(bond)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::MulticenterBondContainsAll { bond, atoms } => Self::MulticenterBondContainsAll {
                bond: correspondence.multicenter_bonds().right_of(bond)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::MulticenterBondAllAtoms { bond, predicate } => Self::MulticenterBondAllAtoms {
                bond: correspondence.multicenter_bonds().right_of(bond)?,
                predicate,
            },
            Self::MulticenterBondAnyAtom { bond, predicate } => Self::MulticenterBondAnyAtom {
                bond: correspondence.multicenter_bonds().right_of(bond)?,
                predicate,
            },
            Self::NoncovalentBondEnds { bond, atoms } => {
                let [a, b] = atoms;
                Self::NoncovalentBondEnds {
                    bond: correspondence.noncovalent_bonds().right_of(bond)?,
                    atoms: [
                        correspondence.atoms().right_of(a)?,
                        correspondence.atoms().right_of(b)?,
                    ],
                }
            }
            Self::NoncovalentBondContains { bond, atom } => Self::NoncovalentBondContains {
                bond: correspondence.noncovalent_bonds().right_of(bond)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::NoncovalentBondEndsSatisfy { bond, predicates } => {
                Self::NoncovalentBondEndsSatisfy {
                    bond: correspondence.noncovalent_bonds().right_of(bond)?,
                    predicates,
                }
            }
            Self::StereoAtomSite { stereo_atom, atom } => Self::StereoAtomSite {
                stereo_atom: correspondence.stereo_atoms().right_of(stereo_atom)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::StereoAtomContains { stereo_atom, atom } => Self::StereoAtomContains {
                stereo_atom: correspondence.stereo_atoms().right_of(stereo_atom)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::StereoAtomLigands { stereo_atom, atoms } => Self::StereoAtomLigands {
                stereo_atom: correspondence.stereo_atoms().right_of(stereo_atom)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::StereoAtomAllLigands {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAllLigands {
                stereo_atom: correspondence.stereo_atoms().right_of(stereo_atom)?,
                predicate,
            },
            Self::StereoAtomAnyLigand {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAnyLigand {
                stereo_atom: correspondence.stereo_atoms().right_of(stereo_atom)?,
                predicate,
            },
            Self::StereoBondSite { stereo_bond, bond } => Self::StereoBondSite {
                stereo_bond: correspondence.stereo_bonds().right_of(stereo_bond)?,
                bond: correspondence.bonds().right_of(bond)?,
            },
            Self::StereoBondContains { stereo_bond, atom } => Self::StereoBondContains {
                stereo_bond: correspondence.stereo_bonds().right_of(stereo_bond)?,
                atom: correspondence.atoms().right_of(atom)?,
            },
            Self::StereoBondLigands { stereo_bond, atoms } => Self::StereoBondLigands {
                stereo_bond: correspondence.stereo_bonds().right_of(stereo_bond)?,
                atoms: atoms
                    .into_iter()
                    .map(|a| correspondence.atoms().right_of(a))
                    .collect::<Option<Vec<_>>>()?,
            },
            Self::StereoBondAllLigands {
                stereo_bond,
                predicate,
            } => Self::StereoBondAllLigands {
                stereo_bond: correspondence.stereo_bonds().right_of(stereo_bond)?,
                predicate,
            },
            Self::StereoBondAnyLigand {
                stereo_bond,
                predicate,
            } => Self::StereoBondAnyLigand {
                stereo_bond: correspondence.stereo_bonds().right_of(stereo_bond)?,
                predicate,
            },
        })
    }
}

impl FrameTransport for RelationalConstraint {
    type Action = OverlaysFrameAction;

    fn reframe_by(self, actions: &Self::Action) -> Option<Self> {
        self.reframe_by_actions(actions).ok()
    }
}

impl RelationalConstraint {
    pub(super) fn reframe_by_actions(
        self,
        actions: &impl ConstraintFrameActions,
    ) -> Result<Self, Entity> {
        Ok(match self {
            Self::NoncovalentBondEndsSatisfy { bond, predicates } => {
                let entity = Entity::NoncovalentBond(bond);
                let action = actions.noncovalent_bond_action(bond).ok_or(entity)?;
                let predicates: [Box<AtomConstraintForm>; 2] = action
                    .act(&predicates)
                    .ok_or(entity)?
                    .try_into()
                    .map_err(|_| entity)?;
                Self::NoncovalentBondEndsSatisfy { bond, predicates }
            }
            invariant @ (Self::DativeBondDonors { .. }
            | Self::DativeBondDonor { .. }
            | Self::DativeBondContainsAllDonors { .. }
            | Self::DativeBondAllDonors { .. }
            | Self::DativeBondAnyDonor { .. }
            | Self::DativeBondAcceptor { .. }
            | Self::DativeBondAcceptorSatisfies { .. }
            | Self::DativeBondParallels { .. }
            | Self::AromaticSystemAtoms { .. }
            | Self::AromaticSystemContains { .. }
            | Self::AromaticSystemContainsAll { .. }
            | Self::AromaticSystemAllAtoms { .. }
            | Self::AromaticSystemAnyAtom { .. }
            | Self::MulticenterBondAtoms { .. }
            | Self::MulticenterBondContains { .. }
            | Self::MulticenterBondContainsAll { .. }
            | Self::MulticenterBondAllAtoms { .. }
            | Self::MulticenterBondAnyAtom { .. }
            | Self::NoncovalentBondEnds { .. }
            | Self::NoncovalentBondContains { .. }
            | Self::StereoAtomSite { .. }
            | Self::StereoAtomContains { .. }
            | Self::StereoAtomLigands { .. }
            | Self::StereoAtomAllLigands { .. }
            | Self::StereoAtomAnyLigand { .. }
            | Self::StereoBondSite { .. }
            | Self::StereoBondContains { .. }
            | Self::StereoBondLigands { .. }
            | Self::StereoBondAllLigands { .. }
            | Self::StereoBondAnyLigand { .. }) => invariant,
        })
    }

    pub(super) fn collect_frame_action_domain(&self, domain: &mut ConstraintFrameActionDomain) {
        match self {
            Self::NoncovalentBondEndsSatisfy { bond, .. } => domain.insert_noncovalent_bond(*bond),
            Self::DativeBondDonors { .. }
            | Self::DativeBondDonor { .. }
            | Self::DativeBondContainsAllDonors { .. }
            | Self::DativeBondAllDonors { .. }
            | Self::DativeBondAnyDonor { .. }
            | Self::DativeBondAcceptor { .. }
            | Self::DativeBondAcceptorSatisfies { .. }
            | Self::DativeBondParallels { .. }
            | Self::AromaticSystemAtoms { .. }
            | Self::AromaticSystemContains { .. }
            | Self::AromaticSystemContainsAll { .. }
            | Self::AromaticSystemAllAtoms { .. }
            | Self::AromaticSystemAnyAtom { .. }
            | Self::MulticenterBondAtoms { .. }
            | Self::MulticenterBondContains { .. }
            | Self::MulticenterBondContainsAll { .. }
            | Self::MulticenterBondAllAtoms { .. }
            | Self::MulticenterBondAnyAtom { .. }
            | Self::NoncovalentBondEnds { .. }
            | Self::NoncovalentBondContains { .. }
            | Self::StereoAtomSite { .. }
            | Self::StereoAtomContains { .. }
            | Self::StereoAtomLigands { .. }
            | Self::StereoAtomAllLigands { .. }
            | Self::StereoAtomAnyLigand { .. }
            | Self::StereoBondSite { .. }
            | Self::StereoBondContains { .. }
            | Self::StereoBondLigands { .. }
            | Self::StereoBondAllLigands { .. }
            | Self::StereoBondAnyLigand { .. } => {}
        }
    }
}

impl Normalize for RelationalConstraint {
    /// Normalize any inner `AtomConstraintForm` predicate and canonicalize atom sets.
    fn normalize(self) -> Result<Self, Contradiction> {
        let normalize_atoms = |mut atoms: Vec<AtomId>| {
            atoms.sort_unstable();
            atoms.dedup();
            atoms
        };
        Ok(match self {
            Self::DativeBondDonors { bond, atoms } => Self::DativeBondDonors {
                bond,
                atoms: normalize_atoms(atoms),
            },
            Self::DativeBondContainsAllDonors { bond, atoms } => {
                Self::DativeBondContainsAllDonors {
                    bond,
                    atoms: normalize_atoms(atoms),
                }
            }
            Self::DativeBondAllDonors { bond, predicate } => Self::DativeBondAllDonors {
                bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::DativeBondAnyDonor { bond, predicate } => Self::DativeBondAnyDonor {
                bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::DativeBondAcceptorSatisfies { bond, predicate } => {
                Self::DativeBondAcceptorSatisfies {
                    bond,
                    predicate: Box::new((*predicate).normalize()?),
                }
            }
            Self::AromaticSystemAllAtoms { system, predicate } => Self::AromaticSystemAllAtoms {
                system,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::AromaticSystemAnyAtom { system, predicate } => Self::AromaticSystemAnyAtom {
                system,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::AromaticSystemAtoms { system, atoms } => Self::AromaticSystemAtoms {
                system,
                atoms: normalize_atoms(atoms),
            },
            Self::AromaticSystemContainsAll { system, atoms } => Self::AromaticSystemContainsAll {
                system,
                atoms: normalize_atoms(atoms),
            },
            Self::MulticenterBondAllAtoms { bond, predicate } => Self::MulticenterBondAllAtoms {
                bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::MulticenterBondAnyAtom { bond, predicate } => Self::MulticenterBondAnyAtom {
                bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::MulticenterBondAtoms { bond, atoms } => Self::MulticenterBondAtoms {
                bond,
                atoms: normalize_atoms(atoms),
            },
            Self::MulticenterBondContainsAll { bond, atoms } => Self::MulticenterBondContainsAll {
                bond,
                atoms: normalize_atoms(atoms),
            },
            Self::NoncovalentBondEndsSatisfy { bond, predicates } => {
                let [a, b] = predicates;
                Self::NoncovalentBondEndsSatisfy {
                    bond,
                    predicates: [Box::new((*a).normalize()?), Box::new((*b).normalize()?)],
                }
            }
            Self::NoncovalentBondEnds { bond, mut atoms } => {
                atoms.sort_unstable();
                Self::NoncovalentBondEnds { bond, atoms }
            }
            Self::StereoAtomAllLigands {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAllLigands {
                stereo_atom,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::StereoAtomAnyLigand {
                stereo_atom,
                predicate,
            } => Self::StereoAtomAnyLigand {
                stereo_atom,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::StereoAtomLigands { stereo_atom, atoms } => Self::StereoAtomLigands {
                stereo_atom,
                atoms: normalize_atoms(atoms),
            },
            Self::StereoBondAllLigands {
                stereo_bond,
                predicate,
            } => Self::StereoBondAllLigands {
                stereo_bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::StereoBondAnyLigand {
                stereo_bond,
                predicate,
            } => Self::StereoBondAnyLigand {
                stereo_bond,
                predicate: Box::new((*predicate).normalize()?),
            },
            Self::StereoBondLigands { stereo_bond, atoms } => Self::StereoBondLigands {
                stereo_bond,
                atoms: normalize_atoms(atoms),
            },
            other @ (Self::DativeBondDonor { .. }
            | Self::DativeBondAcceptor { .. }
            | Self::DativeBondParallels { .. }
            | Self::AromaticSystemContains { .. }
            | Self::MulticenterBondContains { .. }
            | Self::NoncovalentBondContains { .. }
            | Self::StereoAtomSite { .. }
            | Self::StereoAtomContains { .. }
            | Self::StereoBondSite { .. }
            | Self::StereoBondContains { .. }) => other,
        })
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_graph_core::{Compaction, EdgeId, GraphCompaction, NodeId};
    use umol_perm::DynPermutation;

    use super::*;
    use crate::ir::constraint::RingScope;
    use crate::ir::frame::{
        AromaticSystemsFrameAction, DativeBondsFrameAction, MulticenterBondsFrameAction,
        NoncovalentBondsFrameAction, StereoAtomsFrameAction, StereoBondsFrameAction,
    };
    use crate::ir::num::NumForm;

    #[fixture]
    fn overlays_frame_action() -> OverlaysFrameAction {
        OverlaysFrameAction::new(
            DativeBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            AromaticSystemsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            MulticenterBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            NoncovalentBondsFrameAction::from_vec(vec![
                DynPermutation::try_from(vec![1, 0]).expect("action is a permutation")
            ])
            .expect("action is admissible"),
            StereoAtomsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            StereoBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
        )
    }

    #[rstest]
    #[case::role_identity(
        RelationalConstraint::DativeBondDonor {
            bond: DativeBondId(0),
            atom: AtomId(0),
        },
        false
    )]
    #[case::non_ring_predicate(
        RelationalConstraint::AromaticSystemAllAtoms {
            system: AromaticSystemId(0),
            predicate: Box::new(AtomConstraintForm::valence(4)),
        },
        false
    )]
    #[case::ring_degree_predicate(
        RelationalConstraint::DativeBondAcceptorSatisfies {
            bond: DativeBondId(0),
            predicate: Box::new(AtomConstraintForm::ring_degree(2)),
        },
        true
    )]
    #[case::ring_membership_predicate(
        RelationalConstraint::StereoAtomAnyLigand {
            stereo_atom: StereoAtomId(0),
            predicate: Box::new(AtomConstraintForm::ring_membership(RingScope::All, 1)),
        },
        true
    )]
    #[case::noncovalent_ends_non_ring(
        RelationalConstraint::NoncovalentBondEndsSatisfy {
            bond: NoncovalentBondId(0),
            predicates: [
                Box::new(AtomConstraintForm::valence(4)),
                Box::new(AtomConstraintForm::degree(2)),
            ],
        },
        false
    )]
    #[case::noncovalent_ends_second_ring(
        RelationalConstraint::NoncovalentBondEndsSatisfy {
            bond: NoncovalentBondId(0),
            predicates: [
                Box::new(AtomConstraintForm::valence(4)),
                Box::new(AtomConstraintForm::ring_valence(2)),
            ],
        },
        true
    )]
    fn test_relational_constraint_has_ring_constraints(
        #[case] constraint: RelationalConstraint,
        #[case] expected: bool,
    ) {
        assert_eq!(constraint.has_ring_constraints(), expected);
    }

    #[allow(clippy::too_many_arguments)]
    fn remapping(
        removed_nodes: Vec<u32>,
        removed_edges: Vec<u32>,
        removed_dative: Vec<u32>,
        removed_aromatic: Vec<u32>,
        removed_multicenter: Vec<u32>,
        removed_noncovalent: Vec<u32>,
        removed_stereo_atom: Vec<u32>,
        removed_stereo_bond: Vec<u32>,
    ) -> MoleculeCompaction {
        MoleculeCompaction::new(
            GraphCompaction::new(
                Compaction::new(4, removed_nodes.into_iter().map(NodeId).collect()).unwrap(),
                Compaction::new(3, removed_edges.into_iter().map(EdgeId).collect()).unwrap(),
            ),
            Compaction::new(2, removed_dative.into_iter().map(DativeBondId).collect()).unwrap(),
            Compaction::new(
                2,
                removed_aromatic.into_iter().map(AromaticSystemId).collect(),
            )
            .unwrap(),
            Compaction::new(
                2,
                removed_multicenter
                    .into_iter()
                    .map(MulticenterBondId)
                    .collect(),
            )
            .unwrap(),
            Compaction::new(
                2,
                removed_noncovalent
                    .into_iter()
                    .map(NoncovalentBondId)
                    .collect(),
            )
            .unwrap(),
            Compaction::new(
                2,
                removed_stereo_atom.into_iter().map(StereoAtomId).collect(),
            )
            .unwrap(),
            Compaction::new(
                2,
                removed_stereo_bond.into_iter().map(StereoBondId).collect(),
            )
            .unwrap(),
        )
    }

    fn val_pred() -> Box<AtomConstraintForm> {
        Box::new(AtomConstraintForm::Valence(NumForm::Lit(4)))
    }

    /// Drop atom 1; drop dative 0; preserve other entities. Indices above
    /// the removed position shift down by one.
    fn one_atom_one_dative() -> MoleculeCompaction {
        remapping(
            vec![1],
            vec![],
            vec![0],
            vec![],
            vec![],
            vec![],
            vec![],
            vec![],
        )
    }

    /// Drop bond 0; preserve other entities.
    fn drop_bond0() -> MoleculeCompaction {
        remapping(
            vec![],
            vec![0],
            vec![],
            vec![],
            vec![],
            vec![],
            vec![],
            vec![],
        )
    }

    /// Drop aromatic system 0.
    fn drop_aromatic0() -> MoleculeCompaction {
        remapping(
            vec![],
            vec![],
            vec![],
            vec![0],
            vec![],
            vec![],
            vec![],
            vec![],
        )
    }

    /// Drop multicenter bond 0.
    fn drop_multicenter0() -> MoleculeCompaction {
        remapping(
            vec![],
            vec![],
            vec![],
            vec![],
            vec![0],
            vec![],
            vec![],
            vec![],
        )
    }

    /// Drop noncovalent bond 0.
    fn drop_noncovalent0() -> MoleculeCompaction {
        remapping(
            vec![],
            vec![],
            vec![],
            vec![],
            vec![],
            vec![0],
            vec![],
            vec![],
        )
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::dative_donor_shifts(RelationalConstraint::DativeBondDonor { bond: DativeBondId(1), atom: AtomId(2) },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondDonor { bond: DativeBondId(0), atom: AtomId(1) }))]
    #[case::dative_donor_drops_when_atom_removed(RelationalConstraint::DativeBondDonor { bond: DativeBondId(1), atom: AtomId(1) },
        one_atom_one_dative(), None)]
    #[case::dative_donor_drops_when_bond_removed(RelationalConstraint::DativeBondDonor { bond: DativeBondId(0), atom: AtomId(2) },
        one_atom_one_dative(), None)]
    #[case::dative_acceptor_shifts(RelationalConstraint::DativeBondAcceptor { bond: DativeBondId(1), atom: AtomId(2) },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondAcceptor { bond: DativeBondId(0), atom: AtomId(1) }))]
    #[case::dative_parallels_shifts(RelationalConstraint::DativeBondParallels { dative: DativeBondId(1), parallel: BondId(2) },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondParallels { dative: DativeBondId(0), parallel: BondId(2) }))]
    #[case::dative_parallels_drops_when_bond_removed(RelationalConstraint::DativeBondParallels { dative: DativeBondId(0), parallel: BondId(0) },
        drop_bond0(), None)]
    #[case::dative_all_donors_shifts(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(1), predicate: val_pred() },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(0), predicate: val_pred() }))]
    #[case::dative_donors_shifts(RelationalConstraint::DativeBondDonors { bond: DativeBondId(1), atoms: vec![AtomId(2)] },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondDonors { bond: DativeBondId(0), atoms: vec![AtomId(1)] }))]
    #[case::dative_acceptor_satisfies_shifts(RelationalConstraint::DativeBondAcceptorSatisfies { bond: DativeBondId(1), predicate: val_pred() },
        one_atom_one_dative(), Some(RelationalConstraint::DativeBondAcceptorSatisfies { bond: DativeBondId(0), predicate: val_pred() }))]
    #[case::aromatic_atoms_shifts(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(1), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![0], vec![], vec![], vec![], vec![]), Some(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(0),
        atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::aromatic_atoms_drops_when_atom_removed(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(0), atoms: vec![AtomId(1), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::aromatic_atoms_drops_when_system_removed(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(0), atoms: vec![AtomId(0)] },
        drop_aromatic0(), None)]
    #[case::aromatic_contains_shifts(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![0], vec![], vec![], vec![], vec![]), Some(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(0), atom: AtomId(1) }))]
    #[case::aromatic_contains_all_shifts(RelationalConstraint::AromaticSystemContainsAll { system: AromaticSystemId(0), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), Some(RelationalConstraint::AromaticSystemContainsAll { system: AromaticSystemId(0),
        atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::aromatic_contains_all_drops_when_atom_removed(RelationalConstraint::AromaticSystemContainsAll { system: AromaticSystemId(0), atoms: vec![AtomId(1)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::aromatic_all_atoms_shifts(RelationalConstraint::AromaticSystemAllAtoms { system: AromaticSystemId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![0], vec![], vec![], vec![], vec![]),
        Some(RelationalConstraint::AromaticSystemAllAtoms { system: AromaticSystemId(0), predicate: val_pred() }))]
    #[case::aromatic_any_atom_shifts(RelationalConstraint::AromaticSystemAnyAtom { system: AromaticSystemId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![0], vec![], vec![], vec![], vec![]), Some(RelationalConstraint::AromaticSystemAnyAtom { system: AromaticSystemId(0), predicate: val_pred() }))]
    #[case::multicenter_atoms_shifts(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(1), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![0], vec![], vec![], vec![]), Some(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(0),
        atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::multicenter_atoms_drops_when_atom_removed(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(0), atoms: vec![AtomId(1)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::multicenter_atoms_drops_when_bond_removed(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(0), atoms: vec![AtomId(0)] },
        drop_multicenter0(), None)]
    #[case::multicenter_contains_shifts(RelationalConstraint::MulticenterBondContains { bond: MulticenterBondId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![], vec![0], vec![], vec![], vec![]), Some(RelationalConstraint::MulticenterBondContains { bond: MulticenterBondId(0), atom: AtomId(1) }))]
    #[case::multicenter_contains_all_shifts(RelationalConstraint::MulticenterBondContainsAll { bond: MulticenterBondId(0), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), Some(RelationalConstraint::MulticenterBondContainsAll { bond: MulticenterBondId(0),
        atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::multicenter_contains_all_drops_when_atom_removed(RelationalConstraint::MulticenterBondContainsAll { bond: MulticenterBondId(0), atoms: vec![AtomId(1)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::multicenter_all_atoms_shifts(RelationalConstraint::MulticenterBondAllAtoms { bond: MulticenterBondId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![0], vec![], vec![], vec![]),
        Some(RelationalConstraint::MulticenterBondAllAtoms { bond: MulticenterBondId(0), predicate: val_pred() }))]
    #[case::multicenter_any_atom_shifts(RelationalConstraint::MulticenterBondAnyAtom { bond: MulticenterBondId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![0], vec![], vec![], vec![]),
        Some(RelationalConstraint::MulticenterBondAnyAtom { bond: MulticenterBondId(0), predicate: val_pred() }))]
    #[case::noncovalent_ends_shifts(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(1), atoms: [AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![0], vec![], vec![]), Some(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0),
        atoms: [AtomId(0), AtomId(1)] }))]
    #[case::noncovalent_ends_drops_when_atom_removed(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(1)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::noncovalent_ends_drops_when_bond_removed(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(1)] },
        drop_noncovalent0(), None)]
    #[case::noncovalent_contains_shifts(RelationalConstraint::NoncovalentBondContains { bond: NoncovalentBondId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![0], vec![], vec![]),
        Some(RelationalConstraint::NoncovalentBondContains { bond: NoncovalentBondId(0), atom: AtomId(1) }))]
    #[case::noncovalent_ends_satisfy_shifts(RelationalConstraint::NoncovalentBondEndsSatisfy { bond: NoncovalentBondId(1), predicates: [val_pred(), val_pred()] },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![0], vec![], vec![]), Some(RelationalConstraint::NoncovalentBondEndsSatisfy { bond: NoncovalentBondId(0),
        predicates: [val_pred(), val_pred()] }))]
    #[case::stereo_atom_site_shifts(RelationalConstraint::StereoAtomSite { stereo_atom: StereoAtomId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![0], vec![]),
        Some(RelationalConstraint::StereoAtomSite { stereo_atom: StereoAtomId(0), atom: AtomId(1) }))]
    #[case::stereo_atom_site_drops_when_stereo_removed(RelationalConstraint::StereoAtomSite { stereo_atom: StereoAtomId(0), atom: AtomId(2) },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![0], vec![]), None)]
    #[case::stereo_atom_site_drops_when_atom_removed(RelationalConstraint::StereoAtomSite { stereo_atom: StereoAtomId(0), atom: AtomId(1) },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::stereo_atom_contains_shifts(RelationalConstraint::StereoAtomContains { stereo_atom: StereoAtomId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![0], vec![]),
        Some(RelationalConstraint::StereoAtomContains { stereo_atom: StereoAtomId(0), atom: AtomId(1) }))]
    #[case::stereo_atom_ligands_shifts(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(0), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]),
        Some(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(0), atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::stereo_atom_ligands_drops_when_atom_removed(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(0), atoms: vec![AtomId(1)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::stereo_atom_all_ligands_shifts(RelationalConstraint::StereoAtomAllLigands { stereo_atom: StereoAtomId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![0], vec![]),
        Some(RelationalConstraint::StereoAtomAllLigands { stereo_atom: StereoAtomId(0), predicate: val_pred() }))]
    #[case::stereo_atom_any_ligand_shifts(RelationalConstraint::StereoAtomAnyLigand { stereo_atom: StereoAtomId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![0], vec![]),
        Some(RelationalConstraint::StereoAtomAnyLigand { stereo_atom: StereoAtomId(0), predicate: val_pred() }))]
    #[case::stereo_bond_site_shifts(RelationalConstraint::StereoBondSite { stereo_bond: StereoBondId(1), bond: BondId(2) },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![0]),
        Some(RelationalConstraint::StereoBondSite { stereo_bond: StereoBondId(0), bond: BondId(2) }))]
    #[case::stereo_bond_site_drops_when_bond_removed(RelationalConstraint::StereoBondSite { stereo_bond: StereoBondId(0), bond: BondId(0) },
        remapping(vec![], vec![0], vec![], vec![], vec![], vec![], vec![], vec![]), None)]
    #[case::stereo_bond_contains_shifts(RelationalConstraint::StereoBondContains { stereo_bond: StereoBondId(1), atom: AtomId(2) },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![0]),
        Some(RelationalConstraint::StereoBondContains { stereo_bond: StereoBondId(0), atom: AtomId(1) }))]
    #[case::stereo_bond_ligands_shifts(RelationalConstraint::StereoBondLigands { stereo_bond: StereoBondId(0), atoms: vec![AtomId(0), AtomId(2)] },
        remapping(vec![1], vec![], vec![], vec![], vec![], vec![], vec![], vec![]),
        Some(RelationalConstraint::StereoBondLigands { stereo_bond: StereoBondId(0), atoms: vec![AtomId(0), AtomId(1)] }))]
    #[case::stereo_bond_all_ligands_shifts(RelationalConstraint::StereoBondAllLigands { stereo_bond: StereoBondId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![0]),
        Some(RelationalConstraint::StereoBondAllLigands { stereo_bond: StereoBondId(0), predicate: val_pred() }))]
    #[case::stereo_bond_any_ligand_shifts(RelationalConstraint::StereoBondAnyLigand { stereo_bond: StereoBondId(1), predicate: val_pred() },
        remapping(vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![0]),
        Some(RelationalConstraint::StereoBondAnyLigand { stereo_bond: StereoBondId(0), predicate: val_pred() }))]
    fn test_relational_constraint_compact(
        #[case] input: RelationalConstraint,
        #[case] compaction: MoleculeCompaction,
        #[case] expected: Option<RelationalConstraint>,
    ) {
        assert_eq!(input.compact(&compaction), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::predicate_litset_singleton(
        RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(0), predicate: Box::new(AtomConstraintForm::Valence(NumForm::lit_set([4]))) },
        Ok(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(0), predicate: Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))) }))]
    #[case::both_ends_normalize(
        RelationalConstraint::NoncovalentBondEndsSatisfy { bond: NoncovalentBondId(0),
            predicates: [Box::new(AtomConstraintForm::Valence(NumForm::lit_set([4]))), Box::new(AtomConstraintForm::Degree(NumForm::lit_set([2])))] },
        Ok(RelationalConstraint::NoncovalentBondEndsSatisfy { bond: NoncovalentBondId(0),
            predicates: [Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))), Box::new(AtomConstraintForm::Degree(NumForm::Lit(2)))] }))]
    #[case::unordered_atom_sets(
        RelationalConstraint::DativeBondDonors { bond: DativeBondId(0), atoms: vec![AtomId(2), AtomId(0), AtomId(2)] },
        Ok(RelationalConstraint::DativeBondDonors { bond: DativeBondId(0), atoms: vec![AtomId(0), AtomId(2)] }))]
    #[case::unordered_endpoints(
        RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0), atoms: [AtomId(2), AtomId(0)] },
        Ok(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(2)] }))]
    #[case::predicate_empty_litset_contradiction(
        RelationalConstraint::StereoAtomAllLigands { stereo_atom: StereoAtomId(0), predicate: Box::new(AtomConstraintForm::Valence(NumForm::lit_set(Vec::<i64>::new()))) },
        Err(Contradiction))]
    fn test_relational_constraint_normalize(
        #[case] input: RelationalConstraint,
        #[case] expected: Result<RelationalConstraint, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::dative_donor(RelationalConstraint::DativeBondDonor { bond: DativeBondId(1), atom: AtomId(2) })]
    #[case::aromatic_contains(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(0), atom: AtomId(1) })]
    fn test_relational_constraint_normalize_identity(#[case] input: RelationalConstraint) {
        assert_eq!(input.clone().normalize(), Ok(input));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::endpoint_predicates(
        RelationalConstraint::NoncovalentBondEndsSatisfy {
            bond: NoncovalentBondId(0),
            predicates: [
                Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
            ],
        },
        RelationalConstraint::NoncovalentBondEndsSatisfy {
            bond: NoncovalentBondId(0),
            predicates: [
                Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
            ],
        },
    )]
    #[case::membership(
        RelationalConstraint::NoncovalentBondContains {
            bond: NoncovalentBondId(0),
            atom: AtomId(3),
        },
        RelationalConstraint::NoncovalentBondContains {
            bond: NoncovalentBondId(0),
            atom: AtomId(3),
        },
    )]
    fn test_relational_constraint_reframe_by(
        #[case] input: RelationalConstraint,
        #[case] expected: RelationalConstraint,
        overlays_frame_action: OverlaysFrameAction,
    ) {
        assert_eq!(input.reframe_by(&overlays_frame_action), Some(expected));
    }

    #[rstest]
    fn test_relational_constraint_reframe_by_error() {
        let action = OverlaysFrameAction::new(
            DativeBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            AromaticSystemsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            MulticenterBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            NoncovalentBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            StereoAtomsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            StereoBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
        );
        let input = RelationalConstraint::NoncovalentBondEndsSatisfy {
            bond: NoncovalentBondId(0),
            predicates: [
                Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
            ],
        };

        assert_eq!(input.reframe_by(&action), None);
    }
}
