//! Reaction-relative deltas.
//!
//! A `Delta` records an addition, removal, or modification in a reaction's
//! own frame, independent of a host molecule or match. Entity deltas use entity
//! ids; constraint deltas carry the constraint itself. Removals and
//! modifications retain their previous values, so every delta can be inverted.
//!
//! `Deltas` retains input order until normalization folds each entity's changes
//! and the molecule-level constraint changes, then sorts the result.
//! Normalization can reject contradictions; it does not establish reaction
//! integrity or host applicability.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::Hash;
use std::iter;
use std::mem::{discriminant, Discriminant};
use std::slice::{Iter, IterMut};
use std::vec::IntoIter;

use umol_perm::{DynPermutation, Permutation};

use super::aromatic::{AromaticSystemForm, AromaticSystemUpdate};
use super::atom::{AtomForm, AtomUpdate};
use super::bond::{BondForm, BondUpdate};
use super::constraint::{
    AromaticSystemConstraintForm, AromaticSystemConstraintKey, AtomConstraintForm,
    AtomConstraintKey, BondConstraintForm, BondConstraintKey, Constraint,
    ConstraintFrameActionDomain, ConstraintFrameActions, DativeBondConstraintForm,
    DativeBondConstraintKey, MulticenterBondConstraintForm, MulticenterBondConstraintKey,
    NoncovalentBondConstraintForm, NoncovalentBondConstraintKey, StereoAtomConstraintForm,
    StereoAtomConstraintKey, StereoBondConstraintForm, StereoBondConstraintKey,
};
use super::correspondence::MoleculeCorrespondence;
use super::dative::{DativeBondForm, DativeBondUpdate};
use super::edit::{
    AromaticSystemFieldChange, AtomFieldChange, BondFieldChange, DativeBondFieldChange,
    MulticenterBondFieldChange, NoncovalentBondFieldChange, StereoAtomFieldChange,
    StereoBondFieldChange,
};
use super::entity::Entity;
use super::error::Contradiction;
use super::frame::OverlaysFrameAction;
use super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::ligand::StereoLigand;
use super::multicenter::{MulticenterBondForm, MulticenterBondUpdate};
use super::noncovalent::{NoncovalentBondForm, NoncovalentBondUpdate};
use super::span::EntitySpan;
use super::stereo::{
    StereoAtomForm, StereoAtomUpdate, StereoBondForm, StereoBondUpdate, StereoConfigurationForm,
    StereoKind,
};
use super::traits::{EntityPatch, FrameTransport, Lattice, Normalize, ReframeKind};

/// A resolved edit to a single atom.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AtomDelta {
    Add {
        id: AtomId,
        attributes: AtomForm,
    },
    Remove {
        id: AtomId,
        attributes: AtomForm,
    },
    ModifyField {
        id: AtomId,
        change: AtomFieldChange,
    },
    ModifyConstraint {
        id: AtomId,
        old: Option<AtomConstraintForm>,
        new: Option<AtomConstraintForm>,
    },
}

impl AtomDelta {
    /// The inverse delta: `Add`↔`Remove`; `ModifyField` / `ModifyConstraint` swap old/new.
    pub fn inverse(self) -> Self {
        match self {
            Self::Add { id, attributes } => Self::Remove { id, attributes },
            Self::Remove { id, attributes } => Self::Add { id, attributes },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project an atom update into resolved deltas.
    pub fn for_update(id: AtomId, current: &AtomForm, update: &AtomUpdate) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.element {
            if !current.element.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AtomFieldChange::Element {
                        old: current.element.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.isotope_mass {
            if !current.isotope_mass.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AtomFieldChange::IsotopeMass {
                        old: current.isotope_mass.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AtomFieldChange::Charge {
                        old: current.charge.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.implicit_hydrogens {
            if !current.implicit_hydrogens.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: current.implicit_hydrogens.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.lone_pairs {
            if !current.lone_pairs.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AtomFieldChange::LonePairs {
                        old: current.lone_pairs.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        let new_unpaired_electrons = current
            .unpaired_electrons
            .update(&update.unpaired_electrons);
        if !current
            .unpaired_electrons
            .normalized_eq(&new_unpaired_electrons)
        {
            deltas.push(Self::ModifyField {
                id,
                change: AtomFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every atom-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add { id, attributes } => Self::Add {
                id: correspondence.atoms().right_of(id)?,
                attributes,
            },
            Self::Remove { id, attributes } => Self::Remove {
                id: correspondence.atoms().right_of(id)?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.atoms().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.atoms().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved edit to a single bond.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BondDelta {
    Add {
        id: BondId,
        atoms: [AtomId; 2],
        attributes: BondForm,
    },
    Remove {
        id: BondId,
        atoms: [AtomId; 2],
        attributes: BondForm,
    },
    ModifyField {
        id: BondId,
        change: BondFieldChange,
    },
    ModifyConstraint {
        id: BondId,
        old: Option<BondConstraintForm>,
        new: Option<BondConstraintForm>,
    },
}

impl BondDelta {
    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project a localized-bond update into resolved deltas.
    pub fn for_update(id: BondId, current: &BondForm, update: &BondUpdate) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.order {
            if !current.order.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: BondFieldChange::Order {
                        old: current.order.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: BondFieldChange::Charge {
                        old: current.charge.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        let new_unpaired_electrons = current
            .unpaired_electrons
            .update(&update.unpaired_electrons);
        if !current
            .unpaired_electrons
            .normalized_eq(&new_unpaired_electrons)
        {
            deltas.push(Self::ModifyField {
                id,
                change: BondFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes and endpoint order.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every bond-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms: [first, second],
                attributes,
            } => Self::Add {
                id: correspondence.bonds().right_of(id)?,
                atoms: [
                    correspondence.atoms().right_of(first)?,
                    correspondence.atoms().right_of(second)?,
                ],
                attributes,
            },
            Self::Remove {
                id,
                atoms: [first, second],
                attributes,
            } => Self::Remove {
                id: correspondence.bonds().right_of(id)?,
                atoms: [
                    correspondence.atoms().right_of(first)?,
                    correspondence.atoms().right_of(second)?,
                ],
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.bonds().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.bonds().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved edit to a single dative bond. `donors`/`acceptor` are the directed
/// participants (structural payload, like `BondDelta::atoms`); identity is the id.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DativeBondDelta {
    Add {
        id: DativeBondId,
        donors: Vec<AtomId>,
        acceptor: AtomId,
        attributes: DativeBondForm,
    },
    Remove {
        id: DativeBondId,
        donors: Vec<AtomId>,
        acceptor: AtomId,
        attributes: DativeBondForm,
    },
    ModifyField {
        id: DativeBondId,
        change: DativeBondFieldChange,
    },
    ModifyConstraint {
        id: DativeBondId,
        old: Option<DativeBondConstraintForm>,
        new: Option<DativeBondConstraintForm>,
    },
}

impl DativeBondDelta {
    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the participant list, which is positional.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Positional,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Remove {
                id,
                donors,
                acceptor,
                attributes,
            },
            Self::Remove {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Add {
                id,
                donors,
                acceptor,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project a dative-bond update into resolved deltas.
    pub fn for_update(
        id: DativeBondId,
        current: &DativeBondForm,
        update: &DativeBondUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.order {
            if !current.order.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: DativeBondFieldChange::Order {
                        old: current.order.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes and donor order.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every dative-bond-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Add {
                id: correspondence.dative_bonds().right_of(id)?,
                donors: donors
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                acceptor: correspondence.atoms().right_of(acceptor)?,
                attributes,
            },
            Self::Remove {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Remove {
                id: correspondence.dative_bonds().right_of(id)?,
                donors: donors
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                acceptor: correspondence.atoms().right_of(acceptor)?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.dative_bonds().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.dative_bonds().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved edit to a single aromatic system. `atoms` are the member atoms
/// (structural payload); identity is the id.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AromaticSystemDelta {
    Add {
        id: AromaticSystemId,
        atoms: Vec<AtomId>,
        attributes: AromaticSystemForm,
    },
    Remove {
        id: AromaticSystemId,
        atoms: Vec<AtomId>,
        attributes: AromaticSystemForm,
    },
    ModifyField {
        id: AromaticSystemId,
        change: AromaticSystemFieldChange,
    },
    ModifyConstraint {
        id: AromaticSystemId,
        old: Option<AromaticSystemConstraintForm>,
        new: Option<AromaticSystemConstraintForm>,
    },
}

impl AromaticSystemDelta {
    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the participant list, which is positional.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Positional,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project an aromatic-system update into resolved deltas.
    pub fn for_update(
        id: AromaticSystemId,
        current: &AromaticSystemForm,
        update: &AromaticSystemUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.electrons {
            if !current.electrons.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AromaticSystemFieldChange::Electrons {
                        old: current.electrons.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: AromaticSystemFieldChange::Charge {
                        old: current.charge.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        let new_unpaired_electrons = current
            .unpaired_electrons
            .update(&update.unpaired_electrons);
        if !current
            .unpaired_electrons
            .normalized_eq(&new_unpaired_electrons)
        {
            deltas.push(Self::ModifyField {
                id,
                change: AromaticSystemFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes and member order.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every aromatic-system-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id: correspondence.aromatic_systems().right_of(id)?,
                atoms: atoms
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id: correspondence.aromatic_systems().right_of(id)?,
                atoms: atoms
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.aromatic_systems().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.aromatic_systems().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved edit to a single multicenter bond. `atoms` are the member atoms
/// (structural payload); identity is the id.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MulticenterBondDelta {
    Add {
        id: MulticenterBondId,
        atoms: Vec<AtomId>,
        attributes: MulticenterBondForm,
    },
    Remove {
        id: MulticenterBondId,
        atoms: Vec<AtomId>,
        attributes: MulticenterBondForm,
    },
    ModifyField {
        id: MulticenterBondId,
        change: MulticenterBondFieldChange,
    },
    ModifyConstraint {
        id: MulticenterBondId,
        old: Option<MulticenterBondConstraintForm>,
        new: Option<MulticenterBondConstraintForm>,
    },
}

impl MulticenterBondDelta {
    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the participant list, which is positional.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Positional,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project a multicenter-bond update into resolved deltas.
    pub fn for_update(
        id: MulticenterBondId,
        current: &MulticenterBondForm,
        update: &MulticenterBondUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.electrons {
            if !current.electrons.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: MulticenterBondFieldChange::Electrons {
                        old: current.electrons.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: MulticenterBondFieldChange::Charge {
                        old: current.charge.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        let new_unpaired_electrons = current
            .unpaired_electrons
            .update(&update.unpaired_electrons);
        if !current
            .unpaired_electrons
            .normalized_eq(&new_unpaired_electrons)
        {
            deltas.push(Self::ModifyField {
                id,
                change: MulticenterBondFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes and member order.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every multicenter-bond-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id: correspondence.multicenter_bonds().right_of(id)?,
                atoms: atoms
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id: correspondence.multicenter_bonds().right_of(id)?,
                atoms: atoms
                    .into_iter()
                    .map(|atom| correspondence.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.multicenter_bonds().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.multicenter_bonds().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved edit to a single noncovalent bond. `atoms` are its two participants
/// (structural payload); identity is the id.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum NoncovalentBondDelta {
    Add {
        id: NoncovalentBondId,
        atoms: [AtomId; 2],
        attributes: NoncovalentBondForm,
    },
    Remove {
        id: NoncovalentBondId,
        atoms: [AtomId; 2],
        attributes: NoncovalentBondForm,
    },
    ModifyField {
        id: NoncovalentBondId,
        change: NoncovalentBondFieldChange,
    },
    ModifyConstraint {
        id: NoncovalentBondId,
        old: Option<NoncovalentBondConstraintForm>,
        new: Option<NoncovalentBondConstraintForm>,
    },
}

impl NoncovalentBondDelta {
    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the participant list, which is positional.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Positional,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms,
                attributes,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: new,
                new: old,
            },
        }
    }

    /// Project a noncovalent-bond update into resolved deltas.
    pub fn for_update(
        id: NoncovalentBondId,
        current: &NoncovalentBondForm,
        update: &NoncovalentBondUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        if let Some(new) = &update.kind {
            if !current.kind.normalized_eq(new) {
                deltas.push(Self::ModifyField {
                    id,
                    change: NoncovalentBondFieldChange::Kind {
                        old: current.kind.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint { id, old, new });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes and participant order.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every noncovalent-bond-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms: [first, second],
                attributes,
            } => Self::Add {
                id: correspondence.noncovalent_bonds().right_of(id)?,
                atoms: [
                    correspondence.atoms().right_of(first)?,
                    correspondence.atoms().right_of(second)?,
                ],
                attributes,
            },
            Self::Remove {
                id,
                atoms: [first, second],
                attributes,
            } => Self::Remove {
                id: correspondence.noncovalent_bonds().right_of(id)?,
                atoms: [
                    correspondence.atoms().right_of(first)?,
                    correspondence.atoms().right_of(second)?,
                ],
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.noncovalent_bonds().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id: correspondence.noncovalent_bonds().right_of(id)?,
                old,
                new,
            },
        })
    }
}

/// A resolved change to a single stereo atom.
///
/// `site` and `ligands` carry the structural incidence while `id` carries identity. Field and
/// constraint modifications state both the expected old value and the replacement value, matching
/// the absolute delta vocabulary used by the other entity kinds.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoAtomDelta {
    Add {
        id: StereoAtomId,
        site: AtomId,
        ligands: Vec<StereoLigand>,
        attributes: StereoAtomForm,
    },
    Remove {
        id: StereoAtomId,
        site: AtomId,
        ligands: Vec<StereoLigand>,
        attributes: StereoAtomForm,
    },
    ModifyField {
        id: StereoAtomId,
        change: StereoAtomFieldChange,
    },
    ModifyConstraint {
        id: StereoAtomId,
        /// Serialization context: the geometry kind the constraint renders/parses against (its
        /// permutation degree, `~` shortcut). `None` for a kind-free constraint on an
        /// `Undetermined`-geometry center. Not read by apply/normalize/diff.
        kind: Option<StereoKind>,
        old: Option<StereoAtomConstraintForm>,
        new: Option<StereoAtomConstraintForm>,
    },
}

impl StereoAtomDelta {
    pub fn id(&self) -> StereoAtomId {
        match self {
            Self::Add { id, .. }
            | Self::Remove { id, .. }
            | Self::ModifyField { id, .. }
            | Self::ModifyConstraint { id, .. } => *id,
        }
    }

    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the ligand frame and a configuration stated relative to it.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Relative,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => Self::Remove {
                id,
                site,
                ligands,
                attributes,
            },
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => Self::Add {
                id,
                site,
                ligands,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, kind, old, new } => Self::ModifyConstraint {
                id,
                kind,
                old: new,
                new: old,
            },
        }
    }

    /// Project a stereo-atom update into resolved deltas.
    pub fn for_update(
        id: StereoAtomId,
        current: &StereoAtomForm,
        update: &StereoAtomUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        let updated = current.update(update);
        if !current.configuration.normalized_eq(&updated.configuration) {
            deltas.push(Self::ModifyField {
                id,
                change: StereoAtomFieldChange::Configuration {
                    old: current.configuration.clone(),
                    new: updated.configuration.clone(),
                },
            });
        }
        let Some(kind) = updated.configuration.kind() else {
            return deltas;
        };
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint {
                    id,
                    kind: Some(kind),
                    old,
                    new,
                });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes, ligand order, and virtual ligand kinds.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every stereo-atom-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => Self::Add {
                id: correspondence.stereo_atoms().right_of(id)?,
                site: correspondence.atoms().right_of(site)?,
                ligands: ligands
                    .into_iter()
                    .map(|ligand| {
                        Some(StereoLigand::new(
                            correspondence.atoms().right_of(ligand.atom_id)?,
                            ligand.kind,
                        ))
                    })
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => Self::Remove {
                id: correspondence.stereo_atoms().right_of(id)?,
                site: correspondence.atoms().right_of(site)?,
                ligands: ligands
                    .into_iter()
                    .map(|ligand| {
                        Some(StereoLigand::new(
                            correspondence.atoms().right_of(ligand.atom_id)?,
                            ligand.kind,
                        ))
                    })
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.stereo_atoms().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, kind, old, new } => Self::ModifyConstraint {
                id: correspondence.stereo_atoms().right_of(id)?,
                kind,
                old,
                new,
            },
        })
    }
}

/// A resolved change to a single stereo bond.
///
/// `site` and `ligands` carry the structural incidence while `id` carries identity. Field and
/// constraint modifications use the same absolute before/after vocabulary as `StereoAtomDelta`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoBondDelta {
    Add {
        id: StereoBondId,
        site: BondId,
        ligands: Vec<StereoLigand>,
        attributes: StereoBondForm,
    },
    Remove {
        id: StereoBondId,
        site: BondId,
        ligands: Vec<StereoLigand>,
        attributes: StereoBondForm,
    },
    ModifyField {
        id: StereoBondId,
        change: StereoBondFieldChange,
    },
    ModifyConstraint {
        id: StereoBondId,
        /// Serialization context — see `StereoAtomDelta::ModifyConstraint`.
        kind: Option<StereoKind>,
        old: Option<StereoBondConstraintForm>,
        new: Option<StereoBondConstraintForm>,
    },
}

impl StereoBondDelta {
    pub fn id(&self) -> StereoBondId {
        match self {
            Self::Add { id, .. }
            | Self::Remove { id, .. }
            | Self::ModifyField { id, .. }
            | Self::ModifyConstraint { id, .. } => *id,
        }
    }

    /// The behavior of the delta under an action on the participant frame of its entity. An `Add`
    /// or a `Remove` carries the ligand frame and a configuration stated relative to it.
    pub fn reframe_kind(&self) -> ReframeKind {
        match self {
            Self::Add { .. } | Self::Remove { .. } => ReframeKind::Relative,
            Self::ModifyField { change, .. } => change.kind().reframe_kind(),
            Self::ModifyConstraint { old, new, .. } => old
                .iter()
                .chain(new)
                .map(|constraint| constraint.key().reframe_kind())
                .find(|kind| *kind != ReframeKind::Independent)
                .unwrap_or(ReframeKind::Independent),
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => Self::Remove {
                id,
                site,
                ligands,
                attributes,
            },
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => Self::Add {
                id,
                site,
                ligands,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: change.inverse(),
            },
            Self::ModifyConstraint { id, kind, old, new } => Self::ModifyConstraint {
                id,
                kind,
                old: new,
                new: old,
            },
        }
    }

    /// Project a stereo-bond update into resolved deltas.
    pub fn for_update(
        id: StereoBondId,
        current: &StereoBondForm,
        update: &StereoBondUpdate,
    ) -> Vec<Self> {
        let mut deltas = Vec::new();
        let updated = current.update(update);
        if !current.configuration.normalized_eq(&updated.configuration) {
            deltas.push(Self::ModifyField {
                id,
                change: StereoBondFieldChange::Configuration {
                    old: current.configuration.clone(),
                    new: updated.configuration.clone(),
                },
            });
        }
        let Some(kind) = updated.configuration.kind() else {
            return deltas;
        };
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            if !options_normalized_eq(&old, &new) {
                deltas.push(Self::ModifyConstraint {
                    id,
                    kind: Some(kind),
                    old,
                    new,
                });
            }
        }
        deltas
    }

    /// Map every referenced entity id, preserving attributes, ligand order, and virtual ligand kinds.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every stereo-bond-delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => Self::Add {
                id: correspondence.stereo_bonds().right_of(id)?,
                site: correspondence.bonds().right_of(site)?,
                ligands: ligands
                    .into_iter()
                    .map(|ligand| {
                        Some(StereoLigand::new(
                            correspondence.atoms().right_of(ligand.atom_id)?,
                            ligand.kind,
                        ))
                    })
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => Self::Remove {
                id: correspondence.stereo_bonds().right_of(id)?,
                site: correspondence.bonds().right_of(site)?,
                ligands: ligands
                    .into_iter()
                    .map(|ligand| {
                        Some(StereoLigand::new(
                            correspondence.atoms().right_of(ligand.atom_id)?,
                            ligand.kind,
                        ))
                    })
                    .collect::<Option<Vec<_>>>()?,
                attributes,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id: correspondence.stereo_bonds().right_of(id)?,
                change,
            },
            Self::ModifyConstraint { id, kind, old, new } => Self::ModifyConstraint {
                id: correspondence.stereo_bonds().right_of(id)?,
                kind,
                old,
                new,
            },
        })
    }
}

fn transport_optional<T: FrameTransport>(
    value: Option<T>,
    action: &T::Action,
) -> Option<Option<T>> {
    match value {
        Some(value) => value.reframe_by(action).map(Some),
        None => Some(None),
    }
}

impl FrameTransport for DativeBondDelta {
    type Action = DynPermutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Add {
                id,
                donors: action.act(&donors)?,
                acceptor,
                attributes: attributes.reframe_by(action)?,
            },
            Self::Remove {
                id,
                donors,
                acceptor,
                attributes,
            } => Self::Remove {
                id,
                donors: action.act(&donors)?,
                acceptor,
                attributes: attributes.reframe_by(action)?,
            },
            Self::ModifyField { id, change } => Self::ModifyField { id, change },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: transport_optional(old, action)?,
                new: transport_optional(new, action)?,
            },
        })
    }
}

impl FrameTransport for AromaticSystemDelta {
    type Action = DynPermutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms: action.act(&atoms)?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms: action.act(&atoms)?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: match change {
                    AromaticSystemFieldChange::Electrons { old, new } => {
                        AromaticSystemFieldChange::Electrons {
                            old: old.reframe_by(action)?,
                            new: new.reframe_by(action)?,
                        }
                    }
                    AromaticSystemFieldChange::Charge { old, new } => {
                        AromaticSystemFieldChange::Charge { old, new }
                    }
                    AromaticSystemFieldChange::UnpairedElectrons { old, new } => {
                        AromaticSystemFieldChange::UnpairedElectrons { old, new }
                    }
                },
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: transport_optional(old, action)?,
                new: transport_optional(new, action)?,
            },
        })
    }
}

impl FrameTransport for MulticenterBondDelta {
    type Action = DynPermutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms: action.act(&atoms)?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms: action.act(&atoms)?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: match change {
                    MulticenterBondFieldChange::Electrons { old, new } => {
                        MulticenterBondFieldChange::Electrons {
                            old: old.reframe_by(action)?,
                            new: new.reframe_by(action)?,
                        }
                    }
                    MulticenterBondFieldChange::Charge { old, new } => {
                        MulticenterBondFieldChange::Charge { old, new }
                    }
                    MulticenterBondFieldChange::UnpairedElectrons { old, new } => {
                        MulticenterBondFieldChange::UnpairedElectrons { old, new }
                    }
                },
            },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: transport_optional(old, action)?,
                new: transport_optional(new, action)?,
            },
        })
    }
}

impl FrameTransport for NoncovalentBondDelta {
    type Action = DynPermutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        if action.degree() != 2 {
            return None;
        }
        Some(match self {
            Self::Add {
                id,
                atoms,
                attributes,
            } => Self::Add {
                id,
                atoms: action.act(&atoms)?.try_into().ok()?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::Remove {
                id,
                atoms,
                attributes,
            } => Self::Remove {
                id,
                atoms: action.act(&atoms)?.try_into().ok()?,
                attributes: attributes.reframe_by(action)?,
            },
            Self::ModifyField { id, change } => Self::ModifyField { id, change },
            Self::ModifyConstraint { id, old, new } => Self::ModifyConstraint {
                id,
                old: transport_optional(old, action)?,
                new: transport_optional(new, action)?,
            },
        })
    }
}

impl FrameTransport for StereoAtomDelta {
    type Action = Permutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        Some(match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => {
                if action.degree() != ligands.len() {
                    return None;
                }
                Self::Add {
                    id,
                    site,
                    ligands: action.act(&ligands),
                    attributes: attributes.reframe_by(action)?,
                }
            }
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => {
                if action.degree() != ligands.len() {
                    return None;
                }
                Self::Remove {
                    id,
                    site,
                    ligands: action.act(&ligands),
                    attributes: attributes.reframe_by(action)?,
                }
            }
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: match change {
                    StereoAtomFieldChange::Configuration { old, new } => {
                        StereoAtomFieldChange::Configuration {
                            old: old.reframe_by(action)?,
                            new: new.reframe_by(action)?,
                        }
                    }
                },
            },
            Self::ModifyConstraint { id, kind, old, new } => {
                if kind.is_some_and(|kind| kind.act(0, *action).is_none()) {
                    return None;
                }
                Self::ModifyConstraint {
                    id,
                    kind,
                    old: transport_optional(old, action)?,
                    new: transport_optional(new, action)?,
                }
            }
        })
    }
}

impl FrameTransport for StereoBondDelta {
    type Action = Permutation;

    fn reframe_by(self, action: &Self::Action) -> Option<Self> {
        StereoKind::CisTrans.act(0, *action)?;
        Some(match self {
            Self::Add {
                id,
                site,
                ligands,
                attributes,
            } => {
                if action.degree() != ligands.len() {
                    return None;
                }
                Self::Add {
                    id,
                    site,
                    ligands: action.act(&ligands),
                    attributes: attributes.reframe_by(action)?,
                }
            }
            Self::Remove {
                id,
                site,
                ligands,
                attributes,
            } => {
                if action.degree() != ligands.len() {
                    return None;
                }
                Self::Remove {
                    id,
                    site,
                    ligands: action.act(&ligands),
                    attributes: attributes.reframe_by(action)?,
                }
            }
            Self::ModifyField { id, change } => Self::ModifyField {
                id,
                change: match change {
                    StereoBondFieldChange::Configuration { old, new } => {
                        StereoBondFieldChange::Configuration {
                            old: old.reframe_by(action)?,
                            new: new.reframe_by(action)?,
                        }
                    }
                },
            },
            Self::ModifyConstraint { id, kind, old, new } => {
                if kind.is_some_and(|kind| kind.act(0, *action).is_none()) {
                    return None;
                }
                Self::ModifyConstraint {
                    id,
                    kind,
                    old: transport_optional(old, action)?,
                    new: transport_optional(new, action)?,
                }
            }
        })
    }
}

/// A resolved change to the molecule-level constraint set, as a set-diff.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ConstraintDelta {
    Add(Constraint),
    Remove(Constraint),
}

impl ConstraintDelta {
    pub fn inverse(self) -> Self {
        match self {
            Self::Add(constraint) => Self::Remove(constraint),
            Self::Remove(constraint) => Self::Add(constraint),
        }
    }

    /// Map every entity reference inside the carried constraint.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every constraint-delta reference")
    }

    /// Map every entity reference inside the carried constraint, or return `None` if any reference
    /// has no image. Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Add(constraint) => Self::Add(constraint.try_map(correspondence)?),
            Self::Remove(constraint) => Self::Remove(constraint.try_map(correspondence)?),
        })
    }

    pub(crate) fn collect_frame_action_domain(&self, domain: &mut ConstraintFrameActionDomain) {
        match self {
            Self::Add(constraint) | Self::Remove(constraint) => {
                constraint.collect_frame_action_domain(domain);
            }
        }
    }

    pub(crate) fn reframe_by_actions(
        self,
        actions: &impl ConstraintFrameActions,
    ) -> Result<Self, Entity> {
        Ok(match self {
            Self::Add(constraint) => Self::Add(constraint.reframe_by_actions(actions)?),
            Self::Remove(constraint) => Self::Remove(constraint.reframe_by_actions(actions)?),
        })
    }
}

impl FrameTransport for ConstraintDelta {
    type Action = OverlaysFrameAction;

    fn reframe_by(self, actions: &Self::Action) -> Option<Self> {
        self.reframe_by_actions(actions).ok()
    }
}

/// One rule-relative modification carried by a reaction, over any entity kind.
///
/// A delta is an algebraic value, not an instruction to a particular molecule. Existing entities
/// are identified in the reaction-owned id frame anchored by its left-hand side; additions extend
/// that frame with new ids. The frame remains meaningful before any host or match is selected.
///
/// Deltas are complete: one that removes an entity carries that entity, and one that changes a
/// field carries the old value as well as the new. The vocabulary is therefore closed under
/// inversion, [`Delta::inverse`] is total, and applying it twice returns the original delta.
/// Completeness is distinct from the DPO gluing condition: strict reaction application separately
/// rejects a match when host structure outside the explicit rule would be left dangling. An SqPO
/// application policy could instead cascade such host-relative removals, but the original delta
/// would not describe that additional realized effect.
///
/// Applying a reaction converts its deltas into [`Edit`](crate::ir::edit::Edit) values against the
/// matched host; the match supplies the translation between the two id spaces.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Delta {
    Atom(AtomDelta),
    Bond(BondDelta),
    DativeBond(DativeBondDelta),
    AromaticSystem(AromaticSystemDelta),
    MulticenterBond(MulticenterBondDelta),
    NoncovalentBond(NoncovalentBondDelta),
    StereoAtom(StereoAtomDelta),
    StereoBond(StereoBondDelta),
    Constraint(ConstraintDelta),
}

impl Delta {
    /// The inverse delta. Inversion is total and involutive.
    pub fn inverse(self) -> Self {
        match self {
            Self::Atom(delta) => Self::Atom(delta.inverse()),
            Self::Bond(delta) => Self::Bond(delta.inverse()),
            Self::DativeBond(delta) => Self::DativeBond(delta.inverse()),
            Self::AromaticSystem(delta) => Self::AromaticSystem(delta.inverse()),
            Self::MulticenterBond(delta) => Self::MulticenterBond(delta.inverse()),
            Self::NoncovalentBond(delta) => Self::NoncovalentBond(delta.inverse()),
            Self::StereoAtom(delta) => Self::StereoAtom(delta.inverse()),
            Self::StereoBond(delta) => Self::StereoBond(delta.inverse()),
            Self::Constraint(delta) => Self::Constraint(delta.inverse()),
        }
    }

    /// Map every referenced entity id, preserving attributes, participant order, and virtual
    /// ligand kinds.
    ///
    /// # Panics
    ///
    /// Panics when a referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every delta reference")
    }

    /// Map every referenced entity id, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Self::Atom(delta) => Self::Atom(delta.try_map(correspondence)?),
            Self::Bond(delta) => Self::Bond(delta.try_map(correspondence)?),
            Self::DativeBond(delta) => Self::DativeBond(delta.try_map(correspondence)?),
            Self::AromaticSystem(delta) => Self::AromaticSystem(delta.try_map(correspondence)?),
            Self::MulticenterBond(delta) => Self::MulticenterBond(delta.try_map(correspondence)?),
            Self::NoncovalentBond(delta) => Self::NoncovalentBond(delta.try_map(correspondence)?),
            Self::StereoAtom(delta) => Self::StereoAtom(delta.try_map(correspondence)?),
            Self::StereoBond(delta) => Self::StereoBond(delta.try_map(correspondence)?),
            Self::Constraint(delta) => Self::Constraint(delta.try_map(correspondence)?),
        })
    }

    pub(crate) fn collect_frame_action_domain(&self, domain: &mut ConstraintFrameActionDomain) {
        match self {
            Self::Atom(_) | Self::Bond(_) => {}
            Self::DativeBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match delta {
                        DativeBondDelta::Add { id, .. }
                        | DativeBondDelta::Remove { id, .. }
                        | DativeBondDelta::ModifyField { id, .. }
                        | DativeBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    domain.insert_dative_bond(id);
                }
            }
            Self::AromaticSystem(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match delta {
                        AromaticSystemDelta::Add { id, .. }
                        | AromaticSystemDelta::Remove { id, .. }
                        | AromaticSystemDelta::ModifyField { id, .. }
                        | AromaticSystemDelta::ModifyConstraint { id, .. } => *id,
                    };
                    domain.insert_aromatic_system(id);
                }
            }
            Self::MulticenterBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match delta {
                        MulticenterBondDelta::Add { id, .. }
                        | MulticenterBondDelta::Remove { id, .. }
                        | MulticenterBondDelta::ModifyField { id, .. }
                        | MulticenterBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    domain.insert_multicenter_bond(id);
                }
            }
            Self::NoncovalentBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match delta {
                        NoncovalentBondDelta::Add { id, .. }
                        | NoncovalentBondDelta::Remove { id, .. }
                        | NoncovalentBondDelta::ModifyField { id, .. }
                        | NoncovalentBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    domain.insert_noncovalent_bond(id);
                }
            }
            Self::StereoAtom(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    domain.insert_stereo_atom(delta.id());
                }
            }
            Self::StereoBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    domain.insert_stereo_bond(delta.id());
                }
            }
            Self::Constraint(delta) => delta.collect_frame_action_domain(domain),
        }
    }

    pub(crate) fn reframe_by_actions(
        self,
        actions: &impl ConstraintFrameActions,
    ) -> Result<Self, Entity> {
        Ok(match self {
            Self::Atom(delta) => Self::Atom(delta),
            Self::Bond(delta) => Self::Bond(delta),
            Self::DativeBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match &delta {
                        DativeBondDelta::Add { id, .. }
                        | DativeBondDelta::Remove { id, .. }
                        | DativeBondDelta::ModifyField { id, .. }
                        | DativeBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    let entity = Entity::DativeBond(id);
                    let action = actions.dative_bond_action(id).ok_or(entity)?;
                    Self::DativeBond(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::DativeBond(delta)
                }
            }
            Self::AromaticSystem(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match &delta {
                        AromaticSystemDelta::Add { id, .. }
                        | AromaticSystemDelta::Remove { id, .. }
                        | AromaticSystemDelta::ModifyField { id, .. }
                        | AromaticSystemDelta::ModifyConstraint { id, .. } => *id,
                    };
                    let entity = Entity::AromaticSystem(id);
                    let action = actions.aromatic_system_action(id).ok_or(entity)?;
                    Self::AromaticSystem(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::AromaticSystem(delta)
                }
            }
            Self::MulticenterBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match &delta {
                        MulticenterBondDelta::Add { id, .. }
                        | MulticenterBondDelta::Remove { id, .. }
                        | MulticenterBondDelta::ModifyField { id, .. }
                        | MulticenterBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    let entity = Entity::MulticenterBond(id);
                    let action = actions.multicenter_bond_action(id).ok_or(entity)?;
                    Self::MulticenterBond(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::MulticenterBond(delta)
                }
            }
            Self::NoncovalentBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let id = match &delta {
                        NoncovalentBondDelta::Add { id, .. }
                        | NoncovalentBondDelta::Remove { id, .. }
                        | NoncovalentBondDelta::ModifyField { id, .. }
                        | NoncovalentBondDelta::ModifyConstraint { id, .. } => *id,
                    };
                    let entity = Entity::NoncovalentBond(id);
                    let action = actions.noncovalent_bond_action(id).ok_or(entity)?;
                    Self::NoncovalentBond(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::NoncovalentBond(delta)
                }
            }
            Self::StereoAtom(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let entity = Entity::StereoAtom(delta.id());
                    let action = actions.stereo_atom_action(delta.id()).ok_or(entity)?;
                    Self::StereoAtom(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::StereoAtom(delta)
                }
            }
            Self::StereoBond(delta) => {
                if delta.reframe_kind() != ReframeKind::Independent {
                    let entity = Entity::StereoBond(delta.id());
                    let action = actions.stereo_bond_action(delta.id()).ok_or(entity)?;
                    Self::StereoBond(delta.reframe_by(action).ok_or(entity)?)
                } else {
                    Self::StereoBond(delta)
                }
            }
            Self::Constraint(delta) => Self::Constraint(delta.reframe_by_actions(actions)?),
        })
    }
}

impl FrameTransport for Delta {
    type Action = OverlaysFrameAction;

    fn reframe_by(self, actions: &Self::Action) -> Option<Self> {
        self.reframe_by_actions(actions).ok()
    }
}

/// Per-variant diff/apply ops for the `EntityPatch` impl, from the `(variant => attributes field)` map:
/// `apply_field`, `diff_field`, `diff_constraints`.
macro_rules! diff_field_ops {
    ($change:ident, $attributes:ident, $constraint:ident, { $($variant:ident => $field:ident),+ $(,)? }) => {
        fn apply_field(attributes: &mut $attributes, change: $change) -> Result<(), Contradiction> {
            match change {
                $(
                    $change::$variant { old, new } => {
                        if !attributes.$field.normalized_eq(&old) {
                            return Err(Contradiction);
                        }
                        attributes.$field = new;
                    }
                )+
            }
            Ok(())
        }

        fn diff_field(lhs: &$attributes, rhs: &$attributes) -> Vec<$change> {
            let mut out = Vec::new();
            $(
                if !lhs.$field.normalized_eq(&rhs.$field) {
                    out.push($change::$variant {
                        old: lhs.$field.clone(),
                        new: rhs.$field.clone(),
                    });
                }
            )+
            out
        }

        #[allow(clippy::type_complexity)]
        fn diff_constraints(
            lhs: &$attributes,
            rhs: &$attributes,
        ) -> Vec<(Option<$constraint>, Option<$constraint>)> {
            let mut lhs_by_key: HashMap<_, $constraint> = HashMap::new();
            for constraint in lhs.constraints.iter() {
                lhs_by_key.insert(constraint.key(), constraint.clone());
            }
            let mut rhs_by_key: HashMap<_, $constraint> = HashMap::new();
            for constraint in rhs.constraints.iter() {
                rhs_by_key.insert(constraint.key(), constraint.clone());
            }
            let mut keys: HashSet<_> = lhs_by_key.keys().cloned().collect();
            keys.extend(rhs_by_key.keys().cloned());
            let mut out = Vec::new();
            for key in keys {
                let l = lhs_by_key.get(&key).cloned();
                let r = rhs_by_key.get(&key).cloned();
                if !options_normalized_eq(&l, &r) {
                    out.push((l, r));
                }
            }
            out
        }
    };
}

/// Normalized equivalence over optional attributes: both absent is equal, both present compares by
/// `normalized_eq`, presence mismatch is unequal.
fn options_normalized_eq<T: Normalize>(l: &Option<T>, r: &Option<T>) -> bool {
    match (l, r) {
        (None, None) => true,
        (Some(a), Some(b)) => a.normalized_eq(b),
        _ => false,
    }
}

/// Per-variant fold ops for the crate-private `EntityFold` impl: `fuse_field`,
/// `field_is_identity`.
macro_rules! fold_field_ops {
    ($change:ident, { $($variant:ident),+ $(,)? }) => {
        fn fuse_field(prev: $change, next: $change) -> Option<$change> {
            match (prev, next) {
                $(
                    (
                        $change::$variant { old, new: prev_new },
                        $change::$variant { old: next_old, new },
                    ) if prev_new.normalized_eq(&next_old) => Some($change::$variant { old, new }),
                )+
                #[allow(unreachable_patterns)]
                _ => None,
            }
        }

        fn field_is_identity(change: &$change) -> bool {
            match change {
                $( $change::$variant { old, new } => old.normalized_eq(new), )+
            }
        }
    };
}

/// The per-entity op the fold operates on. `atoms` carries the entity's incidence in
/// `Add`/`Remove` (`()` for an atom, two ids for a bond).
pub(crate) enum EntityOp<F: EntityFold> {
    Add {
        atoms: F::Atoms,
        attributes: F::Attributes,
    },
    Remove {
        atoms: F::Atoms,
        attributes: F::Attributes,
    },
    ModifyField(F::FieldChange),
    ModifyConstraint {
        old: Option<F::Constraint>,
        new: Option<F::Constraint>,
    },
}

/// The normalize-fold extension of `EntityPatch` — the `EntityOp` deconstruction
/// (`split`/`rebuild`), per-field/constraint fold helpers, and span→deltas recovery.
/// Crate-internal: only the fold and span lowering use it.
pub(crate) trait EntityFold: EntityPatch {
    type ConstraintKey: Clone + Eq + Hash;
    type Atoms;

    fn id(&self) -> Self::Id;
    fn split(self) -> EntityOp<Self>;
    fn rebuild(id: Self::Id, op: EntityOp<Self>) -> Self;
    fn into_delta(self) -> Delta;

    fn fuse_field(prev: Self::FieldChange, next: Self::FieldChange) -> Option<Self::FieldChange>;
    fn field_is_identity(change: &Self::FieldChange) -> bool;
    fn field_inverse(change: Self::FieldChange) -> Self::FieldChange;
    fn constraint_key(constraint: &Self::Constraint) -> Self::ConstraintKey;
    fn remove_matches(
        add_atoms: &Self::Atoms,
        current: &Self::Attributes,
        remove_atoms: &Self::Atoms,
        old: Self::Attributes,
    ) -> bool;

    /// Recover this kind's deltas from its lhs/rhs state column: `Added`/`Removed` become
    /// structural `Add`/`Remove` (their `atoms` from `atoms(index)`), `Modified` becomes the
    /// field/constraint `diff`. `id(index)` selects the output id for each union-frame entry.
    fn append_deltas_from_states(
        states: &[EntitySpan<Self::Attributes>],
        id: impl Fn(usize) -> Self::Id,
        atoms: impl Fn(usize) -> Self::Atoms,
        deltas: &mut Deltas,
    ) {
        for (index, state) in states.iter().enumerate() {
            let id = id(index);
            match state {
                EntitySpan::Unchanged(_) => {}
                EntitySpan::Added(attributes) => deltas.push(
                    Self::rebuild(
                        id,
                        EntityOp::Add {
                            atoms: atoms(index),
                            attributes: attributes.clone(),
                        },
                    )
                    .into_delta(),
                ),
                EntitySpan::Removed(attributes) => deltas.push(
                    Self::rebuild(
                        id,
                        EntityOp::Remove {
                            atoms: atoms(index),
                            attributes: attributes.clone(),
                        },
                    )
                    .into_delta(),
                ),
                EntitySpan::Modified { lhs, rhs } => {
                    for delta in Self::diff(id, lhs, rhs) {
                        deltas.push(Self::into_delta(delta));
                    }
                }
            }
        }
    }
}

/// Fold one entity's ops (input order) to its normal form, branching on the `created`
/// (an `Add` is present) vs `preserved` (no `Add`) path.
fn fold_group<F: EntityFold>(id: F::Id, group: Vec<F>) -> Result<Vec<F>, Contradiction> {
    let ops: Vec<EntityOp<F>> = group.into_iter().map(F::split).collect();
    let created = ops.iter().any(|op| matches!(op, EntityOp::Add { .. }));
    let folded = if created {
        fold_created(ops)?
    } else {
        fold_preserved(ops)?
    };
    Ok(folded.into_iter().map(|op| F::rebuild(id, op)).collect())
}

/// Created entity: seed `attributes` from `Add`, absorb subsequent field/constraint changes; a
/// matching `Add`+`Remove` cancels. Yields one `Add` with the final attributes, or nothing.
fn fold_created<F: EntityFold>(ops: Vec<EntityOp<F>>) -> Result<Vec<EntityOp<F>>, Contradiction> {
    let mut state: Option<(F::Atoms, F::Attributes)> = None;
    let mut removed = false;
    for op in ops {
        if removed {
            return Err(Contradiction);
        }
        match op {
            EntityOp::Add { atoms, attributes } => {
                if state.is_some() {
                    return Err(Contradiction);
                }
                state = Some((atoms, attributes));
            }
            EntityOp::ModifyField(change) => {
                let (_, attributes) = state.as_mut().ok_or(Contradiction)?;
                F::apply_field(attributes, change)?;
            }
            EntityOp::ModifyConstraint { old, new } => {
                let (_, attributes) = state.as_mut().ok_or(Contradiction)?;
                F::apply_constraint(attributes, old, new)?;
            }
            EntityOp::Remove { atoms, attributes } => {
                let (add_atoms, current) = state.as_ref().ok_or(Contradiction)?;
                if !F::remove_matches(add_atoms, current, &atoms, attributes) {
                    return Err(Contradiction);
                }
                state = None;
                removed = true;
            }
        }
    }
    Ok(match state {
        Some((atoms, attributes)) => vec![EntityOp::Add { atoms, attributes }],
        None => Vec::new(),
    })
}

/// Preserved entity: fuse `ModifyField` chains per field and `ModifyConstraint` chains per key. A
/// `Remove` subsumes the prior changes and carries the *original* value (the changes are
/// reverted on the removed attributes).
#[allow(clippy::type_complexity)]
fn fold_preserved<F: EntityFold>(ops: Vec<EntityOp<F>>) -> Result<Vec<EntityOp<F>>, Contradiction> {
    let mut fields: HashMap<Discriminant<F::FieldChange>, F::FieldChange> = HashMap::new();
    let mut constraints: HashMap<F::ConstraintKey, (Option<F::Constraint>, Option<F::Constraint>)> =
        HashMap::new();
    let mut removed: Option<(F::Atoms, F::Attributes)> = None;
    for op in ops {
        if removed.is_some() {
            return Err(Contradiction);
        }
        match op {
            EntityOp::Add { .. } => return Err(Contradiction),
            EntityOp::ModifyField(change) => {
                let field_key = discriminant(&change);
                let fused = match fields.remove(&field_key) {
                    Some(prev) => F::fuse_field(prev, change).ok_or(Contradiction)?,
                    None => change,
                };
                fields.insert(field_key, fused);
            }
            EntityOp::ModifyConstraint { old, new } => {
                let key = match old.as_ref().or(new.as_ref()) {
                    Some(constraint) => F::constraint_key(constraint),
                    None => continue,
                };
                match constraints.remove(&key) {
                    Some((first_old, prev_new)) => {
                        if !options_normalized_eq(&prev_new, &old) {
                            return Err(Contradiction);
                        }
                        constraints.insert(key, (first_old, new));
                    }
                    None => {
                        constraints.insert(key, (old, new));
                    }
                }
            }
            EntityOp::Remove { atoms, attributes } => {
                removed = Some((atoms, attributes));
            }
        }
    }
    if let Some((atoms, mut attributes)) = removed {
        for (_idx, change) in fields {
            F::apply_field(&mut attributes, F::field_inverse(change))?;
        }
        for (_key, (old, new)) in constraints {
            F::apply_constraint(&mut attributes, new, old)?;
        }
        return Ok(vec![EntityOp::Remove { atoms, attributes }]);
    }
    let mut out = Vec::new();
    for (_idx, change) in fields {
        if !F::field_is_identity(&change) {
            out.push(EntityOp::ModifyField(change));
        }
    }
    for (_key, (old, new)) in constraints {
        if !options_normalized_eq(&old, &new) {
            out.push(EntityOp::ModifyConstraint { old, new });
        }
    }
    Ok(out)
}

impl EntityPatch for AtomDelta {
    type Id = AtomId;
    type Attributes = AtomForm;
    type FieldChange = AtomFieldChange;
    type Constraint = AtomConstraintForm;

    fn modify_field(id: AtomId, change: AtomFieldChange) -> Self {
        AtomDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: AtomId,
        old: Option<AtomConstraintForm>,
        new: Option<AtomConstraintForm>,
    ) -> Self {
        AtomDelta::ModifyConstraint { id, old, new }
    }

    fn diff(id: AtomId, lhs: &AtomForm, rhs: &AtomForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(AtomFieldChange, AtomForm, AtomConstraintForm, {
        Element => element,
        IsotopeMass => isotope_mass,
        Charge => charge,
        ImplicitHydrogens => implicit_hydrogens,
        LonePairs => lone_pairs,
        UnpairedElectrons => unpaired_electrons,
    });

    fn apply_constraint(
        attributes: &mut AtomForm,
        old: Option<AtomConstraintForm>,
        new: Option<AtomConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for AtomDelta {
    type ConstraintKey = AtomConstraintKey;
    type Atoms = ();

    fn id(&self) -> AtomId {
        match self {
            AtomDelta::Add { id, .. }
            | AtomDelta::Remove { id, .. }
            | AtomDelta::ModifyField { id, .. }
            | AtomDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            AtomDelta::Add { attributes, .. } => EntityOp::Add {
                atoms: (),
                attributes,
            },
            AtomDelta::Remove { attributes, .. } => EntityOp::Remove {
                atoms: (),
                attributes,
            },
            AtomDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            AtomDelta::ModifyConstraint { old, new, .. } => EntityOp::ModifyConstraint { old, new },
        }
    }

    fn rebuild(id: AtomId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add { attributes, .. } => AtomDelta::Add { id, attributes },
            EntityOp::Remove { attributes, .. } => AtomDelta::Remove { id, attributes },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::Atom(self)
    }

    fn field_inverse(change: AtomFieldChange) -> AtomFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &AtomConstraintForm) -> AtomConstraintKey {
        constraint.key()
    }

    fn remove_matches(_: &(), current: &AtomForm, _: &(), old: AtomForm) -> bool {
        old.normalized_eq(current)
    }

    fold_field_ops!(AtomFieldChange, {
        Element,
        IsotopeMass,
        Charge,
        ImplicitHydrogens,
        LonePairs,
        UnpairedElectrons,
    });
}

impl EntityPatch for BondDelta {
    type Id = BondId;
    type Attributes = BondForm;
    type FieldChange = BondFieldChange;
    type Constraint = BondConstraintForm;

    fn modify_field(id: BondId, change: BondFieldChange) -> Self {
        BondDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: BondId,
        old: Option<BondConstraintForm>,
        new: Option<BondConstraintForm>,
    ) -> Self {
        BondDelta::ModifyConstraint { id, old, new }
    }

    fn diff(id: BondId, lhs: &BondForm, rhs: &BondForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(BondFieldChange, BondForm, BondConstraintForm, {
        Order => order,
        Charge => charge,
        UnpairedElectrons => unpaired_electrons,
    });

    fn apply_constraint(
        attributes: &mut BondForm,
        old: Option<BondConstraintForm>,
        new: Option<BondConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for BondDelta {
    type ConstraintKey = BondConstraintKey;
    type Atoms = [AtomId; 2];

    fn id(&self) -> BondId {
        match self {
            BondDelta::Add { id, .. }
            | BondDelta::Remove { id, .. }
            | BondDelta::ModifyField { id, .. }
            | BondDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            BondDelta::Add {
                atoms, attributes, ..
            } => EntityOp::Add { atoms, attributes },
            BondDelta::Remove {
                atoms, attributes, ..
            } => EntityOp::Remove { atoms, attributes },
            BondDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            BondDelta::ModifyConstraint { old, new, .. } => EntityOp::ModifyConstraint { old, new },
        }
    }

    fn rebuild(id: BondId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add { atoms, attributes } => BondDelta::Add {
                id,
                atoms,
                attributes,
            },
            EntityOp::Remove { atoms, attributes } => BondDelta::Remove {
                id,
                atoms,
                attributes,
            },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::Bond(self)
    }

    fn field_inverse(change: BondFieldChange) -> BondFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &BondConstraintForm) -> BondConstraintKey {
        constraint.key()
    }

    fn remove_matches(
        add_atoms: &[AtomId; 2],
        current: &BondForm,
        remove_atoms: &[AtomId; 2],
        old: BondForm,
    ) -> bool {
        (add_atoms == remove_atoms || add_atoms == &[remove_atoms[1], remove_atoms[0]])
            && old.normalized_eq(current)
    }

    fold_field_ops!(BondFieldChange, {
        Order,
        Charge,
        UnpairedElectrons,
    });
}

impl EntityPatch for DativeBondDelta {
    type Id = DativeBondId;
    type Attributes = DativeBondForm;
    type FieldChange = DativeBondFieldChange;
    type Constraint = DativeBondConstraintForm;

    fn modify_field(id: DativeBondId, change: DativeBondFieldChange) -> Self {
        DativeBondDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: DativeBondId,
        old: Option<DativeBondConstraintForm>,
        new: Option<DativeBondConstraintForm>,
    ) -> Self {
        DativeBondDelta::ModifyConstraint { id, old, new }
    }

    fn diff(id: DativeBondId, lhs: &DativeBondForm, rhs: &DativeBondForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(DativeBondFieldChange, DativeBondForm, DativeBondConstraintForm, {
        Order => order,
    });

    fn apply_constraint(
        attributes: &mut DativeBondForm,
        old: Option<DativeBondConstraintForm>,
        new: Option<DativeBondConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for DativeBondDelta {
    type ConstraintKey = DativeBondConstraintKey;
    type Atoms = (Vec<AtomId>, AtomId);

    fn id(&self) -> DativeBondId {
        match self {
            DativeBondDelta::Add { id, .. }
            | DativeBondDelta::Remove { id, .. }
            | DativeBondDelta::ModifyField { id, .. }
            | DativeBondDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            DativeBondDelta::Add {
                donors,
                acceptor,
                attributes,
                ..
            } => EntityOp::Add {
                atoms: (donors, acceptor),
                attributes,
            },
            DativeBondDelta::Remove {
                donors,
                acceptor,
                attributes,
                ..
            } => EntityOp::Remove {
                atoms: (donors, acceptor),
                attributes,
            },
            DativeBondDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            DativeBondDelta::ModifyConstraint { old, new, .. } => {
                EntityOp::ModifyConstraint { old, new }
            }
        }
    }

    fn rebuild(id: DativeBondId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add {
                atoms: (donors, acceptor),
                attributes,
            } => DativeBondDelta::Add {
                id,
                donors,
                acceptor,
                attributes,
            },
            EntityOp::Remove {
                atoms: (donors, acceptor),
                attributes,
            } => DativeBondDelta::Remove {
                id,
                donors,
                acceptor,
                attributes,
            },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::DativeBond(self)
    }

    fn field_inverse(change: DativeBondFieldChange) -> DativeBondFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &DativeBondConstraintForm) -> DativeBondConstraintKey {
        constraint.key()
    }

    fn remove_matches(
        add_atoms: &(Vec<AtomId>, AtomId),
        current: &DativeBondForm,
        remove_atoms: &(Vec<AtomId>, AtomId),
        old: DativeBondForm,
    ) -> bool {
        add_atoms.1 == remove_atoms.1
            && DynPermutation::between(&remove_atoms.0, &add_atoms.0)
                .and_then(|action| old.reframe_by(&action))
                .is_some_and(|restated| restated.normalized_eq(current))
    }

    fold_field_ops!(DativeBondFieldChange, { Order });
}

impl EntityPatch for AromaticSystemDelta {
    type Id = AromaticSystemId;
    type Attributes = AromaticSystemForm;
    type FieldChange = AromaticSystemFieldChange;
    type Constraint = AromaticSystemConstraintForm;

    fn modify_field(id: AromaticSystemId, change: AromaticSystemFieldChange) -> Self {
        AromaticSystemDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: AromaticSystemId,
        old: Option<AromaticSystemConstraintForm>,
        new: Option<AromaticSystemConstraintForm>,
    ) -> Self {
        AromaticSystemDelta::ModifyConstraint { id, old, new }
    }

    fn diff(id: AromaticSystemId, lhs: &AromaticSystemForm, rhs: &AromaticSystemForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(
        AromaticSystemFieldChange,
        AromaticSystemForm,
        AromaticSystemConstraintForm,
        {
            Electrons => electrons,
            Charge => charge,
            UnpairedElectrons => unpaired_electrons,
        }
    );

    fn apply_constraint(
        attributes: &mut AromaticSystemForm,
        old: Option<AromaticSystemConstraintForm>,
        new: Option<AromaticSystemConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for AromaticSystemDelta {
    type ConstraintKey = AromaticSystemConstraintKey;
    type Atoms = Vec<AtomId>;

    fn id(&self) -> AromaticSystemId {
        match self {
            AromaticSystemDelta::Add { id, .. }
            | AromaticSystemDelta::Remove { id, .. }
            | AromaticSystemDelta::ModifyField { id, .. }
            | AromaticSystemDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            AromaticSystemDelta::Add {
                atoms, attributes, ..
            } => EntityOp::Add { atoms, attributes },
            AromaticSystemDelta::Remove {
                atoms, attributes, ..
            } => EntityOp::Remove { atoms, attributes },
            AromaticSystemDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            AromaticSystemDelta::ModifyConstraint { old, new, .. } => {
                EntityOp::ModifyConstraint { old, new }
            }
        }
    }

    fn rebuild(id: AromaticSystemId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add { atoms, attributes } => AromaticSystemDelta::Add {
                id,
                atoms,
                attributes,
            },
            EntityOp::Remove { atoms, attributes } => AromaticSystemDelta::Remove {
                id,
                atoms,
                attributes,
            },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::AromaticSystem(self)
    }

    fn field_inverse(change: AromaticSystemFieldChange) -> AromaticSystemFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &AromaticSystemConstraintForm) -> AromaticSystemConstraintKey {
        constraint.key()
    }

    fn remove_matches(
        add_atoms: &Vec<AtomId>,
        current: &AromaticSystemForm,
        remove_atoms: &Vec<AtomId>,
        old: AromaticSystemForm,
    ) -> bool {
        DynPermutation::between(remove_atoms, add_atoms)
            .and_then(|action| old.reframe_by(&action))
            .is_some_and(|restated| restated.normalized_eq(current))
    }

    fold_field_ops!(AromaticSystemFieldChange, {
        Electrons,
        Charge,
        UnpairedElectrons
    });
}

impl EntityPatch for MulticenterBondDelta {
    type Id = MulticenterBondId;
    type Attributes = MulticenterBondForm;
    type FieldChange = MulticenterBondFieldChange;
    type Constraint = MulticenterBondConstraintForm;

    fn modify_field(id: MulticenterBondId, change: MulticenterBondFieldChange) -> Self {
        MulticenterBondDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: MulticenterBondId,
        old: Option<MulticenterBondConstraintForm>,
        new: Option<MulticenterBondConstraintForm>,
    ) -> Self {
        MulticenterBondDelta::ModifyConstraint { id, old, new }
    }

    fn diff(
        id: MulticenterBondId,
        lhs: &MulticenterBondForm,
        rhs: &MulticenterBondForm,
    ) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(
        MulticenterBondFieldChange,
        MulticenterBondForm,
        MulticenterBondConstraintForm,
        {
            Electrons => electrons,
            Charge => charge,
            UnpairedElectrons => unpaired_electrons,
        }
    );

    fn apply_constraint(
        attributes: &mut MulticenterBondForm,
        old: Option<MulticenterBondConstraintForm>,
        new: Option<MulticenterBondConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for MulticenterBondDelta {
    type ConstraintKey = MulticenterBondConstraintKey;
    type Atoms = Vec<AtomId>;

    fn id(&self) -> MulticenterBondId {
        match self {
            MulticenterBondDelta::Add { id, .. }
            | MulticenterBondDelta::Remove { id, .. }
            | MulticenterBondDelta::ModifyField { id, .. }
            | MulticenterBondDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            MulticenterBondDelta::Add {
                atoms, attributes, ..
            } => EntityOp::Add { atoms, attributes },
            MulticenterBondDelta::Remove {
                atoms, attributes, ..
            } => EntityOp::Remove { atoms, attributes },
            MulticenterBondDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            MulticenterBondDelta::ModifyConstraint { old, new, .. } => {
                EntityOp::ModifyConstraint { old, new }
            }
        }
    }

    fn rebuild(id: MulticenterBondId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add { atoms, attributes } => MulticenterBondDelta::Add {
                id,
                atoms,
                attributes,
            },
            EntityOp::Remove { atoms, attributes } => MulticenterBondDelta::Remove {
                id,
                atoms,
                attributes,
            },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::MulticenterBond(self)
    }

    fn field_inverse(change: MulticenterBondFieldChange) -> MulticenterBondFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &MulticenterBondConstraintForm) -> MulticenterBondConstraintKey {
        constraint.key()
    }

    fn remove_matches(
        add_atoms: &Vec<AtomId>,
        current: &MulticenterBondForm,
        remove_atoms: &Vec<AtomId>,
        old: MulticenterBondForm,
    ) -> bool {
        DynPermutation::between(remove_atoms, add_atoms)
            .and_then(|action| old.reframe_by(&action))
            .is_some_and(|restated| restated.normalized_eq(current))
    }

    fold_field_ops!(MulticenterBondFieldChange, {
        Electrons,
        Charge,
        UnpairedElectrons
    });
}

impl EntityPatch for NoncovalentBondDelta {
    type Id = NoncovalentBondId;
    type Attributes = NoncovalentBondForm;
    type FieldChange = NoncovalentBondFieldChange;
    type Constraint = NoncovalentBondConstraintForm;

    fn modify_field(id: NoncovalentBondId, change: NoncovalentBondFieldChange) -> Self {
        NoncovalentBondDelta::ModifyField { id, change }
    }

    fn modify_constraint(
        id: NoncovalentBondId,
        old: Option<NoncovalentBondConstraintForm>,
        new: Option<NoncovalentBondConstraintForm>,
    ) -> Self {
        NoncovalentBondDelta::ModifyConstraint { id, old, new }
    }

    fn diff(
        id: NoncovalentBondId,
        lhs: &NoncovalentBondForm,
        rhs: &NoncovalentBondForm,
    ) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    diff_field_ops!(
        NoncovalentBondFieldChange,
        NoncovalentBondForm,
        NoncovalentBondConstraintForm,
        {
            Kind => kind,
        }
    );

    fn apply_constraint(
        attributes: &mut NoncovalentBondForm,
        old: Option<NoncovalentBondConstraintForm>,
        new: Option<NoncovalentBondConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityFold for NoncovalentBondDelta {
    type ConstraintKey = NoncovalentBondConstraintKey;
    type Atoms = [AtomId; 2];

    fn id(&self) -> NoncovalentBondId {
        match self {
            NoncovalentBondDelta::Add { id, .. }
            | NoncovalentBondDelta::Remove { id, .. }
            | NoncovalentBondDelta::ModifyField { id, .. }
            | NoncovalentBondDelta::ModifyConstraint { id, .. } => *id,
        }
    }

    fn split(self) -> EntityOp<Self> {
        match self {
            NoncovalentBondDelta::Add {
                atoms, attributes, ..
            } => EntityOp::Add { atoms, attributes },
            NoncovalentBondDelta::Remove {
                atoms, attributes, ..
            } => EntityOp::Remove { atoms, attributes },
            NoncovalentBondDelta::ModifyField { change, .. } => EntityOp::ModifyField(change),
            NoncovalentBondDelta::ModifyConstraint { old, new, .. } => {
                EntityOp::ModifyConstraint { old, new }
            }
        }
    }

    fn rebuild(id: NoncovalentBondId, op: EntityOp<Self>) -> Self {
        match op {
            EntityOp::Add { atoms, attributes } => NoncovalentBondDelta::Add {
                id,
                atoms,
                attributes,
            },
            EntityOp::Remove { atoms, attributes } => NoncovalentBondDelta::Remove {
                id,
                atoms,
                attributes,
            },
            EntityOp::ModifyField(change) => Self::modify_field(id, change),
            EntityOp::ModifyConstraint { old, new } => Self::modify_constraint(id, old, new),
        }
    }

    fn into_delta(self) -> Delta {
        Delta::NoncovalentBond(self)
    }

    fn field_inverse(change: NoncovalentBondFieldChange) -> NoncovalentBondFieldChange {
        change.inverse()
    }

    fn constraint_key(constraint: &NoncovalentBondConstraintForm) -> NoncovalentBondConstraintKey {
        constraint.key()
    }

    fn remove_matches(
        add_atoms: &[AtomId; 2],
        current: &NoncovalentBondForm,
        remove_atoms: &[AtomId; 2],
        old: NoncovalentBondForm,
    ) -> bool {
        DynPermutation::between(remove_atoms, add_atoms)
            .and_then(|action| old.reframe_by(&action))
            .is_some_and(|restated| restated.normalized_eq(current))
    }

    fold_field_ops!(NoncovalentBondFieldChange, { Kind });
}

impl EntityPatch for StereoAtomDelta {
    type Id = StereoAtomId;
    type Attributes = StereoAtomForm;
    type FieldChange = StereoAtomFieldChange;
    type Constraint = StereoAtomConstraintForm;

    fn modify_field(id: StereoAtomId, change: StereoAtomFieldChange) -> Self {
        StereoAtomDelta::ModifyField { id, change }
    }

    /// Kind-less fallback (the trait signature has no kind); the real producer is the overridden
    /// `diff`, which stamps `kind` from the entity's config. Stereo's flow never uses this arm.
    fn modify_constraint(
        id: StereoAtomId,
        old: Option<StereoAtomConstraintForm>,
        new: Option<StereoAtomConstraintForm>,
    ) -> Self {
        StereoAtomDelta::ModifyConstraint {
            id,
            kind: None,
            old,
            new,
        }
    }

    diff_field_ops!(StereoAtomFieldChange, StereoAtomForm, StereoAtomConstraintForm, {
        Configuration => configuration,
    });

    fn diff(id: StereoAtomId, lhs: &StereoAtomForm, rhs: &StereoAtomForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    fn apply_constraint(
        attributes: &mut StereoAtomForm,
        old: Option<StereoAtomConstraintForm>,
        new: Option<StereoAtomConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

impl EntityPatch for StereoBondDelta {
    type Id = StereoBondId;
    type Attributes = StereoBondForm;
    type FieldChange = StereoBondFieldChange;
    type Constraint = StereoBondConstraintForm;

    fn modify_field(id: StereoBondId, change: StereoBondFieldChange) -> Self {
        StereoBondDelta::ModifyField { id, change }
    }

    /// Kind-less fallback — see `StereoAtomDelta::modify_constraint`.
    fn modify_constraint(
        id: StereoBondId,
        old: Option<StereoBondConstraintForm>,
        new: Option<StereoBondConstraintForm>,
    ) -> Self {
        StereoBondDelta::ModifyConstraint {
            id,
            kind: None,
            old,
            new,
        }
    }

    diff_field_ops!(StereoBondFieldChange, StereoBondForm, StereoBondConstraintForm, {
        Configuration => configuration,
    });

    fn diff(id: StereoBondId, lhs: &StereoBondForm, rhs: &StereoBondForm) -> Vec<Self> {
        Self::for_update(id, lhs, &lhs.difference_to(rhs))
    }

    fn apply_constraint(
        attributes: &mut StereoBondForm,
        old: Option<StereoBondConstraintForm>,
        new: Option<StereoBondConstraintForm>,
    ) -> Result<(), Contradiction> {
        attributes.constraints.compare_and_set(old, new)
    }
}

/// Apply an atom field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_atom_modification(
    attributes: &mut AtomForm,
    delta: &AtomDelta,
) -> Result<(), Contradiction> {
    match delta {
        AtomDelta::ModifyField { change, .. } => AtomDelta::apply_field(attributes, change.clone()),
        AtomDelta::ModifyConstraint { old, new, .. } => {
            AtomDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        AtomDelta::Add { .. } | AtomDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a bond field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_bond_modification(
    attributes: &mut BondForm,
    delta: &BondDelta,
) -> Result<(), Contradiction> {
    match delta {
        BondDelta::ModifyField { change, .. } => BondDelta::apply_field(attributes, change.clone()),
        BondDelta::ModifyConstraint { old, new, .. } => {
            BondDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        BondDelta::Add { .. } | BondDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a dative bond field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_dative_bond_modification(
    attributes: &mut DativeBondForm,
    delta: &DativeBondDelta,
) -> Result<(), Contradiction> {
    match delta {
        DativeBondDelta::ModifyField { change, .. } => {
            DativeBondDelta::apply_field(attributes, change.clone())
        }
        DativeBondDelta::ModifyConstraint { old, new, .. } => {
            DativeBondDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        DativeBondDelta::Add { .. } | DativeBondDelta::Remove { .. } => Ok(()),
    }
}

/// Apply an aromatic system field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_aromatic_system_modification(
    attributes: &mut AromaticSystemForm,
    delta: &AromaticSystemDelta,
) -> Result<(), Contradiction> {
    match delta {
        AromaticSystemDelta::ModifyField { change, .. } => {
            AromaticSystemDelta::apply_field(attributes, change.clone())
        }
        AromaticSystemDelta::ModifyConstraint { old, new, .. } => {
            AromaticSystemDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        AromaticSystemDelta::Add { .. } | AromaticSystemDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a multicenter bond field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_multicenter_bond_modification(
    attributes: &mut MulticenterBondForm,
    delta: &MulticenterBondDelta,
) -> Result<(), Contradiction> {
    match delta {
        MulticenterBondDelta::ModifyField { change, .. } => {
            MulticenterBondDelta::apply_field(attributes, change.clone())
        }
        MulticenterBondDelta::ModifyConstraint { old, new, .. } => {
            MulticenterBondDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        MulticenterBondDelta::Add { .. } | MulticenterBondDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a noncovalent bond field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_noncovalent_bond_modification(
    attributes: &mut NoncovalentBondForm,
    delta: &NoncovalentBondDelta,
) -> Result<(), Contradiction> {
    match delta {
        NoncovalentBondDelta::ModifyField { change, .. } => {
            NoncovalentBondDelta::apply_field(attributes, change.clone())
        }
        NoncovalentBondDelta::ModifyConstraint { old, new, .. } => {
            NoncovalentBondDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        NoncovalentBondDelta::Add { .. } | NoncovalentBondDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a stereo atom field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_stereo_atom_modification(
    attributes: &mut StereoAtomForm,
    delta: &StereoAtomDelta,
) -> Result<(), Contradiction> {
    match delta {
        StereoAtomDelta::ModifyField { change, .. } => {
            StereoAtomDelta::apply_field(attributes, change.clone())
        }
        StereoAtomDelta::ModifyConstraint { old, new, .. } => {
            StereoAtomDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        StereoAtomDelta::Add { .. } | StereoAtomDelta::Remove { .. } => Ok(()),
    }
}

/// Apply a stereo bond field or constraint modification.
/// Additions and removals leave the attributes unchanged.
///
/// # Errors
///
/// Returns `Contradiction` if the expected old value does not match or constraint keys differ.
pub(crate) fn apply_stereo_bond_modification(
    attributes: &mut StereoBondForm,
    delta: &StereoBondDelta,
) -> Result<(), Contradiction> {
    match delta {
        StereoBondDelta::ModifyField { change, .. } => {
            StereoBondDelta::apply_field(attributes, change.clone())
        }
        StereoBondDelta::ModifyConstraint { old, new, .. } => {
            StereoBondDelta::apply_constraint(attributes, old.clone(), new.clone())
        }
        StereoBondDelta::Add { .. } | StereoBondDelta::Remove { .. } => Ok(()),
    }
}

enum StereoConfigFold {
    Identity,
    Set {
        old: StereoConfigurationForm,
        new: StereoConfigurationForm,
    },
}

fn fold_stereo_config(
    changes: Vec<(StereoConfigurationForm, StereoConfigurationForm)>,
) -> Result<StereoConfigFold, Contradiction> {
    let mut changes = changes.into_iter();
    let Some((old, mut new)) = changes.next() else {
        return Ok(StereoConfigFold::Identity);
    };
    for (next_old, next_new) in changes {
        if new.clone().normalize()? != next_old.clone().normalize()? {
            return Err(Contradiction);
        }
        new = next_new;
    }
    if old.clone().normalize()? == new.clone().normalize()? {
        Ok(StereoConfigFold::Identity)
    } else {
        Ok(StereoConfigFold::Set { old, new })
    }
}

/// Fold one stereo atom's deltas to normal form in input order.
fn fold_stereo_atom_group(
    id: StereoAtomId,
    group: Vec<StereoAtomDelta>,
) -> Result<Vec<StereoAtomDelta>, Contradiction> {
    if group
        .iter()
        .any(|d| matches!(d, StereoAtomDelta::Add { .. }))
    {
        let mut state: Option<(AtomId, Vec<StereoLigand>, StereoAtomForm)> = None;
        let mut removed = false;
        for delta in group {
            if removed {
                return Err(Contradiction);
            }
            match delta {
                StereoAtomDelta::Add {
                    site,
                    ligands,
                    attributes,
                    ..
                } => {
                    if state.is_some() {
                        return Err(Contradiction);
                    }
                    state = Some((site, ligands, attributes));
                }
                StereoAtomDelta::Remove {
                    site,
                    ligands,
                    attributes,
                    ..
                } => {
                    let (add_site, add_ligands, current) = state.as_ref().ok_or(Contradiction)?;
                    if site != *add_site || ligands.len() > umol_perm::MAX_DEGREE {
                        return Err(Contradiction);
                    }
                    let action =
                        Permutation::between(&ligands, add_ligands).ok_or(Contradiction)?;
                    let restated = attributes.reframe_by(&action).ok_or(Contradiction)?;
                    if !restated.normalized_eq(current) {
                        return Err(Contradiction);
                    }
                    state = None;
                    removed = true;
                }
                other => {
                    let (_, _, attributes) = state.as_mut().ok_or(Contradiction)?;
                    apply_stereo_atom_modification(attributes, &other)?;
                }
            }
        }
        return Ok(match state {
            Some((site, ligands, attributes)) => vec![StereoAtomDelta::Add {
                id,
                site,
                ligands,
                attributes,
            }],
            None => Vec::new(),
        });
    }
    let mut kind: Option<StereoKind> = None;
    let mut config_changes = Vec::new();
    let mut constraints: HashMap<
        StereoAtomConstraintKey,
        (
            Option<StereoAtomConstraintForm>,
            Option<StereoAtomConstraintForm>,
        ),
    > = HashMap::new();
    let mut removed: Option<(AtomId, Vec<StereoLigand>, StereoAtomForm)> = None;
    for delta in group {
        if removed.is_some() {
            return Err(Contradiction);
        }
        match delta {
            StereoAtomDelta::Add { .. } => return Err(Contradiction),
            StereoAtomDelta::ModifyField {
                change: StereoAtomFieldChange::Configuration { old, new },
                ..
            } => {
                kind = kind.or_else(|| old.kind());
                config_changes.push((old, new));
            }
            StereoAtomDelta::ModifyConstraint {
                kind: constraint_kind,
                old,
                new,
                ..
            } => {
                kind = kind.or(constraint_kind);
                let key = match old.as_ref().or(new.as_ref()) {
                    Some(c) => c.key(),
                    None => continue,
                };
                match constraints.remove(&key) {
                    Some((first_old, prev_new)) => {
                        if !options_normalized_eq(&prev_new, &old) {
                            return Err(Contradiction);
                        }
                        constraints.insert(key, (first_old, new));
                    }
                    None => {
                        constraints.insert(key, (old, new));
                    }
                }
            }
            StereoAtomDelta::Remove {
                site,
                ligands,
                attributes,
                ..
            } => {
                removed = Some((site, ligands, attributes));
            }
        }
    }
    let config = fold_stereo_config(config_changes)?;
    if let Some((site, ligands, mut attributes)) = removed {
        match config {
            StereoConfigFold::Identity => {}
            StereoConfigFold::Set { old, new } => {
                if attributes.configuration.clone().normalize()? != new.clone().normalize()? {
                    return Err(Contradiction);
                }
                attributes.configuration = old;
            }
        }
        for (_key, (old, new)) in constraints {
            StereoAtomDelta::apply_constraint(&mut attributes, new, old)?;
        }
        return Ok(vec![StereoAtomDelta::Remove {
            id,
            site,
            ligands,
            attributes,
        }]);
    }
    let mut out = Vec::new();
    match config {
        StereoConfigFold::Identity => {}
        StereoConfigFold::Set { old, new } => out.push(StereoAtomDelta::ModifyField {
            id,
            change: StereoAtomFieldChange::Configuration { old, new },
        }),
    }
    for (_key, (old, new)) in constraints {
        if !options_normalized_eq(&old, &new) {
            out.push(StereoAtomDelta::ModifyConstraint { id, kind, old, new });
        }
    }
    Ok(out)
}

/// Fold one stereo bond's deltas to normal form — the `fold_stereo_atom_group` twin (bond ids/attributes).
fn fold_stereo_bond_group(
    id: StereoBondId,
    group: Vec<StereoBondDelta>,
) -> Result<Vec<StereoBondDelta>, Contradiction> {
    if group
        .iter()
        .any(|d| matches!(d, StereoBondDelta::Add { .. }))
    {
        let mut state: Option<(BondId, Vec<StereoLigand>, StereoBondForm)> = None;
        let mut removed = false;
        for delta in group {
            if removed {
                return Err(Contradiction);
            }
            match delta {
                StereoBondDelta::Add {
                    site,
                    ligands,
                    attributes,
                    ..
                } => {
                    if state.is_some() {
                        return Err(Contradiction);
                    }
                    state = Some((site, ligands, attributes));
                }
                StereoBondDelta::Remove {
                    site,
                    ligands,
                    attributes,
                    ..
                } => {
                    let (add_site, add_ligands, current) = state.as_ref().ok_or(Contradiction)?;
                    if site != *add_site || ligands.len() > umol_perm::MAX_DEGREE {
                        return Err(Contradiction);
                    }
                    let action =
                        Permutation::between(&ligands, add_ligands).ok_or(Contradiction)?;
                    let restated = attributes.reframe_by(&action).ok_or(Contradiction)?;
                    if !restated.normalized_eq(current) {
                        return Err(Contradiction);
                    }
                    state = None;
                    removed = true;
                }
                other => {
                    let (_, _, attributes) = state.as_mut().ok_or(Contradiction)?;
                    apply_stereo_bond_modification(attributes, &other)?;
                }
            }
        }
        return Ok(match state {
            Some((site, ligands, attributes)) => vec![StereoBondDelta::Add {
                id,
                site,
                ligands,
                attributes,
            }],
            None => Vec::new(),
        });
    }
    let mut kind: Option<StereoKind> = None;
    let mut config_changes = Vec::new();
    let mut constraints: HashMap<
        StereoBondConstraintKey,
        (
            Option<StereoBondConstraintForm>,
            Option<StereoBondConstraintForm>,
        ),
    > = HashMap::new();
    let mut removed: Option<(BondId, Vec<StereoLigand>, StereoBondForm)> = None;
    for delta in group {
        if removed.is_some() {
            return Err(Contradiction);
        }
        match delta {
            StereoBondDelta::Add { .. } => return Err(Contradiction),
            StereoBondDelta::ModifyField {
                change: StereoBondFieldChange::Configuration { old, new },
                ..
            } => {
                kind = kind.or_else(|| old.kind());
                config_changes.push((old, new));
            }
            StereoBondDelta::ModifyConstraint {
                kind: constraint_kind,
                old,
                new,
                ..
            } => {
                kind = kind.or(constraint_kind);
                let key = match old.as_ref().or(new.as_ref()) {
                    Some(c) => c.key(),
                    None => continue,
                };
                match constraints.remove(&key) {
                    Some((first_old, prev_new)) => {
                        if !options_normalized_eq(&prev_new, &old) {
                            return Err(Contradiction);
                        }
                        constraints.insert(key, (first_old, new));
                    }
                    None => {
                        constraints.insert(key, (old, new));
                    }
                }
            }
            StereoBondDelta::Remove {
                site,
                ligands,
                attributes,
                ..
            } => {
                removed = Some((site, ligands, attributes));
            }
        }
    }
    let config = fold_stereo_config(config_changes)?;
    if let Some((site, ligands, mut attributes)) = removed {
        match config {
            StereoConfigFold::Identity => {}
            StereoConfigFold::Set { old, new } => {
                if attributes.configuration.clone().normalize()? != new.clone().normalize()? {
                    return Err(Contradiction);
                }
                attributes.configuration = old;
            }
        }
        for (_key, (old, new)) in constraints {
            StereoBondDelta::apply_constraint(&mut attributes, new, old)?;
        }
        return Ok(vec![StereoBondDelta::Remove {
            id,
            site,
            ligands,
            attributes,
        }]);
    }
    let mut out = Vec::new();
    match config {
        StereoConfigFold::Identity => {}
        StereoConfigFold::Set { old, new } => out.push(StereoBondDelta::ModifyField {
            id,
            change: StereoBondFieldChange::Configuration { old, new },
        }),
    }
    for (_key, (old, new)) in constraints {
        if !options_normalized_eq(&old, &new) {
            out.push(StereoBondDelta::ModifyConstraint { id, kind, old, new });
        }
    }
    Ok(out)
}

/// A collection of [`Delta`] values, as carried by a reaction.
///
/// Before normalization, input order matters within a chain of operations on the same entity:
/// an addition must precede modifications to that addition, and successive field changes must
/// connect through their `old` and `new` values. Cross-entity source order is not semantic because
/// deltas refer to entities directly through ids in the reaction-owned frame.
/// [`Normalize::normalize`] folds each entity's chain, rejects contradictions, and sorts the
/// normalized result. Unlike an edit sequence, the normal form retains no incidental source
/// ordering.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Deltas(Vec<Delta>);

impl Deltas {
    pub fn new() -> Self {
        Self(Vec::new())
    }

    pub fn as_slice(&self) -> &[Delta] {
        &self.0
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn iter(&self) -> Iter<'_, Delta> {
        self.0.iter()
    }

    pub fn iter_mut(&mut self) -> IterMut<'_, Delta> {
        self.0.iter_mut()
    }

    pub fn push(&mut self, delta: Delta) {
        self.0.push(delta);
    }

    /// Map every referenced entity id across all entries, preserving entry order, duplicates,
    /// attributes, and participant order without normalization.
    ///
    /// # Panics
    ///
    /// Panics when any referenced entity id has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every delta reference")
    }

    /// Map every referenced entity id across all entries, or return `None` if any entry has a
    /// reference without an image. Preserves entry order and duplicates without normalization or
    /// dropping entries.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        self.0
            .into_iter()
            .map(|delta| delta.try_map(correspondence))
            .collect::<Option<Vec<_>>>()
            .map(Self)
    }
}

impl FromIterator<Delta> for Deltas {
    fn from_iter<I: IntoIterator<Item = Delta>>(iter: I) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl IntoIterator for Deltas {
    type Item = Delta;
    type IntoIter = IntoIter<Delta>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl Normalize for Deltas {
    /// Per-entity fold to the normal form, then a stable sort. Different entities are
    /// independent and each entity's fold is deterministic over input order, so the result is
    /// a unique normal form; sequence order is not stored. A created entity's removal cancels
    /// its addition only when its incidence and effective old attributes agree. Returns
    /// `Err(Contradiction)` on an inconsistent set.
    #[allow(clippy::mutable_key_type)]
    fn normalize(self) -> Result<Self, Contradiction> {
        let mut atoms: HashMap<AtomId, Vec<AtomDelta>> = HashMap::new();
        let mut bonds: HashMap<BondId, Vec<BondDelta>> = HashMap::new();
        let mut dative: HashMap<DativeBondId, Vec<DativeBondDelta>> = HashMap::new();
        let mut aromatic: HashMap<AromaticSystemId, Vec<AromaticSystemDelta>> = HashMap::new();
        let mut multicenter: HashMap<MulticenterBondId, Vec<MulticenterBondDelta>> = HashMap::new();
        let mut noncovalent: HashMap<NoncovalentBondId, Vec<NoncovalentBondDelta>> = HashMap::new();
        let mut stereo_atom: HashMap<StereoAtomId, Vec<StereoAtomDelta>> = HashMap::new();
        let mut stereo_bond: HashMap<StereoBondId, Vec<StereoBondDelta>> = HashMap::new();
        let mut constraints: Vec<ConstraintDelta> = Vec::new();
        for delta in self.0 {
            match delta {
                Delta::Atom(d) => atoms.entry(d.id()).or_default().push(d),
                Delta::Bond(d) => bonds.entry(d.id()).or_default().push(d),
                Delta::DativeBond(d) => dative.entry(d.id()).or_default().push(d),
                Delta::AromaticSystem(d) => aromatic.entry(d.id()).or_default().push(d),
                Delta::MulticenterBond(d) => multicenter.entry(d.id()).or_default().push(d),
                Delta::NoncovalentBond(d) => noncovalent.entry(d.id()).or_default().push(d),
                Delta::StereoAtom(d) => stereo_atom.entry(d.id()).or_default().push(d),
                Delta::StereoBond(d) => stereo_bond.entry(d.id()).or_default().push(d),
                Delta::Constraint(d) => constraints.push(d),
            }
        }

        let mut out: Vec<Delta> = Vec::new();
        let mut removed_atoms: HashSet<AtomId> = HashSet::new();
        for (id, group) in atoms {
            let folded = fold_group::<AtomDelta>(id, group)?;
            if folded.iter().any(|d| matches!(d, AtomDelta::Remove { .. })) {
                removed_atoms.insert(id);
            }
            out.extend(folded.into_iter().map(Delta::Atom));
        }
        for (id, group) in bonds {
            let folded = fold_group::<BondDelta>(id, group)?;
            for delta in &folded {
                if let BondDelta::Add { atoms, .. } = delta {
                    if atoms.iter().any(|atom| removed_atoms.contains(atom)) {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::Bond));
        }
        // Overlay kinds: same fold; a created overlay must not reference a net-removed atom.
        for (id, group) in dative {
            let folded = fold_group::<DativeBondDelta>(id, group)?;
            for delta in &folded {
                if let DativeBondDelta::Add {
                    donors, acceptor, ..
                } = delta
                {
                    if donors
                        .iter()
                        .chain(iter::once(acceptor))
                        .any(|atom| removed_atoms.contains(atom))
                    {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::DativeBond));
        }
        for (id, group) in aromatic {
            let folded = fold_group::<AromaticSystemDelta>(id, group)?;
            for delta in &folded {
                if let AromaticSystemDelta::Add { atoms, .. } = delta {
                    if atoms.iter().any(|atom| removed_atoms.contains(atom)) {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::AromaticSystem));
        }
        for (id, group) in multicenter {
            let folded = fold_group::<MulticenterBondDelta>(id, group)?;
            for delta in &folded {
                if let MulticenterBondDelta::Add { atoms, .. } = delta {
                    if atoms.iter().any(|atom| removed_atoms.contains(atom)) {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::MulticenterBond));
        }
        for (id, group) in noncovalent {
            let folded = fold_group::<NoncovalentBondDelta>(id, group)?;
            for delta in &folded {
                if let NoncovalentBondDelta::Add { atoms, .. } = delta {
                    if atoms.iter().any(|atom| removed_atoms.contains(atom)) {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::NoncovalentBond));
        }
        // Stereo: bespoke fold (coset ops), same created-references-removed-atom guard (site +
        // ligands for a stereo atom; ligands for a stereo bond, whose site is a bond).
        for (id, group) in stereo_atom {
            let folded = fold_stereo_atom_group(id, group)?;
            for delta in &folded {
                if let StereoAtomDelta::Add { site, ligands, .. } = delta {
                    if iter::once(site)
                        .chain(ligands.iter().map(|l| &l.atom_id))
                        .any(|atom| removed_atoms.contains(atom))
                    {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::StereoAtom));
        }
        for (id, group) in stereo_bond {
            let folded = fold_stereo_bond_group(id, group)?;
            for delta in &folded {
                if let StereoBondDelta::Add { ligands, .. } = delta {
                    if ligands.iter().any(|l| removed_atoms.contains(&l.atom_id)) {
                        return Err(Contradiction);
                    }
                }
            }
            out.extend(folded.into_iter().map(Delta::StereoBond));
        }
        // Molecule-level constraints are a set difference. Normalize each value, collapse repeated
        // operations, and cancel values present in both the add and remove sets.
        let mut net: BTreeMap<Constraint, (bool, bool)> = BTreeMap::new();
        for delta in constraints {
            match delta {
                ConstraintDelta::Add(constraint) => {
                    net.entry(constraint.normalize()?).or_default().0 = true;
                }
                ConstraintDelta::Remove(constraint) => {
                    net.entry(constraint.normalize()?).or_default().1 = true;
                }
            }
        }
        for (constraint, (add, remove)) in net {
            match (add, remove) {
                (true, false) => out.push(Delta::Constraint(ConstraintDelta::Add(constraint))),
                (false, true) => out.push(Delta::Constraint(ConstraintDelta::Remove(constraint))),
                _ => {}
            }
        }

        out.sort();
        Ok(Self(out))
    }
}

#[cfg(test)]
mod tests {
    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_core::Correspondence;

    use super::super::constraint::{MoleculeConstraint, RelationalConstraint};
    use super::super::frame::{
        AromaticSystemsFrameAction, DativeBondsFrameAction, MulticenterBondsFrameAction,
        NoncovalentBondsFrameAction, StereoAtomsFrameAction, StereoBondsFrameAction,
    };
    use super::super::noncovalent::NoncovalentBondKind;
    use super::super::num::NumForm;
    use super::*;
    use crate::ir::{
        AromaticSystemConstraintsForm, AtomConstraintsForm, BondConstraintsForm, BooleanForm,
        DativeBondConstraintsForm, ElectronCountsForm, ElementForm, IsotopeMassForm,
        MulticenterBondConstraintsForm, NoncovalentBondConstraintsForm, NoncovalentBondKindForm,
        RingScope, StereoAtomConstraintsForm, StereoBondConstraintsForm, StereoConfigurationForm,
        StereoConfigurationUpdate, StereoCoset, StereoKind, StereoLigandKind, StereoLigandPair,
        StereoLigandPosition, Stereogenicity, StereogenicityForm, Topicity, TopicityForm,
        TopicityRelationForm, UnpairedElectronsForm, UnpairedElectronsUpdate,
    };

    #[fixture]
    fn delta_correspondence() -> MoleculeCorrespondence {
        MoleculeCorrespondence::new(
            Correspondence::new(
                vec![
                    (AtomId(0), AtomId(5)),
                    (AtomId(1), AtomId(2)),
                    (AtomId(2), AtomId(7)),
                    (AtomId(3), AtomId(4)),
                ],
                5,
                8,
            )
            .unwrap(),
            Correspondence::new(vec![(BondId(0), BondId(3)), (BondId(1), BondId(6))], 3, 7)
                .unwrap(),
            Correspondence::new(vec![(DativeBondId(0), DativeBondId(2))], 2, 3).unwrap(),
            Correspondence::new(vec![(AromaticSystemId(0), AromaticSystemId(4))], 2, 5).unwrap(),
            Correspondence::new(vec![(MulticenterBondId(0), MulticenterBondId(3))], 2, 4).unwrap(),
            Correspondence::new(vec![(NoncovalentBondId(0), NoncovalentBondId(2))], 2, 3).unwrap(),
            Correspondence::new(vec![(StereoAtomId(0), StereoAtomId(3))], 2, 4).unwrap(),
            Correspondence::new(vec![(StereoBondId(0), StereoBondId(2))], 2, 3).unwrap(),
        )
    }

    #[fixture]
    fn identity_correspondence() -> MoleculeCorrespondence {
        MoleculeCorrespondence::new(
            Correspondence::identity(4),
            Correspondence::identity(2),
            Correspondence::identity(1),
            Correspondence::identity(1),
            Correspondence::identity(1),
            Correspondence::identity(1),
            Correspondence::identity(1),
            Correspondence::identity(1),
        )
    }

    #[fixture]
    fn overlays_frame_action() -> OverlaysFrameAction {
        OverlaysFrameAction::new(
            DativeBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            AromaticSystemsFrameAction::from_vec(vec![
                DynPermutation::try_from(vec![2, 0, 1]).expect("action is a permutation")
            ])
            .expect("action is admissible"),
            MulticenterBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            NoncovalentBondsFrameAction::from_vec(vec![
                DynPermutation::try_from(vec![1, 0]).expect("action is a permutation")
            ])
            .expect("action is admissible"),
            StereoAtomsFrameAction::from_vec(vec![Permutation::from_image(&[1, 0, 2, 3])])
                .expect("action is admissible"),
            StereoBondsFrameAction::from_vec(vec![Permutation::from_image(&[1, 0, 2, 3])])
                .expect("action is admissible"),
        )
    }

    #[fixture]
    fn dative_bond_attributes() -> DativeBondForm {
        DativeBondForm::from_order(1)
            .with_constraint(DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true)))
    }

    #[fixture]
    fn aromatic_system_attributes() -> AromaticSystemForm {
        AromaticSystemForm::from_electrons(vec![1, 2, 0])
            .with_charge(-1_i64)
            .with_unpaired_electrons((1_u8, 2_u8))
            .with_constraint(AromaticSystemConstraintForm::electron_count(3_i64))
    }

    #[fixture]
    fn multicenter_bond_attributes() -> MulticenterBondForm {
        MulticenterBondForm::from_electrons(vec![1, 0, 2])
            .with_charge(1_i64)
            .with_unpaired_electrons((1_u8, 2_u8))
            .with_constraint(MulticenterBondConstraintForm::electron_count(3_i64))
    }

    #[fixture]
    fn noncovalent_bond_attributes() -> NoncovalentBondForm {
        NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond).with_constraint(
            NoncovalentBondConstraintForm::Intramolecular(BooleanForm::Lit(true)),
        )
    }

    #[fixture]
    fn stereo_atom_attributes() -> StereoAtomForm {
        StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32).with_constraint(
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            )),
        )
    }

    #[fixture]
    fn stereo_bond_attributes() -> StereoBondForm {
        StereoBondForm::new(StereoKind::CisTrans, 1_u32).with_constraint(
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            )),
        )
    }

    #[rstest]
    #[case::add_remove(
        AtomDelta::Add { id: AtomId(0), attributes: AtomForm::from_element(Element::C) },
        AtomDelta::Remove { id: AtomId(0), attributes: AtomForm::from_element(Element::C) }
    )]
    #[case::set_field(
        AtomDelta::ModifyField {
            id: AtomId(1),
            change: AtomFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
        },
        AtomDelta::ModifyField {
            id: AtomId(1),
            change: AtomFieldChange::Charge { old: NumForm::Lit(1), new: NumForm::Lit(0) },
        }
    )]
    #[case::set_constraint(
        AtomDelta::ModifyConstraint {
            id: AtomId(2),
            old: Some(AtomConstraintForm::Valence(NumForm::Lit(4))),
            new: Some(AtomConstraintForm::Valence(NumForm::Lit(3))),
        },
        AtomDelta::ModifyConstraint {
            id: AtomId(2),
            old: Some(AtomConstraintForm::Valence(NumForm::Lit(3))),
            new: Some(AtomConstraintForm::Valence(NumForm::Lit(4))),
        }
    )]
    fn test_atom_delta_inverse(#[case] input: AtomDelta, #[case] expected: AtomDelta) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    fn test_atom_delta_for_update() {
        let current = AtomForm::from_element(Element::C)
            .with_isotope_mass(12_u32)
            .with_charge(0_i64)
            .with_implicit_hydrogens(4_i64)
            .with_lone_pairs(0_i64)
            .with_unpaired_electrons((2_u8, 3_u8))
            .with_constraint(AtomConstraintForm::valence(4_i64));
        let update = AtomUpdate {
            element: Some(ElementForm::Lit(Element::N)),
            isotope_mass: Some(IsotopeMassForm::Lit(13)),
            charge: Some(NumForm::Lit(1)),
            implicit_hydrogens: Some(NumForm::Lit(3)),
            lone_pairs: Some(NumForm::Lit(1)),
            unpaired_electrons: UnpairedElectronsUpdate {
                count: None,
                multiplicity: Some(NumForm::Lit(1)),
            },
            constraints: AtomConstraintsForm::from_iter([
                AtomConstraintForm::valence(NumForm::Undetermined),
                AtomConstraintForm::degree(2_i64),
            ]),
        };
        assert_eq!(
            AtomDelta::for_update(AtomId(7), &current, &update),
            vec![
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::Element {
                        old: ElementForm::Lit(Element::C),
                        new: ElementForm::Lit(Element::N),
                    },
                },
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::IsotopeMass {
                        old: IsotopeMassForm::Lit(12),
                        new: IsotopeMassForm::Lit(13),
                    },
                },
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::Charge {
                        old: NumForm::Lit(0),
                        new: NumForm::Lit(1),
                    },
                },
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: NumForm::Lit(4),
                        new: NumForm::Lit(3),
                    },
                },
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::LonePairs {
                        old: NumForm::Lit(0),
                        new: NumForm::Lit(1),
                    },
                },
                AtomDelta::ModifyField {
                    id: AtomId(7),
                    change: AtomFieldChange::UnpairedElectrons {
                        old: UnpairedElectronsForm::from((2_u8, 3_u8)),
                        new: UnpairedElectronsForm::from((2_u8, 1_u8)),
                    },
                },
                AtomDelta::ModifyConstraint {
                    id: AtomId(7),
                    old: Some(AtomConstraintForm::valence(4_i64)),
                    new: None,
                },
                AtomDelta::ModifyConstraint {
                    id: AtomId(7),
                    old: None,
                    new: Some(AtomConstraintForm::degree(2_i64)),
                },
            ]
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(AtomForm::from_element(Element::C), AtomUpdate::default())]
    #[case::normalized_field(AtomForm::from_element(Element::C).with_charge(1_i64), AtomUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(AtomForm::from_element(Element::C), AtomUpdate { constraints: AtomConstraintsForm::from(AtomConstraintForm::valence(NumForm::Undetermined)), ..Default::default() })]
    fn test_atom_delta_for_update_identity(#[case] current: AtomForm, #[case] update: AtomUpdate) {
        assert_eq!(AtomDelta::for_update(AtomId(0), &current, &update), Vec::new());
    }

    #[rstest]
    #[case::add(
        AtomDelta::Add { id: AtomId(0), attributes: AtomForm::from_element(Element::C) },
        AtomDelta::Add { id: AtomId(5), attributes: AtomForm::from_element(Element::C) },
    )]
    #[case::remove(
        AtomDelta::Remove { id: AtomId(1), attributes: AtomForm::from_element(Element::O) },
        AtomDelta::Remove { id: AtomId(2), attributes: AtomForm::from_element(Element::O) },
    )]
    #[case::modify_field(
        AtomDelta::ModifyField {
            id: AtomId(2),
            change: AtomFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(-1) },
        },
        AtomDelta::ModifyField {
            id: AtomId(7),
            change: AtomFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(-1) },
        },
    )]
    #[case::modify_constraint(
        AtomDelta::ModifyConstraint {
            id: AtomId(3),
            old: None,
            new: Some(AtomConstraintForm::valence(4)),
        },
        AtomDelta::ModifyConstraint {
            id: AtomId(4),
            old: None,
            new: Some(AtomConstraintForm::valence(4)),
        },
    )]
    fn test_atom_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: AtomDelta,
        #[case] expected: AtomDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::add(AtomDelta::Add { id: AtomId(0), attributes: AtomForm::from_element(Element::C) })]
    #[case::modify_field(AtomDelta::ModifyField {
        id: AtomId(1),
        change: AtomFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
    })]
    fn test_atom_delta_map_identity(
        identity_correspondence: MoleculeCorrespondence,
        #[case] input: AtomDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&identity_correspondence),
            Some(input.clone())
        );
        assert_eq!(input.clone().map(&identity_correspondence), input);
    }

    #[rstest]
    #[case::add(AtomDelta::Add { id: AtomId(4), attributes: AtomForm::from_element(Element::C) })]
    #[case::remove(AtomDelta::Remove { id: AtomId(4), attributes: AtomForm::from_element(Element::C) })]
    #[case::modify_field(AtomDelta::ModifyField {
        id: AtomId(4),
        change: AtomFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
    })]
    #[case::modify_constraint(AtomDelta::ModifyConstraint {
        id: AtomId(4),
        old: None,
        new: Some(AtomConstraintForm::valence(4)),
    })]
    fn test_atom_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: AtomDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every atom-delta reference")]
    fn test_atom_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = AtomDelta::Add {
            id: AtomId(4),
            attributes: AtomForm::from_element(Element::C),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::singleton_set(NumForm::Lit(1), NumForm::lit_set([1]))]
    fn test_atom_delta_diff_canonical(#[case] lhs: NumForm, #[case] rhs: NumForm) {
        // Equivalent charges that are structurally distinct → `diff` emits nothing.
        let lhs = AtomForm::from_element(Element::C).with_charge(lhs);
        let rhs = AtomForm::from_element(Element::C).with_charge(rhs);
        assert_eq!(AtomDelta::diff(AtomId(0), &lhs, &rhs), Vec::new());
    }

    #[rstest]
    #[case::add_remove(
        BondDelta::Add {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::default(),
        },
        BondDelta::Remove {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::default(),
        }
    )]
    #[case::set_field(
        BondDelta::ModifyField {
            id: BondId(2),
            change: BondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        },
        BondDelta::ModifyField {
            id: BondId(2),
            change: BondFieldChange::Order { old: NumForm::Lit(2), new: NumForm::Lit(1) },
        }
    )]
    #[case::set_constraint(
        BondDelta::ModifyConstraint {
            id: BondId(3),
            old: None,
            new: Some(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        },
        BondDelta::ModifyConstraint {
            id: BondId(3),
            old: Some(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            new: None,
        }
    )]
    fn test_bond_delta_inverse(#[case] input: BondDelta, #[case] expected: BondDelta) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    fn test_bond_delta_for_update() {
        let current = BondForm::from_order(1)
            .with_charge(0_i64)
            .with_unpaired_electrons((2_u8, 3_u8))
            .with_constraint(BondConstraintForm::ring_membership(
                RingScope::Size(6),
                1_i64,
            ));
        let update = BondUpdate {
            order: Some(NumForm::Lit(2)),
            charge: Some(NumForm::Undetermined),
            unpaired_electrons: UnpairedElectronsUpdate {
                count: None,
                multiplicity: Some(NumForm::Lit(1)),
            },
            constraints: BondConstraintsForm::from_iter([
                BondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined),
                BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
            ]),
        };
        assert_eq!(
            BondDelta::for_update(BondId(7), &current, &update),
            vec![
                BondDelta::ModifyField {
                    id: BondId(7),
                    change: BondFieldChange::Order {
                        old: NumForm::Lit(1),
                        new: NumForm::Lit(2),
                    },
                },
                BondDelta::ModifyField {
                    id: BondId(7),
                    change: BondFieldChange::Charge {
                        old: NumForm::Lit(0),
                        new: NumForm::Undetermined,
                    },
                },
                BondDelta::ModifyField {
                    id: BondId(7),
                    change: BondFieldChange::UnpairedElectrons {
                        old: UnpairedElectronsForm::from((2_u8, 3_u8)),
                        new: UnpairedElectronsForm::from((2_u8, 1_u8)),
                    },
                },
                BondDelta::ModifyConstraint {
                    id: BondId(7),
                    old: None,
                    new: Some(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
                },
                BondDelta::ModifyConstraint {
                    id: BondId(7),
                    old: Some(BondConstraintForm::ring_membership(
                        RingScope::Size(6),
                        1_i64,
                    )),
                    new: None,
                },
            ]
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(BondForm::from_order(1), BondUpdate::default())]
    #[case::normalized_field(BondForm::from_order(1).with_charge(1_i64), BondUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(BondForm::from_order(1), BondUpdate { constraints: BondConstraintsForm::from(BondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined)), ..Default::default() })]
    fn test_bond_delta_for_update_identity(#[case] current: BondForm, #[case] update: BondUpdate) {
        assert_eq!(BondDelta::for_update(BondId(0), &current, &update), Vec::new());
    }

    #[rstest]
    #[case::add(
        BondDelta::Add {
            id: BondId(0),
            atoms: [AtomId(2), AtomId(0)],
            attributes: BondForm::from_order(2),
        },
        BondDelta::Add {
            id: BondId(3),
            atoms: [AtomId(7), AtomId(5)],
            attributes: BondForm::from_order(2),
        },
    )]
    #[case::remove(
        BondDelta::Remove {
            id: BondId(1),
            atoms: [AtomId(1), AtomId(3)],
            attributes: BondForm::from_order(1),
        },
        BondDelta::Remove {
            id: BondId(6),
            atoms: [AtomId(2), AtomId(4)],
            attributes: BondForm::from_order(1),
        },
    )]
    #[case::modify_field(
        BondDelta::ModifyField {
            id: BondId(0),
            change: BondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        },
        BondDelta::ModifyField {
            id: BondId(3),
            change: BondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        },
    )]
    #[case::modify_constraint(
        BondDelta::ModifyConstraint {
            id: BondId(1),
            old: None,
            new: Some(BondConstraintForm::aromatic(true)),
        },
        BondDelta::ModifyConstraint {
            id: BondId(6),
            old: None,
            new: Some(BondConstraintForm::aromatic(true)),
        },
    )]
    fn test_bond_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: BondDelta,
        #[case] expected: BondDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(BondDelta::ModifyField {
        id: BondId(2),
        change: BondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
    })]
    #[case::unmapped_first_atom(BondDelta::Add {
        id: BondId(0),
        atoms: [AtomId(4), AtomId(1)],
        attributes: BondForm::from_order(1),
    })]
    #[case::unmapped_second_atom(BondDelta::Remove {
        id: BondId(0),
        atoms: [AtomId(0), AtomId(4)],
        attributes: BondForm::from_order(1),
    })]
    fn test_bond_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: BondDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every bond-delta reference")]
    fn test_bond_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = BondDelta::Add {
            id: BondId(2),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        DativeBondDelta::Add {
            id: DativeBondId(0),
            donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2),
            attributes: DativeBondForm::from_order(1),
        },
        ReframeKind::Positional,
    )]
    #[case::remove(
        DativeBondDelta::Remove {
            id: DativeBondId(0),
            donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2),
            attributes: DativeBondForm::from_order(1),
        },
        ReframeKind::Positional,
    )]
    #[case::modify_order(
        DativeBondDelta::ModifyField {
            id: DativeBondId(0),
            change: DativeBondFieldChange::Order {
                old: NumForm::Lit(1),
                new: NumForm::Lit(2),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_constraint(
        DativeBondDelta::ModifyConstraint {
            id: DativeBondId(0),
            old: None,
            new: Some(DativeBondConstraintForm::aromatic(true)),
        },
        ReframeKind::Independent,
    )]
    fn test_dative_bond_delta_reframe_kind(
        #[case] delta: DativeBondDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::fields_and_constraints(
        DativeBondForm::from_order(1).with_constraint(DativeBondConstraintForm::ring_membership(RingScope::Size(6), 1_i64)),
        DativeBondUpdate {
            order: Some(NumForm::Lit(2)),
            constraints: DativeBondConstraintsForm::from_iter([
                DativeBondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined),
                DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true)),
            ]),
        },
        vec![
            DativeBondDelta::ModifyField {
                id: DativeBondId(7),
                change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
            },
            DativeBondDelta::ModifyConstraint {
                id: DativeBondId(7),
                old: None,
                new: Some(DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            },
            DativeBondDelta::ModifyConstraint {
                id: DativeBondId(7),
                old: Some(DativeBondConstraintForm::ring_membership(RingScope::Size(6), 1_i64)),
                new: None,
            },
        ],
    )]
    fn test_dative_bond_delta_for_update(
        #[case] current: DativeBondForm,
        #[case] update: DativeBondUpdate,
        #[case] expected: Vec<DativeBondDelta>,
    ) {
        assert_eq!(DativeBondDelta::for_update(DativeBondId(7), &current, &update), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(DativeBondForm::from_order(1), DativeBondUpdate::default())]
    #[case::normalized_field(DativeBondForm::from_order(1), DativeBondUpdate { order: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(DativeBondForm::from_order(1), DativeBondUpdate { constraints: DativeBondConstraintsForm::from(DativeBondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined)), ..Default::default() })]
    fn test_dative_bond_delta_for_update_identity(
        #[case] current: DativeBondForm,
        #[case] update: DativeBondUpdate,
    ) {
        assert_eq!(
            DativeBondDelta::for_update(DativeBondId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add(
        DativeBondDelta::Add {
            id: DativeBondId(0),
            donors: vec![AtomId(2), AtomId(0)],
            acceptor: AtomId(1),
            attributes: DativeBondForm::from_order(1),
        },
        DativeBondDelta::Add {
            id: DativeBondId(2),
            donors: vec![AtomId(7), AtomId(5)],
            acceptor: AtomId(2),
            attributes: DativeBondForm::from_order(1),
        },
    )]
    #[case::remove(
        DativeBondDelta::Remove {
            id: DativeBondId(0),
            donors: vec![AtomId(3)],
            acceptor: AtomId(0),
            attributes: DativeBondForm::from_order(1),
        },
        DativeBondDelta::Remove {
            id: DativeBondId(2),
            donors: vec![AtomId(4)],
            acceptor: AtomId(5),
            attributes: DativeBondForm::from_order(1),
        },
    )]
    #[case::modify_field(
        DativeBondDelta::ModifyField {
            id: DativeBondId(0),
            change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        },
        DativeBondDelta::ModifyField {
            id: DativeBondId(2),
            change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        },
    )]
    #[case::modify_constraint(
        DativeBondDelta::ModifyConstraint {
            id: DativeBondId(0),
            old: None,
            new: Some(DativeBondConstraintForm::aromatic(true)),
        },
        DativeBondDelta::ModifyConstraint {
            id: DativeBondId(2),
            old: None,
            new: Some(DativeBondConstraintForm::aromatic(true)),
        },
    )]
    fn test_dative_bond_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: DativeBondDelta,
        #[case] expected: DativeBondDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(DativeBondDelta::ModifyField {
        id: DativeBondId(1),
        change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
    })]
    #[case::unmapped_donor(DativeBondDelta::Add {
        id: DativeBondId(0),
        donors: vec![AtomId(0), AtomId(4)],
        acceptor: AtomId(1),
        attributes: DativeBondForm::from_order(1),
    })]
    #[case::unmapped_acceptor(DativeBondDelta::Remove {
        id: DativeBondId(0),
        donors: vec![AtomId(0)],
        acceptor: AtomId(4),
        attributes: DativeBondForm::from_order(1),
    })]
    fn test_dative_bond_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: DativeBondDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every dative-bond-delta reference")]
    fn test_dative_bond_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = DativeBondDelta::Add {
            id: DativeBondId(1),
            donors: vec![AtomId(0)],
            acceptor: AtomId(1),
            attributes: DativeBondForm::from_order(1),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        AromaticSystemDelta::Add {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1, 2]),
        },
        ReframeKind::Positional,
    )]
    #[case::remove(
        AromaticSystemDelta::Remove {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1, 2]),
        },
        ReframeKind::Positional,
    )]
    #[case::modify_electrons(
        AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![1, 1, 2]),
                new: ElectronCountsForm::Lit(vec![1, 2, 2]),
            },
        },
        ReframeKind::Positional,
    )]
    #[case::modify_charge(
        AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::Charge {
                old: NumForm::Lit(0),
                new: NumForm::Lit(1),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_unpaired_electrons(
        AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::UnpairedElectrons {
                old: UnpairedElectronsForm::default(),
                new: UnpairedElectronsForm::from((1_u8, 2_u8)),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_constraint(
        AromaticSystemDelta::ModifyConstraint {
            id: AromaticSystemId(0),
            old: None,
            new: Some(AromaticSystemConstraintForm::electron_count(6_i64)),
        },
        ReframeKind::Independent,
    )]
    fn test_aromatic_system_delta_reframe_kind(
        #[case] delta: AromaticSystemDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::fields_and_constraint(
        AromaticSystemForm::from_electrons(vec![1, 1, 1]).with_charge(0_i64).with_unpaired_electrons((2_u8, 3_u8)).with_constraint(AromaticSystemConstraintForm::electron_count(6_i64)),
        AromaticSystemUpdate {
            electrons: Some(ElectronCountsForm::Lit(vec![2, 2, 2])),
            charge: Some(NumForm::Undetermined),
            unpaired_electrons: UnpairedElectronsUpdate { count: None, multiplicity: Some(NumForm::Lit(1)) },
            constraints: AromaticSystemConstraintsForm::from(AromaticSystemConstraintForm::electron_count(NumForm::Undetermined)),
        },
        vec![
            AromaticSystemDelta::ModifyField {
                id: AromaticSystemId(7),
                change: AromaticSystemFieldChange::Electrons { old: ElectronCountsForm::Lit(vec![1, 1, 1]), new: ElectronCountsForm::Lit(vec![2, 2, 2]) },
            },
            AromaticSystemDelta::ModifyField {
                id: AromaticSystemId(7),
                change: AromaticSystemFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Undetermined },
            },
            AromaticSystemDelta::ModifyField {
                id: AromaticSystemId(7),
                change: AromaticSystemFieldChange::UnpairedElectrons { old: UnpairedElectronsForm::from((2_u8, 3_u8)), new: UnpairedElectronsForm::from((2_u8, 1_u8)) },
            },
            AromaticSystemDelta::ModifyConstraint {
                id: AromaticSystemId(7),
                old: Some(AromaticSystemConstraintForm::electron_count(6_i64)),
                new: None,
            },
        ],
    )]
    fn test_aromatic_system_delta_for_update(
        #[case] current: AromaticSystemForm,
        #[case] update: AromaticSystemUpdate,
        #[case] expected: Vec<AromaticSystemDelta>,
    ) {
        assert_eq!(AromaticSystemDelta::for_update(AromaticSystemId(7), &current, &update), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(AromaticSystemForm::from_electrons(vec![1, 1, 1]), AromaticSystemUpdate::default())]
    #[case::normalized_field(AromaticSystemForm::from_electrons(vec![1, 1, 1]).with_charge(1_i64), AromaticSystemUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(AromaticSystemForm::from_electrons(vec![1, 1, 1]), AromaticSystemUpdate { constraints: AromaticSystemConstraintsForm::from(AromaticSystemConstraintForm::electron_count(NumForm::Undetermined)), ..Default::default() })]
    fn test_aromatic_system_delta_for_update_identity(
        #[case] current: AromaticSystemForm,
        #[case] update: AromaticSystemUpdate,
    ) {
        assert_eq!(
            AromaticSystemDelta::for_update(AromaticSystemId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add(
        AromaticSystemDelta::Add {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(2), AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 2, 1]),
        },
        AromaticSystemDelta::Add {
            id: AromaticSystemId(4),
            atoms: vec![AtomId(7), AtomId(5), AtomId(2)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 2, 1]),
        },
    )]
    #[case::remove(
        AromaticSystemDelta::Remove {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(3), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
        },
        AromaticSystemDelta::Remove {
            id: AromaticSystemId(4),
            atoms: vec![AtomId(4), AtomId(2)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
        },
    )]
    #[case::modify_field(
        AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
        },
        AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(4),
            change: AromaticSystemFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
        },
    )]
    #[case::modify_constraint(
        AromaticSystemDelta::ModifyConstraint {
            id: AromaticSystemId(0),
            old: None,
            new: Some(AromaticSystemConstraintForm::electron_count(6_i64)),
        },
        AromaticSystemDelta::ModifyConstraint {
            id: AromaticSystemId(4),
            old: None,
            new: Some(AromaticSystemConstraintForm::electron_count(6_i64)),
        },
    )]
    fn test_aromatic_system_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: AromaticSystemDelta,
        #[case] expected: AromaticSystemDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(AromaticSystemDelta::ModifyField {
        id: AromaticSystemId(1),
        change: AromaticSystemFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
    })]
    #[case::unmapped_member(AromaticSystemDelta::Add {
        id: AromaticSystemId(0),
        atoms: vec![AtomId(0), AtomId(4)],
        attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
    })]
    fn test_aromatic_system_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: AromaticSystemDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every aromatic-system-delta reference")]
    fn test_aromatic_system_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = AromaticSystemDelta::Add {
            id: AromaticSystemId(1),
            atoms: vec![AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        MulticenterBondDelta::Add {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1, 2]),
        },
        ReframeKind::Positional,
    )]
    #[case::remove(
        MulticenterBondDelta::Remove {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(0), AtomId(1), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1, 2]),
        },
        ReframeKind::Positional,
    )]
    #[case::modify_electrons(
        MulticenterBondDelta::ModifyField {
            id: MulticenterBondId(0),
            change: MulticenterBondFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![1, 1, 2]),
                new: ElectronCountsForm::Lit(vec![1, 2, 2]),
            },
        },
        ReframeKind::Positional,
    )]
    #[case::modify_charge(
        MulticenterBondDelta::ModifyField {
            id: MulticenterBondId(0),
            change: MulticenterBondFieldChange::Charge {
                old: NumForm::Lit(0),
                new: NumForm::Lit(1),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_unpaired_electrons(
        MulticenterBondDelta::ModifyField {
            id: MulticenterBondId(0),
            change: MulticenterBondFieldChange::UnpairedElectrons {
                old: UnpairedElectronsForm::default(),
                new: UnpairedElectronsForm::from((1_u8, 2_u8)),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_constraint(
        MulticenterBondDelta::ModifyConstraint {
            id: MulticenterBondId(0),
            old: None,
            new: Some(MulticenterBondConstraintForm::electron_count(6_i64)),
        },
        ReframeKind::Independent,
    )]
    fn test_multicenter_bond_delta_reframe_kind(
        #[case] delta: MulticenterBondDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::fields_and_constraint(
        MulticenterBondForm::from_electrons(vec![1, 1, 1]).with_charge(0_i64).with_unpaired_electrons((2_u8, 3_u8)).with_constraint(MulticenterBondConstraintForm::electron_count(6_i64)),
        MulticenterBondUpdate {
            electrons: Some(ElectronCountsForm::Lit(vec![2, 2, 2])),
            charge: Some(NumForm::Undetermined),
            unpaired_electrons: UnpairedElectronsUpdate { count: None, multiplicity: Some(NumForm::Lit(1)) },
            constraints: MulticenterBondConstraintsForm::from(MulticenterBondConstraintForm::electron_count(NumForm::Undetermined)),
        },
        vec![
            MulticenterBondDelta::ModifyField {
                id: MulticenterBondId(7),
                change: MulticenterBondFieldChange::Electrons { old: ElectronCountsForm::Lit(vec![1, 1, 1]), new: ElectronCountsForm::Lit(vec![2, 2, 2]) },
            },
            MulticenterBondDelta::ModifyField {
                id: MulticenterBondId(7),
                change: MulticenterBondFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Undetermined },
            },
            MulticenterBondDelta::ModifyField {
                id: MulticenterBondId(7),
                change: MulticenterBondFieldChange::UnpairedElectrons { old: UnpairedElectronsForm::from((2_u8, 3_u8)), new: UnpairedElectronsForm::from((2_u8, 1_u8)) },
            },
            MulticenterBondDelta::ModifyConstraint {
                id: MulticenterBondId(7),
                old: Some(MulticenterBondConstraintForm::electron_count(6_i64)),
                new: None,
            },
        ],
    )]
    fn test_multicenter_bond_delta_for_update(
        #[case] current: MulticenterBondForm,
        #[case] update: MulticenterBondUpdate,
        #[case] expected: Vec<MulticenterBondDelta>,
    ) {
        assert_eq!(
            MulticenterBondDelta::for_update(MulticenterBondId(7), &current, &update),
            expected,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(MulticenterBondForm::from_electrons(vec![1, 1, 1]), MulticenterBondUpdate::default())]
    #[case::normalized_field(MulticenterBondForm::from_electrons(vec![1, 1, 1]).with_charge(1_i64), MulticenterBondUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(MulticenterBondForm::from_electrons(vec![1, 1, 1]), MulticenterBondUpdate { constraints: MulticenterBondConstraintsForm::from(MulticenterBondConstraintForm::electron_count(NumForm::Undetermined)), ..Default::default() })]
    fn test_multicenter_bond_delta_for_update_identity(
        #[case] current: MulticenterBondForm,
        #[case] update: MulticenterBondUpdate,
    ) {
        assert_eq!(
            MulticenterBondDelta::for_update(MulticenterBondId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add(
        MulticenterBondDelta::Add {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(1), AtomId(3), AtomId(0)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 0, 1]),
        },
        MulticenterBondDelta::Add {
            id: MulticenterBondId(3),
            atoms: vec![AtomId(2), AtomId(4), AtomId(5)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 0, 1]),
        },
    )]
    #[case::remove(
        MulticenterBondDelta::Remove {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(0), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
        },
        MulticenterBondDelta::Remove {
            id: MulticenterBondId(3),
            atoms: vec![AtomId(5), AtomId(7)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
        },
    )]
    #[case::modify_field(
        MulticenterBondDelta::ModifyField {
            id: MulticenterBondId(0),
            change: MulticenterBondFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(-1) },
        },
        MulticenterBondDelta::ModifyField {
            id: MulticenterBondId(3),
            change: MulticenterBondFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(-1) },
        },
    )]
    #[case::modify_constraint(
        MulticenterBondDelta::ModifyConstraint {
            id: MulticenterBondId(0),
            old: None,
            new: Some(MulticenterBondConstraintForm::electron_count(2_i64)),
        },
        MulticenterBondDelta::ModifyConstraint {
            id: MulticenterBondId(3),
            old: None,
            new: Some(MulticenterBondConstraintForm::electron_count(2_i64)),
        },
    )]
    fn test_multicenter_bond_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: MulticenterBondDelta,
        #[case] expected: MulticenterBondDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(MulticenterBondDelta::ModifyField {
        id: MulticenterBondId(1),
        change: MulticenterBondFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Lit(1) },
    })]
    #[case::unmapped_member(MulticenterBondDelta::Remove {
        id: MulticenterBondId(0),
        atoms: vec![AtomId(0), AtomId(4)],
        attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
    })]
    fn test_multicenter_bond_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: MulticenterBondDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every multicenter-bond-delta reference")]
    fn test_multicenter_bond_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = MulticenterBondDelta::Add {
            id: MulticenterBondId(1),
            atoms: vec![AtomId(0), AtomId(1)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
        ReframeKind::Positional,
    )]
    #[case::remove(
        NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
        ReframeKind::Positional,
    )]
    #[case::modify_kind(
        NoncovalentBondDelta::ModifyField {
            id: NoncovalentBondId(0),
            change: NoncovalentBondFieldChange::Kind {
                old: NoncovalentBondKindForm::Undetermined,
                new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
            },
        },
        ReframeKind::Independent,
    )]
    #[case::modify_constraint(
        NoncovalentBondDelta::ModifyConstraint {
            id: NoncovalentBondId(0),
            old: None,
            new: Some(NoncovalentBondConstraintForm::intramolecular(true)),
        },
        ReframeKind::Independent,
    )]
    fn test_noncovalent_bond_delta_reframe_kind(
        #[case] delta: NoncovalentBondDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::kind_and_constraint(
        NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond).with_constraint(NoncovalentBondConstraintForm::intramolecular(true)),
        NoncovalentBondUpdate {
            kind: Some(NoncovalentBondKindForm::Undetermined),
            constraints: NoncovalentBondConstraintsForm::from(NoncovalentBondConstraintForm::intramolecular(BooleanForm::Undetermined)),
        },
        vec![
            NoncovalentBondDelta::ModifyField {
                id: NoncovalentBondId(7),
                change: NoncovalentBondFieldChange::Kind { old: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond), new: NoncovalentBondKindForm::Undetermined },
            },
            NoncovalentBondDelta::ModifyConstraint {
                id: NoncovalentBondId(7),
                old: Some(NoncovalentBondConstraintForm::intramolecular(true)),
                new: None,
            },
        ],
    )]
    fn test_noncovalent_bond_delta_for_update(
        #[case] current: NoncovalentBondForm,
        #[case] update: NoncovalentBondUpdate,
        #[case] expected: Vec<NoncovalentBondDelta>,
    ) {
        assert_eq!(
            NoncovalentBondDelta::for_update(NoncovalentBondId(7), &current, &update),
            expected,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate::default())]
    #[case::same_kind(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate { kind: Some(NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond)), ..Default::default() })]
    #[case::absent_constraint_removal(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate { constraints: NoncovalentBondConstraintsForm::from(NoncovalentBondConstraintForm::intramolecular(BooleanForm::Undetermined)), ..Default::default() })]
    fn test_noncovalent_bond_delta_for_update_identity(
        #[case] current: NoncovalentBondForm,
        #[case] update: NoncovalentBondUpdate,
    ) {
        assert_eq!(
            NoncovalentBondDelta::for_update(NoncovalentBondId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add(
        NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0),
            atoms: [AtomId(2), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
        NoncovalentBondDelta::Add {
            id: NoncovalentBondId(2),
            atoms: [AtomId(7), AtomId(2)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
    )]
    #[case::remove(
        NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(3)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
        NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(2),
            atoms: [AtomId(5), AtomId(4)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        },
    )]
    #[case::modify_field(
        NoncovalentBondDelta::ModifyField {
            id: NoncovalentBondId(0),
            change: NoncovalentBondFieldChange::Kind {
                old: NoncovalentBondKindForm::Undetermined,
                new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
            },
        },
        NoncovalentBondDelta::ModifyField {
            id: NoncovalentBondId(2),
            change: NoncovalentBondFieldChange::Kind {
                old: NoncovalentBondKindForm::Undetermined,
                new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
            },
        },
    )]
    #[case::modify_constraint(
        NoncovalentBondDelta::ModifyConstraint {
            id: NoncovalentBondId(0),
            old: None,
            new: Some(NoncovalentBondConstraintForm::intramolecular(true)),
        },
        NoncovalentBondDelta::ModifyConstraint {
            id: NoncovalentBondId(2),
            old: None,
            new: Some(NoncovalentBondConstraintForm::intramolecular(true)),
        },
    )]
    fn test_noncovalent_bond_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: NoncovalentBondDelta,
        #[case] expected: NoncovalentBondDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(NoncovalentBondDelta::ModifyField {
        id: NoncovalentBondId(1),
        change: NoncovalentBondFieldChange::Kind {
            old: NoncovalentBondKindForm::Undetermined,
            new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
        },
    })]
    #[case::unmapped_first_atom(NoncovalentBondDelta::Add {
        id: NoncovalentBondId(0),
        atoms: [AtomId(4), AtomId(0)],
        attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
    })]
    #[case::unmapped_second_atom(NoncovalentBondDelta::Remove {
        id: NoncovalentBondId(0),
        atoms: [AtomId(0), AtomId(4)],
        attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
    })]
    fn test_noncovalent_bond_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: NoncovalentBondDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every noncovalent-bond-delta reference")]
    fn test_noncovalent_bond_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = NoncovalentBondDelta::Add {
            id: NoncovalentBondId(1),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        },
        ReframeKind::Relative,
    )]
    #[case::remove(
        StereoAtomDelta::Remove {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        },
        ReframeKind::Relative,
    )]
    #[case::modify_configuration(
        StereoAtomDelta::ModifyField {
            id: StereoAtomId(0),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        },
        ReframeKind::Relative,
    )]
    #[case::modify_stereogenicity(
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(0),
            kind: Some(StereoKind::Tetrahedral),
            old: None,
            new: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            ))),
        },
        ReframeKind::Independent,
    )]
    #[case::modify_topicity(
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(0),
            kind: Some(StereoKind::Tetrahedral),
            old: Some(StereoAtomConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(1)),
                relation: TopicityRelationForm::Lit(Topicity::Homotopic),
            })),
            new: None,
        },
        ReframeKind::Relative,
    )]
    fn test_stereo_atom_delta_reframe_kind(
        #[case] delta: StereoAtomDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rstest]
    #[case::add_remove(
        StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        },
        StereoAtomDelta::Remove {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }
    )]
    #[case::set_field(
        StereoAtomDelta::ModifyField {
            id: StereoAtomId(1),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        },
        StereoAtomDelta::ModifyField {
            id: StereoAtomId(1),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                new: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            },
        }
    )]
    #[case::set_constraint(
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(2),
            kind: Some(StereoKind::Tetrahedral),
            old: None,
            new: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        },
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(2),
            kind: Some(StereoKind::Tetrahedral),
            old: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
            new: None,
        }
    )]
    fn test_stereo_atom_delta_inverse(
        #[case] input: StereoAtomDelta,
        #[case] expected: StereoAtomDelta,
    ) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::configuration_and_constraint(
        StereoAtomForm { configuration: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))) },
        StereoAtomUpdate {
            configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::Tetrahedral, coset: Some(StereoCoset::Lit(1)) },
            constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        },
        vec![
            StereoAtomDelta::ModifyField {
                id: StereoAtomId(7),
                change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32) },
            },
            StereoAtomDelta::ModifyConstraint {
                id: StereoAtomId(7),
                kind: Some(StereoKind::Tetrahedral),
                old: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
                new: None,
            },
        ],
    )]
    #[case::clear_kind(
        StereoAtomForm { configuration: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))) },
        StereoAtomUpdate {
            configuration: StereoConfigurationUpdate::Undetermined,
            constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        },
        vec![StereoAtomDelta::ModifyField {
            id: StereoAtomId(7),
            change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::Undetermined },
        }],
    )]
    #[case::changed_kind(
        StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        StereoAtomUpdate {
            configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::Axial, coset: Some(StereoCoset::Lit(1)) },
            constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        },
        vec![
            StereoAtomDelta::ModifyField {
                id: StereoAtomId(7),
                change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Axial, 1_u32) },
            },
            StereoAtomDelta::ModifyConstraint {
                id: StereoAtomId(7), kind: Some(StereoKind::Axial), old: None,
                new: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
            },
        ],
    )]
    #[case::unchanged_kind(
        StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        StereoAtomUpdate {
            configuration: StereoConfigurationUpdate::Unchanged,
            constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        },
        vec![StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(7), kind: Some(StereoKind::Tetrahedral), old: None,
            new: Some(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        }],
    )]
    fn test_stereo_atom_delta_for_update(
        #[case] current: StereoAtomForm,
        #[case] update: StereoAtomUpdate,
        #[case] expected: Vec<StereoAtomDelta>,
    ) {
        assert_eq!(
            StereoAtomDelta::for_update(StereoAtomId(7), &current, &update),
            expected,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32), StereoAtomUpdate::default())]
    #[case::relative(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32), StereoAtomUpdate { configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::Tetrahedral, coset: None }, ..Default::default() })]
    #[case::absent_constraint_removal(StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32), StereoAtomUpdate { constraints: StereoAtomConstraintsForm::from(StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)), ..Default::default() })]
    fn test_stereo_atom_delta_for_update_identity(
        #[case] current: StereoAtomForm,
        #[case] update: StereoAtomUpdate,
    ) {
        assert_eq!(
            StereoAtomDelta::for_update(StereoAtomId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add_with_virtual_ligands(
        StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
        },
        StereoAtomDelta::Add {
            id: StereoAtomId(3),
            site: AtomId(5),
            ligands: vec![
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(5), StereoLigandKind::LonePair),
                StereoLigand::new(AtomId(5), StereoLigandKind::Virtual),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
        },
    )]
    #[case::remove(
        StereoAtomDelta::Remove {
            id: StereoAtomId(0),
            site: AtomId(1),
            ligands: vec![
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        },
        StereoAtomDelta::Remove {
            id: StereoAtomId(3),
            site: AtomId(2),
            ligands: vec![
                StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        },
    )]
    #[case::modify_field(
        StereoAtomDelta::ModifyField {
            id: StereoAtomId(0),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        },
        StereoAtomDelta::ModifyField {
            id: StereoAtomId(3),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        },
    )]
    #[case::modify_constraint(
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(0),
            kind: Some(StereoKind::Tetrahedral),
            old: None,
            new: Some(StereoAtomConstraintForm::Stereogenicity(
                StereogenicityForm::Lit(Stereogenicity::Stereogenic),
            )),
        },
        StereoAtomDelta::ModifyConstraint {
            id: StereoAtomId(3),
            kind: Some(StereoKind::Tetrahedral),
            old: None,
            new: Some(StereoAtomConstraintForm::Stereogenicity(
                StereogenicityForm::Lit(Stereogenicity::Stereogenic),
            )),
        },
    )]
    fn test_stereo_atom_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: StereoAtomDelta,
        #[case] expected: StereoAtomDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(StereoAtomDelta::ModifyField {
        id: StereoAtomId(1),
        change: StereoAtomFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        },
    })]
    #[case::unmapped_site(StereoAtomDelta::Add {
        id: StereoAtomId(0),
        site: AtomId(4),
        ligands: vec![StereoLigand::new(AtomId(0), StereoLigandKind::Atom)],
        attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
    })]
    #[case::unmapped_ligand(StereoAtomDelta::Remove {
        id: StereoAtomId(0),
        site: AtomId(0),
        ligands: vec![StereoLigand::new(AtomId(4), StereoLigandKind::Atom)],
        attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
    })]
    fn test_stereo_atom_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: StereoAtomDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every stereo-atom-delta reference")]
    fn test_stereo_atom_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = StereoAtomDelta::Add {
            id: StereoAtomId(1),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::add(
        StereoBondDelta::Add {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        },
        ReframeKind::Relative,
    )]
    #[case::remove(
        StereoBondDelta::Remove {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        },
        ReframeKind::Relative,
    )]
    #[case::modify_configuration(
        StereoBondDelta::ModifyField {
            id: StereoBondId(0),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
            },
        },
        ReframeKind::Relative,
    )]
    #[case::modify_stereogenicity(
        StereoBondDelta::ModifyConstraint {
            id: StereoBondId(0),
            kind: Some(StereoKind::CisTrans),
            old: None,
            new: Some(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            ))),
        },
        ReframeKind::Independent,
    )]
    #[case::modify_topicity(
        StereoBondDelta::ModifyConstraint {
            id: StereoBondId(0),
            kind: Some(StereoKind::CisTrans),
            old: Some(StereoBondConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(1)),
                relation: TopicityRelationForm::Lit(Topicity::Homotopic),
            })),
            new: None,
        },
        ReframeKind::Relative,
    )]
    fn test_stereo_bond_delta_reframe_kind(
        #[case] delta: StereoBondDelta,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(delta.reframe_kind(), expected);
    }

    #[rstest]
    #[case::add_remove(
        StereoBondDelta::Add {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        },
        StereoBondDelta::Remove {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }
    )]
    fn test_stereo_bond_delta_inverse(
        #[case] input: StereoBondDelta,
        #[case] expected: StereoBondDelta,
    ) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::configuration_and_constraint(
        StereoBondForm { configuration: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32), constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))) },
        StereoBondUpdate {
            configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::CisTrans, coset: Some(StereoCoset::Lit(1)) },
            constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        },
        vec![
            StereoBondDelta::ModifyField {
                id: StereoBondId(7),
                change: StereoBondFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::CisTrans, 1_u32) },
            },
            StereoBondDelta::ModifyConstraint {
                id: StereoBondId(7),
                kind: Some(StereoKind::CisTrans),
                old: Some(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
                new: None,
            },
        ],
    )]
    #[case::clear_kind(
        StereoBondForm { configuration: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32), constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))) },
        StereoBondUpdate {
            configuration: StereoConfigurationUpdate::Undetermined,
            constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        },
        vec![StereoBondDelta::ModifyField {
            id: StereoBondId(7),
            change: StereoBondFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32), new: StereoConfigurationForm::Undetermined },
        }],
    )]
    #[case::changed_kind(
        StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        StereoBondUpdate {
            configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::Axial, coset: Some(StereoCoset::Lit(1)) },
            constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        },
        vec![
            StereoBondDelta::ModifyField {
                id: StereoBondId(7),
                change: StereoBondFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Axial, 1_u32) },
            },
            StereoBondDelta::ModifyConstraint {
                id: StereoBondId(7), kind: Some(StereoKind::Axial), old: None,
                new: Some(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
            },
        ],
    )]
    #[case::unchanged_kind(
        StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        StereoBondUpdate {
            configuration: StereoConfigurationUpdate::Unchanged,
            constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        },
        vec![StereoBondDelta::ModifyConstraint {
            id: StereoBondId(7), kind: Some(StereoKind::CisTrans), old: None,
            new: Some(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        }],
    )]
    fn test_stereo_bond_delta_for_update(
        #[case] current: StereoBondForm,
        #[case] update: StereoBondUpdate,
        #[case] expected: Vec<StereoBondDelta>,
    ) {
        assert_eq!(
            StereoBondDelta::for_update(StereoBondId(7), &current, &update),
            expected,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(StereoBondForm::new(StereoKind::CisTrans, 1_u32), StereoBondUpdate::default())]
    #[case::relative(StereoBondForm::new(StereoKind::CisTrans, 1_u32), StereoBondUpdate { configuration: StereoConfigurationUpdate::Kinded { kind: StereoKind::CisTrans, coset: None }, ..Default::default() })]
    #[case::absent_constraint_removal(StereoBondForm::new(StereoKind::CisTrans, 1_u32), StereoBondUpdate { constraints: StereoBondConstraintsForm::from(StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)), ..Default::default() })]
    fn test_stereo_bond_delta_for_update_identity(
        #[case] current: StereoBondForm,
        #[case] update: StereoBondUpdate,
    ) {
        assert_eq!(
            StereoBondDelta::for_update(StereoBondId(0), &current, &update),
            Vec::new(),
        );
    }

    #[rstest]
    #[case::add_with_virtual_ligands(
        StereoBondDelta::Add {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
            ],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
        },
        StereoBondDelta::Add {
            id: StereoBondId(2),
            site: BondId(3),
            ligands: vec![
                StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::LonePair),
            ],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 1_u32),
        },
    )]
    #[case::remove(
        StereoBondDelta::Remove {
            id: StereoBondId(0),
            site: BondId(1),
            ligands: vec![
                StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(1), StereoLigandKind::Virtual),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            ],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        },
        StereoBondDelta::Remove {
            id: StereoBondId(2),
            site: BondId(6),
            ligands: vec![
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Virtual),
                StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        },
    )]
    #[case::modify_field(
        StereoBondDelta::ModifyField {
            id: StereoBondId(0),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
            },
        },
        StereoBondDelta::ModifyField {
            id: StereoBondId(2),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
            },
        },
    )]
    #[case::modify_constraint(
        StereoBondDelta::ModifyConstraint {
            id: StereoBondId(0),
            kind: None,
            old: None,
            new: Some(StereoBondConstraintForm::Stereogenicity(
                StereogenicityForm::Lit(Stereogenicity::Stereogenic),
            )),
        },
        StereoBondDelta::ModifyConstraint {
            id: StereoBondId(2),
            kind: None,
            old: None,
            new: Some(StereoBondConstraintForm::Stereogenicity(
                StereogenicityForm::Lit(Stereogenicity::Stereogenic),
            )),
        },
    )]
    fn test_stereo_bond_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: StereoBondDelta,
        #[case] expected: StereoBondDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::unmapped_id(StereoBondDelta::ModifyField {
        id: StereoBondId(1),
        change: StereoBondFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
        },
    })]
    #[case::unmapped_site(StereoBondDelta::Add {
        id: StereoBondId(0),
        site: BondId(2),
        ligands: vec![StereoLigand::new(AtomId(0), StereoLigandKind::Atom)],
        attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
    })]
    #[case::unmapped_ligand(StereoBondDelta::Remove {
        id: StereoBondId(0),
        site: BondId(0),
        ligands: vec![StereoLigand::new(AtomId(4), StereoLigandKind::Atom)],
        attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
    })]
    fn test_stereo_bond_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: StereoBondDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every stereo-bond-delta reference")]
    fn test_stereo_bond_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = StereoBondDelta::Add {
            id: StereoBondId(1),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(0), StereoLigandKind::Atom)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        }
        .map(&delta_correspondence);
    }

    #[rstest]
    fn test_stereo_atom_delta_diff() {
        assert_eq!(
            StereoAtomDelta::diff(
                StereoAtomId(0),
                &StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
                &StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
            ),
            vec![StereoAtomDelta::ModifyField {
                id: StereoAtomId(0),
                change: StereoAtomFieldChange::Configuration {
                    old: StereoConfigurationForm::Kinded(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(0)
                    ),
                    new: StereoConfigurationForm::Kinded(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(1)
                    ),
                },
            }],
        );
    }

    #[rstest]
    fn test_stereo_atom_delta_apply_field() {
        let mut attributes = StereoAtomForm::new(StereoKind::Tetrahedral, 0u32);
        StereoAtomDelta::apply_field(
            &mut attributes,
            StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                new: StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            },
        )
        .unwrap();
        assert_eq!(
            attributes,
            StereoAtomForm::new(StereoKind::Tetrahedral, 1u32)
        );
    }

    #[rstest]
    fn test_stereo_atom_delta_apply_field_error() {
        let mut attributes = StereoAtomForm::new(StereoKind::Tetrahedral, 1u32);
        assert_eq!(
            StereoAtomDelta::apply_field(
                &mut attributes,
                StereoAtomFieldChange::Configuration {
                    old: StereoConfigurationForm::Kinded(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(0)
                    ),
                    new: StereoConfigurationForm::Kinded(
                        StereoKind::Tetrahedral,
                        StereoCoset::Lit(1)
                    ),
                },
            ),
            Err(Contradiction),
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::configuration_chain(
        vec![
            StereoAtomDelta::ModifyField { id: StereoAtomId(0), change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32) } },
            StereoAtomDelta::ModifyField { id: StereoAtomId(0), change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32), new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32) } },
        ],
        vec![],
    )]
    #[case::addition(
        vec![
            StereoAtomDelta::Add {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
            },
            StereoAtomDelta::ModifyField { id: StereoAtomId(0), change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32) } },
        ],
        vec![StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            ],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
        }],
    )]
    #[case::removal(
        vec![
            StereoAtomDelta::ModifyField { id: StereoAtomId(0), change: StereoAtomFieldChange::Configuration { old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32), new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32) } },
            StereoAtomDelta::Remove {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
            },
        ],
        vec![StereoAtomDelta::Remove {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::Atom)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }],
    )]
    fn test_deltas_normalize_stereo_atom(
        #[case] input: Vec<StereoAtomDelta>,
        #[case] expected: Vec<StereoAtomDelta>,
    ) {
        let canon = Deltas::from_iter(input.into_iter().map(Delta::StereoAtom))
            .normalize()
            .unwrap();
        assert_eq!(
            canon,
            Deltas::from_iter(expected.into_iter().map(Delta::StereoAtom)),
        );
    }

    #[rstest]
    fn test_constraint_delta_inverse() {
        let constraint = Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(0),
        });
        assert_eq!(
            ConstraintDelta::Add(constraint.clone()).inverse(),
            ConstraintDelta::Remove(constraint.clone()),
        );
        assert_eq!(
            ConstraintDelta::Add(constraint.clone()).inverse().inverse(),
            ConstraintDelta::Add(constraint),
        );
    }

    #[rstest]
    #[case::add_atom_constraint(
        ConstraintDelta::Add(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
        ConstraintDelta::Add(Constraint::Atom(AtomId(5), AtomConstraintForm::valence(4)))
    )]
    #[case::remove_molecule_constraint(
        ConstraintDelta::Remove(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: Some(vec![AtomId(1), AtomId(2)]),
            sum: NumForm::Lit(0),
        })),
        ConstraintDelta::Remove(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: Some(vec![AtomId(2), AtomId(7)]),
            sum: NumForm::Lit(0),
        })),
    )]
    fn test_constraint_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: ConstraintDelta,
        #[case] expected: ConstraintDelta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::add_unmapped(ConstraintDelta::Add(Constraint::Atom(
        AtomId(4),
        AtomConstraintForm::valence(4),
    )))]
    #[case::remove_unmapped(ConstraintDelta::Remove(Constraint::Bond(
        BondId(2),
        BondConstraintForm::aromatic(true),
    )))]
    fn test_constraint_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: ConstraintDelta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every constraint-delta reference")]
    fn test_constraint_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = ConstraintDelta::Add(Constraint::Atom(AtomId(4), AtomConstraintForm::valence(4)))
            .map(&delta_correspondence);
    }

    #[rstest]
    #[case::atom(
        Delta::Atom(AtomDelta::Add { id: AtomId(0), attributes: AtomForm::from_element(Element::C) }),
        Delta::Atom(AtomDelta::Remove { id: AtomId(0), attributes: AtomForm::from_element(Element::C) })
    )]
    #[case::bond(
        Delta::Bond(BondDelta::Add {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::default(),
        }),
        Delta::Bond(BondDelta::Remove {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::default(),
        })
    )]
    fn test_delta_inverse(#[case] input: Delta, #[case] expected: Delta) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    #[case::atom(
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C),
        }),
        Delta::Atom(AtomDelta::Add {
            id: AtomId(5),
            attributes: AtomForm::from_element(Element::C),
        }),
    )]
    #[case::bond(
        Delta::Bond(BondDelta::Add {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }),
        Delta::Bond(BondDelta::Add {
            id: BondId(3),
            atoms: [AtomId(5), AtomId(2)],
            attributes: BondForm::from_order(1),
        }),
    )]
    #[case::dative_bond(
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0),
            donors: vec![AtomId(0)],
            acceptor: AtomId(1),
            attributes: DativeBondForm::from_order(1),
        }),
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(2),
            donors: vec![AtomId(5)],
            acceptor: AtomId(2),
            attributes: DativeBondForm::from_order(1),
        }),
    )]
    #[case::aromatic_system(
        Delta::AromaticSystem(AromaticSystemDelta::Add {
            id: AromaticSystemId(0),
            atoms: vec![AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
        }),
        Delta::AromaticSystem(AromaticSystemDelta::Add {
            id: AromaticSystemId(4),
            atoms: vec![AtomId(5), AtomId(2)],
            attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
        }),
    )]
    #[case::multicenter_bond(
        Delta::MulticenterBond(MulticenterBondDelta::Add {
            id: MulticenterBondId(0),
            atoms: vec![AtomId(0), AtomId(1)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
        }),
        Delta::MulticenterBond(MulticenterBondDelta::Add {
            id: MulticenterBondId(3),
            atoms: vec![AtomId(5), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![1, 1]),
        }),
    )]
    #[case::noncovalent_bond(
        Delta::NoncovalentBond(NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        }),
        Delta::NoncovalentBond(NoncovalentBondDelta::Add {
            id: NoncovalentBondId(2),
            atoms: [AtomId(5), AtomId(2)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        }),
    )]
    #[case::stereo_atom(
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0),
            site: AtomId(0),
            ligands: vec![StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        }),
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(3),
            site: AtomId(5),
            ligands: vec![StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen)],
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        }),
    )]
    #[case::stereo_bond(
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0),
            site: BondId(0),
            ligands: vec![StereoLigand::new(AtomId(1), StereoLigandKind::LonePair)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        }),
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(2),
            site: BondId(3),
            ligands: vec![StereoLigand::new(AtomId(2), StereoLigandKind::LonePair)],
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
        }),
    )]
    #[case::constraint(
        Delta::Constraint(ConstraintDelta::Add(Constraint::Atom(
            AtomId(0),
            AtomConstraintForm::valence(4),
        ))),
        Delta::Constraint(ConstraintDelta::Add(Constraint::Atom(
            AtomId(5),
            AtomConstraintForm::valence(4),
        )))
    )]
    fn test_delta_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: Delta,
        #[case] expected: Delta,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::atom(Delta::Atom(AtomDelta::Add {
        id: AtomId(4),
        attributes: AtomForm::from_element(Element::C),
    }))]
    #[case::stereo_bond(Delta::StereoBond(StereoBondDelta::Add {
        id: StereoBondId(0),
        site: BondId(2),
        ligands: vec![StereoLigand::new(AtomId(0), StereoLigandKind::Atom)],
        attributes: StereoBondForm::new(StereoKind::CisTrans, 0_u32),
    }))]
    #[case::constraint(Delta::Constraint(ConstraintDelta::Remove(Constraint::Atom(
        AtomId(4),
        AtomConstraintForm::valence(4),
    ))))]
    fn test_delta_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: Delta,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every delta reference")]
    fn test_delta_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = Delta::Atom(AtomDelta::Add {
            id: AtomId(4),
            attributes: AtomForm::from_element(Element::C),
        })
        .map(&delta_correspondence);
    }

    #[rstest]
    fn test_dative_bond_delta_reframe_by() {
        let action =
            DynPermutation::try_from([2, 0, 1].as_slice()).expect("test image is a permutation");
        let input = DativeBondDelta::Add {
            id: DativeBondId(4),
            donors: vec![AtomId(1), AtomId(2), AtomId(3)],
            acceptor: AtomId(9),
            attributes: DativeBondForm::from_order(2),
        };
        let expected = DativeBondDelta::Add {
            id: DativeBondId(4),
            donors: vec![AtomId(3), AtomId(1), AtomId(2)],
            acceptor: AtomId(9),
            attributes: DativeBondForm::from_order(2),
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_aromatic_system_delta_reframe_by() {
        let action =
            DynPermutation::try_from([2, 0, 1].as_slice()).expect("test image is a permutation");
        let input = AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(3),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![10, 20, 30]),
                new: ElectronCountsForm::Lit(vec![11, 21, 31]),
            },
        };
        let expected = AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(3),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![30, 10, 20]),
                new: ElectronCountsForm::Lit(vec![31, 11, 21]),
            },
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_multicenter_bond_delta_reframe_by() {
        let action =
            DynPermutation::try_from([2, 0, 1].as_slice()).expect("test image is a permutation");
        let input = MulticenterBondDelta::Remove {
            id: MulticenterBondId(2),
            atoms: vec![AtomId(1), AtomId(2), AtomId(3)],
            attributes: MulticenterBondForm::from_electrons(vec![2, 4, 6]),
        };
        let expected = MulticenterBondDelta::Remove {
            id: MulticenterBondId(2),
            atoms: vec![AtomId(3), AtomId(1), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![6, 2, 4]),
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_noncovalent_bond_delta_reframe_by() {
        let action =
            DynPermutation::try_from([1, 0].as_slice()).expect("test image is a permutation");
        let input = NoncovalentBondDelta::Add {
            id: NoncovalentBondId(5),
            atoms: [AtomId(1), AtomId(2)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        };
        let expected = NoncovalentBondDelta::Add {
            id: NoncovalentBondId(5),
            atoms: [AtomId(2), AtomId(1)],
            attributes: NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_noncovalent_bond_delta_reframe_by_error() {
        let action = DynPermutation::identity(3);
        let input = NoncovalentBondDelta::ModifyField {
            id: NoncovalentBondId(5),
            change: NoncovalentBondFieldChange::Kind {
                old: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
                new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HalogenBond),
            },
        };

        assert_eq!(input.reframe_by(&action), None);
    }

    #[rstest]
    fn test_stereo_atom_delta_reframe_by() {
        let action = Permutation::from_image(&[1, 0, 2, 3]);
        let input = StereoAtomDelta::Add {
            id: StereoAtomId(6),
            site: AtomId(0),
            ligands: [1, 2, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
        };
        let expected = StereoAtomDelta::Add {
            id: StereoAtomId(6),
            site: AtomId(0),
            ligands: [2, 1, 3, 4]
                .into_iter()
                .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                .collect(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1_u32),
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_stereo_bond_delta_reframe_by() {
        let action = Permutation::from_image(&[1, 0, 2, 3]);
        let input = StereoBondDelta::ModifyField {
            id: StereoBondId(7),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, 1_u32),
            },
        };
        let expected = StereoBondDelta::ModifyField {
            id: StereoBondId(7),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 1_u32),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32),
            },
        };

        assert_eq!(input.reframe_by(&action), Some(expected));
    }

    #[rstest]
    fn test_stereo_bond_delta_reframe_by_error() {
        let action = Permutation::from_image(&[1, 2, 0, 3]);
        let input = StereoBondDelta::ModifyConstraint {
            id: StereoBondId(7),
            kind: None,
            old: None,
            new: None,
        };

        assert_eq!(input.reframe_by(&action), None);
    }

    #[rstest]
    fn test_constraint_delta_reframe_by(overlays_frame_action: OverlaysFrameAction) {
        let input = ConstraintDelta::Add(Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                ],
            },
        ));
        let expected = ConstraintDelta::Add(Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                ],
            },
        ));

        assert_eq!(input.reframe_by(&overlays_frame_action), Some(expected));
    }

    #[rstest]
    fn test_delta_reframe_by(overlays_frame_action: OverlaysFrameAction) {
        let input = Delta::AromaticSystem(AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![10, 20, 30]),
                new: ElectronCountsForm::Lit(vec![11, 21, 31]),
            },
        });
        let expected = Delta::AromaticSystem(AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(0),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![30, 10, 20]),
                new: ElectronCountsForm::Lit(vec![31, 11, 21]),
            },
        });

        assert_eq!(input.reframe_by(&overlays_frame_action), Some(expected));
    }

    #[rstest]
    fn test_delta_reframe_by_error(overlays_frame_action: OverlaysFrameAction) {
        let input = Delta::AromaticSystem(AromaticSystemDelta::ModifyField {
            id: AromaticSystemId(1),
            change: AromaticSystemFieldChange::Electrons {
                old: ElectronCountsForm::Lit(vec![10, 20, 30]),
                new: ElectronCountsForm::Lit(vec![11, 21, 31]),
            },
        });

        assert_eq!(input.reframe_by(&overlays_frame_action), None);
    }

    fn charge_set(id: u32, old: i64, new: i64) -> Delta {
        Delta::Atom(AtomDelta::ModifyField {
            id: AtomId(id),
            change: AtomFieldChange::Charge {
                old: NumForm::Lit(old),
                new: NumForm::Lit(new),
            },
        })
    }

    #[rstest]
    fn test_deltas_into_iter() {
        let entries = vec![
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::Charge {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
            Delta::Bond(BondDelta::ModifyField {
                id: BondId(0),
                change: BondFieldChange::Order {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(2),
                },
            }),
        ];
        let deltas = Deltas::from_iter(entries.clone());

        assert_eq!(deltas.into_iter().collect::<Vec<_>>(), entries);
    }

    #[rstest]
    #[case::empty(Deltas::new(), Deltas::new())]
    #[case::preserves_order_and_duplicates(
        Deltas::from_iter([
            Delta::Bond(BondDelta::Add {
                id: BondId(0),
                atoms: [AtomId(2), AtomId(0)],
                attributes: BondForm::from_order(1),
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(1),
                change: AtomFieldChange::Charge {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(1),
                change: AtomFieldChange::Charge {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
            Delta::Constraint(ConstraintDelta::Remove(Constraint::Atom(
                AtomId(3),
                AtomConstraintForm::valence(4),
            ))),
        ]),
        Deltas::from_iter([
            Delta::Bond(BondDelta::Add {
                id: BondId(3),
                atoms: [AtomId(7), AtomId(5)],
                attributes: BondForm::from_order(1),
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(2),
                change: AtomFieldChange::Charge {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(2),
                change: AtomFieldChange::Charge {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
            Delta::Constraint(ConstraintDelta::Remove(Constraint::Atom(
                AtomId(4),
                AtomConstraintForm::valence(4),
            ))),
        ]),
    )]
    fn test_deltas_map(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: Deltas,
        #[case] expected: Deltas,
    ) {
        assert_eq!(
            input.clone().try_map(&delta_correspondence),
            Some(expected.clone()),
        );
        assert_eq!(input.map(&delta_correspondence), expected);
    }

    #[rstest]
    #[case::empty(Deltas::new())]
    #[case::mixed(Deltas::from_iter([
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C),
        }),
        Delta::Bond(BondDelta::Add {
            id: BondId(0),
            atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }),
    ]))]
    fn test_deltas_map_identity(
        identity_correspondence: MoleculeCorrespondence,
        #[case] input: Deltas,
    ) {
        assert_eq!(
            input.clone().try_map(&identity_correspondence),
            Some(input.clone()),
        );
        assert_eq!(input.clone().map(&identity_correspondence), input);
    }

    #[rstest]
    #[case::second_entry_unmapped(Deltas::from_iter([
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C),
        }),
        Delta::Atom(AtomDelta::Remove {
            id: AtomId(4),
            attributes: AtomForm::from_element(Element::O),
        }),
    ]))]
    fn test_deltas_try_map_error(
        delta_correspondence: MoleculeCorrespondence,
        #[case] input: Deltas,
    ) {
        assert_eq!(input.try_map(&delta_correspondence), None);
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every delta reference")]
    fn test_deltas_map_error(delta_correspondence: MoleculeCorrespondence) {
        let _ = Deltas::from_iter([
            Delta::Atom(AtomDelta::Add {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            }),
            Delta::Bond(BondDelta::ModifyField {
                id: BondId(2),
                change: BondFieldChange::Order {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(2),
                },
            }),
        ])
        .map(&delta_correspondence);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            DativeBondDelta::ModifyField {
                id: DativeBondId(0),
                change: DativeBondFieldChange::Order {
                    old: NumForm::lit_set([1]),
                    new: NumForm::Lit(2),
                },
            },
            DativeBondDelta::ModifyConstraint {
                id: DativeBondId(0),
                old: None,
                new: Some(DativeBondConstraintForm::ring_membership(
                    RingScope::Size(5),
                    1_i64,
                )),
            },
        ],
        DativeBondForm::from_order(2)
            .with_constraint(DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true)))
            .with_constraint(DativeBondConstraintForm::ring_membership(
                RingScope::Size(5),
                1_i64,
            )),
    )]
    fn test_apply_dative_bond_modification(
        mut dative_bond_attributes: DativeBondForm,
        #[case] modifications: Vec<DativeBondDelta>,
        #[case] expected: DativeBondForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_dative_bond_modification(&mut dative_bond_attributes, &modification),
                Ok(())
            );
        }
        assert_eq!(dative_bond_attributes, expected);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            AromaticSystemDelta::ModifyField {
                id: AromaticSystemId(0),
                change: AromaticSystemFieldChange::Electrons {
                    old: ElectronCountsForm::Lit(vec![1, 2, 0]),
                    new: ElectronCountsForm::Lit(vec![2, 2]),
                },
            },
            AromaticSystemDelta::ModifyConstraint {
                id: AromaticSystemId(0),
                old: Some(AromaticSystemConstraintForm::electron_count(3_i64)),
                new: Some(AromaticSystemConstraintForm::electron_count(4_i64)),
            },
        ],
        AromaticSystemForm::from_electrons(vec![2, 2])
            .with_charge(-1_i64)
            .with_unpaired_electrons((1_u8, 2_u8))
            .with_constraint(AromaticSystemConstraintForm::electron_count(4_i64)),
    )]
    fn test_apply_aromatic_system_modification(
        mut aromatic_system_attributes: AromaticSystemForm,
        #[case] modifications: Vec<AromaticSystemDelta>,
        #[case] expected: AromaticSystemForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_aromatic_system_modification(&mut aromatic_system_attributes, &modification),
                Ok(())
            );
        }
        assert_eq!(aromatic_system_attributes, expected);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            MulticenterBondDelta::ModifyField {
                id: MulticenterBondId(0),
                change: MulticenterBondFieldChange::Electrons {
                    old: ElectronCountsForm::Lit(vec![1, 0, 2]),
                    new: ElectronCountsForm::Lit(vec![2, 2]),
                },
            },
            MulticenterBondDelta::ModifyConstraint {
                id: MulticenterBondId(0),
                old: Some(MulticenterBondConstraintForm::electron_count(3_i64)),
                new: Some(MulticenterBondConstraintForm::electron_count(4_i64)),
            },
        ],
        MulticenterBondForm::from_electrons(vec![2, 2])
            .with_charge(1_i64)
            .with_unpaired_electrons((1_u8, 2_u8))
            .with_constraint(MulticenterBondConstraintForm::electron_count(4_i64)),
    )]
    fn test_apply_multicenter_bond_modification(
        mut multicenter_bond_attributes: MulticenterBondForm,
        #[case] modifications: Vec<MulticenterBondDelta>,
        #[case] expected: MulticenterBondForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_multicenter_bond_modification(
                    &mut multicenter_bond_attributes,
                    &modification
                ),
                Ok(())
            );
        }
        assert_eq!(multicenter_bond_attributes, expected);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            NoncovalentBondDelta::ModifyField {
                id: NoncovalentBondId(0),
                change: NoncovalentBondFieldChange::Kind {
                    old: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
                    new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::Ionic),
                },
            },
            NoncovalentBondDelta::ModifyConstraint {
                id: NoncovalentBondId(0),
                old: Some(NoncovalentBondConstraintForm::Intramolecular(
                    BooleanForm::Lit(true),
                )),
                new: Some(NoncovalentBondConstraintForm::Intramolecular(
                    BooleanForm::Lit(false),
                )),
            },
        ],
        NoncovalentBondForm::from_kind(NoncovalentBondKind::Ionic).with_constraint(
            NoncovalentBondConstraintForm::Intramolecular(BooleanForm::Lit(false)),
        ),
    )]
    fn test_apply_noncovalent_bond_modification(
        mut noncovalent_bond_attributes: NoncovalentBondForm,
        #[case] modifications: Vec<NoncovalentBondDelta>,
        #[case] expected: NoncovalentBondForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_noncovalent_bond_modification(
                    &mut noncovalent_bond_attributes,
                    &modification
                ),
                Ok(())
            );
        }
        assert_eq!(noncovalent_bond_attributes, expected);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            StereoAtomDelta::ModifyField {
                id: StereoAtomId(0),
                change: StereoAtomFieldChange::Configuration {
                    old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1_u32),
                    new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0_u32),
                },
            },
            StereoAtomDelta::ModifyConstraint {
                id: StereoAtomId(0),
                kind: Some(StereoKind::Tetrahedral),
                old: Some(StereoAtomConstraintForm::Stereogenicity(
                    StereogenicityForm::Lit(Stereogenicity::Stereogenic),
                )),
                new: None,
            },
        ],
        StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
    )]
    fn test_apply_stereo_atom_modification(
        mut stereo_atom_attributes: StereoAtomForm,
        #[case] modifications: Vec<StereoAtomDelta>,
        #[case] expected: StereoAtomForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_stereo_atom_modification(&mut stereo_atom_attributes, &modification),
                Ok(())
            );
        }
        assert_eq!(stereo_atom_attributes, expected);
    }

    #[rstest]
    #[case::fields_and_constraints(
        vec![
            StereoBondDelta::ModifyField {
                id: StereoBondId(0),
                change: StereoBondFieldChange::Configuration {
                    old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 1_u32),
                    new: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0_u32),
                },
            },
            StereoBondDelta::ModifyConstraint {
                id: StereoBondId(0),
                kind: Some(StereoKind::CisTrans),
                old: Some(StereoBondConstraintForm::Stereogenicity(
                    StereogenicityForm::Lit(Stereogenicity::Stereogenic),
                )),
                new: None,
            },
        ],
        StereoBondForm::new(StereoKind::CisTrans, 0_u32),
    )]
    fn test_apply_stereo_bond_modification(
        mut stereo_bond_attributes: StereoBondForm,
        #[case] modifications: Vec<StereoBondDelta>,
        #[case] expected: StereoBondForm,
    ) {
        for modification in modifications {
            assert_eq!(
                apply_stereo_bond_modification(&mut stereo_bond_attributes, &modification),
                Ok(())
            );
        }
        assert_eq!(stereo_bond_attributes, expected);
    }

    #[rstest]
    fn test_deltas_normalize_field_fusion() {
        let deltas = Deltas::from_iter([charge_set(0, 0, 1), charge_set(0, 1, 2)]);
        assert_eq!(
            deltas.normalize().unwrap(),
            Deltas::from_iter([charge_set(0, 0, 2)]),
        );
    }

    #[rstest]
    fn test_deltas_normalize_field_noop_dropped() {
        let deltas = Deltas::from_iter([charge_set(0, 0, 1), charge_set(0, 1, 0)]);
        assert_eq!(deltas.normalize().unwrap(), Deltas::new());
    }

    #[rstest]
    fn test_deltas_normalize_created_absorbs_field() {
        let deltas = Deltas::from_iter([
            Delta::Atom(AtomDelta::Add {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C).with_charge(NumForm::Lit(0)),
            }),
            charge_set(0, 0, 1),
        ]);
        assert_eq!(
            deltas.normalize().unwrap(),
            Deltas::from_iter([Delta::Atom(AtomDelta::Add {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1)),
            })]),
        );
    }

    #[rstest]
    fn test_deltas_normalize_created_then_removed_cancels() {
        let deltas = Deltas::from_iter([
            Delta::Atom(AtomDelta::Add {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            }),
            Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            }),
        ]);
        assert_eq!(deltas.normalize().unwrap(), Deltas::new());
    }

    #[rstest]
    #[case::atom_after_change(vec![
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C).with_charge(0),
        }),
        charge_set(0, 0, 1),
        Delta::Atom(AtomDelta::Remove {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C).with_charge(1),
        }),
    ])]
    #[case::atom_normalized_old_value(vec![
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1)),
        }),
        Delta::Atom(AtomDelta::Remove {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C).with_charge(NumForm::lit_set([1])),
        }),
    ])]
    #[case::bond_reversed(vec![
        Delta::Bond(BondDelta::Add {
            id: BondId(0), atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }),
        Delta::Bond(BondDelta::Remove {
            id: BondId(0), atoms: [AtomId(1), AtomId(0)],
            attributes: BondForm::from_order(1),
        }),
    ])]
    #[case::dative_reordered(vec![
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0), donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
        Delta::DativeBond(DativeBondDelta::Remove {
            id: DativeBondId(0), donors: vec![AtomId(1), AtomId(0)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
    ])]
    #[case::dative_after_change(vec![
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0), donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
        Delta::DativeBond(DativeBondDelta::ModifyField {
            id: DativeBondId(0),
            change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
        }),
        Delta::DativeBond(DativeBondDelta::Remove {
            id: DativeBondId(0), donors: vec![AtomId(1), AtomId(0)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(2),
        }),
    ])]
    #[case::aromatic_reordered(vec![
        Delta::AromaticSystem(AromaticSystemDelta::Add {
            id: AromaticSystemId(0), atoms: vec![AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![2, 4]),
        }),
        Delta::AromaticSystem(AromaticSystemDelta::Remove {
            id: AromaticSystemId(0), atoms: vec![AtomId(1), AtomId(0)],
            attributes: AromaticSystemForm::from_electrons(vec![4, 2]),
        }),
    ])]
    #[case::multicenter_reordered(vec![
        Delta::MulticenterBond(MulticenterBondDelta::Add {
            id: MulticenterBondId(0), atoms: vec![AtomId(0), AtomId(1)],
            attributes: MulticenterBondForm::from_electrons(vec![2, 4]),
        }),
        Delta::MulticenterBond(MulticenterBondDelta::Remove {
            id: MulticenterBondId(0), atoms: vec![AtomId(1), AtomId(0)],
            attributes: MulticenterBondForm::from_electrons(vec![4, 2]),
        }),
    ])]
    #[case::noncovalent_reversed(vec![
        Delta::NoncovalentBond(NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::default(),
        }),
        Delta::NoncovalentBond(NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(0), atoms: [AtomId(1), AtomId(0)],
            attributes: NoncovalentBondForm::default(),
        }),
    ])]
    #[case::stereo_atom_reordered(vec![
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
        Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
        }),
    ])]
    #[case::stereo_atom_after_change(vec![
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
        Delta::StereoAtom(StereoAtomDelta::ModifyField {
            id: StereoAtomId(0),
            change: StereoAtomFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 0u32),
                new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 1u32),
            },
        }),
        Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 1u32),
        }),
    ])]
    #[case::stereo_bond_reordered(vec![
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }),
        Delta::StereoBond(StereoBondDelta::Remove {
            id: StereoBondId(0), site: BondId(0),
            ligands: [2, 1, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 1u32),
        }),
    ])]
    #[case::stereo_bond_after_change(vec![
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }),
        Delta::StereoBond(StereoBondDelta::ModifyField {
            id: StereoBondId(0),
            change: StereoBondFieldChange::Configuration {
                old: StereoConfigurationForm::kinded(StereoKind::CisTrans, 0u32),
                new: StereoConfigurationForm::kinded(StereoKind::CisTrans, 1u32),
            },
        }),
        Delta::StereoBond(StereoBondDelta::Remove {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 1u32),
        }),
    ])]
    fn test_deltas_normalize(#[case] deltas: Vec<Delta>) {
        assert_eq!(Deltas::from_iter(deltas).normalize(), Ok(Deltas::new()));
    }

    #[rstest]
    #[case::atom_old_value(vec![
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0), attributes: AtomForm::from_element(Element::C),
        }),
        Delta::Atom(AtomDelta::Remove {
            id: AtomId(0), attributes: AtomForm::from_element(Element::N),
        }),
    ])]
    #[case::atom_after_change_old_value(vec![
        Delta::Atom(AtomDelta::Add {
            id: AtomId(0), attributes: AtomForm::from_element(Element::C).with_charge(0),
        }),
        charge_set(0, 0, 1),
        Delta::Atom(AtomDelta::Remove {
            id: AtomId(0), attributes: AtomForm::from_element(Element::C).with_charge(0),
        }),
    ])]
    #[case::bond_endpoints(vec![
        Delta::Bond(BondDelta::Add {
            id: BondId(0), atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }),
        Delta::Bond(BondDelta::Remove {
            id: BondId(0), atoms: [AtomId(0), AtomId(2)],
            attributes: BondForm::from_order(1),
        }),
    ])]
    #[case::bond_old_value(vec![
        Delta::Bond(BondDelta::Add {
            id: BondId(0), atoms: [AtomId(0), AtomId(1)],
            attributes: BondForm::from_order(1),
        }),
        Delta::Bond(BondDelta::Remove {
            id: BondId(0), atoms: [AtomId(1), AtomId(0)],
            attributes: BondForm::from_order(2),
        }),
    ])]
    #[case::dative_acceptor(vec![
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0), donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
        Delta::DativeBond(DativeBondDelta::Remove {
            id: DativeBondId(0), donors: vec![AtomId(1), AtomId(0)],
            acceptor: AtomId(3), attributes: DativeBondForm::from_order(1),
        }),
    ])]
    #[case::dative_donor(vec![
        Delta::DativeBond(DativeBondDelta::Add {
            id: DativeBondId(0), donors: vec![AtomId(0), AtomId(1)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
        Delta::DativeBond(DativeBondDelta::Remove {
            id: DativeBondId(0), donors: vec![AtomId(0), AtomId(3)],
            acceptor: AtomId(2), attributes: DativeBondForm::from_order(1),
        }),
    ])]
    #[case::aromatic_frame_value(vec![
        Delta::AromaticSystem(AromaticSystemDelta::Add {
            id: AromaticSystemId(0), atoms: vec![AtomId(0), AtomId(1)],
            attributes: AromaticSystemForm::from_electrons(vec![2, 4]),
        }),
        Delta::AromaticSystem(AromaticSystemDelta::Remove {
            id: AromaticSystemId(0), atoms: vec![AtomId(1), AtomId(0)],
            attributes: AromaticSystemForm::from_electrons(vec![2, 4]),
        }),
    ])]
    #[case::multicenter_participants(vec![
        Delta::MulticenterBond(MulticenterBondDelta::Add {
            id: MulticenterBondId(0), atoms: vec![AtomId(0), AtomId(1)],
            attributes: MulticenterBondForm::from_electrons(vec![2, 4]),
        }),
        Delta::MulticenterBond(MulticenterBondDelta::Remove {
            id: MulticenterBondId(0), atoms: vec![AtomId(0), AtomId(2)],
            attributes: MulticenterBondForm::from_electrons(vec![2, 4]),
        }),
    ])]
    #[case::noncovalent_participants(vec![
        Delta::NoncovalentBond(NoncovalentBondDelta::Add {
            id: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(1)],
            attributes: NoncovalentBondForm::default(),
        }),
        Delta::NoncovalentBond(NoncovalentBondDelta::Remove {
            id: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(2)],
            attributes: NoncovalentBondForm::default(),
        }),
    ])]
    #[case::stereo_atom_site(vec![
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
        Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0), site: AtomId(1),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
    ])]
    #[case::stereo_atom_ligands(vec![
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
        Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: [1, 2, 3, 5].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        }),
    ])]
    #[case::stereo_bond_site(vec![
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }),
        Delta::StereoBond(StereoBondDelta::Remove {
            id: StereoBondId(0), site: BondId(1),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }),
    ])]
    #[case::stereo_bond_old_value(vec![
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 0u32),
        }),
        Delta::StereoBond(StereoBondDelta::Remove {
            id: StereoBondId(0), site: BondId(0),
            ligands: [1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).to_vec(),
            attributes: StereoBondForm::new(StereoKind::CisTrans, 1u32),
        }),
    ])]
    #[case::stereo_atom_oversized_frame(vec![
        Delta::StereoAtom(StereoAtomDelta::Add {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: (1..=7).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect(),
            attributes: StereoAtomForm::default(),
        }),
        Delta::StereoAtom(StereoAtomDelta::Remove {
            id: StereoAtomId(0), site: AtomId(0),
            ligands: (1..=7).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect(),
            attributes: StereoAtomForm::default(),
        }),
    ])]
    #[case::stereo_bond_oversized_frame(vec![
        Delta::StereoBond(StereoBondDelta::Add {
            id: StereoBondId(0), site: BondId(0),
            ligands: (1..=7).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect(),
            attributes: StereoBondForm::default(),
        }),
        Delta::StereoBond(StereoBondDelta::Remove {
            id: StereoBondId(0), site: BondId(0),
            ligands: (1..=7).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect(),
            attributes: StereoBondForm::default(),
        }),
    ])]
    fn test_deltas_normalize_error(#[case] deltas: Vec<Delta>) {
        assert_eq!(Deltas::from_iter(deltas).normalize(), Err(Contradiction));
    }

    #[rstest]
    fn test_deltas_normalize_remove_subsumes_field() {
        // ModifyField then Remove must normalize to a Remove carrying the original value.
        let deltas = Deltas::from_iter([
            charge_set(0, 0, 1),
            Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C).with_charge(NumForm::Lit(1)),
            }),
        ]);
        assert_eq!(
            deltas.normalize().unwrap(),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C).with_charge(NumForm::Lit(0)),
            })]),
        );
    }

    #[rstest]
    fn test_deltas_normalize_constraint_chain() {
        let deltas = Deltas::from_iter([
            Delta::Atom(AtomDelta::ModifyConstraint {
                id: AtomId(0),
                old: None,
                new: Some(AtomConstraintForm::Valence(NumForm::Lit(4))),
            }),
            Delta::Atom(AtomDelta::ModifyConstraint {
                id: AtomId(0),
                old: Some(AtomConstraintForm::Valence(NumForm::Lit(4))),
                new: Some(AtomConstraintForm::Valence(NumForm::Lit(3))),
            }),
        ]);
        assert_eq!(
            deltas.normalize().unwrap(),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyConstraint {
                id: AtomId(0),
                old: None,
                new: Some(AtomConstraintForm::Valence(NumForm::Lit(3))),
            })]),
        );
    }

    #[rstest]
    fn test_deltas_normalize_order_independent() {
        let order_set = Delta::Bond(BondDelta::ModifyField {
            id: BondId(0),
            change: BondFieldChange::Order {
                old: NumForm::Lit(1),
                new: NumForm::Lit(2),
            },
        });
        let forward = Deltas::from_iter([charge_set(0, 0, 1), order_set.clone()]);
        let reverse = Deltas::from_iter([order_set, charge_set(0, 0, 1)]);
        assert_eq!(forward.normalize().unwrap(), reverse.normalize().unwrap());
    }

    #[rstest]
    fn test_deltas_normalize_idempotent() {
        let once = Deltas::from_iter([charge_set(0, 0, 1), charge_set(0, 1, 2)])
            .normalize()
            .unwrap();
        assert_eq!(once.clone().normalize().unwrap(), once);
    }

    #[rstest]
    fn test_deltas_normalize_dangling_bond_error() {
        let deltas = Deltas::from_iter([
            Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            }),
            Delta::Bond(BondDelta::Add {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::default(),
            }),
        ]);
        assert!(matches!(deltas.normalize(), Err(Contradiction)));
    }

    #[rstest]
    fn test_deltas_normalize_discontinuous_chain_error() {
        let deltas = Deltas::from_iter([charge_set(0, 0, 1), charge_set(0, 2, 3)]);
        assert!(matches!(deltas.normalize(), Err(Contradiction)));
    }

    #[rstest]
    #[case::add_remove(vec![
        Delta::Constraint(ConstraintDelta::Add(Constraint::Molecule(
            MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        ))),
        Delta::Constraint(ConstraintDelta::Remove(Constraint::Molecule(
            MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        ))),
    ])]
    #[case::duplicate_add_remove(vec![
        Delta::Constraint(ConstraintDelta::Add(Constraint::Molecule(
            MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        ))),
        Delta::Constraint(ConstraintDelta::Add(Constraint::Molecule(
            MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        ))),
        Delta::Constraint(ConstraintDelta::Remove(Constraint::Molecule(
            MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        ))),
    ])]
    fn test_deltas_normalize_molecule_constraint_identity(#[case] values: Vec<Delta>) {
        assert_eq!(
            Deltas::from_iter(values).normalize().unwrap(),
            Deltas::new()
        );
    }

    #[rstest]
    #[case::duplicate_add(
        ConstraintDelta::Add(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(0),
        })),
    )]
    #[case::duplicate_remove(
        ConstraintDelta::Remove(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(0),
        })),
    )]
    fn test_deltas_normalize_molecule_constraint_set(#[case] value: ConstraintDelta) {
        let deltas = Deltas::from_iter([
            Delta::Constraint(value.clone()),
            Delta::Constraint(value.clone()),
        ]);
        assert_eq!(
            deltas.normalize().unwrap(),
            Deltas::from_iter([Delta::Constraint(value)]),
        );
    }
}
