//! Edit vocabulary for molecule mutation.
//!
//! `Edit` carries requested changes; `Undo` carries the state captured when a
//! transaction executes them.
//!
//! Handles (`AtomHandle`, `BondHandle`, ...) are symbolic. `Id(n)` names entity
//! `n` in the host at application entry; `New(n)` names the `n`th same-kind
//! entity created in the same [`Edits`] sequence.

use std::collections::{BTreeSet, HashMap};
use std::slice::Iter;
use std::vec::IntoIter;

use thiserror::Error;

use super::aromatic::{AromaticSystemFieldKind, AromaticSystemForm, AromaticSystemUpdate};
use super::atom::{AtomFieldKind, AtomForm, AtomUpdate, ElementForm, IsotopeMassForm};
use super::bond::{BondFieldKind, BondForm, BondUpdate};
use super::compact::{MoleculeCompaction, UndoCompaction};
use super::constraint::{
    AromaticSystemConstraintForm, AromaticSystemConstraintKey, AtomConstraintForm,
    AtomConstraintKey, BondConstraintForm, BondConstraintKey, Constraint, DativeBondConstraintForm,
    DativeBondConstraintKey, MoleculeConstraint, MulticenterBondConstraintForm,
    MulticenterBondConstraintKey, NoncovalentBondConstraintForm, NoncovalentBondConstraintKey,
    RelationalConstraint, StereoAtomConstraintForm, StereoAtomConstraintKey,
    StereoBondConstraintForm, StereoBondConstraintKey,
};
use super::dative::{DativeBondFieldKind, DativeBondForm, DativeBondUpdate};
use super::electrons::ElectronCountsForm;
use super::entity::{Entity, EntityKind};
use super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::ligand::{StereoLigand, StereoLigandKind};
use super::multicenter::{MulticenterBondFieldKind, MulticenterBondForm, MulticenterBondUpdate};
use super::noncovalent::{
    NoncovalentBondFieldKind, NoncovalentBondForm, NoncovalentBondKindForm, NoncovalentBondUpdate,
};
use super::num::NumForm;
use super::spin::UnpairedElectronsForm;
use super::stereo::{
    StereoAtomFieldKind, StereoAtomForm, StereoAtomUpdate, StereoBondFieldKind, StereoBondForm,
    StereoBondUpdate, StereoConfigurationForm, StereoKind,
};
use super::traits::{Lattice, Normalize};

/// One stereo-atom removal in a batched `RemoveStereoAtoms`: id, site, ligand frame, recorded attributes.
pub type StereoAtomRemoval = (
    StereoAtomHandle,
    AtomHandle,
    Vec<(AtomHandle, StereoLigandKind)>,
    StereoAtomForm,
);
/// One stereo-bond removal in a batched `RemoveStereoBonds`: id, site (a bond), ligand frame, attributes.
pub type StereoBondRemoval = (
    StereoBondHandle,
    BondHandle,
    Vec<(AtomHandle, StereoLigandKind)>,
    StereoBondForm,
);

/// Handle to an atom within an edit batch: either an initial-host `AtomId` or a
/// same-kind creation ordinal in the enclosing [`Edits`] sequence.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum AtomHandle {
    Id(AtomId),
    New(usize),
}

/// Handle to a bond within an edit batch: either an initial-host `BondId` or a
/// same-kind creation ordinal in the enclosing [`Edits`] sequence.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum BondHandle {
    Id(BondId),
    New(usize),
}

/// Per-field old/new payload for an atom attribute mutation. Variant
/// discriminant identifies the field; `old` and `new` carry the typed values.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AtomFieldChange {
    Element {
        old: ElementForm,
        new: ElementForm,
    },
    IsotopeMass {
        old: IsotopeMassForm,
        new: IsotopeMassForm,
    },
    Charge {
        old: NumForm,
        new: NumForm,
    },
    ImplicitHydrogens {
        old: NumForm,
        new: NumForm,
    },
    LonePairs {
        old: NumForm,
        new: NumForm,
    },
    UnpairedElectrons {
        old: UnpairedElectronsForm,
        new: UnpairedElectronsForm,
    },
}

impl AtomFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> AtomFieldKind {
        match self {
            Self::Element { .. } => AtomFieldKind::Element,
            Self::IsotopeMass { .. } => AtomFieldKind::IsotopeMass,
            Self::Charge { .. } => AtomFieldKind::Charge,
            Self::ImplicitHydrogens { .. } => AtomFieldKind::ImplicitHydrogens,
            Self::LonePairs { .. } => AtomFieldKind::LonePairs,
            Self::UnpairedElectrons { .. } => AtomFieldKind::UnpairedElectrons,
        }
    }

    /// Swap `old` and `new` across all variants.
    pub fn inverse(self) -> Self {
        match self {
            Self::Element { old, new } => Self::Element { old: new, new: old },
            Self::IsotopeMass { old, new } => Self::IsotopeMass { old: new, new: old },
            Self::Charge { old, new } => Self::Charge { old: new, new: old },
            Self::ImplicitHydrogens { old, new } => Self::ImplicitHydrogens { old: new, new: old },
            Self::LonePairs { old, new } => Self::LonePairs { old: new, new: old },
            Self::UnpairedElectrons { old, new } => Self::UnpairedElectrons { old: new, new: old },
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BondFieldChange {
    Order {
        old: NumForm,
        new: NumForm,
    },
    Charge {
        old: NumForm,
        new: NumForm,
    },
    UnpairedElectrons {
        old: UnpairedElectronsForm,
        new: UnpairedElectronsForm,
    },
}

impl BondFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> BondFieldKind {
        match self {
            Self::Order { .. } => BondFieldKind::Order,
            Self::Charge { .. } => BondFieldKind::Charge,
            Self::UnpairedElectrons { .. } => BondFieldKind::UnpairedElectrons,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Order { old, new } => Self::Order { old: new, new: old },
            Self::Charge { old, new } => Self::Charge { old: new, new: old },
            Self::UnpairedElectrons { old, new } => Self::UnpairedElectrons { old: new, new: old },
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DativeBondFieldChange {
    Order { old: NumForm, new: NumForm },
}

impl DativeBondFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> DativeBondFieldKind {
        match self {
            Self::Order { .. } => DativeBondFieldKind::Order,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Order { old, new } => Self::Order { old: new, new: old },
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AromaticSystemFieldChange {
    Electrons {
        old: ElectronCountsForm,
        new: ElectronCountsForm,
    },
    Charge {
        old: NumForm,
        new: NumForm,
    },
    UnpairedElectrons {
        old: UnpairedElectronsForm,
        new: UnpairedElectronsForm,
    },
}

impl AromaticSystemFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> AromaticSystemFieldKind {
        match self {
            Self::Electrons { .. } => AromaticSystemFieldKind::Electrons,
            Self::Charge { .. } => AromaticSystemFieldKind::Charge,
            Self::UnpairedElectrons { .. } => AromaticSystemFieldKind::UnpairedElectrons,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Electrons { old, new } => Self::Electrons { old: new, new: old },
            Self::Charge { old, new } => Self::Charge { old: new, new: old },
            Self::UnpairedElectrons { old, new } => Self::UnpairedElectrons { old: new, new: old },
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MulticenterBondFieldChange {
    Electrons {
        old: ElectronCountsForm,
        new: ElectronCountsForm,
    },
    Charge {
        old: NumForm,
        new: NumForm,
    },
    UnpairedElectrons {
        old: UnpairedElectronsForm,
        new: UnpairedElectronsForm,
    },
}

impl MulticenterBondFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> MulticenterBondFieldKind {
        match self {
            Self::Electrons { .. } => MulticenterBondFieldKind::Electrons,
            Self::Charge { .. } => MulticenterBondFieldKind::Charge,
            Self::UnpairedElectrons { .. } => MulticenterBondFieldKind::UnpairedElectrons,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Electrons { old, new } => Self::Electrons { old: new, new: old },
            Self::Charge { old, new } => Self::Charge { old: new, new: old },
            Self::UnpairedElectrons { old, new } => Self::UnpairedElectrons { old: new, new: old },
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum NoncovalentBondFieldChange {
    Kind {
        old: NoncovalentBondKindForm,
        new: NoncovalentBondKindForm,
    },
}

impl NoncovalentBondFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> NoncovalentBondFieldKind {
        match self {
            Self::Kind { .. } => NoncovalentBondFieldKind::Kind,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Kind { old, new } => Self::Kind { old: new, new: old },
        }
    }
}

/// Per-field old/new payload for an absolute stereo-atom configuration mutation.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoAtomFieldChange {
    Configuration {
        old: StereoConfigurationForm,
        new: StereoConfigurationForm,
    },
}

impl StereoAtomFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> StereoAtomFieldKind {
        match self {
            Self::Configuration { .. } => StereoAtomFieldKind::Configuration,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Configuration { old, new } => Self::Configuration { old: new, new: old },
        }
    }
}

/// Per-field old/new payload for a stereo-bond mutation. Coset-only, for the
/// same reason as `StereoAtomFieldChange`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StereoBondFieldChange {
    Configuration {
        old: StereoConfigurationForm,
        new: StereoConfigurationForm,
    },
}

impl StereoBondFieldChange {
    /// The kind of the changed field.
    pub fn kind(&self) -> StereoBondFieldKind {
        match self {
            Self::Configuration { .. } => StereoBondFieldKind::Configuration,
        }
    }

    pub fn inverse(self) -> Self {
        match self {
            Self::Configuration { old, new } => Self::Configuration { old: new, new: old },
        }
    }
}

/// Single bond addition inside an `Edit::AddBonds` batch.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddBond {
    pub endpoints: [AtomHandle; 2],
    pub attributes: BondForm,
}

/// Aromatic-system addition whose handles are resolved when its [`Edit`] is applied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddAromaticSystem {
    pub atoms: Vec<AtomHandle>,
    pub attributes: AromaticSystemForm,
}

/// Multicenter-bond addition whose handles are resolved when its [`Edit`] is applied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddMulticenterBond {
    pub atoms: Vec<AtomHandle>,
    pub attributes: MulticenterBondForm,
}

/// Stereo-atom addition whose handles are resolved when its [`Edit`] is applied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddStereoAtom {
    pub site: AtomHandle,
    pub ligands: Vec<(AtomHandle, StereoLigandKind)>,
    pub attributes: StereoAtomForm,
}

/// Stereo-bond addition whose handles are resolved when its [`Edit`] is applied.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddStereoBond {
    pub site: BondHandle,
    pub ligands: Vec<(AtomHandle, StereoLigandKind)>,
    pub attributes: StereoBondForm,
}

/// One requested molecule mutation.
///
/// An edit is an imperative instruction, not an algebraic value. It refers to entities in the
/// host at application entry by `Id(n)`, and to entities created earlier in the same sequence
/// by `New(n)`.
///
/// `RemoveTopology` removes exactly the named atoms and bonds, rejecting retained references to
/// them before mutation. `RemoveTopologyCascading` also removes incident bonds and overlays whose
/// stored participants or sites disappear. This execution behavior does not define reaction
/// applicability. Concrete ids and compaction are only known during application, so an edit cannot
/// be inverted on its own. Transactional application records an [`Undo`] as effects are realized.
///
/// Edits have no normal form. Sorting or deduplicating a sequence would invalidate the `New(n)`
/// references that depend on its order.
///
/// Field and constraint batches apply their rows in order, including repeated
/// handles. Each row checks its handle and accepted old value before writing; constraint operands
/// must also match the batch key. Journaled failure restores completed rows before earlier edits
/// are rolled back. Journal-free failure retains completed rows.
///
/// # Semantic properties
///
/// A valid field or constraint batch has the same result and entity correspondence as its ordered
/// single-entry edits. Empty batches leave the molecule unchanged. Undo replays rows in reverse order
/// using the submitted, normalized-equal old values; when those equal the original raw values, rollback
/// restores the exact representation as well as normalized equality.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Edit {
    // Atoms / bonds
    AddAtoms {
        atoms: Vec<AtomForm>,
    },
    AddBonds {
        bonds: Vec<AddBond>,
    },
    /// Exact removal; application checks stored references before mutation.
    RemoveTopology {
        atoms: Vec<AtomHandle>,
        bonds: Vec<BondHandle>,
    },
    /// Remove topology together with incident bonds and dependent stored overlays.
    RemoveTopologyCascading {
        atoms: Vec<AtomHandle>,
        bonds: Vec<BondHandle>,
    },
    ModifyAtomField {
        id: AtomHandle,
        change: AtomFieldChange,
    },
    /// Ordered changes to atom element values.
    ModifyAtomElements {
        changes: Vec<(AtomHandle, ElementForm, ElementForm)>,
    },
    /// Ordered changes to atom isotope mass values.
    ModifyAtomIsotopeMasses {
        changes: Vec<(AtomHandle, IsotopeMassForm, IsotopeMassForm)>,
    },
    /// Ordered changes to atom charge values.
    ModifyAtomCharges {
        changes: Vec<(AtomHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to atom implicit hydrogens values.
    ModifyAtomImplicitHydrogens {
        changes: Vec<(AtomHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to atom lone pairs values.
    ModifyAtomLonePairs {
        changes: Vec<(AtomHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to atom unpaired electrons values.
    ModifyAtomUnpairedElectrons {
        changes: Vec<(AtomHandle, UnpairedElectronsForm, UnpairedElectronsForm)>,
    },
    /// Ordered changes to bond order values.
    ModifyBondOrders {
        changes: Vec<(BondHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to bond charge values.
    ModifyBondCharges {
        changes: Vec<(BondHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to bond unpaired electrons values.
    ModifyBondUnpairedElectrons {
        changes: Vec<(BondHandle, UnpairedElectronsForm, UnpairedElectronsForm)>,
    },
    ModifyBondField {
        id: BondHandle,
        change: BondFieldChange,
    },

    // Dative bonds
    AddDativeBond {
        donors: Vec<AtomHandle>,
        acceptor: AtomHandle,
        attributes: DativeBondForm,
    },
    RemoveDativeBonds {
        removes: Vec<(
            DativeBondHandle,
            Vec<AtomHandle>,
            AtomHandle,
            DativeBondForm,
        )>,
    },
    ReplaceDativeBondDonors {
        id: DativeBondHandle,
        old: Vec<AtomHandle>,
        new: Vec<AtomHandle>,
    },
    ReplaceDativeBondAcceptor {
        id: DativeBondHandle,
        old: AtomHandle,
        new: AtomHandle,
    },
    /// Ordered changes to dative bond order values.
    ModifyDativeBondOrders {
        changes: Vec<(DativeBondHandle, NumForm, NumForm)>,
    },
    ModifyDativeBondField {
        id: DativeBondHandle,
        change: DativeBondFieldChange,
    },

    // Aromatic systems
    AddAromaticSystem(Box<AddAromaticSystem>),
    RemoveAromaticSystems {
        removes: Vec<(AromaticSystemHandle, Vec<AtomHandle>, AromaticSystemForm)>,
    },
    ReplaceAromaticSystemAtoms {
        id: AromaticSystemHandle,
        old: Vec<AtomHandle>,
        new: Vec<AtomHandle>,
    },
    /// Ordered changes to aromatic system electrons values.
    ModifyAromaticSystemElectrons {
        changes: Vec<(AromaticSystemHandle, ElectronCountsForm, ElectronCountsForm)>,
    },
    /// Ordered changes to aromatic system charge values.
    ModifyAromaticSystemCharges {
        changes: Vec<(AromaticSystemHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to aromatic system unpaired electrons values.
    ModifyAromaticSystemUnpairedElectrons {
        changes: Vec<(
            AromaticSystemHandle,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    },
    ModifyAromaticSystemField {
        id: AromaticSystemHandle,
        change: AromaticSystemFieldChange,
    },

    // Multicenter bonds
    AddMulticenterBond(Box<AddMulticenterBond>),
    RemoveMulticenterBonds {
        removes: Vec<(MulticenterBondHandle, Vec<AtomHandle>, MulticenterBondForm)>,
    },
    ReplaceMulticenterBondAtoms {
        id: MulticenterBondHandle,
        old: Vec<AtomHandle>,
        new: Vec<AtomHandle>,
    },
    /// Ordered changes to multicenter bond electrons values.
    ModifyMulticenterBondElectrons {
        changes: Vec<(
            MulticenterBondHandle,
            ElectronCountsForm,
            ElectronCountsForm,
        )>,
    },
    /// Ordered changes to multicenter bond charge values.
    ModifyMulticenterBondCharges {
        changes: Vec<(MulticenterBondHandle, NumForm, NumForm)>,
    },
    /// Ordered changes to multicenter bond unpaired electrons values.
    ModifyMulticenterBondUnpairedElectrons {
        changes: Vec<(
            MulticenterBondHandle,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    },
    ModifyMulticenterBondField {
        id: MulticenterBondHandle,
        change: MulticenterBondFieldChange,
    },

    // Noncovalent bonds
    AddNoncovalentBond {
        atoms: [AtomHandle; 2],
        attributes: NoncovalentBondForm,
    },
    RemoveNoncovalentBonds {
        removes: Vec<(NoncovalentBondHandle, [AtomHandle; 2], NoncovalentBondForm)>,
    },
    ReplaceNoncovalentBondAtoms {
        id: NoncovalentBondHandle,
        old: [AtomHandle; 2],
        new: [AtomHandle; 2],
    },
    /// Ordered changes to noncovalent bond kind values.
    ModifyNoncovalentBondKinds {
        changes: Vec<(
            NoncovalentBondHandle,
            NoncovalentBondKindForm,
            NoncovalentBondKindForm,
        )>,
    },
    ModifyNoncovalentBondField {
        id: NoncovalentBondHandle,
        change: NoncovalentBondFieldChange,
    },

    // Stereo elements. `ligands` carry their atom as an `AtomHandle` (Id or
    // same-batch New) plus the ligand kind; `site` is the atom/bond the
    // element is sited on.
    AddStereoAtom(Box<AddStereoAtom>),
    RemoveStereoAtoms {
        removes: Vec<StereoAtomRemoval>,
    },
    ReplaceStereoAtomSite {
        id: StereoAtomHandle,
        old: AtomHandle,
        new: AtomHandle,
    },
    ReplaceStereoAtomLigands {
        id: StereoAtomHandle,
        old: Vec<(AtomHandle, StereoLigandKind)>,
        new: Vec<(AtomHandle, StereoLigandKind)>,
    },
    /// Ordered changes to stereo atom configurations.
    ModifyStereoAtomConfigurations {
        changes: Vec<(
            StereoAtomHandle,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    },
    ModifyStereoAtomField {
        id: StereoAtomHandle,
        change: StereoAtomFieldChange,
    },
    AddStereoBond(Box<AddStereoBond>),
    RemoveStereoBonds {
        removes: Vec<StereoBondRemoval>,
    },
    ReplaceStereoBondSite {
        id: StereoBondHandle,
        old: BondHandle,
        new: BondHandle,
    },
    ReplaceStereoBondLigands {
        id: StereoBondHandle,
        old: Vec<(AtomHandle, StereoLigandKind)>,
        new: Vec<(AtomHandle, StereoLigandKind)>,
    },
    /// Ordered changes to stereo bond configurations.
    ModifyStereoBondConfigurations {
        changes: Vec<(
            StereoBondHandle,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    },
    ModifyStereoBondField {
        id: StereoBondHandle,
        change: StereoBondFieldChange,
    },

    // Entity-inline constraints — keyed (one per `key()`), so a single modify
    // (old → new) covers add (old None), remove (new None), and replace.
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyAtomConstraints {
        key: AtomConstraintKey,
        changes: Vec<(
            AtomHandle,
            Option<AtomConstraintForm>,
            Option<AtomConstraintForm>,
        )>,
    },
    ModifyAtomConstraint {
        id: AtomHandle,
        old: Option<AtomConstraintForm>,
        new: Option<AtomConstraintForm>,
    },
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyBondConstraints {
        key: BondConstraintKey,
        changes: Vec<(
            BondHandle,
            Option<BondConstraintForm>,
            Option<BondConstraintForm>,
        )>,
    },
    ModifyBondConstraint {
        id: BondHandle,
        old: Option<BondConstraintForm>,
        new: Option<BondConstraintForm>,
    },
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyDativeBondConstraints {
        key: DativeBondConstraintKey,
        changes: Vec<(
            DativeBondHandle,
            Option<DativeBondConstraintForm>,
            Option<DativeBondConstraintForm>,
        )>,
    },
    ModifyDativeBondConstraint {
        id: DativeBondHandle,
        old: Option<DativeBondConstraintForm>,
        new: Option<DativeBondConstraintForm>,
    },
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyAromaticSystemConstraints {
        key: AromaticSystemConstraintKey,
        changes: Vec<(
            AromaticSystemHandle,
            Option<AromaticSystemConstraintForm>,
            Option<AromaticSystemConstraintForm>,
        )>,
    },
    ModifyAromaticSystemConstraint {
        id: AromaticSystemHandle,
        old: Option<AromaticSystemConstraintForm>,
        new: Option<AromaticSystemConstraintForm>,
    },
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyMulticenterBondConstraints {
        key: MulticenterBondConstraintKey,
        changes: Vec<(
            MulticenterBondHandle,
            Option<MulticenterBondConstraintForm>,
            Option<MulticenterBondConstraintForm>,
        )>,
    },
    ModifyMulticenterBondConstraint {
        id: MulticenterBondHandle,
        old: Option<MulticenterBondConstraintForm>,
        new: Option<MulticenterBondConstraintForm>,
    },
    /// Ordered constraint changes sharing one exact key.
    ///
    /// Application checks every present operand's key before writing that row.
    ModifyNoncovalentBondConstraints {
        key: NoncovalentBondConstraintKey,
        changes: Vec<(
            NoncovalentBondHandle,
            Option<NoncovalentBondConstraintForm>,
            Option<NoncovalentBondConstraintForm>,
        )>,
    },
    ModifyNoncovalentBondConstraint {
        id: NoncovalentBondHandle,
        old: Option<NoncovalentBondConstraintForm>,
        new: Option<NoncovalentBondConstraintForm>,
    },
    /// Ordered constraint changes sharing one kind context and exact key.
    ///
    /// Application checks handles, old values, and operand keys. The kind supplies
    /// DSL context without an additional host-kind check. None omits the whole batch on export.
    ModifyStereoAtomConstraints {
        kind: Option<StereoKind>,
        key: StereoAtomConstraintKey,
        changes: Vec<(
            StereoAtomHandle,
            Option<StereoAtomConstraintForm>,
            Option<StereoAtomConstraintForm>,
        )>,
    },
    ModifyStereoAtomConstraint {
        id: StereoAtomHandle,
        /// Geometry context for the constraint DSL; None omits this entire edit on export.
        kind: Option<StereoKind>,
        old: Option<StereoAtomConstraintForm>,
        new: Option<StereoAtomConstraintForm>,
    },
    /// Ordered constraint changes sharing one kind context and exact key.
    ///
    /// Application checks handles, old values, and operand keys. The kind supplies
    /// DSL context without an additional host-kind check. None omits the whole batch on export.
    ModifyStereoBondConstraints {
        kind: Option<StereoKind>,
        key: StereoBondConstraintKey,
        changes: Vec<(
            StereoBondHandle,
            Option<StereoBondConstraintForm>,
            Option<StereoBondConstraintForm>,
        )>,
    },
    ModifyStereoBondConstraint {
        id: StereoBondHandle,
        /// Geometry context for the constraint DSL; None omits this entire edit on export.
        kind: Option<StereoKind>,
        old: Option<StereoBondConstraintForm>,
        new: Option<StereoBondConstraintForm>,
    },

    // Molecule-list constraints — a true multiset, so add/remove by value
    // (remove takes the last matching entry; its position is captured for undo).
    AddMoleculeConstraint {
        constraint: Box<ConstraintEdit>,
    },
    RemoveMoleculeConstraint {
        constraint: Box<ConstraintEdit>,
    },
}

/// An ordered batch of molecule edits.
///
/// Order is semantic: later entries may refer to entities created by earlier entries. For every
/// entity kind, `Id(n)` names entity `n` in the host at this batch's application entry and
/// `New(n)` names the `n`th same-kind creation in this sequence. Creation ordinals are independent
/// between kinds, never reused, and are not changed by removals. Construction does not execute
/// edits or check their references against a molecule. Application resolves the handles against
/// one host and owns concrete ids, liveness, and compaction.
///
/// The public mutation surface is append-only. Mutable iteration, insertion, removal, reordering,
/// and concatenation are deliberately absent because they could invalidate issued `New(n)` handles.
/// The `update_*` methods derive entries from the supplied current form without simulating prior
/// edits. Raw `push` and `FromIterator` preserve supplied handles; they do not rebase separately
/// constructed batches.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Edits {
    edits: Vec<Edit>,
    created_atoms: usize,
    created_bonds: usize,
    created_dative_bonds: usize,
    created_aromatic_systems: usize,
    created_multicenter_bonds: usize,
    created_noncovalent_bonds: usize,
    created_stereo_atoms: usize,
    created_stereo_bonds: usize,
}

impl Edits {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn as_slice(&self) -> &[Edit] {
        &self.edits
    }

    pub fn is_empty(&self) -> bool {
        self.edits.is_empty()
    }

    pub fn len(&self) -> usize {
        self.edits.len()
    }

    pub fn iter(&self) -> Iter<'_, Edit> {
        self.edits.iter()
    }

    /// Append one raw entry and account for every entity it creates.
    pub fn push(&mut self, edit: Edit) {
        match &edit {
            Edit::AddAtoms { atoms } => self.created_atoms += atoms.len(),
            Edit::AddBonds { bonds } => self.created_bonds += bonds.len(),
            Edit::AddDativeBond { .. } => self.created_dative_bonds += 1,
            Edit::AddAromaticSystem(_) => self.created_aromatic_systems += 1,
            Edit::AddMulticenterBond(_) => self.created_multicenter_bonds += 1,
            Edit::AddNoncovalentBond { .. } => self.created_noncovalent_bonds += 1,
            Edit::AddStereoAtom(_) => self.created_stereo_atoms += 1,
            Edit::AddStereoBond(_) => self.created_stereo_bonds += 1,
            _ => {}
        }
        self.edits.push(edit);
    }

    pub fn add_atom(&mut self, attributes: AtomForm) -> AtomHandle {
        let handle = AtomHandle::New(self.created_atoms);
        self.push(Edit::AddAtoms {
            atoms: vec![attributes],
        });
        handle
    }

    pub fn add_atoms(&mut self, atoms: impl IntoIterator<Item = AtomForm>) -> Vec<AtomHandle> {
        let atoms: Vec<_> = atoms.into_iter().collect();
        let handles = (self.created_atoms..self.created_atoms + atoms.len())
            .map(AtomHandle::New)
            .collect();
        self.push(Edit::AddAtoms { atoms });
        handles
    }

    pub fn add_bond(
        &mut self,
        first: AtomHandle,
        second: AtomHandle,
        attributes: BondForm,
    ) -> BondHandle {
        let handle = BondHandle::New(self.created_bonds);
        self.push(Edit::AddBonds {
            bonds: vec![AddBond {
                endpoints: [first, second],
                attributes,
            }],
        });
        handle
    }

    pub fn add_bonds(&mut self, bonds: impl IntoIterator<Item = AddBond>) -> Vec<BondHandle> {
        let bonds: Vec<_> = bonds.into_iter().collect();
        let handles = (self.created_bonds..self.created_bonds + bonds.len())
            .map(BondHandle::New)
            .collect();
        self.push(Edit::AddBonds { bonds });
        handles
    }

    pub fn add_dative_bond(
        &mut self,
        donors: Vec<AtomHandle>,
        acceptor: AtomHandle,
        attributes: DativeBondForm,
    ) -> DativeBondHandle {
        let handle = DativeBondHandle::New(self.created_dative_bonds);
        self.push(Edit::AddDativeBond {
            donors,
            acceptor,
            attributes,
        });
        handle
    }

    pub fn add_dative_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = (Vec<AtomHandle>, AtomHandle, DativeBondForm)>,
    ) -> Vec<DativeBondHandle> {
        bonds
            .into_iter()
            .map(|(donors, acceptor, attributes)| {
                self.add_dative_bond(donors, acceptor, attributes)
            })
            .collect()
    }

    pub fn add_aromatic_system(
        &mut self,
        atoms: Vec<AtomHandle>,
        attributes: AromaticSystemForm,
    ) -> AromaticSystemHandle {
        let handle = AromaticSystemHandle::New(self.created_aromatic_systems);
        self.push(Edit::AddAromaticSystem(Box::new(AddAromaticSystem {
            atoms,
            attributes,
        })));
        handle
    }

    pub fn add_aromatic_systems(
        &mut self,
        systems: impl IntoIterator<Item = (Vec<AtomHandle>, AromaticSystemForm)>,
    ) -> Vec<AromaticSystemHandle> {
        systems
            .into_iter()
            .map(|(atoms, attributes)| self.add_aromatic_system(atoms, attributes))
            .collect()
    }

    pub fn add_multicenter_bond(
        &mut self,
        atoms: Vec<AtomHandle>,
        attributes: MulticenterBondForm,
    ) -> MulticenterBondHandle {
        let handle = MulticenterBondHandle::New(self.created_multicenter_bonds);
        self.push(Edit::AddMulticenterBond(Box::new(AddMulticenterBond {
            atoms,
            attributes,
        })));
        handle
    }

    pub fn add_multicenter_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = (Vec<AtomHandle>, MulticenterBondForm)>,
    ) -> Vec<MulticenterBondHandle> {
        bonds
            .into_iter()
            .map(|(atoms, attributes)| self.add_multicenter_bond(atoms, attributes))
            .collect()
    }

    pub fn add_noncovalent_bond(
        &mut self,
        atoms: [AtomHandle; 2],
        attributes: NoncovalentBondForm,
    ) -> NoncovalentBondHandle {
        let handle = NoncovalentBondHandle::New(self.created_noncovalent_bonds);
        self.push(Edit::AddNoncovalentBond { atoms, attributes });
        handle
    }

    pub fn add_noncovalent_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = ([AtomHandle; 2], NoncovalentBondForm)>,
    ) -> Vec<NoncovalentBondHandle> {
        bonds
            .into_iter()
            .map(|(atoms, attributes)| self.add_noncovalent_bond(atoms, attributes))
            .collect()
    }

    pub fn add_stereo_atom(
        &mut self,
        site: AtomHandle,
        ligands: Vec<(AtomHandle, StereoLigandKind)>,
        attributes: StereoAtomForm,
    ) -> StereoAtomHandle {
        let handle = StereoAtomHandle::New(self.created_stereo_atoms);
        self.push(Edit::AddStereoAtom(Box::new(AddStereoAtom {
            site,
            ligands,
            attributes,
        })));
        handle
    }

    pub fn add_stereo_atoms(
        &mut self,
        atoms: impl IntoIterator<
            Item = (
                AtomHandle,
                Vec<(AtomHandle, StereoLigandKind)>,
                StereoAtomForm,
            ),
        >,
    ) -> Vec<StereoAtomHandle> {
        atoms
            .into_iter()
            .map(|(site, ligands, attributes)| self.add_stereo_atom(site, ligands, attributes))
            .collect()
    }

    pub fn add_stereo_bond(
        &mut self,
        site: BondHandle,
        ligands: Vec<(AtomHandle, StereoLigandKind)>,
        attributes: StereoBondForm,
    ) -> StereoBondHandle {
        let handle = StereoBondHandle::New(self.created_stereo_bonds);
        self.push(Edit::AddStereoBond(Box::new(AddStereoBond {
            site,
            ligands,
            attributes,
        })));
        handle
    }

    pub fn add_stereo_bonds(
        &mut self,
        bonds: impl IntoIterator<
            Item = (
                BondHandle,
                Vec<(AtomHandle, StereoLigandKind)>,
                StereoBondForm,
            ),
        >,
    ) -> Vec<StereoBondHandle> {
        bonds
            .into_iter()
            .map(|(site, ligands, attributes)| self.add_stereo_bond(site, ligands, attributes))
            .collect()
    }

    pub fn remove_atom(&mut self, id: AtomHandle) {
        self.remove_topology(vec![id], Vec::new());
    }

    pub fn remove_bond(&mut self, id: BondHandle) {
        self.remove_topology(Vec::new(), vec![id]);
    }

    pub fn remove_topology(&mut self, atoms: Vec<AtomHandle>, bonds: Vec<BondHandle>) {
        self.push(Edit::RemoveTopology { atoms, bonds });
    }

    pub fn remove_topology_cascading(&mut self, atoms: Vec<AtomHandle>, bonds: Vec<BondHandle>) {
        self.push(Edit::RemoveTopologyCascading { atoms, bonds });
    }

    pub fn remove_dative_bonds(
        &mut self,
        removes: Vec<(
            DativeBondHandle,
            Vec<AtomHandle>,
            AtomHandle,
            DativeBondForm,
        )>,
    ) {
        self.push(Edit::RemoveDativeBonds { removes });
    }

    pub fn remove_aromatic_systems(
        &mut self,
        removes: Vec<(AromaticSystemHandle, Vec<AtomHandle>, AromaticSystemForm)>,
    ) {
        self.push(Edit::RemoveAromaticSystems { removes });
    }

    pub fn remove_multicenter_bonds(
        &mut self,
        removes: Vec<(MulticenterBondHandle, Vec<AtomHandle>, MulticenterBondForm)>,
    ) {
        self.push(Edit::RemoveMulticenterBonds { removes });
    }

    pub fn remove_noncovalent_bonds(
        &mut self,
        removes: Vec<(NoncovalentBondHandle, [AtomHandle; 2], NoncovalentBondForm)>,
    ) {
        self.push(Edit::RemoveNoncovalentBonds { removes });
    }

    pub fn remove_stereo_atoms(&mut self, removes: Vec<StereoAtomRemoval>) {
        self.push(Edit::RemoveStereoAtoms { removes });
    }

    pub fn remove_stereo_bonds(&mut self, removes: Vec<StereoBondRemoval>) {
        self.push(Edit::RemoveStereoBonds { removes });
    }

    pub fn add_molecule_constraint(&mut self, constraint: ConstraintEdit) {
        self.push(Edit::AddMoleculeConstraint {
            constraint: Box::new(constraint),
        });
    }

    pub fn remove_molecule_constraint(&mut self, constraint: ConstraintEdit) {
        self.push(Edit::RemoveMoleculeConstraint {
            constraint: Box::new(constraint),
        });
    }
}

impl FromIterator<Edit> for Edits {
    fn from_iter<I: IntoIterator<Item = Edit>>(iter: I) -> Self {
        let mut edits = Self::new();
        for edit in iter {
            edits.push(edit);
        }
        edits
    }
}

impl IntoIterator for Edits {
    type Item = Edit;
    type IntoIter = IntoIter<Edit>;

    fn into_iter(self) -> Self::IntoIter {
        self.edits.into_iter()
    }
}

impl Edits {
    /// Append an ordered batch of atom element changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_elements(&mut self, changes: Vec<(AtomHandle, ElementForm, ElementForm)>) {
        self.push(Edit::ModifyAtomElements { changes });
    }

    /// Append an ordered batch of atom isotope mass changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_isotope_masses(
        &mut self,
        changes: Vec<(AtomHandle, IsotopeMassForm, IsotopeMassForm)>,
    ) {
        self.push(Edit::ModifyAtomIsotopeMasses { changes });
    }

    /// Append an ordered batch of atom charge changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_charges(&mut self, changes: Vec<(AtomHandle, NumForm, NumForm)>) {
        self.push(Edit::ModifyAtomCharges { changes });
    }

    /// Append an ordered batch of atom implicit hydrogens changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_implicit_hydrogens(&mut self, changes: Vec<(AtomHandle, NumForm, NumForm)>) {
        self.push(Edit::ModifyAtomImplicitHydrogens { changes });
    }

    /// Append an ordered batch of atom lone pairs changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_lone_pairs(&mut self, changes: Vec<(AtomHandle, NumForm, NumForm)>) {
        self.push(Edit::ModifyAtomLonePairs { changes });
    }

    /// Append an ordered batch of atom unpaired electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_atom_unpaired_electrons(
        &mut self,
        changes: Vec<(AtomHandle, UnpairedElectronsForm, UnpairedElectronsForm)>,
    ) {
        self.push(Edit::ModifyAtomUnpairedElectrons { changes });
    }

    /// Append ordered atom constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_atom_constraints(
        &mut self,
        key: AtomConstraintKey,
        changes: Vec<(
            AtomHandle,
            Option<AtomConstraintForm>,
            Option<AtomConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyAtomConstraints { key, changes });
    }

    /// Append an ordered batch of bond order changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_bond_orders(&mut self, changes: Vec<(BondHandle, NumForm, NumForm)>) {
        self.push(Edit::ModifyBondOrders { changes });
    }

    /// Append an ordered batch of bond charge changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_bond_charges(&mut self, changes: Vec<(BondHandle, NumForm, NumForm)>) {
        self.push(Edit::ModifyBondCharges { changes });
    }

    /// Append an ordered batch of bond unpaired electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_bond_unpaired_electrons(
        &mut self,
        changes: Vec<(BondHandle, UnpairedElectronsForm, UnpairedElectronsForm)>,
    ) {
        self.push(Edit::ModifyBondUnpairedElectrons { changes });
    }

    /// Append ordered bond constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_bond_constraints(
        &mut self,
        key: BondConstraintKey,
        changes: Vec<(
            BondHandle,
            Option<BondConstraintForm>,
            Option<BondConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyBondConstraints { key, changes });
    }

    /// Append an ordered batch of dative bond order changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_dative_bond_orders(
        &mut self,
        changes: Vec<(DativeBondHandle, NumForm, NumForm)>,
    ) {
        self.push(Edit::ModifyDativeBondOrders { changes });
    }

    /// Append ordered dative bond constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_dative_bond_constraints(
        &mut self,
        key: DativeBondConstraintKey,
        changes: Vec<(
            DativeBondHandle,
            Option<DativeBondConstraintForm>,
            Option<DativeBondConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyDativeBondConstraints { key, changes });
    }

    /// Append an ordered batch of aromatic system electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_aromatic_system_electrons(
        &mut self,
        changes: Vec<(AromaticSystemHandle, ElectronCountsForm, ElectronCountsForm)>,
    ) {
        self.push(Edit::ModifyAromaticSystemElectrons { changes });
    }

    /// Append an ordered batch of aromatic system charge changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_aromatic_system_charges(
        &mut self,
        changes: Vec<(AromaticSystemHandle, NumForm, NumForm)>,
    ) {
        self.push(Edit::ModifyAromaticSystemCharges { changes });
    }

    /// Append an ordered batch of aromatic system unpaired electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_aromatic_system_unpaired_electrons(
        &mut self,
        changes: Vec<(
            AromaticSystemHandle,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    ) {
        self.push(Edit::ModifyAromaticSystemUnpairedElectrons { changes });
    }

    /// Append ordered aromatic system constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_aromatic_system_constraints(
        &mut self,
        key: AromaticSystemConstraintKey,
        changes: Vec<(
            AromaticSystemHandle,
            Option<AromaticSystemConstraintForm>,
            Option<AromaticSystemConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyAromaticSystemConstraints { key, changes });
    }

    /// Append an ordered batch of multicenter bond electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_multicenter_bond_electrons(
        &mut self,
        changes: Vec<(
            MulticenterBondHandle,
            ElectronCountsForm,
            ElectronCountsForm,
        )>,
    ) {
        self.push(Edit::ModifyMulticenterBondElectrons { changes });
    }

    /// Append an ordered batch of multicenter bond charge changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_multicenter_bond_charges(
        &mut self,
        changes: Vec<(MulticenterBondHandle, NumForm, NumForm)>,
    ) {
        self.push(Edit::ModifyMulticenterBondCharges { changes });
    }

    /// Append an ordered batch of multicenter bond unpaired electrons changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_multicenter_bond_unpaired_electrons(
        &mut self,
        changes: Vec<(
            MulticenterBondHandle,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    ) {
        self.push(Edit::ModifyMulticenterBondUnpairedElectrons { changes });
    }

    /// Append ordered multicenter bond constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_multicenter_bond_constraints(
        &mut self,
        key: MulticenterBondConstraintKey,
        changes: Vec<(
            MulticenterBondHandle,
            Option<MulticenterBondConstraintForm>,
            Option<MulticenterBondConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyMulticenterBondConstraints { key, changes });
    }

    /// Append an ordered batch of noncovalent bond kind changes.
    ///
    /// Rows, including an empty batch, are retained without checking the host.
    pub fn modify_noncovalent_bond_kinds(
        &mut self,
        changes: Vec<(
            NoncovalentBondHandle,
            NoncovalentBondKindForm,
            NoncovalentBondKindForm,
        )>,
    ) {
        self.push(Edit::ModifyNoncovalentBondKinds { changes });
    }

    /// Append ordered noncovalent bond constraint changes under one exact key.
    ///
    /// Application checks handles, old values, and operand keys. Construction
    /// preserves all rows, including an empty batch and repeated handles.
    pub fn modify_noncovalent_bond_constraints(
        &mut self,
        key: NoncovalentBondConstraintKey,
        changes: Vec<(
            NoncovalentBondHandle,
            Option<NoncovalentBondConstraintForm>,
            Option<NoncovalentBondConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyNoncovalentBondConstraints { key, changes });
    }

    /// Append ordered stereo atom configuration changes without checking the host.
    ///
    /// Rows, including an empty batch and repeated handles, are retained in order.
    pub fn modify_stereo_atom_configurations(
        &mut self,
        changes: Vec<(
            StereoAtomHandle,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    ) {
        self.push(Edit::ModifyStereoAtomConfigurations { changes });
    }

    /// Append stereo atom constraint changes under one kind context and exact key.
    ///
    /// Construction retains all rows. Application checks handles, old values, and operand
    /// keys without checking the supplied kind against the host. A missing kind retains
    /// raw payloads in Rust but omits the whole batch during DSL export.
    pub fn modify_stereo_atom_constraints(
        &mut self,
        kind: Option<StereoKind>,
        key: StereoAtomConstraintKey,
        changes: Vec<(
            StereoAtomHandle,
            Option<StereoAtomConstraintForm>,
            Option<StereoAtomConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyStereoAtomConstraints { kind, key, changes });
    }

    /// Append ordered stereo bond configuration changes without checking the host.
    ///
    /// Rows, including an empty batch and repeated handles, are retained in order.
    pub fn modify_stereo_bond_configurations(
        &mut self,
        changes: Vec<(
            StereoBondHandle,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    ) {
        self.push(Edit::ModifyStereoBondConfigurations { changes });
    }

    /// Append stereo bond constraint changes under one kind context and exact key.
    ///
    /// Construction retains all rows. Application checks handles, old values, and operand
    /// keys without checking the supplied kind against the host. A missing kind retains
    /// raw payloads in Rust but omits the whole batch during DSL export.
    pub fn modify_stereo_bond_constraints(
        &mut self,
        kind: Option<StereoKind>,
        key: StereoBondConstraintKey,
        changes: Vec<(
            StereoBondHandle,
            Option<StereoBondConstraintForm>,
            Option<StereoBondConstraintForm>,
        )>,
    ) {
        self.push(Edit::ModifyStereoBondConstraints { kind, key, changes });
    }

    /// Project an atom update into checked host-relative edits.
    pub fn update_atom(&mut self, id: AtomHandle, current: &AtomForm, update: &AtomUpdate) {
        if let Some(new) = &update.element {
            if !current.element.normalized_eq(new) {
                self.push(Edit::ModifyAtomField {
                    id: id.clone(),
                    change: AtomFieldChange::Element {
                        old: current.element.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.isotope_mass {
            if !current.isotope_mass.normalized_eq(new) {
                self.push(Edit::ModifyAtomField {
                    id: id.clone(),
                    change: AtomFieldChange::IsotopeMass {
                        old: current.isotope_mass.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                self.push(Edit::ModifyAtomField {
                    id: id.clone(),
                    change: AtomFieldChange::Charge {
                        old: current.charge.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.implicit_hydrogens {
            if !current.implicit_hydrogens.normalized_eq(new) {
                self.push(Edit::ModifyAtomField {
                    id: id.clone(),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: current.implicit_hydrogens.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.lone_pairs {
            if !current.lone_pairs.normalized_eq(new) {
                self.push(Edit::ModifyAtomField {
                    id: id.clone(),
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
            self.push(Edit::ModifyAtomField {
                id: id.clone(),
                change: AtomFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyAtomConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a localized-bond update into checked host-relative edits.
    pub fn update_bond(&mut self, id: BondHandle, current: &BondForm, update: &BondUpdate) {
        if let Some(new) = &update.order {
            if !current.order.normalized_eq(new) {
                self.push(Edit::ModifyBondField {
                    id: id.clone(),
                    change: BondFieldChange::Order {
                        old: current.order.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                self.push(Edit::ModifyBondField {
                    id: id.clone(),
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
            self.push(Edit::ModifyBondField {
                id: id.clone(),
                change: BondFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyBondConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a dative-bond update into checked host-relative edits.
    pub fn update_dative_bond(
        &mut self,
        id: DativeBondHandle,
        current: &DativeBondForm,
        update: &DativeBondUpdate,
    ) {
        if let Some(new) = &update.order {
            if !current.order.normalized_eq(new) {
                self.push(Edit::ModifyDativeBondField {
                    id: id.clone(),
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
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyDativeBondConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project an aromatic-system update into checked host-relative edits.
    pub fn update_aromatic_system(
        &mut self,
        id: AromaticSystemHandle,
        current: &AromaticSystemForm,
        update: &AromaticSystemUpdate,
    ) {
        if let Some(new) = &update.electrons {
            if !current.electrons.normalized_eq(new) {
                self.push(Edit::ModifyAromaticSystemField {
                    id: id.clone(),
                    change: AromaticSystemFieldChange::Electrons {
                        old: current.electrons.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                self.push(Edit::ModifyAromaticSystemField {
                    id: id.clone(),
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
            self.push(Edit::ModifyAromaticSystemField {
                id: id.clone(),
                change: AromaticSystemFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyAromaticSystemConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a multicenter-bond update into checked host-relative edits.
    pub fn update_multicenter_bond(
        &mut self,
        id: MulticenterBondHandle,
        current: &MulticenterBondForm,
        update: &MulticenterBondUpdate,
    ) {
        if let Some(new) = &update.electrons {
            if !current.electrons.normalized_eq(new) {
                self.push(Edit::ModifyMulticenterBondField {
                    id: id.clone(),
                    change: MulticenterBondFieldChange::Electrons {
                        old: current.electrons.clone(),
                        new: new.clone(),
                    },
                });
            }
        }
        if let Some(new) = &update.charge {
            if !current.charge.normalized_eq(new) {
                self.push(Edit::ModifyMulticenterBondField {
                    id: id.clone(),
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
            self.push(Edit::ModifyMulticenterBondField {
                id: id.clone(),
                change: MulticenterBondFieldChange::UnpairedElectrons {
                    old: current.unpaired_electrons.clone(),
                    new: new_unpaired_electrons,
                },
            });
        }
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyMulticenterBondConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a noncovalent-bond update into checked host-relative edits.
    pub fn update_noncovalent_bond(
        &mut self,
        id: NoncovalentBondHandle,
        current: &NoncovalentBondForm,
        update: &NoncovalentBondUpdate,
    ) {
        if let Some(new) = &update.kind {
            if !current.kind.normalized_eq(new) {
                self.push(Edit::ModifyNoncovalentBondField {
                    id: id.clone(),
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
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyNoncovalentBondConstraint {
                    id: id.clone(),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a stereo-atom update into checked host-relative edits.
    ///
    /// Constraint changes require a kind in the resulting configuration and retain
    /// the stored source constraints as old-state preconditions.
    ///
    /// # Semantic properties
    ///
    /// When the supplied source and its raw update result normalize, applying these
    /// edits to that source agrees with the raw update under normalized_eq.
    pub fn update_stereo_atom(
        &mut self,
        id: StereoAtomHandle,
        current: &StereoAtomForm,
        update: &StereoAtomUpdate,
    ) {
        let configuration = update.configuration.apply_to(&current.configuration);
        let kind = configuration.kind();
        if !current.configuration.normalized_eq(&configuration) {
            self.push(Edit::ModifyStereoAtomField {
                id: id.clone(),
                change: StereoAtomFieldChange::Configuration {
                    old: current.configuration.clone(),
                    new: configuration,
                },
            });
        }
        let Some(kind) = kind else { return };
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyStereoAtomConstraint {
                    id: id.clone(),
                    kind: Some(kind),
                    old,
                    new,
                });
            }
        }
    }

    /// Project a stereo-bond update into checked host-relative edits.
    ///
    /// Constraint changes require a kind in the resulting configuration and retain
    /// the stored source constraints as old-state preconditions.
    ///
    /// # Semantic properties
    ///
    /// When the supplied source and its raw update result normalize, applying these
    /// edits to that source agrees with the raw update under normalized_eq.
    pub fn update_stereo_bond(
        &mut self,
        id: StereoBondHandle,
        current: &StereoBondForm,
        update: &StereoBondUpdate,
    ) {
        let configuration = update.configuration.apply_to(&current.configuration);
        let kind = configuration.kind();
        if !current.configuration.normalized_eq(&configuration) {
            self.push(Edit::ModifyStereoBondField {
                id: id.clone(),
                change: StereoBondFieldChange::Configuration {
                    old: current.configuration.clone(),
                    new: configuration,
                },
            });
        }
        let Some(kind) = kind else { return };
        for constraint in update.constraints.iter() {
            let old = current.constraints.get(constraint.key()).cloned();
            let new = (!constraint.is_undetermined()).then(|| constraint.clone());
            let unchanged = match (&old, &new) {
                (None, None) => true,
                (Some(old), Some(new)) => old.normalized_eq(new),
                _ => false,
            };
            if !unchanged {
                self.push(Edit::ModifyStereoBondConstraint {
                    id: id.clone(),
                    kind: Some(kind),
                    old,
                    new,
                });
            }
        }
    }
}

// Handles for overlay relations: an initial-host id or a same-kind creation ordinal.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum DativeBondHandle {
    Id(DativeBondId),
    New(usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum AromaticSystemHandle {
    Id(AromaticSystemId),
    New(usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum MulticenterBondHandle {
    Id(MulticenterBondId),
    New(usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum NoncovalentBondHandle {
    Id(NoncovalentBondId),
    New(usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum StereoAtomHandle {
    Id(StereoAtomId),
    New(usize),
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum StereoBondHandle {
    Id(StereoBondId),
    New(usize),
}

/// Typed handle to any molecule entity while constructing a [`ConstraintEdit`].
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum EntityHandle {
    Atom(AtomHandle),
    Bond(BondHandle),
    DativeBond(DativeBondHandle),
    AromaticSystem(AromaticSystemHandle),
    MulticenterBond(MulticenterBondHandle),
    NoncovalentBond(NoncovalentBondHandle),
    StereoAtom(StereoAtomHandle),
    StereoBond(StereoBondHandle),
}

impl EntityHandle {
    pub fn kind(&self) -> EntityKind {
        match self {
            Self::Atom(_) => EntityKind::Atom,
            Self::Bond(_) => EntityKind::Bond,
            Self::DativeBond(_) => EntityKind::DativeBond,
            Self::AromaticSystem(_) => EntityKind::AromaticSystem,
            Self::MulticenterBond(_) => EntityKind::MulticenterBond,
            Self::NoncovalentBond(_) => EntityKind::NoncovalentBond,
            Self::StereoAtom(_) => EntityKind::StereoAtom,
            Self::StereoBond(_) => EntityKind::StereoBond,
        }
    }
}

impl From<Entity> for EntityHandle {
    fn from(entity: Entity) -> Self {
        match entity {
            Entity::Atom(id) => Self::Atom(AtomHandle::Id(id)),
            Entity::Bond(id) => Self::Bond(BondHandle::Id(id)),
            Entity::DativeBond(id) => Self::DativeBond(DativeBondHandle::Id(id)),
            Entity::AromaticSystem(id) => Self::AromaticSystem(AromaticSystemHandle::Id(id)),
            Entity::MulticenterBond(id) => Self::MulticenterBond(MulticenterBondHandle::Id(id)),
            Entity::NoncovalentBond(id) => Self::NoncovalentBond(NoncovalentBondHandle::Id(id)),
            Entity::StereoAtom(id) => Self::StereoAtom(StereoAtomHandle::Id(id)),
            Entity::StereoBond(id) => Self::StereoBond(StereoBondHandle::Id(id)),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
pub enum ConstraintEditError {
    #[error("missing handle for {entity}")]
    MissingHandle { entity: Entity },

    #[error("handle kind mismatch for {entity}: found {actual}")]
    HandleKindMismatch { entity: Entity, actual: EntityKind },
}

/// Molecule-level constraint whose target-molecule references are stable edit handles.
///
/// The stored constraint uses normalized, per-kind indices. Each index addresses the corresponding
/// private handle vector.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConstraintEdit {
    constraint: Constraint,
    atoms: Vec<AtomHandle>,
    bonds: Vec<BondHandle>,
    dative_bonds: Vec<DativeBondHandle>,
    aromatic_systems: Vec<AromaticSystemHandle>,
    multicenter_bonds: Vec<MulticenterBondHandle>,
    noncovalent_bonds: Vec<NoncovalentBondHandle>,
    stereo_atoms: Vec<StereoAtomHandle>,
    stereo_bonds: Vec<StereoBondHandle>,
}

impl ConstraintEdit {
    /// Normalize a concrete constraint through a complete mapping of its target-molecule entities.
    ///
    /// The mapping is requested once for each distinct referenced entity. Repeated mapped handles
    /// share one normalized index within their entity kind.
    pub fn new(
        constraint: Constraint,
        mut handle_for: impl FnMut(Entity) -> Option<EntityHandle>,
    ) -> Result<Self, ConstraintEditError> {
        let mut entity_map = HashMap::new();
        let mut atoms = Vec::new();
        let mut bonds = Vec::new();
        let mut dative_bonds = Vec::new();
        let mut aromatic_systems = Vec::new();
        let mut multicenter_bonds = Vec::new();
        let mut noncovalent_bonds = Vec::new();
        let mut stereo_atoms = Vec::new();
        let mut stereo_bonds = Vec::new();

        let mut entities = BTreeSet::new();
        collect_constraint_entities(&constraint, &mut entities);
        for entity in entities {
            let handle = handle_for(entity).ok_or(ConstraintEditError::MissingHandle { entity })?;
            match (entity, handle) {
                (Entity::Atom(id), EntityHandle::Atom(handle)) => {
                    let idx = intern_handle(handle, &mut atoms);
                    entity_map.insert(Entity::Atom(id), Entity::Atom(AtomId::from(idx)));
                }
                (Entity::Bond(id), EntityHandle::Bond(handle)) => {
                    let idx = intern_handle(handle, &mut bonds);
                    entity_map.insert(Entity::Bond(id), Entity::Bond(BondId::from(idx)));
                }
                (Entity::DativeBond(id), EntityHandle::DativeBond(handle)) => {
                    let idx = intern_handle(handle, &mut dative_bonds);
                    entity_map.insert(
                        Entity::DativeBond(id),
                        Entity::DativeBond(DativeBondId::from(idx)),
                    );
                }
                (Entity::AromaticSystem(id), EntityHandle::AromaticSystem(handle)) => {
                    let idx = intern_handle(handle, &mut aromatic_systems);
                    entity_map.insert(
                        Entity::AromaticSystem(id),
                        Entity::AromaticSystem(AromaticSystemId::from(idx)),
                    );
                }
                (Entity::MulticenterBond(id), EntityHandle::MulticenterBond(handle)) => {
                    let idx = intern_handle(handle, &mut multicenter_bonds);
                    entity_map.insert(
                        Entity::MulticenterBond(id),
                        Entity::MulticenterBond(MulticenterBondId::from(idx)),
                    );
                }
                (Entity::NoncovalentBond(id), EntityHandle::NoncovalentBond(handle)) => {
                    let idx = intern_handle(handle, &mut noncovalent_bonds);
                    entity_map.insert(
                        Entity::NoncovalentBond(id),
                        Entity::NoncovalentBond(NoncovalentBondId::from(idx)),
                    );
                }
                (Entity::StereoAtom(id), EntityHandle::StereoAtom(handle)) => {
                    let idx = intern_handle(handle, &mut stereo_atoms);
                    entity_map.insert(
                        Entity::StereoAtom(id),
                        Entity::StereoAtom(StereoAtomId::from(idx)),
                    );
                }
                (Entity::StereoBond(id), EntityHandle::StereoBond(handle)) => {
                    let idx = intern_handle(handle, &mut stereo_bonds);
                    entity_map.insert(
                        Entity::StereoBond(id),
                        Entity::StereoBond(StereoBondId::from(idx)),
                    );
                }
                (entity, handle) => {
                    return Err(ConstraintEditError::HandleKindMismatch {
                        entity,
                        actual: handle.kind(),
                    });
                }
            }
        }

        let constraint = map_constraint_entities(constraint, &entity_map);
        Ok(Self {
            constraint,
            atoms,
            bonds,
            dative_bonds,
            aromatic_systems,
            multicenter_bonds,
            noncovalent_bonds,
            stereo_atoms,
            stereo_bonds,
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn resolve<E>(
        self,
        mut atom: impl FnMut(AtomHandle) -> Result<AtomId, E>,
        mut bond: impl FnMut(BondHandle) -> Result<BondId, E>,
        mut dative_bond: impl FnMut(DativeBondHandle) -> Result<DativeBondId, E>,
        mut aromatic_system: impl FnMut(AromaticSystemHandle) -> Result<AromaticSystemId, E>,
        mut multicenter_bond: impl FnMut(MulticenterBondHandle) -> Result<MulticenterBondId, E>,
        mut noncovalent_bond: impl FnMut(NoncovalentBondHandle) -> Result<NoncovalentBondId, E>,
        mut stereo_atom: impl FnMut(StereoAtomHandle) -> Result<StereoAtomId, E>,
        mut stereo_bond: impl FnMut(StereoBondHandle) -> Result<StereoBondId, E>,
    ) -> Result<Constraint, E> {
        let mut entities = HashMap::new();
        for (idx, handle) in self.atoms.into_iter().enumerate() {
            entities.insert(Entity::Atom(AtomId::from(idx)), Entity::Atom(atom(handle)?));
        }
        for (idx, handle) in self.bonds.into_iter().enumerate() {
            entities.insert(Entity::Bond(BondId::from(idx)), Entity::Bond(bond(handle)?));
        }
        for (idx, handle) in self.dative_bonds.into_iter().enumerate() {
            entities.insert(
                Entity::DativeBond(DativeBondId::from(idx)),
                Entity::DativeBond(dative_bond(handle)?),
            );
        }
        for (idx, handle) in self.aromatic_systems.into_iter().enumerate() {
            entities.insert(
                Entity::AromaticSystem(AromaticSystemId::from(idx)),
                Entity::AromaticSystem(aromatic_system(handle)?),
            );
        }
        for (idx, handle) in self.multicenter_bonds.into_iter().enumerate() {
            entities.insert(
                Entity::MulticenterBond(MulticenterBondId::from(idx)),
                Entity::MulticenterBond(multicenter_bond(handle)?),
            );
        }
        for (idx, handle) in self.noncovalent_bonds.into_iter().enumerate() {
            entities.insert(
                Entity::NoncovalentBond(NoncovalentBondId::from(idx)),
                Entity::NoncovalentBond(noncovalent_bond(handle)?),
            );
        }
        for (idx, handle) in self.stereo_atoms.into_iter().enumerate() {
            entities.insert(
                Entity::StereoAtom(StereoAtomId::from(idx)),
                Entity::StereoAtom(stereo_atom(handle)?),
            );
        }
        for (idx, handle) in self.stereo_bonds.into_iter().enumerate() {
            entities.insert(
                Entity::StereoBond(StereoBondId::from(idx)),
                Entity::StereoBond(stereo_bond(handle)?),
            );
        }
        Ok(map_constraint_entities(self.constraint, &entities))
    }
}

impl From<Constraint> for ConstraintEdit {
    fn from(constraint: Constraint) -> Self {
        ConstraintEdit::new(constraint, |entity| Some(EntityHandle::from(entity)))
            .expect("an entity's identity handle has the same kind")
    }
}

fn intern_handle<H: Eq>(handle: H, handles: &mut Vec<H>) -> usize {
    handles
        .iter()
        .position(|candidate| candidate == &handle)
        .unwrap_or_else(|| {
            handles.push(handle);
            handles.len() - 1
        })
}

fn map_constraint_entities(
    constraint: Constraint,
    entities: &HashMap<Entity, Entity>,
) -> Constraint {
    let map_atom = |id| AtomId::from(entities[&Entity::Atom(id)].kind_id());
    let map_bond = |id| BondId::from(entities[&Entity::Bond(id)].kind_id());
    let map_dative_bond = |id| DativeBondId::from(entities[&Entity::DativeBond(id)].kind_id());
    let map_aromatic_system =
        |id| AromaticSystemId::from(entities[&Entity::AromaticSystem(id)].kind_id());
    let map_multicenter_bond =
        |id| MulticenterBondId::from(entities[&Entity::MulticenterBond(id)].kind_id());
    let map_noncovalent_bond =
        |id| NoncovalentBondId::from(entities[&Entity::NoncovalentBond(id)].kind_id());
    let map_stereo_atom = |id| StereoAtomId::from(entities[&Entity::StereoAtom(id)].kind_id());
    let map_stereo_bond = |id| StereoBondId::from(entities[&Entity::StereoBond(id)].kind_id());

    match constraint {
        Constraint::Atom(id, constraint) => Constraint::Atom(map_atom(id), constraint),
        Constraint::Bond(id, constraint) => Constraint::Bond(map_bond(id), constraint),
        Constraint::DativeBond(id, constraint) => {
            Constraint::DativeBond(map_dative_bond(id), constraint)
        }
        Constraint::AromaticSystem(id, constraint) => {
            Constraint::AromaticSystem(map_aromatic_system(id), constraint)
        }
        Constraint::MulticenterBond(id, constraint) => {
            Constraint::MulticenterBond(map_multicenter_bond(id), constraint)
        }
        Constraint::NoncovalentBond(id, constraint) => {
            Constraint::NoncovalentBond(map_noncovalent_bond(id), constraint)
        }
        Constraint::StereoAtom(id, kind, constraint) => {
            Constraint::StereoAtom(map_stereo_atom(id), kind, constraint)
        }
        Constraint::StereoBond(id, kind, constraint) => {
            Constraint::StereoBond(map_stereo_bond(id), kind, constraint)
        }
        Constraint::Relational(constraint) => {
            Constraint::Relational(map_relational_constraint_entities(constraint, entities))
        }
        Constraint::Molecule(constraint) => {
            Constraint::Molecule(map_molecule_constraint_entities(constraint, entities))
        }
        Constraint::And(constraints) => Constraint::And(
            constraints
                .into_iter()
                .map(|constraint| map_constraint_entities(constraint, entities))
                .collect(),
        ),
        Constraint::Or(constraints) => Constraint::Or(
            constraints
                .into_iter()
                .map(|constraint| map_constraint_entities(constraint, entities))
                .collect(),
        ),
        Constraint::Not(constraint) => {
            Constraint::Not(Box::new(map_constraint_entities(*constraint, entities)))
        }
    }
}

fn map_relational_constraint_entities(
    constraint: RelationalConstraint,
    entities: &HashMap<Entity, Entity>,
) -> RelationalConstraint {
    let map_atom = |id| AtomId::from(entities[&Entity::Atom(id)].kind_id());
    let map_bond = |id| BondId::from(entities[&Entity::Bond(id)].kind_id());
    let map_dative_bond = |id| DativeBondId::from(entities[&Entity::DativeBond(id)].kind_id());
    let map_aromatic_system =
        |id| AromaticSystemId::from(entities[&Entity::AromaticSystem(id)].kind_id());
    let map_multicenter_bond =
        |id| MulticenterBondId::from(entities[&Entity::MulticenterBond(id)].kind_id());
    let map_noncovalent_bond =
        |id| NoncovalentBondId::from(entities[&Entity::NoncovalentBond(id)].kind_id());
    let map_stereo_atom = |id| StereoAtomId::from(entities[&Entity::StereoAtom(id)].kind_id());
    let map_stereo_bond = |id| StereoBondId::from(entities[&Entity::StereoBond(id)].kind_id());

    match constraint {
        RelationalConstraint::DativeBondDonors { bond, atoms: ids } => {
            RelationalConstraint::DativeBondDonors {
                bond: map_dative_bond(bond),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::DativeBondDonor { bond, atom } => {
            RelationalConstraint::DativeBondDonor {
                bond: map_dative_bond(bond),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::DativeBondContainsAllDonors { bond, atoms: ids } => {
            RelationalConstraint::DativeBondContainsAllDonors {
                bond: map_dative_bond(bond),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::DativeBondAllDonors { bond, predicate } => {
            RelationalConstraint::DativeBondAllDonors {
                bond: map_dative_bond(bond),
                predicate,
            }
        }
        RelationalConstraint::DativeBondAnyDonor { bond, predicate } => {
            RelationalConstraint::DativeBondAnyDonor {
                bond: map_dative_bond(bond),
                predicate,
            }
        }
        RelationalConstraint::DativeBondAcceptor { bond, atom } => {
            RelationalConstraint::DativeBondAcceptor {
                bond: map_dative_bond(bond),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::DativeBondAcceptorSatisfies { bond, predicate } => {
            RelationalConstraint::DativeBondAcceptorSatisfies {
                bond: map_dative_bond(bond),
                predicate,
            }
        }
        RelationalConstraint::DativeBondParallels { dative, parallel } => {
            RelationalConstraint::DativeBondParallels {
                dative: map_dative_bond(dative),
                parallel: map_bond(parallel),
            }
        }
        RelationalConstraint::AromaticSystemAtoms { system, atoms: ids } => {
            RelationalConstraint::AromaticSystemAtoms {
                system: map_aromatic_system(system),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::AromaticSystemContains { system, atom } => {
            RelationalConstraint::AromaticSystemContains {
                system: map_aromatic_system(system),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::AromaticSystemContainsAll { system, atoms: ids } => {
            RelationalConstraint::AromaticSystemContainsAll {
                system: map_aromatic_system(system),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::AromaticSystemAllAtoms { system, predicate } => {
            RelationalConstraint::AromaticSystemAllAtoms {
                system: map_aromatic_system(system),
                predicate,
            }
        }
        RelationalConstraint::AromaticSystemAnyAtom { system, predicate } => {
            RelationalConstraint::AromaticSystemAnyAtom {
                system: map_aromatic_system(system),
                predicate,
            }
        }
        RelationalConstraint::MulticenterBondAtoms { bond, atoms: ids } => {
            RelationalConstraint::MulticenterBondAtoms {
                bond: map_multicenter_bond(bond),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::MulticenterBondContains { bond, atom } => {
            RelationalConstraint::MulticenterBondContains {
                bond: map_multicenter_bond(bond),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::MulticenterBondContainsAll { bond, atoms: ids } => {
            RelationalConstraint::MulticenterBondContainsAll {
                bond: map_multicenter_bond(bond),
                atoms: ids.into_iter().map(map_atom).collect(),
            }
        }
        RelationalConstraint::MulticenterBondAllAtoms { bond, predicate } => {
            RelationalConstraint::MulticenterBondAllAtoms {
                bond: map_multicenter_bond(bond),
                predicate,
            }
        }
        RelationalConstraint::MulticenterBondAnyAtom { bond, predicate } => {
            RelationalConstraint::MulticenterBondAnyAtom {
                bond: map_multicenter_bond(bond),
                predicate,
            }
        }
        RelationalConstraint::NoncovalentBondEnds { bond, atoms: ids } => {
            RelationalConstraint::NoncovalentBondEnds {
                bond: map_noncovalent_bond(bond),
                atoms: ids.map(map_atom),
            }
        }
        RelationalConstraint::NoncovalentBondContains { bond, atom } => {
            RelationalConstraint::NoncovalentBondContains {
                bond: map_noncovalent_bond(bond),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::NoncovalentBondEndsSatisfy { bond, predicates } => {
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: map_noncovalent_bond(bond),
                predicates,
            }
        }
        RelationalConstraint::StereoAtomSite { stereo_atom, atom } => {
            RelationalConstraint::StereoAtomSite {
                stereo_atom: map_stereo_atom(stereo_atom),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::StereoAtomContains { stereo_atom, atom } => {
            RelationalConstraint::StereoAtomContains {
                stereo_atom: map_stereo_atom(stereo_atom),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::StereoAtomLigands {
            stereo_atom,
            atoms: ids,
        } => RelationalConstraint::StereoAtomLigands {
            stereo_atom: map_stereo_atom(stereo_atom),
            atoms: ids.into_iter().map(map_atom).collect(),
        },
        RelationalConstraint::StereoAtomAllLigands {
            stereo_atom,
            predicate,
        } => RelationalConstraint::StereoAtomAllLigands {
            stereo_atom: map_stereo_atom(stereo_atom),
            predicate,
        },
        RelationalConstraint::StereoAtomAnyLigand {
            stereo_atom,
            predicate,
        } => RelationalConstraint::StereoAtomAnyLigand {
            stereo_atom: map_stereo_atom(stereo_atom),
            predicate,
        },
        RelationalConstraint::StereoBondSite { stereo_bond, bond } => {
            RelationalConstraint::StereoBondSite {
                stereo_bond: map_stereo_bond(stereo_bond),
                bond: map_bond(bond),
            }
        }
        RelationalConstraint::StereoBondContains { stereo_bond, atom } => {
            RelationalConstraint::StereoBondContains {
                stereo_bond: map_stereo_bond(stereo_bond),
                atom: map_atom(atom),
            }
        }
        RelationalConstraint::StereoBondLigands {
            stereo_bond,
            atoms: ids,
        } => RelationalConstraint::StereoBondLigands {
            stereo_bond: map_stereo_bond(stereo_bond),
            atoms: ids.into_iter().map(map_atom).collect(),
        },
        RelationalConstraint::StereoBondAllLigands {
            stereo_bond,
            predicate,
        } => RelationalConstraint::StereoBondAllLigands {
            stereo_bond: map_stereo_bond(stereo_bond),
            predicate,
        },
        RelationalConstraint::StereoBondAnyLigand {
            stereo_bond,
            predicate,
        } => RelationalConstraint::StereoBondAnyLigand {
            stereo_bond: map_stereo_bond(stereo_bond),
            predicate,
        },
    }
}

fn map_molecule_constraint_entities(
    constraint: MoleculeConstraint,
    entities: &HashMap<Entity, Entity>,
) -> MoleculeConstraint {
    let map_atom = |id| AtomId::from(entities[&Entity::Atom(id)].kind_id());
    let map_bond = |id| BondId::from(entities[&Entity::Bond(id)].kind_id());

    match constraint {
        MoleculeConstraint::ChargeSum { atoms: ids, sum } => MoleculeConstraint::ChargeSum {
            atoms: ids.map(|ids| ids.into_iter().map(map_atom).collect()),
            sum,
        },
        MoleculeConstraint::UnpairedElectronCoupling {
            atoms: ids,
            unpaired_electrons,
        } => MoleculeConstraint::UnpairedElectronCoupling {
            atoms: ids.map(|ids| ids.into_iter().map(map_atom).collect()),
            unpaired_electrons,
        },
        MoleculeConstraint::BondOrderSum { bonds: ids, sum } => MoleculeConstraint::BondOrderSum {
            bonds: ids.map(|ids| ids.into_iter().map(map_bond).collect()),
            sum,
        },
        MoleculeConstraint::Connected => MoleculeConstraint::Connected,
        MoleculeConstraint::Path { start, end, expr } => MoleculeConstraint::Path {
            start: map_atom(start),
            end: map_atom(end),
            expr,
        },
    }
}

pub(crate) fn collect_constraint_entities(
    constraint: &Constraint,
    entities: &mut BTreeSet<Entity>,
) {
    match constraint {
        Constraint::Atom(id, _) => {
            entities.insert(Entity::Atom(*id));
        }
        Constraint::Bond(id, _) => {
            entities.insert(Entity::Bond(*id));
        }
        Constraint::DativeBond(id, _) => {
            entities.insert(Entity::DativeBond(*id));
        }
        Constraint::AromaticSystem(id, _) => {
            entities.insert(Entity::AromaticSystem(*id));
        }
        Constraint::MulticenterBond(id, _) => {
            entities.insert(Entity::MulticenterBond(*id));
        }
        Constraint::NoncovalentBond(id, _) => {
            entities.insert(Entity::NoncovalentBond(*id));
        }
        Constraint::StereoAtom(id, _, _) => {
            entities.insert(Entity::StereoAtom(*id));
        }
        Constraint::StereoBond(id, _, _) => {
            entities.insert(Entity::StereoBond(*id));
        }
        Constraint::Relational(constraint) => {
            collect_relational_constraint_entities(constraint, entities);
        }
        Constraint::Molecule(constraint) => {
            collect_molecule_constraint_entities(constraint, entities);
        }
        Constraint::And(constraints) | Constraint::Or(constraints) => {
            for constraint in constraints {
                collect_constraint_entities(constraint, entities);
            }
        }
        Constraint::Not(constraint) => collect_constraint_entities(constraint, entities),
    }
}

fn collect_relational_constraint_entities(
    constraint: &RelationalConstraint,
    entities: &mut BTreeSet<Entity>,
) {
    match constraint {
        RelationalConstraint::DativeBondDonors { bond, atoms }
        | RelationalConstraint::DativeBondContainsAllDonors { bond, atoms } => {
            entities.insert(Entity::DativeBond(*bond));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::DativeBondDonor { bond, atom }
        | RelationalConstraint::DativeBondAcceptor { bond, atom } => {
            entities.insert(Entity::DativeBond(*bond));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::DativeBondAllDonors { bond, .. }
        | RelationalConstraint::DativeBondAnyDonor { bond, .. }
        | RelationalConstraint::DativeBondAcceptorSatisfies { bond, .. } => {
            entities.insert(Entity::DativeBond(*bond));
        }
        RelationalConstraint::DativeBondParallels { dative, parallel } => {
            entities.insert(Entity::DativeBond(*dative));
            entities.insert(Entity::Bond(*parallel));
        }
        RelationalConstraint::AromaticSystemAtoms { system, atoms }
        | RelationalConstraint::AromaticSystemContainsAll { system, atoms } => {
            entities.insert(Entity::AromaticSystem(*system));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::AromaticSystemContains { system, atom } => {
            entities.insert(Entity::AromaticSystem(*system));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::AromaticSystemAllAtoms { system, .. }
        | RelationalConstraint::AromaticSystemAnyAtom { system, .. } => {
            entities.insert(Entity::AromaticSystem(*system));
        }
        RelationalConstraint::MulticenterBondAtoms { bond, atoms }
        | RelationalConstraint::MulticenterBondContainsAll { bond, atoms } => {
            entities.insert(Entity::MulticenterBond(*bond));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::MulticenterBondContains { bond, atom } => {
            entities.insert(Entity::MulticenterBond(*bond));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::MulticenterBondAllAtoms { bond, .. }
        | RelationalConstraint::MulticenterBondAnyAtom { bond, .. } => {
            entities.insert(Entity::MulticenterBond(*bond));
        }
        RelationalConstraint::NoncovalentBondEnds { bond, atoms } => {
            entities.insert(Entity::NoncovalentBond(*bond));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::NoncovalentBondContains { bond, atom } => {
            entities.insert(Entity::NoncovalentBond(*bond));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::NoncovalentBondEndsSatisfy { bond, .. } => {
            entities.insert(Entity::NoncovalentBond(*bond));
        }
        RelationalConstraint::StereoAtomSite { stereo_atom, atom }
        | RelationalConstraint::StereoAtomContains { stereo_atom, atom } => {
            entities.insert(Entity::StereoAtom(*stereo_atom));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::StereoAtomLigands { stereo_atom, atoms } => {
            entities.insert(Entity::StereoAtom(*stereo_atom));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::StereoAtomAllLigands { stereo_atom, .. }
        | RelationalConstraint::StereoAtomAnyLigand { stereo_atom, .. } => {
            entities.insert(Entity::StereoAtom(*stereo_atom));
        }
        RelationalConstraint::StereoBondSite { stereo_bond, bond } => {
            entities.insert(Entity::StereoBond(*stereo_bond));
            entities.insert(Entity::Bond(*bond));
        }
        RelationalConstraint::StereoBondContains { stereo_bond, atom } => {
            entities.insert(Entity::StereoBond(*stereo_bond));
            entities.insert(Entity::Atom(*atom));
        }
        RelationalConstraint::StereoBondLigands { stereo_bond, atoms } => {
            entities.insert(Entity::StereoBond(*stereo_bond));
            entities.extend(atoms.iter().copied().map(Entity::Atom));
        }
        RelationalConstraint::StereoBondAllLigands { stereo_bond, .. }
        | RelationalConstraint::StereoBondAnyLigand { stereo_bond, .. } => {
            entities.insert(Entity::StereoBond(*stereo_bond));
        }
    }
}

fn collect_molecule_constraint_entities(
    constraint: &MoleculeConstraint,
    entities: &mut BTreeSet<Entity>,
) {
    match constraint {
        MoleculeConstraint::ChargeSum { atoms, .. }
        | MoleculeConstraint::UnpairedElectronCoupling { atoms, .. } => {
            if let Some(atoms) = atoms {
                entities.extend(atoms.iter().copied().map(Entity::Atom));
            }
        }
        MoleculeConstraint::BondOrderSum { bonds, .. } => {
            if let Some(bonds) = bonds {
                entities.extend(bonds.iter().copied().map(Entity::Bond));
            }
        }
        MoleculeConstraint::Connected => {}
        MoleculeConstraint::Path { start, end, .. } => {
            entities.insert(Entity::Atom(*start));
            entities.insert(Entity::Atom(*end));
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedAtom {
    pub id: AtomId,
    pub attributes: AtomForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedBond {
    pub id: BondId,
    pub endpoints: [AtomId; 2],
    pub attributes: BondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedAtom {
    pub id: AtomId,
    pub attributes: AtomForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedBond {
    pub id: BondId,
    pub endpoints: [AtomId; 2],
    pub attributes: BondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedDativeBond {
    pub id: DativeBondId,
    pub donors: Vec<AtomId>,
    pub acceptor: AtomId,
    pub attributes: DativeBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedDativeBond {
    pub id: DativeBondId,
    pub donors: Vec<AtomId>,
    pub acceptor: AtomId,
    pub attributes: DativeBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedAromaticSystem {
    pub id: AromaticSystemId,
    pub atoms: Vec<AtomId>,
    pub attributes: AromaticSystemForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedAromaticSystem {
    pub id: AromaticSystemId,
    pub atoms: Vec<AtomId>,
    pub attributes: AromaticSystemForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedMulticenterBond {
    pub id: MulticenterBondId,
    pub atoms: Vec<AtomId>,
    pub attributes: MulticenterBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedMulticenterBond {
    pub id: MulticenterBondId,
    pub atoms: Vec<AtomId>,
    pub attributes: MulticenterBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedNoncovalentBond {
    pub id: NoncovalentBondId,
    pub atoms: [AtomId; 2],
    pub attributes: NoncovalentBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedNoncovalentBond {
    pub id: NoncovalentBondId,
    pub atoms: [AtomId; 2],
    pub attributes: NoncovalentBondForm,
}

// Stereo elements carry both factors: the `site` (atom/bond) and the ordered
// `ligands`, unlike the single-atom-set overlays above.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedStereoAtom {
    pub id: StereoAtomId,
    pub site: AtomId,
    pub ligands: Vec<StereoLigand>,
    pub attributes: StereoAtomForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedStereoAtom {
    pub id: StereoAtomId,
    pub site: AtomId,
    pub ligands: Vec<StereoLigand>,
    pub attributes: StereoAtomForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AddedStereoBond {
    pub id: StereoBondId,
    pub site: BondId,
    pub ligands: Vec<StereoLigand>,
    pub attributes: StereoBondForm,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedStereoBond {
    pub id: StereoBondId,
    pub site: BondId,
    pub ligands: Vec<StereoLigand>,
    pub attributes: StereoBondForm,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RemovedOverlays {
    pub dative_bonds: Vec<RemovedDativeBond>,
    pub aromatic_systems: Vec<RemovedAromaticSystem>,
    pub multicenter_bonds: Vec<RemovedMulticenterBond>,
    pub noncovalent_bonds: Vec<RemovedNoncovalentBond>,
    pub stereo_atoms: Vec<RemovedStereoAtom>,
    pub stereo_bonds: Vec<RemovedStereoBond>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedConstraint {
    pub position: usize,
    pub constraint: Constraint,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModifiedConstraint {
    pub position: usize,
    pub old: Constraint,
    pub new: Constraint,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CascadedConstraints {
    pub removed: Vec<RemovedConstraint>,
    pub modified: Vec<ModifiedConstraint>,
}

impl CascadedConstraints {
    pub fn is_empty(&self) -> bool {
        self.removed.is_empty() && self.modified.is_empty()
    }
}

/// Topology, overlays, and constraints captured by a topology removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedTopology {
    pub atoms: Vec<RemovedAtom>,
    pub bonds: Vec<RemovedBond>,
    pub overlays: RemovedOverlays,
    pub compaction: MoleculeCompaction,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Dative bonds and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedDativeBonds {
    pub removed: Vec<RemovedDativeBond>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Aromatic systems and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedAromaticSystems {
    pub removed: Vec<RemovedAromaticSystem>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Multicenter bonds and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedMulticenterBonds {
    pub removed: Vec<RemovedMulticenterBond>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Noncovalent bonds and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedNoncovalentBonds {
    pub removed: Vec<RemovedNoncovalentBond>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Stereo atoms and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedStereoAtoms {
    pub removed: Vec<RemovedStereoAtom>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// Stereo bonds and constraints captured by a bulk removal.
///
/// Correct restoration requires matching operation history; see [`Undo`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemovedStereoBonds {
    pub removed: Vec<RemovedStereoBond>,
    pub undo_compaction: UndoCompaction,
    pub cascade: CascadedConstraints,
}

/// The information needed to reverse one applied [`Edit`], captured as it was applied.
///
/// Checked application resolves symbolic handles and observes concrete allocations, compactions,
/// and cascaded removals that cannot be derived from the edit alone. A transaction retains these
/// entries in its private journal until its changes are accepted. Rollback replays them in reverse
/// order to restore transaction-entry state under Molecule::normalized_eq, preserving participant
/// order. Manipulated history must not panic but has no specified result.
///
/// Entity-constraint entries retain the accepted old optional value and its key.
/// Added molecule constraints record their insertion position.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Undo {
    RemoveAddedTopology {
        atoms: Vec<AddedAtom>,
        bonds: Vec<AddedBond>,
    },
    RestoreRemovedTopology(Box<RemovedTopology>),
    RemoveAddedDativeBond(AddedDativeBond),
    RestoreRemovedDativeBonds(Box<RemovedDativeBonds>),
    RestoreDativeBondDonors {
        id: DativeBondId,
        donors: Vec<AtomId>,
    },
    RestoreDativeBondAcceptor {
        id: DativeBondId,
        acceptor: AtomId,
    },
    RemoveAddedAromaticSystem(Box<AddedAromaticSystem>),
    RestoreRemovedAromaticSystems(Box<RemovedAromaticSystems>),
    RestoreAromaticSystemAtoms {
        id: AromaticSystemId,
        atoms: Vec<AtomId>,
    },
    RemoveAddedMulticenterBond(Box<AddedMulticenterBond>),
    RestoreRemovedMulticenterBonds(Box<RemovedMulticenterBonds>),
    RestoreMulticenterBondAtoms {
        id: MulticenterBondId,
        atoms: Vec<AtomId>,
    },
    RemoveAddedNoncovalentBond(AddedNoncovalentBond),
    RestoreRemovedNoncovalentBonds(Box<RemovedNoncovalentBonds>),
    RestoreNoncovalentBondAtoms {
        id: NoncovalentBondId,
        atoms: [AtomId; 2],
    },
    RemoveAddedStereoAtom(Box<AddedStereoAtom>),
    RestoreRemovedStereoAtoms(Box<RemovedStereoAtoms>),
    RestoreStereoAtomSite {
        id: StereoAtomId,
        site: AtomId,
    },
    RestoreStereoAtomLigands {
        id: StereoAtomId,
        ligands: Vec<StereoLigand>,
    },
    RemoveAddedStereoBond(Box<AddedStereoBond>),
    RestoreRemovedStereoBonds(Box<RemovedStereoBonds>),
    RestoreStereoBondSite {
        id: StereoBondId,
        site: BondId,
    },
    RestoreStereoBondLigands {
        id: StereoBondId,
        ligands: Vec<StereoLigand>,
    },
    ModifyAtomField {
        id: AtomId,
        change: AtomFieldChange,
    },
    /// Ordered changes to atom element values.
    ModifyAtomElements {
        changes: Vec<(AtomId, ElementForm, ElementForm)>,
    },
    /// Ordered changes to atom isotope mass values.
    ModifyAtomIsotopeMasses {
        changes: Vec<(AtomId, IsotopeMassForm, IsotopeMassForm)>,
    },
    /// Ordered changes to atom charge values.
    ModifyAtomCharges {
        changes: Vec<(AtomId, NumForm, NumForm)>,
    },
    /// Ordered changes to atom implicit hydrogens values.
    ModifyAtomImplicitHydrogens {
        changes: Vec<(AtomId, NumForm, NumForm)>,
    },
    /// Ordered changes to atom lone pairs values.
    ModifyAtomLonePairs {
        changes: Vec<(AtomId, NumForm, NumForm)>,
    },
    /// Ordered changes to atom unpaired electrons values.
    ModifyAtomUnpairedElectrons {
        changes: Vec<(AtomId, UnpairedElectronsForm, UnpairedElectronsForm)>,
    },
    /// Ordered changes to bond order values.
    ModifyBondOrders {
        changes: Vec<(BondId, NumForm, NumForm)>,
    },
    /// Ordered changes to bond charge values.
    ModifyBondCharges {
        changes: Vec<(BondId, NumForm, NumForm)>,
    },
    /// Ordered changes to bond unpaired electrons values.
    ModifyBondUnpairedElectrons {
        changes: Vec<(BondId, UnpairedElectronsForm, UnpairedElectronsForm)>,
    },
    ModifyBondField {
        id: BondId,
        change: BondFieldChange,
    },
    /// Ordered changes to dative bond order values.
    ModifyDativeBondOrders {
        changes: Vec<(DativeBondId, NumForm, NumForm)>,
    },
    ModifyDativeBondField {
        id: DativeBondId,
        change: DativeBondFieldChange,
    },
    /// Ordered changes to aromatic system electrons values.
    ModifyAromaticSystemElectrons {
        changes: Vec<(AromaticSystemId, ElectronCountsForm, ElectronCountsForm)>,
    },
    /// Ordered changes to aromatic system charge values.
    ModifyAromaticSystemCharges {
        changes: Vec<(AromaticSystemId, NumForm, NumForm)>,
    },
    /// Ordered changes to aromatic system unpaired electrons values.
    ModifyAromaticSystemUnpairedElectrons {
        changes: Vec<(
            AromaticSystemId,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    },
    ModifyAromaticSystemField {
        id: AromaticSystemId,
        change: AromaticSystemFieldChange,
    },
    /// Ordered changes to multicenter bond electrons values.
    ModifyMulticenterBondElectrons {
        changes: Vec<(MulticenterBondId, ElectronCountsForm, ElectronCountsForm)>,
    },
    /// Ordered changes to multicenter bond charge values.
    ModifyMulticenterBondCharges {
        changes: Vec<(MulticenterBondId, NumForm, NumForm)>,
    },
    /// Ordered changes to multicenter bond unpaired electrons values.
    ModifyMulticenterBondUnpairedElectrons {
        changes: Vec<(
            MulticenterBondId,
            UnpairedElectronsForm,
            UnpairedElectronsForm,
        )>,
    },
    ModifyMulticenterBondField {
        id: MulticenterBondId,
        change: MulticenterBondFieldChange,
    },
    /// Ordered changes to noncovalent bond kind values.
    ModifyNoncovalentBondKinds {
        changes: Vec<(
            NoncovalentBondId,
            NoncovalentBondKindForm,
            NoncovalentBondKindForm,
        )>,
    },
    ModifyNoncovalentBondField {
        id: NoncovalentBondId,
        change: NoncovalentBondFieldChange,
    },
    /// Inverse configuration changes, replayed in reverse order.
    ModifyStereoAtomConfigurations {
        changes: Vec<(
            StereoAtomId,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    },
    ModifyStereoAtomField {
        id: StereoAtomId,
        change: StereoAtomFieldChange,
    },
    /// Inverse configuration changes, replayed in reverse order.
    ModifyStereoBondConfigurations {
        changes: Vec<(
            StereoBondId,
            StereoConfigurationForm,
            StereoConfigurationForm,
        )>,
    },
    ModifyStereoBondField {
        id: StereoBondId,
        change: StereoBondFieldChange,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreAtomConstraints {
        key: AtomConstraintKey,
        constraints: Vec<(AtomId, Option<AtomConstraintForm>)>,
    },
    RestoreAtomConstraint {
        id: AtomId,
        key: AtomConstraintKey,
        constraint: Option<AtomConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreBondConstraints {
        key: BondConstraintKey,
        constraints: Vec<(BondId, Option<BondConstraintForm>)>,
    },
    RestoreBondConstraint {
        id: BondId,
        key: BondConstraintKey,
        constraint: Option<BondConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreDativeBondConstraints {
        key: DativeBondConstraintKey,
        constraints: Vec<(DativeBondId, Option<DativeBondConstraintForm>)>,
    },
    RestoreDativeBondConstraint {
        id: DativeBondId,
        key: DativeBondConstraintKey,
        constraint: Option<DativeBondConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreAromaticSystemConstraints {
        key: AromaticSystemConstraintKey,
        constraints: Vec<(AromaticSystemId, Option<AromaticSystemConstraintForm>)>,
    },
    RestoreAromaticSystemConstraint {
        id: AromaticSystemId,
        key: AromaticSystemConstraintKey,
        constraint: Option<AromaticSystemConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreMulticenterBondConstraints {
        key: MulticenterBondConstraintKey,
        constraints: Vec<(MulticenterBondId, Option<MulticenterBondConstraintForm>)>,
    },
    RestoreMulticenterBondConstraint {
        id: MulticenterBondId,
        key: MulticenterBondConstraintKey,
        constraint: Option<MulticenterBondConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreNoncovalentBondConstraints {
        key: NoncovalentBondConstraintKey,
        constraints: Vec<(NoncovalentBondId, Option<NoncovalentBondConstraintForm>)>,
    },
    RestoreNoncovalentBondConstraint {
        id: NoncovalentBondId,
        key: NoncovalentBondConstraintKey,
        constraint: Option<NoncovalentBondConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreStereoAtomConstraints {
        key: StereoAtomConstraintKey,
        constraints: Vec<(StereoAtomId, Option<StereoAtomConstraintForm>)>,
    },
    RestoreStereoAtomConstraint {
        id: StereoAtomId,
        key: StereoAtomConstraintKey,
        constraint: Option<StereoAtomConstraintForm>,
    },
    /// Accepted previous constraints, replayed in reverse order.
    RestoreStereoBondConstraints {
        key: StereoBondConstraintKey,
        constraints: Vec<(StereoBondId, Option<StereoBondConstraintForm>)>,
    },
    RestoreStereoBondConstraint {
        id: StereoBondId,
        key: StereoBondConstraintKey,
        constraint: Option<StereoBondConstraintForm>,
    },
    RemoveAddedMoleculeConstraint {
        position: usize,
    },
    RestoreMoleculeConstraints(CascadedConstraints),
}

impl Undo {
    pub fn id_compaction(&self) -> Option<&MoleculeCompaction> {
        match self {
            Self::RestoreRemovedTopology(removed) => Some(&removed.compaction),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    mod stereo;

    use std::collections::HashMap;

    use rstest::*;
    use umol_chem::element::Element;

    use super::super::boolean::BooleanForm;
    use super::super::constraint::{
        AromaticSystemConstraintsForm, AromaticValenceForm, AtomConstraintsForm,
        BondConstraintsForm, DativeBondConstraintsForm, MoleculeConstraint,
        MulticenterBondConstraintsForm, NoncovalentBondConstraintsForm, PathExpr,
        RelationalConstraint, RingScope, StereoAtomConstraintsForm, StereoBondConstraintsForm,
        StereogenicityForm,
    };
    use super::super::molecule::{Molecule, MoleculeEntries};
    use super::super::noncovalent::NoncovalentBondKind;
    use super::super::spin::UnpairedElectronsUpdate;
    use super::super::stereo::{
        StereoConfigurationForm, StereoConfigurationUpdate, StereoCoset, StereoKind, Stereogenicity,
    };
    use super::*;

    #[rstest]
    #[case::element(
        AtomFieldChange::Element {
            old: ElementForm::Lit(Element::C),
            new: ElementForm::Lit(Element::N),
        },
        AtomFieldKind::Element,
    )]
    #[case::isotope_mass(
        AtomFieldChange::IsotopeMass {
            old: IsotopeMassForm::Natural,
            new: IsotopeMassForm::Lit(13),
        },
        AtomFieldKind::IsotopeMass,
    )]
    #[case::charge(
        AtomFieldChange::Charge {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        AtomFieldKind::Charge,
    )]
    #[case::implicit_hydrogens(
        AtomFieldChange::ImplicitHydrogens {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        AtomFieldKind::ImplicitHydrogens,
    )]
    #[case::lone_pairs(
        AtomFieldChange::LonePairs {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        AtomFieldKind::LonePairs,
    )]
    #[case::unpaired_electrons(
        AtomFieldChange::UnpairedElectrons {
            old: UnpairedElectronsForm::default(),
            new: UnpairedElectronsForm::from((1_u8, 2_u8)),
        },
        AtomFieldKind::UnpairedElectrons,
    )]
    fn test_atom_field_change_kind(
        #[case] change: AtomFieldChange,
        #[case] expected: AtomFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::element(
        AtomFieldChange::Element {
            old: ElementForm::Lit(Element::C),
            new: ElementForm::Lit(Element::N),
        },
        AtomFieldChange::Element {
            old: ElementForm::Lit(Element::N),
            new: ElementForm::Lit(Element::C),
        },
    )]
    #[case::charge(
        AtomFieldChange::Charge {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        AtomFieldChange::Charge {
            old: NumForm::Lit(1),
            new: NumForm::Lit(0),
        },
    )]
    fn test_atom_field_change_inverse(
        #[case] input: AtomFieldChange,
        #[case] expected: AtomFieldChange,
    ) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    #[case::order(
        DativeBondFieldChange::Order {
            old: NumForm::Lit(1),
            new: NumForm::Lit(2),
        },
        DativeBondFieldKind::Order,
    )]
    fn test_dative_bond_field_change_kind(
        #[case] change: DativeBondFieldChange,
        #[case] expected: DativeBondFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::electrons(
        AromaticSystemFieldChange::Electrons {
            old: ElectronCountsForm::Lit(vec![1, 1]),
            new: ElectronCountsForm::Lit(vec![1, 2]),
        },
        AromaticSystemFieldKind::Electrons,
    )]
    #[case::charge(
        AromaticSystemFieldChange::Charge {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        AromaticSystemFieldKind::Charge,
    )]
    #[case::unpaired_electrons(
        AromaticSystemFieldChange::UnpairedElectrons {
            old: UnpairedElectronsForm::default(),
            new: UnpairedElectronsForm::from((1_u8, 2_u8)),
        },
        AromaticSystemFieldKind::UnpairedElectrons,
    )]
    fn test_aromatic_system_field_change_kind(
        #[case] change: AromaticSystemFieldChange,
        #[case] expected: AromaticSystemFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::electrons(
        MulticenterBondFieldChange::Electrons {
            old: ElectronCountsForm::Lit(vec![1, 1]),
            new: ElectronCountsForm::Lit(vec![1, 2]),
        },
        MulticenterBondFieldKind::Electrons,
    )]
    #[case::charge(
        MulticenterBondFieldChange::Charge {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        MulticenterBondFieldKind::Charge,
    )]
    #[case::unpaired_electrons(
        MulticenterBondFieldChange::UnpairedElectrons {
            old: UnpairedElectronsForm::default(),
            new: UnpairedElectronsForm::from((1_u8, 2_u8)),
        },
        MulticenterBondFieldKind::UnpairedElectrons,
    )]
    fn test_multicenter_bond_field_change_kind(
        #[case] change: MulticenterBondFieldChange,
        #[case] expected: MulticenterBondFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::kind(
        NoncovalentBondFieldChange::Kind {
            old: NoncovalentBondKindForm::Undetermined,
            new: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond),
        },
        NoncovalentBondFieldKind::Kind,
    )]
    fn test_noncovalent_bond_field_change_kind(
        #[case] change: NoncovalentBondFieldChange,
        #[case] expected: NoncovalentBondFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::configuration(
        StereoAtomFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        },
        StereoAtomFieldKind::Configuration,
    )]
    fn test_stereo_atom_field_change_kind(
        #[case] change: StereoAtomFieldChange,
        #[case] expected: StereoAtomFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::configuration(
        StereoAtomFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
        },
        StereoAtomFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            new: StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
        },
    )]
    fn test_stereo_atom_field_change_inverse(
        #[case] input: StereoAtomFieldChange,
        #[case] expected: StereoAtomFieldChange,
    ) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    #[case::configuration(
        StereoBondFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
        },
        StereoBondFieldKind::Configuration,
    )]
    fn test_stereo_bond_field_change_kind(
        #[case] change: StereoBondFieldChange,
        #[case] expected: StereoBondFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    #[case::configuration(
        StereoBondFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
            new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
        },
        StereoBondFieldChange::Configuration {
            old: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(1)),
            new: StereoConfigurationForm::kinded(StereoKind::CisTrans, StereoCoset::Lit(0)),
        },
    )]
    fn test_stereo_bond_field_change_inverse(
        #[case] input: StereoBondFieldChange,
        #[case] expected: StereoBondFieldChange,
    ) {
        assert_eq!(input.clone().inverse(), expected);
        assert_eq!(input.clone().inverse().inverse(), input);
    }

    #[rstest]
    fn test_edits_new() {
        let edits = Edits::new();
        assert!(edits.is_empty());
        assert_eq!(
            edits,
            Edits {
                edits: Vec::new(),
                created_atoms: 0,
                created_bonds: 0,
                created_dative_bonds: 0,
                created_aromatic_systems: 0,
                created_multicenter_bonds: 0,
                created_noncovalent_bonds: 0,
                created_stereo_atoms: 0,
                created_stereo_bonds: 0,
            },
        );
    }

    #[rstest]
    fn test_edits_add_methods() {
        let atom = AtomForm::from_element(Element::C);
        let bond = BondForm::from_order(1);
        let dative = DativeBondForm::default();
        let aromatic = AromaticSystemForm::default();
        let multicenter = MulticenterBondForm::default();
        let noncovalent = NoncovalentBondForm::default();
        let stereo_atom = StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0));
        let stereo_bond = StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0));
        let mut edits = Edits::new();

        assert_eq!(edits.add_atom(atom.clone()), AtomHandle::New(0));
        assert_eq!(
            edits.add_dative_bond(
                vec![AtomHandle::Id(AtomId(0))],
                AtomHandle::Id(AtomId(1)),
                dative.clone(),
            ),
            DativeBondHandle::New(0),
        );
        assert_eq!(
            edits.add_bond(AtomHandle::Id(AtomId(0)), AtomHandle::New(0), bond.clone(),),
            BondHandle::New(0),
        );
        assert_eq!(
            edits.add_aromatic_system(vec![AtomHandle::New(0)], aromatic.clone()),
            AromaticSystemHandle::New(0),
        );
        assert_eq!(
            edits.add_multicenter_bond(vec![AtomHandle::New(0)], multicenter.clone()),
            MulticenterBondHandle::New(0),
        );
        assert_eq!(
            edits.add_noncovalent_bond(
                [AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
                noncovalent.clone(),
            ),
            NoncovalentBondHandle::New(0),
        );
        assert_eq!(
            edits.add_stereo_atom(
                AtomHandle::New(0),
                vec![(AtomHandle::Id(AtomId(0)), StereoLigandKind::Atom)],
                stereo_atom.clone(),
            ),
            StereoAtomHandle::New(0),
        );
        assert_eq!(
            edits.add_stereo_bond(
                BondHandle::New(0),
                vec![(AtomHandle::New(0), StereoLigandKind::Atom)],
                stereo_bond.clone(),
            ),
            StereoBondHandle::New(0),
        );
        assert_eq!(
            edits.as_slice(),
            [
                Edit::AddAtoms { atoms: vec![atom] },
                Edit::AddDativeBond {
                    donors: vec![AtomHandle::Id(AtomId(0))],
                    acceptor: AtomHandle::Id(AtomId(1)),
                    attributes: dative,
                },
                Edit::AddBonds {
                    bonds: vec![AddBond {
                        endpoints: [AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
                        attributes: bond,
                    }],
                },
                Edit::AddAromaticSystem(Box::new(AddAromaticSystem {
                    atoms: vec![AtomHandle::New(0)],
                    attributes: aromatic,
                })),
                Edit::AddMulticenterBond(Box::new(AddMulticenterBond {
                    atoms: vec![AtomHandle::New(0)],
                    attributes: multicenter,
                })),
                Edit::AddNoncovalentBond {
                    atoms: [AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
                    attributes: noncovalent,
                },
                Edit::AddStereoAtom(Box::new(AddStereoAtom {
                    site: AtomHandle::New(0),
                    ligands: vec![(AtomHandle::Id(AtomId(0)), StereoLigandKind::Atom)],
                    attributes: stereo_atom,
                })),
                Edit::AddStereoBond(Box::new(AddStereoBond {
                    site: BondHandle::New(0),
                    ligands: vec![(AtomHandle::New(0), StereoLigandKind::Atom)],
                    attributes: stereo_bond,
                })),
            ],
        );
    }

    #[rstest]
    fn test_edits_add_atoms() {
        let carbon = AtomForm::from_element(Element::C);
        let nitrogen = AtomForm::from_element(Element::N);
        let oxygen = AtomForm::from_element(Element::O);
        let mut edits = Edits::new();

        assert_eq!(
            edits.add_atoms([carbon.clone(), nitrogen.clone()]),
            vec![AtomHandle::New(0), AtomHandle::New(1)],
        );
        assert_eq!(edits.add_atom(oxygen.clone()), AtomHandle::New(2));
        assert_eq!(
            edits.as_slice(),
            [
                Edit::AddAtoms {
                    atoms: vec![carbon, nitrogen],
                },
                Edit::AddAtoms {
                    atoms: vec![oxygen],
                },
            ],
        );
    }

    #[rstest]
    fn test_edits_add_bonds() {
        let single = BondForm::from_order(1);
        let double = BondForm::from_order(2);
        let triple = BondForm::from_order(3);
        let mut edits = Edits::new();
        let bonds = vec![
            AddBond {
                endpoints: [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                attributes: single.clone(),
            },
            AddBond {
                endpoints: [AtomHandle::Id(AtomId(1)), AtomHandle::Id(AtomId(2))],
                attributes: double.clone(),
            },
        ];

        assert_eq!(
            edits.add_bonds(bonds.clone()),
            vec![BondHandle::New(0), BondHandle::New(1)],
        );
        assert_eq!(
            edits.add_bond(
                AtomHandle::Id(AtomId(2)),
                AtomHandle::Id(AtomId(3)),
                triple.clone(),
            ),
            BondHandle::New(2),
        );
        assert_eq!(
            edits.as_slice(),
            [
                Edit::AddBonds { bonds },
                Edit::AddBonds {
                    bonds: vec![AddBond {
                        endpoints: [AtomHandle::Id(AtomId(2)), AtomHandle::Id(AtomId(3)),],
                        attributes: triple,
                    }],
                },
            ],
        );
    }

    #[rstest]
    fn test_edits_add_overlay_batches() {
        let mut edits = Edits::new();

        assert_eq!(
            edits.add_dative_bonds([
                (
                    vec![AtomHandle::Id(AtomId(0))],
                    AtomHandle::Id(AtomId(1)),
                    DativeBondForm::default(),
                ),
                (
                    vec![AtomHandle::Id(AtomId(1))],
                    AtomHandle::Id(AtomId(2)),
                    DativeBondForm::default(),
                ),
            ]),
            vec![DativeBondHandle::New(0), DativeBondHandle::New(1)],
        );
        assert_eq!(
            edits.add_aromatic_systems([
                (
                    vec![AtomHandle::Id(AtomId(0))],
                    AromaticSystemForm::default(),
                ),
                (
                    vec![AtomHandle::Id(AtomId(1))],
                    AromaticSystemForm::default(),
                ),
            ]),
            vec![AromaticSystemHandle::New(0), AromaticSystemHandle::New(1)],
        );
        assert_eq!(
            edits.add_multicenter_bonds([
                (
                    vec![AtomHandle::Id(AtomId(0))],
                    MulticenterBondForm::default(),
                ),
                (
                    vec![AtomHandle::Id(AtomId(1))],
                    MulticenterBondForm::default(),
                ),
            ]),
            vec![MulticenterBondHandle::New(0), MulticenterBondHandle::New(1)],
        );
        assert_eq!(
            edits.add_noncovalent_bonds([
                (
                    [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                    NoncovalentBondForm::default(),
                ),
                (
                    [AtomHandle::Id(AtomId(1)), AtomHandle::Id(AtomId(2))],
                    NoncovalentBondForm::default(),
                ),
            ]),
            vec![NoncovalentBondHandle::New(0), NoncovalentBondHandle::New(1),],
        );
        assert_eq!(
            edits.add_stereo_atoms([
                (
                    AtomHandle::Id(AtomId(0)),
                    Vec::new(),
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                ),
                (
                    AtomHandle::Id(AtomId(1)),
                    Vec::new(),
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                ),
            ]),
            vec![StereoAtomHandle::New(0), StereoAtomHandle::New(1)],
        );
        assert_eq!(
            edits.add_stereo_bonds([
                (
                    BondHandle::Id(BondId(0)),
                    Vec::new(),
                    StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
                ),
                (
                    BondHandle::Id(BondId(1)),
                    Vec::new(),
                    StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                ),
            ]),
            vec![StereoBondHandle::New(0), StereoBondHandle::New(1)],
        );
        assert_eq!(edits.len(), 12);
        assert_eq!(
            edits.iter().cloned().collect::<Vec<_>>(),
            vec![
                Edit::AddDativeBond {
                    donors: vec![AtomHandle::Id(AtomId(0))],
                    acceptor: AtomHandle::Id(AtomId(1)),
                    attributes: DativeBondForm::default(),
                },
                Edit::AddDativeBond {
                    donors: vec![AtomHandle::Id(AtomId(1))],
                    acceptor: AtomHandle::Id(AtomId(2)),
                    attributes: DativeBondForm::default(),
                },
                Edit::AddAromaticSystem(Box::new(AddAromaticSystem {
                    atoms: vec![AtomHandle::Id(AtomId(0))],
                    attributes: AromaticSystemForm::default(),
                })),
                Edit::AddAromaticSystem(Box::new(AddAromaticSystem {
                    atoms: vec![AtomHandle::Id(AtomId(1))],
                    attributes: AromaticSystemForm::default(),
                })),
                Edit::AddMulticenterBond(Box::new(AddMulticenterBond {
                    atoms: vec![AtomHandle::Id(AtomId(0))],
                    attributes: MulticenterBondForm::default(),
                })),
                Edit::AddMulticenterBond(Box::new(AddMulticenterBond {
                    atoms: vec![AtomHandle::Id(AtomId(1))],
                    attributes: MulticenterBondForm::default(),
                })),
                Edit::AddNoncovalentBond {
                    atoms: [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                    attributes: NoncovalentBondForm::default(),
                },
                Edit::AddNoncovalentBond {
                    atoms: [AtomHandle::Id(AtomId(1)), AtomHandle::Id(AtomId(2))],
                    attributes: NoncovalentBondForm::default(),
                },
                Edit::AddStereoAtom(Box::new(AddStereoAtom {
                    site: AtomHandle::Id(AtomId(0)),
                    ligands: Vec::new(),
                    attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                })),
                Edit::AddStereoAtom(Box::new(AddStereoAtom {
                    site: AtomHandle::Id(AtomId(1)),
                    ligands: Vec::new(),
                    attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
                })),
                Edit::AddStereoBond(Box::new(AddStereoBond {
                    site: BondHandle::Id(BondId(0)),
                    ligands: Vec::new(),
                    attributes: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
                })),
                Edit::AddStereoBond(Box::new(AddStereoBond {
                    site: BondHandle::Id(BondId(1)),
                    ligands: Vec::new(),
                    attributes: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
                })),
            ],
        );
    }

    #[rstest]
    fn test_edits_remove_topology() {
        let mut edits = Edits::new();
        edits.remove_atom(AtomHandle::Id(AtomId(0)));
        edits.remove_bond(BondHandle::New(0));
        edits.remove_topology(vec![AtomHandle::New(1)], vec![BondHandle::Id(BondId(2))]);
        edits.remove_topology_cascading(vec![AtomHandle::New(2)], vec![]);

        assert_eq!(
            edits.as_slice(),
            [
                Edit::RemoveTopology {
                    atoms: vec![AtomHandle::Id(AtomId(0))],
                    bonds: Vec::new(),
                },
                Edit::RemoveTopology {
                    atoms: Vec::new(),
                    bonds: vec![BondHandle::New(0)],
                },
                Edit::RemoveTopology {
                    atoms: vec![AtomHandle::New(1)],
                    bonds: vec![BondHandle::Id(BondId(2))],
                },
                Edit::RemoveTopologyCascading {
                    atoms: vec![AtomHandle::New(2)],
                    bonds: vec![]
                },
            ],
        );
    }

    #[rstest]
    fn test_edits_remove_overlays() {
        let mut edits = Edits::new();
        edits.remove_dative_bonds(vec![(
            DativeBondHandle::Id(DativeBondId(0)),
            vec![AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
            AtomHandle::Id(AtomId(2)),
            DativeBondForm::default(),
        )]);
        edits.remove_aromatic_systems(vec![(
            AromaticSystemHandle::New(0),
            vec![AtomHandle::Id(AtomId(0))],
            AromaticSystemForm::default(),
        )]);
        edits.remove_multicenter_bonds(vec![(
            MulticenterBondHandle::Id(MulticenterBondId(0)),
            vec![AtomHandle::Id(AtomId(0))],
            MulticenterBondForm::default(),
        )]);
        edits.remove_noncovalent_bonds(vec![(
            NoncovalentBondHandle::New(0),
            [AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
            NoncovalentBondForm::default(),
        )]);
        edits.remove_stereo_atoms(vec![(
            StereoAtomHandle::Id(StereoAtomId(0)),
            AtomHandle::Id(AtomId(0)),
            vec![(AtomHandle::New(0), StereoLigandKind::Atom)],
            StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
        )]);
        edits.remove_stereo_bonds(vec![(
            StereoBondHandle::New(0),
            BondHandle::Id(BondId(0)),
            vec![(AtomHandle::Id(AtomId(0)), StereoLigandKind::Atom)],
            StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
        )]);

        assert_eq!(
            edits.into_iter().collect::<Vec<_>>(),
            vec![
                Edit::RemoveDativeBonds {
                    removes: vec![(
                        DativeBondHandle::Id(DativeBondId(0)),
                        vec![AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
                        AtomHandle::Id(AtomId(2)),
                        DativeBondForm::default(),
                    )],
                },
                Edit::RemoveAromaticSystems {
                    removes: vec![(
                        AromaticSystemHandle::New(0),
                        vec![AtomHandle::Id(AtomId(0))],
                        AromaticSystemForm::default(),
                    )],
                },
                Edit::RemoveMulticenterBonds {
                    removes: vec![(
                        MulticenterBondHandle::Id(MulticenterBondId(0)),
                        vec![AtomHandle::Id(AtomId(0))],
                        MulticenterBondForm::default(),
                    )],
                },
                Edit::RemoveNoncovalentBonds {
                    removes: vec![(
                        NoncovalentBondHandle::New(0),
                        [AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
                        NoncovalentBondForm::default(),
                    )],
                },
                Edit::RemoveStereoAtoms {
                    removes: vec![(
                        StereoAtomHandle::Id(StereoAtomId(0)),
                        AtomHandle::Id(AtomId(0)),
                        vec![(AtomHandle::New(0), StereoLigandKind::Atom)],
                        StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
                    )],
                },
                Edit::RemoveStereoBonds {
                    removes: vec![(
                        StereoBondHandle::New(0),
                        BondHandle::Id(BondId(0)),
                        vec![(AtomHandle::Id(AtomId(0)), StereoLigandKind::Atom)],
                        StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
                    )],
                },
            ],
        );
    }

    #[rstest]
    fn test_edits_molecule_constraint() {
        let constraint = Constraint::Molecule(MoleculeConstraint::Connected);
        let mut edits = Edits::new();
        edits.add_molecule_constraint(constraint.clone().into());
        edits.remove_molecule_constraint(constraint.clone().into());

        assert_eq!(
            edits.as_slice(),
            [
                Edit::AddMoleculeConstraint {
                    constraint: Box::new(constraint.clone().into()),
                },
                Edit::RemoveMoleculeConstraint {
                    constraint: Box::new(constraint.into()),
                },
            ],
        );
    }

    #[rstest]
    fn test_edits_push() {
        let entry = Edit::AddAtoms {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
            ],
        };
        let mut edits = Edits::new();
        edits.push(entry.clone());
        let replacement = Edit::ReplaceAromaticSystemAtoms {
            id: AromaticSystemHandle::Id(AromaticSystemId(0)),
            old: vec![AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
            new: vec![AtomHandle::Id(AtomId(1)), AtomHandle::New(0)],
        };
        edits.push(replacement.clone());

        assert_eq!(
            edits.add_atom(AtomForm::from_element(Element::O)),
            AtomHandle::New(2)
        );
        assert_eq!(edits.as_slice()[0], entry);
        assert_eq!(edits.as_slice()[1], replacement);
    }

    #[rstest]
    fn test_edits_from_iter() {
        let entries = vec![
            Edit::AddAtoms {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                ],
            },
            Edit::AddBonds {
                bonds: vec![
                    AddBond {
                        endpoints: [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                        attributes: BondForm::from_order(1),
                    },
                    AddBond {
                        endpoints: [AtomHandle::Id(AtomId(1)), AtomHandle::Id(AtomId(2))],
                        attributes: BondForm::from_order(1),
                    },
                ],
            },
            Edit::AddDativeBond {
                donors: Vec::new(),
                acceptor: AtomHandle::Id(AtomId(0)),
                attributes: DativeBondForm::default(),
            },
            Edit::AddAromaticSystem(Box::new(AddAromaticSystem {
                atoms: Vec::new(),
                attributes: AromaticSystemForm::default(),
            })),
            Edit::AddMulticenterBond(Box::new(AddMulticenterBond {
                atoms: Vec::new(),
                attributes: MulticenterBondForm::default(),
            })),
            Edit::AddNoncovalentBond {
                atoms: [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                attributes: NoncovalentBondForm::default(),
            },
            Edit::AddStereoAtom(Box::new(AddStereoAtom {
                site: AtomHandle::Id(AtomId(0)),
                ligands: Vec::new(),
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            })),
            Edit::AddStereoBond(Box::new(AddStereoBond {
                site: BondHandle::Id(BondId(0)),
                ligands: Vec::new(),
                attributes: StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
            })),
        ];
        let mut edits: Edits = entries.clone().into_iter().collect();

        assert_eq!(edits.as_slice(), entries);
        assert_eq!(edits.add_atom(AtomForm::default()), AtomHandle::New(2));
        assert_eq!(
            edits.add_bond(
                AtomHandle::Id(AtomId(0)),
                AtomHandle::Id(AtomId(1)),
                BondForm::default(),
            ),
            BondHandle::New(2),
        );
        assert_eq!(
            edits.add_dative_bond(
                Vec::new(),
                AtomHandle::Id(AtomId(0)),
                DativeBondForm::default(),
            ),
            DativeBondHandle::New(1),
        );
        assert_eq!(
            edits.add_aromatic_system(Vec::new(), AromaticSystemForm::default()),
            AromaticSystemHandle::New(1),
        );
        assert_eq!(
            edits.add_multicenter_bond(Vec::new(), MulticenterBondForm::default()),
            MulticenterBondHandle::New(1),
        );
        assert_eq!(
            edits.add_noncovalent_bond(
                [AtomHandle::Id(AtomId(0)), AtomHandle::Id(AtomId(1))],
                NoncovalentBondForm::default(),
            ),
            NoncovalentBondHandle::New(1),
        );
        assert_eq!(
            edits.add_stereo_atom(
                AtomHandle::Id(AtomId(0)),
                Vec::new(),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0)),
            ),
            StereoAtomHandle::New(1),
        );
        assert_eq!(
            edits.add_stereo_bond(
                BondHandle::Id(BondId(0)),
                Vec::new(),
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0)),
            ),
            StereoBondHandle::New(1),
        );
    }

    #[rstest]
    fn test_edits_iter() {
        let entries = vec![
            Edit::RemoveTopology {
                atoms: vec![AtomHandle::Id(AtomId(0))],
                bonds: Vec::new(),
            },
            Edit::AddMoleculeConstraint {
                constraint: Box::new(Constraint::Molecule(MoleculeConstraint::Connected).into()),
            },
        ];
        let edits: Edits = entries.clone().into_iter().collect();

        assert!(!edits.is_empty());
        assert_eq!(edits.len(), 2);
        assert_eq!(edits.as_slice(), entries);
        assert_eq!(edits.iter().cloned().collect::<Vec<_>>(), entries);
        assert_eq!(edits.into_iter().collect::<Vec<_>>(), entries);
    }

    #[rstest]
    fn test_edits_update_atom() {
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
        let mut edits = Edits::new();
        edits.update_atom(AtomHandle::Id(AtomId(7)), &current, &update);

        assert_eq!(
            edits.as_slice(),
            [
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::Element {
                        old: ElementForm::Lit(Element::C),
                        new: ElementForm::Lit(Element::N),
                    },
                },
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::IsotopeMass {
                        old: IsotopeMassForm::Lit(12),
                        new: IsotopeMassForm::Lit(13),
                    },
                },
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::Charge {
                        old: NumForm::Lit(0),
                        new: NumForm::Lit(1),
                    },
                },
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: NumForm::Lit(4),
                        new: NumForm::Lit(3),
                    },
                },
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::LonePairs {
                        old: NumForm::Lit(0),
                        new: NumForm::Lit(1),
                    },
                },
                Edit::ModifyAtomField {
                    id: AtomHandle::Id(AtomId(7)),
                    change: AtomFieldChange::UnpairedElectrons {
                        old: UnpairedElectronsForm::from((2_u8, 3_u8)),
                        new: UnpairedElectronsForm::from((2_u8, 1_u8)),
                    },
                },
                Edit::ModifyAtomConstraint {
                    id: AtomHandle::Id(AtomId(7)),
                    old: Some(AtomConstraintForm::valence(4_i64)),
                    new: None,
                },
                Edit::ModifyAtomConstraint {
                    id: AtomHandle::Id(AtomId(7)),
                    old: None,
                    new: Some(AtomConstraintForm::degree(2_i64)),
                },
            ]
        );

        let expected = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![current.clone()],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_atom(AtomHandle::Id(AtomId(0)), &current, &update);
        editor
            .apply(applied_edits)
            .expect("atom update edits should apply");

        assert_eq!(editor.atom(AtomId(0)).attributes(), &expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(AtomForm::from_element(Element::C), AtomUpdate::default())]
    #[case::normalized_field(AtomForm::from_element(Element::C).with_charge(1_i64), AtomUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(AtomForm::from_element(Element::C), AtomUpdate { constraints: AtomConstraintsForm::from(AtomConstraintForm::valence(NumForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_atom_identity(#[case] current: AtomForm, #[case] update: AtomUpdate) {
        let mut edits = Edits::new();
        edits.update_atom(AtomHandle::Id(AtomId(0)), &current, &update);

        assert_eq!(edits, Edits::new());
    }

    #[rstest]
    fn test_edits_update_bond() {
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
        let mut edits = Edits::new();
        edits.update_bond(BondHandle::Id(BondId(7)), &current, &update);

        assert_eq!(
            edits.as_slice(),
            [
                Edit::ModifyBondField {
                    id: BondHandle::Id(BondId(7)),
                    change: BondFieldChange::Order {
                        old: NumForm::Lit(1),
                        new: NumForm::Lit(2),
                    },
                },
                Edit::ModifyBondField {
                    id: BondHandle::Id(BondId(7)),
                    change: BondFieldChange::Charge {
                        old: NumForm::Lit(0),
                        new: NumForm::Undetermined,
                    },
                },
                Edit::ModifyBondField {
                    id: BondHandle::Id(BondId(7)),
                    change: BondFieldChange::UnpairedElectrons {
                        old: UnpairedElectronsForm::from((2_u8, 3_u8)),
                        new: UnpairedElectronsForm::from((2_u8, 1_u8)),
                    },
                },
                Edit::ModifyBondConstraint {
                    id: BondHandle::Id(BondId(7)),
                    old: None,
                    new: Some(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
                },
                Edit::ModifyBondConstraint {
                    id: BondHandle::Id(BondId(7)),
                    old: Some(BondConstraintForm::ring_membership(
                        RingScope::Size(6),
                        1_i64,
                    )),
                    new: None,
                },
            ]
        );

        let expected = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            bonds: vec![(AtomId(0), AtomId(1), current.clone())],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_bond(BondHandle::Id(BondId(0)), &current, &update);
        editor
            .apply(applied_edits)
            .expect("bond update edits should apply");

        assert_eq!(editor.bond(BondId(0)).attributes(), &expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(BondForm::from_order(1), BondUpdate::default())]
    #[case::normalized_field(BondForm::from_order(1).with_charge(1_i64), BondUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(BondForm::from_order(1), BondUpdate { constraints: BondConstraintsForm::from(BondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_bond_identity(#[case] current: BondForm, #[case] update: BondUpdate) {
        let mut edits = Edits::new();
        edits.update_bond(BondHandle::Id(BondId(0)), &current, &update);

        assert_eq!(edits, Edits::new());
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
            Edit::ModifyDativeBondField {
                id: DativeBondHandle::Id(DativeBondId(7)),
                change: DativeBondFieldChange::Order { old: NumForm::Lit(1), new: NumForm::Lit(2) },
            },
            Edit::ModifyDativeBondConstraint {
                id: DativeBondHandle::Id(DativeBondId(7)),
                old: None,
                new: Some(DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            },
            Edit::ModifyDativeBondConstraint {
                id: DativeBondHandle::Id(DativeBondId(7)),
                old: Some(DativeBondConstraintForm::ring_membership(RingScope::Size(6), 1_i64)),
                new: None,
            },
        ],
    )]
    fn test_edits_update_dative_bond(
        #[case] current: DativeBondForm,
        #[case] update: DativeBondUpdate,
        #[case] expected: Vec<Edit>,
    ) {
        let mut edits = Edits::new();
        edits.update_dative_bond(
            DativeBondHandle::Id(DativeBondId(7)),
            &current,
            &update,
        );

        assert_eq!(edits.as_slice(), expected);

        let expected_attributes = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            dative: vec![(vec![AtomId(0)], AtomId(1), current.clone())],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_dative_bond(
            DativeBondHandle::Id(DativeBondId(0)),
            &current,
            &update,
        );
        editor
            .apply(applied_edits)
            .expect("dative-bond update edits should apply");

        assert_eq!(
            editor.dative_bond(DativeBondId(0)).attributes(),
            &expected_attributes
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(DativeBondForm::from_order(1), DativeBondUpdate::default())]
    #[case::normalized_field(DativeBondForm::from_order(1), DativeBondUpdate { order: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(DativeBondForm::from_order(1), DativeBondUpdate { constraints: DativeBondConstraintsForm::from(DativeBondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_dative_bond_identity(
        #[case] current: DativeBondForm,
        #[case] update: DativeBondUpdate,
    ) {
        let mut edits = Edits::new();
        edits.update_dative_bond(
            DativeBondHandle::Id(DativeBondId(0)),
            &current,
            &update,
        );

        assert_eq!(edits, Edits::new());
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
            Edit::ModifyAromaticSystemField {
                id: AromaticSystemHandle::Id(AromaticSystemId(7)),
                change: AromaticSystemFieldChange::Electrons { old: ElectronCountsForm::Lit(vec![1, 1, 1]), new: ElectronCountsForm::Lit(vec![2, 2, 2]) },
            },
            Edit::ModifyAromaticSystemField {
                id: AromaticSystemHandle::Id(AromaticSystemId(7)),
                change: AromaticSystemFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Undetermined },
            },
            Edit::ModifyAromaticSystemField {
                id: AromaticSystemHandle::Id(AromaticSystemId(7)),
                change: AromaticSystemFieldChange::UnpairedElectrons { old: UnpairedElectronsForm::from((2_u8, 3_u8)), new: UnpairedElectronsForm::from((2_u8, 1_u8)) },
            },
            Edit::ModifyAromaticSystemConstraint {
                id: AromaticSystemHandle::Id(AromaticSystemId(7)),
                old: Some(AromaticSystemConstraintForm::electron_count(6_i64)),
                new: None,
            },
        ],
    )]
    fn test_edits_update_aromatic_system(
        #[case] current: AromaticSystemForm,
        #[case] update: AromaticSystemUpdate,
        #[case] expected: Vec<Edit>,
    ) {
        let mut edits = Edits::new();
        edits.update_aromatic_system(
            AromaticSystemHandle::Id(AromaticSystemId(7)),
            &current,
            &update,
        );

        assert_eq!(edits.as_slice(), expected);

        let expected_attributes = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::default(),
                AtomForm::default(),
                AtomForm::default(),
            ],
            aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], current.clone())],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_aromatic_system(
            AromaticSystemHandle::Id(AromaticSystemId(0)),
            &current,
            &update,
        );
        editor
            .apply(applied_edits)
            .expect("aromatic-system update edits should apply");

        assert_eq!(
            editor.aromatic_system(AromaticSystemId(0)).attributes(),
            &expected_attributes,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(AromaticSystemForm::from_electrons(vec![1, 1, 1]), AromaticSystemUpdate::default())]
    #[case::normalized_field(AromaticSystemForm::from_electrons(vec![1, 1, 1]).with_charge(1_i64), AromaticSystemUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(AromaticSystemForm::from_electrons(vec![1, 1, 1]), AromaticSystemUpdate { constraints: AromaticSystemConstraintsForm::from(AromaticSystemConstraintForm::electron_count(NumForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_aromatic_system_identity(
        #[case] current: AromaticSystemForm,
        #[case] update: AromaticSystemUpdate,
    ) {
        let mut edits = Edits::new();
        edits.update_aromatic_system(
            AromaticSystemHandle::Id(AromaticSystemId(0)),
            &current,
            &update,
        );

        assert_eq!(edits, Edits::new());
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
            Edit::ModifyMulticenterBondField {
                id: MulticenterBondHandle::Id(MulticenterBondId(7)),
                change: MulticenterBondFieldChange::Electrons { old: ElectronCountsForm::Lit(vec![1, 1, 1]), new: ElectronCountsForm::Lit(vec![2, 2, 2]) },
            },
            Edit::ModifyMulticenterBondField {
                id: MulticenterBondHandle::Id(MulticenterBondId(7)),
                change: MulticenterBondFieldChange::Charge { old: NumForm::Lit(0), new: NumForm::Undetermined },
            },
            Edit::ModifyMulticenterBondField {
                id: MulticenterBondHandle::Id(MulticenterBondId(7)),
                change: MulticenterBondFieldChange::UnpairedElectrons { old: UnpairedElectronsForm::from((2_u8, 3_u8)), new: UnpairedElectronsForm::from((2_u8, 1_u8)) },
            },
            Edit::ModifyMulticenterBondConstraint {
                id: MulticenterBondHandle::Id(MulticenterBondId(7)),
                old: Some(MulticenterBondConstraintForm::electron_count(6_i64)),
                new: None,
            },
        ],
    )]
    fn test_edits_update_multicenter_bond(
        #[case] current: MulticenterBondForm,
        #[case] update: MulticenterBondUpdate,
        #[case] expected: Vec<Edit>,
    ) {
        let mut edits = Edits::new();
        edits.update_multicenter_bond(
            MulticenterBondHandle::Id(MulticenterBondId(7)),
            &current,
            &update,
        );

        assert_eq!(edits.as_slice(), expected);

        let expected_attributes = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::default(),
                AtomForm::default(),
                AtomForm::default(),
            ],
            multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], current.clone())],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_multicenter_bond(
            MulticenterBondHandle::Id(MulticenterBondId(0)),
            &current,
            &update,
        );
        editor
            .apply(applied_edits)
            .expect("multicenter-bond update edits should apply");

        assert_eq!(
            editor.multicenter_bond(MulticenterBondId(0)).attributes(),
            &expected_attributes,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(MulticenterBondForm::from_electrons(vec![1, 1, 1]), MulticenterBondUpdate::default())]
    #[case::normalized_field(MulticenterBondForm::from_electrons(vec![1, 1, 1]).with_charge(1_i64), MulticenterBondUpdate { charge: Some(NumForm::lit_set([1])), ..Default::default() })]
    #[case::absent_constraint_removal(MulticenterBondForm::from_electrons(vec![1, 1, 1]), MulticenterBondUpdate { constraints: MulticenterBondConstraintsForm::from(MulticenterBondConstraintForm::electron_count(NumForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_multicenter_bond_identity(
        #[case] current: MulticenterBondForm,
        #[case] update: MulticenterBondUpdate,
    ) {
        let mut edits = Edits::new();
        edits.update_multicenter_bond(
            MulticenterBondHandle::Id(MulticenterBondId(0)),
            &current,
            &update,
        );

        assert_eq!(edits, Edits::new());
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
            Edit::ModifyNoncovalentBondField {
                id: NoncovalentBondHandle::Id(NoncovalentBondId(7)),
                change: NoncovalentBondFieldChange::Kind { old: NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond), new: NoncovalentBondKindForm::Undetermined },
            },
            Edit::ModifyNoncovalentBondConstraint {
                id: NoncovalentBondHandle::Id(NoncovalentBondId(7)),
                old: Some(NoncovalentBondConstraintForm::intramolecular(true)),
                new: None,
            },
        ],
    )]
    fn test_edits_update_noncovalent_bond(
        #[case] current: NoncovalentBondForm,
        #[case] update: NoncovalentBondUpdate,
        #[case] expected: Vec<Edit>,
    ) {
        let mut edits = Edits::new();
        edits.update_noncovalent_bond(
            NoncovalentBondHandle::Id(NoncovalentBondId(7)),
            &current,
            &update,
        );

        assert_eq!(edits.as_slice(), expected);

        let expected_attributes = current.update(&update);
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            noncovalent: vec![([AtomId(0), AtomId(1)], current.clone())],
            ..Default::default()
        });
        let mut editor = molecule.edit();
        let mut applied_edits = Edits::new();
        applied_edits.update_noncovalent_bond(
            NoncovalentBondHandle::Id(NoncovalentBondId(0)),
            &current,
            &update,
        );
        editor
            .apply(applied_edits)
            .expect("noncovalent-bond update edits should apply");

        assert_eq!(
            editor.noncovalent_bond(NoncovalentBondId(0)).attributes(),
            &expected_attributes,
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate::default())]
    #[case::same_kind(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate { kind: Some(NoncovalentBondKindForm::Lit(NoncovalentBondKind::HydrogenBond)), ..Default::default() })]
    #[case::absent_constraint_removal(NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond), NoncovalentBondUpdate { constraints: NoncovalentBondConstraintsForm::from(NoncovalentBondConstraintForm::intramolecular(BooleanForm::Undetermined)), ..Default::default() })]
    fn test_edits_update_noncovalent_bond_identity(
        #[case] current: NoncovalentBondForm,
        #[case] update: NoncovalentBondUpdate,
    ) {
        let mut edits = Edits::new();
        edits.update_noncovalent_bond(
            NoncovalentBondHandle::Id(NoncovalentBondId(0)),
            &current,
            &update,
        );

        assert_eq!(edits, Edits::new());
    }

    #[rstest]
    #[case::order(
        BondFieldChange::Order {
            old: NumForm::Lit(1),
            new: NumForm::Lit(2),
        },
        BondFieldKind::Order,
    )]
    #[case::charge(
        BondFieldChange::Charge {
            old: NumForm::Lit(0),
            new: NumForm::Lit(1),
        },
        BondFieldKind::Charge,
    )]
    #[case::unpaired_electrons(
        BondFieldChange::UnpairedElectrons {
            old: UnpairedElectronsForm::default(),
            new: UnpairedElectronsForm::from((1_u8, 2_u8)),
        },
        BondFieldKind::UnpairedElectrons,
    )]
    fn test_bond_field_change_kind(
        #[case] change: BondFieldChange,
        #[case] expected: BondFieldKind,
    ) {
        assert_eq!(change.kind(), expected);
    }

    #[rstest]
    fn test_bond_field_change_inverse() {
        let change = BondFieldChange::Order {
            old: NumForm::Lit(1),
            new: NumForm::Lit(2),
        };
        assert_eq!(
            change.clone().inverse(),
            BondFieldChange::Order {
                old: NumForm::Lit(2),
                new: NumForm::Lit(1),
            },
        );
        assert_eq!(change.clone().inverse().inverse(), change);
    }

    #[rstest]
    #[case::atom(Entity::Atom(AtomId(1)), EntityHandle::Atom(AtomHandle::Id(AtomId(1))))]
    #[case::bond(Entity::Bond(BondId(2)), EntityHandle::Bond(BondHandle::Id(BondId(2))))]
    #[case::dative_bond(
        Entity::DativeBond(DativeBondId(3)),
        EntityHandle::DativeBond(DativeBondHandle::Id(DativeBondId(3)))
    )]
    #[case::aromatic_system(
        Entity::AromaticSystem(AromaticSystemId(4)),
        EntityHandle::AromaticSystem(AromaticSystemHandle::Id(AromaticSystemId(4)))
    )]
    #[case::multicenter_bond(
        Entity::MulticenterBond(MulticenterBondId(5)),
        EntityHandle::MulticenterBond(MulticenterBondHandle::Id(MulticenterBondId(5)))
    )]
    #[case::noncovalent_bond(
        Entity::NoncovalentBond(NoncovalentBondId(6)),
        EntityHandle::NoncovalentBond(NoncovalentBondHandle::Id(NoncovalentBondId(6)))
    )]
    #[case::stereo_atom(
        Entity::StereoAtom(StereoAtomId(7)),
        EntityHandle::StereoAtom(StereoAtomHandle::Id(StereoAtomId(7)))
    )]
    #[case::stereo_bond(
        Entity::StereoBond(StereoBondId(8)),
        EntityHandle::StereoBond(StereoBondHandle::Id(StereoBondId(8)))
    )]
    fn test_entity_handle_from(#[case] input: Entity, #[case] expected: EntityHandle) {
        assert_eq!(EntityHandle::from(input), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_leaf(
        Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
        vec![(Entity::Atom(AtomId(7)), EntityHandle::Atom(AtomHandle::New(2)))],
        ConstraintEdit {
            constraint: Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3_i64)),
            atoms: vec![AtomHandle::New(2)], bonds: vec![], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::logical_shared_handle(
        Constraint::Or(vec![
            Constraint::And(vec![
                Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
                Constraint::Atom(AtomId(7), AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(2)))),
            ]),
            Constraint::And(vec![
                Constraint::Atom(AtomId(9), AtomConstraintForm::valence(2_i64)),
                Constraint::Not(Box::new(Constraint::Atom(AtomId(9), AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(1)))))),
            ]),
        ]),
        vec![
            (Entity::Atom(AtomId(7)), EntityHandle::Atom(AtomHandle::New(0))),
            (Entity::Atom(AtomId(9)), EntityHandle::Atom(AtomHandle::New(0))),
        ],
        ConstraintEdit {
            constraint: Constraint::Or(vec![
                Constraint::And(vec![
                    Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3_i64)),
                    Constraint::Atom(AtomId(0), AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(2)))),
                ]),
                Constraint::And(vec![
                    Constraint::Atom(AtomId(0), AtomConstraintForm::valence(2_i64)),
                    Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(1)))))),
                ]),
            ]),
            atoms: vec![AtomHandle::New(0)], bonds: vec![], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::relational_explicit(
        Constraint::Relational(RelationalConstraint::DativeBondParallels {
            dative: DativeBondId(5), parallel: BondId(8),
        }),
        vec![
            (Entity::DativeBond(DativeBondId(5)), EntityHandle::DativeBond(DativeBondHandle::New(1))),
            (Entity::Bond(BondId(8)), EntityHandle::Bond(BondHandle::Id(BondId(3)))),
        ],
        ConstraintEdit {
            constraint: Constraint::Relational(RelationalConstraint::DativeBondParallels {
                dative: DativeBondId(0), parallel: BondId(0),
            }),
            atoms: vec![], bonds: vec![BondHandle::Id(BondId(3))], dative_bonds: vec![DativeBondHandle::New(1)], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::relational_quantified(
        Constraint::Relational(RelationalConstraint::DativeBondAllDonors {
            bond: DativeBondId(5), predicate: Box::new(AtomConstraintForm::valence(3_i64)),
        }),
        vec![(Entity::DativeBond(DativeBondId(5)), EntityHandle::DativeBond(DativeBondHandle::New(1)))],
        ConstraintEdit {
            constraint: Constraint::Relational(RelationalConstraint::DativeBondAllDonors {
                bond: DativeBondId(0), predicate: Box::new(AtomConstraintForm::valence(3_i64)),
            }),
            atoms: vec![], bonds: vec![], dative_bonds: vec![DativeBondHandle::New(1)], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::all_entity_leaves(
        Constraint::And(vec![
            Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
            Constraint::Bond(BondId(8), BondConstraintForm::aromatic(true)),
            Constraint::DativeBond(DativeBondId(9), DativeBondConstraintForm::aromatic(true)),
            Constraint::AromaticSystem(AromaticSystemId(10), AromaticSystemConstraintForm::electron_count(6_i64)),
            Constraint::MulticenterBond(MulticenterBondId(11), MulticenterBondConstraintForm::electron_count(2_i64)),
            Constraint::NoncovalentBond(NoncovalentBondId(12), NoncovalentBondConstraintForm::intramolecular(true)),
            Constraint::StereoAtom(StereoAtomId(13), StereoKind::Tetrahedral, StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
            Constraint::StereoBond(StereoBondId(14), StereoKind::CisTrans, StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
        ]),
        vec![
            (Entity::Atom(AtomId(7)), EntityHandle::Atom(AtomHandle::New(0))),
            (Entity::Bond(BondId(8)), EntityHandle::Bond(BondHandle::New(1))),
            (Entity::DativeBond(DativeBondId(9)), EntityHandle::DativeBond(DativeBondHandle::New(2))),
            (Entity::AromaticSystem(AromaticSystemId(10)), EntityHandle::AromaticSystem(AromaticSystemHandle::New(3))),
            (Entity::MulticenterBond(MulticenterBondId(11)), EntityHandle::MulticenterBond(MulticenterBondHandle::New(4))),
            (Entity::NoncovalentBond(NoncovalentBondId(12)), EntityHandle::NoncovalentBond(NoncovalentBondHandle::New(5))),
            (Entity::StereoAtom(StereoAtomId(13)), EntityHandle::StereoAtom(StereoAtomHandle::New(6))),
            (Entity::StereoBond(StereoBondId(14)), EntityHandle::StereoBond(StereoBondHandle::New(7))),
        ],
        ConstraintEdit {
            constraint: Constraint::And(vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3_i64)),
                Constraint::Bond(BondId(0), BondConstraintForm::aromatic(true)),
                Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(true)),
                Constraint::AromaticSystem(AromaticSystemId(0), AromaticSystemConstraintForm::electron_count(6_i64)),
                Constraint::MulticenterBond(MulticenterBondId(0), MulticenterBondConstraintForm::electron_count(2_i64)),
                Constraint::NoncovalentBond(NoncovalentBondId(0), NoncovalentBondConstraintForm::intramolecular(true)),
                Constraint::StereoAtom(StereoAtomId(0), StereoKind::Tetrahedral, StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
                Constraint::StereoBond(StereoBondId(0), StereoKind::CisTrans, StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)),
            ]),
            atoms: vec![AtomHandle::New(0)], bonds: vec![BondHandle::New(1)], dative_bonds: vec![DativeBondHandle::New(2)], aromatic_systems: vec![AromaticSystemHandle::New(3)],
            multicenter_bonds: vec![MulticenterBondHandle::New(4)], noncovalent_bonds: vec![NoncovalentBondHandle::New(5)], stereo_atoms: vec![StereoAtomHandle::New(6)], stereo_bonds: vec![StereoBondHandle::New(7)],
        },
    )]
    #[case::molecule_subsets(
        Constraint::And(vec![
            Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(7), AtomId(9)]), sum: NumForm::Lit(0) }),
            Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(4)]), sum: NumForm::Lit(2) }),
        ]),
        vec![
            (Entity::Atom(AtomId(7)), EntityHandle::Atom(AtomHandle::New(0))),
            (Entity::Atom(AtomId(9)), EntityHandle::Atom(AtomHandle::Id(AtomId(2)))),
            (Entity::Bond(BondId(4)), EntityHandle::Bond(BondHandle::New(1))),
        ],
        ConstraintEdit {
            constraint: Constraint::And(vec![
                Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(0) }),
                Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0)]), sum: NumForm::Lit(2) }),
            ]),
            atoms: vec![AtomHandle::New(0), AtomHandle::Id(AtomId(2))], bonds: vec![BondHandle::New(1)], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::molecule_connected(
        Constraint::Molecule(MoleculeConstraint::Connected),
        vec![],
        ConstraintEdit {
            constraint: Constraint::Molecule(MoleculeConstraint::Connected),
            atoms: vec![], bonds: vec![], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::molecule_path(
        Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(2),
            end: AtomId(0),
            expr: PathExpr::bond(BondForm::from_order(1)),
        }),
        vec![
            (Entity::Atom(AtomId(0)), EntityHandle::Atom(AtomHandle::Id(AtomId(0)))),
            (Entity::Atom(AtomId(2)), EntityHandle::Atom(AtomHandle::New(0))),
        ],
        ConstraintEdit {
            constraint: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(1),
                end: AtomId(0),
                expr: PathExpr::bond(BondForm::from_order(1)),
            }),
            atoms: vec![AtomHandle::Id(AtomId(0)), AtomHandle::New(0)],
            bonds: vec![], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    fn test_constraint_edit_new(
        #[case] input: Constraint,
        #[case] mappings: Vec<(Entity, EntityHandle)>,
        #[case] expected: ConstraintEdit,
    ) {
        let mappings: HashMap<_, _> = mappings.into_iter().collect();

        assert_eq!(
            ConstraintEdit::new(input, |entity| Some(mappings[&entity].clone())),
            Ok(expected),
        );
    }

    #[rstest]
    #[case::atom_as_bond(
        Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
        Some(EntityHandle::Bond(BondHandle::New(0))),
        ConstraintEditError::HandleKindMismatch {
            entity: Entity::Atom(AtomId(7)),
            actual: EntityKind::Bond,
        },
    )]
    #[case::missing(
        Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
        None,
        ConstraintEditError::MissingHandle {
            entity: Entity::Atom(AtomId(7)),
        },
    )]
    fn test_constraint_edit_new_error(
        #[case] input: Constraint,
        #[case] handle: Option<EntityHandle>,
        #[case] expected: ConstraintEditError,
    ) {
        assert_eq!(
            ConstraintEdit::new(input, |_| handle.clone()),
            Err(expected)
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_leaf(
        Constraint::Atom(AtomId(7), AtomConstraintForm::valence(3_i64)),
        ConstraintEdit {
            constraint: Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3_i64)),
            atoms: vec![AtomHandle::Id(AtomId(7))], bonds: vec![], dative_bonds: vec![], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    #[case::relational(
        Constraint::Relational(RelationalConstraint::DativeBondParallels {
            dative: DativeBondId(5), parallel: BondId(8),
        }),
        ConstraintEdit {
            constraint: Constraint::Relational(RelationalConstraint::DativeBondParallels {
                dative: DativeBondId(0), parallel: BondId(0),
            }),
            atoms: vec![], bonds: vec![BondHandle::Id(BondId(8))], dative_bonds: vec![DativeBondHandle::Id(DativeBondId(5))], aromatic_systems: vec![],
            multicenter_bonds: vec![], noncovalent_bonds: vec![], stereo_atoms: vec![], stereo_bonds: vec![],
        },
    )]
    fn test_constraint_edit_from(#[case] input: Constraint, #[case] expected: ConstraintEdit) {
        assert_eq!(ConstraintEdit::from(input), expected);
    }

    #[fixture]
    fn constraint_edit() -> ConstraintEdit {
        ConstraintEdit {
            constraint: Constraint::And(vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3_i64)),
                Constraint::Bond(BondId(0), BondConstraintForm::aromatic(true)),
                Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(true)),
                Constraint::AromaticSystem(
                    AromaticSystemId(0),
                    AromaticSystemConstraintForm::electron_count(6_i64),
                ),
                Constraint::MulticenterBond(
                    MulticenterBondId(0),
                    MulticenterBondConstraintForm::electron_count(2_i64),
                ),
                Constraint::NoncovalentBond(
                    NoncovalentBondId(0),
                    NoncovalentBondConstraintForm::intramolecular(true),
                ),
                Constraint::StereoAtom(
                    StereoAtomId(0),
                    StereoKind::Tetrahedral,
                    StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined),
                ),
                Constraint::StereoBond(
                    StereoBondId(0),
                    StereoKind::CisTrans,
                    StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined),
                ),
                Constraint::Or(vec![
                    Constraint::Not(Box::new(Constraint::Relational(
                        RelationalConstraint::DativeBondParallels {
                            dative: DativeBondId(0),
                            parallel: BondId(0),
                        },
                    ))),
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(0),
                        end: AtomId(1),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                    Constraint::Molecule(MoleculeConstraint::Connected),
                ]),
                Constraint::Molecule(MoleculeConstraint::ChargeSum {
                    atoms: None,
                    sum: NumForm::Lit(0),
                }),
                Constraint::Molecule(MoleculeConstraint::BondOrderSum {
                    bonds: Some(vec![]),
                    sum: NumForm::Lit(0),
                }),
            ]),
            atoms: vec![AtomHandle::New(3), AtomHandle::Id(AtomId(9))],
            bonds: vec![BondHandle::New(3)],
            dative_bonds: vec![DativeBondHandle::New(3)],
            aromatic_systems: vec![AromaticSystemHandle::New(3)],
            multicenter_bonds: vec![MulticenterBondHandle::New(3)],
            noncovalent_bonds: vec![NoncovalentBondHandle::New(3)],
            stereo_atoms: vec![StereoAtomHandle::New(3)],
            stereo_bonds: vec![StereoBondHandle::New(3)],
        }
    }

    #[rstest]
    fn test_constraint_edit_resolve(constraint_edit: ConstraintEdit) {
        let mut atom_calls = Vec::new();
        let actual = constraint_edit.resolve(
            |handle| {
                atom_calls.push(handle.clone());
                Ok::<_, EntityKind>(match handle {
                    AtomHandle::New(3) => AtomId(4),
                    AtomHandle::Id(AtomId(9)) => AtomId(12),
                    _ => panic!("unexpected atom handle"),
                })
            },
            |handle| {
                assert_eq!(handle, BondHandle::New(3));
                Ok(BondId(5))
            },
            |handle| {
                assert_eq!(handle, DativeBondHandle::New(3));
                Ok(DativeBondId(6))
            },
            |handle| {
                assert_eq!(handle, AromaticSystemHandle::New(3));
                Ok(AromaticSystemId(7))
            },
            |handle| {
                assert_eq!(handle, MulticenterBondHandle::New(3));
                Ok(MulticenterBondId(8))
            },
            |handle| {
                assert_eq!(handle, NoncovalentBondHandle::New(3));
                Ok(NoncovalentBondId(9))
            },
            |handle| {
                assert_eq!(handle, StereoAtomHandle::New(3));
                Ok(StereoAtomId(10))
            },
            |handle| {
                assert_eq!(handle, StereoBondHandle::New(3));
                Ok(StereoBondId(11))
            },
        );
        assert_eq!(
            actual,
            Ok(Constraint::And(vec![
                Constraint::Atom(AtomId(4), AtomConstraintForm::valence(3_i64)),
                Constraint::Bond(BondId(5), BondConstraintForm::aromatic(true)),
                Constraint::DativeBond(DativeBondId(6), DativeBondConstraintForm::aromatic(true)),
                Constraint::AromaticSystem(
                    AromaticSystemId(7),
                    AromaticSystemConstraintForm::electron_count(6_i64)
                ),
                Constraint::MulticenterBond(
                    MulticenterBondId(8),
                    MulticenterBondConstraintForm::electron_count(2_i64)
                ),
                Constraint::NoncovalentBond(
                    NoncovalentBondId(9),
                    NoncovalentBondConstraintForm::intramolecular(true)
                ),
                Constraint::StereoAtom(
                    StereoAtomId(10),
                    StereoKind::Tetrahedral,
                    StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
                ),
                Constraint::StereoBond(
                    StereoBondId(11),
                    StereoKind::CisTrans,
                    StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
                ),
                Constraint::Or(vec![
                    Constraint::Not(Box::new(Constraint::Relational(
                        RelationalConstraint::DativeBondParallels {
                            dative: DativeBondId(6),
                            parallel: BondId(5),
                        }
                    ))),
                    Constraint::Molecule(MoleculeConstraint::Path {
                        start: AtomId(4),
                        end: AtomId(12),
                        expr: PathExpr::repeat(
                            PathExpr::bond(BondForm::default()),
                            NumForm::RangeFrom(1),
                        ),
                    }),
                    Constraint::Molecule(MoleculeConstraint::Connected),
                ]),
                Constraint::Molecule(MoleculeConstraint::ChargeSum {
                    atoms: None,
                    sum: NumForm::Lit(0)
                }),
                Constraint::Molecule(MoleculeConstraint::BondOrderSum {
                    bonds: Some(vec![]),
                    sum: NumForm::Lit(0)
                }),
            ]))
        );
        assert_eq!(
            atom_calls,
            vec![AtomHandle::New(3), AtomHandle::Id(AtomId(9))]
        );
    }

    #[rstest]
    #[case::atoms(EntityKind::Atom)]
    #[case::bonds(EntityKind::Bond)]
    #[case::dative_bonds(EntityKind::DativeBond)]
    #[case::aromatic_systems(EntityKind::AromaticSystem)]
    #[case::multicenter_bonds(EntityKind::MulticenterBond)]
    #[case::noncovalent_bonds(EntityKind::NoncovalentBond)]
    #[case::stereo_atoms(EntityKind::StereoAtom)]
    #[case::stereo_bonds(EntityKind::StereoBond)]
    fn test_constraint_edit_resolve_error(
        constraint_edit: ConstraintEdit,
        #[case] failing_kind: EntityKind,
    ) {
        let actual = constraint_edit.resolve(
            |_| {
                if failing_kind == EntityKind::Atom {
                    Err(failing_kind)
                } else {
                    Ok(AtomId(4))
                }
            },
            |_| {
                if failing_kind == EntityKind::Bond {
                    Err(failing_kind)
                } else {
                    Ok(BondId(5))
                }
            },
            |_| {
                if failing_kind == EntityKind::DativeBond {
                    Err(failing_kind)
                } else {
                    Ok(DativeBondId(6))
                }
            },
            |_| {
                if failing_kind == EntityKind::AromaticSystem {
                    Err(failing_kind)
                } else {
                    Ok(AromaticSystemId(7))
                }
            },
            |_| {
                if failing_kind == EntityKind::MulticenterBond {
                    Err(failing_kind)
                } else {
                    Ok(MulticenterBondId(8))
                }
            },
            |_| {
                if failing_kind == EntityKind::NoncovalentBond {
                    Err(failing_kind)
                } else {
                    Ok(NoncovalentBondId(9))
                }
            },
            |_| {
                if failing_kind == EntityKind::StereoAtom {
                    Err(failing_kind)
                } else {
                    Ok(StereoAtomId(10))
                }
            },
            |_| {
                if failing_kind == EntityKind::StereoBond {
                    Err(failing_kind)
                } else {
                    Ok(StereoBondId(11))
                }
            },
        );
        assert_eq!(actual, Err(failing_kind));
    }
}
