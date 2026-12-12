//! Semantic graph IR layer.

pub(crate) mod aromatic;
pub(crate) mod atom;
pub(crate) mod bond;
pub(crate) mod boolean;
pub(crate) mod canonicalize;
pub(crate) mod compact;
pub(crate) mod components;
pub(crate) mod compose;
pub(crate) mod constraint;
pub(crate) mod correspondence;
pub(crate) mod dative;
pub(crate) mod delta;
pub(crate) mod edit;
pub(crate) mod electrons;
pub(crate) mod entity;
pub(crate) mod error;
pub(crate) mod frame;
pub(crate) mod id;
pub(crate) mod incidence;
pub(crate) mod ligand;
pub(crate) mod matching;
pub(crate) mod molecule;
pub(crate) mod multicenter;
pub(crate) mod noncovalent;
pub(crate) mod num;
pub(crate) mod operators;
pub(crate) mod reaction;
pub(crate) mod reaction_span;
pub(crate) mod remap;
pub(crate) mod ring;
pub(crate) mod span;
pub(crate) mod spin;
pub(crate) mod stereo;
pub(crate) mod substructure;
pub(crate) mod symmetry;
pub(crate) mod traits;
pub(crate) mod view;

pub use aromatic::{
    AromaticSystemFieldKind, AromaticSystemForm, AromaticSystemUpdate, AromaticSystems,
};
pub use atom::{AtomFieldKind, AtomForm, AtomUpdate, ElementForm, IsotopeMass, IsotopeMassForm};
pub use bond::{BondFieldKind, BondForm, BondUpdate};
pub use boolean::{BooleanForm, BooleanValue};
pub use canonicalize::{
    Canonicalize, CanonicalizeContext, MoleculeCanonicalizeError, ReactionCanonicalizeError,
    ReactionSpanCanonicalizeError,
};
pub use compact::{MoleculeCompaction, UndoCompaction};
pub use components::ConnectedComponents;
pub use constraint::{
    aromatic_covalence, AromaticSystemConstraintForm, AromaticSystemConstraintKey,
    AromaticSystemConstraintsForm, AromaticValence, AromaticValenceForm, AtomConstraintForm,
    AtomConstraintKey, AtomConstraintsForm, BondConstraintForm, BondConstraintKey,
    BondConstraintsForm, Constraint, Constraints, DativeBondConstraintForm,
    DativeBondConstraintKey, DativeBondConstraintsForm, LigandPermutation, LigandSymmetryForm,
    MoleculeConstraint, MulticenterBondConstraintForm, MulticenterBondConstraintKey,
    MulticenterBondConstraintsForm, MulticenterValence, MulticenterValenceForm,
    NoncovalentBondConstraintForm, NoncovalentBondConstraintKey, NoncovalentBondConstraintsForm,
    OrientedLigandPermutation, PathExpr, RelationalConstraint, RingMembershipForm, RingScope,
    StereoAtomConstraintForm, StereoAtomConstraintKey, StereoAtomConstraintsForm,
    StereoBondConstraintForm, StereoBondConstraintKey, StereoBondConstraintsForm, StereoLigandPair,
    StereogenicityForm, TopicityForm, TopicityRelationForm,
};
pub use correspondence::{MoleculeCorrespondence, MoleculeCorrespondenceComposeError};
pub use dative::{DativeBondFieldKind, DativeBondForm, DativeBondUpdate, DativeBonds};
pub use delta::{
    AromaticSystemDelta, AtomDelta, BondDelta, ConstraintDelta, DativeBondDelta, Delta, Deltas,
    MulticenterBondDelta, NoncovalentBondDelta, StereoAtomDelta, StereoBondDelta,
};
pub use edit::{
    AddAromaticSystem, AddBond, AddMulticenterBond, AddStereoAtom, AddStereoBond,
    AddedAromaticSystem, AddedAtom, AddedBond, AddedDativeBond, AddedMulticenterBond,
    AddedNoncovalentBond, AddedStereoAtom, AddedStereoBond, AromaticSystemFieldChange,
    AromaticSystemHandle, AtomFieldChange, AtomHandle, BondFieldChange, BondHandle,
    CascadedConstraints, ConstraintEdit, ConstraintEditError, DativeBondFieldChange,
    DativeBondHandle, Edit, Edits, EntityHandle, ModifiedConstraint, MulticenterBondFieldChange,
    MulticenterBondHandle, NoncovalentBondFieldChange, NoncovalentBondHandle,
    RemovedAromaticSystem, RemovedAromaticSystems, RemovedAtom, RemovedBond, RemovedConstraint,
    RemovedDativeBond, RemovedDativeBonds, RemovedMulticenterBond, RemovedMulticenterBonds,
    RemovedNoncovalentBond, RemovedNoncovalentBonds, RemovedOverlays, RemovedStereoAtom,
    RemovedStereoAtoms, RemovedStereoBond, RemovedStereoBonds, RemovedTopology,
    StereoAtomFieldChange, StereoAtomHandle, StereoAtomRemoval, StereoBondFieldChange,
    StereoBondHandle, StereoBondRemoval, Undo,
};
pub use electrons::ElectronCountsForm;
pub use entity::{Entity, EntityKind};
pub use error::{
    ApplyError, ApplyPreconditionError, Contradiction, MoleculeApplyError, NoJoinError,
};
pub use frame::{
    AromaticSystemsFrameAction, DativeBondsFrameAction, MulticenterBondsFrameAction,
    NoncovalentBondsFrameAction, OverlaysFrameAction, StereoAtomsFrameAction,
    StereoBondsFrameAction,
};
pub use id::{
    AromaticSystemId, AtomId, AtomPosition, BondId, DativeBondId, MulticenterBondId,
    NoncovalentBondId, StereoAtomId, StereoBondId, StereoLigandPosition,
};
pub use ligand::{StereoLigand, StereoLigandKind};
pub use matching::BondMatching;
pub use molecule::{
    spec, AtomArg, Fragment, GraphSymmetry, GraphSymmetryConfig, Molecule, MoleculeBuilder,
    MoleculeEditor, MoleculeEntries, MoleculeIntegrityError, MoleculePushoutCorrespondence,
    MoleculeSpec, MoleculeSpecTerm, Port, PortArg, RollbackMethod, TrackedTransaction, Transaction,
    TransactionError,
};
pub use multicenter::{
    MulticenterBondFieldKind, MulticenterBondForm, MulticenterBondUpdate, MulticenterBonds,
};
pub use noncovalent::{
    NoncovalentBondFieldKind, NoncovalentBondForm, NoncovalentBondKind, NoncovalentBondKindForm,
    NoncovalentBondUpdate, NoncovalentBonds,
};
pub use num::{ArithExpr, NumForm, PredExpr};
pub use operators::{MemOp, RelOp};
pub use reaction::{
    DpoContradiction, PreparedReaction, React, Reaction, ReactionApplicationIter,
    ReactionIntegrityError, ReactionProductsIter,
};
pub use reaction_span::{ReactionSpan, ReactionSpanEntries, ReactionSpanIntegrityError};
pub use remap::MoleculeRemapping;
pub use ring::{
    RingConfig, RingConnection, RingGraph, RingId, RingModel, RingRelation, RingSet, RingSetKind,
};
pub use span::{ConstraintSpan, EntitySpan};
pub use spin::{UnpairedElectronsForm, UnpairedElectronsUpdate};
pub use stereo::{
    CisTransConfiguration, CisTransStereoForm, StereoAtomFieldKind, StereoAtomForm,
    StereoAtomUpdate, StereoAtoms, StereoBondFieldKind, StereoBondForm, StereoBondUpdate,
    StereoBonds, StereoConfiguration, StereoConfigurationForm, StereoConfigurationUpdate,
    StereoCoset, StereoKind, StereoTerm, StereogenicSiteKind, Stereogenicity,
    TetrahedralConfiguration, TetrahedralStereoForm, Topicity,
};
pub use substructure::{
    HostSymmetry, HostSymmetryMapError, PreparedSubstructureHost, PreparedSubstructurePattern,
    SubstructureMatchAlgorithm, SubstructureMatchConfig,
};
pub use traits::{
    AsLit, EntityPatch, FrameTransport, FromIr, IntoIr, Lattice, Normalize, Reframe, ReframeKind,
    TryFromIr, TryIntoIr,
};
pub use view::{
    AromaticSystemConstraintsView, AromaticSystemEditorViewMut, AromaticSystemView,
    AromaticSystemViewMut, AromaticSystemViews, AtomAutomorphismGroup, AtomCanonicalLabeling,
    AtomConstraintsView, AtomEditorViewMut, AtomView, AtomViewMut, AtomViews, BondConstraintsView,
    BondEditorViewMut, BondView, BondViewMut, BondViews, DativeBondConstraintsView,
    DativeBondEditorViewMut, DativeBondView, DativeBondViewMut, DativeBondViews, GraphSymmetryView,
    MoleculeConstraintsView, MulticenterBondConstraintsView, MulticenterBondEditorViewMut,
    MulticenterBondView, MulticenterBondViewMut, MulticenterBondViews, NeighborView,
    NoncovalentBondConstraintsView, NoncovalentBondEditorViewMut, NoncovalentBondView,
    NoncovalentBondViewMut, NoncovalentBondViews, RingAtomView, RingBondView, RingView, RingViews,
    StereoAtomConstraintsView, StereoAtomEditorViewMut, StereoAtomView, StereoAtomViewMut,
    StereoAtomViews, StereoBondConstraintsView, StereoBondEditorViewMut, StereoBondView,
    StereoBondViewMut, StereoBondViews, StereoLigandView,
};
