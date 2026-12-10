import inspect

import pytest
import umol
import umol._native as native


PUBLIC_EXPORTS = frozenset(
    """
    AddStereoConfig
    AromaticSystemForm
    AromaticSystemUpdate
    AromaticSystemConstraintForm
    AromaticSystemConstraintKey
    AromaticSystemConstraintsForm
    AromaticSystemConstraintsView
    AromaticSystemDelta
    AromaticSystemFieldChange
    AromaticSystemView
    AromaticSystemViews
    AromaticValence
    AromaticValenceForm
    AromaticityConfig
    AromaticityFailurePolicy
    AromaticityModel
    AromaticityRule
    AromaticityTieBreak
    AromaticityResolveConfig
    AtomForm
    AtomUpdate
    AtomCompletions
    AtomConstraintForm
    AtomConstraintKey
    AtomConstraintsForm
    AtomConstraintsView
    AtomDelta
    AtomFieldChange
    AtomRingSizeCounts
    AtomSelectionAlgorithm
    AtomTypeRegistry
    AtomView
    AtomViews
    AutomorphismAlgorithm
    BitFp
    BondForm
    BondUpdate
    BondConstraintForm
    BondConstraintKey
    BondConstraintsForm
    BondConstraintsView
    BondDelta
    BondFieldChange
    BondRingSizeCounts
    BondView
    BondViews
    BooleanForm
    CanonicalizeConfig
    ChemistryModel
    CisTransConfiguration
    CisTransStereoForm
    CommonSubgraphEnumerationAlgorithm
    ConnectedComponentsAlgorithm
    ConnectivityModel
    Constraint
    Compaction
    ConstraintDelta
    ConstraintEdit
    Constraints
    ConstraintsView
    ContradictionError
    NoJoinError
    ConsumedError
    Correspondence
    CountedHashedFeatureSet
    DativeBondForm
    DativeBondUpdate
    DativeBondConstraintForm
    DativeBondConstraintKey
    DativeBondConstraintsForm
    DativeBondConstraintsView
    DativeBondDelta
    DativeBondFieldChange
    DativeBondRingSizeCounts
    DativeBondView
    DativeBondViews
    Delta
    Deltas
    E
    EcfpHashScheme
    ElectronCountsForm
    Edit
    Edits
    Element
    ElementForm
    ElementScope
    EnumerateStereoConfig
    Entity
    FoldHydrogensSelection
    GraphSymmetry
    GraphSymmetryConfig
    GraphSymmetryView
    HashedFeatureSet
    HashedFingerprintConfig
    InvalidStructureError
    InvalidatedViewError
    IsotopeMass
    IsotopeMassForm
    IsotopePolicy
    KekulizeConfig
    LigandPermutation
    LigandSymmetryForm
    MaximumIndependentSetAlgorithm
    MaximumMatchingAlgorithm
    MemOp
    MetadataError
    ModelConversionError
    Molecule
    MoleculeCompaction
    MoleculeConstraint
    MoleculeCorrespondence
    MoleculeRemapping
    Remapping
    MoleculeDefaults
    MoleculeEditor
    MoleculeMetadata
    MulticenterBondForm
    MulticenterBondUpdate
    MulticenterBondConstraintForm
    MulticenterBondConstraintKey
    MulticenterBondConstraintsForm
    MulticenterBondConstraintsView
    MulticenterBondDelta
    MulticenterBondFieldChange
    MulticenterBondView
    MulticenterBondViews
    MulticenterValence
    MulticenterValenceForm
    New
    NoncovalentBondForm
    NoncovalentBondConstraintForm
    NoncovalentBondConstraintKey
    NoncovalentBondConstraintsForm
    NoncovalentBondConstraintsView
    NoncovalentBondDelta
    NoncovalentBondFieldChange
    NoncovalentBondKind
    NoncovalentBondKindForm
    NoncovalentBondUpdate
    NoncovalentBondView
    NoncovalentBondViews
    Orientation
    OrientedLigandPermutation
    ParseError
    PathExpr
    PatternFingerprintConfig
    Permutation
    PreparedReaction
    PreparedSubstructureHost
    PreparedSubstructurePattern
    ReactionApplicationConfig
    Reaction
    ReactionCombinedFingerprint
    ReactionCombinedFingerprintConfig
    ReactionCompositionConfig
    ReactionDefaults
    ReactionMetadata
    ReactionSide
    ReactionSpan
    RefinementRounds
    RelOp
    RelationalConstraint
    RelevantCycleEnumerationAlgorithm
    ResolveConfig
    ResolveContradiction
    ResolveReport
    RemoveStereoConfig
    RemoveStereoMode
    RingAtomView
    RingBondView
    RingConfig
    RingConnection
    RingGraph
    RingLimits
    RingMembershipForm
    RingModel
    RingRelation
    RingScope
    RingSet
    RingSetKind
    RingView
    RingViews
    RoleTaggedHashedFeatureSet
    RollbackMethod
    SignedHashedFeatureSet
    SimpleCycleEnumerationAlgorithm
    SmilesIoConfig
    SmilesSyntaxFlags
    Solution
    SpinState
    StereoAtomForm
    StereoAtomUpdate
    StereoAtomConstraintForm
    StereoAtomConstraintKey
    StereoAtomConstraintsForm
    StereoAtomConstraintsView
    StereoAtomDelta
    StereoAtomFieldChange
    StereoAtomView
    StereoAtomViews
    StereoBondForm
    StereoBondUpdate
    StereoBondConstraintForm
    StereoBondConstraintKey
    StereoBondConstraintsForm
    StereoBondConstraintsView
    StereoBondDelta
    StereoBondFieldChange
    StereoBondView
    StereoBondViews
    StereoConfigurationForm
    StereoConfigurationUpdate
    StereoCoset
    StereoFailurePolicy
    StereoInconsistency
    StereoKind
    StereoKindModel
    StereoLigand
    StereoLigandKind
    StereoLigandPair
    StereoModel
    StereoResolveConfig
    StereoTerm
    StereoSelection
    StereoSite
    StereogenicSiteKind
    Stereogenicity
    StereogenicityForm
    StructuralFeatureSet
    StructuralFingerprintConfig
    SubgraphEnumerationAlgorithm
    SubgraphIsomorphismAlgorithm
    SubstructureMatchAlgorithm
    SubstructureSearchConfig
    TetrahedralConfiguration
    TetrahedralStereoForm
    Topicity
    TopicityForm
    TopicityRelationForm
    TransactionError
    UnfoldHydrogensSelection
    UnpairedElectrons
    UnpairedElectronsForm
    UnpairedElectronsUpdate
    UnderdeterminedError
    ValenceCandidateSource
    ValenceEntry
    ValenceModel
    ValenceTable
    ValenceTieBreak
    WildcardPolicy
    NumForm
    PredExpr
    ArithExpr
    WlHashScheme
    __version__
    """.split()
)

if hasattr(native, "Depiction"):
    PUBLIC_EXPORTS |= frozenset(
        {
            "MoleculeLayoutAlgorithm",
            "MoleculeLayout",
            "ReactionLayout",
            "DepictConfig",
            "SvgConfig",
            "Depiction",
        }
    )

EDITING_EXPORTS = frozenset(
    {
        "AromaticSystemUpdate",
        "AtomUpdate",
        "BondUpdate",
        "ConstraintEdit",
        "DativeBondUpdate",
        "Edit",
        "Edits",
        "MulticenterBondUpdate",
        "New",
        "NoncovalentBondUpdate",
        "StereoAtomUpdate",
        "StereoBondUpdate",
        "StereoConfigurationUpdate",
        "UnpairedElectronsUpdate",
    }
)

def test_package_metadata():
    assert isinstance(umol.__version__, str)
    assert umol.__version__ != "0.0.0"
    assert umol._native is native


def test_public_exports():
    native_exports = frozenset(
        name for name in vars(native) if not name.startswith("_")
    )
    native_package_exports = PUBLIC_EXPORTS - {"E", "__version__"}

    assert frozenset(umol.__all__) == PUBLIC_EXPORTS
    assert len(umol.__all__) == len(PUBLIC_EXPORTS)
    assert native_exports == native_package_exports
    assert {name: getattr(umol, name) for name in native_package_exports} == {
        name: getattr(native, name) for name in native_package_exports
    }


def test_public_class_modules():
    wrong = {
        name: getattr(umol, name).__module__
        for name in umol.__all__
        if name != "__version__"
        and inspect.isclass(getattr(umol, name))
        and getattr(umol, name).__module__ != "umol"
    }
    assert wrong == {}


def test_public_docstrings():
    missing = []
    for name in sorted(umol.__all__):
        if name in ("__version__", "E"):
            continue
        obj = getattr(umol, name)
        if not inspect.isclass(obj):
            continue
        if not (obj.__doc__ or "").strip():
            missing.append(name)
        for member_name, value in obj.__dict__.items():
            if member_name.startswith("_"):
                continue
            if inspect.isclass(value) or isinstance(value, obj):
                continue
            if not (getattr(value, "__doc__", None) or "").strip():
                missing.append(f"{name}.{member_name}")
    assert missing == []


def test_editing_exports():
    package_exports = frozenset(name for name in EDITING_EXPORTS if name in umol.__all__)
    native_exports = frozenset(name for name in EDITING_EXPORTS if hasattr(native, name))

    assert package_exports == EDITING_EXPORTS
    assert native_exports == EDITING_EXPORTS
    assert {name: getattr(umol, name) for name in EDITING_EXPORTS} == {
        name: getattr(native, name) for name in EDITING_EXPORTS
    }


@pytest.mark.parametrize(
    "name",
    [
        "BridgitConfig",
        "CycleEnumerationAlgorithm",
        "DrfpConfig",
        "ReactionApplicationIter",
        "ReactionCombinator",
        "SmilesLintConfig",
        "SmilesLintFlags",
    ],
)
def test_deferred_export(name):
    assert name not in umol.__all__
    assert not hasattr(umol, name)
    assert not hasattr(native, name)


@pytest.mark.parametrize(
    "name",
    [
        "GraphCompaction",
        "GraphCorrespondence",
        "GraphRemapping",
        "MoleculePushoutCorrespondence",
        "ReactionDerivation",
        "StereoDerivation",
        "StereoPerception",
    ],
)
def test_unexposed_internal_or_retired_type(name):
    assert name not in umol.__all__
    assert not hasattr(umol, name)
    assert not hasattr(native, name)


@pytest.mark.parametrize(
    ("owner", "name"),
    [
        (umol.WlHashScheme, "seed"),
        (umol.WlHashScheme, "from_seed"),
        (umol.EcfpHashScheme, "seed"),
        (umol.EcfpHashScheme, "from_seed"),
        (umol.HashedFeatureSet, "__array__"),
        (umol.HashedFeatureSet, "to_numpy"),
        (umol.CountedHashedFeatureSet, "__array__"),
        (umol.CountedHashedFeatureSet, "to_numpy"),
        (umol.BitFp, "__array__"),
        (umol.BitFp, "to_numpy"),
        (umol.StructuralFeatureSet, "__array__"),
        (umol.StructuralFeatureSet, "to_numpy"),
        (umol.SignedHashedFeatureSet, "__array__"),
        (umol.SignedHashedFeatureSet, "to_numpy"),
        (umol.RoleTaggedHashedFeatureSet, "__array__"),
        (umol.RoleTaggedHashedFeatureSet, "to_numpy"),
    ],
)
def test_deferred_member(owner, name):
    assert not hasattr(owner, name)


@pytest.mark.parametrize(
    ("operation", "expected"),
    [
        (
            umol.Molecule.from_smiles,
            "(source, *, resolve=True, io_config=None, chemistry_model=None, "
            "resolve_config=None)",
        ),
        (
            umol.Molecule.to_smiles,
            "(self, /, *, io_config=None, chemistry_model=None, resolve_config=None)",
        ),
        (umol.Molecule.edit, "(self, /)"),
        (umol.Molecule.apply, "(self, /, edits)"),
        (umol.Molecule.tracked_apply, "(self, /, edits)"),
        (umol.Molecule.transact, "(self, /, batches, *, rollback_method=Ellipsis)"),
        (umol.Molecule.tracked_transact, "(self, /, batches, *, rollback_method=Ellipsis)"),
        (umol.Molecule.combine, "(self, /, other)"),
        (umol.Molecule.combine_from, "(self, /, other)"),
        (umol.Molecule.combine_all, "(molecules)"),
        (umol.Molecule.react, "(self, /, reaction, *, config=None)"),
        (umol.Molecule.react_prepared, "(self, /, reaction)"),
        (umol.Molecule.react_all, "(reactants, reaction, *, config=None)"),
        (umol.Molecule.react_all_prepared, "(reactants, reaction)"),
        (umol.Molecule.enumerate_stereo, "(self, /, model, sites, *, config=None)"),
        (umol.Molecule.split, "(self, /)"),
        (umol.Molecule.tracked_split, "(self, /)"),
        (umol.Molecule.extract, "(self, /, selection)"),
        (umol.Molecule.tracked_extract, "(self, /, selection)"),
        (
            umol.Molecule.canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.Molecule.tracked_canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.Molecule.canonical_eq,
            "(self, /, other, *, config=None)",
        ),
        (
            umol.Molecule.substructure_matches,
            "(self, /, host, *, config=None)",
        ),
        (
            umol.Molecule.has_substructure_match,
            "(self, /, host, *, config=None)",
        ),
        (
            umol.Molecule.first_substructure_match,
            "(self, /, host, *, config=None)",
        ),
        (
            umol.Molecule.count_substructure_matches,
            "(self, /, host, *, config=None)",
        ),
        (umol.PreparedSubstructureHost.molecule, "(self, /)"),
        (
            umol.PreparedSubstructureHost.react,
            "(self, /, reaction, *, config=None)",
        ),
        (umol.PreparedSubstructureHost.react_prepared, "(self, /, reaction)"),
        (umol.PreparedSubstructurePattern.pattern, "(self, /)"),
        (umol.PreparedSubstructurePattern.matches, "(self, /, host)"),
        (umol.PreparedSubstructurePattern.has_match, "(self, /, host)"),
        (umol.PreparedSubstructurePattern.first_match, "(self, /, host)"),
        (umol.PreparedSubstructurePattern.count_matches, "(self, /, host)"),
        (umol.PreparedReaction.reaction, "(self, /)"),
        (umol.PreparedReaction.apply, "(self, /, host)"),
        (umol.PreparedReaction.tracked_apply, "(self, /, host)"),
        (umol.PreparedReaction.apply_to_reaction, "(self, /, host)"),
        (umol.PreparedReaction.apply_to_reaction_span, "(self, /, host)"),
        (umol.Molecule.hashed_fingerprint, "(self, /, *, config)"),
        (umol.Molecule.counted_hashed_fingerprint, "(self, /, *, config)"),
        (umol.Molecule.pattern_fingerprint, "(self, /, *, config=None)"),
        (umol.Molecule.structural_fingerprint, "(self, /, *, config)"),
        (umol.Molecule.copy, "(self, /)"),
        (umol.MoleculeEditor.finish, "(self, /)"),
        (umol.MoleculeEditor.apply, "(self, /, edits)"),
        (umol.MoleculeEditor.tracked_apply, "(self, /, edits)"),
        (umol.MoleculeEditor.remove_topology, "(self, /, atoms, bonds)"),
        (umol.MoleculeEditor.remove_dative_bonds, "(self, /, ids)"),
        (umol.MoleculeEditor.remove_aromatic_systems, "(self, /, ids)"),
        (umol.MoleculeEditor.remove_multicenter_bonds, "(self, /, ids)"),
        (umol.MoleculeEditor.remove_noncovalent_bonds, "(self, /, ids)"),
        (umol.MoleculeEditor.remove_stereo_atoms, "(self, /, ids)"),
        (umol.MoleculeEditor.remove_stereo_bonds, "(self, /, ids)"),
        (
            umol.Reaction.from_reaction_smiles,
            "(source, *, resolve=True, io_config=None, chemistry_model=None, "
            "resolve_config=None)",
        ),
        (
            umol.Reaction.to_reaction_smiles,
            "(self, /, *, io_config=None, chemistry_model=None, resolve_config=None)",
        ),
        (umol.Molecule.aromatize, "(self, /, model, *, config=None)"),
        (umol.Molecule.aromatize_into, "(self, /, model, *, config=None)"),
        (umol.Molecule.kekulize, "(self, /, node_order, *, config=None)"),
        (umol.Molecule.kekulize_into, "(self, /, node_order, *, config=None)"),
        (umol.Molecule.delocalize_charge, "(self, /)"),
        (umol.Molecule.delocalize_charge_into, "(self, /)"),
        (umol.Molecule.fold_hydrogens, "(self, /, *, selection=None)"),
        (umol.Molecule.fold_hydrogens_into, "(self, /, *, selection=None)"),
        (umol.Molecule.unfold_hydrogens, "(self, /, *, selection=None)"),
        (umol.Molecule.unfold_hydrogens_into, "(self, /, *, selection=None)"),
        (
            umol.Reaction.compose,
            "(self, /, other, *, config=None)",
        ),
        (umol.Reaction.apply, "(self, /, host, *, config=None)"),
        (umol.Reaction.tracked_apply, "(self, /, host, *, config=None)"),
        (umol.Reaction.apply_to_reaction, "(self, /, host, *, config=None)"),
        (umol.Reaction.apply_to_reaction_span, "(self, /, host, *, config=None)"),
        (umol.Reaction.combined_fingerprint, "(self, /, *, config)"),
        (
            umol.Reaction.canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.Reaction.tracked_canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.Reaction.canonical_eq,
            "(self, /, other, *, config=None)",
        ),
        (
            umol.ReactionSpan.reverse,
            "(self, /)",
        ),
        (
            umol.ReactionSpan.canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.ReactionSpan.tracked_canonicalize,
            "(self, /, *, config=None)",
        ),
        (
            umol.ReactionSpan.canonical_eq,
            "(self, /, other, *, config=None)",
        ),
    ],
)
def test_public_operation_signature(operation, expected):
    assert str(inspect.signature(operation)) == expected


@pytest.mark.parametrize(
    ("constructor", "expected"),
    [
        (umol.SmilesIoConfig.opensmiles, "()"),
        (umol.SmilesIoConfig.lenient, "()"),
        (umol.SmilesIoConfig.with_syntax_flags, "(*, syntax_flags)"),
    ],
)
def test_public_constructor_method_signature(constructor, expected):
    assert str(inspect.signature(constructor)) == expected


@pytest.mark.parametrize(
    "error_type",
    [
        umol.ContradictionError,
        umol.NoJoinError,
        umol.ConsumedError,
        umol.InvalidatedViewError,
        umol.InvalidStructureError,
        umol.ModelConversionError,
        umol.ParseError,
        umol.TransactionError,
        umol.UnderdeterminedError,
    ],
)
def test_error_import(error_type):
    error = error_type("diagnostic")

    assert getattr(umol, error_type.__name__) is error_type
    assert isinstance(error, Exception)
    assert str(error) == "diagnostic"


@pytest.mark.parametrize("error_type", [umol.ConsumedError, umol.InvalidatedViewError])
def test_lifecycle_error_import(error_type):
    assert error_type.__bases__ == (RuntimeError,)
