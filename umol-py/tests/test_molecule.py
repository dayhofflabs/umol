from umol import MoleculeRemapping
import re

import pytest

from umol import (
    AromaticSystemForm,
    AromaticValenceForm,
    AromaticityConfig,
    AromaticityFailurePolicy,
    AromaticityModel,
    AromaticityRule,
    AromaticityResolveConfig,
    AutomorphismAlgorithm,
    AtomForm,
    AtomTypeRegistry,
    BondForm,
    CanonicalizeConfig,
    ChemistryModel,
    ConnectedComponentsAlgorithm,
    ConsumedError,
    Constraint,
    ContradictionError,
    Correspondence,
    DativeBondForm,
    Edits,
    ElectronCountsForm,
    Element,
    ElementForm,
    ElementScope,
    Entity,
    FoldHydrogensSelection,
    InvalidStructureError,
    KekulizeConfig,
    MaximumIndependentSetAlgorithm,
    MaximumMatchingAlgorithm,
    MetadataError,
    IsotopePolicy,
    Molecule,
    MoleculeCompaction,
    MoleculeConstraint,
    PathExpr,
    MoleculeCorrespondence,
    MoleculeDefaults,
    MoleculeMetadata,
    ModelConversionError,
    MulticenterBondForm,
    NoncovalentBondForm,
    NoncovalentBondKind,
    ParseError,
    ResolveConfig,
    RelevantCycleEnumerationAlgorithm,
    RingConfig,
    RingLimits,
    SimpleCycleEnumerationAlgorithm,
    SmilesIoConfig,
    Solution,
    SmilesSyntaxFlags,
    StereoAtomForm,
    StereoBondForm,
    StereoConfigurationForm,
    StereoCoset,
    StereoFailurePolicy,
    StereoKind,
    StereoLigand,
    StereoLigandKind,
    StereoModel,
    StereoResolveConfig,
    TetrahedralConfiguration,
    TetrahedralStereoForm,
    TransactionError,
    UnderdeterminedError,
    UnfoldHydrogensSelection,
    ValenceCandidateSource,
    ValenceEntry,
    ValenceModel,
    ValenceTable,
    ValenceTieBreak,
    WildcardPolicy,
    NumForm,
)


@pytest.fixture
def localized_benzene():
    return Molecule.parse(
        '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
        ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]}',
        defaults=MoleculeDefaults.concrete(),
    )


@pytest.fixture
def aromatic_benzene():
    return Molecule.parse(
        '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
        ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [0 5 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
        defaults=MoleculeDefaults.concrete(),
    )


def test_canonicalization_config():
    config = CanonicalizeConfig()

    assert config == CanonicalizeConfig.default()
    assert config.automorphism_algorithm == AutomorphismAlgorithm.TrailIr()
    assert repr(config) == "CanonicalizeConfig.default()"
    nauty = CanonicalizeConfig(automorphism_algorithm=AutomorphismAlgorithm.Nauty())
    assert nauty.automorphism_algorithm == AutomorphismAlgorithm.Nauty()
    assert (
        repr(nauty)
        == "CanonicalizeConfig(automorphism_algorithm=AutomorphismAlgorithm.Nauty())"
    )
    with pytest.raises(AttributeError):
        config.automorphism_algorithm = AutomorphismAlgorithm.Nauty()


def test_molecule_new():
    assert len(Molecule().atoms) == 0
    assert len(Molecule().bonds) == 0


@pytest.mark.parametrize(
    ("value", "expected", "expected_repr"),
    [
        (MoleculeDefaults(), MoleculeDefaults(), "MoleculeDefaults()"),
        (
            MoleculeDefaults.concrete(),
            MoleculeDefaults.concrete(),
            "MoleculeDefaults.concrete()",
        ),
    ],
)
def test_molecule_defaults(value, expected, expected_repr):
    assert value == expected
    assert repr(value) == expected_repr


@pytest.mark.parametrize(
    ("source", "defaults", "expected"),
    [
        (
            '{:atoms ["C"]}',
            MoleculeDefaults(),
            Molecule.from_entries([AtomForm.parse("C")]),
        ),
        (
            '{:atoms ["C#h4#v0#d0#t0#a!#m!"]}',
            MoleculeDefaults.concrete(),
            Molecule.from_entries(
                [AtomForm.parse("C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!")]
            ),
        ),
    ],
)
def test_molecule_parse(source, defaults, expected):
    assert Molecule.parse(source, defaults=defaults) == expected


def test_molecule_parse_error():
    with pytest.raises(
        ParseError,
        match="^EDN parse: unexpected token 'n' at byte 0$",
    ):
        Molecule.parse("not edn")


def test_molecule_parse_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Molecule.parse\\(\\) takes 1 positional arguments but 2 were given$"
        ),
    ):
        Molecule.parse('{:atoms ["C"]}', MoleculeDefaults.concrete())


def test_molecule_parse_with_metadata():
    source = (
        '{:atom-aliases [:x "C"] :atoms [[:carbon :x]] :bonds []}'
    )

    molecule, metadata = Molecule.parse_with_metadata(source)

    assert molecule == Molecule.from_entries([AtomForm(Element("C"))])
    assert metadata.keyword(Entity.Atom(0)) == "carbon"
    assert metadata.entity("carbon") == Entity.Atom(0)
    assert repr(metadata) == (
        'MoleculeMetadata(keywords=[(Entity.Atom(0), "carbon")], '
        "atom_alias_count=1)"
    )
    assert molecule.render_with_metadata(metadata) == source


def test_molecule_parse_with_metadata_defaults():
    molecule, metadata = Molecule.parse_with_metadata(
        '{:atoms ["C#h4#v0#d0#t0#a!#m!"]}',
        defaults=MoleculeDefaults.concrete(),
    )

    assert molecule == Molecule.from_entries(
        [
            AtomForm.parse(
                "C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"
            )
        ]
    )
    assert metadata == MoleculeMetadata()


def test_molecule_parse_with_metadata_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Molecule.parse_with_metadata\\(\\) takes 1 positional "
            "arguments but 2 were given$"
        ),
    ):
        Molecule.parse_with_metadata(
            '{:atoms ["C"]}',
            MoleculeDefaults.concrete(),
        )


@pytest.mark.parametrize(
    ("molecule", "defaults", "expected"),
    [
        (
            Molecule.parse('{:atoms ["C"]}'),
            MoleculeDefaults(),
            '{:atoms ["C"] :bonds []}',
        ),
        (
            Molecule.parse(
                '{:atoms ["C#h4#v0#d0#t0#a!#m!"]}',
                defaults=MoleculeDefaults.concrete(),
            ),
            MoleculeDefaults.concrete(),
            '{:atoms ["C#h4#v0#d0#t0#a!#m!"] :bonds []}',
        ),
    ],
)
def test_molecule_render(molecule, defaults, expected):
    assert molecule.render(defaults=defaults) == expected


def test_molecule_render_keyword_error():
    with pytest.raises(
        TypeError,
        match="^Molecule.render\\(\\) takes 0 positional arguments but 1 was given$",
    ):
        Molecule.parse('{:atoms ["C"]}').render(MoleculeDefaults())


def test_molecule_render_with_metadata():
    source = (
        '{:atom-aliases [:x "C"] :atoms [[:carbon :x]] :bonds []}'
    )
    molecule, metadata = Molecule.parse_with_metadata(source)

    assert molecule.render_with_metadata(metadata) == source
    assert molecule.render() == '{:atoms ["C"] :bonds []}'


def test_molecule_render_with_metadata_error():
    metadata = MoleculeMetadata()
    metadata.set_keyword(Entity.Atom(1), "outside")

    with pytest.raises(
        MetadataError,
        match="^metadata entity is out of range: atom 1$",
    ):
        Molecule.parse('{:atoms ["C"]}').render_with_metadata(metadata)


def test_molecule_render_with_metadata_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Molecule.render_with_metadata\\(\\) takes 1 positional "
            "arguments but 2 were given$"
        ),
    ):
        Molecule.parse('{:atoms ["C"]}').render_with_metadata(
            MoleculeMetadata(),
            MoleculeDefaults(),
        )


def test_molecule_str():
    molecule = Molecule.parse(
        '{:atoms ["C" "O"] :bonds [[0 1 "1"]]}'
    )

    assert str(molecule) == molecule.render()


def test_molecule_from_entries():
    molecule = Molecule.from_entries(
        [AtomForm(Element("C")) for _ in range(5)],
        bonds=[
            (0, 1, BondForm(2)),
            (0, 2, BondForm(1)),
            (0, 3, BondForm(1)),
            (0, 4, BondForm(1)),
            (1, 3, BondForm(1)),
        ],
        dative_bonds=[([2], 1, DativeBondForm(1))],
        aromatic_systems=[([0, 1, 2], AromaticSystemForm([1, 1, 1]))],
        multicenter_bonds=[([0, 1, 2], MulticenterBondForm([1, 1, 1]))],
        noncovalent_bonds=[
            ([0, 2], NoncovalentBondForm(NoncovalentBondKind.HydrogenBond))
        ],
        stereo_atoms=[
            (
                0,
                [StereoLigand(i, StereoLigandKind.Atom) for i in range(1, 5)],
                StereoAtomForm(TetrahedralConfiguration.Ccw),
            )
        ],
        stereo_bonds=[
            (
                0,
                [
                    StereoLigand(2, StereoLigandKind.Atom),
                    StereoLigand(0, StereoLigandKind.ImplicitHydrogen),
                    StereoLigand(3, StereoLigandKind.Atom),
                    StereoLigand(1, StereoLigandKind.ImplicitHydrogen),
                ],
                StereoBondForm.parse("Ct0"),
            )
        ],
        constraints=[
            Constraint.Molecule(MoleculeConstraint.Connected())
        ],
    )

    assert len(molecule.atoms) == 5
    assert len(molecule.bonds) == 5
    assert len(molecule.dative_bonds) == 1
    assert len(molecule.aromatic_systems) == 1
    assert len(molecule.multicenter_bonds) == 1
    assert len(molecule.noncovalent_bonds) == 1
    assert len(molecule.stereo_atoms) == 1
    assert len(molecule.stereo_bonds) == 1
    assert list(molecule.constraints) == [
        Constraint.Molecule(MoleculeConstraint.Connected())
    ]


def test_molecule_from_entries_default():
    molecule = Molecule.from_entries([AtomForm(Element("C"))])

    assert len(molecule.atoms) == 1
    assert len(molecule.bonds) == 0


def test_molecule_from_entries_atom_reference_error():
    with pytest.raises(
        ValueError,
        match="^molecule references unavailable atom 1$",
    ):
        Molecule.from_entries(
            [AtomForm(Element("C"))],
            bonds=[(0, 1, BondForm(1))],
        )


def test_molecule_from_entries_bond_site_reference_error():
    with pytest.raises(
        ValueError,
        match="^molecule references unavailable bond 0$",
    ):
        Molecule.from_entries(
            [AtomForm(Element("C"))],
            stereo_bonds=[
                (
                    0,
                    [StereoLigand(0, StereoLigandKind.Atom)],
                    StereoBondForm.parse("Ct0"),
                )
            ],
        )


def test_molecule_from_entries_ligand_reference_error():
    with pytest.raises(
        ValueError,
        match="^molecule references unavailable atom 1$",
    ):
        Molecule.from_entries(
            [AtomForm(Element("C"))],
            stereo_atoms=[
                (
                    0,
                    [StereoLigand(1, StereoLigandKind.Atom)],
                    StereoAtomForm(TetrahedralConfiguration.Ccw),
                )
            ],
        )


def test_molecule_from_entries_constraint_reference_error():
    with pytest.raises(
        ValueError,
        match="^molecule references unavailable atom 1$",
    ):
        Molecule.from_entries(
            [AtomForm(Element("C"))],
            constraints=[
                Constraint.Molecule(
                    MoleculeConstraint.Path(0, 1, PathExpr.Bond(BondForm.single()))
                )
            ],
        )


def test_molecule_canonicalize():
    source = Molecule.parse(
        '{:atoms ["C#c+" "C"] :constraints '
        '[{:charge-sum {:atoms [0 0] :sum 0}}]}'
    )

    canonical = source.canonicalize()

    assert canonical is not source
    assert source.canonical_eq(canonical)


def test_molecule_tracked_canonicalize():
    source = Molecule.parse(
        '{:atoms ["C#c+" "C"] :constraints '
        '[{:charge-sum {:atoms [0 0] :sum 0}}]}'
    )

    canonical, remapping = source.tracked_canonicalize()

    assert canonical == source.canonicalize()
    assert isinstance(remapping, MoleculeRemapping)
    assert remapping.to_correspondence().is_total()
    assert remapping.atoms.images == (1, 0)


def test_molecule_canonicalize_error():
    molecule = Molecule.from_entries(
        [AtomForm(Element("C"), charge=NumForm.LitSet(set()))]
    )

    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        molecule.canonicalize()
    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        molecule.tracked_canonicalize()


def test_molecule_stereo_mutation_attributes():
    molecule = Molecule.parse(
        '{:atoms ["C" "F" "Cl" "Br" "I"] '
        ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
        ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}'
    )
    molecule.stereo_atoms[0].configuration = StereoConfigurationForm.Kinded(
        StereoKind.Octahedral,
        StereoCoset.Lit(0),
    )

    assert molecule.stereo_atoms[0].configuration == StereoConfigurationForm.Kinded(
        StereoKind.Octahedral,
        StereoCoset.Lit(0),
    )
    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        molecule.canonicalize()
    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        molecule.tracked_canonicalize()


@pytest.mark.parametrize(
    ("source", "kwargs", "expected"),
    [
        pytest.param(
            "C", {}, '{:atoms ["C#i=#c0#h4#n0#u0#s"]}', id="default"
        ),
        pytest.param(
            "C", {"resolve": True}, '{:atoms ["C#i=#c0#h4#n0#u0#s"]}', id="resolved"
        ),
        pytest.param(
            "C", {"resolve": False}, '{:atoms ["C#i=#c0#u0"]}', id="unresolved"
        ),
        pytest.param(
            "*", {"resolve": False}, '{:atoms ["*"]}', id="wildcard"
        ),
        pytest.param(
            "*C(O)C",
            {
                "resolve_config": ResolveConfig(
                    aromaticity=AromaticityResolveConfig(),
                    stereo=StereoResolveConfig(),
                    isotope=IsotopePolicy.Natural,
                    wildcards=WildcardPolicy.Admit,
                ),
            },
            '{:atoms ["*" "C#i=#c0#h#n0#u0#s" '
            '"O#i=#c0#h#n2#u0#s" "C#i=#c0#h3#n0#u0#s"] '
            ':bonds [[0 1 "1#c0#u0#s"] [1 2 "1#c0#u0#s"] [1 3 "1#c0#u0#s"]]}',
            id="admitted-wildcard",
        ),
        pytest.param(
            "[13CH3+]", {"resolve": False}, '{:atoms ["C#i13#c+#h3"]}', id="bracket-fields"
        ),
        pytest.param(
            "C",
            {
                "resolve": False,
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ValenceModel.atom_typing(AtomTypeRegistry.from_atoms([])),
                    aromaticity=ChemistryModel.default().aromaticity,
                    stereo=ChemistryModel.default().stereo,
                ),
                "resolve_config": ResolveConfig.default(),
            },
            '{:atoms ["C#i=#c0#u0"]}',
            id="unresolved-with-model-and-policy",
        ),
    ],
)
def test_molecule_from_smiles(source, kwargs, expected):
    assert Molecule.from_smiles(source, **kwargs) == Molecule.parse(expected)


@pytest.mark.parametrize(
    "io_config",
    [
        SmilesIoConfig.with_syntax_flags(
            syntax_flags=SmilesSyntaxFlags.EXTENDED_AROMATICS
        ),
        SmilesIoConfig.lenient(),
    ],
)
def test_molecule_from_smiles_io_config(io_config):
    molecule = Molecule.from_smiles("[se]1cccc1", io_config=io_config)

    assert [atom.element for atom in molecule.atoms] == [
        ElementForm.Lit(Element("Se")),
        *[ElementForm.Lit(Element("C")) for _ in range(4)],
    ]
    assert [(bond.atom_ids, bond.order) for bond in molecule.bonds] == [
        ((0, 4), NumForm.Lit(1)),
        ((0, 1), NumForm.Lit(1)),
        ((1, 2), NumForm.Lit(1)),
        ((2, 3), NumForm.Lit(1)),
        ((3, 4), NumForm.Lit(1)),
    ]
    assert [
        (system.atom_ids, system.electrons, system.charge)
        for system in molecule.aromatic_systems
    ] == [
        (
            (0, 1, 2, 3, 4),
            ElectronCountsForm.Lit([2, 1, 1, 1, 1]),
            NumForm.Lit(0),
        )
    ]


@pytest.mark.parametrize(
    ("resolve", "expected"),
    [
        (
            True,
            '{:atoms ["C#i=#c0#h2#n0#u0#s" "N#i=#c0#h#n2#u0#s"] '
            ':dative-bonds [{:acceptor 1 :attrs :single :donors [0]}]}',
        ),
        (
            False,
            '{:atoms ["C#i=#c0#u0" "N#i=#c0#u0"] '
            ':dative-bonds [{:acceptor 1 :attrs :single :donors [0]}]}',
        ),
    ],
)
def test_molecule_from_smiles_io_config_dative(resolve, expected):
    assert Molecule.from_smiles(
        "C->N", resolve=resolve, io_config=SmilesIoConfig.lenient()
    ) == Molecule.parse(expected)


@pytest.mark.parametrize("resolve", [True, False])
def test_molecule_from_smiles_io_config_error(resolve):
    with pytest.raises(ParseError, match="^Invalid token at position 2$"):
        Molecule.from_smiles("C->N", resolve=resolve, io_config=SmilesIoConfig.opensmiles())


@pytest.mark.parametrize(
    ("valence_model", "expected"),
    [
        (
            ValenceModel.atom_typing(
                AtomTypeRegistry.from_atoms(
                    [AtomForm.parse("C#c0#h4#n0#u0#s#v0#d0#t0#a!#m!")]
                )
            ),
            AtomForm.parse("C#i=#c0#h4#n0#u0#s"),
        ),
        (
            ValenceModel(
                candidates=ValenceCandidateSource.Counts(
                    table=ValenceTable.default()
                ),
                tie_break=ValenceTieBreak.MostSaturated,
            ),
            AtomForm.parse("C#i=#c0#h4#n0#u0#s"),
        ),
    ],
)
def test_molecule_from_smiles_chemistry_model_valence(valence_model, expected):
    default = ChemistryModel.default()
    chemistry_model = ChemistryModel(
        connectivity=ChemistryModel.default().connectivity,
        valence=valence_model,
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )

    assert Molecule.from_smiles(
        "C", chemistry_model=chemistry_model
    ) == Molecule.from_entries([expected])


def test_molecule_from_smiles_chemistry_model_aromaticity():
    default = ChemistryModel.default()
    chemistry_model = ChemistryModel(
        connectivity=ChemistryModel.default().connectivity,
        valence=default.valence,
        aromaticity=AromaticityModel(
            element_scope=ElementScope.Any(),
            exocyclic_scope=ElementScope.Any(),
            rule=AromaticityRule.Hmo(stabilization_threshold=0.375),
        ),
        stereo=default.stereo,
    )

    molecule = Molecule.from_smiles(
        "c1ccccc1",
        chemistry_model=chemistry_model,
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(
                aromatic_valence_failure=AromaticityFailurePolicy.Keep
            ),
            stereo=StereoResolveConfig(),
        ),
    )

    assert [atom.implicit_hydrogens for atom in molecule.atoms] == [NumForm.Lit(1)] * 6
    assert [atom.constraints.aromatic_valence for atom in molecule.atoms] == [
        AromaticValenceForm.Aromatic(NumForm.Undetermined())
    ] * 6
    assert list(molecule.aromatic_systems) == []



def _smiles_valence_model():
    default = ChemistryModel.default()
    return ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )


def _counts_strict_model():
    default = ChemistryModel.default()
    return ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.counts(ValenceTable.default()),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )


@pytest.mark.parametrize(
    ("method", "copying"),
    [("resolve_with_report", True), ("resolve_into_with_report", False)],
)
def test_molecule_resolve_with_report(method, copying):
    molecule = Molecule.parse('{:atoms ["C#c0"]}')

    solution, report = getattr(molecule, method)(
        chemistry_model=_smiles_valence_model(),
        resolve_config=ResolveConfig(
            isotope=IsotopePolicy.Natural,
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(),
        ),
    )

    assert isinstance(solution, Solution.Determined)
    expected = Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}')
    if copying:
        assert solution.molecule == expected
    else:
        assert solution.molecule is None
        assert molecule == expected
    assert report.tie_breaks == (0,)
    if copying:
        assert molecule == Molecule.parse('{:atoms ["C#c0"]}')


def test_molecule_resolve_with_report_underdetermined():
    molecule = Molecule.parse('{:atoms ["C#c0"]}')

    solution, report = molecule.resolve_with_report(chemistry_model=_counts_strict_model())

    assert isinstance(solution, Solution.Underdetermined)
    assert report.unresolved.get(0) == [
        AtomForm.parse("C#c0#h0#n2#u0#s#v0#a!"),
        AtomForm.parse("C#c0#h#n#u#s2#v0#a!"),
        AtomForm.parse("C#c0#h2#n#u0#s#v0#a!"),
        AtomForm.parse("C#c0#h3#n0#u#s2#v0#a!"),
        AtomForm.parse("C#c0#h4#n0#u0#s#v0#a!"),
    ]
    assert molecule == Molecule.parse('{:atoms ["C#c0"]}')


def test_molecule_resolve_with_report_contradiction():
    molecule = Molecule.parse('{:atoms ["C#c0#h5"]}')

    solution, report = molecule.resolve_with_report(chemistry_model=_smiles_valence_model())

    assert isinstance(solution, Solution.Contradictory)
    assert str(solution.contradiction) == "no matching valence state"
    assert report is None
    assert molecule == Molecule.parse('{:atoms ["C#c0#h5"]}')


def test_molecule_resolve_with_report_default_model():
    solution, report = Molecule.parse('{:atoms ["C"]}').resolve_with_report()

    assert isinstance(solution, Solution.Underdetermined)
    assert report.unresolved.get(0) == [
        AtomForm.parse("C#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h3#n0#u#s2#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h2#n0#u2#s3#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h2#n0#u2#s#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h2#n#u0#s#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h#n#u#s2#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h#n0#u3#s4#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c0#h0#n#u2#s3#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c+#h3#n0#u0#s#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c-#h3#n#u0#s#v0#d0#t0#a!#m!"),
        AtomForm.parse("C#c-4#h0#n4#u0#s#v0#d0#t0#a!#m!"),
    ]




@pytest.mark.parametrize("method", ["aromatize", "aromatize_into"])
@pytest.mark.parametrize(
    "source,model,kwargs,expected",
    [
        pytest.param(
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]}',
            AromaticityModel.daylight(),
            {},
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [0 5 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            id="benzene-daylight",
        ),
        pytest.param(
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]}',
            AromaticityModel.daylight(),
            {"config": AromaticityConfig()},
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [0 5 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            id="benzene-daylight-config",
        ),
        pytest.param(
            '{:atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]}',
            AromaticityModel.daylight(),
            {},
            '{:atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]] '
            ':aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]}',
            id="pyridone-daylight",
        ),
        pytest.param(
            '{:atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]}',
            AromaticityModel.permissive(),
            {},
            '{:atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 1 "1"]] '
            ':aromatic-systems [{:atoms [1 2 3 4 5 6 7] :attrs "[0,1,1,1,1,1,1]"}]}',
            id="heptafulvene-permissive",
        ),
        pytest.param(
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [5 6 "1"] '
            '[6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 6 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            AromaticityModel.daylight(),
            {},
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [5 6 "1"] '
            '[6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"} '
            '{:atoms [6 7 8 9 10 11] :attrs "[1,1,1,1,1,1]"}]}',
            id="mixed-biphenyl-daylight",
        ),
    ],
)
def test_molecule_aromatize(method, source, model, kwargs, expected):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    expected_molecule = Molecule.parse(expected, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()

    result = getattr(molecule, method)(model, **kwargs)

    if method == "aromatize":
        assert result == expected_molecule
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected_molecule


@pytest.mark.parametrize("method", ["aromatize", "aromatize_into"])
@pytest.mark.parametrize(
    "smiles,model",
    [
        pytest.param("C1=NC=NC2=NCCN=C12", AromaticityModel.daylight(), id="dihydropteridine-daylight"),
        pytest.param("C1=NC=NC2=NCCN=C12", AromaticityModel.mdl(), id="dihydropteridine-mdl"),
        pytest.param("O=C1C=CC=CN1", AromaticityModel.mdl(), id="pyridone-mdl"),
        pytest.param("C=C1C=CC=CC=C1", AromaticityModel.daylight(), id="heptafulvene-daylight"),
    ],
)
def test_molecule_aromatize_identity(method, smiles, model):
    molecule = Molecule.from_smiles(smiles)
    original = molecule.copy()

    result = getattr(molecule, method)(model)

    if method == "aromatize":
        assert result == original
        assert molecule == original
    else:
        assert result is None
        assert molecule == original


@pytest.mark.parametrize("method", ["aromatize", "aromatize_into"])
@pytest.mark.parametrize(
    "source,model,error,message",
    [
        pytest.param(
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "*"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]}',
            AromaticityModel.daylight(),
            UnderdeterminedError,
            "aromatization input is underdetermined",
            id="underdetermined",
        ),
        pytest.param(
            '{:atoms ["N#n" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]}',
            AromaticityModel(
                element_scope=ElementScope.Any(),
                exocyclic_scope=ElementScope.Any(),
                rule=AromaticityRule.Clar(),
            ),
            ContradictionError,
            "aromaticity contradiction: clar: non-benzenoid input: "
            "Clar model requires benzenoid input but non-carbon aromatic atoms are present",
            id="clar-heterocycle",
        ),
    ],
)
def test_molecule_aromatize_error(method, source, model, error, message):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()

    with pytest.raises(error) as caught:
        getattr(molecule, method)(model)

    assert str(caught.value) == message
    assert molecule == original


@pytest.mark.parametrize("method", ["kekulize", "kekulize_into"])
@pytest.mark.parametrize("kwargs", [{}, {"config": KekulizeConfig()}])
def test_molecule_kekulize(aromatic_benzene, localized_benzene, method, kwargs):
    original = aromatic_benzene.copy()

    result = getattr(aromatic_benzene, method)(tuple(range(6)), **kwargs)

    if method == "kekulize":
        assert result == localized_benzene
        assert aromatic_benzene == original
    else:
        assert result is None
        assert aromatic_benzene == localized_benzene


@pytest.mark.parametrize("method", ["kekulize", "kekulize_into"])
@pytest.mark.parametrize(
    "node_order,config,error,message",
    [
        pytest.param(
            [0, 1],
            KekulizeConfig(),
            ValueError,
            "node order for aromatic system AromaticSystemId(0) has missing atoms "
            "[AtomId(2)] and duplicate atoms []",
            id="missing-atom",
        ),
        pytest.param(
            [0, 1, 2],
            KekulizeConfig(algorithm=MaximumMatchingAlgorithm.HopcroftKarp()),
            ModelConversionError,
            "maximum matching requires a bipartite aromatic system AromaticSystemId(0)",
            id="hopcroft-karp",
        ),
    ],
)
def test_molecule_kekulize_error(method, node_order, config, error, message):
    molecule = Molecule.parse(
        '{:atoms ["C#a" "C#a" "C#a"] :bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}',
        defaults=MoleculeDefaults.concrete(),
    )
    original = molecule.copy()

    with pytest.raises(error) as caught:
        getattr(molecule, method)(node_order, config=config)

    assert str(caught.value) == message
    assert molecule == original


def test_molecule_kekulize_into_sequence(localized_benzene, aromatic_benzene):
    assert localized_benzene.aromatize_into(AromaticityModel.daylight()) is None
    assert localized_benzene == aromatic_benzene

    with pytest.raises(ValueError, match="^node order for aromatic system"):
        localized_benzene.kekulize_into([])

    assert localized_benzene == aromatic_benzene


@pytest.mark.parametrize("method", ["delocalize_charge", "delocalize_charge_into"])
def test_molecule_delocalize_charge(method):
    molecule = Molecule.parse(
        '{:atoms ["C#c+#h#a0" "C#h#a" "C#h#a"] '
        ':bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2] :attrs "[0,1,1]"}]}',
        defaults=MoleculeDefaults.concrete(),
    )
    original = molecule.copy()
    expected = Molecule.parse(
        '{:atoms ["C#h#a" "C#h#a" "C#h#a"] '
        ':bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]#c+"}]}',
        defaults=MoleculeDefaults.concrete(),
    )

    result = getattr(molecule, method)()

    if method == "delocalize_charge":
        assert result == expected
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected


@pytest.mark.parametrize("method", ["fold_hydrogens", "fold_hydrogens_into"])
@pytest.mark.parametrize(
    "source,kwargs,expected",
    [
        pytest.param(
            '{:atoms ["H" "C#h2"] :bonds [[0 1 "1"]]}',
            {},
            '{:atoms ["C#h3"]}',
            id="default-omitted",
        ),
        pytest.param(
            '{:atoms ["H" "C#h2"] :bonds [[0 1 "1"]]}',
            {"selection": FoldHydrogensSelection()},
            '{:atoms ["C#h3"]}',
            id="unrestricted",
        ),
        pytest.param(
            '{:atoms ["C#h" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}',
            {"selection": FoldHydrogensSelection(hydrogens=[])},
            '{:atoms ["C#h" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}',
            id="empty-selection",
        ),
        pytest.param(
            '{:atoms ["C#h" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}',
            {"selection": FoldHydrogensSelection(hydrogens=[1])},
            '{:atoms ["C#h2" "H"] :bonds [[0 1 "1"]]}',
            id="single-of-two",
        ),
        pytest.param(
            '{:atoms ["H" "C#T+" "C#h2" "H" "F" "Cl"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [1 4 "1"] [1 5 "1"]] '
            ':stereo-atoms [{:site 1 :ligands [0 2 4 5] :attrs "Th0"}]}',
            {"selection": FoldHydrogensSelection(hydrogens=[0])},
            '{:atoms ["C#h#T+" "C#h2" "H" "F" "Cl"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [0 3 "1"] [0 4 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [[:h 0] 1 3 4] :attrs "Th0"}]}',
            id="selective-stereo",
        ),
    ],
)
def test_molecule_fold_hydrogens(method, source, kwargs, expected):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    expected_molecule = Molecule.parse(expected, defaults=MoleculeDefaults.concrete())

    result = getattr(molecule, method)(**kwargs)

    if method == "fold_hydrogens":
        assert result == expected_molecule
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected_molecule


@pytest.mark.parametrize("method", ["fold_hydrogens", "fold_hydrogens_into"])
@pytest.mark.parametrize(
    "source,defaults,kwargs,error,pattern",
    [
        pytest.param(
            '{:atoms ["C#h-1" "H"] :bonds [[0 1 "1"]]}',
            MoleculeDefaults.concrete(),
            {},
            InvalidStructureError,
            "^atom 0 has negative implicit-hydrogen count -1$",
            id="negative-count",
        ),
        pytest.param(
            '{:atoms ["C#h" "H"] :bonds [[0 1 "1"]]}',
            MoleculeDefaults.concrete(),
            {"selection": FoldHydrogensSelection(hydrogens=[2])},
            IndexError,
            "^hydrogen selection references unavailable atom 2$",
            id="invalid-atom",
        ),
        pytest.param(
            '{:atoms ["C#h" "H"] :bonds [[0 1 "1"]]}',
            MoleculeDefaults.concrete(),
            {"selection": FoldHydrogensSelection(hydrogens=[0])},
            InvalidStructureError,
            "^atom 0 is not an eligible ordinary hydrogen to fold$",
            id="ineligible-hydrogen",
        ),
        pytest.param(
            '{:atoms ["C#h*" "H#i=#c0#h0#n0#u0#s"] :bonds [[0 1 "1#c0#u0#s"]]}',
            MoleculeDefaults(),
            {"selection": FoldHydrogensSelection(hydrogens=[1])},
            UnderdeterminedError,
            "^partner 0 of hydrogen 1 has a non-concrete implicit-hydrogen count$",
            id="non-concrete-partner-count",
        ),
        pytest.param(
            '{:atoms ["C#h#T+" "H" "F" "Cl"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}',
            MoleculeDefaults.concrete(),
            {"selection": FoldHydrogensSelection(hydrogens=[1])},
            ModelConversionError,
            "^folding hydrogen 1 would repeat an implicit-hydrogen ligand in stereo atom 0$",
            id="stereo-conflict",
        ),
    ],
)
def test_molecule_fold_hydrogens_error(method, source, defaults, kwargs, error, pattern):
    molecule = Molecule.parse(source, defaults=defaults)
    original = molecule.copy()

    with pytest.raises(error, match=pattern):
        getattr(molecule, method)(**kwargs)

    assert molecule == original


@pytest.mark.parametrize("method", ["unfold_hydrogens", "unfold_hydrogens_into"])
@pytest.mark.parametrize(
    "source,kwargs,expected",
    [
        pytest.param(
            '{:atoms ["C#h3"]}',
            {},
            '{:atoms ["C" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}',
            id="default-omitted",
        ),
        pytest.param(
            '{:atoms ["C#h3"]}',
            {"selection": UnfoldHydrogensSelection()},
            '{:atoms ["C" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}',
            id="unrestricted",
        ),
        pytest.param(
            '{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}',
            {"selection": UnfoldHydrogensSelection(partners=[])},
            '{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}',
            id="empty-selection",
        ),
        pytest.param(
            '{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}',
            {"selection": UnfoldHydrogensSelection(partners=[1])},
            '{:atoms ["C#h3" "O" "H"] :bonds [[0 1 "1"] [1 2 "1"]]}',
            id="single-partner",
        ),
        pytest.param(
            '{:atoms ["C" "O#h"] :bonds [[0 1 "1"]]}',
            {"selection": UnfoldHydrogensSelection(partners=[0])},
            '{:atoms ["C" "O#h"] :bonds [[0 1 "1"]]}',
            id="zero-count-noop",
        ),
        pytest.param(
            '{:atoms ["C#h" "C#h" "F" "Cl"] '
            ':bonds [[0 1 "2#C+"] [0 2 "1"] [1 3 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct0"}]}',
            {"selection": UnfoldHydrogensSelection(partners=[0])},
            '{:atoms ["C" "C#h" "F" "Cl" "H"] '
            ':bonds [[0 1 "2#C+"] [0 2 "1"] [1 3 "1"] [0 4 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 4 3 [:h 1]] :attrs "Ct0"}]}',
            id="partial-stereo-bond",
        ),
    ],
)
def test_molecule_unfold_hydrogens(method, source, kwargs, expected):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    expected_molecule = Molecule.parse(expected, defaults=MoleculeDefaults.concrete())

    result = getattr(molecule, method)(**kwargs)

    if method == "unfold_hydrogens":
        assert result == expected_molecule
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected_molecule


@pytest.mark.parametrize("method", ["unfold_hydrogens", "unfold_hydrogens_into"])
@pytest.mark.parametrize(
    "source,defaults,kwargs,error,pattern",
    [
        pytest.param(
            '{:atoms ["C#h3" "O#h-1"]}',
            MoleculeDefaults.concrete(),
            {},
            InvalidStructureError,
            "^atom 1 has negative implicit-hydrogen count -1$",
            id="negative-count",
        ),
        pytest.param(
            '{:atoms ["C#h3"]}',
            MoleculeDefaults.concrete(),
            {"selection": UnfoldHydrogensSelection(partners=[1])},
            IndexError,
            "^hydrogen selection references unavailable atom 1$",
            id="invalid-atom",
        ),
        pytest.param(
            '{:atoms ["C#h*"]}',
            MoleculeDefaults(),
            {"selection": UnfoldHydrogensSelection(partners=[0])},
            UnderdeterminedError,
            "^atom 0 has a non-concrete implicit-hydrogen count$",
            id="non-concrete-selected",
        ),
        pytest.param(
            '{:atoms ["C#h*" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}',
            MoleculeDefaults(),
            {"selection": UnfoldHydrogensSelection(partners=[0])},
            UnderdeterminedError,
            "^implicit-hydrogen ligand on atom 0 in stereo atom 0 has a non-concrete count$",
            id="non-concrete-stereo",
        ),
        pytest.param(
            '{:atoms ["C" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}',
            MoleculeDefaults.concrete(),
            {"selection": UnfoldHydrogensSelection(partners=[0])},
            InvalidStructureError,
            "^atom 0 has implicit-hydrogen count 0 but 1 virtual hydrogens in stereo atom 0$",
            id="stereo-mismatch",
        ),
    ],
)
def test_molecule_unfold_hydrogens_error(method, source, defaults, kwargs, error, pattern):
    molecule = Molecule.parse(source, defaults=defaults)
    original = molecule.copy()

    with pytest.raises(error, match=pattern):
        getattr(molecule, method)(**kwargs)

    assert molecule == original


@pytest.mark.parametrize(
    "method,args,kwargs",
    [
        pytest.param("fold_hydrogens", (FoldHydrogensSelection(),), {}, id="fold-positional"),
        pytest.param(
            "fold_hydrogens_into", (FoldHydrogensSelection(),), {}, id="fold-into-positional"
        ),
        pytest.param(
            "fold_hydrogens", (), {"selection": UnfoldHydrogensSelection()}, id="fold-wrong-type"
        ),
        pytest.param(
            "unfold_hydrogens", (UnfoldHydrogensSelection(),), {}, id="unfold-positional"
        ),
        pytest.param(
            "unfold_hydrogens_into", (UnfoldHydrogensSelection(),), {}, id="unfold-into-positional"
        ),
        pytest.param(
            "unfold_hydrogens", (), {"selection": FoldHydrogensSelection()}, id="unfold-wrong-type"
        ),
    ],
)
def test_molecule_hydrogen_transform_argument_error(method, args, kwargs):
    molecule = Molecule.parse('{:atoms ["C#h3"]}', defaults=MoleculeDefaults.concrete())
    with pytest.raises(TypeError):
        getattr(molecule, method)(*args, **kwargs)


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            "o1cccc1",
            '{:atoms ["O#i=#c0#h0#n#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}',
            id="furan",
        ),
        pytest.param(
            "s1cccc1",
            '{:atoms ["S#i=#c0#h0#n#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}',
            id="thiophene",
        ),
        pytest.param(
            "[nH]1cccc1",
            '{:atoms ["N#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}',
            id="pyrrole",
        ),
    ],
)
def test_molecule_from_smiles_aromaticity_policy(source, expected):
    default = ChemistryModel.default()

    assert Molecule.from_smiles(
        source,
        chemistry_model=ChemistryModel(
            connectivity=ChemistryModel.default().connectivity,
            valence=default.valence,
            aromaticity=AromaticityModel.mdl(),
            stereo=default.stereo,
        ),
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(
                aromatic_valence_failure=AromaticityFailurePolicy.Keep
            ),
            stereo=StereoResolveConfig(),
        ),
    ) == Molecule.parse(expected)


def test_molecule_from_smiles_chemistry_model_stereo():
    default = ChemistryModel.default()
    chemistry_model = ChemistryModel(
        connectivity=ChemistryModel.default().connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=StereoModel(
            kind_models={},
            stereo_bond_min_ring_size=8,
            stereo_bond_e_min_ring_size=8,
        ),
    )

    with pytest.raises(
        ContradictionError,
        match=r"^stereo inconsistency: stereo atom StereoAtomId\(0\) cannot be realized$",
    ):
        Molecule.from_smiles(
            "C[C@H](N)O",
            chemistry_model=chemistry_model,
            resolve_config=ResolveConfig(
                aromaticity=AromaticityResolveConfig(),
                stereo=StereoResolveConfig(),
            ),
        )

    molecule = Molecule.from_smiles(
        "C[C@H](N)O",
        chemistry_model=chemistry_model,
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(
                stereo_atom_failure=StereoFailurePolicy.Remove
            ),
        ),
    )

    assert [atom.implicit_hydrogens for atom in molecule.atoms] == [
        NumForm.Lit(3),
        NumForm.Lit(1),
        NumForm.Lit(2),
        NumForm.Lit(1),
    ]
    assert [atom.constraints.tetrahedral_stereo for atom in molecule.atoms] == [
        TetrahedralStereoForm.Undetermined()
    ] * 4
    assert list(molecule.stereo_atoms) == []


@pytest.mark.parametrize(
    ("source", "resolve_config", "expected"),
    [
        (
            "[cH+]1[cH][cH]1",
            ResolveConfig(
                aromaticity=AromaticityResolveConfig(
                    perception=AromaticityConfig(
                        ring_config=RingConfig(
                            simple_cycle_algorithm=(
                                SimpleCycleEnumerationAlgorithm.ReadTarjan()
                            ),
                            relevant_cycle_algorithm=(
                                RelevantCycleEnumerationAlgorithm.Vismara()
                            ),
                        ),
                        connected_components_algorithm=(
                            ConnectedComponentsAlgorithm.Bfs()
                        ),
                        maximum_independent_set_algorithm=(
                            MaximumIndependentSetAlgorithm.BranchAndBound()
                        ),
                    ),
                ),
                stereo=StereoResolveConfig(),
            ),
            (
                [NumForm.Lit(1), NumForm.Lit(0), NumForm.Lit(0)],
                [AromaticValenceForm.Undetermined()] * 3,
                [TetrahedralStereoForm.Undetermined()] * 3,
                [((0, 1, 2), NumForm.Lit(0))],
                [],
            ),
        ),
        (
            "c1ccccc1",
            ResolveConfig(
                aromaticity=AromaticityResolveConfig(),
                stereo=StereoResolveConfig(),
            ),
            (
                [NumForm.Lit(0)] * 6,
                [AromaticValenceForm.Undetermined()] * 6,
                [TetrahedralStereoForm.Undetermined()] * 6,
                [((0, 1, 2, 3, 4, 5), NumForm.Lit(0))],
                [],
            ),
        ),
        (
            "C[C@H](N)O",
            ResolveConfig(
                aromaticity=AromaticityResolveConfig(),
                stereo=StereoResolveConfig(),
            ),
            (
                [NumForm.Lit(0)] * 4,
                [AromaticValenceForm.Undetermined()] * 4,
                [TetrahedralStereoForm.Undetermined()] * 4,
                [],
                [(1, StereoKind.Tetrahedral, StereoCoset.Lit(0))],
            ),
        ),
    ],
)
def test_molecule_from_smiles_resolve_config(source, resolve_config, expected):
    molecule = Molecule.from_smiles(source, resolve_config=resolve_config)

    assert (
        [atom.charge for atom in molecule.atoms],
        [atom.constraints.aromatic_valence for atom in molecule.atoms],
        [atom.constraints.tetrahedral_stereo for atom in molecule.atoms],
        [(system.atom_ids, system.charge) for system in molecule.aromatic_systems],
        [
            (stereo.site_id, stereo.kind, stereo.coset)
            for stereo in molecule.stereo_atoms
        ],
    ) == expected


@pytest.mark.parametrize(
    ("source", "kwargs", "error_type", "message"),
    [
        (" C", {}, ParseError, "Leading whitespace"),
        (" C", {"resolve": False}, ParseError, "Leading whitespace"),
        (
            "[C@H2](F)(Cl)Br",
            {"resolve": False},
            ModelConversionError,
            "stereo atom 0: stereo ligand StereoLigand { atom_id: AtomId(0), "
            "kind: ImplicitHydrogen } is duplicated in the frame",
        ),
        (
            "C[S@]C",
            {},
            ContradictionError,
            "stereo inconsistency: stereo atom StereoAtomId(0) cannot be realized",
        ),
        (
            "[nH]1cccc1",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel(
                        element_scope=ElementScope.Any(),
                        exocyclic_scope=ElementScope.Any(),
                        rule=AromaticityRule.Clar(),
                    ),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "clar: non-benzenoid input: Clar model requires benzenoid input "
            "but non-carbon aromatic atoms are present",
        ),
        pytest.param(
            "o1cccc1",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "aromaticity inconsistency: aromatic valence at atom AtomId(0) "
            "cannot produce a valid aromatic system",
            id="mdl-furan",
        ),
        pytest.param(
            "s1cccc1",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "aromaticity inconsistency: aromatic valence at atom AtomId(0) "
            "cannot produce a valid aromatic system",
            id="mdl-thiophene",
        ),
        pytest.param(
            "[nH]1cccc1",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "aromaticity inconsistency: aromatic valence at atom AtomId(0) "
            "cannot produce a valid aromatic system",
            id="mdl-pyrrole",
        ),
        ("*", {}, UnderdeterminedError, "resolution underdetermined"),
        ("*C(O)C", {}, UnderdeterminedError, "resolution underdetermined"),
        (
            "c1ccccc1",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ValenceModel.counts(
                        ValenceTable(
                            entries={
                                Element("C"): ValenceEntry(
                                    target_covalences=[4],
                                    aromatic_valences=[0],
                                )
                            }
                        )
                    ),
                    aromaticity=AromaticityModel(
                        element_scope=ElementScope.Any(),
                        exocyclic_scope=ElementScope.Any(),
                        rule=AromaticityRule.Hmo(stabilization_threshold=0.375),
                    ),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            RuntimeError,
            "hmo: missing parameters: no Van-Catledge parameters for C with "
            "0 pi-electrons",
        ),
    ],
)
def test_molecule_from_smiles_error(source, kwargs, error_type, message):
    with pytest.raises(error_type, match=f"^{re.escape(message)}$"):
        Molecule.from_smiles(source, **kwargs)


def test_molecule_from_smiles_keyword_error():
    with pytest.raises(TypeError):
        Molecule.from_smiles("C", SmilesIoConfig.opensmiles())


def test_molecule_from_smiles_ownership():
    io_config = SmilesIoConfig.opensmiles()
    default = ChemistryModel.default()
    chemistry_model = ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    resolve_config = ResolveConfig.default()

    first = Molecule.from_smiles(
        "C",
        io_config=io_config,
        chemistry_model=chemistry_model,
        resolve_config=resolve_config,
    )
    second = Molecule.from_smiles(
        "C",
        io_config=io_config,
        chemistry_model=chemistry_model,
        resolve_config=resolve_config,
    )
    first.atoms[0].charge = 1

    assert second == Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}')
    assert first != second
    assert io_config == SmilesIoConfig.opensmiles()
    assert chemistry_model == ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    assert resolve_config == ResolveConfig.default()


@pytest.mark.parametrize(
    ("first", "second", "expected"),
    [
        pytest.param("C[C@H]1CCCCO1", "O1CCCC[C@@H]1C", True, id="opening-closing"),
        pytest.param("C[C@H]1CCCCO1", "O1CCCC[C@H]1C", False, id="mirror"),
        pytest.param("N[C@H](F)Cl", "N[C@@H](Cl)F", True, id="branch-order"),
        pytest.param("[C@H](F)(Cl)Br", "F[C@@H](Cl)Br", True, id="root-hydrogen"),
        pytest.param("C[S@](=O)CC", "C[S@@](CC)=O", True, id="lone-pair"),
        pytest.param("F/C=C/Cl", r"F\C=C\Cl", True, id="both-signs"),
        pytest.param("F/C=C/Cl", r"F/C=C\Cl", False, id="opposite-alkene"),
        pytest.param("F/C(Cl)=C/Br", "FC(/Cl)=C/Br", True, id="marked-substituent"),
        pytest.param(r"C/C=C1CO\1", "C/C=C/1CO1", True, id="ring-marker"),
        pytest.param("C/C=C/C=C/C", r"C\C=C\C=C\C", True, id="conjugated"),
        pytest.param(
            "C[C@]1([H])CCCCO1",
            "C[C@@]1(CCCCO1)[H]",
            True,
            id="explicit-hydrogen",
        ),
        pytest.param("C.[C@H](F)(Cl)Br", "C.F[C@@H](Cl)Br", True, id="later-root"),
        pytest.param("O1CCC[C@]21CCNC2", "O1CCC[C@@]12CCNC2", True, id="mixed-digits"),
    ],
)
def test_molecule_from_smiles_stereo(first, second, expected):
    first = Molecule.from_smiles(first)
    second = Molecule.from_smiles(second)
    assert first.canonical_eq(second) == expected


@pytest.mark.parametrize(
    ("source", "site", "ligands", "coset"),
    [
        (
            "C[C@H]1CCCCO1",
            1,
            [
                (0, StereoLigandKind.Atom),
                (1, StereoLigandKind.ImplicitHydrogen),
                (6, StereoLigandKind.Atom),
                (2, StereoLigandKind.Atom),
            ],
            StereoCoset.Lit(0),
        ),
        (
            "O1CCCC[C@@H]1C",
            5,
            [
                (4, StereoLigandKind.Atom),
                (5, StereoLigandKind.ImplicitHydrogen),
                (0, StereoLigandKind.Atom),
                (6, StereoLigandKind.Atom),
            ],
            StereoCoset.Lit(1),
        ),
        (
            "C[S@](=O)CC",
            1,
            [
                (0, StereoLigandKind.Atom),
                (1, StereoLigandKind.LonePair),
                (2, StereoLigandKind.Atom),
                (3, StereoLigandKind.Atom),
            ],
            StereoCoset.Lit(0),
        ),
    ],
)
@pytest.mark.parametrize("resolve", [False, True])
def test_molecule_from_smiles_stereo_frame(source, site, ligands, coset, resolve):
    molecule = Molecule.from_smiles(source, resolve=resolve)
    assert [
        (frame.site_id, frame.ligands, frame.kind, frame.coset)
        for frame in molecule.stereo_atoms
    ] == [
        (
            site,
            tuple(StereoLigand(atom, kind) for atom, kind in ligands),
            StereoKind.Tetrahedral,
            coset,
        )
    ]


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("F/C=C/Cl", [(1, StereoCoset.Lit(1))]),
        (r"F/C=C\Cl", [(1, StereoCoset.Lit(0))]),
        ("FC=CCl", []),
        ("F/C=CCl", []),
        ("C/C=C/C=C/C", [(1, StereoCoset.Lit(1)), (3, StereoCoset.Lit(1))]),
    ],
)
@pytest.mark.parametrize("resolve", [False, True])
def test_molecule_from_smiles_bond_stereo(source, expected, resolve):
    molecule = Molecule.from_smiles(source, resolve=resolve)
    assert [(bond.site_id, bond.coset) for bond in molecule.stereo_bonds] == expected


@pytest.mark.parametrize(
    ("source", "first", "second"),
    [
        ("F/C=C/F", StereoLigandKind.ImplicitHydrogen, StereoLigandKind.ImplicitHydrogen),
        ("C/N=N/C", StereoLigandKind.LonePair, StereoLigandKind.LonePair),
        ("C/C=N/O", StereoLigandKind.ImplicitHydrogen, StereoLigandKind.LonePair),
        ("O/N=C/C", StereoLigandKind.LonePair, StereoLigandKind.ImplicitHydrogen),
    ],
)
@pytest.mark.parametrize("resolve", [False, True])
def test_molecule_from_smiles_bond_frame(source, first, second, resolve):
    molecule = Molecule.from_smiles(source, resolve=resolve)
    if not resolve:
        first = second = StereoLigandKind.Virtual
    assert [
        (frame.site_id, frame.ligands, frame.kind, frame.coset)
        for frame in molecule.stereo_bonds
    ] == [
        (
            1,
            (
                StereoLigand(0, StereoLigandKind.Atom),
                StereoLigand(1, first),
                StereoLigand(3, StereoLigandKind.Atom),
                StereoLigand(2, second),
            ),
            StereoKind.CisTrans,
            StereoCoset.Lit(1),
        )
    ]


@pytest.mark.parametrize(
    ("source", "error_type", "message"),
    [
        (
            "F/C=C",
            ParseError,
            "directional bond 0 is not adjacent to a supported double bond",
        ),
        (
            r"F/C(\Cl)=CF",
            ParseError,
            "contradictory cis/trans markers at atom 1",
        ),
    ],
)
def test_molecule_from_smiles_bond_stereo_error(source, error_type, message):
    with pytest.raises(error_type, match=f"^{re.escape(message)}$"):
        Molecule.from_smiles(source)


def test_molecule_combine():
    left = Molecule.from_entries([AtomForm(Element("C"))])
    right = Molecule.from_entries(
        [AtomForm(Element("O")), AtomForm(Element("N"))],
        bonds=[(0, 1, BondForm(2))],
    )
    left_before = Molecule.from_entries([AtomForm(Element("C"))])
    right_before = Molecule.from_entries(
        [AtomForm(Element("O")), AtomForm(Element("N"))],
        bonds=[(0, 1, BondForm(2))],
    )

    combined = left.combine(right)

    assert combined == Molecule.from_entries(
        [
            AtomForm(Element("C")),
            AtomForm(Element("O")),
            AtomForm(Element("N")),
        ],
        bonds=[(1, 2, BondForm(2))],
    )
    assert left == left_before
    assert right == right_before


def test_molecule_combine_from():
    recipient = Molecule.from_entries([AtomForm(Element("C"))])
    other = Molecule.from_entries(
        [AtomForm(Element("O")), AtomForm(Element("N"))],
        bonds=[(0, 1, BondForm(2))],
    )
    other_before = Molecule.from_entries(
        [AtomForm(Element("O")), AtomForm(Element("N"))],
        bonds=[(0, 1, BondForm(2))],
    )

    result = recipient.combine_from(other)

    assert recipient == Molecule.from_entries(
        [
            AtomForm(Element("C")),
            AtomForm(Element("O")),
            AtomForm(Element("N")),
        ],
        bonds=[(1, 2, BondForm(2))],
    )
    assert result is None
    assert other == other_before


def test_molecule_combine_from_alias():
    molecule = Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("O"))],
        bonds=[(0, 1, BondForm(1))],
    )

    result = molecule.combine_from(molecule)

    assert result is None
    assert molecule == Molecule.from_entries(
        [
            AtomForm(Element("C")),
            AtomForm(Element("O")),
            AtomForm(Element("C")),
            AtomForm(Element("O")),
        ],
        bonds=[(0, 1, BondForm(1)), (2, 3, BondForm(1))],
    )


def test_molecule_combine_all():
    molecules = [
        Molecule.from_entries([AtomForm(Element("C"))]),
        Molecule.from_entries(
            [AtomForm(Element("O")), AtomForm(Element("N"))],
            bonds=[(0, 1, BondForm(2))],
        ),
        Molecule.from_entries([AtomForm(Element("F"))]),
    ]
    snapshots = [
        Molecule.from_entries([AtomForm(Element("C"))]),
        Molecule.from_entries(
            [AtomForm(Element("O")), AtomForm(Element("N"))],
            bonds=[(0, 1, BondForm(2))],
        ),
        Molecule.from_entries([AtomForm(Element("F"))]),
    ]

    combined = Molecule.combine_all(
        molecule for molecule in molecules
    )

    assert combined == Molecule.from_entries(
        [
            AtomForm(Element("C")),
            AtomForm(Element("O")),
            AtomForm(Element("N")),
            AtomForm(Element("F")),
        ],
        bonds=[(1, 2, BondForm(2))],
    )
    assert molecules == snapshots


def test_molecule_combine_all_empty():
    assert Molecule.combine_all([]) == Molecule()


def test_correspondence_constructor():
    pairs = [(2, 0), (0, 2)]
    correspondence = Correspondence(pairs, 3, 3)
    pairs.clear()
    for result in (
        correspondence.matched_pairs,
        correspondence.left_unmatched,
        correspondence.right_unmatched,
    ):
        assert type(result) is tuple
        with pytest.raises(TypeError):
            result[0] = None
    assert all(type(pair) is tuple for pair in correspondence.matched_pairs)
    assert Correspondence(
        correspondence.matched_pairs,
        correspondence.left_count,
        correspondence.right_count,
    ) == correspondence

    assert correspondence.matched_pairs == ((0, 2), (2, 0))
    assert correspondence.left_count == 3
    assert correspondence.right_count == 3
    assert correspondence.left_unmatched == (1,)
    assert correspondence.right_unmatched == (1,)
    assert repr(correspondence) == (
        "Correspondence(matched_pairs=[(0, 2), (2, 0)], "
        "left_count=3, right_count=3)"
    )


@pytest.mark.parametrize(
    "matched_pairs,left_count,right_count,message",
    [
        pytest.param(
            [(2, 0)],
            2,
            1,
            "left id 2 is out of range for 2 entries",
            id="left-out-of-range",
        ),
        pytest.param(
            [(0, 1)],
            1,
            1,
            "right id 1 is out of range for 1 entries",
            id="right-out-of-range",
        ),
        pytest.param(
            [(0, 0), (0, 1)],
            1,
            2,
            "left id 0 occurs more than once",
            id="duplicate-left",
        ),
        pytest.param(
            [(0, 0), (1, 0)],
            2,
            1,
            "right id 0 occurs more than once",
            id="duplicate-right",
        ),
    ],
)
def test_correspondence_constructor_error(
    matched_pairs, left_count, right_count, message
):
    with pytest.raises(ValueError, match=rf"^{re.escape(message)}$"):
        Correspondence(matched_pairs, left_count, right_count)


def test_correspondence_value():
    combined = Molecule.from_entries(
        [AtomForm(Element("C"))]
    ).combine(
        Molecule.from_entries(
            [AtomForm(Element("O")), AtomForm(Element("N"))],
            bonds=[(0, 1, BondForm(2))],
        )
    )
    _, source_to_component = combined.tracked_split()[1]
    correspondence = source_to_component.reverse().atoms

    assert isinstance(correspondence, Correspondence)
    assert len(correspondence) == 2
    assert correspondence.matched_pairs == ((0, 1), (1, 2))
    assert correspondence.left_count == 2
    assert correspondence.right_count == 3
    assert correspondence.left_unmatched == ()
    assert correspondence.right_unmatched == (0,)
    assert correspondence.right_of(0) == 1
    assert correspondence.right_of(2) is None
    assert correspondence.left_of(2) == 1
    assert correspondence.left_of(0) is None
    assert not correspondence.is_total()

    reverse = correspondence.reverse()
    composite = correspondence.compose(reverse)

    assert reverse.matched_pairs == ((1, 0), (2, 1))
    assert reverse.left_count == 3
    assert reverse.right_count == 2
    assert composite.matched_pairs == ((0, 0), (1, 1))
    assert composite.is_total()
    assert Correspondence.compose_all(
        item for item in [correspondence, reverse]
    ) == composite
    assert Correspondence.compose_all(iter(())) is None


@pytest.mark.parametrize("right_count,next_left_count", [(3, 1), (1, 3), (0, 1)])
def test_correspondence_compose_error(right_count, next_left_count):
    left = Correspondence([], 2, right_count)
    right = Correspondence([], next_left_count, 2)
    message = f"intermediate counts differ: {right_count} and {next_left_count}"
    with pytest.raises(ValueError, match=message):
        left.compose(right)
    with pytest.raises(ValueError, match=message):
        Correspondence.compose_all([left.reverse(), left, right])


@pytest.mark.parametrize(
    "entity_kind",
    [
        "atoms", "bonds", "dative_bonds", "aromatic_systems",
        "multicenter_bonds", "noncovalent_bonds", "stereo_atoms", "stereo_bonds",
    ],
)
def test_molecule_correspondence_empty(entity_kind):
    correspondence = MoleculeCorrespondence.empty()

    assert getattr(correspondence, entity_kind) == Correspondence([], 0, 0)


def test_molecule_correspondence_compose_error():
    molecule = Molecule.from_entries([AtomForm(Element("C"))])
    combined = molecule.combine(molecule)
    _, source_to_component = combined.tracked_split()[1]
    correspondence = source_to_component.reverse()
    with pytest.raises(ValueError, match="atom: intermediate counts differ: 2 and 1"):
        correspondence.compose(correspondence)
    with pytest.raises(ValueError, match="atom: intermediate counts differ: 2 and 1"):
        MoleculeCorrespondence.compose_all([correspondence, correspondence])


def test_molecule_correspondence_value():
    combined = Molecule.from_entries(
        [AtomForm(Element("C"))]
    ).combine(
        Molecule.from_entries(
            [AtomForm(Element("O")), AtomForm(Element("N"))],
            bonds=[(0, 1, BondForm(2))],
        )
    )

    _, source_to_component = combined.tracked_split()[1]
    correspondence = source_to_component.reverse()
    assert not correspondence.is_total()

    reverse = correspondence.reverse()
    composite = correspondence.compose(reverse)

    assert reverse.atoms.matched_pairs == ((1, 0), (2, 1))
    assert reverse.bonds.matched_pairs == ((0, 0),)
    assert not reverse.is_total()
    assert composite.atoms.matched_pairs == ((0, 0), (1, 1))
    assert composite.bonds.matched_pairs == ((0, 0),)
    assert composite.is_total()
    assert MoleculeCorrespondence.compose_all(
        item for item in [correspondence, reverse]
    ) == composite
    assert MoleculeCorrespondence.compose_all(iter(())) is None


def test_molecule_correspondence_constructor():
    component = Correspondence([(0, 1)], 2, 3)
    empty = Correspondence([], 0, 0)
    correspondence = MoleculeCorrespondence(
        component, empty, empty, empty, empty, empty, empty, empty
    )

    assert correspondence.atoms == component
    assert correspondence.bonds == empty


@pytest.mark.parametrize("method", ["edit", "apply", "tracked_apply"])
def test_molecule_apply_identity(method):
    molecule = Molecule.parse('{:atoms ["C"]}')
    alias = molecule
    copied = molecule.copy()
    if method == "edit":
        result = molecule.edit().finish()
    else:
        result = getattr(molecule, method)(Edits())
        if method == "tracked_apply":
            result = result[0]
    assert result == copied
    result.atoms[0].charge = 1
    assert result == Molecule.parse('{:atoms ["C#c1"]}')
    assert alias == molecule == copied == Molecule.parse('{:atoms ["C"]}')
    alias.atoms[0].charge = -1
    assert molecule == Molecule.parse('{:atoms ["C#c-1"]}')
    assert result == Molecule.parse('{:atoms ["C#c1"]}')


@pytest.mark.parametrize("method", ["apply", "tracked_apply"])
@pytest.mark.parametrize(("kind", "error", "message"), [
    ("application", TransactionError, "atom handle 7"),
    ("integrity", InvalidStructureError, "parallel bonds"),
])
def test_molecule_apply_error(method, kind, error, message):
    molecule = Molecule.parse('{:atoms ["C" "N"] :bonds [[0 1 "1"]]}')
    copied = molecule.copy()
    view = molecule.atoms[0]
    edits = Edits()
    edits.add_atom(AtomForm.parse("O"))
    if kind == "application":
        edits.remove_topology([7], [])
    else:
        edits.add_bond(0, 1, BondForm(1))
    with pytest.raises(error, match=message):
        getattr(molecule, method)(edits)
    with pytest.raises(ConsumedError, match="^Edits has been consumed$"):
        len(edits)
    assert view.id == 0
    assert molecule == copied == Molecule.parse('{:atoms ["C" "N"] :bonds [[0 1 "1"]]}')


@pytest.mark.parametrize("method", ["apply", "tracked_apply"])
def test_molecule_apply_argument_error(method):
    molecule = Molecule.parse('{:atoms ["C"]}')
    view = molecule.atoms[0]
    with pytest.raises(TypeError):
        getattr(molecule, method)(None)
    assert view.id == 0
    assert molecule == Molecule.parse('{:atoms ["C"]}')


@pytest.mark.parametrize("method", ["apply", "tracked_apply"])
@pytest.mark.parametrize("editor", [False, True])
def test_molecule_apply_consumed_edits(method, editor):
    edits = Edits()
    Molecule().apply(edits)
    receiver = Molecule.parse('{:atoms ["C"]}')
    view = receiver.atoms[0]
    if editor:
        receiver = receiver.edit()

    with pytest.raises(ConsumedError, match="^Edits has been consumed$"):
        getattr(receiver, method)(edits)
    if editor:
        assert receiver.finish() == Molecule.parse('{:atoms ["C"]}')
    else:
        assert receiver == Molecule.parse('{:atoms ["C"]}')
    assert view.id == 0


def test_molecule_tracked_apply():
    molecule = Molecule.parse('{:atoms ["N#h3"]}')
    edits = Edits.parse('[{:atom {:add "C#h4"}}]')

    copied = Edits(list(edits))
    original = molecule.copy()
    product, correspondence = molecule.tracked_apply(edits)

    assert product == original.apply(copied)
    assert molecule == original == Molecule.parse('{:atoms ["N#h3"]}')
    assert correspondence.atoms == Correspondence([(0, 0)], 1, 2)
    assert correspondence.bonds == Correspondence([], 0, 0)


def test_molecule_tracked_extract():
    molecule = Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("O")), AtomForm(Element("N"))],
        bonds=[(0, 1, BondForm(1)), (1, 2, BondForm(1))],
    )
    empty = Correspondence([], 0, 0)
    selection = MoleculeCorrespondence(
        Correspondence([(0, 2), (1, 0)], 2, 3),
        Correspondence([], 0, 2),
        empty,
        empty,
        empty,
        empty,
        empty,
        empty,
    )

    extracted, compaction = molecule.tracked_extract(selection)

    assert isinstance(compaction, MoleculeCompaction)
    assert extracted == molecule.extract(selection)
    assert extracted == Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("N"))]
    )
    assert compaction.atoms.removed == (1,)
    assert compaction.bonds.removed == (0, 1)


def test_molecule_split():
    molecule = Molecule.from_entries(
        [
            AtomForm(Element("C")),
            AtomForm(Element("O")),
            AtomForm(Element("N")),
        ],
        bonds=[(1, 2, BondForm(2))],
    )

    components = molecule.tracked_split()
    assert molecule.split() == [component for component, _ in components]

    assert [component for component, _ in components] == [
        Molecule.from_entries([AtomForm(Element("C"))]),
        Molecule.from_entries(
            [AtomForm(Element("O")), AtomForm(Element("N"))],
            bonds=[(0, 1, BondForm(2))],
        ),
    ]
    assert [
        correspondence.atoms.matched_pairs for _, correspondence in components
    ] == [((0, 0),), ((1, 0), (2, 1))]
    assert [
        correspondence.bonds.matched_pairs for _, correspondence in components
    ] == [(), ((0, 0),)]
    assert [
        (correspondence.atoms.left_count, correspondence.atoms.right_count)
        for _, correspondence in components
    ] == [(3, 1), (3, 2)]
    assert [
        (correspondence.bonds.left_count, correspondence.bonds.right_count)
        for _, correspondence in components
    ] == [(1, 0), (1, 1)]


def test_molecule_split_empty():
    assert Molecule().split() == []
    assert Molecule().tracked_split() == []


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("{}", False),
        ('{:atoms ["C#h*"]}', False),
        ('{:atoms ["C" "*#i1"]}', True),
    ],
)
def test_molecule_has_wildcards(source, expected):
    assert Molecule.parse(source).has_wildcards() is expected


def test_molecule_bonds_error():
    with pytest.raises(IndexError):
        Molecule.from_entries([AtomForm(Element("C"))]).bonds[0]


def test_molecule_eq():
    assert Molecule() == Molecule()


@pytest.mark.parametrize(
    ("molecule", "expected"),
    [
        (Molecule(), "Molecule(atoms=0, bonds=0)"),
        (
            Molecule.from_entries(
                [
                    AtomForm(Element("C")),
                    AtomForm(Element("C")),
                    AtomForm(Element("O")),
                ],
                bonds=[(0, 1, BondForm(1))],
                aromatic_systems=[([0, 1, 2], AromaticSystemForm([1, 1, 1]))],
                noncovalent_bonds=[
                    (
                        [0, 2],
                        NoncovalentBondForm(NoncovalentBondKind.HydrogenBond),
                    )
                ],
            ),
            "Molecule(atoms=3, bonds=1, aromatic_systems=1, noncovalent_bonds=1)",
        ),
    ],
)
def test_molecule_repr(molecule, expected):
    assert repr(molecule) == expected
