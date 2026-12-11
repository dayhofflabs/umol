import pytest

from umol import (
    AromaticityConfig,
    AromaticityFailurePolicy,
    AromaticityModel,
    AromaticityRule,
    AromaticityResolveConfig,
    AtomCompletions,
    AtomForm,
    AtomSelectionAlgorithm,
    AtomTypeRegistry,
    ChemistryModel,
    ElementScope,
    Edits,
    InvalidatedViewError,
    NumForm,
    IsotopePolicy,
    Molecule,
    MoleculeDefaults,
    ResolveConfig,
    RingConfig,
    SimpleCycleEnumerationAlgorithm,
    RelevantCycleEnumerationAlgorithm,
    ResolveReport,
    RollbackMethod,
    Solution,
    StereoFailurePolicy,
    StereoResolveConfig,
    UnderdeterminedError,
    ValenceModel,
    ValenceTable,
    ValenceTieBreak,
    WildcardPolicy,
)


@pytest.mark.parametrize(
    ("left", "right", "expected"),
    [
        (
            AromaticityFailurePolicy.Keep,
            AromaticityFailurePolicy.Keep,
            True,
        ),
    ],
)
def test_aromaticity_policy_equality(left, right, expected):
    assert (left == right) is expected


def test_aromaticity_policy_hash():
    policies = {
        AromaticityFailurePolicy.Keep: "failure",
    }

    assert policies[AromaticityFailurePolicy.Keep] == "failure"


@pytest.mark.parametrize(
    ("policy", "expected"),
    [
        (
            AromaticityFailurePolicy.Keep,
            "AromaticityFailurePolicy.Keep",
        ),
    ],
)
def test_aromaticity_policy_repr(policy, expected):
    assert repr(policy) == expected


@pytest.mark.parametrize(
    "policy",
    [
        AromaticityFailurePolicy.Keep,
    ],
)
def test_aromaticity_policy_mutation(policy):
    with pytest.raises(AttributeError):
        policy.value = "changed"


@pytest.mark.parametrize(
    ("left", "right", "expected"),
    [
        (StereoFailurePolicy.Keep, StereoFailurePolicy.Keep, True),
        (StereoFailurePolicy.Remove, StereoFailurePolicy.Error, False),
    ],
)
def test_stereo_policy_equality(left, right, expected):
    assert (left == right) is expected


def test_stereo_policy_hash():
    policies = {
        StereoFailurePolicy.Remove: "failure",
    }

    assert policies[StereoFailurePolicy.Remove] == "failure"


@pytest.mark.parametrize(
    ("policy", "expected"),
    [
        (StereoFailurePolicy.Remove, "StereoFailurePolicy.Remove"),
    ],
)
def test_stereo_policy_repr(policy, expected):
    assert repr(policy) == expected


@pytest.mark.parametrize(
    "policy",
    [
        StereoFailurePolicy.Keep,
    ],
)
def test_stereo_policy_mutation(policy):
    with pytest.raises(AttributeError):
        policy.value = "changed"


@pytest.mark.parametrize(
    ("algorithm", "expected"),
    [
        (AtomSelectionAlgorithm.FullDfs, "AtomSelectionAlgorithm.FullDfs"),
        (AtomSelectionAlgorithm.BacktrackingDfs, "AtomSelectionAlgorithm.BacktrackingDfs"),
    ],
)
def test_atom_selection_algorithm_repr(algorithm, expected):
    assert repr(algorithm) == expected


def test_atom_selection_algorithm_hash():
    algorithms = {
        AtomSelectionAlgorithm.FullDfs: "full",
        AtomSelectionAlgorithm.BacktrackingDfs: "pruned",
    }

    assert algorithms[AtomSelectionAlgorithm.FullDfs] == "full"
    assert algorithms[AtomSelectionAlgorithm.BacktrackingDfs] == "pruned"


def test_aromaticity_resolve_config_default():
    config = AromaticityResolveConfig()

    assert config.perception == AromaticityConfig()
    assert config.atom_selection_algorithm == AtomSelectionAlgorithm.BacktrackingDfs
    assert config.aromatic_valence_failure == AromaticityFailurePolicy.Error
    assert config.aromatic_system_failure == AromaticityFailurePolicy.Error
    assert config == AromaticityResolveConfig()


@pytest.mark.parametrize(
    (
        "atom_selection_algorithm",
        "aromatic_valence_failure",
        "aromatic_system_failure",
    ),
    [
        (
            AtomSelectionAlgorithm.BacktrackingDfs,
            AromaticityFailurePolicy.Error,
            AromaticityFailurePolicy.Error,
        ),
        (
            AtomSelectionAlgorithm.FullDfs,
            AromaticityFailurePolicy.Keep,
            AromaticityFailurePolicy.Keep,
        ),
    ],
)
def test_aromaticity_resolve_config_new(
    atom_selection_algorithm,
    aromatic_valence_failure,
    aromatic_system_failure,
):
    perception = AromaticityConfig()
    config = AromaticityResolveConfig(
        perception=perception,
        atom_selection_algorithm=atom_selection_algorithm,
        aromatic_valence_failure=aromatic_valence_failure,
        aromatic_system_failure=aromatic_system_failure,
    )

    assert config.perception == perception
    assert config.perception is not perception
    assert config.atom_selection_algorithm == atom_selection_algorithm
    assert config.aromatic_valence_failure == aromatic_valence_failure
    assert config.aromatic_system_failure == aromatic_system_failure


def test_aromaticity_resolve_config_new_error():
    with pytest.raises(TypeError):
        AromaticityResolveConfig(False, True)


@pytest.mark.parametrize(
    ("config", "expected"),
    [
        (
            AromaticityResolveConfig(),
            "AromaticityResolveConfig(perception=AromaticityConfig("
            "ring_config=RingConfig(simple_cycle_algorithm="
            "SimpleCycleEnumerationAlgorithm.ReadTarjan(), "
            "relevant_cycle_algorithm="
            "RelevantCycleEnumerationAlgorithm.Vismara()), "
            "connected_components_algorithm=ConnectedComponentsAlgorithm.Bfs(), "
            "maximum_independent_set_algorithm="
            "MaximumIndependentSetAlgorithm.BranchAndBound()), "
            "atom_selection_algorithm=AtomSelectionAlgorithm.BacktrackingDfs, "
            "aromatic_valence_failure=AromaticityFailurePolicy.Error, "
            "aromatic_system_failure=AromaticityFailurePolicy.Error)",
        ),
        (
            AromaticityResolveConfig(
                aromatic_valence_failure=AromaticityFailurePolicy.Keep,
                aromatic_system_failure=AromaticityFailurePolicy.Keep,
            ),
            "AromaticityResolveConfig(perception=AromaticityConfig("
            "ring_config=RingConfig(simple_cycle_algorithm="
            "SimpleCycleEnumerationAlgorithm.ReadTarjan(), "
            "relevant_cycle_algorithm="
            "RelevantCycleEnumerationAlgorithm.Vismara()), "
            "connected_components_algorithm=ConnectedComponentsAlgorithm.Bfs(), "
            "maximum_independent_set_algorithm="
            "MaximumIndependentSetAlgorithm.BranchAndBound()), "
            "atom_selection_algorithm=AtomSelectionAlgorithm.BacktrackingDfs, "
            "aromatic_valence_failure=AromaticityFailurePolicy.Keep, "
            "aromatic_system_failure=AromaticityFailurePolicy.Keep)",
        ),
    ],
)
def test_aromaticity_resolve_config_repr(config, expected):
    assert repr(config) == expected


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("perception", AromaticityConfig()),
        ("atom_selection_algorithm", AtomSelectionAlgorithm.FullDfs),
        ("aromatic_valence_failure", AromaticityFailurePolicy.Keep),
        ("aromatic_system_failure", AromaticityFailurePolicy.Keep),
    ],
)
def test_aromaticity_resolve_config_mutation(field, value):
    config = AromaticityResolveConfig()

    with pytest.raises(AttributeError):
        setattr(config, field, value)


def test_stereo_resolve_config_default():
    config = StereoResolveConfig()

    assert config.stereo_atom_failure == StereoFailurePolicy.Error
    assert config.stereo_bond_failure == StereoFailurePolicy.Error
    assert config.ring_config == RingConfig()
    assert config == StereoResolveConfig()


@pytest.mark.parametrize(
    ("stereo_atom_failure", "stereo_bond_failure"),
    [
        (StereoFailurePolicy.Error, StereoFailurePolicy.Error),
        (StereoFailurePolicy.Keep, StereoFailurePolicy.Remove),
        (StereoFailurePolicy.Remove, StereoFailurePolicy.Keep),
    ],
)
@pytest.mark.parametrize("ring_config", [None, RingConfig()])
def test_stereo_resolve_config_new(
    stereo_atom_failure, stereo_bond_failure, ring_config
):
    config = StereoResolveConfig(
        stereo_atom_failure=stereo_atom_failure,
        stereo_bond_failure=stereo_bond_failure,
        ring_config=ring_config,
    )

    assert config.stereo_atom_failure == stereo_atom_failure
    assert config.stereo_bond_failure == stereo_bond_failure
    assert config.ring_config == (ring_config or RingConfig())


@pytest.mark.parametrize(
    ("args", "kwargs", "message"),
    [
        pytest.param((True,), {}, "positional arguments", id="positional"),
        pytest.param(
            (),
            {"tetrahedral_stereo_failure": StereoFailurePolicy.Keep},
            "unexpected keyword argument 'tetrahedral_stereo_failure'",
            id="tetrahedral_stereo_failure",
        ),
        pytest.param(
            (),
            {"cis_trans_stereo_failure": StereoFailurePolicy.Remove},
            "unexpected keyword argument 'cis_trans_stereo_failure'",
            id="cis_trans_stereo_failure",
        ),
    ],
)
def test_stereo_resolve_config_new_error(args, kwargs, message):
    with pytest.raises(TypeError, match=message):
        StereoResolveConfig(*args, **kwargs)


@pytest.mark.parametrize(
    ("config", "expected"),
    [
        (
            StereoResolveConfig(),
            "StereoResolveConfig(stereo_atom_failure=StereoFailurePolicy.Error, "
            "stereo_bond_failure=StereoFailurePolicy.Error, ring_config=RingConfig(simple_cycle_algorithm=SimpleCycleEnumerationAlgorithm.ReadTarjan(), relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara()))",
        ),
        (
            StereoResolveConfig(
                stereo_atom_failure=StereoFailurePolicy.Remove,
                stereo_bond_failure=StereoFailurePolicy.Keep,
                ring_config=RingConfig(),
            ),
            "StereoResolveConfig(stereo_atom_failure=StereoFailurePolicy.Remove, "
            "stereo_bond_failure=StereoFailurePolicy.Keep, ring_config=RingConfig(simple_cycle_algorithm=SimpleCycleEnumerationAlgorithm.ReadTarjan(), relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara()))",
        ),
    ],
)
def test_stereo_resolve_config_repr(config, expected):
    assert repr(config) == expected


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("stereo_atom_failure", StereoFailurePolicy.Remove),
        ("stereo_bond_failure", StereoFailurePolicy.Keep),
        ("ring_config", RingConfig()),
    ],
)
def test_stereo_resolve_config_mutation(field, value):
    config = StereoResolveConfig()

    with pytest.raises(AttributeError):
        setattr(config, field, value)


@pytest.mark.parametrize("isotope", [IsotopePolicy.Strict, IsotopePolicy.Natural])
def test_resolve_config_isotope(isotope):
    config = ResolveConfig(
        isotope=isotope,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    assert config.isotope == isotope
    assert (config == ResolveConfig.default()) == (isotope == IsotopePolicy.Strict)
    assert {IsotopePolicy.Strict: "strict", IsotopePolicy.Natural: "natural"}[isotope] == (
        "strict" if isotope == IsotopePolicy.Strict else "natural"
    )


@pytest.mark.parametrize("wildcards", [WildcardPolicy.Strict, WildcardPolicy.Admit])
def test_resolve_config_wildcards(wildcards):
    config = ResolveConfig(
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
        wildcards=wildcards,
    )
    assert config.wildcards == wildcards
    assert (config == ResolveConfig.default()) == (wildcards == WildcardPolicy.Strict)
    assert len({WildcardPolicy.Strict, WildcardPolicy.Admit}) == 2


def test_resolve_config_default():
    config = ResolveConfig.default()

    assert config.isotope == IsotopePolicy.Strict
    assert config.wildcards == WildcardPolicy.Strict
    assert config.aromaticity == AromaticityResolveConfig()
    assert config.stereo == StereoResolveConfig()
    assert config == ResolveConfig.default()


@pytest.mark.parametrize(
    ("aromaticity", "stereo"),
    [
        (
            AromaticityResolveConfig(
                aromatic_valence_failure=AromaticityFailurePolicy.Keep,
            ),
            StereoResolveConfig(),
        ),
        (
            AromaticityResolveConfig(),
            StereoResolveConfig(stereo_atom_failure=StereoFailurePolicy.Keep),
        ),
    ],
)
def test_resolve_config_new(aromaticity, stereo):
    config = ResolveConfig(aromaticity=aromaticity, stereo=stereo)

    assert config.aromaticity == aromaticity
    assert config.aromaticity is not aromaticity
    assert config.stereo == stereo
    assert config.stereo is not stereo


def test_resolve_config_new_error():
    with pytest.raises(TypeError):
        ResolveConfig(AromaticityResolveConfig(), StereoResolveConfig())


@pytest.mark.parametrize(
    "other",
    [
        ResolveConfig(
            aromaticity=AromaticityResolveConfig(
                aromatic_system_failure=AromaticityFailurePolicy.Keep,
            ),
            stereo=StereoResolveConfig(),
        ),
        ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(
                stereo_atom_failure=StereoFailurePolicy.Keep,
            ),
        ),
    ],
)
def test_resolve_config_equality(other):
    assert ResolveConfig.default() != other


@pytest.mark.parametrize(
    ("config", "expected"),
    [
        (ResolveConfig.default(), "ResolveConfig.default()"),
        (
            ResolveConfig(
                aromaticity=AromaticityResolveConfig(
                    aromatic_valence_failure=AromaticityFailurePolicy.Keep,
                    aromatic_system_failure=AromaticityFailurePolicy.Keep,
                ),
                stereo=StereoResolveConfig(
                    stereo_atom_failure=StereoFailurePolicy.Keep,
                ),
            ),
            "ResolveConfig(isotope=IsotopePolicy.Strict, aromaticity=AromaticityResolveConfig(perception="
            "AromaticityConfig(ring_config=RingConfig(simple_cycle_algorithm="
            "SimpleCycleEnumerationAlgorithm.ReadTarjan(), "
            "relevant_cycle_algorithm="
            "RelevantCycleEnumerationAlgorithm.Vismara()), "
            "connected_components_algorithm=ConnectedComponentsAlgorithm.Bfs(), "
            "maximum_independent_set_algorithm="
            "MaximumIndependentSetAlgorithm.BranchAndBound()), "
            "atom_selection_algorithm=AtomSelectionAlgorithm.BacktrackingDfs, "
            "aromatic_valence_failure=AromaticityFailurePolicy.Keep, "
            "aromatic_system_failure=AromaticityFailurePolicy.Keep), "
            "stereo=StereoResolveConfig(stereo_atom_failure="
            "StereoFailurePolicy.Keep, stereo_bond_failure="
            "StereoFailurePolicy.Error, ring_config=RingConfig(simple_cycle_algorithm=SimpleCycleEnumerationAlgorithm.ReadTarjan(), relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara())), wildcards=WildcardPolicy.Strict)",
        ),
    ],
)
def test_resolve_config_repr(config, expected):
    assert repr(config) == expected


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("isotope", IsotopePolicy.Natural),
        ("wildcards", WildcardPolicy.Admit),
        ("aromaticity", AromaticityResolveConfig()),
        ("stereo", StereoResolveConfig()),
    ],
)
def test_resolve_config_mutation(field, value):
    config = ResolveConfig.default()

    with pytest.raises(AttributeError):
        setattr(config, field, value)


@pytest.mark.parametrize(
    ("source", "valence"),
    [
        ("C", ValenceModel.counts(ValenceTable.default())),
        ("*", ValenceModel.smiles()),
    ],
)
def test_molecule_from_smiles_underdetermined(source, valence):
    default = ChemistryModel.default()
    model = ChemistryModel(
        connectivity=default.connectivity,
        valence=valence,
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    with pytest.raises(UnderdeterminedError) as excinfo:
        Molecule.from_smiles(source, chemistry_model=model)

    assert str(excinfo.value) == "resolution underdetermined"
    assert not hasattr(excinfo.value, "report")


@pytest.mark.parametrize(
    ("source", "removed", "site_kind", "diagnostic"),
    [
        pytest.param(
            '{:atoms ["C#h3" "S#n2#T+" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"]]}',
            '{:atoms ["C#h3" "S#n2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"]]}',
            "atom",
            "stereo inconsistency: tetrahedral stereo constraint at atom AtomId(1) "
            "cannot be realized",
            id="atom_constraint",
        ),
        pytest.param(
            '{:atoms ["C#h2" "C#h2"] :bonds [[0 1 "2#C+"]]}',
            '{:atoms ["C#h2" "C#h2"] :bonds [[0 1 "2"]]}',
            "bond",
            "stereo inconsistency: cis-trans stereo constraint at bond BondId(0) "
            "cannot be realized",
            id="bond_constraint",
        ),
        pytest.param(
            '{:atoms ["C#h1" "F#n3" "Cl#n3" "Br#n3"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Sp0"}]}',
            '{:atoms ["C#h1" "F#n3" "Cl#n3" "Br#n3"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}',
            "atom",
            "stereo inconsistency: stereo atom StereoAtomId(0) cannot be realized",
            id="atom_entity",
        ),
        pytest.param(
            '{:atoms ["C#h1" "C#h1" "F#n3" "Cl#n3"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Th0"}]}',
            '{:atoms ["C#h1" "C#h1" "F#n3" "Cl#n3"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}',
            "bond",
            "stereo inconsistency: stereo bond StereoBondId(0) cannot be realized",
            id="bond_entity",
        ),
    ],
)
@pytest.mark.parametrize(
    "atom_failure",
    [StereoFailurePolicy.Error, StereoFailurePolicy.Keep, StereoFailurePolicy.Remove],
)
@pytest.mark.parametrize(
    "bond_failure",
    [StereoFailurePolicy.Error, StereoFailurePolicy.Keep, StereoFailurePolicy.Remove],
)
@pytest.mark.parametrize("method", ["resolve", "resolve_into"])
def test_molecule_resolve_stereo_failure(
    source, removed, site_kind, diagnostic, atom_failure, bond_failure, method
):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    result = getattr(molecule, method)(
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(
                stereo_atom_failure=atom_failure,
                stereo_bond_failure=bond_failure,
            ),
        ),
    )
    failure = atom_failure if site_kind == "atom" else bond_failure
    if failure == StereoFailurePolicy.Error:
        assert isinstance(result, Solution.Contradictory)
        assert str(result.contradiction) == diagnostic
        assert molecule == original
    else:
        expected = (
            original
            if failure == StereoFailurePolicy.Keep
            else Molecule.parse(removed, defaults=MoleculeDefaults.concrete())
        )
        assert isinstance(result, Solution.Determined)
        assert result.molecule == (expected if method == "resolve" else None)
        assert molecule == (original if method == "resolve" else expected)


@pytest.mark.parametrize(
    "source,expected",
    [
        pytest.param(
            '{:atoms ["C#T!" "F#n3" "Cl#n3" "Br#n3" "I#n3"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}',
            "stereo inconsistency: tetrahedral stereo constraint at atom AtomId(0) "
            "disagrees with stereo atom StereoAtomId(0)",
            id="tetrahedral",
        ),
        pytest.param(
            '{:atoms ["C" "C" "F#n3" "Cl#n3" "Br#n3" "I#n3"] '
            ':bonds [[0 1 "2#C!"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]}',
            "stereo inconsistency: cis-trans stereo constraint at bond BondId(0) "
            "disagrees with stereo bond StereoBondId(0)",
            id="cis_trans",
        ),
    ],
)
@pytest.mark.parametrize("failure", [StereoFailurePolicy.Error, StereoFailurePolicy.Keep, StereoFailurePolicy.Remove])
def test_molecule_resolve_into_stereo_mismatch(source, expected, failure):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    result = molecule.resolve_into(
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(
                stereo_atom_failure=failure,
                stereo_bond_failure=failure,
            ),
        ),
    )
    assert isinstance(result, Solution.Contradictory)
    assert str(result.contradiction) == expected
    assert molecule == original


@pytest.mark.parametrize("method", ["resolve_with_report", "resolve_into_with_report"])
def test_molecule_resolve_with_report(method):
    source = Molecule.parse('{:atoms ["C#i=#c0#u0#s#v0#a!"]}')
    default = ChemistryModel.default()
    result, report = getattr(source, method)(
        chemistry_model=ChemistryModel(
            connectivity=default.connectivity,
            valence=ValenceModel.counts(ValenceTable.default()),
            aromaticity=default.aromaticity,
            stereo=default.stereo,
        ),
    )
    assert isinstance(result, Solution.Underdetermined)
    assert isinstance(report, ResolveReport)
    assert type(report.tie_breaks) is tuple
    assert report.tie_breaks == ()
    completions = report.unresolved
    assert isinstance(completions, AtomCompletions)
    assert not completions.is_empty()
    assert len(completions) == 1
    assert completions.get(0) == [
        AtomForm.parse("C#i=#c0#h0#n2#u0#s#v0#a!"),
        AtomForm.parse("C#i=#c0#h2#n#u0#s#v0#a!"),
        AtomForm.parse("C#i=#c0#h4#n0#u0#s#v0#a!"),
    ]
    assert completions.get(1) is None
    assert completions.items() == [
        (
            0,
            [
                AtomForm.parse("C#i=#c0#h0#n2#u0#s#v0#a!"),
                AtomForm.parse("C#i=#c0#h2#n#u0#s#v0#a!"),
                AtomForm.parse("C#i=#c0#h4#n0#u0#s#v0#a!"),
            ],
        )
    ]
    assert repr(report) == (
        "ResolveReport(unresolved=AtomCompletions({0: "
        '["C#i=#c0#h0#n2#u0#s#v0#a!", "C#i=#c0#h2#n#u0#s#v0#a!", '
        '"C#i=#c0#h4#n0#u0#s#v0#a!"]}), tie_breaks=[])'
    )


@pytest.mark.parametrize("method", ["resolve_with_report", "resolve_into_with_report"])
@pytest.mark.parametrize("wildcards", [WildcardPolicy.Strict, WildcardPolicy.Admit])
def test_molecule_resolve_with_report_empty(method, wildcards):
    source = Molecule.parse('{:atoms ["C#c0#h4"]}')
    result, report = getattr(source, method)(
        resolve_config=ResolveConfig(
            isotope=IsotopePolicy.Strict,
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(),
            wildcards=wildcards,
        )
    )
    assert isinstance(result, Solution.Underdetermined)
    assert report.unresolved.is_empty()
    assert len(report.unresolved) == 0
    assert report.unresolved.items() == []
    assert type(report.tie_breaks) is tuple
    assert report.tie_breaks == ()
    assert repr(report) == "ResolveReport(unresolved=AtomCompletions({}), tie_breaks=[])"


@pytest.mark.parametrize("valence", [ValenceModel.smiles(), ChemistryModel.default().valence])
@pytest.mark.parametrize("isotope", [IsotopePolicy.Strict, IsotopePolicy.Natural])
@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("[CH4]", '{:atoms ["C#i=#c0#h4#n0#u0#s"]}'),
        ("[13CH4]", '{:atoms ["C#i13#c0#h4#n0#u0#s"]}'),
    ],
)
def test_molecule_from_smiles_isotope(valence, isotope, source, expected):
    defaults = ChemistryModel.default()
    model = ChemistryModel(
        connectivity=defaults.connectivity,
        valence=valence,
        aromaticity=defaults.aromaticity,
        stereo=defaults.stereo,
    )
    config = ResolveConfig(
        isotope=isotope,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    assert Molecule.from_smiles(
        source, chemistry_model=model, resolve_config=config
    ) == Molecule.parse(expected)


def test_molecule_from_smiles_isotope_default():
    expected = Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}')
    assert Molecule.from_smiles("C", resolve_config=ResolveConfig.default()) == expected
    assert Molecule.from_smiles("C") == expected


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            '{:atoms ["C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"] '
            ':bonds [[0 1 "1#a"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}',
            '{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            id="new_system",
        ),
        pytest.param(
            '{:atoms ["C#h#a{1,2}#D2" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1#a#R+"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            '{:atoms ["C#h#D2" "C#h" "C#h" "C#h" "C#h" "C#h"] '
            ':bonds [[0 1 "1#R+"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}',
            id="stored_system",
        ),
        pytest.param(
            '{:atoms ["C#h3#v1#a!" "C#h3#a!"] :bonds [[0 1 "1#a!"]]}',
            '{:atoms ["C#h3#a!" "C#h3#a!"] :bonds [[0 1 "1#a!"]]}',
            id="negative_assertions",
        ),
    ],
)
@pytest.mark.parametrize(
    "failure", [AromaticityFailurePolicy.Error, AromaticityFailurePolicy.Keep]
)
@pytest.mark.parametrize(
    ("method", "copying", "with_report", "rollback"),
    [
        ("resolve", True, False, None),
        ("resolve_with_report", True, True, None),
        ("resolve_into", False, False, RollbackMethod.Clone),
        ("resolve_into", False, False, RollbackMethod.Journal),
        ("resolve_into_with_report", False, True, RollbackMethod.Clone),
        ("resolve_into_with_report", False, True, RollbackMethod.Journal),
    ],
)
def test_molecule_resolve_aromaticity(
    source, expected, failure, method, copying, with_report, rollback
):
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    expected = Molecule.parse(expected, defaults=MoleculeDefaults.concrete())
    config = ResolveConfig(
        aromaticity=AromaticityResolveConfig(
            aromatic_valence_failure=failure,
            aromatic_system_failure=failure,
        ),
        stereo=StereoResolveConfig(),
    )
    kwargs = {} if copying else {"rollback_method": rollback}
    result = getattr(molecule, method)(resolve_config=config, **kwargs)
    if with_report:
        result, report = result
        assert report.unresolved.items() == []
        assert report.tie_breaks == ()
    if copying:
        assert result == Solution.Determined(molecule=expected)
        assert molecule == original
    else:
        assert result == Solution.Determined()
        assert molecule == expected
    assert expected.resolve(resolve_config=config) == Solution.Determined(molecule=expected)


@pytest.mark.parametrize(
    ("atoms", "can_resolve"),
    [
        ('["C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]', True),
        ('["*" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]', False),
    ],
    ids=["member-contributions", "missing-member-contribution"],
)
@pytest.mark.parametrize(
    "failure", [AromaticityFailurePolicy.Error, AromaticityFailurePolicy.Keep]
)
@pytest.mark.parametrize("rollback", [RollbackMethod.Clone, RollbackMethod.Journal])
@pytest.mark.parametrize("wildcards", [WildcardPolicy.Strict, WildcardPolicy.Admit])
def test_molecule_resolve_into_aromaticity_partial(
    atoms, can_resolve, failure, rollback, wildcards
):
    source = (
        f'{{:atoms {atoms} '
        ':bonds [[0 1 "1#a"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*"}]}'
    )
    molecule = Molecule.parse(source, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    config = ResolveConfig(
        aromaticity=AromaticityResolveConfig(
            aromatic_valence_failure=failure,
            aromatic_system_failure=failure,
        ),
        stereo=StereoResolveConfig(),
        wildcards=wildcards,
    )
    result = molecule.resolve_into(resolve_config=config, rollback_method=rollback)
    if can_resolve and wildcards == WildcardPolicy.Admit:
        expected = Molecule.parse(
            f'{{:atoms {atoms} '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
            ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*"}]}',
            defaults=MoleculeDefaults.concrete(),
        )
        assert result == Solution.Determined()
        assert molecule == expected
    else:
        assert result == Solution.Underdetermined()
        assert molecule == original


@pytest.mark.parametrize(
    ("source", "concrete", "expected"),
    [
        pytest.param(
            '{:atoms ["C#h4#v0"]}', True, '{:atoms ["C#h4"]}',
            id="concrete_atom",
        ),
        pytest.param(
            '{:atoms ["C#h4#v{0,1}"]}', True, '{:atoms ["C#h4"]}',
            id="valence_set",
        ),
        pytest.param(
            '{:atoms ["N#i=#c0#h3#v0#d1#t0" "B#i=#c0#h3#v0#d0#t1"] '
            ':dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}',
            False,
            '{:atoms ["N#h3" "B#h3"] '
            ':dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}',
            id="dative_completion",
        ),
        pytest.param(
            '{:atoms ["N#h3#v0#d1#t0" "B#h3#v0#d0#t1"] '
            ':dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}',
            True,
            '{:atoms ["N#h3" "B#h3"] '
            ':dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}',
            id="concrete_dative",
        ),
        pytest.param(
            '{:atoms ["C#h4#v0#d0#t0#D0"]}', True,
            '{:atoms ["C#h4#d0#t0#D0"]}',
            id="dative_absent",
        ),
    ],
)
@pytest.mark.parametrize("valence", [ValenceModel.smiles(), ChemistryModel.default().valence])
@pytest.mark.parametrize("rollback_method", [RollbackMethod.Clone, RollbackMethod.Journal])
@pytest.mark.parametrize(
    ("method", "copying", "with_report"),
    [
        ("resolve", True, False),
        ("resolve_with_report", True, True),
        ("resolve_into", False, False),
        ("resolve_into_with_report", False, True),
    ],
)
def test_molecule_resolve_valence(
    source, concrete, expected, valence, rollback_method, method, copying, with_report
):
    molecule = (
        Molecule.parse(source, defaults=MoleculeDefaults.concrete())
        if concrete else Molecule.parse(source)
    )
    original = molecule.copy()
    expected = Molecule.parse(expected, defaults=MoleculeDefaults.concrete())
    default = ChemistryModel.default()
    model = ChemistryModel(
        connectivity=default.connectivity,
        valence=valence,
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    kwargs = {} if copying else {"rollback_method": rollback_method}
    result = getattr(molecule, method)(chemistry_model=model, **kwargs)
    if with_report:
        result, report = result
        assert report.unresolved.items() == []
        assert report.tie_breaks == ()
    if copying:
        assert result == Solution.Determined(molecule=expected)
        assert molecule == original
    else:
        assert result == Solution.Determined()
        assert molecule == expected
    assert expected.resolve(chemistry_model=model) == Solution.Determined(molecule=expected)


@pytest.mark.parametrize(
    ("method", "copying", "with_report", "rollback_method"),
    [
        ("resolve", True, False, None),
        ("resolve_with_report", True, True, None),
        ("resolve_into", False, False, None),
        ("resolve_into", False, False, RollbackMethod.Clone),
        ("resolve_into", False, False, RollbackMethod.Journal),
        ("resolve_into_with_report", False, True, None),
        ("resolve_into_with_report", False, True, RollbackMethod.Clone),
        ("resolve_into_with_report", False, True, RollbackMethod.Journal),
    ],
)
@pytest.mark.parametrize("isotope", [IsotopePolicy.Strict, IsotopePolicy.Natural])
@pytest.mark.parametrize("chemistry_model", [None, ChemistryModel.default()])
@pytest.mark.parametrize("wildcards", [WildcardPolicy.Strict, WildcardPolicy.Admit])
def test_molecule_resolve_isotope(
    method, copying, with_report, rollback_method, isotope, chemistry_model, wildcards
):
    source = Molecule.parse('{:atoms ["C#c0#h4"]}')
    alias = source
    original = source.copy()
    atoms = source.atoms
    atom = atoms[0]
    constraints = atom.constraints
    atom_iter = iter(atoms)
    molecule_constraints = source.constraints
    constraint_iter = iter(molecule_constraints)
    config = ResolveConfig(
        isotope=isotope,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
        wildcards=wildcards,
    )
    kwargs = {} if rollback_method is None else {"rollback_method": rollback_method}
    result = getattr(source, method)(
        chemistry_model=chemistry_model, resolve_config=config, **kwargs
    )
    if chemistry_model is not None:
        assert chemistry_model == ChemistryModel.default()
    if with_report:
        result, report = result
        assert report.unresolved.items() == []
        assert report.tie_breaks == ()
    assert not hasattr(result, "report")
    if isotope == IsotopePolicy.Strict:
        assert result == Solution.Underdetermined()
        if not copying:
            assert alias == original
    else:
        expected = Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}')
        assert isinstance(result, Solution.Determined)
        if copying:
            assert result.molecule == expected
            assert result.molecule.edit().finish() == expected
            assert result.molecule == expected
        else:
            assert result == Solution.Determined()
            assert result.molecule is None
            assert alias == expected
            assert source.edit().finish() == expected
            assert source == expected
    assert source.atoms[0].id == 0
    if copying:
        assert alias == original
        assert len(atoms) == 1
        assert atom.id == 0
        assert atom.charge == NumForm.Lit(0)
        assert len(constraints) == 0
        assert next(atom_iter).id == 0
        assert len(molecule_constraints) == 0
        with pytest.raises(StopIteration):
            next(constraint_iter)
    else:
        for access in (
            lambda: len(atoms),
            lambda: atom.id,
            lambda: atom.charge,
            lambda: len(constraints),
            lambda: next(atom_iter),
            lambda: len(molecule_constraints),
            lambda: next(constraint_iter),
        ):
            with pytest.raises(InvalidatedViewError):
                access()
    assert original == Molecule.parse('{:atoms ["C#c0#h4"]}')


@pytest.mark.parametrize(
    ("method", "copying", "with_report"),
    [
        ("resolve", True, False),
        ("resolve_with_report", True, True),
        ("resolve_into", False, False),
        ("resolve_into_with_report", False, True),
    ],
)
@pytest.mark.parametrize("wildcards", [WildcardPolicy.Strict, WildcardPolicy.Admit])
def test_molecule_resolve_wildcard(method, copying, with_report, wildcards):
    source = Molecule.from_smiles("[1*]C", resolve=False)
    original = source.copy()
    view = source.atoms[0]
    defaults = ChemistryModel.default()
    result = getattr(source, method)(
        chemistry_model=ChemistryModel(
            connectivity=defaults.connectivity,
            valence=ValenceModel(
                candidates=defaults.valence.candidates, tie_break=ValenceTieBreak.MostSaturated
            ),
            aromaticity=defaults.aromaticity,
            stereo=defaults.stereo,
        ),
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(),
            isotope=IsotopePolicy.Natural,
            wildcards=wildcards,
        ),
    )
    admitted = wildcards == WildcardPolicy.Admit
    if with_report:
        result, report = result
        assert report.unresolved.items() == []
        assert report.tie_breaks == ((1,) if admitted else ())

    expected = Molecule.parse(
        '{:atoms ["*#i1" "C#i=#c0#h3#n0#u0#s"] :bonds [[0 1 "1#c0#u0#s"]]}'
    )
    if admitted:
        assert result == Solution.Determined(molecule=expected if copying else None)
    else:
        assert result == Solution.Underdetermined()
    assert source == (expected if admitted and not copying else original)
    if copying:
        assert view.is_wildcard()
    else:
        with pytest.raises(InvalidatedViewError):
            view.is_wildcard()


@pytest.mark.parametrize(
    ("method", "copying", "with_report", "rollback_method"),
    [
        ("resolve", True, False, None),
        ("resolve_with_report", True, True, None),
        ("resolve_into", False, False, None),
        ("resolve_into", False, False, RollbackMethod.Clone),
        ("resolve_into", False, False, RollbackMethod.Journal),
        ("resolve_into_with_report", False, True, None),
        ("resolve_into_with_report", False, True, RollbackMethod.Clone),
        ("resolve_into_with_report", False, True, RollbackMethod.Journal),
    ],
)
def test_molecule_resolve_identity(method, copying, with_report, rollback_method):
    source = Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}')
    original = source.copy()
    atom = source.atoms[0]
    kwargs = {} if rollback_method is None else {"rollback_method": rollback_method}
    result = getattr(source, method)(**kwargs)
    if with_report:
        result, report = result
        assert report.unresolved.items() == []
        assert report.tie_breaks == ()
    assert not hasattr(result, "report")
    assert source == original
    if copying:
        assert result.molecule == original
        assert result.molecule is not source
        result.molecule.atoms[0].charge = 1
        assert atom.charge == NumForm.Lit(0)
        atom.charge = -1
        assert result.molecule.atoms[0].charge == NumForm.Lit(1)
        assert source.atoms[0].charge == NumForm.Lit(-1)
    else:
        assert result == Solution.Determined()
        with pytest.raises(InvalidatedViewError):
            atom.charge = 1


@pytest.mark.parametrize(
    ("method", "copying", "with_report", "rollback_method"),
    [
        ("resolve", True, False, None),
        ("resolve_with_report", True, True, None),
        ("resolve_into", False, False, None),
        ("resolve_into", False, False, RollbackMethod.Clone),
        ("resolve_into", False, False, RollbackMethod.Journal),
        ("resolve_into_with_report", False, True, None),
        ("resolve_into_with_report", False, True, RollbackMethod.Clone),
        ("resolve_into_with_report", False, True, RollbackMethod.Journal),
    ],
)
def test_molecule_resolve_contradiction(method, copying, with_report, rollback_method):
    source = Molecule.parse('{:atoms ["C#c0#h5"]}')
    original = source.copy()
    atom = source.atoms[0]
    config = ResolveConfig(
        isotope=IsotopePolicy.Natural,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    default = ChemistryModel.default()
    model = ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    kwargs = {} if rollback_method is None else {"rollback_method": rollback_method}
    result = getattr(source, method)(
        chemistry_model=model, resolve_config=config, **kwargs
    )
    if with_report:
        result, report = result
        assert report is None
    assert isinstance(result, Solution.Contradictory)
    assert str(result.contradiction) == "no matching valence state"
    assert not hasattr(result, "report")
    assert source == original
    assert source.atoms[0].implicit_hydrogens == NumForm.Lit(5)
    if copying:
        assert atom.id == 0
        assert atom.implicit_hydrogens == NumForm.Lit(5)
    else:
        with pytest.raises(InvalidatedViewError):
            atom.id


@pytest.mark.parametrize(
    ("method", "copying", "rollback_method"),
    [
        ("resolve", True, None),
        ("resolve_with_report", True, None),
        ("resolve_into", False, None),
        ("resolve_into", False, RollbackMethod.Clone),
        ("resolve_into", False, RollbackMethod.Journal),
        ("resolve_into_with_report", False, None),
        ("resolve_into_with_report", False, RollbackMethod.Clone),
        ("resolve_into_with_report", False, RollbackMethod.Journal),
    ],
)
def test_molecule_resolve_error(method, copying, rollback_method):
    source = Molecule.parse(
        '{:atoms ["C#v2#a2" "C#v2#a2" "C#v2#a2" '
        '"C#v2#a2" "C#v2#a2" "C#v2#a2"] '
        ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] '
        '[3 4 "1"] [4 5 "1"] [5 0 "1"]]}'
    )
    original = source.copy()
    atom = source.atoms[0]
    default = ChemistryModel.default()
    model = ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.atom_typing(
            AtomTypeRegistry.from_atoms(
                [
                    AtomForm.parse("C#c0#h0#n0#u0#s#v2#a2"),
                ]
            )
        ),
        aromaticity=AromaticityModel(
            element_scope=ElementScope.Any(),
            exocyclic_scope=ElementScope.Any(),
            rule=AromaticityRule.Hmo(stabilization_threshold=0.5),
        ),
        stereo=default.stereo,
    )
    config = ResolveConfig(
        isotope=IsotopePolicy.Natural,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    kwargs = {} if rollback_method is None else {"rollback_method": rollback_method}
    with pytest.raises(
        RuntimeError,
        match="^hmo: missing parameters: no Van-Catledge parameters for C with 2 pi-electrons$",
    ):
        getattr(source, method)(chemistry_model=model, resolve_config=config, **kwargs)
    assert source == original
    assert source.atoms[0].id == 0
    if copying:
        assert atom.id == 0
    else:
        with pytest.raises(InvalidatedViewError):
            atom.id


@pytest.mark.parametrize(
    "method",
    ["resolve", "resolve_with_report", "resolve_into", "resolve_into_with_report"],
)
@pytest.mark.parametrize("argument", ["chemistry_model", "resolve_config"])
def test_molecule_resolve_arguments(method, argument):
    source = Molecule.from_smiles("C")
    original = source.copy()
    atom = source.atoms[0]
    with pytest.raises(TypeError):
        getattr(source, method)(**{argument: object()})
    assert source == original
    assert atom.id == 0


@pytest.mark.parametrize("method", ["resolve_into", "resolve_into_with_report"])
def test_molecule_resolve_into_arguments(method):
    source = Molecule.from_smiles("C")
    original = source.copy()
    atom = source.atoms[0]
    with pytest.raises(TypeError):
        getattr(source, method)(rollback_method=object())
    with pytest.raises(TypeError):
        getattr(source, method)(RollbackMethod.Journal)
    assert source == original
    assert atom.id == 0


@pytest.mark.parametrize(
    ("solution", "expected"),
    [
        (Solution.Determined(), "Solution.Determined(molecule=None)"),
        (Solution.Underdetermined(), "Solution.Underdetermined()"),
    ],
)
def test_solution_repr(solution, expected):
    assert repr(solution) == expected
    assert not hasattr(solution, "report")


@pytest.mark.parametrize("method", ["edit", "apply", "tracked_apply"])
def test_solution_molecule(method):
    source = Molecule.from_smiles("C")
    original = source.copy()
    result = source.resolve()
    molecule = result.molecule
    copied = molecule.copy()
    same = Solution.Determined(molecule=molecule)
    independent = Solution.Determined(molecule=copied)

    assert repr(result) == "Solution.Determined(molecule=Molecule(atoms=1, bonds=0))"
    assert result.molecule is molecule
    assert same.molecule is molecule
    assert result == independent
    molecule.atoms[0].charge = 1
    assert result.molecule.atoms[0].charge == NumForm.Lit(1)
    assert same == result
    assert independent != result
    assert independent.molecule == original

    view = molecule.atoms[0]
    if method == "edit":
        published = molecule.edit().finish()
    else:
        applied = getattr(molecule, method)(Edits())
        published = applied[0] if method == "tracked_apply" else applied
    assert published.atoms[0].charge == NumForm.Lit(1)
    assert result.molecule is molecule
    assert same == result
    assert result != independent
    assert independent != result
    assert repr(result) == "Solution.Determined(molecule=Molecule(atoms=1, bonds=0))"
    published.atoms[0].charge = -1
    assert view.charge == NumForm.Lit(1)
    assert same.molecule.atoms[0].charge == NumForm.Lit(1)
    assert published.atoms[0].charge == NumForm.Lit(-1)
    assert copied == original
    assert source == original
