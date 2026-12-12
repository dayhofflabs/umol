import pytest
from umol import (
    AddStereoConfig,
    ContradictionError,
    Element,
    ElementScope,
    InvalidatedViewError,
    Molecule,
    MoleculeDefaults,
    RemoveStereoConfig,
    RemoveStereoMode,
    StereoAtomForm,
    StereoBondForm,
    StereogenicSiteKind,
    StereoInconsistency,
    StereoKind,
    StereoKindModel,
    StereoModel,
    StereoSelection,
    StereoSite,
)


@pytest.fixture
def stereo_source():
    return Molecule.parse(
        """{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )


@pytest.fixture
def stereo_determined():
    return Molecule.parse(
        """{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct0"}]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )


@pytest.fixture
def stereo_added():
    return Molecule.parse(
        '{:atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"] '
        ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]] '
        ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}] '
        ':stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]}',
        defaults=MoleculeDefaults.concrete(),
    )


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
@pytest.mark.parametrize("kwargs", [{}, {"config": AddStereoConfig()}])
def test_molecule_add_stereo(stereo_source, stereo_added, method, kwargs):
    original = stereo_source.copy()
    alias = stereo_source
    atom = stereo_source.atoms[0]
    constraints = atom.constraints
    iterator = iter(stereo_source.atoms)
    result = getattr(stereo_source, method)(StereoModel.default(), **kwargs)
    if method == "add_stereo":
        assert result == stereo_added
        assert stereo_source == original
        assert atom.element == original.atoms[0].element
        assert next(iterator).element == original.atoms[0].element
        assert len(constraints) == 2
        result.atoms[0].charge = 1
        assert alias == original
    else:
        assert result is None
        assert alias == stereo_added
        with pytest.raises(InvalidatedViewError):
            _ = atom.element
        with pytest.raises(InvalidatedViewError):
            _ = len(constraints)
        with pytest.raises(InvalidatedViewError):
            next(iterator)


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
def test_molecule_add_stereo_identity(stereo_determined, method):
    original = stereo_determined.copy()
    atom = stereo_determined.atoms[0]
    result = getattr(stereo_determined, method)(StereoModel.default())
    if method == "add_stereo":
        assert result == original
        assert atom.element == original.atoms[0].element
    else:
        assert result is None
        with pytest.raises(InvalidatedViewError):
            _ = atom.element
    assert stereo_determined == original


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
def test_molecule_add_stereo_selection(stereo_source, method):
    expected = Molecule.parse(
        """{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )
    config = AddStereoConfig(
        selection=StereoSelection(
            sites={StereoSite.Bond(4)}, kinds={StereoKind.CisTrans}
        )
    )
    result = getattr(stereo_source, method)(StereoModel.default(), config=config)
    assert (result if method == "add_stereo" else stereo_source) == expected
    if method.endswith("_into"):
        assert result is None


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
@pytest.mark.parametrize(
    "selection,rows",
    [
        (
            None,
            '{:site 0 :ligands [1 3 4 [:h 0]] :attrs "Th*"} '
            '{:site 2 :ligands [1 3 5 [:h 2]] :attrs "Th*"}',
        ),
        (
            StereoSelection(
                sites={StereoSite.Atom(0)},
                stereogenic_site_kinds={StereogenicSiteKind.Configurational},
            ),
            '{:site 0 :ligands [1 3 4 [:h 0]] :attrs "Th*"}',
        ),
    ],
    ids=["all_candidates", "selected_output"],
)
def test_molecule_add_stereo_context(method, selection, rows):
    molecule = Molecule.parse(
        """{:atoms ["C#h" "C#h2" "C#h" "C#h2" "Cl" "Cl"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "1"] [2 5 "1"]]}""",
        defaults=MoleculeDefaults.concrete(),
    )
    original = molecule.copy()
    expected = Molecule.parse(
        f"""{{:atoms ["C#h" "C#h2" "C#h" "C#h2" "Cl" "Cl"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "1"] [2 5 "1"]]
        :stereo-atoms [{rows}]}}""",
        defaults=MoleculeDefaults.concrete(),
    )
    result = getattr(molecule, method)(
        StereoModel.default(), config=AddStereoConfig(selection=selection)
    )
    if method == "add_stereo":
        assert result == expected
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected


def test_molecule_add_stereo_enumeration():
    source = Molecule.parse(
        """{:atoms ["C#h" "C#h2" "C#h" "C#h2" "Cl" "Cl"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "1"] [2 5 "1"]]}""",
        defaults=MoleculeDefaults.concrete(),
    )
    added = source.add_stereo(StereoModel.default())
    results = list(
        added.enumerate_stereo(
            StereoModel.default(), sites=[StereoSite.Atom(0), StereoSite.Atom(2)]
        )
    )
    expected = [
        Molecule.parse(
            f"""{{:atoms ["C#h" "C#h2" "C#h" "C#h2" "Cl" "Cl"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "1"] [2 5 "1"]]
            :stereo-atoms [{{:site 0 :ligands [1 3 4 [:h 0]] :attrs "Th{first}"}}
                           {{:site 2 :ligands [1 3 5 [:h 2]] :attrs "Th{second}"}}]}}""",
            defaults=MoleculeDefaults.concrete(),
        )
        for first, second in [(0, 0), (0, 1), (1, 0), (1, 1)]
    ]
    assert results == expected
    for molecule in results:
        assert molecule.add_stereo(StereoModel.default()) == molecule


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
@pytest.mark.parametrize(
    ("model", "source_dsl", "expected_dsl"),
    [
        (
            StereoModel.default(),
            '{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]]}',
            '{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]] '
            ':stereo-atoms [{:site 4 :ligands [5 6 7 [:lp 4]] :attrs "Th*"}]}',
        ),
        (
            StereoModel(
                kind_models={
                    StereoKind.Tetrahedral: StereoKindModel(
                        element_scope=ElementScope.Any(),
                        lone_pair_scope=ElementScope.AllowList([Element("N")]),
                    ),
                    StereoKind.CisTrans: StereoKindModel(
                        element_scope=ElementScope.Any(),
                        lone_pair_scope=ElementScope.Any(),
                    ),
                },
                stereo_bond_min_ring_size=8,
                stereo_bond_e_min_ring_size=8,
            ),
            '{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]]}',
            '{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:lp 0]] :attrs "Th*"}]}',
        ),
        (
            StereoModel(
                kind_models={
                    StereoKind.Tetrahedral: StereoKindModel(
                        element_scope=ElementScope.Any(),
                        lone_pair_scope=ElementScope.AllowList([]),
                    ),
                    StereoKind.CisTrans: StereoKindModel(
                        element_scope=ElementScope.Any(),
                        lone_pair_scope=ElementScope.AllowList([]),
                    ),
                },
                stereo_bond_min_ring_size=8,
                stereo_bond_e_min_ring_size=8,
            ),
            '{:atoms ["C#h" "C#h" "F" "Cl" "C#h" "N#n" "F" "C#h3"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [4 5 "2"] [4 6 "1"] [5 7 "1"]]}',
            '{:atoms ["C#h" "C#h" "F" "Cl" "C#h" "N#n" "F" "C#h3"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [4 5 "2"] [4 6 "1"] [5 7 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct*"}]}',
        ),
    ],
    ids=["default_lone_pair_scope", "custom_tetrahedral_nitrogen", "custom_cis_trans_no_lone_pairs"],
)
def test_molecule_add_stereo_model(method, model, source_dsl, expected_dsl):
    molecule = Molecule.parse(source_dsl, defaults=MoleculeDefaults.concrete())
    original = molecule.copy()
    expected = Molecule.parse(expected_dsl, defaults=MoleculeDefaults.concrete())
    result = getattr(molecule, method)(model)
    if method == "add_stereo":
        assert result == expected
        assert molecule == original
    else:
        assert result is None
        assert molecule == expected


@pytest.mark.parametrize("method", ["remove_stereo", "remove_stereo_into"])
@pytest.mark.parametrize(
    "kwargs", [{}, {"config": RemoveStereoConfig(mode=RemoveStereoMode.All)}]
)
def test_molecule_remove_stereo(stereo_determined, method, kwargs):
    original = stereo_determined.copy()
    alias = stereo_determined
    atom = stereo_determined.atoms[0]
    result = getattr(stereo_determined, method)(StereoModel.default(), **kwargs)
    expected = Molecule.parse(
        """{
        :atoms ["C#D4" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2"] [5 7 "1"] [6 8 "1"]]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )
    if method == "remove_stereo":
        assert result == expected
        assert alias == original
        assert atom.element == original.atoms[0].element
    else:
        assert result is None
        assert alias == expected
        with pytest.raises(InvalidatedViewError):
            _ = atom.element


@pytest.mark.parametrize("method", ["remove_stereo", "remove_stereo_into"])
def test_molecule_remove_stereo_identity(stereo_determined, method):
    original = stereo_determined.copy()
    atom = stereo_determined.atoms[0]
    result = getattr(stereo_determined, method)(
        StereoModel.default(),
        config=RemoveStereoConfig(mode=RemoveStereoMode.Undetermined),
    )
    if method == "remove_stereo":
        assert result == original
        assert atom.element == original.atoms[0].element
    else:
        assert result is None
        with pytest.raises(InvalidatedViewError):
            _ = atom.element
    assert stereo_determined == original


@pytest.mark.parametrize("method", ["remove_stereo", "remove_stereo_into"])
def test_molecule_remove_stereo_selection(stereo_determined, method):
    expected = Molecule.parse(
        """{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )
    result = getattr(stereo_determined, method)(
        StereoModel.default(),
        config=RemoveStereoConfig(
            selection=StereoSelection(
                sites=[StereoSite.Atom(0), StereoSite.Bond(4)],
                kinds=[StereoKind.CisTrans],
                stereogenic_site_kinds=[StereogenicSiteKind.Constitutional],
            )
        ),
    )
    assert (result if method == "remove_stereo" else stereo_determined) == expected


@pytest.mark.parametrize("method", ["remove_stereo", "remove_stereo_into"])
def test_molecule_remove_stereo_undetermined(stereo_determined, method):
    stereo_determined.stereo_bonds[0] = StereoBondForm.parse("Ct*")
    expected = Molecule.parse(
        """{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
    }""",
        defaults=MoleculeDefaults.concrete(),
    )
    result = getattr(stereo_determined, method)(
        StereoModel.default(),
        config=RemoveStereoConfig(mode=RemoveStereoMode.Undetermined),
    )
    assert (result if method == "remove_stereo" else stereo_determined) == expected


@pytest.mark.parametrize(
    "method,config",
    [
        (
            "add_stereo",
            AddStereoConfig(selection=StereoSelection(sites={StereoSite.Atom(9)})),
        ),
        (
            "add_stereo_into",
            AddStereoConfig(selection=StereoSelection(sites={StereoSite.Atom(9)})),
        ),
        (
            "remove_stereo",
            RemoveStereoConfig(selection=StereoSelection(sites={StereoSite.Atom(9)})),
        ),
        (
            "remove_stereo_into",
            RemoveStereoConfig(selection=StereoSelection(sites={StereoSite.Atom(9)})),
        ),
    ],
)
def test_molecule_stereo_error(stereo_determined, method, config):
    original = stereo_determined.copy()
    atom = stereo_determined.atoms[0]
    with pytest.raises(IndexError) as caught:
        getattr(stereo_determined, method)(StereoModel.default(), config=config)
    assert caught.value.site == StereoSite.Atom(9)
    assert (
        str(caught.value)
        == "stereo selection references unavailable site Atom(AtomId(9))"
    )
    assert stereo_determined == original
    if method.endswith("_into"):
        with pytest.raises(InvalidatedViewError):
            _ = atom.element
    else:
        assert atom.element == original.atoms[0].element


@pytest.mark.parametrize("method", ["add_stereo", "add_stereo_into"])
def test_molecule_add_stereo_evidence(stereo_determined, method):
    stereo_determined.atoms[0].constraints.tetrahedral_stereo = False
    original = stereo_determined.copy()
    with pytest.raises(ContradictionError) as caught:
        getattr(stereo_determined, method)(StereoModel.default())
    assert caught.value.inconsistency == StereoInconsistency.TetrahedralStereoMismatch(
        atom=0, stereo_atom=0
    )
    assert stereo_determined == original


@pytest.mark.parametrize("method", ["remove_stereo", "remove_stereo_into"])
def test_molecule_remove_stereo_classification_identity(stereo_determined, method):
    stereo_determined.stereo_atoms[0] = StereoAtomForm.parse("Sp0")
    original = stereo_determined.copy()
    result = getattr(stereo_determined, method)(
        StereoModel.default(),
        config=RemoveStereoConfig(
            selection=StereoSelection(
                stereogenic_site_kinds={StereogenicSiteKind.Nonstereogenic}
            )
        ),
    )
    if method == "remove_stereo":
        assert result == original
    else:
        assert result is None
    assert stereo_determined == original


@pytest.mark.parametrize("method", ["add_stereo_into", "remove_stereo_into"])
def test_molecule_stereo_argument_error(stereo_source, method):
    atom = stereo_source.atoms[0]
    original = stereo_source.copy()
    with pytest.raises(TypeError):
        getattr(stereo_source, method)(StereoModel.default(), config="default")
    assert atom.element == original.atoms[0].element
    assert stereo_source == original


def test_molecule_remove_stereo_into_sequence(stereo_source, stereo_added):
    assert stereo_source.add_stereo_into(StereoModel.default()) is None
    assert stereo_source == stereo_added
    with pytest.raises(IndexError):
        stereo_source.remove_stereo_into(
            StereoModel.default(),
            config=RemoveStereoConfig(
                selection=StereoSelection(sites={StereoSite.Bond(7)})
            ),
        )
    assert stereo_source == stereo_added
