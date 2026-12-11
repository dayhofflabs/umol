from umol import MoleculeRemapping
import re

import pytest

from umol import (
    AromaticSystemDelta,
    AromaticSystemForm,
    AromaticityFailurePolicy,
    AromaticityModel,
    AromaticityRule,
    AromaticityResolveConfig,
    AtomForm,
    AtomDelta,
    AtomFieldChange,
    AutomorphismAlgorithm,
    BondDelta,
    BondForm,
    ChemistryModel,
    CommonSubgraphEnumerationAlgorithm,
    Constraint,
    ConstraintDelta,
    Correspondence,
    ContradictionError,
    Edits,
    Delta,
    Deltas,
    Element,
    ElementScope,
    Entity,
    InvalidStructureError,
    MetadataError,
    ModelConversionError,
    IsotopePolicy,
    Molecule,
    MoleculeConstraint,
    MoleculeCorrespondence,
    ParseError,
    PathExpr,
    PreparedReaction,
    PreparedSubstructureHost,
    ReactionApplicationConfig,
    Reaction,
    ReactionCompositionConfig,
    ReactionDefaults,
    ReactionMetadata,
    RelevantCycleEnumerationAlgorithm,
    ResolveConfig,
    RingLimits,
    SmilesIoConfig,
    StereoResolveConfig,
    SubgraphIsomorphismAlgorithm,
    SubstructureMatchAlgorithm,
    TransactionError,
    UnderdeterminedError,
    ValenceEntry,
    ValenceModel,
    ValenceTable,
    WildcardPolicy,
    NumForm,
)


@pytest.fixture
def aromatic_lhs():
    return Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("N"))],
        aromatic_systems=[([0, 1], AromaticSystemForm([1, 2]))],
    )


def test_reaction_composition_config_default():
    config = ReactionCompositionConfig()

    assert config == ReactionCompositionConfig.default()
    assert (
        config.common_subgraph_enumeration_algorithm
        == CommonSubgraphEnumerationAlgorithm.DirectBacktracking()
    )
    assert repr(config) == (
        "ReactionCompositionConfig("
        "common_subgraph_enumeration_algorithm="
        "CommonSubgraphEnumerationAlgorithm.DirectBacktracking())"
    )


@pytest.mark.parametrize(
    "algorithm",
    [
        pytest.param(
            CommonSubgraphEnumerationAlgorithm.DirectBacktracking(),
            id="direct-backtracking",
        ),
        pytest.param(
            CommonSubgraphEnumerationAlgorithm.ModularProductBacktracking(),
            id="modular-product-backtracking",
        ),
    ],
)
def test_reaction_composition_config_value(algorithm):
    config = ReactionCompositionConfig(
        common_subgraph_enumeration_algorithm=algorithm,
    )
    equal = ReactionCompositionConfig(
        common_subgraph_enumeration_algorithm=algorithm,
    )

    assert config == equal
    assert config.common_subgraph_enumeration_algorithm == algorithm
    assert repr(config) == (
        "ReactionCompositionConfig("
        f"common_subgraph_enumeration_algorithm={algorithm!r})"
    )
    assert config != ReactionCompositionConfig(
        common_subgraph_enumeration_algorithm=(
            CommonSubgraphEnumerationAlgorithm.ModularProductBacktracking()
            if algorithm
            == CommonSubgraphEnumerationAlgorithm.DirectBacktracking()
            else CommonSubgraphEnumerationAlgorithm.DirectBacktracking()
        )
    )
    with pytest.raises(AttributeError):
        config.common_subgraph_enumeration_algorithm = algorithm


def test_reaction_application_config_default():
    config = ReactionApplicationConfig()

    assert config == ReactionApplicationConfig.default()
    assert config.match_algorithm == SubstructureMatchAlgorithm.GraphAndOverlays()
    assert (
        config.subgraph_isomorphism_algorithm
        == SubgraphIsomorphismAlgorithm.BitsetRi()
    )
    assert (
        config.relevant_cycle_algorithm
        == RelevantCycleEnumerationAlgorithm.Vismara()
    )
    assert config.automorphism_algorithm == AutomorphismAlgorithm.TrailIr()
    assert config.reduce_pattern_symmetry is False
    assert config.reduce_host_symmetry is False
    assert repr(config) == (
        "ReactionApplicationConfig("
        "match_algorithm=SubstructureMatchAlgorithm.GraphAndOverlays(), "
        "subgraph_isomorphism_algorithm="
        "SubgraphIsomorphismAlgorithm.BitsetRi(), "
        "relevant_cycle_algorithm="
        "RelevantCycleEnumerationAlgorithm.Vismara(), "
        "automorphism_algorithm=AutomorphismAlgorithm.TrailIr(), "
        "reduce_pattern_symmetry=False, "
        "reduce_host_symmetry=False)"
    )


@pytest.mark.parametrize(
    (
        "match_algorithm",
        "subiso_algorithm",
        "expected_repr",
        "automorphism_algorithm",
        "reduce_pattern_symmetry",
        "reduce_host_symmetry",
    ),
    [
        pytest.param(
            SubstructureMatchAlgorithm.GraphAndOverlays(),
            SubgraphIsomorphismAlgorithm.Vf2Rdkit(),
            "SubgraphIsomorphismAlgorithm.Vf2Rdkit()",
            AutomorphismAlgorithm.TrailIr(),
            False,
            False,
            id="vf2-rdkit",
        ),
        pytest.param(
            SubstructureMatchAlgorithm.GraphAndOverlays(),
            SubgraphIsomorphismAlgorithm.RayKirsch(),
            "SubgraphIsomorphismAlgorithm.RayKirsch()",
            AutomorphismAlgorithm.TrailIr(),
            True,
            False,
            id="ray-kirsch",
        ),
        pytest.param(
            SubstructureMatchAlgorithm.GraphAndOverlays(),
            SubgraphIsomorphismAlgorithm.BitsetRi(),
            "SubgraphIsomorphismAlgorithm.BitsetRi()",
            AutomorphismAlgorithm.Nauty(),
            True,
            True,
            id="bitset-ri",
        ),
        pytest.param(
            SubstructureMatchAlgorithm.GraphAndOverlays(),
            SubgraphIsomorphismAlgorithm.Glasgow(),
            "SubgraphIsomorphismAlgorithm.Glasgow()",
            AutomorphismAlgorithm.TrailIr(),
            False,
            True,
            id="glasgow",
        ),
        pytest.param(
            SubstructureMatchAlgorithm.Incidence(),
            SubgraphIsomorphismAlgorithm.Vf2Rdkit(),
            "SubgraphIsomorphismAlgorithm.Vf2Rdkit()",
            AutomorphismAlgorithm.Nauty(),
            True,
            True,
            id="incidence",
        ),
    ],
)
def test_reaction_application_config_value(
    match_algorithm,
    subiso_algorithm,
    expected_repr,
    automorphism_algorithm,
    reduce_pattern_symmetry,
    reduce_host_symmetry,
):
    config = ReactionApplicationConfig(
        match_algorithm=match_algorithm,
        subgraph_isomorphism_algorithm=subiso_algorithm,
        relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara(),
        automorphism_algorithm=automorphism_algorithm,
        reduce_pattern_symmetry=reduce_pattern_symmetry,
        reduce_host_symmetry=reduce_host_symmetry,
    )
    equal = ReactionApplicationConfig(
        match_algorithm=match_algorithm,
        subgraph_isomorphism_algorithm=subiso_algorithm,
        relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara(),
        automorphism_algorithm=automorphism_algorithm,
        reduce_pattern_symmetry=reduce_pattern_symmetry,
        reduce_host_symmetry=reduce_host_symmetry,
    )

    assert config == equal
    assert config.match_algorithm == match_algorithm
    assert config.subgraph_isomorphism_algorithm == subiso_algorithm
    assert (
        config.relevant_cycle_algorithm
        == RelevantCycleEnumerationAlgorithm.Vismara()
    )
    assert config.automorphism_algorithm == automorphism_algorithm
    assert config.reduce_pattern_symmetry is reduce_pattern_symmetry
    assert config.reduce_host_symmetry is reduce_host_symmetry
    assert repr(config) == (
        "ReactionApplicationConfig("
        f"match_algorithm={match_algorithm!r}, "
        f"subgraph_isomorphism_algorithm={expected_repr}, "
        "relevant_cycle_algorithm="
        "RelevantCycleEnumerationAlgorithm.Vismara(), "
        f"automorphism_algorithm={automorphism_algorithm!r}, "
        f"reduce_pattern_symmetry={reduce_pattern_symmetry!r}, "
        f"reduce_host_symmetry={reduce_host_symmetry!r})"
    )
    with pytest.raises(AttributeError):
        config.reduce_host_symmetry = False


def test_reaction_constructor():
    empty = Reaction()
    populated = Reaction(
        Molecule.from_entries([AtomForm(Element("C"))]),
        Deltas([Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]),
    )

    assert empty.lhs == Molecule()
    assert empty.deltas == Deltas()
    assert populated.lhs == Molecule.from_entries([AtomForm(Element("C"))])
    assert populated.deltas == Deltas(
        [Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]
    )


def test_reaction_constructor_integrity(aromatic_lhs):
    removal = Delta.AromaticSystem(
        AromaticSystemDelta.Remove(
            id=0,
            atoms=[0],
            attributes=AromaticSystemForm([1]),
        )
    )

    with pytest.raises(
        ValueError,
        match=re.escape(
            "reaction incidence does not match source entity "
            "AromaticSystem(AromaticSystemId(0))"
        ),
    ):
        Reaction(aromatic_lhs, Deltas([removal]))


def test_reaction_constructor_reordered_removal(aromatic_lhs):
    removal = Delta.AromaticSystem(
        AromaticSystemDelta.Remove(
            id=0,
            atoms=[1, 0],
            attributes=AromaticSystemForm([2, 1]),
        )
    )

    reaction = Reaction(aromatic_lhs, Deltas([removal]))

    assert reaction.deltas == Deltas([removal])


def test_reaction_snapshot_integrity_after_component_mutation(aromatic_lhs):
    reaction = Reaction(aromatic_lhs)
    reaction.deltas.append(
        Delta.AromaticSystem(
            AromaticSystemDelta.Remove(
                id=0,
                atoms=[0],
                attributes=AromaticSystemForm([1]),
            )
        )
    )

    with pytest.raises(
        ValueError,
        match=re.escape(
            "reaction incidence does not match source entity "
            "AromaticSystem(AromaticSystemId(0))"
        ),
    ):
        reaction.render()


def test_reaction_constructor_snapshot():
    lhs = Molecule.from_entries([AtomForm(Element("C"))])
    deltas = Deltas([Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))])
    reaction = Reaction(lhs, deltas)

    lhs.atoms[0].charge = 1
    deltas.append(Delta.Atom(AtomDelta.Add(id=2, attributes=AtomForm(Element("N")))))

    assert reaction.lhs.atoms[0].charge == NumForm.Undetermined()
    assert reaction.deltas == Deltas(
        [Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]
    )
    assert reaction.lhs is not lhs
    assert reaction.deltas is not deltas


def test_reaction_components():
    reaction = Reaction(
        Molecule.from_entries([AtomForm(Element("C"))]),
        Deltas(),
    )

    lhs = reaction.lhs
    deltas = reaction.deltas
    lhs.atoms[0].charge = -1
    deltas.append(Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O")))))

    assert reaction.lhs is lhs
    assert reaction.deltas is deltas
    assert reaction.lhs.atoms[0].charge == NumForm.Lit(-1)
    assert reaction.deltas == Deltas(
        [Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]
    )


@pytest.mark.parametrize("method", ["edit", "apply", "tracked_apply"])
def test_reaction_lhs_edit(method):
    reaction = Reaction(lhs=Molecule.parse('{:atoms ["C"]}'))
    lhs = reaction.lhs
    view = lhs.atoms[0]
    if method == "edit":
        product = lhs.edit().finish()
    else:
        result = getattr(lhs, method)(Edits())
        product = result[0] if method == "tracked_apply" else result

    assert product == lhs
    product.atoms[0].charge = 1
    assert reaction.lhs is lhs
    assert reaction == Reaction(lhs=Molecule.parse('{:atoms ["C"]}'))
    assert view.id == 0
    view.charge = -1
    assert reaction.lhs == Molecule.parse('{:atoms ["C#c-1"]}')
    assert product == Molecule.parse('{:atoms ["C#c1"]}')


@pytest.mark.parametrize("method", ["resolve", "resolve_with_report"])
def test_reaction_lhs_resolve(method):
    reaction = Reaction(lhs=Molecule.parse('{:atoms ["C#i=#c0#h4#n0#u0#s"]}'))
    lhs = reaction.lhs
    view = lhs.atoms[0]
    expected = lhs.copy()
    result = getattr(lhs, method)()
    solution = result[0] if method == "resolve_with_report" else result

    assert reaction.lhs is lhs
    assert reaction == Reaction(lhs=expected)
    assert solution.molecule == expected
    solution.molecule.atoms[0].charge = 1
    assert reaction == Reaction(lhs=expected)
    assert view.charge == NumForm.Lit(0)


def test_reaction_component_replacement():
    reaction = Reaction()
    lhs = Molecule.from_entries([AtomForm(Element("C"))])
    deltas = Deltas([Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))])

    reaction.lhs = lhs
    reaction.deltas = deltas
    lhs.atoms[0].charge = 1
    deltas.append(Delta.Atom(AtomDelta.Add(id=2, attributes=AtomForm(Element("N")))))

    assert reaction.lhs.atoms[0].charge == NumForm.Undetermined()
    assert reaction.deltas == Deltas(
        [Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]
    )
    assert reaction.lhs is not lhs
    assert reaction.deltas is not deltas


def test_reaction_component_replacement_self():
    reaction = Reaction(
        Molecule.from_entries([AtomForm(Element("C"))]),
        Deltas([Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]),
    )
    expected = Reaction(reaction.lhs, reaction.deltas)

    reaction.lhs = reaction.lhs
    reaction.deltas = reaction.deltas

    assert reaction == expected


def test_reaction_value():
    reaction = Reaction(
        Molecule.from_entries([AtomForm(Element("C"))]),
        Deltas([Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))]),
    )

    assert reaction == Reaction(reaction.lhs, reaction.deltas)
    assert reaction != Reaction()
    assert repr(reaction) == (
        "Reaction(lhs=Molecule(atoms=1, bonds=0), "
        "deltas=Deltas([Delta.Atom(AtomDelta.Add("
        "id=1, attributes=AtomForm.parse('O')))]))"
    )
    with pytest.raises(TypeError):
        hash(reaction)


@pytest.mark.parametrize(
    ("value", "expected", "expected_repr"),
    [
        (ReactionDefaults(), ReactionDefaults(), "ReactionDefaults()"),
        (
            ReactionDefaults.concrete(),
            ReactionDefaults.concrete(),
            "ReactionDefaults.concrete()",
        ),
    ],
)
def test_reactiondefaults_value(value, expected, expected_repr):
    assert value == expected
    assert repr(value) == expected_repr


@pytest.mark.parametrize(
    "text",
    [
        pytest.param(
            '{:lhs {:atoms ["C" "O"]} :deltas '
            '[{:atom {:add "N"}} {:atom {:remove 1}}]}',
            id="atom-add-remove",
        ),
        pytest.param(
            '{:lhs {:atoms ["Br#c0"]} :deltas [{:atom {:modify [0 "#c-1"]}}]}',
            id="atom-modify",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]} '
            ':deltas [{:stereo-atom {:modify [0 "Th0"]}}]}',
            id="stereo-modify",
        ),
        pytest.param(
            '{:lhs {:atoms ["C"]} :deltas [{:constraint {:add :connected}}]}',
            id="molecule-constraint",
        ),
    ],
)
def test_reaction_parse(text):
    first = Reaction.parse(text)

    canonical = str(first)
    second = Reaction.parse(canonical)

    assert second == first
    assert str(second) == canonical
    assert second.lhs is not first.lhs
    assert second.deltas is not first.deltas


def test_reaction_parse_defaults():
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#h4#v0#d0#t0#a!#m!"]} '
        ':deltas [{:atom {:add "O#n2#v0#d0#t0#a!#m!"}}]}',
        defaults=ReactionDefaults.concrete(),
    )

    assert reaction == Reaction.parse(
        '{:lhs {:atoms ["C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"]} '
        ":deltas [{:atom {:add "
        '"O#i=#c0#h0#n2#u0#s#v0#d0#t0#a!#m!"}}]}'
    )


def test_reaction_parse_error():
    with pytest.raises(
        ParseError,
        match="^EDN parse: unexpected token 'n' at byte 0$",
    ):
        Reaction.parse("not edn")


def test_reaction_parse_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Reaction.parse\\(\\) takes 1 positional arguments but 2 were given$"
        ),
    ):
        Reaction.parse(
            '{:lhs {:atoms ["C"]} :deltas []}',
            ReactionDefaults.concrete(),
        )


@pytest.mark.parametrize(
    ("source", "lhs_entity", "delta_entity"),
    [
        pytest.param(
            '{:lhs {:atoms [[:lhs "C"]]} '
            ':deltas [{:atom {:add [:delta "O"]}}]}',
            Entity.Atom(0),
            Entity.Atom(1),
            id="atom",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "C"] '
            ':bonds [{:id :lhs :atoms [0 1] :attrs "1"}]} '
            ':deltas [{:bond {:add '
            '{:id :delta :atoms [0 1] :attrs "2"}}}]}',
            Entity.Bond(0),
            Entity.Bond(1),
            id="bond",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "N"] '
            ':dative-bonds [{:id :lhs :donors [0] '
            ':acceptor 1 :attrs "1#R"}]} '
            ':deltas [{:dative-bond {:add '
            '{:id :delta :donors [0] :acceptor 1 :attrs "1#R"}}}]}',
            Entity.DativeBond(0),
            Entity.DativeBond(1),
            id="dative-bond",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "C"] '
            ':aromatic-systems [{:id :lhs :atoms [0 1] :attrs "*#e2"}]} '
            ':deltas [{:aromatic-system {:add '
            '{:id :delta :atoms [0 1] :attrs "*#e2"}}}]}',
            Entity.AromaticSystem(0),
            Entity.AromaticSystem(1),
            id="aromatic-system",
        ),
        pytest.param(
            '{:lhs {:atoms ["B" "H" "B"] '
            ':multicenter-bonds [{:id :lhs :atoms [0 1 2] '
            ':attrs "[1,0,1]#e2"}]} '
            ':deltas [{:multicenter-bond {:add '
            '{:id :delta :atoms [0 1 2] :attrs "[1,0,1]#e2"}}}]}',
            Entity.MulticenterBond(0),
            Entity.MulticenterBond(1),
            id="multicenter-bond",
        ),
        pytest.param(
            '{:lhs {:atoms ["N" "H"] '
            ':noncovalent-bonds [{:id :lhs :atoms [0 1] :attrs "Hbd"}]} '
            ':deltas [{:noncovalent-bond {:add '
            '{:id :delta :atoms [0 1] :attrs "Hbd"}}}]}',
            Entity.NoncovalentBond(0),
            Entity.NoncovalentBond(1),
            id="noncovalent-bond",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
                ':stereo-atoms [{:id :lhs :site 0 :ligands [1 2 3 4] '
                ':attrs "Th1"}]} '
                ':deltas [{:stereo-atom {:add '
                '{:id :delta :site 0 :ligands [1 2 3 4] :attrs "Th0"}}}]}',
            Entity.StereoAtom(0),
            Entity.StereoAtom(1),
            id="stereo-atom",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "C" "C" "C"] '
            ':bonds [{:id :first :atoms [0 1] :attrs "2"} '
            '{:id :second :atoms [2 3] :attrs "2"} '
            '{:atoms [0 2] :attrs "1"} '
            '{:atoms [1 3] :attrs "1"}] '
                ':stereo-bonds [{:id :lhs :site :first '
                ':ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct1"}]} '
                ':deltas [{:stereo-bond {:add '
                '{:id :delta :site :second :ligands [0 [:h 2] 1 [:h 3]] :attrs "Ct0"}}}]}',
            Entity.StereoBond(0),
            Entity.StereoBond(1),
            id="stereo-bond",
        ),
    ],
)
def test_reaction_parse_with_metadata(source, lhs_entity, delta_entity):
    reaction, metadata = Reaction.parse_with_metadata(source)

    rendered = reaction.render_with_metadata(metadata)
    reparsed, reparsed_metadata = Reaction.parse_with_metadata(rendered)

    assert metadata.lhs.keyword(lhs_entity) == "lhs"
    assert metadata.lhs.entity("lhs") == lhs_entity
    assert metadata.delta_keyword(delta_entity) == "delta"
    assert metadata.delta_entity("delta") == delta_entity
    assert reparsed == reaction
    assert reparsed_metadata == metadata
    assert reparsed.render_with_metadata(reparsed_metadata) == rendered


def test_reaction_parse_with_metadata_aliases():
    source = (
        '{:lhs {:atoms [:lhs-c] :atom-aliases [:lhs-c "C"]} '
        ':atom-aliases [:delta-o "O"] '
        ':deltas [{:atom {:add [:added :delta-o]}}]}'
    )

    reaction, metadata = Reaction.parse_with_metadata(source)
    rendered = reaction.render_with_metadata(metadata)
    reparsed, reparsed_metadata = Reaction.parse_with_metadata(rendered)

    assert repr(metadata.lhs) == (
        "MoleculeMetadata(keywords=[], atom_alias_count=1)"
    )
    assert repr(metadata) == (
        "ReactionMetadata(lhs=MoleculeMetadata(keywords=[], "
        "atom_alias_count=1), "
        'delta_keywords=[(Entity.Atom(1), "added")], '
        "reaction_atom_alias_count=1)"
    )
    assert reparsed == reaction
    assert reparsed_metadata == metadata
    assert reparsed.render_with_metadata(reparsed_metadata) == rendered


def test_reaction_parse_with_metadata_defaults():
    reaction, metadata = Reaction.parse_with_metadata(
        '{:lhs {:atoms ["C#h4#v0#d0#t0#a!#m!"]} '
        ':deltas [{:atom {:add "O#n2#v0#d0#t0#a!#m!"}}]}',
        defaults=ReactionDefaults.concrete(),
    )

    assert reaction == Reaction(
        Molecule.from_entries(
            [
                AtomForm.parse(
                    "C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"
                )
            ]
        ),
        Deltas(
            [
                Delta.Atom(
                    AtomDelta.Add(
                        id=1,
                        attributes=AtomForm.parse(
                            "O#i=#c0#h0#n2#u0#s#v0#d0#t0#a!#m!"
                        ),
                    )
                )
            ]
        ),
    )
    assert metadata == ReactionMetadata()


def test_reaction_parse_with_metadata_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Reaction.parse_with_metadata\\(\\) takes 1 positional "
            "arguments but 2 were given$"
        ),
    ):
        Reaction.parse_with_metadata(
            '{:lhs {:atoms ["C"]} :deltas []}',
            ReactionDefaults.concrete(),
        )


@pytest.mark.parametrize(
    ("reaction", "defaults", "expected"),
    [
        pytest.param(
            Reaction(
                Molecule.from_entries([AtomForm(Element("C"))]),
                Deltas(
                    [
                        Delta.Atom(
                            AtomDelta.Add(
                                id=1,
                                attributes=AtomForm(Element("O")),
                            )
                        )
                    ]
                ),
            ),
            ReactionDefaults(),
            '{:deltas [{:atom {:add "O"}}] '
            ':lhs {:atoms ["C"] :bonds []}}',
            id="required",
        ),
        pytest.param(
            Reaction(
                Molecule.from_entries(
                    [
                        AtomForm.parse(
                            "C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"
                        )
                    ]
                ),
                Deltas(
                    [
                        Delta.Atom(
                            AtomDelta.Add(
                                id=1,
                                attributes=AtomForm.parse(
                                    "O#i=#c0#h0#n2#u0#s#v0#d0#t0#a!#m!"
                                ),
                            )
                        )
                    ]
                ),
            ),
            ReactionDefaults.concrete(),
            '{:deltas [{:atom {:add "O#n2#v0#d0#t0#a!#m!"}}] '
            ':lhs {:atoms ["C#h4#v0#d0#t0#a!#m!"] :bonds []}}',
            id="ground",
        ),
    ],
)
def test_reaction_render(reaction, defaults, expected):
    assert reaction.render(defaults=defaults) == expected


def test_reaction_render_keyword_error():
    with pytest.raises(
        TypeError,
        match="^Reaction.render\\(\\) takes 0 positional arguments but 1 was given$",
    ):
        Reaction().render(ReactionDefaults())


def test_reaction_render_with_metadata():
    reaction, metadata = Reaction.parse_with_metadata(
        '{:lhs {:atoms [[:carbon "C"] [:oxygen "O"]]} '
        ':deltas [{:atom {:add [:nitrogen "N"]}}]}'
    )

    assert reaction.render_with_metadata(metadata) == (
        '{:deltas [{:atom {:add [:nitrogen "N"]}}] '
        ':lhs {:atoms [[:carbon "C"] [:oxygen "O"]] :bonds []}}'
    )
    assert reaction.render() == (
        '{:deltas [{:atom {:add "N"}}] '
        ':lhs {:atoms ["C" "O"] :bonds []}}'
    )


def test_reaction_render_with_metadata_error():
    metadata = ReactionMetadata()
    metadata.set_delta_keyword(Entity.Atom(1), "absent")

    with pytest.raises(
        MetadataError,
        match=(
            "^metadata entity is not introduced by an add delta: atom 1$"
        ),
    ):
        Reaction(
            Molecule.from_entries([AtomForm(Element("C"))]),
        ).render_with_metadata(metadata)


def test_reaction_render_with_metadata_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Reaction.render_with_metadata\\(\\) takes 1 positional "
            "arguments but 2 were given$"
        ),
    ):
        Reaction().render_with_metadata(
            ReactionMetadata(),
            ReactionDefaults(),
        )


def test_reaction_from_sides():
    lhs = Molecule.from_entries([AtomForm(Element("C")), AtomForm(Element("O"))])
    rhs = Molecule.from_entries([AtomForm(Element("C")), AtomForm(Element("N"))])
    lhs_snapshot = Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("O"))]
    )
    rhs_snapshot = Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("N"))]
    )

    atom_correspondence = Correspondence([(0, 0)], 2, 2)
    reaction = Reaction.from_sides(lhs, rhs, atom_correspondence)

    assert reaction == Reaction(
        lhs_snapshot,
        Deltas(
            [
                Delta.Atom(AtomDelta.Remove(id=1, attributes=AtomForm(Element("O")))),
                Delta.Atom(AtomDelta.Add(id=2, attributes=AtomForm(Element("N")))),
            ]
        ),
    )
    assert lhs == lhs_snapshot
    assert rhs == rhs_snapshot
    assert reaction.lhs is not lhs
    assert Reaction.from_sides(lhs, rhs, atom_correspondence) == reaction


def test_reaction_from_sides_snapshot():
    lhs = Molecule.from_entries([AtomForm(Element("C")), AtomForm(Element("O"))])
    rhs = Molecule.from_entries([AtomForm(Element("C")), AtomForm(Element("N"))])
    reaction = Reaction.from_sides(lhs, rhs, Correspondence([(0, 0)], 2, 2))
    expected = Reaction(reaction.lhs, reaction.deltas)

    lhs.atoms[0].charge = 1
    rhs.atoms[0].charge = -1

    assert reaction == expected
    assert reaction.lhs is not lhs

    reaction.lhs.atoms[0].charge = 2
    reaction.deltas.append(Delta.Atom(AtomDelta.Add(id=3, attributes=AtomForm(Element("F")))))

    assert reaction.lhs.atoms[0].charge == NumForm.Lit(2)
    assert reaction.deltas[-1] == Delta.Atom(
        AtomDelta.Add(id=3, attributes=AtomForm(Element("F")))
    )
    assert lhs.atoms[0].charge == NumForm.Lit(1)
    assert rhs.atoms[0].charge == NumForm.Lit(-1)


def test_reaction_from_sides_error():
    lhs = Molecule.from_entries([AtomForm(Element("C"))])
    rhs = Molecule.from_entries([AtomForm(Element("C"))])
    atom_correspondence = Correspondence([(0, 0)], 2, 1)

    with pytest.raises(
        ValueError,
        match="^atom correspondence is incompatible with the reaction sides$",
    ):
        Reaction.from_sides(lhs, rhs, atom_correspondence)


@pytest.mark.parametrize("kwargs", [{}, {"resolve": True}])
@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            "[CH4:1]>>[CH4:1]",
            '{:deltas [] :lhs {:atoms ["C#i=#c0#h4#n0#u0#s"] '
            ":bonds []}}",
            id="mapped",
        ),
        pytest.param(
            "[CH4:1]>>[CH4:1].[OH2:2]",
            '{:deltas [{:atom {:add "O#i=#c0#h2#n2#u0#s"}}] '
            ':lhs {:atoms ["C#i=#c0#h4#n0#u0#s"] :bonds []}}',
            id="one-sided",
        ),
        pytest.param(
            "C>>O",
            '{:deltas [{:atom {:remove 0}} {:atom {:add '
            '"O#i=#c0#h2#n2#u0#s"}}] '
            ':lhs {:atoms ["C#i=#c0#h4#n0#u0#s"] :bonds []}}',
            id="unmapped",
        ),
    ],
)
def test_reaction_from_reaction_smiles(source, expected, kwargs):
    assert Reaction.from_reaction_smiles(source, **kwargs) == Reaction.parse(expected)


@pytest.mark.parametrize(
    ("source", "kwargs", "expected"),
    [
        pytest.param(
            "*>>C",
            {},
            '{:lhs {:atoms ["*"]} :deltas '
            '[{:atom {:remove 0}} {:atom {:add "C#i=#c0#u0"}}]}',
            id="unmapped-wildcard",
        ),
        pytest.param(
            "[CH4:1].[OH2:2]>>[OH2:2].[CH4:1]",
            {},
            '{:lhs {:atoms ["C#i=#c0#h4" "O#i=#c0#h2"]} :deltas []}',
            id="reordered",
        ),
        pytest.param(
            "[CH4:1]>>[CH4:1].[13NH3:2]",
            {},
            '{:lhs {:atoms ["C#i=#c0#h4"]} '
            ':deltas [{:atom {:add "N#i13#c0#h3"}}]}',
            id="one-sided-label",
        ),
        pytest.param(
            "[CH4:1]>>[CH4:1]",
            {
                "chemistry_model": ChemistryModel.default(),
                "resolve_config": ResolveConfig(
                    isotope=IsotopePolicy.Strict,
                    aromaticity=AromaticityResolveConfig(),
                    stereo=StereoResolveConfig(),
                ),
            },
            '{:lhs {:atoms ["C#i=#c0#h4"]} :deltas []}',
            id="ignored-resolution-options",
        ),
        pytest.param(
            "[CH4:1]~[NH3:2]>>[CH4:1]~[NH3:2]",
            {"io_config": SmilesIoConfig.lenient()},
            '{:lhs {:atoms ["C#i=#c0#h4" "N#i=#c0#h3"] '
            ':bonds [[0 1 "*"]]} :deltas []}',
            id="io-config",
        ),
    ],
)
def test_reaction_from_reaction_smiles_unresolved(source, kwargs, expected):
    assert Reaction.from_reaction_smiles(
        source, resolve=False, **kwargs
    ) == Reaction.parse(expected)


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            ">>c1ccccc1",
            '{:atoms ["C#i=#c0#u0#a+" "C#i=#c0#u0#a+" "C#i=#c0#u0#a+" '
            '"C#i=#c0#u0#a+" "C#i=#c0#u0#a+" "C#i=#c0#u0#a+"] '
            ':bonds [[0 5 "1#a"] [0 1 "1#a"] [1 2 "1#a"] '
            '[2 3 "1#a"] [3 4 "1#a"] [4 5 "1#a"]]}',
            id="aromatic",
        ),
        pytest.param(
            ">>[C@H](F)(Cl)Br",
            '{:atoms ["C#i=#c0#h1" "F#i=#c0#u0" "Cl#i=#c0#u0" "Br#i=#c0#u0"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [[:h 0] 1 2 3] :attrs :ccw}]}',
            id="tetrahedral",
        ),
    ],
)
def test_reaction_from_reaction_smiles_unresolved_product(source, expected):
    reaction = Reaction.from_reaction_smiles(source, resolve=False)
    span = reaction.to_reaction_span()
    assert span.lhs() == Molecule.parse("{}")
    assert span.rhs() == Molecule.parse(expected)


@pytest.mark.parametrize("isotope", [IsotopePolicy.Strict, IsotopePolicy.Natural])
@pytest.mark.parametrize(
    ("source", "atom"),
    [
        ("[CH4:1]>>[CH4:1]", "C#i=#c0#h4#n0#u0#s"),
        ("[13CH4:1]>>[13CH4:1]", "C#i13#c0#h4#n0#u0#s"),
    ],
)
def test_reaction_from_reaction_smiles_isotope(isotope, source, atom):
    config = ResolveConfig(
        isotope=isotope,
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    assert Reaction.from_reaction_smiles(source, resolve_config=config) == Reaction(
        Molecule.from_entries([AtomForm.parse(atom)]), Deltas([])
    )


@pytest.mark.parametrize("resolve_config", [
    None,
    ResolveConfig(
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
        isotope=IsotopePolicy.Natural,
        wildcards=WildcardPolicy.Admit,
    ),
], ids=["default-strict", "admit"])
def test_reaction_from_reaction_smiles_io_config(resolve_config):
    with pytest.raises(
        UnderdeterminedError,
        match="^reactants: resolution underdetermined$",
    ):
        Reaction.from_reaction_smiles(
            "C~C>>C.C",
            io_config=SmilesIoConfig.lenient(),
            resolve_config=resolve_config,
        )


def test_reaction_from_reaction_smiles_wildcard():
    reaction = Reaction.from_reaction_smiles(
        "[1*:1][CH3:2]>>[1*:1][CH3:2]",
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(),
            isotope=IsotopePolicy.Natural,
            wildcards=WildcardPolicy.Admit,
        ),
    )
    assert reaction == Reaction.parse(
        '{:lhs {:atoms ["*#i1" "C#i=#c0#h3#n0#u0#s"] '
        ':bonds [[0 1 "1#c0#u0#s"]]} :deltas []}'
    )


def test_reaction_from_reaction_smiles_resolve_config():
    reaction = Reaction.from_reaction_smiles(
        "[cH+:1]1[cH:2][cH:3]1>>[cH+:1]1[cH:2][cH:3]1",
        resolve_config=ResolveConfig(
            aromaticity=AromaticityResolveConfig(),
            stereo=StereoResolveConfig(),
        ),
    )

    assert reaction == Reaction.parse(
        '{:deltas [] :lhs {:aromatic-systems '
        '[{:atoms [0 1 2] :attrs "[0,1,1]#c0#u0#s"}] '
        ':atoms ["C#i=#c+#h#n0#u0#s" '
        '"C#i=#c0#h#n0#u0#s" '
        '"C#i=#c0#h#n0#u0#s"] '
        ':bonds [[0 2 "1#c0#u0#s"] [0 1 "1#c0#u0#s"] '
        '[1 2 "1#c0#u0#s"]]}}'
    )


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            "[o:1]1[cH:2][cH:3][cH:4][cH:5]1>>"
            "[o:1]1[cH:2][cH:3][cH:4][cH:5]1",
            '{:deltas [] :lhs {:atoms '
            '["O#i=#c0#h0#n#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}}',
            id="furan",
        ),
        pytest.param(
            "[s:1]1[cH:2][cH:3][cH:4][cH:5]1>>"
            "[s:1]1[cH:2][cH:3][cH:4][cH:5]1",
            '{:deltas [] :lhs {:atoms '
            '["S#i=#c0#h0#n#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}}',
            id="thiophene",
        ),
        pytest.param(
            "[nH:1]1[cH:2][cH:3][cH:4][cH:5]1>>"
            "[nH:1]1[cH:2][cH:3][cH:4][cH:5]1",
            '{:deltas [] :lhs {:atoms '
            '["N#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+" '
            '"C#i=#c0#h#n0#u0#s#a+"] '
            ':bonds [[0 4 "1#c0#u0#s#a"] [0 1 "1#c0#u0#s#a"] '
            '[1 2 "1#c0#u0#s#a"] [2 3 "1#c0#u0#s#a"] '
            '[3 4 "1#c0#u0#s#a"]]}}',
            id="pyrrole",
        ),
    ],
)
def test_reaction_from_reaction_smiles_aromaticity_policy(source, expected):
    default = ChemistryModel.default()

    assert Reaction.from_reaction_smiles(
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
    ) == Reaction.parse(expected)


@pytest.mark.parametrize(
    ("source", "kwargs", "error_type", "message"),
    [
        pytest.param(
            " C>>C",
            {"resolve": False},
            ParseError,
            "Leading whitespace",
            id="unresolved-syntax",
        ),
        pytest.param(
            "[C:1]>>[C:1].[O:1]",
            {"resolve": False},
            ModelConversionError,
            "atom-map class 1 cannot be projected into one correspondence "
            "(reactant atoms: 1, product atoms: 2)",
            id="unresolved-ambiguous-map",
        ),
        pytest.param(
            "C>O>C",
            {"resolve": False},
            ModelConversionError,
            "reaction agents cannot be represented in Reaction",
            id="unresolved-agents",
        ),
        pytest.param(
            "[C@H2](F)(Cl)Br>>",
            {"resolve": False},
            ModelConversionError,
            "reactants: stereo atom 0: stereo ligand StereoLigand { atom_id: AtomId(0), "
            "kind: ImplicitHydrogen } is duplicated in the frame",
            id="unresolved-reactants-conversion",
        ),
        pytest.param(
            ">>[C@H2](F)(Cl)Br",
            {"resolve": False},
            ModelConversionError,
            "products: stereo atom 0: stereo ligand StereoLigand { atom_id: AtomId(0), "
            "kind: ImplicitHydrogen } is duplicated in the frame",
            id="unresolved-products-conversion",
        ),
        pytest.param(" C>>C", {}, ParseError, "Leading whitespace", id="syntax"),
        pytest.param(
            "C[S@]C>>",
            {},
            ContradictionError,
            "reactants: stereo inconsistency: stereo atom StereoAtomId(0) "
            "cannot be realized",
            id="stereo-frame",
        ),
        pytest.param(
            "[nH]1cccc1>>",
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
            "reactants: clar: non-benzenoid input: Clar model requires "
            "benzenoid input but non-carbon aromatic atoms are present",
            id="contradiction",
        ),
        pytest.param(
            "o1cccc1>>C",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "reactants: aromaticity inconsistency: aromatic valence at atom "
            "AtomId(0) cannot produce a valid aromatic system",
            id="mdl-furan",
        ),
        pytest.param(
            "s1cccc1>>C",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "reactants: aromaticity inconsistency: aromatic valence at atom "
            "AtomId(0) cannot produce a valid aromatic system",
            id="mdl-thiophene",
        ),
        pytest.param(
            "[nH]1cccc1>>C",
            {
                "chemistry_model": ChemistryModel(
                    connectivity=ChemistryModel.default().connectivity,
                    valence=ChemistryModel.default().valence,
                    aromaticity=AromaticityModel.mdl(),
                    stereo=ChemistryModel.default().stereo,
                )
            },
            ContradictionError,
            "reactants: aromaticity inconsistency: aromatic valence at atom "
            "AtomId(0) cannot produce a valid aromatic system",
            id="mdl-pyrrole",
        ),
        pytest.param(
            "*>>",
            {},
            UnderdeterminedError,
            "reactants: resolution underdetermined",
            id="underdetermined",
        ),
        pytest.param(
            "c1ccccc1>>",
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
            "reactants: hmo: missing parameters: no Van-Catledge parameters "
            "for C with 0 pi-electrons",
            id="execution",
        ),
        pytest.param(
            "[C:1].[O:1]>>[C:1]",
            {},
            ModelConversionError,
            "atom-map class 1 cannot be projected into one correspondence "
            "(reactant atoms: 2, product atoms: 1)",
            id="ambiguous-map",
        ),
        pytest.param(
            "C>O>C",
            {},
            ModelConversionError,
            "reaction agents cannot be represented in Reaction",
            id="agents",
        ),
    ],
)
def test_reaction_from_reaction_smiles_error(
    source,
    kwargs,
    error_type,
    message,
):
    with pytest.raises(error_type, match=f"^{re.escape(message)}$"):
        Reaction.from_reaction_smiles(source, **kwargs)


def test_reaction_from_reaction_smiles_keyword_error():
    with pytest.raises(
        TypeError,
        match=(
            "^Reaction.from_reaction_smiles\\(\\) takes 1 positional "
            "arguments but 2 were given$"
        ),
    ):
        Reaction.from_reaction_smiles(
            "C>>C",
            SmilesIoConfig.opensmiles(),
        )


def test_reaction_from_reaction_smiles_ownership():
    source = "[CH4:1]>>[CH4:1]"
    io_config = SmilesIoConfig.opensmiles()
    default = ChemistryModel.default()
    chemistry_model = ChemistryModel(
        connectivity=default.connectivity,
        valence=ValenceModel.smiles(),
        aromaticity=default.aromaticity,
        stereo=default.stereo,
    )
    resolve_config = ResolveConfig(
        aromaticity=AromaticityResolveConfig(),
        stereo=StereoResolveConfig(),
    )
    reaction = Reaction.from_reaction_smiles(
        source,
        io_config=io_config,
        chemistry_model=chemistry_model,
        resolve_config=resolve_config,
    )
    assert Reaction.from_reaction_smiles(
        source,
        io_config=io_config,
        chemistry_model=chemistry_model,
        resolve_config=resolve_config,
    ) == reaction
    assert chemistry_model.valence == ValenceModel.smiles()

    del source, io_config, chemistry_model, resolve_config

    assert reaction == Reaction.parse(
        '{:deltas [] :lhs {:atoms ["C#i=#c0#h4#n0#u0#s"] :bonds []}}'
    )


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        pytest.param(
            "[CH3:1][C@H:2]1[CH2:3][CH2:4][CH2:5][CH2:6][O:7]1>>[O:7]1[CH2:6][CH2:5][CH2:4][CH2:3][C@@H:2]1[CH3:1]",
            True,
            id="ring-equivalent",
        ),
        pytest.param(
            "[CH3:1][C@H:2]1[CH2:3][CH2:4][CH2:5][CH2:6][O:7]1>>[O:7]1[CH2:6][CH2:5][CH2:4][CH2:3][C@H:2]1[CH3:1]",
            False,
            id="ring-mirror",
        ),
        pytest.param(
            "[F:1]/[CH:2]=[CH:3]/[Cl:4]>>[Cl:4]/[CH:3]=[CH:2]/[F:1]",
            True,
            id="alkene-equivalent",
        ),
        pytest.param(
            r"[F:1]/[CH:2]=[CH:3]/[Cl:4]>>[F:1]/[CH:2]=[CH:3]\[Cl:4]",
            False,
            id="alkene-opposite",
        ),
    ],
)
def test_reaction_from_reaction_smiles_stereo(source, expected):
    reaction = Reaction.from_reaction_smiles(source)
    span = reaction.to_reaction_span()
    assert span.lhs().canonical_eq(span.rhs()) == expected


@pytest.mark.parametrize(
    ("source", "message"),
    [
        (
            "F/C=C>>C",
            "directional bond 0 is not adjacent to a supported double bond",
        ),
        (
            "C>>F/C=C",
            "directional bond 0 is not adjacent to a supported double bond",
        ),
    ],
)
def test_reaction_from_reaction_smiles_bond_stereo_error(source, message):
    with pytest.raises(ParseError, match=f"^{re.escape(message)}$"):
        Reaction.from_reaction_smiles(source)


def test_reaction_str_components():
    reaction = Reaction.parse('{:lhs {:atoms ["C"]} :deltas []}')

    reaction.lhs.atoms[0].charge = 1
    reaction.deltas.append(Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O")))))

    assert str(reaction) == reaction.render()
    assert reaction.render() == (
        '{:deltas [{:atom {:add "O"}}] '
        ':lhs {:atoms ["C#c+"] :bonds []}}'
    )


def test_reaction_parse_repr():
    reaction = Reaction.parse('{:lhs {:atoms ["C"]} :deltas [{:atom {:add "O"}}]}')

    assert repr(reaction) == (
        "Reaction(lhs=Molecule(atoms=1, bonds=0), "
        "deltas=Deltas([Delta.Atom(AtomDelta.Add("
        "id=1, attributes=AtomForm.parse('O')))]))"
    )


def test_reaction_canonicalize():
    source = Reaction.parse(
        '{:lhs {:atoms ["C#c0" "C#c0"]} '
        ':deltas [{:atom {:modify [0 "#c1"]}}]}'
    )

    canonical = source.canonicalize()

    assert canonical is not source
    assert source.canonical_eq(canonical)


def test_reaction_tracked_canonicalize():
    source = Reaction.parse(
        '{:lhs {:atoms ["C#c0" "C#c0"]} '
        ':deltas [{:atom {:modify [0 "#c1"]}}]}'
    )

    canonical, remapping = source.tracked_canonicalize()

    assert canonical == source.canonicalize()
    assert isinstance(remapping, MoleculeRemapping)
    assert remapping.to_correspondence().is_total()
    assert remapping.atoms.images == (1, 0)


def test_reaction_canonicalize_error():
    reaction = Reaction(
        Molecule.from_entries([AtomForm(Element("C"))]),
        Deltas(
            [
                Delta.Atom(
                    AtomDelta.ModifyField(
                        id=0,
                        change=AtomFieldChange.Charge(
                            old=NumForm.Lit(1),
                            new=NumForm.Lit(2),
                        ),
                    )
                )
            ]
        ),
    )

    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        reaction.canonicalize()
    with pytest.raises(ContradictionError, match="^reached a contradiction$"):
        reaction.tracked_canonicalize()


def test_reaction_reverse():
    source = Reaction.parse(
        '{:lhs {:atoms ["C" "O"]} :deltas [{:atom {:add "N"}} {:atom {:remove 1}}]}'
    )
    snapshot = Reaction(source.lhs, source.deltas)

    reversed_reaction = source.reverse()
    roundtrip = reversed_reaction.reverse()

    assert reversed_reaction.lhs == Molecule.from_entries(
        [AtomForm(Element("C")), AtomForm(Element("N"))]
    )
    assert roundtrip.lhs == source.lhs
    assert roundtrip.deltas.normalize() == source.deltas.normalize()
    assert source == snapshot
    assert reversed_reaction.lhs is not source.lhs
    assert reversed_reaction.deltas is not source.deltas

    reversed_reaction.lhs.atoms[0].charge = 1
    reversed_reaction.deltas.append(
        Delta.Atom(AtomDelta.Add(id=2, attributes=AtomForm(Element("F"))))
    )
    assert reversed_reaction.lhs.atoms[0].charge == NumForm.Lit(1)
    assert len(reversed_reaction.deltas) == 3


@pytest.mark.parametrize(
    "config",
    [
        pytest.param(
            ReactionCompositionConfig(
                common_subgraph_enumeration_algorithm=(
                    CommonSubgraphEnumerationAlgorithm.ModularProductBacktracking()
                )
            ),
            id="modular-product-backtracking",
        ),
        pytest.param(
            ReactionCompositionConfig(
                common_subgraph_enumeration_algorithm=(
                    CommonSubgraphEnumerationAlgorithm.DirectBacktracking()
                )
            ),
            id="direct-backtracking",
        ),
    ],
)
@pytest.mark.parametrize(
    "first,second,expected",
    [
        pytest.param(
            '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}',
            '{:lhs {:atoms ["N#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}',
            [
                '{:lhs {:atoms ["C#c0" "N#c0"]} :deltas '
                '[{:atom {:modify [0 "#c+"]}} '
                '{:atom {:modify [1 "#c+"]}}]}'
            ],
            id="no-match",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}',
            '{:lhs {:atoms ["C#c+"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}',
            [
                '{:lhs {:atoms ["C#c0" "C#c+"]} :deltas '
                '[{:atom {:modify [0 "#c+"]}} '
                '{:atom {:modify [1 "#c+2"]}}]}',
                '{:lhs {:atoms ["C#c0"]} '
                ':deltas [{:atom {:modify [0 "#c+2"]}}]}',
            ],
            id="admissible",
        ),
        pytest.param(
            '{:lhs {:atoms ["C"]} :deltas [{:atom {:remove 0}}]}',
            '{:lhs {:atoms ["N#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}',
            [
                '{:lhs {:atoms ["N#c0" "C"]} :deltas '
                '[{:atom {:remove 1}} '
                '{:atom {:modify [0 "#c+"]}}]}'
            ],
            id="deletion-only",
        ),
    ],
)
def test_reaction_compose(config, first, second, expected):
    first = Reaction.parse(first)
    second = Reaction.parse(second)

    composites = first.compose(
        second,
        config=config,
    )

    expected = [Reaction.parse(reaction) for reaction in expected]
    assert len(composites) == len(expected)
    for reaction in expected:
        assert reaction in composites


def test_reaction_compose_default():
    first = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    second = Reaction.parse(
        '{:lhs {:atoms ["C#c+"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}'
    )
    fused = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}'
    )
    disjoint = Reaction.parse(
        '{:lhs {:atoms ["C#c0" "C#c+"]} :deltas '
        '[{:atom {:modify [0 "#c+"]}} '
        '{:atom {:modify [1 "#c+2"]}}]}'
    )

    omitted = first.compose(second)
    explicit = first.compose(
        second,
        config=ReactionCompositionConfig(
            common_subgraph_enumeration_algorithm=(
                CommonSubgraphEnumerationAlgorithm.DirectBacktracking()
            )
        ),
    )

    expected = [disjoint, fused]
    assert omitted == explicit
    assert len(omitted) == len(expected)
    for reaction in expected:
        assert reaction in omitted


def test_reaction_compose_error():
    first = Reaction()
    second = Reaction()

    with pytest.raises(
        TypeError,
        match="^Reaction.compose\\(\\) got an unexpected keyword argument 'algorithm'$",
    ):
        first.compose(
            second,
            algorithm=CommonSubgraphEnumerationAlgorithm.DirectBacktracking(),
        )


def test_reaction_compose_snapshot():
    first = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    second = Reaction.parse(
        '{:lhs {:atoms ["C#c+"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}'
    )
    first_snapshot = Reaction(first.lhs, first.deltas)
    second_snapshot = Reaction(second.lhs, second.deltas)

    first.compose(first)
    composites = first.compose(second)

    assert first == first_snapshot
    assert second == second_snapshot
    assert len(composites) == 2
    assert composites[0].lhs is not first.lhs
    assert composites[0].lhs is not second.lhs
    assert composites[0].deltas is not first.deltas
    assert composites[0].deltas is not second.deltas
    assert composites[0].lhs is not composites[1].lhs
    assert composites[0].deltas is not composites[1].deltas

    for composite in composites:
        composite.lhs.atoms[0].charge = 7
        composite.deltas.append(
            Delta.Atom(AtomDelta.Add(id=8, attributes=AtomForm(Element("Cl"))))
        )

        assert composite.lhs.atoms[0].charge == NumForm.Lit(7)
        assert composite.deltas[-1] == Delta.Atom(
            AtomDelta.Add(id=8, attributes=AtomForm(Element("Cl")))
        )

    assert first == first_snapshot
    assert second == second_snapshot


@pytest.mark.parametrize(
    "method",
    ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_reaction_apply(method):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    host = Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas []}').lhs
    host_snapshot = Reaction(host).lhs
    expected_products = [
        Reaction.parse('{:lhs {:atoms ["C#c+" "C#c0"]} :deltas []}').lhs,
        Reaction.parse('{:lhs {:atoms ["C#c0" "C#c+"]} :deltas []}').lhs,
    ]
    expected_reactions = [
        Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'),
        Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas [{:atom {:modify [1 "#c+"]}}]}'),
    ]
    application = getattr(reaction, method)(host)
    assert iter(application) is application

    reaction.lhs.atoms[0].charge = 7
    reaction.deltas.append(Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("N")))))
    host.atoms[0].charge = 8
    results = list(application)

    if method == "apply":
        assert results == expected_products
        results[0].atoms[0].charge = 5
        assert results[1] == expected_products[1]
    elif method == "tracked_apply":
        assert [product for product, _ in results] == expected_products
        for _, correspondence in results:
            assert correspondence.atoms == Correspondence([(0, 0), (1, 1)], 2, 2)
            for entity_map in (
                correspondence.bonds, correspondence.dative_bonds,
                correspondence.aromatic_systems, correspondence.multicenter_bonds,
                correspondence.noncovalent_bonds, correspondence.stereo_atoms,
                correspondence.stereo_bonds,
            ):
                assert entity_map == Correspondence([], 0, 0)
            assert correspondence.reverse().reverse() == correspondence
            assert correspondence.compose(correspondence.reverse()) == correspondence
    elif method == "apply_to_reaction":
        assert results == expected_reactions
        results[0].lhs.atoms[0].charge = 5
        assert results[1] == expected_reactions[1]
    else:
        assert [span.lhs() for span in results] == [host_snapshot, host_snapshot]
        assert [span.rhs() for span in results] == expected_products
        assert [span.to_reaction() for span in results] == expected_reactions

    with pytest.raises(StopIteration):
        next(application)
    with pytest.raises(StopIteration):
        next(application)

    zero = getattr(Reaction.parse('{:lhs {:atoms ["N"]} :deltas []}'), method)(host_snapshot)
    assert iter(zero) is zero
    assert list(zero) == []
    with pytest.raises(StopIteration):
        next(zero)


@pytest.mark.parametrize(
    "source, expected, component",
    [
        pytest.param(
            '{:lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]} '
            ':deltas [{:stereo-atom {:modify [0 "Sp1"]}}]}',
            '{:atoms ["C" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp1"}]}',
            "stereo_atoms", id="atom",
        ),
        pytest.param(
            '{:lhs {:atoms ["C" "N" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]} '
            ':deltas [{:stereo-bond {:modify [0 "Ax1"]}}]}',
            '{:atoms ["C" "N" "F" "Cl" "Br" "I"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ax1"}]}',
            "stereo_bonds", id="bond",
        ),
    ],
)
def test_reaction_tracked_apply_stereo_replacement(source, expected, component):
    reaction = Reaction.parse(source)
    host = reaction.lhs
    expected = Molecule.parse(expected)

    results = list(reaction.tracked_apply(host))
    assert len(results) == 1
    product, witness = results[0]
    assert product == expected
    assert getattr(witness, component) == Correspondence([], 1, 1)
    span = reaction.to_reaction_span()
    assert span.lhs() == host
    assert span.rhs() == expected
    assert span.correspondence() == witness
    assert list(reaction.apply_to_reaction_span(host)) == [span]
    realized = next(reaction.apply_to_reaction(host))
    assert realized.to_reaction_span() == span
    assert list(realized.tracked_apply(host)) == results
    assert reaction.reverse().to_reaction_span().rhs() == host


@pytest.mark.parametrize(
    "algorithm",
    [SubstructureMatchAlgorithm.GraphAndOverlays(), SubstructureMatchAlgorithm.Incidence()],
)
@pytest.mark.parametrize(
    "method", ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_reaction_apply_aromatic_bond(method, algorithm):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C" "C"] :bonds [[0 1 "*"]]} '
        ':deltas [{:bond {:remove 0}}]}'
    )
    host = Molecule.parse(
        '{:atoms ["C" "C" "C" "C" "C" "C"] '
        ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] '
        ':aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*"}]}'
    )
    config = ReactionApplicationConfig(match_algorithm=algorithm)
    assert list(getattr(reaction, method)(host, config=config)) == []


@pytest.mark.parametrize(
    "method", ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
@pytest.mark.parametrize(
    "reaction_dsl, host_dsl, expected_dsl",
    [
        pytest.param(
            '{:lhs {:atoms ["C#h1" "O#h1"] :bonds [[0 1 "1"]]} '
            ':deltas [{:atom {:modify [0 "#h0"]}} '
            '{:atom {:modify [1 "#h0"]}} '
            '{:bond {:modify [0 "2"]}}]}',
            '{:atoms ["C#h3" "C#h1" "O#h1" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [1 3 "1"] [3 4 "1"]] '
            ':stereo-atoms [{:site 1 :ligands [0 [:h 1] 2 3] :attrs :ccw}]}',
            None,
            id="chiral-alcohol-oxidation-rejected",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "O#h1"] :bonds [[0 1 "1"]]} '
            ':deltas [{:atom {:modify [0 "#h0"]}} '
            '{:atom {:modify [1 "#h0"]}} '
            '{:bond {:modify [0 "2"]}}]}',
            '{:atoms ["C#h3" "C#h1" "O#h1" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [1 3 "1"] [3 4 "1"]]}',
            '{:atoms ["C#h3" "C#h0" "O#h0" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "2"] [1 3 "1"] [3 4 "1"]]}',
            id="achiral-alcohol-oxidation-applicable",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "O#h1" "C" "C"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th*"}]} '
            ':deltas [{:stereo-atom {:remove 0}} '
            '{:atom {:modify [0 "#h0"]}} '
            '{:atom {:modify [1 "#h0"]}} '
            '{:bond {:modify [0 "2"]}}]}',
            '{:atoms ["C#h3" "C#h1" "O#h1" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [1 3 "1"] [3 4 "1"]] '
            ':stereo-atoms [{:site 1 :ligands [0 [:h 1] 2 3] :attrs :ccw}]}',
            '{:atoms ["C#h3" "C#h0" "O#h0" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "2"] [1 3 "1"] [3 4 "1"]]}',
            id="chiral-alcohol-explicit-stereo-removal",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "C#h1"] :bonds [[0 1 "2"]]} '
            ':deltas [{:atom {:modify [0 "#h2"]}} '
            '{:atom {:modify [1 "#h2"]}} '
            '{:bond {:modify [0 "1"]}}]}',
            '{:atoms ["C#h3" "C#h1" "C#h1" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] '
            ':stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs :e}]}',
            None,
            id="e-but-2-ene-reduction-rejected",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "C#h1"] :bonds [[0 1 "2"]]} '
            ':deltas [{:atom {:modify [0 "#h2"]}} '
            '{:atom {:modify [1 "#h2"]}} '
            '{:bond {:modify [0 "1"]}}]}',
            '{:atoms ["C#h3" "C#h1" "C#h1" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}',
            '{:atoms ["C#h3" "C#h2" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}',
            id="achiral-but-2-ene-reduction-applicable",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "C#h1" "C" "C"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct*"}]} '
            ':deltas [{:stereo-bond {:remove 0}} '
            '{:atom {:modify [0 "#h2"]}} '
            '{:atom {:modify [1 "#h2"]}} '
            '{:bond {:modify [0 "1"]}}]}',
            '{:atoms ["C#h3" "C#h1" "C#h1" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] '
            ':stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs :e}]}',
            '{:atoms ["C#h3" "C#h2" "C#h2" "C#h3"] '
            ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}',
            id="e-but-2-ene-explicit-stereo-removal",
        ),
    ],
)
def test_reaction_apply_stereo_virtual_ligands(method, reaction_dsl, host_dsl, expected_dsl):
    reaction = Reaction.parse(reaction_dsl)
    host = Molecule.parse(host_dsl)
    config = ReactionApplicationConfig(reduce_pattern_symmetry=True)
    expected = [] if expected_dsl is None else [Molecule.parse(expected_dsl)]

    for runner in (reaction, PreparedReaction(reaction, config=config)):
        results = (
            list(getattr(runner, method)(host, config=config))
            if runner is reaction
            else list(getattr(runner, method)(host))
        )
        if method == "tracked_apply":
            assert [product for product, _ in results] == expected
        elif method == "apply_to_reaction":
            assert [result.to_reaction_span().rhs() for result in results] == expected
        elif method == "apply_to_reaction_span":
            assert [result.rhs() for result in results] == expected
        else:
            assert results == expected


@pytest.mark.parametrize(
    "method", ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
@pytest.mark.parametrize(
    "reaction_dsl, message",
    [
        pytest.param(
            '{:lhs {:atoms ["C#h1" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]} '
            ':deltas [{:atom {:modify [0 "#h0"]}}]}',
            r"^invalid reaction: modified atom 0 contradicts virtual ligands of stereo atom 0$",
            id="stereo-atom-virtual-ligand",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "C#h1" "F" "Cl"] '
            ':bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]] '
            ':stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct0"}]} '
            ':deltas [{:atom {:modify [0 "#h2"]}}]}',
            r"^invalid reaction: modified atom 0 contradicts virtual ligands of stereo bond 0$",
            id="stereo-bond-virtual-ligand",
        ),
        pytest.param(
            '{:lhs {:atoms ["C#h1" "F" "Cl" "Br"] '
            ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] '
            ':stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]} '
            ':deltas [{:bond {:remove 0}}]}',
            r"^invalid reaction: deleted bond 0 leaves dangling stereo atom 0$",
            id="stereo-atom-dangling-bond",
        ),
    ],
)
def test_reaction_apply_stereo_dpo_error(method, reaction_dsl, message):
    reaction = Reaction.parse(reaction_dsl)
    with pytest.raises(InvalidStructureError, match=message):
        getattr(reaction, method)(reaction.lhs)
    with pytest.raises(InvalidStructureError, match=message):
        PreparedReaction(reaction)


def test_reaction_tracked_apply_composition():
    first_step = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    second_step = Reaction.parse(
        '{:lhs {:atoms ["C#c+"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}'
    )
    host = Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas []}').lhs
    product, first = next(first_step.tracked_apply(host))
    final_product, second = next(second_step.tracked_apply(product))
    combined = first.compose(second)
    recovered = Reaction.from_sides(host, final_product, combined.atoms)
    expected = Reaction.parse(
        '{:lhs {:atoms ["C#c0" "C#c0"]} :deltas [{:atom {:modify [0 "#c+2"]}}]}'
    )

    assert combined.atoms == Correspondence([(0, 0), (1, 1)], 2, 2)
    assert recovered == expected
    assert product == Reaction.parse('{:lhs {:atoms ["C#c+" "C#c0"]} :deltas []}').lhs


@pytest.mark.parametrize(
    "config",
    [
        pytest.param(None, id="default"),
        pytest.param(
            ReactionApplicationConfig(
                match_algorithm=SubstructureMatchAlgorithm.GraphAndOverlays(),
                subgraph_isomorphism_algorithm=SubgraphIsomorphismAlgorithm.BitsetRi(),
            ),
            id="graph-and-overlays-bitset-ri",
        ),
        pytest.param(
            ReactionApplicationConfig(
                match_algorithm=SubstructureMatchAlgorithm.Incidence(),
                subgraph_isomorphism_algorithm=SubgraphIsomorphismAlgorithm.Glasgow(),
            ),
            id="incidence-glasgow",
        ),
    ],
)
def test_reaction_apply_config(config):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    host = Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas []}').lhs
    expected = [
        Reaction.parse('{:lhs {:atoms ["C#c+" "C#c0"]} :deltas []}').lhs,
        Reaction.parse('{:lhs {:atoms ["C#c0" "C#c+"]} :deltas []}').lhs,
    ]

    application = (
        reaction.apply(host) if config is None else reaction.apply(host, config=config)
    )

    assert list(application) == expected


@pytest.mark.parametrize(
    "method",
    ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_reaction_apply_precondition_error(method):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C" "C"] :bonds [[0 1 "1"]]} '
        ':deltas [{:atom {:remove 0}}]}'
    )
    with pytest.raises(
        InvalidStructureError,
        match=r"^invalid reaction: deleted atom 0 leaves dangling bond 0$",
    ):
        getattr(reaction, method)(Molecule())


def test_reaction_apply_config_error():
    with pytest.raises(TypeError):
        Reaction().apply(Molecule(), ReactionApplicationConfig())


@pytest.mark.parametrize(
    "method",
    ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_reaction_apply_rejection(method):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C"]} :deltas [{:atom {:remove 0}}]}'
    )
    host = Reaction.parse(
        '{:lhs {:atoms ["C" "C" "C" "O"] :bonds [[1 3 "1"]]} :deltas []}'
    ).lhs
    expected = [
        Reaction.parse(
            '{:lhs {:atoms ["C" "C" "O"] :bonds [[0 2 "1"]]} :deltas []}'
        ).lhs,
        Reaction.parse(
            '{:lhs {:atoms ["C" "C" "O"] :bonds [[1 2 "1"]]} :deltas []}'
        ).lhs,
    ]

    results = list(getattr(reaction, method)(host))
    if method == "tracked_apply":
        assert [product for product, _ in results] == expected
    elif method == "apply_to_reaction":
        assert [result.to_reaction_span().rhs() for result in results] == expected
    elif method == "apply_to_reaction_span":
        assert [result.rhs() for result in results] == expected
    else:
        assert results == expected


@pytest.mark.skip(reason="molecule-scope constraint matching pending doc 195")
def test_reaction_apply_iteration_error():
    reaction = Reaction.parse(
        "{:lhs {:atoms [\"C\"] "
        ":constraints [{:charge-sum {:atoms [0] :sum 0}}]} "
        ":deltas [{:constraint {:remove {:charge-sum {:atoms [0] :sum 0}}}}]}"
    )
    host = Reaction.parse('{:lhs {:atoms ["C"]} :deltas []}').lhs

    application = reaction.apply(host)

    with pytest.raises(
        TransactionError,
        match=r"^missing constraint entry on remove$",
    ):
        next(application)
    with pytest.raises(StopIteration):
        next(application)
    with pytest.raises(StopIteration):
        next(application)


def test_molecule_react():
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    host = Reaction.parse('{:lhs {:atoms ["C#c0" "C#c0"]} :deltas []}').lhs
    expected = [
        [
            Reaction.parse('{:lhs {:atoms ["C#c+"]} :deltas []}').lhs,
            Reaction.parse('{:lhs {:atoms ["C#c0"]} :deltas []}').lhs,
        ],
        [
            Reaction.parse('{:lhs {:atoms ["C#c0"]} :deltas []}').lhs,
            Reaction.parse('{:lhs {:atoms ["C#c+"]} :deltas []}').lhs,
        ],
    ]

    products = host.react(reaction)

    assert iter(products) is products
    assert list(products) == expected
    with pytest.raises(StopIteration):
        next(products)


def test_molecule_react_all():
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#c0" "O"]} '
        ':deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    reactants = [
        Reaction.parse('{:lhs {:atoms ["C#c0"]} :deltas []}').lhs,
        Reaction.parse('{:lhs {:atoms ["O"]} :deltas []}').lhs,
    ]
    expected = [[
        Reaction.parse('{:lhs {:atoms ["C#c+"]} :deltas []}').lhs,
        Reaction.parse('{:lhs {:atoms ["O"]} :deltas []}').lhs,
    ]]

    products = Molecule.react_all(
        (reactant for reactant in reactants),
        reaction,
        config=ReactionApplicationConfig(),
    )

    assert list(products) == expected


def test_molecule_react_all_empty():
    assert list(Molecule.react_all([], Reaction())) == [[]]


def test_molecule_react_all_member_error():
    with pytest.raises(TypeError):
        Molecule.react_all([Molecule(), "not a molecule"], Reaction())


def test_molecule_react_precondition_error():
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C" "C"] :bonds [[0 1 "1"]]} '
        ':deltas [{:atom {:remove 0}}]}'
    )

    with pytest.raises(
        InvalidStructureError,
        match=r"^invalid reaction: deleted atom 0 leaves dangling bond 0$",
    ):
        Molecule().react(reaction)


@pytest.mark.skip(reason="molecule-scope constraint matching pending doc 195")
def test_molecule_react_iteration_error():
    reaction = Reaction.parse(
        "{:lhs {:atoms [\"C\"] "
        ":constraints [{:charge-sum {:atoms [0] :sum 0}}]} "
        ":deltas [{:constraint {:remove {:charge-sum {:atoms [0] :sum 0}}}}]}"
    )
    host = Reaction.parse('{:lhs {:atoms ["C"]} :deltas []}').lhs
    products = host.react(reaction)

    with pytest.raises(
        TransactionError,
        match=r"^missing constraint entry on remove$",
    ):
        next(products)
    with pytest.raises(StopIteration):
        next(products)


def test_molecule_react_all_pipeline():
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    reactants = [
        Reaction.parse('{:lhs {:atoms ["C#c0"]} :deltas []}').lhs,
        Reaction.parse('{:lhs {:atoms ["C#c0"]} :deltas []}').lhs,
    ]
    combined = Molecule.combine_all(reactants)
    expected = [
        product.split()
        for product in reaction.apply(combined)
    ]

    assert list(Molecule.react_all(reactants, reaction)) == expected


def test_reaction_workflow():
    lhs = Reaction.parse(
        '{:lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]} '
        ":deltas []}"
    ).lhs
    rhs = Reaction.parse(
        '{:lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] '
        ':stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}] '
        ":constraints [:connected]} :deltas []}"
    ).lhs
    lhs_snapshot = Reaction(lhs).lhs
    rhs_snapshot = Reaction(rhs).lhs
    expected_forward = Reaction.parse(
        "{:deltas ["
        "{:stereo-atom {:add {:ligands [1 2 3 4] :site 0 :attrs :ccw}}} "
        "{:constraint {:add :connected}}] "
        ':lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ":bonds [[0 1 :single] [0 2 :single] [0 3 :single] "
        "[0 4 :single]]}}"
    )

    reaction = Reaction.from_sides(
        lhs,
        rhs,
        Correspondence([(atom_id, atom_id) for atom_id in range(5)], 5, 5),
    )

    assert reaction == expected_forward
    assert lhs == lhs_snapshot
    assert rhs == rhs_snapshot
    assert reaction.lhs is not lhs

    normalized = Reaction(reaction.lhs, reaction.deltas)

    assert normalized == expected_forward
    assert reaction == expected_forward
    assert normalized.lhs is not reaction.lhs
    assert normalized.deltas is not reaction.deltas

    reaction.lhs.atoms[0].charge = 1
    reaction.deltas.append(Delta.Atom(AtomDelta.Add(id=5, attributes=AtomForm(Element("Xe")))))

    assert normalized == expected_forward
    assert lhs == lhs_snapshot
    assert rhs == rhs_snapshot

    rendered = str(normalized)

    assert rendered == (
        "{:deltas [{:stereo-atom {:add {:attrs :ccw :ligands [1 2 3 4] "
        ":site 0}}} {:constraint {:add :connected}}] "
        ':lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ":bonds [[0 1 :single] [0 2 :single] [0 3 :single] "
        "[0 4 :single]]}}"
    )
    assert normalized == expected_forward

    parsed = Reaction.parse(rendered)

    assert parsed == expected_forward
    assert normalized == expected_forward
    assert parsed.lhs is not normalized.lhs
    assert parsed.deltas is not normalized.deltas

    normalized.lhs.atoms[0].charge = 2
    normalized.deltas.append(
        Delta.Atom(AtomDelta.Add(id=5, attributes=AtomForm(Element("Ne"))))
    )

    assert parsed == expected_forward

    expected_reverse = Reaction.parse(
        "{:deltas ["
        "{:stereo-atom {:remove 0}} "
        "{:constraint {:remove :connected}}] "
        ':lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ":bonds [[0 1 :single] [0 2 :single] [0 3 :single] "
        "[0 4 :single]] :constraints [:connected] "
        ":stereo-atoms [{:ligands [1 2 3 4] :site 0 :attrs :ccw}]}}"
    )
    reversed_reaction = parsed.reverse()

    assert reversed_reaction == expected_reverse
    assert parsed == expected_forward
    assert reversed_reaction.lhs is not parsed.lhs
    assert reversed_reaction.deltas is not parsed.deltas

    parsed.lhs.atoms[0].charge = 3
    parsed.deltas.append(Delta.Atom(AtomDelta.Add(id=5, attributes=AtomForm(Element("Ar")))))

    assert reversed_reaction == expected_reverse

    second = Reaction.parse(
        '{:lhs {:atoms ["Xe#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    second_snapshot = Reaction(second.lhs, second.deltas)
    with pytest.raises(
        BaseException,
        match="Reaction::compose does not support reactions with molecule-level lhs constraints",
    ) as exc_info:
        reversed_reaction.compose(second)
    assert type(exc_info.value).__name__ == "PanicException"
    assert reversed_reaction == expected_reverse
    assert second == second_snapshot

    composable = Reaction.parse(
        "{:deltas [{:stereo-atom {:remove 0}}] "
        ':lhs {:atoms ["C" "F" "Cl" "Br" "I"] '
        ":bonds [[0 1 :single] [0 2 :single] [0 3 :single] "
        "[0 4 :single]] "
        ":stereo-atoms [{:ligands [1 2 3 4] :site 0 :attrs :ccw}]}}"
    )
    composable_snapshot = Reaction(composable.lhs, composable.deltas)
    expected_composite = Reaction.parse(
        "{:deltas ["
        '{:atom {:modify [5 "#c+"]}} '
        "{:stereo-atom {:remove 0}}] "
        ':lhs {:atoms ["C" "F" "Cl" "Br" "I" "Xe#c0"] '
        ":bonds [[0 1 :single] [0 2 :single] [0 3 :single] "
        "[0 4 :single]] "
        ":stereo-atoms [{:ligands [1 2 3 4] :site 0 :attrs :ccw}]}}"
    )

    composites = composable.compose(second)

    assert composites == [expected_composite]
    assert composable == composable_snapshot
    assert second == second_snapshot
    assert composites[0].lhs is not composable.lhs
    assert composites[0].lhs is not second.lhs
    assert composites[0].deltas is not composable.deltas
    assert composites[0].deltas is not second.deltas

    composable.lhs.atoms[0].charge = 4
    composable.deltas.append(
        Delta.Atom(AtomDelta.Add(id=5, attributes=AtomForm(Element("Kr"))))
    )

    assert composites == [expected_composite]
    assert second == second_snapshot

    composite_lhs = composites[0].lhs
    composite_deltas = composites[0].deltas
    composite_lhs.atoms[5].charge = 2
    composite_deltas.append(Delta.Atom(AtomDelta.Add(id=6, attributes=AtomForm(Element("O")))))

    assert composites[0].lhs is composite_lhs
    assert composites[0].deltas is composite_deltas
    assert composites[0].lhs.atoms[5].charge == NumForm.Lit(2)
    assert composites[0].deltas[-1] == Delta.Atom(
        AtomDelta.Add(id=6, attributes=AtomForm(Element("O")))
    )
    assert second == second_snapshot


@pytest.mark.parametrize(
    "method",
    ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_reaction_apply_prepared_host_parity(method):
    reaction = Reaction.parse(
        '{:lhs {:atoms ["C" "C"] :bonds [[0 1 "1"]]} '
        ':deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    host = Molecule.parse('{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}')
    prepared_host = PreparedSubstructureHost(host)
    config = ReactionApplicationConfig(
        reduce_pattern_symmetry=True,
        reduce_host_symmetry=True,
    )

    direct = list(getattr(reaction, method)(host, config=config))
    via_host = list(getattr(reaction, method)(prepared_host, config=config))

    assert len(direct) == 2
    assert via_host == direct
    # Self-alias borrow check: passing `reaction.lhs` directly works cleanly.
    assert len(list(getattr(reaction, method)(reaction.lhs, config=config))) == 1


@pytest.mark.parametrize(
    "method",
    ["apply", "tracked_apply", "apply_to_reaction", "apply_to_reaction_span"],
)
def test_prepared_reaction_apply_parity(method):
    reaction = Reaction(
        Molecule.parse('{:atoms ["C" "C"] :bonds [[0 1 "2"]]}'),
        Deltas([
            Delta.Atom(AtomDelta.Add(id=2, attributes=AtomForm(Element("O")))),
            Delta.Bond(BondDelta.Add(id=1, atoms=(0, 2), attributes=BondForm.parse("1"))),
            Delta.Bond(BondDelta.Add(id=2, atoms=(1, 2), attributes=BondForm.parse("1"))),
        ]),
    )
    host = Molecule.parse('{:atoms ["C" "C" "O"] :bonds [[0 1 "2"] [1 2 "1"]]}')
    prepared_host = PreparedSubstructureHost(host)

    for reduce_pattern_symmetry, expected_len in [(False, 2), (True, 1)]:
        config = ReactionApplicationConfig(
            reduce_pattern_symmetry=reduce_pattern_symmetry,
            reduce_host_symmetry=True,
        )
        prepared_reaction = PreparedReaction(reaction, config=config)
        direct = list(getattr(reaction, method)(host, config=config))
        from_mol = list(getattr(prepared_reaction, method)(host))
        from_host = list(getattr(prepared_reaction, method)(prepared_host))

        assert len(direct) == expected_len
        assert from_mol == direct
        assert from_host == direct


def test_prepared_reaction_contract_and_errors():
    source = Reaction.parse(
        '{:lhs {:atoms ["C#c0"]} :deltas [{:atom {:modify [0 "#c+"]}}]}'
    )
    expected = Reaction(source.lhs, source.deltas)
    config = ReactionApplicationConfig(
        reduce_pattern_symmetry=True,
        reduce_host_symmetry=True,
    )
    prepared = PreparedReaction(source, config=config)

    # Mutating source after construction does not affect the prepared reaction.
    source.lhs.atoms[0].charge = 5
    source.deltas.append(
        Delta.Atom(AtomDelta.Add(id=1, attributes=AtomForm(Element("O"))))
    )
    snapshot = prepared.reaction()
    assert snapshot == expected
    assert snapshot is not source

    # Mutating the detached reaction snapshot does not affect the prepared reaction.
    snapshot.lhs.atoms[0].charge = -3
    assert prepared.reaction() == expected

    assert prepared.config == config
    assert repr(prepared) == (
        f"PreparedReaction(lhs_atoms=1, lhs_bonds=0, deltas=1, config={config!r})"
    )

    with pytest.raises(AttributeError):
        prepared.config = ReactionApplicationConfig()
    assert prepared == prepared
    assert prepared != PreparedReaction(expected, config=config)
    with pytest.raises(TypeError):
        PreparedReaction(expected, ReactionApplicationConfig())
    with pytest.raises(TypeError):
        prepared.apply("not a host")
    with pytest.raises(TypeError):
        Reaction().apply("not a host")

    # Reaction-wide DPO precondition failure -> InvalidStructureError.
    invalid_dpo = Reaction.parse(
        '{:lhs {:atoms ["C" "C"] :bonds [[0 1 "1"]]} '
        ':deltas [{:atom {:remove 0}}]}'
    )
    with pytest.raises(
        InvalidStructureError,
        match=r"^invalid reaction: deleted atom 0 leaves dangling bond 0$",
    ):
        PreparedReaction(invalid_dpo)

    # Incoherent live Reaction components -> ValueError.
    corrupted = Reaction()
    corrupted.deltas.append(
        Delta.Atom(AtomDelta.Remove(id=0, attributes=AtomForm(Element("C"))))
    )
    with pytest.raises(ValueError):
        PreparedReaction(corrupted)


def test_react_prepared_and_prepared_host_react():
    coupling = Reaction(
        Molecule.parse('{:atoms ["C" "C"] :bonds []}'),
        Deltas([
            Delta.Bond(BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.parse("1"))),
        ]),
    )
    config = ReactionApplicationConfig(
        reduce_pattern_symmetry=True,
        reduce_host_symmetry=True,
    )
    prepared_reaction = PreparedReaction(coupling, config=config)

    single = Molecule.parse('{:atoms ["C" "C"] :bonds []}')
    prepared_host = PreparedSubstructureHost(single)

    expected_single = list(single.react(coupling, config=config))
    assert len(expected_single) == 1
    assert list(single.react_prepared(prepared_reaction)) == expected_single
    assert list(prepared_host.react(coupling, config=config)) == expected_single
    assert list(prepared_host.react_prepared(prepared_reaction)) == expected_single

    reactants = [
        Molecule.parse('{:atoms ["C"] :bonds []}'),
        Molecule.parse('{:atoms ["C"] :bonds []}'),
    ]
    expected_all = list(Molecule.react_all(reactants, coupling, config=config))
    assert len(expected_all) == 1
    assert (
        list(
            Molecule.react_all_prepared(
                (reactant for reactant in reactants),
                prepared_reaction,
            )
        )
        == expected_all
    )
    assert list(Molecule.react_all_prepared([], PreparedReaction(Reaction()))) == [[]]

    with pytest.raises(TypeError):
        Molecule.react_all_prepared([Molecule(), "not a molecule"], prepared_reaction)
    with pytest.raises(TypeError):
        prepared_host.react(coupling, ReactionApplicationConfig())


@pytest.mark.parametrize(
    ("reaction", "host", "expected_products"),
    [
        pytest.param(
            Reaction(
                Molecule.parse(
                    '{:atoms ["C" "O"] :bonds [] :constraints [{:intramolecular [0 1]}]}'
                ),
                Deltas([
                    Delta.Bond(
                        BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.single())
                    )
                ]),
            ),
            Molecule.parse(
                '{:atoms ["C" "N" "O" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}'
            ),
            [
                Molecule.parse(
                    '{:atoms ["C" "N" "O" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]]}'
                )
            ],
            id="intramolecular-cyclization",
        ),
        pytest.param(
            Reaction(
                Molecule.parse(
                    '{:atoms ["C" "O"] :bonds [] '
                    ':constraints [{:not {:intramolecular [0 1]}}]}'
                ),
                Deltas([
                    Delta.Bond(
                        BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.single())
                    )
                ]),
            ),
            Molecule.parse(
                '{:atoms ["C" "N" "O" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}'
            ),
            [
                Molecule.parse(
                    '{:atoms ["C" "N" "O" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [0 4 "1"]]}'
                ),
                Molecule.parse(
                    '{:atoms ["C" "N" "O" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}'
                ),
                Molecule.parse(
                    '{:atoms ["C" "N" "O" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [3 4 "1"]]}'
                ),
            ],
            id="intermolecular-coupling",
        ),
        pytest.param(
            Reaction(
                Molecule.from_entries(
                    [AtomForm(Element("C")), AtomForm(Element("O"))],
                    constraints=[
                        Constraint.Molecule(
                            MoleculeConstraint.Path(
                                0,
                                1,
                                PathExpr.Repeat(
                                    PathExpr.Bond(BondForm.single()),
                                    NumForm.Lit(2),
                                ),
                            )
                        )
                    ],
                ),
                Deltas([
                    Delta.Bond(
                        BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.single())
                    )
                ]),
            ),
            Molecule.parse(
                '{:atoms ["C" "C" "O" "C" "C" "C" "O"] '
                ':bonds [[0 1 "1"] [1 2 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]]}'
            ),
            [
                Molecule.parse(
                    '{:atoms ["C" "C" "O" "C" "C" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [0 2 "1"]]}'
                ),
                Molecule.parse(
                    '{:atoms ["C" "C" "O" "C" "C" "C" "O"] '
                    ':bonds [[0 1 "1"] [1 2 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [4 6 "1"]]}'
                ),
            ],
            id="constructed-exact-length-path",
        ),
    ],
)
@pytest.mark.parametrize(
    "strategy",
    [
        SubstructureMatchAlgorithm.GraphAndOverlays(),
        SubstructureMatchAlgorithm.Incidence(),
    ],
)
@pytest.mark.parametrize(
    ("reduce_pattern_symmetry", "reduce_host_symmetry"),
    [(False, False), (True, True)],
)
def test_reaction_apply_path_constraint(
    reaction,
    host,
    expected_products,
    strategy,
    reduce_pattern_symmetry,
    reduce_host_symmetry,
):
    config = ReactionApplicationConfig(
        match_algorithm=strategy,
        reduce_pattern_symmetry=reduce_pattern_symmetry,
        reduce_host_symmetry=reduce_host_symmetry,
    )
    prepared_host = PreparedSubstructureHost(host)
    prepared_reaction = PreparedReaction(reaction, config=config)

    direct = sorted(list(reaction.apply(host, config=config)), key=repr)
    via_prepared = sorted(list(prepared_reaction.apply(prepared_host)), key=repr)
    expected = sorted(expected_products, key=repr)

    assert direct == expected
    assert via_prepared == expected


def test_react_path_constraint():
    intramolecular = Reaction(
        Molecule.parse(
            '{:atoms ["C" "O"] :bonds [] :constraints [{:intramolecular [0 1]}]}'
        ),
        Deltas([
            Delta.Bond(BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.single()))
        ]),
    )
    intermolecular = Reaction(
        Molecule.parse(
            '{:atoms ["C" "O"] :bonds [] '
            ':constraints [{:not {:intramolecular [0 1]}}]}'
        ),
        Deltas([
            Delta.Bond(BondDelta.Add(id=0, atoms=(0, 1), attributes=BondForm.single()))
        ]),
    )
    tethered = Molecule.parse('{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}')
    isolated_c = Molecule.parse('{:atoms ["C"] :bonds []}')
    isolated_o = Molecule.parse('{:atoms ["O"] :bonds []}')

    cyclized = Molecule.parse(
        '{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]]}'
    )
    coupled = Molecule.parse('{:atoms ["C" "O"] :bonds [[0 1 "1"]]}')

    assert list(tethered.react(intramolecular)) == [[cyclized]]
    assert list(tethered.react(intermolecular)) == []
    assert list(
        PreparedSubstructureHost(tethered).react_prepared(
            PreparedReaction(intramolecular)
        )
    ) == [[cyclized]]

    assert list(Molecule.react_all([isolated_c, isolated_o], intramolecular)) == []
    assert list(Molecule.react_all([isolated_c, isolated_o], intermolecular)) == [
        [coupled]
    ]
    assert list(
        Molecule.react_all_prepared(
            [isolated_c, isolated_o], PreparedReaction(intermolecular)
        )
    ) == [[coupled]]


@pytest.mark.parametrize(
    ("first", "second", "expected_message"),
    [
        pytest.param(
            Reaction(
                Molecule.parse(
                    '{:atoms ["C" "O"] :bonds [] :constraints [{:intramolecular [0 1]}]}'
                ),
                Deltas(),
            ),
            Reaction(Molecule.parse('{:atoms ["C"] :bonds []}'), Deltas()),
            "Reaction::compose does not support reactions with molecule-level lhs constraints",
            id="first-lhs-path",
        ),
        pytest.param(
            Reaction(Molecule.parse('{:atoms ["C"] :bonds []}'), Deltas()),
            Reaction(
                Molecule.from_entries(
                    [AtomForm(Element("C")), AtomForm(Element("O"))],
                    constraints=[
                        Constraint.Molecule(
                            MoleculeConstraint.Path(
                                0, 1, PathExpr.Bond(BondForm(NumForm.Undetermined()))
                            )
                        )
                    ],
                ),
                Deltas(),
            ),
            "Reaction::compose does not support reactions with molecule-level lhs constraints",
            id="second-lhs-path",
        ),
        pytest.param(
            Reaction(
                Molecule.parse('{:atoms ["C" "O"] :bonds []}'),
                Deltas([
                    Delta.Constraint(
                        ConstraintDelta.Add(
                            Constraint.Molecule(
                                MoleculeConstraint.Path(
                                    0, 1, PathExpr.Bond(BondForm.single())
                                )
                            )
                        )
                    )
                ]),
            ),
            Reaction(Molecule.parse('{:atoms ["C"] :bonds []}'), Deltas()),
            "Reaction::compose does not support reactions with ConstraintDelta entries",
            id="first-path-constraint-delta",
        ),
    ],
)
def test_reaction_compose_path_constraint_error(first, second, expected_message):
    with pytest.raises(BaseException, match=expected_message) as exc_info:
        first.compose(second)
    assert type(exc_info.value).__name__ == "PanicException"
