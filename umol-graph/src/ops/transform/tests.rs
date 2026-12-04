pub(super) mod stereo;

use std::collections::BTreeSet;

use pretty_assertions::assert_eq;
use rstest::{fixture, rstest};
use umol_graph_ir::ir::{
    AromaticSystemId, AtomId, BondId, Molecule, NumForm, StereoAtomId, StereoKind,
    StereogenicSiteKind,
};
use umol_graph_ir::{mol_dsl, mol_dsl_concrete};

use crate::ops::aromaticity::{AromaticityConfig, AromaticityContradiction};
use crate::ops::model::{AromaticityModel, AromaticityRule, StereoModel};
use crate::ops::stereo::{StereoInconsistency, StereoPerceptionError, StereoSelection, StereoSite};
use crate::ops::transform::{
    AddStereoConfig, AddStereoError, AromatizeError, FoldHydrogensError, FoldHydrogensSelection,
    HydrogenFolder, HydrogenUnfolder, KekulizeConfig, KekulizeError, MaximumMatchingAlgorithm,
    RemoveStereoConfig, RemoveStereoError, RemoveStereoMode, StereoAdder, StereoRemover, Transform,
    Transformer, UnfoldHydrogensError, UnfoldHydrogensSelection,
};

#[fixture]
fn localized_benzene() -> Molecule {
    mol_dsl_concrete!(
        r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]
    }"#
    )
}

#[fixture]
fn aromatic_benzene() -> Molecule {
    mol_dsl_concrete!(
        r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [0 5 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#
    )
}

#[fixture]
fn stereo_input() -> Molecule {
    mol_dsl_concrete!(
        r#"{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    }"#
    )
}

#[fixture]
fn stereo_arrangements() -> Molecule {
    mol_dsl_concrete!(
        r#"{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
    }"#
    )
}

#[rstest]
fn test_molecule_aromatize(localized_benzene: Molecule, aromatic_benzene: Molecule) {
    let model = AromaticityModel::daylight();
    let config = AromaticityConfig::default();
    assert_eq!(
        localized_benzene.clone().aromatize(&model, config),
        Ok(aromatic_benzene.clone())
    );
    let mut molecule = localized_benzene;
    assert_eq!(molecule.aromatize_into(&model, config), Ok(()));
    assert_eq!(molecule, aromatic_benzene);
}

#[rstest]
#[case::clar_heterocycle(
    mol_dsl_concrete!(r#"{
        :atoms ["N#n" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [0 5 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
fn test_molecule_aromatize_error(
    #[case] input: Molecule,
    #[case] model: AromaticityModel,
    #[case] expected: AromatizeError,
) {
    assert_eq!(
        input
            .clone()
            .aromatize(&model, AromaticityConfig::default()),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(
        molecule.aromatize_into(&model, AromaticityConfig::default()),
        Err(expected)
    );
    assert_eq!(molecule, input);
}

#[rstest]
fn test_molecule_kekulize(aromatic_benzene: Molecule, localized_benzene: Molecule) {
    assert_eq!(
        aromatic_benzene
            .clone()
            .kekulize((0..6).map(AtomId).collect(), KekulizeConfig::default()),
        Ok(localized_benzene.clone())
    );
    let mut molecule = aromatic_benzene;
    assert_eq!(
        molecule.kekulize_into((0..6).map(AtomId).collect(), KekulizeConfig::default()),
        Ok(())
    );
    assert_eq!(molecule, localized_benzene);
}

#[rstest]
#[case::missing_atom(
    aromatic_benzene(),
    vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4)],
    KekulizeConfig::default(),
    KekulizeError::InvalidNodeOrder {
        aromatic_system: AromaticSystemId(0),
        missing: vec![AtomId(5)],
        duplicates: vec![],
    },
)]
#[case::non_bipartite(
    mol_dsl_concrete!(r#"{
        :atoms ["C#a" "C#a" "C#a"] :bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]
    }"#),
    vec![AtomId(0), AtomId(1), AtomId(2)],
    KekulizeConfig::new(MaximumMatchingAlgorithm::HopcroftKarp),
    KekulizeError::NonBipartiteMatching(AromaticSystemId(0)),
)]
fn test_molecule_kekulize_error(
    #[case] input: Molecule,
    #[case] node_order: Vec<AtomId>,
    #[case] config: KekulizeConfig,
    #[case] expected: KekulizeError,
) {
    assert_eq!(
        input.clone().kekulize(node_order.clone(), config),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(molecule.kekulize_into(node_order, config), Err(expected));
    assert_eq!(molecule, input);
}

#[rstest]
fn test_molecule_kekulize_into_sequence(localized_benzene: Molecule, aromatic_benzene: Molecule) {
    let mut molecule = localized_benzene;
    assert_eq!(
        molecule.aromatize_into(&AromaticityModel::daylight(), AromaticityConfig::default()),
        Ok(())
    );
    assert_eq!(molecule, aromatic_benzene);
    assert_eq!(
        molecule.kekulize_into(vec![], KekulizeConfig::default()),
        Err(KekulizeError::InvalidNodeOrder {
            aromatic_system: AromaticSystemId(0),
            missing: (0..6).map(AtomId).collect(),
            duplicates: vec![],
        })
    );
    assert_eq!(molecule, aromatic_benzene);
}

#[rstest]
#[case::cyclopropenyl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h#a0" "C#h#a" "C#h#a"]
        :bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2] :attrs "[0,1,1]"}]
    }"#),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h#a" "C#h#a" "C#h#a"]
        :bonds [[0 1 "1"] [1 2 "1"] [0 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]#c+"}]
    }"#),
)]
fn test_molecule_delocalize_charge(#[case] input: Molecule, #[case] expected: Molecule) {
    assert_eq!(input.clone().delocalize_charge(), Ok(expected.clone()));
    let mut molecule = input;
    assert_eq!(molecule.delocalize_charge_into(), Ok(()));
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::default(
    mol_dsl_concrete!(r#"{:atoms ["H" "C#h2"] :bonds [[0 1 "1"]]}"#),
    FoldHydrogensSelection::default(),
    mol_dsl_concrete!(r#"{:atoms ["C#h3"]}"#),
)]
#[case::selection(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    FoldHydrogensSelection {
        hydrogens: Some(BTreeSet::from([AtomId(1)])),
    },
    mol_dsl_concrete!(r#"{:atoms ["C#h2" "H"] :bonds [[0 1 "1"]]}"#),
)]
fn test_molecule_fold_hydrogens(
    #[case] input: Molecule,
    #[case] selection: FoldHydrogensSelection,
    #[case] expected: Molecule,
) {
    assert_eq!(
        HydrogenFolder::new(selection.clone()).transform(input.clone()),
        Ok(expected.clone())
    );
    assert_eq!(
        input.clone().fold_hydrogens(selection.clone()),
        Ok(expected.clone())
    );
    let mut molecule = input;
    assert_eq!(molecule.fold_hydrogens_into(selection), Ok(()));
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::negative_count(
    mol_dsl_concrete!(r#"{:atoms ["C#h-1" "H"] :bonds [[0 1 "1"]]}"#),
    FoldHydrogensSelection::default(),
    FoldHydrogensError::NegativeImplicitHydrogenCount { atom: AtomId(0), count: -1 },
)]
#[case::missing_atom(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "H"] :bonds [[0 1 "1"]]}"#),
    FoldHydrogensSelection {
        hydrogens: Some(BTreeSet::from([AtomId(2)])),
    },
    FoldHydrogensError::InvalidAtom { atom: AtomId(2) },
)]
#[case::ineligible_hydrogen(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "H"] :bonds [[0 1 "1"]]}"#),
    FoldHydrogensSelection {
        hydrogens: Some(BTreeSet::from([AtomId(0)])),
    },
    FoldHydrogensError::IneligibleHydrogen { atom: AtomId(0) },
)]
fn test_molecule_fold_hydrogens_error(
    #[case] input: Molecule,
    #[case] selection: FoldHydrogensSelection,
    #[case] expected: FoldHydrogensError,
) {
    assert_eq!(
        HydrogenFolder::new(selection.clone()).transform(input.clone()),
        Err(expected.clone())
    );
    assert_eq!(
        input.clone().fold_hydrogens(selection.clone()),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(molecule.fold_hydrogens_into(selection), Err(expected));
    assert_eq!(molecule, input);
}

#[rstest]
#[case::default(
    mol_dsl_concrete!(r#"{:atoms ["C#h3"]}"#),
    UnfoldHydrogensSelection::default(),
    mol_dsl_concrete!(r#"{
        :atoms ["C" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
    }"#),
)]
#[case::selection(
    mol_dsl_concrete!(r#"{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}"#),
    UnfoldHydrogensSelection {
        partners: Some(BTreeSet::from([AtomId(1)])),
    },
    mol_dsl_concrete!(r#"{:atoms ["C#h3" "O" "H"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
)]
fn test_molecule_unfold_hydrogens(
    #[case] input: Molecule,
    #[case] selection: UnfoldHydrogensSelection,
    #[case] expected: Molecule,
) {
    assert_eq!(
        HydrogenUnfolder::new(selection.clone()).transform(input.clone()),
        Ok(expected.clone())
    );
    assert_eq!(
        input.clone().unfold_hydrogens(selection.clone()),
        Ok(expected.clone())
    );
    let mut molecule = input;
    assert_eq!(molecule.unfold_hydrogens_into(selection), Ok(()));
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::negative_after_applicable(
    mol_dsl_concrete!(r#"{:atoms ["C#h3" "O#h-1"]}"#),
    UnfoldHydrogensSelection::default(),
    UnfoldHydrogensError::NegativeImplicitHydrogenCount { atom: AtomId(1), count: -1 },
)]
#[case::missing_atom(
    mol_dsl_concrete!(r#"{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}"#),
    UnfoldHydrogensSelection {
        partners: Some(BTreeSet::from([AtomId(2)])),
    },
    UnfoldHydrogensError::InvalidAtom { atom: AtomId(2) },
)]
#[case::non_concrete_selected(
    mol_dsl!(r#"{:atoms ["C#h*"]}"#),
    UnfoldHydrogensSelection {
        partners: Some(BTreeSet::from([AtomId(0)])),
    },
    UnfoldHydrogensError::NonConcreteHydrogenCount {
        atom: AtomId(0),
        value: NumForm::Undetermined,
    },
)]
fn test_molecule_unfold_hydrogens_error(
    #[case] input: Molecule,
    #[case] selection: UnfoldHydrogensSelection,
    #[case] expected: UnfoldHydrogensError,
) {
    assert_eq!(
        HydrogenUnfolder::new(selection.clone()).transform(input.clone()),
        Err(expected.clone())
    );
    assert_eq!(
        input.clone().unfold_hydrogens(selection.clone()),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(molecule.unfold_hydrogens_into(selection), Err(expected));
    assert_eq!(molecule, input);
}

#[rstest]
#[case::default(None, AddStereoConfig::default(), mol_dsl_concrete!(r#"{
    :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
    :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
}"#))]
#[case::selection(None, AddStereoConfig {
    selection: StereoSelection {
        sites: Some(BTreeSet::from([StereoSite::Bond(BondId(4))])),
        kinds: Some(BTreeSet::from([StereoKind::CisTrans])),
        ..AddStereoConfig::default().selection
    },
    ..Default::default()
}, mol_dsl_concrete!(r#"{
    :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
}"#))]
#[case::model(Some(StereoKind::CisTrans), AddStereoConfig::default(), mol_dsl_concrete!(r#"{
    :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
}"#))]
fn test_molecule_add_stereo(
    stereo_input: Molecule,
    #[case] disabled_kind: Option<StereoKind>,
    #[case] config: AddStereoConfig,
    #[case] expected: Molecule,
) {
    let mut model = StereoModel::default();
    if let Some(kind) = disabled_kind {
        model.kind_models[kind as usize] = None;
    }
    let transformer = StereoAdder::with_config(&model, config.clone());
    assert_eq!(
        transformer.transform(stereo_input.clone()),
        Ok(expected.clone())
    );
    assert_eq!(
        stereo_input.clone().add_stereo(&model, config.clone()),
        Ok(expected.clone())
    );
    let mut molecule = stereo_input;
    assert_eq!(molecule.add_stereo_into(&model, config), Ok(()));
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::missing_site(stereo_input(), AddStereoConfig {
    selection: StereoSelection {
        sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(9))])),
        ..AddStereoConfig::default().selection
    },
    ..Default::default()
}, AddStereoError::Perception(StereoPerceptionError::InvalidSite {
    site: StereoSite::Atom(AtomId(9)),
}))]
#[case::evidence(mol_dsl_concrete!(r#"{
    :atoms ["C#T!" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
}"#), AddStereoConfig::default(), AddStereoError::Inconsistency(
    StereoInconsistency::TetrahedralStereoMismatch { atom: AtomId(0), stereo_atom: StereoAtomId(0) }
))]
fn test_molecule_add_stereo_error(
    #[case] input: Molecule,
    #[case] config: AddStereoConfig,
    #[case] expected: AddStereoError,
) {
    let model = StereoModel::default();
    assert_eq!(
        StereoAdder::with_config(&model, config.clone()).transform(input.clone()),
        Err(expected.clone())
    );
    assert_eq!(
        input.clone().add_stereo(&model, config.clone()),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(molecule.add_stereo_into(&model, config), Err(expected));
    assert_eq!(molecule, input);
}

#[rstest]
fn test_molecule_add_stereo_into_sequence(stereo_input: Molecule) {
    let model = StereoModel::default();
    let mut molecule = stereo_input;
    assert_eq!(
        molecule.add_stereo_into(&model, AddStereoConfig::default()),
        Ok(())
    );
    assert_eq!(
        molecule,
        mol_dsl_concrete!(
            r#"{
        :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
    }"#
        )
    );
    assert_eq!(
        molecule.remove_stereo_into(&model, RemoveStereoConfig::default()),
        Ok(())
    );
    let expected = mol_dsl_concrete!(
        r#"{
        :atoms ["C#D4" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                [5 6 "2"] [5 7 "1"] [6 8 "1"]]
    }"#
    );
    assert_eq!(molecule, expected);
    assert_eq!(
        molecule.add_stereo_into(
            &model,
            AddStereoConfig {
                selection: StereoSelection {
                    sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(9))])),
                    ..AddStereoConfig::default().selection
                },
                ..Default::default()
            }
        ),
        Err(AddStereoError::Perception(
            StereoPerceptionError::InvalidSite {
                site: StereoSite::Atom(AtomId(9)),
            }
        ))
    );
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::all(RemoveStereoConfig::default(), mol_dsl_concrete!(r#"{
    :atoms ["C#D4" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2"] [5 7 "1"] [6 8 "1"]]
}"#))]
#[case::undetermined(RemoveStereoConfig {
    mode: RemoveStereoMode::Undetermined,
    ..Default::default()
}, mol_dsl_concrete!(r#"{
    :atoms ["C#D4#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2"] [5 7 "1"] [6 8 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
}"#))]
#[case::selection(RemoveStereoConfig {
    selection: StereoSelection {
        sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])),
        kinds: Some(BTreeSet::from([StereoKind::Tetrahedral])),
        ..Default::default()
    },
    ..Default::default()
}, mol_dsl_concrete!(r#"{
    :atoms ["C#D4" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
            [5 6 "2#C+"] [5 7 "1"] [6 8 "1"]]
    :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]
}"#))]
fn test_molecule_remove_stereo(
    stereo_arrangements: Molecule,
    #[case] config: RemoveStereoConfig,
    #[case] expected: Molecule,
) {
    let model = StereoModel::default();
    let transformer = StereoRemover::with_config(&model, config.clone());
    assert_eq!(
        transformer.transform(stereo_arrangements.clone()),
        Ok(expected.clone())
    );
    assert_eq!(
        stereo_arrangements
            .clone()
            .remove_stereo(&model, config.clone()),
        Ok(expected.clone())
    );
    let mut molecule = stereo_arrangements;
    assert_eq!(molecule.remove_stereo_into(&model, config), Ok(()));
    assert_eq!(molecule, expected);
}

#[rstest]
#[case::missing_site(stereo_arrangements(), RemoveStereoConfig {
    selection: StereoSelection {
        sites: Some(BTreeSet::from([StereoSite::Bond(BondId(7))])),
        ..Default::default()
    },
    ..Default::default()
}, RemoveStereoError::Perception(StereoPerceptionError::InvalidSite {
    site: StereoSite::Bond(BondId(7)),
}))]

fn test_molecule_remove_stereo_error(
    #[case] input: Molecule,
    #[case] config: RemoveStereoConfig,
    #[case] expected: RemoveStereoError,
) {
    let model = StereoModel::default();
    assert_eq!(
        StereoRemover::with_config(&model, config.clone()).transform(input.clone()),
        Err(expected.clone())
    );
    assert_eq!(
        input.clone().remove_stereo(&model, config.clone()),
        Err(expected.clone())
    );
    let mut molecule = input.clone();
    assert_eq!(molecule.remove_stereo_into(&model, config), Err(expected));
    assert_eq!(molecule, input);
}

#[rstest]
#[case::filtered_square_planar(mol_dsl_concrete!(r#"{
    :atoms ["Pt#c+2" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp0"}]
}"#), RemoveStereoConfig {
    selection: StereoSelection {
        stereogenic_site_kinds: Some(BTreeSet::from([StereogenicSiteKind::Nonstereogenic])),
        ..Default::default()
    },
    ..Default::default()
})]
fn test_molecule_remove_stereo_classification_identity(
    #[case] input: Molecule,
    #[case] config: RemoveStereoConfig,
) {
    let model = StereoModel::default();
    assert_eq!(
        input.clone().remove_stereo(&model, config.clone()),
        Ok(input.clone())
    );
    let mut in_place = input.clone();
    assert_eq!(in_place.remove_stereo_into(&model, config), Ok(()));
    assert_eq!(in_place, input);
}
