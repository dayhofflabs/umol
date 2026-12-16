use std::collections::BTreeSet;

use rstest::{fixture, rstest};
use strum::VariantArray;
use umol_chem::element::Element;
use umol_graph_core::AutomorphismAlgorithm;
use umol_graph_ir::ir::{
    AtomConstraintForm, AtomFieldKind, AtomForm, AtomId, BondConstraintForm, BondForm, BondId,
    Canonicalize, CanonicalizeContext, CisTransStereoForm, ElementForm, GraphSymmetryConfig,
    Molecule, MoleculeEntries, NumForm, StereoAtomForm, StereoAtomId, StereoBondForm, StereoBondId,
    StereoConfigurationForm, StereoCoset, StereoKind, StereoLigand, StereoLigandKind, StereoTerm,
    StereogenicSiteKind, TetrahedralStereoForm,
};
use umol_graph_ir::mol_dsl_concrete;
use umol_utils::solution::Solution;

use crate::ops::model::{ElementScope, StereoKindModel, StereoModel};
use crate::ops::resolve::{StereoResolveConfig, StereoResolver, WildcardPolicy};
use crate::ops::stereo::{
    StereoDerivation, StereoInconsistency, StereoPerceiveError, StereoPerceiver, StereoSelection,
    StereoSite,
};
use crate::ops::transform::{
    AddStereoConfig, AddStereoError, EnumerateStereoConfig, StereoAdder, StereoEnumerator,
    StereoRemover, Transformer,
};

#[fixture]
fn mixed_sites() -> Molecule {
    mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]}"#
    )
}

#[rstest]
#[case::atom_disabled(StereoKind::Tetrahedral, None, StereoSite::Bond(BondId(4)))]
#[case::bond_disabled(StereoKind::CisTrans, None, StereoSite::Atom(AtomId(0)))]
#[case::atom_scope(
    StereoKind::Tetrahedral,
    Some(StereoKindModel {
        element_scope: ElementScope::AllowList(vec![]),
        lone_pair_scope: ElementScope::Any,
    }),
    StereoSite::Bond(BondId(4)),
)]
#[case::bond_scope(
    StereoKind::CisTrans,
    Some(StereoKindModel {
        element_scope: ElementScope::AllowList(vec![]),
        lone_pair_scope: ElementScope::Any,
    }),
    StereoSite::Atom(AtomId(0)),
)]
fn test_stereo_adder_new(
    mixed_sites: Molecule,
    #[case] kind: StereoKind,
    #[case] kind_model: Option<StereoKindModel>,
    #[case] site: StereoSite,
) {
    let mut model = StereoModel::default();
    model.kind_models[kind as usize] = kind_model;
    let transformer = StereoAdder::new(&model);
    let mut editor = mixed_sites.clone().edit();
    match site {
        StereoSite::Atom(atom) => {
            editor.add_stereo_atom(
                atom,
                &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            );
        }
        StereoSite::Bond(bond) => {
            editor.add_stereo_bond(
                bond,
                &[
                    StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            );
        }
    }
    assert_eq!(
        transformer.transform(mixed_sites),
        Ok(editor.finish().unwrap())
    );
}

#[rstest]
#[case::default(AddStereoConfig::default().selection, vec![StereoSite::Atom(AtomId(0)), StereoSite::Bond(BondId(4))])]
#[case::atom(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])), ..AddStereoConfig::default().selection }, vec![StereoSite::Atom(AtomId(0))])]
#[case::bond(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Bond(BondId(4))])), ..AddStereoConfig::default().selection }, vec![StereoSite::Bond(BondId(4))])]
#[case::tetrahedral(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::Tetrahedral])), ..AddStereoConfig::default().selection }, vec![StereoSite::Atom(AtomId(0))])]
#[case::cis_trans(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::CisTrans])), ..AddStereoConfig::default().selection }, vec![StereoSite::Bond(BondId(4))])]
#[case::intersection(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])), kinds: Some(BTreeSet::from([StereoKind::CisTrans])), ..AddStereoConfig::default().selection }, vec![])]
#[case::unrestricted(StereoSelection::default(), vec![StereoSite::Atom(AtomId(0)), StereoSite::Bond(BondId(4))])]
#[case::prostereogenic(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::from([StereogenicSiteKind::Prostereogenic])), ..AddStereoConfig::default().selection }, vec![])]
#[case::empty_sites(StereoSelection { sites: Some(BTreeSet::new()), ..AddStereoConfig::default().selection }, vec![])]
#[case::empty_kinds(StereoSelection { kinds: Some(BTreeSet::new()), ..AddStereoConfig::default().selection }, vec![])]
#[case::empty_classes(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::new()), ..AddStereoConfig::default().selection }, vec![])]
fn test_stereo_adder_with_config(
    mixed_sites: Molecule,
    #[case] selection: StereoSelection,
    #[case] sites: Vec<StereoSite>,
) {
    let transformer = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection,
            ..Default::default()
        },
    );
    let original = mixed_sites.clone();
    let mut editor = mixed_sites.clone().edit();
    for site in sites {
        match site {
            StereoSite::Atom(atom) => {
                editor.add_stereo_atom(
                    atom,
                    &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
                );
            }
            StereoSite::Bond(bond) => {
                editor.add_stereo_bond(
                    bond,
                    &[
                        StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
                );
            }
        }
    }
    let expected = editor.finish().unwrap();
    let mut in_place = mixed_sites.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&mixed_sites).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(mixed_sites, original);
    assert_eq!(transformer.transform(mixed_sites), Ok(expected.clone()));
    assert_eq!(transformer.transform(expected.clone()), Ok(expected));
}

#[rstest]
#[case::tetrahedral(
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]}"#),
)]
#[case::implicit_hydrogen(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th*"}]}"#),
)]
#[case::lone_pair(
    mol_dsl_concrete!(r#"{:atoms ["P#n" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["P#n" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 [:lp 0]] :attrs "Th*"}]}"#),
)]
#[case::protonated_sulfonium(
    mol_dsl_concrete!(r#"{:atoms ["S#c+#h#n" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["S#c+#h#n" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 [:h 0] [:lp 0]] :attrs "Th*"}]}"#),
)]
#[case::thiazyl_trihalide(
    mol_dsl_concrete!(r#"{:atoms ["S" "N#n" "F" "Cl" "Br"]
        :bonds [[0 1 "3"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["S" "N#n" "F" "Cl" "Br"]
        :bonds [[0 1 "3"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]}"#),
)]
#[case::aziridine_asserted(
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "C" "C" "F" "F" "Cl" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [1 2 "1"] [1 3 "1"] [1 4 "1"] [2 5 "1"] [2 6 "1"] [0 7 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "C" "C" "F" "F" "Cl" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [1 2 "1"] [1 3 "1"] [1 4 "1"] [2 5 "1"] [2 6 "1"] [0 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 7 [:lp 0]] :attrs "Th*"}]}"#),
)]
#[case::bridgehead_asserted(
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "N#n" "C#h2" "C#h2" "C" "C#h2" "C" "C#h2" "F" "F" "Cl" "Cl"]
        :bonds [[0 2 "1"] [2 3 "1"] [3 1 "1"] [0 4 "1"] [4 5 "1"] [5 1 "1"]
                [0 6 "1"] [6 7 "1"] [7 1 "1"] [4 8 "1"] [4 9 "1"] [6 10 "1"] [6 11 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "N#n" "C#h2" "C#h2" "C" "C#h2" "C" "C#h2" "F" "F" "Cl" "Cl"]
        :bonds [[0 2 "1"] [2 3 "1"] [3 1 "1"] [0 4 "1"] [4 5 "1"] [5 1 "1"]
                [0 6 "1"] [6 7 "1"] [7 1 "1"] [4 8 "1"] [4 9 "1"] [6 10 "1"] [6 11 "1"]]
        :stereo-atoms [{:site 0 :ligands [2 4 6 [:lp 0]] :attrs "Th*"}]}"#),
)]
#[case::cis_trans(
    mol_dsl_concrete!(r#"{:atoms ["C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]
        :stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct*"}]}"#),
)]
#[case::imine(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "C#h3"] :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "C#h3"] :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]
        :stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:lp 1]] :attrs "Ct*"}]}"#),
)]
#[case::source_evidence(
    mol_dsl_concrete!(r#"{:atoms ["C#T+#D4" "C#h" "F" "Cl" "Br" "C#h" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [1 5 "2#C+"] [5 6 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C#T+#D4" "C#h" "F" "Cl" "Br" "C#h" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [1 5 "2#C+"] [5 6 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
        :stereo-bonds [{:site 4 :ligands [0 [:h 1] 6 [:h 5]] :attrs "Ct*"}]}"#),
)]
#[case::retained_frame(
    mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [2 1 3 4] :attrs "Th1"}]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [2 1 3 4] :attrs "Th1"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]}"#),
)]
#[case::retained_geometry(
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I" "Pt#c+2" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "1"] [5 7 "1"] [5 8 "1"] [5 9 "1"]]
        :stereo-atoms [{:site 5 :ligands [6 7 8 9] :attrs "Sp0"}]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I" "Pt#c+2" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "1"] [5 7 "1"] [5 8 "1"] [5 9 "1"]]
        :stereo-atoms [{:site 5 :ligands [6 7 8 9] :attrs "Sp0"} {:site 0 :ligands [1 2 3 4] :attrs "Th*"}]}"#),
)]
#[case::remote_stereo(
    mol_dsl_concrete!(r#"{:atoms ["C" "C#T+" "C#T+" "F" "H" "Cl" "Br" "H" "Cl" "Br" "H"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [1 5 "1"] [1 6 "1"] [1 7 "1"] [2 8 "1"] [2 9 "1"] [2 10 "1"]] :stereo-atoms [{:site 1 :ligands [0 5 6 7] :attrs "Th0"} {:site 2 :ligands [0 8 9 10] :attrs "Th1"}]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C" "C#T+" "C#T+" "F" "H" "Cl" "Br" "H" "Cl" "Br" "H"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [1 5 "1"] [1 6 "1"] [1 7 "1"] [2 8 "1"] [2 9 "1"] [2 10 "1"]]
        :stereo-atoms [{:site 1 :ligands [0 5 6 7] :attrs "Th0"} {:site 2 :ligands [0 8 9 10] :attrs "Th1"} {:site 0 :ligands [1 2 3 4] :attrs "Th*"}]}"#),
)]
fn test_stereo_adder_transform(#[case] molecule: Molecule, #[case] expected: Molecule) {
    let transformer = StereoAdder::new(&StereoModel::default());
    let original = molecule.clone();
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(molecule, original);
    assert_eq!(transformer.transform(molecule), Ok(expected.clone()));
    assert_eq!(
        transformer.transform(expected.clone()),
        Ok(expected.clone())
    );
    assert_eq!(expected.clone().edit().finish(), Ok(expected));
}

#[rstest]
#[case::boundary(8, 8)]
#[case::disabled(6, 0)]
#[case::large_boundary(24, 24)]
fn test_stereo_adder_transform_ring(
    #[case] size: u32,
    #[case] stereo_bond_min_ring_size: u32,
    #[values(false, true)] asserted: bool,
) {
    let mut entries = MoleculeEntries {
        atoms: (0..size)
            .map(|id| {
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(if id < 2 { 1 } else { 2 })
                    .into_concrete()
            })
            .collect(),
        bonds: (0..size)
            .map(|id| {
                (
                    AtomId(id),
                    AtomId((id + 1) % size),
                    BondForm::from_order(if id == 0 { 2 } else { 1 }).into_concrete(),
                )
            })
            .collect(),
        ..Default::default()
    };
    if asserted {
        entries.bonds[0].2 =
            entries.bonds[0]
                .2
                .clone()
                .with_constraint(BondConstraintForm::cis_trans_stereo(
                    CisTransStereoForm::Stereo,
                ));
    }
    let molecule = Molecule::from_entries(entries.clone());
    entries.stereo_bonds = vec![(
        BondId(0),
        vec![
            StereoLigand::new(AtomId(size - 1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ],
        StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
    )];
    let expected = Molecule::from_entries(entries);
    let adder = StereoAdder::with_config(
        &StereoModel {
            stereo_bond_min_ring_size,
            ..Default::default()
        },
        AddStereoConfig {
            selection: StereoSelection {
                sites: Some(BTreeSet::from([StereoSite::Bond(BondId(0))])),
                ..Default::default()
            },

            ..Default::default()
        },
    );
    assert_eq!(adder.transform(molecule.clone()), Ok(expected.clone()));
    let mut in_place = molecule.clone();
    assert_eq!(adder.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        adder.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected]
    );
}

#[rstest]
#[case::small(6, 8)]
#[case::above(8, 9)]
#[case::large(24, 25)]
fn test_stereo_adder_transform_ring_identity(
    #[case] size: u32,
    #[case] stereo_bond_min_ring_size: u32,
    #[values(false, true)] asserted: bool,
) {
    let molecule = Molecule::from_entries(MoleculeEntries {
        atoms: (0..size)
            .map(|id| {
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(if id < 2 { 1 } else { 2 })
                    .into_concrete()
            })
            .collect(),
        bonds: (0..size)
            .map(|id| {
                let form = if id == 0 {
                    let form = BondForm::from_order(2);
                    if asserted {
                        form.with_constraint(BondConstraintForm::cis_trans_stereo(
                            CisTransStereoForm::Stereo,
                        ))
                    } else {
                        form
                    }
                } else {
                    BondForm::from_order(1)
                };
                (AtomId(id), AtomId((id + 1) % size), form.into_concrete())
            })
            .collect(),
        ..Default::default()
    });
    let adder = StereoAdder::with_config(
        &StereoModel {
            stereo_bond_min_ring_size,
            ..Default::default()
        },
        AddStereoConfig {
            selection: StereoSelection {
                sites: Some(BTreeSet::from([StereoSite::Bond(BondId(0))])),
                ..Default::default()
            },

            ..Default::default()
        },
    );
    assert_eq!(adder.transform(molecule.clone()), Ok(molecule.clone()));
    let mut in_place = molecule.clone();
    assert_eq!(adder.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, molecule);
    assert_eq!(
        adder.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![molecule]
    );
}

#[rstest]
#[case::disabled(6, 0, true)]
#[case::small(6, 8, false)]
#[case::boundary(8, 8, true)]
#[case::large(24, 25, false)]
fn test_stereo_adder_transform_resolution(
    #[case] size: u32,
    #[case] stereo_bond_min_ring_size: u32,
    #[case] eligible: bool,
    #[values(false, true)] asserted: bool,
    #[values(
        None,
        Some(StereoCoset::Undetermined),
        Some(StereoCoset::Lit(0)),
        Some(StereoCoset::Lit(1))
    )]
    coset: Option<StereoCoset>,
) {
    let bare = MoleculeEntries {
        atoms: (0..size)
            .map(|id| {
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(if id < 2 { 1 } else { 2 })
                    .into_concrete()
            })
            .collect(),
        bonds: (0..size)
            .map(|id| {
                (
                    AtomId(id),
                    AtomId((id + 1) % size),
                    BondForm::from_order(if id == 0 { 2 } else { 1 }).into_concrete(),
                )
            })
            .collect(),
        ..Default::default()
    };
    let canonical = (
        BondId(0),
        vec![
            StereoLigand::new(AtomId(size - 1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ],
        StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
    );
    let mut source = bare.clone();
    if asserted {
        source.bonds[0]
            .2
            .constraints
            .set(BondConstraintForm::CisTransStereo(
                CisTransStereoForm::Stereo,
            ));
    }
    if let Some(coset) = &coset {
        source.stereo_bonds.push((
            BondId(0),
            vec![
                canonical.1[3],
                canonical.1[2],
                canonical.1[0],
                canonical.1[1],
            ],
            StereoBondForm::new(StereoKind::CisTrans, coset.clone()),
        ));
    }
    let molecule = Molecule::from_entries(source.clone());
    let original = molecule.clone();
    let mut added = source.clone();
    let mut resolved = source.clone();
    let mut recognized = StereoDerivation::default();
    let mut derived = StereoDerivation {
        stereo_bonds: source.stereo_bonds.clone(),
        ..Default::default()
    };
    if coset.is_some() && asserted {
        resolved.bonds[0].2 = bare.bonds[0].2.clone();
    }
    if coset.is_none() && eligible {
        added.stereo_bonds.push(canonical.clone());
        recognized.stereo_bonds.push(canonical.clone());
        if asserted {
            resolved.stereo_bonds.push(canonical.clone());
            resolved.bonds[0].2 = bare.bonds[0].2.clone();
            derived.stereo_bonds.push(canonical);
        }
    }
    let model = StereoModel {
        stereo_bond_min_ring_size,
        stereo_bond_e_min_ring_size: 64,
        ..Default::default()
    };
    let config = AddStereoConfig::default();
    let perceiver = StereoPerceiver::new(&model);
    assert_eq!(
        perceiver.recognize(
            &molecule,
            &config.selection,
            config.automorphism_algorithm,
            config.ring_config,
            config.max_classification_trials
        ),
        Ok(recognized)
    );
    assert_eq!(
        perceiver.derive(&molecule, config.ring_config),
        Solution::Determined(derived)
    );
    assert_eq!(
        StereoAdder::with_config(&model, config.clone()).transform(molecule.clone()),
        Ok(Molecule::from_entries(added))
    );
    assert_eq!(
        StereoResolver::with_config(
            &model,
            StereoResolveConfig {
                ring_config: config.ring_config,
                ..Default::default()
            },
            WildcardPolicy::Admit
        )
        .resolve(molecule.clone()),
        Solution::Determined(Molecule::from_entries(resolved))
    );
    if let Some(coset) = coset {
        let values = match coset {
            StereoCoset::Lit(value) => vec![value],
            StereoCoset::Undetermined => vec![0, 1],
            _ => unreachable!(),
        };
        let expected: Vec<_> = values
            .into_iter()
            .map(|value| {
                let mut entries = source.clone();
                entries.stereo_bonds[0].2.configuration = (StereoKind::CisTrans, value).into();
                Molecule::from_entries(entries)
            })
            .collect();
        assert_eq!(
            StereoEnumerator::new(&model, vec![StereoSite::Bond(BondId(0))])
                .transform_iter(&molecule)
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(
            StereoRemover::new(&model).transform(molecule.clone()),
            Ok(Molecule::from_entries(bare))
        );
    }
    assert_eq!(molecule, original);
}

#[rstest]
#[case::empty(Molecule::default())]
#[case::acyclic(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#))]
#[case::explicit_hydrogens(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "H" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#))]
#[case::virtual_hydrogens(mol_dsl_concrete!(r#"{:atoms ["C#h2" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"]]}"#))]
#[case::negative_atom(mol_dsl_concrete!(r#"{:atoms ["C#T!" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#))]
#[case::negative_bond(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2#C!"] [0 2 "1"] [1 3 "1"]]}"#))]
#[case::prostereogenic_bond(mol_dsl_concrete!(r#"{:atoms ["C" "C" "F" "F" "Br" "I"]
    :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]}"#))]
#[case::existing_atom(mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [2 1 3 4] :attrs "Th1"}]}"#))]
#[case::existing_kind(mol_dsl_concrete!(r#"{:atoms ["Pt#c+2" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp0"}]}"#))]
#[case::existing_bond(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2#C+"] [0 2 "1"] [1 3 "1"]]
    :stereo-bonds [{:site 0 :ligands [[:h 0] 2 3 [:h 1]] :attrs "Ct1"}]}"#))]
#[case::small_ring_entity(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2"]
    :bonds [[0 1 "2#C+"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
    :stereo-bonds [{:site 0 :ligands [[:h 1] 2 5 [:h 0]] :attrs "Ct1#g/#o(0,1)/#p(0,1)!"}]
}"#))]
#[case::small_ring_assertion(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2"]
    :bonds [[0 1 "2#C+"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
}"#))]
#[case::existing_domain(mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th{0,1}"}]}"#))]
#[case::existing_symbol(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th?configuration"}]}"#))]
#[case::unknown_kind(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "*"}]}"#))]
#[case::small_ring(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#))]
#[case::amine(mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#))]
#[case::peptide_amide(mol_dsl_concrete!(r#"{:atoms ["O#n2" "C" "C#h3" "N#h#n" "C#h3"]
    :bonds [[0 1 "2"] [1 2 "1"] [1 3 "1"] [3 4 "1"]]}"#))]
#[case::aziridine(mol_dsl_concrete!(r#"{:atoms ["N#n" "C" "C" "F" "F" "Cl" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [1 2 "1"] [1 3 "1"] [1 4 "1"] [2 5 "1"] [2 6 "1"] [0 7 "1"]]}"#))]
#[case::bridgehead_nitrogen(mol_dsl_concrete!(r#"{:atoms ["N#n" "N#n" "C#h2" "C#h2" "C" "C#h2" "C" "C#h2" "F" "F" "Cl" "Cl"]
    :bonds [[0 2 "1"] [2 3 "1"] [3 1 "1"] [0 4 "1"] [4 5 "1"] [5 1 "1"]
            [0 6 "1"] [6 7 "1"] [7 1 "1"] [4 8 "1"] [4 9 "1"] [6 10 "1"] [6 11 "1"]]}"#))]
#[case::dative_adduct(mol_dsl_concrete!(r#"{:atoms ["Si" "F" "Cl" "Br" "I" "N#h3"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :dative-bonds [{:donors [5] :acceptor 0 :attrs "1"}]}"#))]
#[case::sulfur_tetrafluoride(mol_dsl_concrete!(r#"{:atoms ["S#n" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#))]
#[case::xenon_tetrafluoride(mol_dsl_concrete!(r#"{:atoms ["Xe#n2" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#))]
fn test_stereo_adder_transform_identity(#[case] molecule: Molecule) {
    let transformer = StereoAdder::new(&StereoModel::default());
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, molecule);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![molecule.clone()]
    );
    assert_eq!(transformer.transform(molecule.clone()), Ok(molecule));
}

#[rstest]
#[case::tetrahedral_nitrogen_allowed(
    StereoKind::Tetrahedral,
    ElementScope::AllowList(vec![Element::N]),
    mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br" "P#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [4 5 "1"] [4 6 "1"] [4 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 [:lp 0]] :attrs "Th*"}]}"#),
)]
#[case::cis_trans_no_lone_pairs(
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl" "C#h" "N#n" "F" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [4 5 "2"] [4 6 "1"] [5 7 "1"]]}"#),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl" "C#h" "N#n" "F" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [4 5 "2"] [4 6 "1"] [5 7 "1"]]
        :stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct*"}]}"#),
)]
fn test_stereo_adder_transform_model(
    #[case] kind: StereoKind,
    #[case] lone_pair_scope: ElementScope,
    #[case] molecule: Molecule,
    #[case] expected: Molecule,
) {
    let mut model = StereoModel::default();
    model.kind_models[kind as usize] = Some(StereoKindModel {
        element_scope: ElementScope::Any,
        lone_pair_scope,
    });
    let transformer = StereoAdder::new(&model);
    let original = molecule.clone();
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(molecule, original);
    assert_eq!(transformer.transform(molecule), Ok(expected));
}

#[rstest]
#[case::prostereogenic(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "H" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#), StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Prostereogenic)]
#[case::nonstereogenic(mol_dsl_concrete!(r#"{:atoms ["C" "H" "H" "H" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#), StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Nonstereogenic)]
#[case::prostereogenic_bond(mol_dsl_concrete!(r#"{:atoms ["C" "C" "F" "F" "Br" "I"]
    :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]}"#), StereoSite::Bond(BondId(0)), StereogenicSiteKind::Prostereogenic)]
fn test_stereo_adder_transform_selection(
    #[case] molecule: Molecule,
    #[case] site: StereoSite,
    #[case] class: StereogenicSiteKind,
    #[values(false, true)] unrestricted: bool,
) {
    let transformer = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection: StereoSelection {
                stereogenic_site_kinds: (!unrestricted).then_some(BTreeSet::from([class])),
                ..AddStereoConfig::default().selection
            },
            ..Default::default()
        },
    );
    let mut editor = molecule.clone().edit();
    match site {
        StereoSite::Atom(atom) => {
            editor.add_stereo_atom(
                atom,
                &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            );
        }
        StereoSite::Bond(bond) => {
            editor.add_stereo_bond(
                bond,
                &[2, 3, 4, 5].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            );
        }
    }
    let expected = editor.finish().unwrap();
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(transformer.transform(molecule), Ok(expected.clone()));
    assert_eq!(transformer.transform(expected.clone()), Ok(expected));
}

#[rstest]
#[case::open(StereoCoset::Undetermined)]
#[case::first(StereoCoset::Lit(0))]
#[case::second(StereoCoset::Lit(1))]
#[case::finite(StereoCoset::lit_set([0, 1]))]
#[case::symbolic(StereoCoset::term(StereoTerm::var("configuration")))]
fn test_stereo_adder_transform_configuration_identity(#[case] coset: StereoCoset) {
    let mut molecule = mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#
    );
    molecule.atom_mut(AtomId(0)).attributes_mut().constraints =
        AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::Stereo).into();
    let mut editor = molecule.edit();
    editor.add_stereo_atom(
        AtomId(0),
        &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
        StereoAtomForm::new(StereoKind::Tetrahedral, coset),
    );
    let molecule = editor.finish().unwrap();
    let original = molecule.clone();
    let transformer = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection: StereoSelection {
                stereogenic_site_kinds: None,
                ..AddStereoConfig::default().selection
            },
            ..Default::default()
        },
    );
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, original);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![original.clone()]
    );
    assert_eq!(molecule, original);
    assert_eq!(transformer.transform(molecule), Ok(original.clone()));
    assert_eq!(transformer.transform(original.clone()), Ok(original));
}

#[rstest]
fn test_stereo_adder_transform_partial() {
    let mut molecule = mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I" "C"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#
    );
    let mut expected = mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I" "C"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]}"#
    );
    for input in [&mut molecule, &mut expected] {
        input.atom_mut(AtomId(5)).attributes_mut().element = ElementForm::Undetermined;
        input
            .atom_mut(AtomId(5))
            .attributes_mut()
            .implicit_hydrogens = NumForm::Undetermined;
        input.atom_mut(AtomId(5)).attributes_mut().lone_pairs = NumForm::Undetermined;
    }
    let original = molecule.clone();
    let transformer = StereoAdder::new(&StereoModel::default());
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(molecule, original);
    assert_eq!(transformer.transform(molecule), Ok(expected));
}

#[rstest]
#[case::invalid_atom(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#),
    StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(1))])), ..AddStereoConfig::default().selection },
    AddStereoError::Perception(StereoPerceiveError::InvalidSite { site: StereoSite::Atom(AtomId(1)) }))]
#[case::invalid_bond(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#),
    StereoSelection { sites: Some(BTreeSet::from([StereoSite::Bond(BondId(0))])), ..AddStereoConfig::default().selection },
    AddStereoError::Perception(StereoPerceiveError::InvalidSite { site: StereoSite::Bond(BondId(0)) }))]
#[case::unsupported(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#),
    StereoSelection { kinds: Some(BTreeSet::from([StereoKind::Axial])), ..AddStereoConfig::default().selection },
    AddStereoError::Perception(StereoPerceiveError::UnsupportedKind { kind: StereoKind::Axial }))]
#[case::atom_evidence(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I" "C#h2#T+" "F" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "1"] [5 7 "1"]]}"#),
    AddStereoConfig::default().selection,
    AddStereoError::Inconsistency(StereoInconsistency::TetrahedralStereoFailure { atom: AtomId(5) }))]
#[case::bond_evidence(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I" "C#h2" "C#h" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2#C+"] [6 7 "1"]]}"#),
    AddStereoConfig::default().selection,
    AddStereoError::Inconsistency(StereoInconsistency::CisTransStereoFailure { bond: BondId(4) }))]
#[case::atom_mismatch(mol_dsl_concrete!(r#"{:atoms ["C#T!" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]}"#),
    AddStereoConfig::default().selection,
    AddStereoError::Inconsistency(StereoInconsistency::TetrahedralStereoMismatch { atom: AtomId(0), stereo_atom: StereoAtomId(0) }))]
#[case::competing_kind(mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp0"}]}"#),
    AddStereoConfig::default().selection,
    AddStereoError::Inconsistency(StereoInconsistency::TetrahedralStereoMismatch { atom: AtomId(0), stereo_atom: StereoAtomId(0) }))]
#[case::bond_mismatch(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2#C!"] [0 2 "1"] [1 3 "1"]]
    :stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct1"}]}"#),
    AddStereoConfig::default().selection,
    AddStereoError::Inconsistency(StereoInconsistency::CisTransStereoMismatch { bond: BondId(0), stereo_bond: StereoBondId(0) }))]
fn test_stereo_adder_transform_error(
    #[case] molecule: Molecule,
    #[case] selection: StereoSelection,
    #[case] error: AddStereoError,
) {
    let transformer = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection,
            ..Default::default()
        },
    );
    let original = molecule.clone();
    let mut in_place = molecule.clone();
    assert_eq!(
        transformer.transform_into(&mut in_place),
        Err(error.clone())
    );
    assert_eq!(in_place, original);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        Vec::<Molecule>::new()
    );
    assert_eq!(molecule, original);
    assert_eq!(transformer.transform(molecule), Err(error));
}

#[rstest]
#[case::element(AtomFieldKind::Element)]
#[case::hydrogens(AtomFieldKind::ImplicitHydrogens)]
#[case::lone_pairs(AtomFieldKind::LonePairs)]
#[case::unpaired_electrons(AtomFieldKind::UnpairedElectrons)]
fn test_stereo_adder_transform_scope(#[case] field: AtomFieldKind) {
    let mut molecule = mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "1"] [5 7 "1"] [5 8 "1"] [5 9 "1"]]}"#
    );
    let mut atom = molecule.atom_mut(AtomId(5));
    let attributes = atom.attributes_mut();
    match field {
        AtomFieldKind::Element => attributes.element = ElementForm::Undetermined,
        AtomFieldKind::ImplicitHydrogens => attributes.implicit_hydrogens = NumForm::Undetermined,
        AtomFieldKind::LonePairs => attributes.lone_pairs = NumForm::Undetermined,
        AtomFieldKind::UnpairedElectrons => {
            attributes.unpaired_electrons.count = NumForm::Undetermined
        }
        _ => unreachable!(),
    }
    let original = molecule.clone();
    let error = AddStereoError::Perception(StereoPerceiveError::UnderdeterminedAtomField {
        atom: AtomId(5),
        attributes: Box::new(molecule.atom(AtomId(5)).attributes().clone()),
    });
    let unrestricted = StereoAdder::new(&StereoModel::default());
    let mut in_place = molecule.clone();
    assert_eq!(
        unrestricted.transform_into(&mut in_place),
        Err(error.clone())
    );
    assert_eq!(in_place, original);
    assert_eq!(
        unrestricted.transform_iter(&molecule).collect::<Vec<_>>(),
        Vec::<Molecule>::new()
    );
    assert_eq!(unrestricted.transform(molecule.clone()), Err(error.clone()));
    let classified = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection: StereoSelection {
                sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])),
                ..AddStereoConfig::default().selection
            },
            ..Default::default()
        },
    );
    assert_eq!(classified.transform(molecule.clone()), Err(error));
    let restricted = StereoAdder::with_config(
        &StereoModel::default(),
        AddStereoConfig {
            selection: StereoSelection {
                sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])),
                stereogenic_site_kinds: None,
                ..AddStereoConfig::default().selection
            },
            ..Default::default()
        },
    );
    let mut editor = molecule.clone().edit();
    editor.add_stereo_atom(
        AtomId(0),
        &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
        StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
    );
    let expected = editor.finish().unwrap();
    assert_eq!(restricted.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        restricted.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(molecule, original);
    assert_eq!(restricted.transform(molecule), Ok(expected));
}

#[rstest]
fn test_stereo_adder_transform_order(mut mixed_sites: Molecule) {
    mixed_sites.bond_mut(BondId(4)).attributes_mut().order = NumForm::Undetermined;
    let original = mixed_sites.clone();
    let error = AddStereoError::Perception(StereoPerceiveError::UnderdeterminedBondOrder {
        bond: BondId(4),
    });
    let transformer = StereoAdder::new(&StereoModel::default());
    let mut in_place = mixed_sites.clone();
    assert_eq!(
        transformer.transform_into(&mut in_place),
        Err(error.clone())
    );
    assert_eq!(in_place, original);
    assert_eq!(
        transformer.transform_iter(&mixed_sites).collect::<Vec<_>>(),
        Vec::<Molecule>::new()
    );
    assert_eq!(transformer.transform(mixed_sites.clone()), Err(error));
    assert_eq!(mixed_sites, original);
}

#[rstest]
fn test_stereo_adder_transform_iter(mixed_sites: Molecule) {
    let transformer = StereoAdder::new(&StereoModel::default());
    let original = mixed_sites.clone();
    let expected = mol_dsl_concrete!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]}"#
    );
    let mut first = transformer.transform_iter(&mixed_sites).next().unwrap();
    let second = transformer.transform_iter(&mixed_sites).collect::<Vec<_>>();
    first.atom_mut(AtomId(0)).attributes_mut().charge = NumForm::Lit(1);
    first
        .stereo_atom_mut(StereoAtomId(0))
        .attributes_mut()
        .configuration =
        StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, StereoCoset::Lit(1));
    let changed = mol_dsl_concrete!(
        r#"{:atoms ["C#c+" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]}"#
    );
    assert_eq!(first, changed);
    assert_eq!(second, vec![expected]);
    assert_eq!(mixed_sites, original);
}

#[rstest]
#[case::bromochloroethanol(r#"{
        :atoms ["C" "C#h3" "Br" "Cl" "O#h"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
    }"#, [2, 2, 0])]
#[case::bis_fluoroethyl_difluorohexane(r#"{
        :atoms ["C#h3" "C#h3" "C#h3" "C#h3" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"
                "F" "F" "F" "F"]
        :bonds [[8 9 "1"] [8 4 "1"] [8 5 "1"] [9 6 "1"] [9 7 "1"] [4 0 "1"] [5 1 "1"]
                [6 2 "1"] [7 3 "1"] [4 10 "1"] [5 11 "1"] [6 12 "1"] [7 13 "1"]]
        :stereo-atoms [{:site 4 :ligands [0 8 10 [:h 4]] :attrs "Th*"}
                       {:site 5 :ligands [1 8 11 [:h 5]] :attrs "Th*"}
                       {:site 6 :ligands [2 9 12 [:h 6]] :attrs "Th*"}
                       {:site 7 :ligands [3 9 13 [:h 7]] :attrs "Th*"}
                       {:site 8 :ligands [4 5 9 [:h 8]] :attrs "Th*"}
                       {:site 9 :ligands [6 7 8 [:h 9]] :attrs "Th*"}]
    }"#, [10, 6, 4])]
#[case::dimethylcyclopentane(r#"{
        :atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"] [0 5 "1"] [1 6 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 4 5 [:h 0]] :attrs "Th*"}
                       {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th*"}]
    }"#, [3, 2, 1])]
#[case::dimethylcyclohexane_1_2(r#"{
        :atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [1 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th*"}]
    }"#, [3, 2, 1])]
#[case::dimethylcyclohexane_1_3(r#"{
        :atoms ["C#h" "C#h2" "C#h" "C#h2" "C#h2" "C#h2" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [2 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 2 :ligands [1 3 7 [:h 2]] :attrs "Th*"}]
    }"#, [3, 2, 1])]
#[case::dimethylcyclohexane_1_4(r#"{
        :atoms ["C#h" "C#h2" "C#h2" "C#h" "C#h2" "C#h2" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [3 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 3 :ligands [2 4 7 [:h 3]] :attrs "Th*"}]
    }"#, [2, 0, 2])]
#[case::trimethylcyclohexane_1_2_3(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h3" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [1 7 "1"] [2 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th*"}
                       {:site 2 :ligands [1 3 8 [:h 2]] :attrs "Th*"}]
    }"#, [4, 2, 2])]
#[case::tetramethylcyclobutane(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h3" "C#h3" "C#h3" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]
                [0 4 "1"] [1 5 "1"] [2 6 "1"] [3 7 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 3 4 [:h 0]] :attrs "Th*"}
                       {:site 1 :ligands [0 2 5 [:h 1]] :attrs "Th*"}
                       {:site 2 :ligands [1 3 6 [:h 2]] :attrs "Th*"}
                       {:site 3 :ligands [0 2 7 [:h 3]] :attrs "Th*"}]
    }"#, [4, 0, 4])]
#[case::cyclohexanetriol(r#"{
        :atoms ["C#h" "C#h2" "C#h" "C#h2" "C#h" "C#h2" "O#h" "O#h" "O#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [2 7 "1"] [4 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 2 :ligands [1 3 7 [:h 2]] :attrs "Th*"}
                       {:site 4 :ligands [3 5 8 [:h 4]] :attrs "Th*"}]
    }"#, [2, 0, 2])]
#[case::butene(r#"{
        :atoms ["C#h3" "C#h" "C#h" "C#h3"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]
        :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct*"}]
    }"#, [2, 0, 2])]
#[case::bis_fluoroethyl_difluorohexene(r#"{
        :atoms ["C#h3" "C#h3" "C#h3" "C#h3" "C#h" "C#h" "C#h" "C#h" "C" "C"
                "F" "F" "F" "F"]
        :bonds [[8 9 "2"] [8 4 "1"] [8 5 "1"] [9 6 "1"] [9 7 "1"] [4 0 "1"] [5 1 "1"]
                [6 2 "1"] [7 3 "1"] [4 10 "1"] [5 11 "1"] [6 12 "1"] [7 13 "1"]]
        :stereo-atoms [{:site 4 :ligands [0 8 10 [:h 4]] :attrs "Th*"}
                       {:site 5 :ligands [1 8 11 [:h 5]] :attrs "Th*"}
                       {:site 6 :ligands [2 9 12 [:h 6]] :attrs "Th*"}
                       {:site 7 :ligands [3 9 13 [:h 7]] :attrs "Th*"}]
        :stereo-bonds [{:site 0 :ligands [4 5 6 7] :attrs "Ct*"}]
    }"#, [7, 4, 3])]
#[case::decalin(r#"{
        :atoms ["C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h" "C#h2" "C#h2" "C#h2" "C#h2"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 9 [:h 0]] :attrs "Th*"}
                       {:site 5 :ligands [0 4 6 [:h 5]] :attrs "Th*"}]
    }"#, [2, 0, 2])]
#[case::inositol(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "O#h" "O#h" "O#h" "O#h" "O#h" "O#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [0 6 "1"] [1 7 "1"] [2 8 "1"] [3 9 "1"] [4 10 "1"] [5 11 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th*"}
                       {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th*"}
                       {:site 2 :ligands [1 3 8 [:h 2]] :attrs "Th*"}
                       {:site 3 :ligands [2 4 9 [:h 3]] :attrs "Th*"}
                       {:site 4 :ligands [3 5 10 [:h 4]] :attrs "Th*"}
                       {:site 5 :ligands [0 4 11 [:h 5]] :attrs "Th*"}]
    }"#, [9, 2, 7])]
fn test_stereo_adder_transform_stereoisomers(#[case] dsl: &str, #[case] expected: [usize; 3]) {
    let template = mol_dsl_concrete!(dsl);
    let source = Molecule::from_entries(MoleculeEntries {
        atoms: template
            .atoms()
            .iter()
            .map(|atom| atom.attributes().clone())
            .collect(),
        bonds: template
            .bonds()
            .iter()
            .map(|bond| {
                let [a, b] = bond.atom_ids();
                (a, b, bond.attributes().clone())
            })
            .collect(),
        ..Default::default()
    });
    let model = StereoModel::default();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        let adder = StereoAdder::with_config(
            &model,
            AddStereoConfig {
                automorphism_algorithm,
                ..Default::default()
            },
        );
        let added = adder.transform(source.clone()).unwrap();
        let sites = added
            .stereo_atoms()
            .iter()
            .map(|stereo| StereoSite::Atom(stereo.site_id()))
            .chain(
                added
                    .stereo_bonds()
                    .iter()
                    .map(|stereo| StereoSite::Bond(stereo.site_id())),
            )
            .collect();
        let context = CanonicalizeContext {
            automorphism_algorithm,
        };
        let mut distinct = Vec::new();
        let enumerator = StereoEnumerator::with_config(
            &model,
            EnumerateStereoConfig {
                automorphism_algorithm,
                ..Default::default()
            },
            sites,
        );
        for molecule in enumerator.transform_iter(&added) {
            assert_eq!(adder.transform(molecule.clone()).unwrap(), molecule);
            let canonical = molecule.canonicalize(&context).unwrap();
            if !distinct.contains(&canonical) {
                distinct.push(canonical);
            }
        }
        let chiral = distinct
            .iter()
            .filter(|molecule| {
                molecule
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        ..Default::default()
                    })
                    .is_chiral()
            })
            .count();
        assert_eq!([distinct.len(), chiral, distinct.len() - chiral], expected);
        assert_eq!(adder.transform(added.clone()).unwrap(), added);
    }
}
