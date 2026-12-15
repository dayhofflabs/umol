use std::collections::BTreeSet;

use rstest::{fixture, rstest};
use strum::VariantArray;
use umol_chem::element::Element;
use umol_graph_core::AutomorphismAlgorithm;
use umol_graph_ir::ir::{
    AtomConstraintForm, AtomFieldKind, AtomForm, AtomId, BondConstraintForm, BondForm, BondId,
    CisTransStereoForm, ElementForm, GraphSymmetryConfig, Molecule, MoleculeEntries, NumForm,
    RingConfig, StereoAtomForm, StereoAtomId, StereoBondForm, StereoBondId,
    StereoConfigurationForm, StereoCoset, StereoKind, StereoLigand, StereoLigandKind, StereoTerm,
    StereogenicSiteKind, TetrahedralStereoForm,
};
use umol_graph_ir::mol_dsl_concrete;

use super::StereoPerceiveError;
use crate::ops::model::{ElementScope, StereoKindModel, StereoModel};
use crate::ops::stereo::{
    StereoDerivation, StereoInconsistency, StereoPerceiver, StereoSelection, StereoSite,
};

#[fixture]
fn mixed_sites() -> Molecule {
    mol_dsl_concrete!(
        r#"{:atoms ["C" "H" "H" "F" "Cl" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]}"#
    )
}

#[rstest]
#[case::tetrahedral(
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::implicit_hydrogen(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
    ]),
)]
#[case::plumbane(
    mol_dsl_concrete!(r#"{:atoms ["Pb" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::borate(
    mol_dsl_concrete!(r#"{:atoms ["B#c-" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::ammonium(
    mol_dsl_concrete!(r#"{:atoms ["N#c+" "F" "Cl" "Br" "I"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::amine_oxide(
    mol_dsl_concrete!(r#"{:atoms ["N" "O#n2" "F" "Cl" "Br"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::phosphine(
    mol_dsl_concrete!(r#"{:atoms ["P#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::phosphine_oxide(
    mol_dsl_concrete!(r#"{:atoms ["P" "O#n2" "F" "Cl" "Br"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::phosphonium(
    mol_dsl_concrete!(r#"{:atoms ["P#c+" "F" "Cl" "Br" "I"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::arsine_hydrogen(
    mol_dsl_concrete!(r#"{:atoms ["As#h#n" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::stibine(
    mol_dsl_concrete!(r#"{:atoms ["Sb#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::bismuthine(
    mol_dsl_concrete!(r#"{:atoms ["Bi#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::sulfoxide(
    mol_dsl_concrete!(r#"{:atoms ["S#n" "O#n2" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [3 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::sulfonium(
    mol_dsl_concrete!(r#"{:atoms ["S#c+#n" "C#h3" "C#h2" "C#h3" "C#h2" "C#h2" "C#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"] [0 4 "1"] [4 5 "1"] [5 6 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::protonated_sulfonium(
    mol_dsl_concrete!(r#"{:atoms ["S#c+#h#n" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::sulfoximine(
    mol_dsl_concrete!(r#"{:atoms ["S" "O#n2" "N#h#n" "F" "Cl"]
        :bonds [[0 1 "2"] [0 2 "2"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::thiazyl_trihalide(
    mol_dsl_concrete!(r#"{:atoms ["S" "N#n" "F" "Cl" "Br"]
        :bonds [[0 1 "3"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::selenonium(
    mol_dsl_concrete!(r#"{:atoms ["Se#c+#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::telluronium(
    mol_dsl_concrete!(r#"{:atoms ["Te#c+#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::undetermined_charge(
    mol_dsl_concrete!(r#"{:atoms ["C#c*" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::undetermined_bond_order(
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "*"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::amine(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::secondary_amine(
    mol_dsl_concrete!(r#"{:atoms ["N#h#n" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::peptide_amide(
    mol_dsl_concrete!(r#"{:atoms ["O#n2" "C" "C#h3" "N#h#n" "C#h3"]
        :bonds [[0 1 "2"] [1 2 "1"] [1 3 "1"] [3 4 "1"]]}"#),
    StereoSite::Atom(AtomId(3)), None,
)]
#[case::aziridine(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "C#h2" "C#h2" "F"]
        :bonds [[0 1 "1"] [0 2 "1"] [1 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::bridgehead_nitrogen(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 7 "1"] [0 3 "1"] [3 4 "1"] [4 7 "1"]
                [0 5 "1"] [5 6 "1"] [6 7 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::dative_adduct(
    mol_dsl_concrete!(r#"{:atoms ["Si" "F" "Cl" "Br" "I" "N#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :dative-bonds [{:donors [5] :acceptor 0 :attrs "1"}]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::sulfur_tetrafluoride(
    mol_dsl_concrete!(r#"{:atoms ["S#n" "F" "F" "F" "F"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::xenon_tetrafluoride(
    mol_dsl_concrete!(r#"{:atoms ["Xe#n2" "F" "F" "F" "F"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::radical(
    mol_dsl_concrete!(r#"{:atoms ["C#h#u1" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::implicit_hydrogens(
    mol_dsl_concrete!(r#"{:atoms ["C#h2" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::lone_pairs(
    mol_dsl_concrete!(r#"{:atoms ["S#n2" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::carbonyl(
    mol_dsl_concrete!(r#"{:atoms ["C" "O#n2" "F" "Cl"] :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)), None,
)]
#[case::cis_trans(
    mol_dsl_concrete!(r#"{:atoms ["C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
    ]),
)]
#[case::oxime(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "O#h#n2"] :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)), Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
    ]),
)]
#[case::imine(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
    ]),
)]
#[case::azo(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "N#n" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [3 4 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
    ]),
)]
#[case::sulfine(
    mol_dsl_concrete!(r#"{:atoms ["C" "S#n" "F" "Cl" "O#n2"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "2"]]}"#),
    StereoSite::Bond(BondId(0)),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
    ]),
)]
#[case::ketone(
    mol_dsl_concrete!(r#"{:atoms ["C" "O#n2" "F" "Cl"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)), None,
)]
#[case::allene(
    mol_dsl_concrete!(r#"{:atoms ["C" "C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2"] [1 2 "2"] [0 3 "1"] [0 4 "1"] [2 5 "1"] [2 6 "1"]]}"#),
    StereoSite::Bond(BondId(0)), None,
)]
#[case::ketene(
    mol_dsl_concrete!(r#"{:atoms ["C" "C" "O#n2" "F" "Cl"]
        :bonds [[0 1 "2"] [1 2 "2"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Bond(BondId(0)), None,
)]
fn test_stereo_perceiver_recognize(
    #[case] molecule: Molecule,
    #[case] site: StereoSite,
    #[case] ligands: Option<Vec<StereoLigand>>,
) {
    let original = molecule.clone();
    let selection = StereoSelection {
        sites: Some(BTreeSet::from([site])),
        ..Default::default()
    };
    let mut expected = StereoDerivation::default();
    if let Some(ligands) = ligands {
        match site {
            StereoSite::Atom(atom) => expected.stereo_atoms.push((
                atom,
                ligands,
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            )),
            StereoSite::Bond(bond) => expected.stereo_bonds.push((
                bond,
                ligands,
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            )),
        }
    }
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default())
                .recognize(
                    &molecule,
                    &selection,
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&expected)
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::unrestricted(StereoSelection::default(), vec![StereoSite::Atom(AtomId(0)), StereoSite::Bond(BondId(4))])]
#[case::site(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Bond(BondId(4))])), ..Default::default() }, vec![StereoSite::Bond(BondId(4))])]
#[case::tetrahedral(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::Tetrahedral])), ..Default::default() }, vec![StereoSite::Atom(AtomId(0))])]
#[case::cis_trans(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::CisTrans])), ..Default::default() }, vec![StereoSite::Bond(BondId(4))])]
#[case::stereogenic(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::from([StereogenicSiteKind::Constitutional])), ..Default::default() }, vec![StereoSite::Bond(BondId(4))])]
#[case::prostereogenic(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::from([StereogenicSiteKind::Prostereogenic])), ..Default::default() }, vec![StereoSite::Atom(AtomId(0))])]
#[case::nonstereogenic(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::from([StereogenicSiteKind::Nonstereogenic])), ..Default::default() }, vec![])]
#[case::intersection(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])), kinds: Some(BTreeSet::from([StereoKind::CisTrans])), ..Default::default() }, vec![])]
#[case::empty_sites(StereoSelection { sites: Some(BTreeSet::new()), ..Default::default() }, vec![])]
#[case::empty_kinds(StereoSelection { kinds: Some(BTreeSet::new()), ..Default::default() }, vec![])]
#[case::empty_classes(StereoSelection { stereogenic_site_kinds: Some(BTreeSet::new()), ..Default::default() }, vec![])]
fn test_stereo_perceiver_recognize_selection(
    mixed_sites: Molecule,
    #[case] selection: StereoSelection,
    #[case] sites: Vec<StereoSite>,
) {
    let original = mixed_sites.clone();
    let mut expected = StereoDerivation::default();
    for site in sites {
        match site {
            StereoSite::Atom(atom) => expected.stereo_atoms.push((
                atom,
                (1..=4)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            )),
            StereoSite::Bond(bond) => expected.stereo_bonds.push((
                bond,
                vec![
                    StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            )),
        }
    }
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default())
                .recognize(
                    &mixed_sites,
                    &selection,
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&expected)
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
#[case::tetrahedral(StereoSite::Atom(AtomId(0)))]
#[case::cis_trans(StereoSite::Bond(BondId(4)))]
fn test_stereo_perceiver_recognize_evidence(mut mixed_sites: Molecule, #[case] site: StereoSite) {
    let mut expected = StereoDerivation::default();
    match site {
        StereoSite::Atom(atom) => {
            mixed_sites.atom_mut(atom).attributes_mut().constraints =
                AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::Stereo).into();
            expected.stereo_atoms.push((
                atom,
                (1..=4)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            ));
        }
        StereoSite::Bond(bond) => {
            mixed_sites.bond_mut(bond).attributes_mut().constraints =
                BondConstraintForm::cis_trans_stereo(CisTransStereoForm::Stereo).into();
            expected.stereo_bonds.push((
                bond,
                vec![
                    StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            ));
        }
    }
    let original = mixed_sites.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default())
                .recognize(
                    &mixed_sites,
                    &StereoSelection {
                        sites: Some(BTreeSet::from([site])),
                        ..Default::default()
                    },
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&expected)
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
#[case::amine(
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ],
)]
#[case::aziridine(
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "C#h2" "C#h2" "F"]
        :bonds [[0 1 "1"] [0 2 "1"] [1 2 "1"] [0 3 "1"]]}"#),
    vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ],
)]
#[case::bridgehead_nitrogen(
    mol_dsl_concrete!(r#"{:atoms ["N#n#T+" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 7 "1"] [0 3 "1"] [3 4 "1"] [4 7 "1"]
                [0 5 "1"] [5 6 "1"] [6 7 "1"]]}"#),
    vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ],
)]
#[case::dative_adduct(
    mol_dsl_concrete!(r#"{:atoms ["Si#T+" "F" "Cl" "Br" "I" "N#h3"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :dative-bonds [{:donors [5] :acceptor 0 :attrs "1"}]}"#),
    vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ],
)]
fn test_stereo_perceiver_recognize_assertion(
    #[case] molecule: Molecule,
    #[case] ligands: Vec<StereoLigand>,
) {
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).recognize(
                &molecule,
                &StereoSelection {
                    sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])),
                    ..Default::default()
                },
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Ok(StereoDerivation {
                stereo_atoms: vec![(
                    AtomId(0),
                    ligands.clone(),
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined)
                )],
                ..Default::default()
            })
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::negative_atom(mol_dsl_concrete!(r#"{:atoms ["C#T!" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#))]
#[case::negative_bond(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2#C!"] [0 2 "1"] [1 3 "1"]]}"#))]
#[case::existing_atom(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [2 1 3 4] :attrs "Th1"}]}"#))]
#[case::existing_bond(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]
    :stereo-bonds [{:site 0 :ligands [[:h 0] 2 3 [:h 1]] :attrs "Ct1"}]}"#))]
fn test_stereo_perceiver_recognize_identity(#[case] molecule: Molecule) {
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).recognize(
                &molecule,
                &StereoSelection::default(),
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Ok(StereoDerivation::default())
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::atom(mol_dsl_concrete!(r#"{:atoms ["C#T!" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]}"#),
    StereoInconsistency::TetrahedralStereoMismatch { atom: AtomId(0), stereo_atom: StereoAtomId(0) })]
#[case::competing_kind(mol_dsl_concrete!(r#"{:atoms ["C#T+" "F" "Cl" "Br" "I"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp0"}]}"#),
    StereoInconsistency::TetrahedralStereoMismatch { atom: AtomId(0), stereo_atom: StereoAtomId(0) })]
#[case::bond(mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
    :bonds [[0 1 "2#C!"] [0 2 "1"] [1 3 "1"]]
    :stereo-bonds [{:site 0 :ligands [2 [:h 0] 3 [:h 1]] :attrs "Ct1"}]}"#),
    StereoInconsistency::CisTransStereoMismatch { bond: BondId(0), stereo_bond: StereoBondId(0) })]
#[case::atom_frame(mol_dsl_concrete!(r#"{:atoms ["C#h2#T+" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
    StereoInconsistency::TetrahedralStereoFailure { atom: AtomId(0) })]
#[case::bond_frame(mol_dsl_concrete!(r#"{:atoms ["C#h2" "C#h" "Cl"] :bonds [[0 1 "2#C+"] [1 2 "1"]]}"#),
    StereoInconsistency::CisTransStereoFailure { bond: BondId(0) })]
fn test_stereo_perceiver_recognize_inconsistency(
    #[case] molecule: Molecule,
    #[case] inconsistency: StereoInconsistency,
) {
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).recognize(
                &molecule,
                &StereoSelection::default(),
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Ok(StereoDerivation {
                inconsistencies: vec![inconsistency],
                ..Default::default()
            })
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::four(4, 8, false)]
#[case::six(6, 8, false)]
#[case::eight(8, 8, true)]
#[case::eight_below(8, 7, true)]
#[case::eight_above(8, 9, false)]
#[case::twelve(12, 8, true)]
#[case::unrestricted(6, 0, true)]
#[case::long_ring(24, 25, false)]
#[case::long_ring_boundary(24, 24, true)]
fn test_stereo_perceiver_recognize_ring(
    #[case] size: u32,
    #[case] minimum: u32,
    #[case] eligible: bool,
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
                (
                    AtomId(id),
                    AtomId((id + 1) % size),
                    if id == 0 {
                        let form = BondForm::from_order(2).into_concrete();
                        if asserted {
                            form.with_constraint(BondConstraintForm::cis_trans_stereo(
                                CisTransStereoForm::Stereo,
                            ))
                        } else {
                            form
                        }
                    } else {
                        BondForm::from_order(1).into_concrete()
                    },
                )
            })
            .collect(),
        ..Default::default()
    });
    let model = StereoModel {
        stereo_bond_min_ring_size: minimum,
        ..Default::default()
    };
    let expected = StereoDerivation {
        stereo_bonds: if eligible {
            vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(size - 1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            )]
        } else {
            vec![]
        },
        ..Default::default()
    };
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&model)
                .recognize(
                    &molecule,
                    &StereoSelection {
                        sites: Some(BTreeSet::from([StereoSite::Bond(BondId(0))])),
                        ..Default::default()
                    },
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&expected)
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::disabled(None)]
#[case::excluded(Some(StereoKindModel {
    element_scope: ElementScope::AllowList(vec![Element::N]),
    lone_pair_scope: ElementScope::Any,
}))]
fn test_stereo_perceiver_recognize_model(
    mixed_sites: Molecule,
    #[case] kind_model: Option<StereoKindModel>,
    #[values(StereoKind::Tetrahedral, StereoKind::CisTrans)] kind: StereoKind,
) {
    let mut model = StereoModel::default();
    model.kind_models[kind as usize] = kind_model;
    let selection = StereoSelection {
        kinds: Some(BTreeSet::from([kind])),
        ..Default::default()
    };
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&model).recognize(
                &mixed_sites,
                &selection,
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Ok(StereoDerivation::default())
        );
    }
}

#[rstest]
#[case::tetrahedral_nitrogen_allowed(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    StereoKind::Tetrahedral,
    ElementScope::AllowList(vec![Element::N]),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
    ]),
)]
#[case::tetrahedral_phosphine_excluded(
    mol_dsl_concrete!(r#"{:atoms ["P#n" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    StereoKind::Tetrahedral,
    ElementScope::AllowList(vec![]),
    None,
)]
#[case::tetrahedral_bonded_unaffected(
    mol_dsl_concrete!(r#"{:atoms ["N#c+" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}"#),
    StereoSite::Atom(AtomId(0)),
    StereoKind::Tetrahedral,
    ElementScope::AllowList(vec![]),
    Some(vec![
        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
    ]),
)]
#[case::cis_trans_alkene_unaffected(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
    ]),
)]
#[case::cis_trans_imine_excluded(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    None,
)]
#[case::cis_trans_oxime_excluded(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "O#h#n2"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    None,
)]
#[case::cis_trans_azo_excluded(
    mol_dsl_concrete!(r#"{:atoms ["N#n" "N#n" "C#h3" "C#h2" "C#h3"]
        :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"] [3 4 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    None,
)]
#[case::cis_trans_sulfine_excluded(
    mol_dsl_concrete!(r#"{:atoms ["C" "S#n" "F" "Cl" "O#n2"]
        :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "2"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    None,
)]
#[case::cis_trans_imine_asserted(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "N#n" "F" "C#h3"]
        :bonds [[0 1 "2#C+"] [0 2 "1"] [1 3 "1"]]}"#),
    StereoSite::Bond(BondId(0)),
    StereoKind::CisTrans,
    ElementScope::AllowList(vec![]),
    Some(vec![
        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
    ]),
)]
fn test_stereo_perceiver_recognize_lone_pair_scope(
    #[case] molecule: Molecule,
    #[case] site: StereoSite,
    #[case] kind: StereoKind,
    #[case] lone_pair_scope: ElementScope,
    #[case] ligands: Option<Vec<StereoLigand>>,
) {
    let mut model = StereoModel::default();
    model.kind_models[kind as usize] = Some(StereoKindModel {
        element_scope: ElementScope::Any,
        lone_pair_scope,
    });
    let mut expected = StereoDerivation::default();
    if let Some(ligands) = ligands {
        match site {
            StereoSite::Atom(atom) => expected.stereo_atoms.push((
                atom,
                ligands,
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            )),
            StereoSite::Bond(bond) => expected.stereo_bonds.push((
                bond,
                ligands,
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            )),
        }
    }
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&model)
                .recognize(
                    &molecule,
                    &StereoSelection {
                        sites: Some(BTreeSet::from([site])),
                        ..Default::default()
                    },
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&expected)
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::invalid_atom(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(9))])), ..Default::default() },
    StereoPerceiveError::InvalidSite { site: StereoSite::Atom(AtomId(9)) })]
#[case::invalid_bond(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Bond(BondId(7))])), ..Default::default() },
    StereoPerceiveError::InvalidSite { site: StereoSite::Bond(BondId(7)) })]
#[case::invalid_empty(StereoSelection { sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(9))])), kinds: Some(BTreeSet::new()), ..Default::default() },
    StereoPerceiveError::InvalidSite { site: StereoSite::Atom(AtomId(9)) })]
#[case::axial(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::Axial])), ..Default::default() },
    StereoPerceiveError::UnsupportedKind { kind: StereoKind::Axial })]
#[case::square_planar(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::SquarePlanar])), ..Default::default() },
    StereoPerceiveError::UnsupportedKind { kind: StereoKind::SquarePlanar })]
#[case::trigonal_bipyramidal(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::TrigonalBipyramidal])), ..Default::default() },
    StereoPerceiveError::UnsupportedKind { kind: StereoKind::TrigonalBipyramidal })]
#[case::octahedral(StereoSelection { kinds: Some(BTreeSet::from([StereoKind::Octahedral])), ..Default::default() },
    StereoPerceiveError::UnsupportedKind { kind: StereoKind::Octahedral })]
fn test_stereo_perceiver_recognize_error(
    mixed_sites: Molecule,
    #[case] selection: StereoSelection,
    #[case] error: StereoPerceiveError,
) {
    let original = mixed_sites.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default())
                .recognize(
                    &mixed_sites,
                    &selection,
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Err(&error)
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
#[case::element(AtomFieldKind::Element)]
#[case::hydrogens(AtomFieldKind::ImplicitHydrogens)]
#[case::lone_pairs(AtomFieldKind::LonePairs)]
#[case::unpaired_electrons(AtomFieldKind::UnpairedElectrons)]
fn test_stereo_perceiver_recognize_partial(
    mut mixed_sites: Molecule,
    #[case] field: AtomFieldKind,
    #[values(
        (AtomId(0), StereoSite::Atom(AtomId(0)), StereoSite::Bond(BondId(4))),
        (AtomId(5), StereoSite::Bond(BondId(4)), StereoSite::Atom(AtomId(0))),
    )]
    target: (AtomId, StereoSite, StereoSite),
) {
    let (atom_id, failing_site, unaffected_site) = target;
    let mut atom = mixed_sites.atom_mut(atom_id);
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
    let perceiver = StereoPerceiver::new(&StereoModel::default());
    let original = mixed_sites.clone();
    let unaffected_expected = match unaffected_site {
        StereoSite::Atom(atom) => StereoDerivation {
            stereo_atoms: vec![(
                atom,
                (1..=4)
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined),
            )],
            ..Default::default()
        },
        StereoSite::Bond(bond) => StereoDerivation {
            stereo_bonds: vec![(
                bond,
                vec![
                    StereoLigand::new(AtomId(7), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(5), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(8), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(6), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Undetermined),
            )],
            ..Default::default()
        },
    };
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            perceiver.recognize(
                &mixed_sites,
                &StereoSelection {
                    sites: Some(BTreeSet::from([failing_site])),
                    ..Default::default()
                },
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Err(StereoPerceiveError::UnderdeterminedAtomField {
                atom: atom_id,
                attributes: Box::new(mixed_sites.atom(atom_id).attributes().clone()),
            })
        );
        assert_eq!(
            perceiver
                .recognize(
                    &mixed_sites,
                    &StereoSelection {
                        sites: Some(BTreeSet::from([unaffected_site])),
                        ..Default::default()
                    },
                    automorphism_algorithm,
                    RingConfig::default(),
                    16
                )
                .as_ref(),
            Ok(&unaffected_expected)
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
#[case::bond(4, StereoSite::Bond(BondId(4)))]
fn test_stereo_perceiver_recognize_bond_order(
    mut mixed_sites: Molecule,
    #[case] bond: u32,
    #[case] site: StereoSite,
) {
    mixed_sites.bond_mut(BondId(bond)).attributes_mut().order = NumForm::Undetermined;
    let original = mixed_sites.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).recognize(
                &mixed_sites,
                &StereoSelection {
                    sites: Some(BTreeSet::from([site])),
                    ..Default::default()
                },
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Err(StereoPerceiveError::UnderdeterminedBondOrder { bond: BondId(bond) })
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
#[case::square_planar(StereoKind::SquarePlanar)]
fn test_stereo_perceiver_recognize_unsupported(mixed_sites: Molecule, #[case] kind: StereoKind) {
    let mut model = StereoModel::default();
    model.kind_models[kind as usize] = Some(StereoKindModel {
        element_scope: ElementScope::Any,
        lone_pair_scope: ElementScope::Any,
    });
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&model).recognize(
                &mixed_sites,
                &StereoSelection::default(),
                automorphism_algorithm,
                RingConfig::default(),
                16
            ),
            Err(StereoPerceiveError::UnsupportedKind { kind })
        );
    }
}

#[rstest]
fn test_stereo_perceiver_recognize_context() {
    let molecule = mol_dsl_concrete!(
        r#"{:atoms ["C#h" "C#h2" "C#h" "C#h2" "Cl" "Cl"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "1"] [2 5 "1"]]}"#
    );
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        let result = StereoPerceiver::new(&StereoModel::default())
            .recognize(
                &molecule,
                &StereoSelection {
                    sites: Some(BTreeSet::from([StereoSite::Atom(AtomId(0))])),
                    stereogenic_site_kinds: Some(BTreeSet::from([
                        StereogenicSiteKind::Configurational,
                    ])),
                    ..Default::default()
                },
                automorphism_algorithm,
                RingConfig::default(),
                4096,
            )
            .unwrap();
        assert_eq!(
            result,
            StereoDerivation {
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Undetermined)
                )],
                ..Default::default()
            }
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::atom(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Constitutional)]
#[case::bond(StereoSite::Bond(BondId(4)), StereogenicSiteKind::Constitutional)]
fn test_stereo_perceiver_classify(
    #[case] site: StereoSite,
    #[case] expected: StereogenicSiteKind,
    #[values(StereoCoset::Undetermined, StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::lit_set([0, 1]))]
    coset: StereoCoset,
) {
    let mut molecule = mol_dsl_concrete!(
        r#"{
        :atoms ["C" "F" "Cl" "Br" "I" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct0"}]
    }"#
    );
    match site {
        StereoSite::Atom(_) => {
            molecule
                .stereo_atom_mut(StereoAtomId(0))
                .attributes_mut()
                .configuration = StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, coset)
        }
        StereoSite::Bond(_) => {
            molecule
                .stereo_bond_mut(StereoBondId(0))
                .attributes_mut()
                .configuration = StereoConfigurationForm::Kinded(StereoKind::CisTrans, coset)
        }
    }
    let original = molecule.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).classify(
                &molecule,
                &[site],
                &molecule
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials: 16,
                        ..Default::default()
                    })
                    .into_graph_symmetry()
            ),
            Ok(vec![(site, expected)])
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::invalid_atom(Molecule::default(), StereoSite::Atom(AtomId(0)),
    StereoPerceiveError::InvalidSite { site: StereoSite::Atom(AtomId(0)) })]
#[case::invalid_bond(Molecule::default(), StereoSite::Bond(BondId(0)),
    StereoPerceiveError::InvalidSite { site: StereoSite::Bond(BondId(0)) })]
#[case::absent_entity(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#), StereoSite::Atom(AtomId(0)),
    StereoPerceiveError::MissingStereoEntity { site: StereoSite::Atom(AtomId(0)) })]
#[case::unknown_kind(
    mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "*"}]}"#),
    StereoSite::Atom(AtomId(0)),
    StereoPerceiveError::UnsupportedConfiguration { site: StereoSite::Atom(AtomId(0)) },
)]
fn test_stereo_perceiver_classify_error(
    #[case] molecule: Molecule,
    #[case] site: StereoSite,
    #[case] expected: StereoPerceiveError,
) {
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default())
                .classify(
                    &molecule,
                    &[site],
                    &molecule
                        .graph_symmetry(&GraphSymmetryConfig {
                            automorphism_algorithm,
                            max_classification_trials: 16,
                            ..Default::default()
                        })
                        .into_graph_symmetry()
                )
                .as_ref(),
            Err(&expected)
        );
    }
}

#[rstest]
#[case::atom(mol_dsl_concrete!(r#"{:atoms ["C#h" "F" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3] :attrs "Th0"}]}"#), StereoSite::Atom(AtomId(0)),
    StereoInconsistency::StereoAtomFailure { stereo_atom: StereoAtomId(0) })]
#[case::five_ligands(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "Br" "I" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [0 5 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4 5] :attrs "Th0"}]}"#), StereoSite::Atom(AtomId(0)),
    StereoInconsistency::StereoAtomFailure { stereo_atom: StereoAtomId(0) })]
fn test_stereo_perceiver_classify_frame(
    #[case] molecule: Molecule,
    #[case] site: StereoSite,
    #[case] inconsistency: StereoInconsistency,
) {
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).classify(
                &molecule,
                &[site],
                &molecule
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials: 16,
                        ..Default::default()
                    })
                    .into_graph_symmetry()
            ),
            Err(StereoPerceiveError::Inconsistency(inconsistency))
        );
    }
}

#[rstest]
#[case::distinct(mol_dsl_concrete!(r#"{:atoms ["N#n" "F" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 [:lp 0]] :attrs "Th0"}]}"#), StereogenicSiteKind::Constitutional)]
#[case::equivalent_hydrogens(mol_dsl_concrete!(r#"{:atoms ["C" "F" "Cl" "H" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#), StereogenicSiteKind::Prostereogenic)]
#[case::nonstereogenic(mol_dsl_concrete!(r#"{:atoms ["C" "H" "H" "H" "H"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#), StereogenicSiteKind::Nonstereogenic)]
fn test_stereo_perceiver_classify_model(
    #[case] mut molecule: Molecule,
    #[case] expected: StereogenicSiteKind,
    #[values(StereoCoset::Undetermined, StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::lit_set([0, 1]))]
    coset: StereoCoset,
) {
    molecule
        .stereo_atom_mut(StereoAtomId(0))
        .attributes_mut()
        .configuration = StereoConfigurationForm::Kinded(StereoKind::Tetrahedral, coset);
    let original = molecule.clone();
    let model = StereoModel {
        kind_models: [None, None, None, None, None, None],
        ..Default::default()
    };
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&model).classify(
                &molecule,
                &[StereoSite::Atom(AtomId(0))],
                &molecule
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials: 16,
                        ..Default::default()
                    })
                    .into_graph_symmetry()
            ),
            Ok(vec![(StereoSite::Atom(AtomId(0)), expected)])
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
#[case::unknown_kind(StereoConfigurationForm::Undetermined, Err(StereoPerceiveError::UnsupportedConfiguration { site: StereoSite::Atom(AtomId(0)) }))]
#[case::symbolic(StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::term(StereoTerm::var("a"))), Ok(vec![(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Prostereogenic)]))]
#[case::empty(StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::lit_set([])), Ok(vec![(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Prostereogenic)]))]
#[case::invalid_coset(StereoConfigurationForm::kinded(StereoKind::Tetrahedral, 2_u32), Ok(vec![(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Constitutional)]))]
#[case::invalid_set(StereoConfigurationForm::kinded(StereoKind::Tetrahedral, StereoCoset::lit_set([0, 2])), Ok(vec![(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Constitutional)]))]
#[case::geometry(StereoConfigurationForm::kinded(StereoKind::SquarePlanar, StereoCoset::Undetermined), Ok(vec![(StereoSite::Atom(AtomId(0)), StereogenicSiteKind::Configurational)]))]
fn test_stereo_perceiver_classify_configuration(
    mut mixed_sites: Molecule,
    #[case] configuration: StereoConfigurationForm,
    #[case] expected: Result<Vec<(StereoSite, StereogenicSiteKind)>, StereoPerceiveError>,
) {
    let mut editor = mixed_sites.edit();
    editor.add_stereo_atom(
        AtomId(0),
        &[1, 2, 3, 4].map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)),
        StereoAtomForm::default(),
    );
    mixed_sites = editor.finish().unwrap();
    mixed_sites
        .stereo_atom_mut(StereoAtomId(0))
        .attributes_mut()
        .configuration = configuration;
    let original = mixed_sites.clone();
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).classify(
                &mixed_sites,
                &[StereoSite::Atom(AtomId(0))],
                &mixed_sites
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials: 16,
                        ..Default::default()
                    })
                    .into_graph_symmetry()
            ),
            expected
        );
        assert_eq!(mixed_sites, original);
    }
}

#[rstest]
fn test_stereo_perceiver_classify_empty(mixed_sites: Molecule) {
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).classify(
                &mixed_sites,
                &[],
                &mixed_sites
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials: 16,
                        ..Default::default()
                    })
                    .into_graph_symmetry()
            ),
            Ok(Vec::new())
        );
    }
}

#[rstest]
#[case::tetrahedral(
    r#"{:atoms ["C" "H" "F" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
    StereogenicSiteKind::Constitutional
)]
#[case::square_planar(
    r#"{:atoms ["Pt#c-2" "N#c+#h3" "N#c+#h3" "Cl" "Cl"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Sp0"}]}"#,
    StereogenicSiteKind::Configurational
)]
#[case::axial(
    r#"{:atoms ["C" "H" "F" "Cl" "Br"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Ax0"}]}"#,
    StereogenicSiteKind::Constitutional
)]
#[case::trigonal_bipyramidal(
    r#"{:atoms ["P" "Cl" "F" "F" "F" "F"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [0 5 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4 5] :attrs "Tb0"}]}"#,
    StereogenicSiteKind::Configurational
)]
#[case::octahedral(
    r#"{:atoms ["Co" "H" "F" "Cl" "Br" "I" "N#h3"]
    :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [0 5 "1"] [0 6 "1"]]
    :stereo-atoms [{:site 0 :ligands [1 2 3 4 5 6] :attrs "Oh0"}]}"#,
    StereogenicSiteKind::Constitutional
)]
fn test_stereo_perceiver_classify_readings(
    #[case] dsl: &str,
    #[case] expected: StereogenicSiteKind,
    #[values(false, true)] symbolic: bool,
) {
    let mut molecule = mol_dsl_concrete!(dsl);
    let kind = molecule.stereo_atom(StereoAtomId(0)).kind();
    if symbolic {
        molecule
            .stereo_atom_mut(StereoAtomId(0))
            .attributes_mut()
            .configuration =
            StereoConfigurationForm::kinded(kind, StereoCoset::term(StereoTerm::var("a")));
    }
    let original = molecule.clone();
    let mut model = StereoModel {
        kind_models: [None, None, None, None, None, None],
        ..Default::default()
    };
    model.kind_models[kind as usize] = Some(StereoKindModel {
        element_scope: ElementScope::Any,
        lone_pair_scope: ElementScope::Any,
    });
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        let symmetry = molecule
            .graph_symmetry(&GraphSymmetryConfig {
                automorphism_algorithm,
                ..Default::default()
            })
            .into_graph_symmetry();
        assert_eq!(
            StereoPerceiver::new(&model).classify(
                &molecule,
                &[StereoSite::Atom(AtomId(0)), StereoSite::Atom(AtomId(0))],
                &symmetry
            ),
            Ok(vec![(StereoSite::Atom(AtomId(0)), expected)])
        );
        assert_eq!(molecule, original);
    }
}

#[rstest]
fn test_stereo_perceiver_classify_sites() {
    let molecule = mol_dsl_concrete!(
        r#"{
        :atoms ["C" "H" "F" "Cl" "Br" "C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"] [5 6 "2"] [5 7 "1"] [6 8 "1"]]
        :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th*"}]
        :stereo-bonds [{:site 4 :ligands [7 [:h 5] 8 [:h 6]] :attrs "Ct*"}]}"#
    );
    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
        let symmetry = molecule
            .graph_symmetry(&GraphSymmetryConfig {
                automorphism_algorithm,
                ..Default::default()
            })
            .into_graph_symmetry();
        assert_eq!(
            StereoPerceiver::new(&StereoModel::default()).classify(
                &molecule,
                &[
                    StereoSite::Bond(BondId(4)),
                    StereoSite::Atom(AtomId(0)),
                    StereoSite::Bond(BondId(4))
                ],
                &symmetry
            ),
            Ok(vec![
                (
                    StereoSite::Atom(AtomId(0)),
                    StereogenicSiteKind::Constitutional
                ),
                (
                    StereoSite::Bond(BondId(4)),
                    StereogenicSiteKind::Constitutional
                )
            ])
        );
    }
}
