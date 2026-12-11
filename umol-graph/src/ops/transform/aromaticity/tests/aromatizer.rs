use rstest::rstest;
use umol_graph_core::{
    ConnectedComponentsAlgorithm, MaximumIndependentSetAlgorithm,
    RelevantCycleEnumerationAlgorithm, SimpleCycleEnumerationAlgorithm,
};
use umol_graph_ir::ir::{
    AromaticSystemId, AromaticValenceForm, AtomConstraintForm, AtomId, BondId, IsotopeMassForm,
    Molecule, NumForm, RingConfig, UnpairedElectronsForm,
};
use umol_graph_ir::mol_dsl_concrete;

use crate::ops::aromaticity::{
    AromaticityConfig, AromaticityContradiction, AromaticityError, AromaticityInconsistency,
};
use crate::ops::invariant::ValenceMismatch;
use crate::ops::model::{AromaticityModel, AromaticityRule, ElementScope};
use crate::ops::transform::{AromatizeError, Aromatizer, Transformer};

#[rstest]
fn test_aromatizer_with_config() {
    let molecule = mol_dsl_concrete!(
        r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"]
                [3 4 "1"] [4 5 "2"] [5 0 "1"]]
    }"#
    );
    let expected = Aromatizer::new(&AromaticityModel::daylight())
        .transform(molecule.clone())
        .unwrap();
    let configured = Aromatizer::with_config(
        &AromaticityModel::daylight(),
        AromaticityConfig {
            ring_config: RingConfig {
                simple_cycle_algorithm: SimpleCycleEnumerationAlgorithm::ReadTarjan,
                relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
            },
            connected_components_algorithm: ConnectedComponentsAlgorithm::Bfs,
            maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm::BranchAndBound,
        },
    )
    .transform(molecule);
    assert_eq!(configured, Ok(expected));
}

#[rstest]
#[case::ring_double_bonds(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}"#),
)]
#[case::nitrogen_donor(
    mol_dsl_concrete!(r#"{:atoms ["N#h#n" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["N#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]}"#),
)]
#[case::oxygen_donor(
    mol_dsl_concrete!(r#"{:atoms ["O#n2" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["O#n" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]}"#),
)]
#[case::sulfur_donor(
    mol_dsl_concrete!(r#"{:atoms ["S#n2" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["S#n" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]}"#),
)]
#[case::anionic_carbon_donor(
    mol_dsl_concrete!(r#"{:atoms ["C#c-#h#n" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#c-#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]}"#),
)]
#[case::external_carbonyl(
    mol_dsl_concrete!(r#"{:atoms ["C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "O#n2"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"] [0 7 "2"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "O#n2"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"] [0 7 "2"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6] :attrs "[0,1,1,1,1,1,1]"}]}"#),
)]
#[case::empty_carbon_orbital(
    mol_dsl_concrete!(r#"{:atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6] :attrs "[0,1,1,1,1,1,1]"}]}"#),
)]
#[case::aromatic_assertion(
    mol_dsl_concrete!(r#"{:atoms ["C#h#a#D2" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#h#D2" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}"#),
)]
#[case::excluded_peripheral_bond(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2#a!"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [5 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 4 "1"]]}"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2#a!"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 4 "1"]]
        :aromatic-systems [{:atoms [4 5 6 7 8 9] :attrs "[1,1,1,1,1,1]"}]}"#),
)]
#[case::nonliteral_aromatic_assertion(
    {
        let mut molecule = mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().constraints.set(
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::aromatic(NumForm::lit_set([0, 1])))
        );
        molecule
    },
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}"#),
)]
#[case::unrelated_undetermined_fields(
    {
        let mut molecule = mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "*"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().charge = NumForm::Undetermined;
        molecule.atom_mut(AtomId(0)).attributes_mut().isotope_mass = IsotopeMassForm::Undetermined;
        molecule
    },
    AromaticityModel::daylight(),
    {
        let mut molecule = mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "*"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]}"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().charge = NumForm::Undetermined;
        molecule.atom_mut(AtomId(0)).attributes_mut().isotope_mass = IsotopeMassForm::Undetermined;
        molecule
    },
)]
#[case::dihydropteridine_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [9 4 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [9 4 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 8 9] :attrs "[1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluoranthene_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 13 "2"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "2"] [15 0 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 13 "1"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "1"] [15 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 14 15] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluoranthene_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 13 "2"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "2"] [15 0 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 13 "1"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "1"] [15 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 14 15] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluoranthene_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 13 "2"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "2"] [15 0 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 13 "1"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "1"] [15 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 14 15] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluoranthene_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 13 "2"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "2"] [15 0 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 13 "1"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "1"] [15 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluoranthene_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 13 "2"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "2"] [15 0 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 13 "1"] [13 8 "1"] [13 4 "1"] [12 14 "1"] [14 3 "1"]
                [14 15 "1"] [15 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluorenone_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 2 "1"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 2 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 1 "1"]]
        :aromatic-systems [{:atoms [2 3 4 5 6 7] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [8 9 10 11 12 13] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluorenone_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 2 "1"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 1 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 2 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 1 "1"]]
        :aromatic-systems [{:atoms [2 3 4 5 6 7] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [8 9 10 11 12 13] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluorenone_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 2 "1"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 2 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 1 "1"]]
        :aromatic-systems [{:atoms [2 3 4 5 6 7] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [8 9 10 11 12 13] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::fluorenone_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 2 "1"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 2 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 1 "1"]]
        :aromatic-systems [{:atoms [2 3 4 5 6 7 8 9 10 11 12 13]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::acenaphthenequinone_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 1 "1"] [12 13 "2"] [13 8 "1"] [13 4 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 1 "1"] [12 13 "1"] [13 8 "1"] [13 4 "1"]]
        :aromatic-systems [{:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::acenaphthenequinone_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 1 "1"] [12 13 "2"] [13 8 "1"] [13 4 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 1 "1"] [12 13 "1"] [13 8 "1"] [13 4 "1"]]
        :aromatic-systems [{:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::acenaphthenequinone_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 1 "1"] [12 13 "2"] [13 8 "1"] [13 4 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 1 "1"] [12 13 "1"] [13 8 "1"] [13 4 "1"]]
        :aromatic-systems [{:atoms [4 5 6 7 8 9 10 11 12 13] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::acenaphthenequinone_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 1 "1"] [12 13 "2"] [13 8 "1"] [13 4 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                [12 1 "1"] [12 13 "1"] [13 8 "1"] [13 4 "1"]]
        :aromatic-systems [{:atoms [8 9 10 11 12 13] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::heptafulvene_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6 7] :attrs "[0,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyridone_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::pyridone_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::tropone_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6 7] :attrs "[0,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::thiopyridone_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::thiopyridone_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::iminopyridine_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::iminopyridine_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
#[case::tropylium_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6] :attrs "[0,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::tropylium_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6] :attrs "[0,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phenol_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phenol_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phenol_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phenol_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phenol_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::asymmetric_naphthalene_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [2 7 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::asymmetric_naphthalene_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [2 7 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::asymmetric_naphthalene_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [2 7 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::asymmetric_naphthalene_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [2 7 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "[1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::asymmetric_naphthalene_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
        :aromatic-systems [{:atoms [2 3 4 5 6 7] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyrene_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "1"] [15 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyrene_mdl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
    }"#),
    AromaticityModel::mdl(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "1"] [15 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyrene_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "1"] [15 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyrene_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "1"] [15 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyrene_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C" "C" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [4 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"]
                [11 12 "1"] [12 13 "1"] [13 8 "1"] [13 3 "1"] [12 14 "1"]
                [14 15 "2"] [15 2 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 8 9 10 11 12 13]
                            :attrs "[1,1,1,1,1,1,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::borepin_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["B#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["B#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5 6] :attrs "[0,1,1,1,1,1,1]"}]
    }"#),
)]
#[case::borabenzene_dative_acceptor(
    mol_dsl_concrete!(r#"{
        :atoms ["B" "C#h" "C#h" "C#h" "C#h" "C#h" "N#h3"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        :dative-bonds [{:donors [6] :acceptor 0 :attrs "1"}]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["B" "C#h" "C#h" "C#h" "C#h" "C#h" "N#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :dative-bonds [{:donors [6] :acceptor 0 :attrs "1"}]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::pyridine_dative_donor(
    mol_dsl_concrete!(r#"{
        :atoms ["N" "C#h" "C#h" "C#h" "C#h" "C#h" "B#h3"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        :dative-bonds [{:donors [0] :acceptor 6 :attrs "1"}]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["N" "C#h" "C#h" "C#h" "C#h" "C#h" "B#h3"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :dative-bonds [{:donors [0] :acceptor 6 :attrs "1"}]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::phosphirenylium_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["P#c+#n" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 0 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["P#c+#n" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2] :attrs "[0,1,1]"}]
    }"#),
)]
#[case::nhc_carbene_daylight(
    mol_dsl_concrete!(r#"{
        :atoms ["C#n" "N#h#n" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 0 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#n" "N#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[0,2,1,1,2]"}]
    }"#),
)]
#[case::phenyl_radical(
    mol_dsl_concrete!(r#"{
        :atoms ["C#u1#s2" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#u1#s2" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::sigma_pyrrolyl_radical(
    mol_dsl_concrete!(r#"{
        :atoms ["N#n#u1#s2" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["N#u1#s2" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]
    }"#),
)]
#[case::mixed_stored_and_kekule_biphenyl(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 6 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
    AromaticityModel::daylight(),
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}
                           {:atoms [6 7 8 9 10 11] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::wildcard_ring_atom_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["*#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["*#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
)]
#[case::wildcard_exocyclic_partner_permissive(
    mol_dsl_concrete!(r#"{
        :atoms ["*" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::permissive(),
    mol_dsl_concrete!(r#"{
        :atoms ["*" "C" "C#h" "C#h" "C#h" "C#h" "N#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 1 "1"]]
        :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[0,1,1,1,1,2]"}]
    }"#),
)]
fn test_aromatizer_transform(
    #[case] molecule: Molecule,
    #[case] model: AromaticityModel,
    #[case] expected: Molecule,
) {
    let transformer = Aromatizer::new(&model);
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, expected);
    assert_eq!(
        transformer.transform_iter(&molecule).collect::<Vec<_>>(),
        vec![expected.clone()]
    );
    assert_eq!(transformer.transform(molecule), Ok(expected));
}

#[rstest]
#[case::acyclic(mol_dsl_concrete!(r#"{:atoms ["C#h4"]}"#), AromaticityModel::daylight())]
#[case::acyclic_donor(
    mol_dsl_concrete!(r#"{:atoms ["N#h3#n"]}"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
)]
#[case::excluded_atom(mol_dsl_concrete!(r#"{
    :atoms ["C#h#a!" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
}"#), AromaticityModel::daylight())]
#[case::excluded_undetermined_atom(mol_dsl_concrete!(r#"{
    :atoms ["*#a!" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
}"#), AromaticityModel::daylight())]
#[case::saturated_ring(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
    :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
}"#), AromaticityModel::daylight())]
#[case::unavailable_donor_pair(mol_dsl_concrete!(r#"{
    :atoms ["N#c+#h2" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]
}"#), AromaticityModel::daylight())]
#[case::cumulated_bonds(mol_dsl_concrete!(r#"{
    :atoms ["C" "C#h" "C#h2" "C#h2" "C#h2" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "2"]]
}"#), AromaticityModel::daylight())]
#[case::already_aromatic(mol_dsl_concrete!(r#"{
    :atoms ["C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
    :bonds [[0 1 :aromatic] [1 2 :aromatic] [2 3 :aromatic]
            [3 4 :aromatic] [4 5 :aromatic] [5 0 :aromatic]]
    :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
}"#), AromaticityModel::daylight())]
#[case::dihydropteridine_daylight(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
            [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [9 4 "1"]]
}"#), AromaticityModel::daylight())]
#[case::dihydropteridine_mdl(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
            [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [9 4 "1"]]
}"#), AromaticityModel::mdl())]
#[case::dihydropteridine_permissive(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
            [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [9 4 "1"]]
}"#), AromaticityModel::permissive())]
#[case::quinonoid_dihydropterin_lactim_daylight(mol_dsl_concrete!(r#"{
    :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
            [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
}"#), AromaticityModel::daylight())]
#[case::quinonoid_dihydropterin_lactim_mdl(mol_dsl_concrete!(r#"{
    :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
            [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::quinonoid_dihydropterin_lactim_permissive(mol_dsl_concrete!(r#"{
    :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
            [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
}"#), AromaticityModel::permissive())]
#[case::quinonoid_dihydropterin_lactim_hmo_no_exocyclic(mol_dsl_concrete!(r#"{
    :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
            [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
}"#), AromaticityModel {
    exocyclic_scope: ElementScope::AllowList(vec![]),
    rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 },
    ..AromaticityModel::daylight()
})]
#[case::heptafulvalene_daylight(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C"
            "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 0 "1"]
            [6 7 "2"]
            [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"] [12 13 "2"] [13 7 "1"]]
}"#), AromaticityModel::daylight())]
#[case::heptafulvalene_mdl(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C"
            "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 0 "1"]
            [6 7 "2"]
            [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"] [12 13 "2"] [13 7 "1"]]
}"#), AromaticityModel::mdl())]
#[case::heptafulvalene_permissive(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C"
            "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 0 "1"]
            [6 7 "2"]
            [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"] [12 13 "2"] [13 7 "1"]]
}"#), AromaticityModel::permissive())]
#[case::heptafulvalene_hmo(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C"
            "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 0 "1"]
            [6 7 "2"]
            [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"] [12 13 "2"] [13 7 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() })]
#[case::heptafulvalene_clar(mol_dsl_concrete!(r#"{
    :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C"
            "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 0 "1"]
            [6 7 "2"]
            [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"] [12 13 "2"] [13 7 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() })]
#[case::heptafulvene_daylight(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel::daylight())]
#[case::heptafulvene_mdl(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::heptafulvene_hmo(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() })]
#[case::heptafulvene_clar(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() })]
#[case::pyridone_mdl(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::tropone_mdl(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::tropone_clar(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() })]
#[case::thiopyridone_mdl(mol_dsl_concrete!(r#"{
    :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::iminopyridine_mdl(mol_dsl_concrete!(r#"{
    :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::thiophene_1_oxide_daylight(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "S#n" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 1 "1"]]
}"#), AromaticityModel::daylight())]
#[case::thiophene_1_oxide_mdl(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "S#n" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 1 "1"]]
}"#), AromaticityModel::mdl())]
#[case::thiophene_1_oxide_permissive(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "S#n" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 1 "1"]]
}"#), AromaticityModel::permissive())]
#[case::thiophene_1_oxide_hmo(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "S#n" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 1 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() })]
#[case::thiophene_1_oxide_clar(mol_dsl_concrete!(r#"{
    :atoms ["O#n2" "S#n" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 1 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() })]
#[case::tropylium_clar(mol_dsl_concrete!(r#"{
    :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
}"#), AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() })]
#[case::sp3_ch2_cyclopentadiene(mol_dsl_concrete!(r#"{
    :atoms ["C#h2" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]
}"#), AromaticityModel::daylight())]
#[case::sp3_cr4_dimethylcyclopentadiene(mol_dsl_concrete!(r#"{
    :atoms ["C" "C#h" "C#h" "C#h" "C#h" "C#h3" "C#h3"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"] [0 5 "1"] [0 6 "1"]]
}"#), AromaticityModel::daylight())]
#[case::sp3_sih2_silole(mol_dsl_concrete!(r#"{
    :atoms ["Si#h2" "C#h" "C#h" "C#h" "C#h"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]
}"#), AromaticityModel::permissive())]
#[case::sp3_b_dative_adduct(mol_dsl_concrete!(r#"{
    :atoms ["B#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h" "N#h3"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
    :dative-bonds [{:donors [7] :acceptor 0 :attrs "1"}]
}"#), AromaticityModel::permissive())]
#[case::hypervalent_sulfurane(mol_dsl_concrete!(r#"{
    :atoms ["S#n" "C#h" "C#h" "C#h" "C#h" "F#n3" "F#n3"]
    :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"] [0 5 "1"] [0 6 "1"]]
}"#), AromaticityModel::permissive())]
#[case::wildcard_exocyclic_partner_mdl(mol_dsl_concrete!(r#"{
    :atoms ["*" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
    :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
}"#), AromaticityModel::mdl())]
fn test_aromatizer_transform_identity(#[case] molecule: Molecule, #[case] model: AromaticityModel) {
    let transformer = Aromatizer::new(&model);
    let mut in_place = molecule.clone();
    assert_eq!(transformer.transform_into(&mut in_place), Ok(()));
    assert_eq!(in_place, molecule);
    assert_eq!(transformer.transform(molecule.clone()), Ok(molecule));
}

#[rstest]
#[case::aromatic_contribution(
    mol_dsl_concrete!(r#"{:atoms ["C#h#a2" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceMismatch {
        atom: AtomId(0), aromatic_system: AromaticSystemId(0),
    }.into()),
)]
#[case::later_aromatic_contribution(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"
                "C#h" "C#h" "C#h#a2" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 6 "1"]]
    }"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceMismatch {
        atom: AtomId(8), aromatic_system: AromaticSystemId(1),
    }.into()),
)]
#[case::nonliteral_aromatic_contribution(
    {
        let mut molecule = mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().constraints.set(
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::aromatic(NumForm::lit_set([0, 2])))
        );
        molecule
    },
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceMismatch {
        atom: AtomId(0), aromatic_system: AromaticSystemId(0),
    }.into()),
)]
#[case::unclaimed_ring_atom(
    mol_dsl_concrete!(r#"{:atoms ["C#h2#a" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceFailure {
        atom: AtomId(0),
    }.into()),
)]
#[case::unclaimed_ring_bond(
    mol_dsl_concrete!(r#"{:atoms ["C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
        :bonds [[0 1 "1#a"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticBondConstraintFailure {
        bond: BondId(0),
    }.into()),
)]
#[case::unclaimed_acyclic_atom(
    mol_dsl_concrete!(r#"{:atoms ["C#h4#a"]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceFailure {
        atom: AtomId(0),
    }.into()),
)]
#[case::unclaimed_acyclic_bond(
    mol_dsl_concrete!(r#"{:atoms ["C#h3" "C#h3"] :bonds [[0 1 "1#a"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticBondConstraintFailure {
        bond: BondId(0),
    }.into()),
)]
#[case::conflicting_bond_evidence(
    mol_dsl_concrete!(r#"{:atoms ["C#h#a!" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2#a"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticValenceBondMismatch {
        atom: AtomId(0), bond: BondId(0),
    }.into()),
)]
#[case::clar_heterocycle(
    mol_dsl_concrete!(r#"{
        :atoms ["N#n" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    ))
)]
#[case::undetermined_donor_pair(
    {
        let mut molecule = mol_dsl_concrete!(r#"{:atoms ["N#h#n" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 0 "1"]]}"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().lone_pairs = NumForm::Undetermined;
        molecule
    },
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::undetermined_bond_order(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "*"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::contradicted_valence(
    mol_dsl_concrete!(r#"{:atoms ["C#h" "C#h" "C#h#v3" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]}"#),
    AromaticityModel::daylight(),
    AromatizeError::ContradictedAssertion {
        aromatic_system: AromaticSystemId(0),
        atom: AtomId(2),
        constraint: AtomConstraintForm::valence(3),
    },
)]
#[case::later_aromatic_system_mismatch(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"
                "C#h" "C#h" "C#c+#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 6 "1"]]
    }"#),
    AromaticityModel::daylight(),
    AromatizeError::ValenceInvariant {
        aromatic_system: AromaticSystemId(1),
        mismatch: ValenceMismatch::OrbitalCount {
            atom_id: AtomId(8), orbital_count: 8, electron_count: 7,
        },
    },
)]
#[case::dihydropteridine_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "1"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [9 4 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
#[case::quinonoid_dihydropterin_lactim_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
#[case::quinonoid_dihydropterin_lactim_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "N#n" "C" "O#h#n2" "C" "N#n" "C#h2" "C#h2" "N#n" "C" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [3 5 "1"] [5 6 "2"]
                [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "2"] [10 5 "1"] [10 11 "1"] [11 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::fluorenone_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "C#h" "C#h" "C#h" "C#h" "C"
                "C" "C#h" "C#h" "C#h" "C#h" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 2 "1"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"]
                [11 12 "1"] [12 13 "2"] [13 8 "1"] [13 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::acenaphthenequinone_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C" "O#n2" "C" "C#h" "C#h" "C#h"
                "C" "C#h" "C#h" "C#h" "C" "C"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [2 4 "1"] [4 5 "2"] [5 6 "1"]
                [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 12 "1"]
                [12 1 "1"] [12 13 "2"] [13 8 "1"] [13 4 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::pyridone_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::pyridone_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
#[case::tropone_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 7 "2"] [7 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::thiopyridone_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::thiopyridone_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["S#n2" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
#[case::iminopyridine_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::iminopyridine_clar(
    mol_dsl_concrete!(r#"{
        :atoms ["N#h#n" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
    AromatizeError::Contradiction(AromaticityContradiction::ClarNonBenzenoid(
        "Clar model requires benzenoid input but non-carbon aromatic atoms are present".into()
    )),
)]
#[case::tropylium_hmo(
    mol_dsl_concrete!(r#"{
        :atoms ["C#c+#h" "C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 0 "1"]]
    }"#),
    AromaticityModel { rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 }, ..AromaticityModel::daylight() },
    AromatizeError::Setup(AromaticityError::HmoMissingParameters(
        "no Van-Catledge parameters for C with 0 pi-electrons".into()
    )),
)]
#[case::undetermined_ring_implicit_hydrogens(
    {
        let mut molecule = mol_dsl_concrete!(r#"{
            :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        }"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().implicit_hydrogens = NumForm::Undetermined;
        molecule
    },
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::undetermined_ring_unpaired_electrons(
    {
        let mut molecule = mol_dsl_concrete!(r#"{
            :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        }"#);
        molecule.atom_mut(AtomId(0)).attributes_mut().unpaired_electrons =
            UnpairedElectronsForm::default();
        molecule
    },
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::undetermined_ring_element(
    mol_dsl_concrete!(r#"{
        :atoms ["*#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
    }"#),
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::undetermined_exocyclic_partner_element(
    mol_dsl_concrete!(r#"{
        :atoms ["*" "C" "C#h" "C#h" "C#h" "C#h" "N#h#n"]
        :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"] [6 1 "1"]]
    }"#),
    AromaticityModel::daylight(),
    AromatizeError::Underdetermined,
)]
#[case::nonconforming_stored_system(
    mol_dsl_concrete!(r#"{
        :atoms ["O#n" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]
    }"#),
    AromaticityModel::mdl(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticSystemFailure {
        aromatic_system: AromaticSystemId(0),
    }.into()),
)]
#[case::fused_stored_and_kekule(
    mol_dsl_concrete!(r#"{
        :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
        :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                [3 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 4 "1"]]
        :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
    }"#),
    AromaticityModel::daylight(),
    AromatizeError::Contradiction(AromaticityInconsistency::AromaticSystemFailure {
        aromatic_system: AromaticSystemId(0),
    }.into()),
)]
fn test_aromatizer_transform_error(
    #[case] molecule: Molecule,
    #[case] model: AromaticityModel,
    #[case] expected: AromatizeError,
) {
    let transformer = Aromatizer::new(&model);
    let mut in_place = molecule.clone();
    assert_eq!(
        transformer.transform_into(&mut in_place),
        Err(expected.clone())
    );
    assert_eq!(in_place, molecule);
    assert_eq!(transformer.transform_iter(&molecule).next(), None);
    assert_eq!(transformer.transform(molecule), Err(expected));
}
