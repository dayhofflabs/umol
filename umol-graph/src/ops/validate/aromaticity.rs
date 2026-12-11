//! Aromaticity validator. Wraps [`AromaticityPerceiver`] and verifies that
//! aromatic constraints and systems agree with the selected model.

use thiserror::Error;
use umol_graph_ir::ir::Molecule;
use umol_utils::solution::Solution;

use crate::ops::aromaticity::{
    AromaticityConfig, AromaticityContradiction, AromaticityError, AromaticityInconsistency,
    AromaticityPerceiver,
};
use crate::ops::model::AromaticityModel;

/// Validates aromatic systems and aromatic constraints against an aromaticity model.
#[derive(Clone, Debug)]
pub struct AromaticityConformanceValidator {
    perception: AromaticityPerceiver,
    config: AromaticityConfig,
}

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum AromaticityConformanceContradiction {
    #[error("perception rejected the input: {0}")]
    Perception(AromaticityContradiction),
    #[error(transparent)]
    Inconsistency(#[from] AromaticityInconsistency),
}

impl AromaticityConformanceValidator {
    /// Construct a validator with the default aromaticity operation configuration.
    pub fn new(model: &AromaticityModel) -> Self {
        Self::with_config(model, AromaticityConfig::default())
    }

    /// Construct a validator with explicit aromaticity operation configuration.
    pub fn with_config(model: &AromaticityModel, config: AromaticityConfig) -> Self {
        Self {
            perception: AromaticityPerceiver::new(model),
            config,
        }
    }

    /// Validate aromaticity conformance without modifying the molecule.
    ///
    /// Non-ground perception produces [`Solution::Underdetermined`], while a rejected perception
    /// or a mismatch between stored systems and derived aromaticity produces
    /// [`Solution::Contradictory`]. Setup and algorithm failures use the error channel.
    pub fn validate(
        &self,
        molecule: &Molecule,
    ) -> Result<Solution<(), AromaticityConformanceContradiction>, AromaticityError> {
        match self.perception.derive(molecule, self.config)? {
            Solution::Determined(derivation) => {
                if let Some(&inconsistency) = derivation.inconsistencies.first() {
                    Ok(Solution::Contradictory(inconsistency.into()))
                } else {
                    Ok(Solution::Determined(()))
                }
            }
            Solution::Underdetermined(_) => Ok(Solution::Underdetermined(())),
            Solution::Contradictory(contradiction) => Ok(Solution::Contradictory(
                AromaticityConformanceContradiction::Perception(contradiction),
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_graph_core::{
        ConnectedComponentsAlgorithm, MaximumIndependentSetAlgorithm,
        RelevantCycleEnumerationAlgorithm, SimpleCycleEnumerationAlgorithm,
    };
    use umol_graph_ir::ir::{
        AromaticSystemForm, AromaticSystemId, AtomId, BondForm, BondId, MoleculeEntries, RingConfig,
    };
    use umol_graph_ir::{atom_dsl, mol_dsl};

    use super::*;
    use crate::ops::model::{AromaticityRule, AromaticityTieBreak, ElementScope};

    #[rstest]
    fn test_aromaticity_conformance_validator_new() {
        let model = AromaticityModel::daylight();
        let molecule = mol_dsl!(
            r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#
        );

        assert_eq!(
            AromaticityConformanceValidator::new(&model).validate(&molecule),
            AromaticityConformanceValidator::with_config(&model, AromaticityConfig::default())
                .validate(&molecule)
        );
    }

    #[rstest]
    fn test_aromaticity_conformance_validator_with_config() {
        let model = AromaticityModel::daylight();
        let molecule = mol_dsl!(
            r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#
        );

        assert_eq!(
            AromaticityConformanceValidator::with_config(
                &model,
                AromaticityConfig {
                    ring_config: RingConfig {
                        simple_cycle_algorithm: SimpleCycleEnumerationAlgorithm::ReadTarjan,
                        relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    },
                    connected_components_algorithm: ConnectedComponentsAlgorithm::Bfs,
                    maximum_independent_set_algorithm:
                        MaximumIndependentSetAlgorithm::BranchAndBound,
                },
            )
            .validate(&molecule),
            Ok(Solution::Determined(()))
        );
    }

    #[rstest]
    #[case::assertion_without_aromatic_system(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{:atoms ["C#a"]}"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(0) },
        )),
    )]
    #[case::overlapping_perception(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) },
        )),
    )]
    #[case::participant_set_mismatch(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::contribution_mismatch(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[2,1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::bond_constraint_mismatch(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a!"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::aromatic_valence_mismatch(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[2,0,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticValenceMismatch {
                atom: AtomId(0),
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::model_rejection(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["O#n1" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::perception_rejection(
        AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Clar,
            tie_break: AromaticityTieBreak::Strict,
        },
        mol_dsl!(r#"{
            :atoms ["N#h#a2" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Perception(
            AromaticityContradiction::ClarNonBenzenoid(
                "Clar model requires benzenoid input but non-carbon aromatic atoms are present"
                    .to_string(),
            ),
        )),
    )]
    #[case::pyridone_exocyclic_daylight(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h" "O#n2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[0,1,1,1,1,2]"}]
        }"#),
        Solution::Determined(()),
    )]
    #[case::pyridone_exocyclic_mdl(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h" "O#n2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[0,1,1,1,1,2]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::exocyclic_methylene_daylight(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[0,1,1,1,1,2]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::exocyclic_methylene_permissive(
        AromaticityModel::permissive(),
        mol_dsl!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[0,1,1,1,1,2]"}]
        }"#),
        Solution::Determined(()),
    )]
    #[case::absent(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(()),
    )]
    #[case::vacuous(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a*" "C#a*" "C#a*" "C#a*" "C#a*" "C#a*"]
            :bonds [[0 1 "1#a*"] [1 2 "1#a*"] [2 3 "1#a*"] [3 4 "1#a*"]
                    [4 5 "1#a*"] [5 0 "1#a*"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(()),
    )]
    #[case::conformant(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(()),
    )]
    #[case::assertions_complete_stored_contributions(
        AromaticityModel::daylight(),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom_dsl!("C#a"); 6],
            bonds: (0..6).map(|atom| (AtomId(atom), AtomId((atom + 1) % 6), BondForm::from_order(1))).collect(),
            aromatic: vec![((0..6).map(AtomId).collect(), AromaticSystemForm::default())],
            ..Default::default()
        }),
        Solution::Determined(()),
    )]
    #[case::bond_mismatch_unknown_first(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a+" "C" "C" "C" "C" "C" "C"]
            :bonds [[1 2 "1#a!"] [2 3 "1"] [3 4 "1"]
                    [4 5 "1"] [5 6 "1"] [6 1 "1"]]
            :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::bond_mismatch_unknown_last(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C#a+"]
            :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"]
                    [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Contradictory(AromaticityConformanceContradiction::Inconsistency(
            AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            },
        )),
    )]
    #[case::non_ground(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a+" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        }"#),
        Solution::Underdetermined(()),
    )]
    fn test_aromaticity_conformance_validator_validate(
        #[case] model: AromaticityModel,
        #[case] molecule: Molecule,
        #[case] expected: Solution<(), AromaticityConformanceContradiction>,
    ) {
        let original = molecule.clone();
        assert_eq!(
            AromaticityConformanceValidator::new(&model).validate(&molecule),
            Ok(expected)
        );
        assert_eq!(molecule, original);
    }

    #[rstest]
    fn test_aromaticity_conformance_validator_validate_error() {
        let model = AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hmo {
                stabilization_threshold: 0.0,
            },
            tie_break: AromaticityTieBreak::Strict,
        };
        let molecule = mol_dsl!(
            r#"{
            :atoms ["C#a2" "C#a2" "C#a2" "C#a2" "C#a2" "C#a2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        }"#
        );

        assert_eq!(
            AromaticityConformanceValidator::new(&model).validate(&molecule),
            Err(AromaticityError::HmoMissingParameters(
                "no Van-Catledge parameters for C with 2 pi-electrons".to_string(),
            ))
        );
    }
}
