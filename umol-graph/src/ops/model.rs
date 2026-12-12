//! Chemistry models used by resolvers and validators.
//!
//! `ChemistryModel` combines connectivity, valence, aromaticity, and stereo models.
//! Multiple resolvers and validators can share the same model.

use std::array;
use std::borrow::Cow;

use strum::EnumCount;
use thiserror::Error;
use umol_chem::element::Element;
use umol_graph_ir::ir::{AtomFieldKind, StereoKind};

use crate::ops::valence::{AtomTypeRegistry, ValenceTable};
use crate::ops::validate::ConnectivityModel;
use crate::utils::SortingDirection;

/// Semantic configuration for molecular resolution and conformance.
///
/// The default uses the atom-type registry and permissive Hückel aromaticity.
#[derive(Debug, Clone, PartialEq)]
pub struct ChemistryModel {
    pub connectivity: ConnectivityModel,
    pub valence: ValenceModel,
    pub aromaticity: AromaticityModel,
    pub stereo: StereoModel,
}

impl Default for ChemistryModel {
    fn default() -> Self {
        Self {
            connectivity: ConnectivityModel::default(),
            valence: ValenceModel::default(),
            aromaticity: AromaticityModel::permissive(),
            stereo: StereoModel::default(),
        }
    }
}

/// Valence model: where candidate states come from, and how plural survivors
/// are disposed of.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ValenceModel {
    pub candidates: ValenceCandidateSource,
    pub tie_break: ValenceTieBreak,
}

impl ValenceModel {
    /// The atom-typing source with the `Strict` tie-break.
    pub fn atom_typing(registry: Cow<'static, AtomTypeRegistry>) -> Self {
        Self {
            candidates: ValenceCandidateSource::AtomTyping { registry },
            tie_break: ValenceTieBreak::Strict,
        }
    }

    /// The counts source with the `Strict` tie-break.
    pub fn counts(table: Cow<'static, ValenceTable>) -> Self {
        Self {
            candidates: ValenceCandidateSource::Counts { table },
            tie_break: ValenceTieBreak::Strict,
        }
    }

    /// The umol SMILES reading: the owned SMILES valence table with the
    /// `MostSaturated` tie-break.
    pub fn smiles() -> Self {
        Self {
            candidates: ValenceCandidateSource::Counts {
                table: Cow::Borrowed(ValenceTable::smiles_table()),
            },
            tie_break: ValenceTieBreak::MostSaturated,
        }
    }

    /// The MDL/CTfile reading: the frozen MDL valence table with the
    /// `MostSaturated` tie-break.
    pub fn mdl() -> Self {
        Self {
            candidates: ValenceCandidateSource::Counts {
                table: Cow::Borrowed(ValenceTable::mdl_table()),
            },
            tie_break: ValenceTieBreak::MostSaturated,
        }
    }
}

impl Default for ValenceModel {
    /// The default atom-typing registry with the `Strict` tie-break.
    fn default() -> Self {
        Self::atom_typing(Cow::Borrowed(AtomTypeRegistry::default_registry()))
    }
}

/// Where valence candidate states come from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ValenceCandidateSource {
    /// The registry of `AtomForm` patterns.
    AtomTyping {
        registry: Cow<'static, AtomTypeRegistry>,
    },
    /// The per-element covalence table.
    Counts { table: Cow<'static, ValenceTable> },
}

/// Disposal policy for plural candidate survivors: named lexicographic keys
/// only, no open key construction.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ValenceTieBreak {
    /// No selection: plural survivors stay in the report.
    #[default]
    Strict,
    /// Max implicit hydrogens, then max lone pairs, then min unpaired
    /// electrons — the closed-shell most-saturated reading.
    MostSaturated,
}

impl ValenceTieBreak {
    /// The policy's lexicographic key: candidates are ordered by each pair in
    /// sequence and the greatest is selected. An empty key selects nothing;
    /// a tie surviving the full key stays plural.
    pub fn key(&self) -> &'static [(AtomFieldKind, SortingDirection)] {
        match self {
            Self::Strict => &[],
            Self::MostSaturated => &[
                (
                    AtomFieldKind::ImplicitHydrogens,
                    SortingDirection::Ascending,
                ),
                (AtomFieldKind::LonePairs, SortingDirection::Ascending),
                (
                    AtomFieldKind::UnpairedElectrons,
                    SortingDirection::Descending,
                ),
            ],
        }
    }
}

/// Aromaticity model: the participating elements, allowed exocyclic double-bond
/// partners for zero-electron ring contributions, the perception rule, and
/// how structurally distinct valid assignments are disposed of.
#[derive(Debug, Clone, PartialEq)]
pub struct AromaticityModel {
    pub element_scope: ElementScope,
    pub exocyclic_scope: ElementScope,
    pub rule: AromaticityRule,
    pub tie_break: AromaticityTieBreak,
}

/// Disposal policy for structurally distinct valid aromatic assignments.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum AromaticityTieBreak {
    /// No structural preference: structurally distinct survivors stay plural.
    #[default]
    Strict,
    /// Claimed-atom count descending, then electron total ascending, then
    /// member sets lexicographic: realize as much of the evidence as the
    /// rule allows while synthesizing as little as possible beyond the
    /// written structure. The perception decides what a system is; the
    /// policy only orders the valid assignments.
    MinElectronCount,
}

#[derive(Debug, Clone, PartialEq)]
pub enum AromaticityRule {
    Hueckel { ring_limits: RingLimits },
    Hmo { stabilization_threshold: f64 },
    Clar,
}

impl AromaticityModel {
    /// Daylight (SMILES) aromaticity scope: C, N, O, S, Se, As, with exocyclic
    /// double-bond partners O, N, S, Se.
    pub fn daylight() -> Self {
        Self {
            element_scope: ElementScope::AllowList(vec![
                Element::C,
                Element::N,
                Element::O,
                Element::S,
                Element::Se,
                Element::As,
            ]),
            exocyclic_scope: ElementScope::AllowList(vec![
                Element::O,
                Element::N,
                Element::S,
                Element::Se,
            ]),
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::MinElectronCount,
        }
    }

    /// MDL (MOL/SDF) aromaticity scope: C and N only, no exocyclic double-bond
    /// zero-electron contributions, minimum ring size 6.
    pub fn mdl() -> Self {
        Self {
            element_scope: ElementScope::AllowList(vec![Element::C, Element::N]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits {
                    min_ring_size: 6,
                    ..RingLimits::default()
                },
            },
            tie_break: AromaticityTieBreak::MinElectronCount,
        }
    }

    /// Permissive aromaticity scope: any ring element and any acyclic
    /// exocyclic double-bond partner.
    pub fn permissive() -> Self {
        Self {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::MinElectronCount,
        }
    }
}

/// Elements eligible for aromaticity perception.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ElementScope {
    Any,
    AllowList(Vec<Element>),
}

impl ElementScope {
    pub fn contains(&self, element: Element) -> bool {
        match self {
            Self::Any => true,
            Self::AllowList(list) => list.contains(&element),
        }
    }
}

/// Ring-size and ring-union bounds for ring-based aromaticity perception.
/// Unions extend over rings sharing at least one contiguous run of bonds
/// (the `Fused` and `Bridged` ring relations); spiro and noncontiguous
/// sharing are excluded. `max_ring_count` bounds the rings per union and
/// `max_unions` the number of unions enumerated.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RingLimits {
    pub min_ring_size: usize,
    pub max_ring_size: usize,
    pub include_unions: bool,
    pub max_ring_count: usize,
    pub max_unions: usize,
}

impl Default for RingLimits {
    fn default() -> Self {
        Self {
            min_ring_size: 3,
            max_ring_size: 22,
            include_unions: true,
            max_ring_count: 6,
            max_unions: 10_000,
        }
    }
}

/// Stereo perception model. `kind_models` is a per-`StereoKind` array (indexed
/// by the kind's discriminant); a `None` entry means that kind is not perceived.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoModel {
    pub kind_models: [Option<StereoKindModel>; StereoKind::COUNT],
    /// Minimum ring size admitting double-bond stereo; zero imposes no restriction.
    pub stereo_bond_min_ring_size: u32,
    /// Minimum ring size admitting E relative to the ring's continuation ligands; zero is unrestricted.
    pub stereo_bond_e_min_ring_size: u32,
}

/// Per-kind perception settings: the elements eligible to bear this kind and,
/// for unasserted recognition, the elements eligible to use a lone pair as a stereo ligand.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereoKindModel {
    pub element_scope: ElementScope,
    pub lone_pair_scope: ElementScope,
}

impl StereoModel {
    /// The per-kind model for `kind`, or `None` if the kind is not perceived.
    pub fn kind_model(&self, kind: StereoKind) -> Option<&StereoKindModel> {
        self.kind_models[kind as usize].as_ref()
    }
}

impl Default for StereoModel {
    /// Perceive the two realized binary kinds — tetrahedral atoms and cis/trans
    /// bonds — for any element, restricting unasserted tetrahedral lone-pair
    /// recognition to period-3+ pnictogens and chalcogens (`P, As, Sb, Bi, S, Se, Te`);
    /// the higher geometries (square-planar, trigonal-bipyramidal, octahedral, axial)
    /// are not recognized by this default.
    fn default() -> Self {
        let mut kind_models: [Option<StereoKindModel>; StereoKind::COUNT] =
            array::from_fn(|_| None);
        kind_models[StereoKind::Tetrahedral as usize] = Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::AllowList(vec![
                Element::P,
                Element::As,
                Element::Sb,
                Element::Bi,
                Element::S,
                Element::Se,
                Element::Te,
            ]),
        });
        kind_models[StereoKind::CisTrans as usize] = Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::Any,
        });
        Self {
            kind_models,
            stereo_bond_min_ring_size: 8,
            stereo_bond_e_min_ring_size: 8,
        }
    }
}

/// Setup-time errors constructing or loading atom-type registries and valence tables.
/// Distinct from the error types returned during resolution.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum ConfigError {
    #[error("invalid atom type registry: {0}")]
    InvalidAtomTypeRegistry(String),
    #[error("invalid valence table: {0}")]
    InvalidValenceTable(String),
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::{array, ptr};

    use rstest::rstest;
    use umol_chem::element::Element;

    use super::*;
    use crate::{registry, valence_table};

    #[rstest]
    fn test_chemistry_model_default() {
        let model = ChemistryModel::default();
        assert_eq!(
            model,
            ChemistryModel {
                connectivity: ConnectivityModel::default(),
                valence: ValenceModel::atom_typing(Cow::Borrowed(
                    AtomTypeRegistry::default_registry()
                )),
                aromaticity: AromaticityModel::permissive(),
                stereo: StereoModel::default(),
            },
        );
        assert_eq!(model.valence.tie_break, ValenceTieBreak::Strict);
        match model.valence.candidates {
            ValenceCandidateSource::AtomTyping {
                registry: Cow::Borrowed(registry),
            } => assert!(ptr::eq(registry, AtomTypeRegistry::default_registry())),
            other => panic!("expected borrowed default atom-typing registry, got {other:?}"),
        }
    }

    #[rstest]
    #[case::atom_typing(
        ValenceModel::atom_typing(Cow::Borrowed(AtomTypeRegistry::default_registry())),
        ValenceCandidateSource::AtomTyping {
            registry: Cow::Borrowed(AtomTypeRegistry::default_registry()),
        },
        ValenceTieBreak::Strict,
    )]
    #[case::counts(
        ValenceModel::counts(Cow::Borrowed(ValenceTable::default_table())),
        ValenceCandidateSource::Counts {
            table: Cow::Borrowed(ValenceTable::default_table()),
        },
        ValenceTieBreak::Strict,
    )]
    #[case::smiles(
        ValenceModel::smiles(),
        ValenceCandidateSource::Counts {
            table: Cow::Borrowed(ValenceTable::smiles_table()),
        },
        ValenceTieBreak::MostSaturated,
    )]
    #[case::mdl(
        ValenceModel::mdl(),
        ValenceCandidateSource::Counts {
            table: Cow::Borrowed(ValenceTable::mdl_table()),
        },
        ValenceTieBreak::MostSaturated,
    )]
    fn test_valence_model_constructors(
        #[case] model: ValenceModel,
        #[case] candidates: ValenceCandidateSource,
        #[case] tie_break: ValenceTieBreak,
    ) {
        assert_eq!(
            model,
            ValenceModel {
                candidates,
                tie_break,
            },
        );
    }

    #[rstest]
    #[case::strict(ValenceTieBreak::Strict, &[])]
    #[case::most_saturated(
        ValenceTieBreak::MostSaturated,
        &[
            (AtomFieldKind::ImplicitHydrogens, SortingDirection::Ascending),
            (AtomFieldKind::LonePairs, SortingDirection::Ascending),
            (AtomFieldKind::UnpairedElectrons, SortingDirection::Descending),
        ],
    )]
    fn test_valence_tie_break_key(
        #[case] tie_break: ValenceTieBreak,
        #[case] expected: &[(AtomFieldKind, SortingDirection)],
    ) {
        assert_eq!(tie_break.key(), expected);
    }

    #[rstest]
    #[case::valence(ChemistryModel {
        valence: ValenceModel::counts(Cow::Owned(valence_table![C => [4]])),
        ..ChemistryModel::default()
    })]
    #[case::aromaticity(ChemistryModel {
        aromaticity: AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 },
            tie_break: AromaticityTieBreak::Strict,
        },
        ..ChemistryModel::default()
    })]
    #[case::stereo(ChemistryModel {
        stereo: StereoModel {
            stereo_bond_min_ring_size: 0,
            ..StereoModel::default()
        },
        ..ChemistryModel::default()
    })]
    fn test_chemistry_model_eq_difference(#[case] other: ChemistryModel) {
        assert_ne!(ChemistryModel::default(), other);
    }

    #[rstest]
    #[case::atom_typing(
        ValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4"])),
        ValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4"])),
    )]
    #[case::counts(
        ValenceModel::counts(Cow::Owned(valence_table![C => [4], O => [2]])),
        ValenceModel::counts(Cow::Owned(valence_table![O => [2], C => [4]])),
    )]
    fn test_valence_model_eq(#[case] left: ValenceModel, #[case] right: ValenceModel) {
        assert_eq!(left, right);
    }

    #[rstest]
    #[case::variant(
        ValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4"])),
        ValenceModel::counts(Cow::Owned(valence_table![C => [4]])),
    )]
    #[case::atom_typing(
        ValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4"])),
        ValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v3"])),
    )]
    #[case::counts(
        ValenceModel::counts(Cow::Owned(valence_table![C => [4]])),
        ValenceModel::counts(Cow::Owned(valence_table![C => [3]])),
    )]
    #[case::tie_break(
        ValenceModel::counts(Cow::Borrowed(ValenceTable::default_table())),
        ValenceModel {
            tie_break: ValenceTieBreak::MostSaturated,
            ..ValenceModel::counts(Cow::Borrowed(ValenceTable::default_table()))
        },
    )]
    fn test_valence_model_eq_difference(#[case] left: ValenceModel, #[case] right: ValenceModel) {
        assert_ne!(left, right);
    }

    #[rstest]
    #[case::hueckel(
        AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C, Element::N]),
            exocyclic_scope: ElementScope::AllowList(vec![Element::O]),
            rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
            tie_break: AromaticityTieBreak::Strict,
        },
        AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C, Element::N]),
            exocyclic_scope: ElementScope::AllowList(vec![Element::O]),
            rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
            tie_break: AromaticityTieBreak::Strict,
        },
    )]
    #[case::hmo(
        AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 },
            tie_break: AromaticityTieBreak::Strict,
        },
        AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 },
            tie_break: AromaticityTieBreak::Strict,
        },
    )]
    #[case::clar(
        AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Clar,
            tie_break: AromaticityTieBreak::Strict,
        },
        AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Clar,
            tie_break: AromaticityTieBreak::Strict,
        },
    )]
    fn test_aromaticity_model_eq(#[case] left: AromaticityModel, #[case] right: AromaticityModel) {
        assert_eq!(left, right);
    }

    #[rstest]
    #[case::variant(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Clar, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hueckel_element_scope(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::AllowList(vec![Element::C]), exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hueckel_exocyclic_scope(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::AllowList(vec![Element::O]), rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hueckel_ring_limits(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits {
                min_ring_size: 4,
                ..RingLimits::default()
            } }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hmo_element_scope(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::AllowList(vec![Element::C]), exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hmo_exocyclic_scope(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::AllowList(vec![]), rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::hmo_threshold(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hmo { stabilization_threshold: 0.6 }, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::clar_element_scope(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Clar, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::AllowList(vec![Element::C]), exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Clar, tie_break: AromaticityTieBreak::Strict },
    )]
    #[case::tie_break(
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any, exocyclic_scope: ElementScope::Any, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::default() }, tie_break: AromaticityTieBreak::MinElectronCount },
    )]
    fn test_aromaticity_model_eq_difference(
        #[case] left: AromaticityModel,
        #[case] right: AromaticityModel,
    ) {
        assert_ne!(left, right);
    }

    #[rstest]
    fn test_aromaticity_model_daylight() {
        assert_eq!(
            AromaticityModel::daylight(),
            AromaticityModel {
                element_scope: ElementScope::AllowList(vec![
                    Element::C,
                    Element::N,
                    Element::O,
                    Element::S,
                    Element::Se,
                    Element::As,
                ]),
                exocyclic_scope: ElementScope::AllowList(vec![
                    Element::O,
                    Element::N,
                    Element::S,
                    Element::Se,
                ]),
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits::default()
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            },
        );
    }

    #[rstest]
    fn test_aromaticity_model_mdl() {
        assert_eq!(
            AromaticityModel::mdl(),
            AromaticityModel {
                element_scope: ElementScope::AllowList(vec![Element::C, Element::N]),
                exocyclic_scope: ElementScope::AllowList(vec![]),
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits {
                        min_ring_size: 6,
                        ..RingLimits::default()
                    }
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            },
        );
    }

    #[rstest]
    fn test_aromaticity_model_permissive() {
        assert_eq!(
            AromaticityModel::permissive(),
            AromaticityModel {
                element_scope: ElementScope::Any,
                exocyclic_scope: ElementScope::Any,
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits::default()
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            },
        );
    }

    #[rstest]
    fn test_aromaticity_tie_break_default() {
        assert_eq!(AromaticityTieBreak::default(), AromaticityTieBreak::Strict);
    }

    #[rstest]
    #[case::any(ElementScope::Any, Element::U, true)]
    #[case::allow_match(ElementScope::AllowList(vec![Element::C]), Element::C, true)]
    #[case::allow_miss(ElementScope::AllowList(vec![Element::C]), Element::N, false)]
    fn test_element_scope_contains(
        #[case] scope: ElementScope,
        #[case] element: Element,
        #[case] expected: bool,
    ) {
        assert_eq!(scope.contains(element), expected);
    }

    #[rstest]
    fn test_ring_limits_default() {
        assert_eq!(
            RingLimits::default(),
            RingLimits {
                min_ring_size: 3,
                max_ring_size: 22,
                include_unions: true,
                max_ring_count: 6,
                max_unions: 10_000,
            },
        );
    }

    #[rstest]
    #[case::kind_models(StereoModel {
        kind_models: array::from_fn(|_| None),
        ..StereoModel::default()
    })]
    #[case::element_scope({
        let mut model = StereoModel::default();
        model.kind_models[StereoKind::Tetrahedral as usize]
            .as_mut()
            .unwrap()
            .element_scope = ElementScope::AllowList(vec![Element::C]);
        model
    })]
    #[case::lone_pair_scope({
        let mut model = StereoModel::default();
        model.kind_models[StereoKind::Tetrahedral as usize]
            .as_mut()
            .unwrap()
            .lone_pair_scope = ElementScope::Any;
        model
    })]
    #[case::stereo_bond_min_ring_size(StereoModel {
        stereo_bond_min_ring_size: 0,
        ..StereoModel::default()
    })]
    #[case::stereo_bond_e_min_ring_size(StereoModel {
        stereo_bond_e_min_ring_size: 0,
        ..StereoModel::default()
    })]
    fn test_stereo_model_eq_difference(#[case] other: StereoModel) {
        assert_ne!(StereoModel::default(), other);
    }

    #[rstest]
    fn test_stereo_model_default() {
        let mut kind_models = array::from_fn(|_| None);
        kind_models[StereoKind::Tetrahedral as usize] = Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::AllowList(vec![
                Element::P,
                Element::As,
                Element::Sb,
                Element::Bi,
                Element::S,
                Element::Se,
                Element::Te,
            ]),
        });
        kind_models[StereoKind::CisTrans as usize] = Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::Any,
        });

        assert_eq!(
            StereoModel::default(),
            StereoModel {
                kind_models,
                stereo_bond_min_ring_size: 8,
                stereo_bond_e_min_ring_size: 8,
            },
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::tetrahedral(
        StereoKind::Tetrahedral,
        Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::AllowList(vec![
                Element::P, Element::As, Element::Sb, Element::Bi,
                Element::S, Element::Se, Element::Te,
            ]),
        }),
    )]
    #[case::cis_trans(
        StereoKind::CisTrans,
        Some(StereoKindModel {
            element_scope: ElementScope::Any,
            lone_pair_scope: ElementScope::Any,
        }),
    )]
    #[case::axial(StereoKind::Axial, None)]
    #[case::square_planar(StereoKind::SquarePlanar, None)]
    #[case::trigonal_bipyramidal(StereoKind::TrigonalBipyramidal, None)]
    #[case::octahedral(StereoKind::Octahedral, None)]
    fn test_stereo_model_kind_model(
        #[case] kind: StereoKind,
        #[case] expected: Option<StereoKindModel>,
    ) {
        assert_eq!(StereoModel::default().kind_model(kind), expected.as_ref());
    }
}
