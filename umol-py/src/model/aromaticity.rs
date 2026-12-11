//! Python bindings for aromaticity model and operation-configuration values.

use pyo3::prelude::*;
use umol_graph::ops::aromaticity::AromaticityConfig as GraphAromaticityConfig;
use umol_graph::ops::model::{
    AromaticityModel as GraphAromaticityModel, AromaticityRule as GraphAromaticityRule,
    AromaticityTieBreak as GraphAromaticityTieBreak, RingLimits as GraphRingLimits,
};

use super::ElementScope;
use crate::algorithm::{ConnectedComponentsAlgorithm, MaximumIndependentSetAlgorithm};
use crate::ring::RingConfig;

/// Algorithms used to perform aromaticity perception.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AromaticityConfig(GraphAromaticityConfig);

#[pymethods]
impl AromaticityConfig {
    #[new]
    #[pyo3(signature = (*, ring_config=RingConfig::default(), connected_components_algorithm=ConnectedComponentsAlgorithm::Bfs(), maximum_independent_set_algorithm=MaximumIndependentSetAlgorithm::BranchAndBound()))]
    fn new(
        ring_config: RingConfig,
        connected_components_algorithm: ConnectedComponentsAlgorithm,
        maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm,
    ) -> Self {
        Self(GraphAromaticityConfig {
            ring_config: ring_config.to_rust(),
            connected_components_algorithm: connected_components_algorithm.to_rust(),
            maximum_independent_set_algorithm: maximum_independent_set_algorithm.to_rust(),
        })
    }

    /// Ring-perception configuration used during aromaticity search.
    #[getter]
    fn ring_config(&self) -> RingConfig {
        RingConfig::from_rust(self.0.ring_config)
    }

    /// Connected-components algorithm for candidate ring systems.
    #[getter]
    fn connected_components_algorithm(&self) -> ConnectedComponentsAlgorithm {
        ConnectedComponentsAlgorithm::from_rust(self.0.connected_components_algorithm)
    }

    /// Maximum-independent-set algorithm for selecting disjoint aromatic systems.
    #[getter]
    fn maximum_independent_set_algorithm(&self) -> MaximumIndependentSetAlgorithm {
        MaximumIndependentSetAlgorithm::from_rust(self.0.maximum_independent_set_algorithm)
    }

    pub(crate) fn __repr__(&self) -> String {
        format!(
            "AromaticityConfig(ring_config={}, connected_components_algorithm={}, maximum_independent_set_algorithm={})",
            self.ring_config().__repr__(),
            self.connected_components_algorithm().repr(),
            self.maximum_independent_set_algorithm().repr(),
        )
    }
}

impl AromaticityConfig {
    pub(crate) fn from_rust(config: GraphAromaticityConfig) -> Self {
        Self(config)
    }

    pub(crate) fn to_rust(self) -> GraphAromaticityConfig {
        self.0
    }
}

/// Ring-size and fused-ring search bounds for aromaticity perception.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RingLimits(GraphRingLimits);

#[pymethods]
impl RingLimits {
    #[new]
    #[pyo3(signature = (*, min_ring_size=3, max_ring_size=22, include_unions=true, max_ring_count=6, max_unions=10_000))]
    fn new(
        min_ring_size: usize,
        max_ring_size: usize,
        include_unions: bool,
        max_ring_count: usize,
        max_unions: usize,
    ) -> Self {
        Self(GraphRingLimits {
            min_ring_size,
            max_ring_size,
            include_unions,
            max_ring_count,
            max_unions,
        })
    }

    /// Minimum ring size considered for aromaticity.
    #[getter]
    fn min_ring_size(&self) -> usize {
        self.0.min_ring_size
    }

    /// Maximum ring size considered for aromaticity.
    #[getter]
    fn max_ring_size(&self) -> usize {
        self.0.max_ring_size
    }

    /// Whether unions of fused rings are evaluated as candidate aromatic systems.
    #[getter]
    fn include_unions(&self) -> bool {
        self.0.include_unions
    }

    /// Maximum number of base rings combined in a single fused-ring union.
    #[getter]
    fn max_ring_count(&self) -> usize {
        self.0.max_ring_count
    }

    /// Upper bound on total candidate ring unions enumerated.
    #[getter]
    fn max_unions(&self) -> usize {
        self.0.max_unions
    }

    fn __repr__(&self) -> String {
        format!(
            "RingLimits(min_ring_size={}, max_ring_size={}, include_unions={}, max_ring_count={}, max_unions={})",
            self.0.min_ring_size,
            self.0.max_ring_size,
            if self.0.include_unions { "True" } else { "False" },
            self.0.max_ring_count,
            self.0.max_unions,
        )
    }
}

impl RingLimits {
    pub(crate) fn from_rust(limits: &GraphRingLimits) -> Self {
        Self(limits.clone())
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for aggregate model configuration"
    )]
    pub(crate) fn to_rust(&self) -> &GraphRingLimits {
        &self.0
    }
}

/// The aromaticity perception rule and its parameters.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq)]
pub enum AromaticityRule {
    /// Hückel-rule aromaticity over rings within the configured limits.
    #[pyo3(constructor = (*, ring_limits))]
    Hueckel { ring_limits: RingLimits },
    /// Hückel molecular-orbital aromaticity with a stabilization threshold.
    #[pyo3(constructor = (*, stabilization_threshold))]
    Hmo { stabilization_threshold: f64 },
    /// Clar aromaticity over benzenoid sextet rings.
    Clar {},
}

#[pymethods]
impl AromaticityRule {
    pub(crate) fn __repr__(&self) -> String {
        match self {
            Self::Hueckel { ring_limits } => format!(
                "AromaticityRule.Hueckel(ring_limits={})",
                ring_limits.__repr__(),
            ),
            Self::Hmo {
                stabilization_threshold,
            } => format!("AromaticityRule.Hmo(stabilization_threshold={stabilization_threshold})"),
            Self::Clar {} => "AromaticityRule.Clar()".to_owned(),
        }
    }
}

impl AromaticityRule {
    pub(crate) fn from_rust(rule: &GraphAromaticityRule) -> Self {
        match rule {
            GraphAromaticityRule::Hueckel { ring_limits } => Self::Hueckel {
                ring_limits: RingLimits::from_rust(ring_limits),
            },
            GraphAromaticityRule::Hmo {
                stabilization_threshold,
            } => Self::Hmo {
                stabilization_threshold: *stabilization_threshold,
            },
            GraphAromaticityRule::Clar => Self::Clar {},
        }
    }

    pub(crate) fn to_rust(&self) -> GraphAromaticityRule {
        match self {
            Self::Hueckel { ring_limits } => GraphAromaticityRule::Hueckel {
                ring_limits: ring_limits.to_rust().clone(),
            },
            Self::Hmo {
                stabilization_threshold,
            } => GraphAromaticityRule::Hmo {
                stabilization_threshold: *stabilization_threshold,
            },
            Self::Clar {} => GraphAromaticityRule::Clar,
        }
    }
}

/// Disposal policy for structurally distinct valid aromatic assignments.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AromaticityTieBreak {
    /// No structural preference: structurally distinct survivors stay plural.
    Strict,
    /// Claimed-atom count descending, then electron total ascending, then
    /// member sets lexicographic: realize as much of the evidence as the
    /// rule allows while synthesizing as little as possible beyond the
    /// written structure.
    MinElectronCount,
}

#[pymethods]
impl AromaticityTieBreak {
    pub(crate) fn __repr__(&self) -> String {
        match self {
            Self::Strict => "AromaticityTieBreak.Strict".to_owned(),
            Self::MinElectronCount => "AromaticityTieBreak.MinElectronCount".to_owned(),
        }
    }
}

impl AromaticityTieBreak {
    pub(crate) fn from_rust(tie_break: GraphAromaticityTieBreak) -> Self {
        match tie_break {
            GraphAromaticityTieBreak::Strict => Self::Strict,
            GraphAromaticityTieBreak::MinElectronCount => Self::MinElectronCount,
        }
    }

    pub(crate) fn to_rust(self) -> GraphAromaticityTieBreak {
        match self {
            Self::Strict => GraphAromaticityTieBreak::Strict,
            Self::MinElectronCount => GraphAromaticityTieBreak::MinElectronCount,
        }
    }
}

/// Aromaticity model: the participating elements, allowed exocyclic double-bond
/// partners for zero-electron ring contributions, the perception rule, and
/// how structurally distinct valid assignments are disposed of.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq)]
pub struct AromaticityModel {
    /// Elements eligible to participate in aromatic systems.
    #[pyo3(get)]
    pub(crate) element_scope: ElementScope,
    /// Acyclic double-bond partners permitted for zero-electron ring contributions.
    #[pyo3(get)]
    pub(crate) exocyclic_scope: ElementScope,
    /// Aromaticity perception rule and parameters.
    #[pyo3(get)]
    pub(crate) rule: AromaticityRule,
    /// Policy for disposing of structurally distinct valid aromatic assignments.
    #[pyo3(get)]
    pub(crate) tie_break: AromaticityTieBreak,
}

#[pymethods]
impl AromaticityModel {
    #[new]
    #[pyo3(signature = (*, element_scope, exocyclic_scope, rule, tie_break=AromaticityTieBreak::Strict))]
    fn new(
        element_scope: ElementScope,
        exocyclic_scope: ElementScope,
        rule: AromaticityRule,
        tie_break: AromaticityTieBreak,
    ) -> Self {
        Self {
            element_scope,
            exocyclic_scope,
            rule,
            tie_break,
        }
    }

    /// Daylight-style aromaticity preset.
    #[staticmethod]
    fn daylight() -> Self {
        Self::from_rust(&GraphAromaticityModel::daylight())
    }

    /// MDL/CTfile aromaticity preset.
    #[staticmethod]
    fn mdl() -> Self {
        Self::from_rust(&GraphAromaticityModel::mdl())
    }

    /// Permissive aromaticity preset accepting broader ring systems.
    #[staticmethod]
    fn permissive() -> Self {
        Self::from_rust(&GraphAromaticityModel::permissive())
    }

    pub(crate) fn __repr__(&self) -> String {
        format!(
            "AromaticityModel(element_scope={}, exocyclic_scope={}, rule={}, tie_break={})",
            self.element_scope.__repr__(),
            self.exocyclic_scope.__repr__(),
            self.rule.__repr__(),
            self.tie_break.__repr__(),
        )
    }
}

impl AromaticityModel {
    pub(crate) fn from_rust(model: &GraphAromaticityModel) -> Self {
        Self {
            element_scope: ElementScope::from_rust(&model.element_scope),
            exocyclic_scope: ElementScope::from_rust(&model.exocyclic_scope),
            rule: AromaticityRule::from_rust(&model.rule),
            tie_break: AromaticityTieBreak::from_rust(model.tie_break),
        }
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for ChemistryModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> GraphAromaticityModel {
        GraphAromaticityModel {
            element_scope: self.element_scope.to_rust(),
            exocyclic_scope: self.exocyclic_scope.to_rust(),
            rule: self.rule.to_rust(),
            tie_break: self.tie_break.to_rust(),
        }
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_chem::element::Element as ChemElement;
    use umol_graph::ops::aromaticity::AromaticityConfig as GraphAromaticityConfig;
    use umol_graph::ops::model::{
        AromaticityRule as GraphAromaticityRule, ElementScope as GraphElementScope,
    };

    use super::*;
    use crate::convert::TupleItems;

    #[rstest]
    #[case::default(
        RingConfig::default(),
        ConnectedComponentsAlgorithm::Bfs(),
        MaximumIndependentSetAlgorithm::BranchAndBound(),
        GraphAromaticityConfig::default()
    )]
    fn test_aromaticity_config_new(
        #[case] ring_config: RingConfig,
        #[case] connected_components_algorithm: ConnectedComponentsAlgorithm,
        #[case] maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm,
        #[case] expected: GraphAromaticityConfig,
    ) {
        assert_eq!(
            AromaticityConfig::new(
                ring_config,
                connected_components_algorithm,
                maximum_independent_set_algorithm,
            )
            .to_rust(),
            expected
        );
    }

    #[rstest]
    #[case::default(
        AromaticityConfig::default(),
        "AromaticityConfig(ring_config=RingConfig(simple_cycle_algorithm=SimpleCycleEnumerationAlgorithm.ReadTarjan(), relevant_cycle_algorithm=RelevantCycleEnumerationAlgorithm.Vismara()), connected_components_algorithm=ConnectedComponentsAlgorithm.Bfs(), maximum_independent_set_algorithm=MaximumIndependentSetAlgorithm.BranchAndBound())"
    )]
    fn test_aromaticity_config_repr(#[case] config: AromaticityConfig, #[case] expected: &str) {
        assert_eq!(config.__repr__(), expected);
    }

    #[rstest]
    #[case::default(GraphAromaticityConfig::default())]
    fn test_aromaticity_config_from_rust(#[case] config: GraphAromaticityConfig) {
        assert_eq!(AromaticityConfig::from_rust(config).to_rust(), config);
    }

    #[rstest]
    #[case::default(3, 22, true, 6, 10_000, GraphRingLimits::default())]
    #[case::zero(0, 0, false, 0, 0, GraphRingLimits {
        min_ring_size: 0,
        max_ring_size: 0,
        include_unions: false,
        max_ring_count: 0,
        max_unions: 0,
    })]
    #[case::nondefault(5, 18, false, 4, 2_500, GraphRingLimits {
        min_ring_size: 5,
        max_ring_size: 18,
        include_unions: false,
        max_ring_count: 4,
        max_unions: 2_500,
    })]
    fn test_ring_limits_new(
        #[case] min_ring_size: usize,
        #[case] max_ring_size: usize,
        #[case] include_unions: bool,
        #[case] max_ring_count: usize,
        #[case] max_unions: usize,
        #[case] expected: GraphRingLimits,
    ) {
        assert_eq!(
            RingLimits::new(
                min_ring_size,
                max_ring_size,
                include_unions,
                max_ring_count,
                max_unions,
            )
            .0,
            expected
        );
    }

    #[rstest]
    #[case::default(
        RingLimits::new(3, 22, true, 6, 10_000),
        "RingLimits(min_ring_size=3, max_ring_size=22, include_unions=True, max_ring_count=6, max_unions=10000)"
    )]
    #[case::nondefault(
        RingLimits::new(5, 18, false, 4, 2_500),
        "RingLimits(min_ring_size=5, max_ring_size=18, include_unions=False, max_ring_count=4, max_unions=2500)"
    )]
    fn test_ring_limits_repr(#[case] limits: RingLimits, #[case] expected: &str) {
        assert_eq!(limits.__repr__(), expected);
    }

    #[rstest]
    #[case::default(GraphRingLimits::default())]
    #[case::nondefault(GraphRingLimits {
        min_ring_size: 5,
        max_ring_size: 18,
        include_unions: false,
        max_ring_count: 4,
        max_unions: 2_500,
    })]
    fn test_ring_limits_from_rust(#[case] limits: GraphRingLimits) {
        assert_eq!(RingLimits::from_rust(&limits).0, limits);
    }

    #[rstest]
    #[case::default(RingLimits::new(3, 22, true, 6, 10_000))]
    #[case::nondefault(RingLimits::new(5, 18, false, 4, 2_500))]
    fn test_ring_limits_to_rust(#[case] limits: RingLimits) {
        assert_eq!(limits.to_rust(), &limits.0);
    }

    #[rstest]
    fn test_aromaticity_model_daylight() {
        assert_eq!(
            AromaticityModel::daylight(),
            AromaticityModel {
                element_scope: ElementScope::AllowList {
                    elements: TupleItems(vec![
                        ChemElement::C.into(),
                        ChemElement::N.into(),
                        ChemElement::O.into(),
                        ChemElement::S.into(),
                        ChemElement::Se.into(),
                        ChemElement::As.into(),
                    ]),
                },
                exocyclic_scope: ElementScope::AllowList {
                    elements: TupleItems(vec![
                        ChemElement::O.into(),
                        ChemElement::N.into(),
                        ChemElement::S.into(),
                        ChemElement::Se.into(),
                    ]),
                },
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits::new(3, 22, true, 6, 10_000)
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            }
        );
    }

    #[rstest]
    fn test_aromaticity_model_mdl() {
        assert_eq!(
            AromaticityModel::mdl(),
            AromaticityModel {
                element_scope: ElementScope::AllowList {
                    elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
                },
                exocyclic_scope: ElementScope::AllowList {
                    elements: TupleItems(vec![]),
                },
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits::new(6, 22, true, 6, 10_000)
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            }
        );
    }

    #[rstest]
    fn test_aromaticity_model_permissive() {
        assert_eq!(
            AromaticityModel::permissive(),
            AromaticityModel {
                element_scope: ElementScope::Any {},
                exocyclic_scope: ElementScope::Any {},
                rule: AromaticityRule::Hueckel {
                    ring_limits: RingLimits::new(3, 22, true, 6, 10_000)
                },
                tie_break: AromaticityTieBreak::MinElectronCount,
            }
        );
    }

    #[rstest]
    #[case::hueckel(
        AromaticityModel { element_scope: ElementScope::Any {}, exocyclic_scope: ElementScope::Any {}, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::new(4, 18, false, 3, 2_000) }, tie_break: AromaticityTieBreak::Strict },
        "AromaticityModel(element_scope=ElementScope.Any(), exocyclic_scope=ElementScope.Any(), rule=AromaticityRule.Hueckel(ring_limits=RingLimits(min_ring_size=4, max_ring_size=18, include_unions=False, max_ring_count=3, max_unions=2000)), tie_break=AromaticityTieBreak.Strict)"
    )]
    #[case::hmo(
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::O.into()]),
            }, rule: AromaticityRule::Hmo { stabilization_threshold: 0.375 }, tie_break: AromaticityTieBreak::MinElectronCount },
        "AromaticityModel(element_scope=ElementScope.AllowList([Element('C'), Element('N')]), exocyclic_scope=ElementScope.AllowList([Element('O')]), rule=AromaticityRule.Hmo(stabilization_threshold=0.375), tie_break=AromaticityTieBreak.MinElectronCount)"
    )]
    #[case::clar(
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![]),
            }, rule: AromaticityRule::Clar {}, tie_break: AromaticityTieBreak::Strict },
        "AromaticityModel(element_scope=ElementScope.AllowList([Element('C')]), exocyclic_scope=ElementScope.AllowList([]), rule=AromaticityRule.Clar(), tie_break=AromaticityTieBreak.Strict)"
    )]
    fn test_aromaticity_model_repr(#[case] model: AromaticityModel, #[case] expected: &str) {
        assert_eq!(model.__repr__(), expected);
    }

    #[rstest]
    #[case::hueckel(
        GraphAromaticityModel { element_scope: GraphElementScope::Any, exocyclic_scope: GraphElementScope::Any, rule: GraphAromaticityRule::Hueckel { ring_limits: GraphRingLimits {
                min_ring_size: 4,
                max_ring_size: 18,
                include_unions: false,
                max_ring_count: 3,
                max_unions: 2_000,
            } }, tie_break: GraphAromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::Any {}, exocyclic_scope: ElementScope::Any {}, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::new(4, 18, false, 3, 2_000) }, tie_break: AromaticityTieBreak::Strict }
    )]
    #[case::hmo(
        GraphAromaticityModel { element_scope: GraphElementScope::AllowList(vec![ChemElement::C, ChemElement::N]), exocyclic_scope: GraphElementScope::AllowList(vec![ChemElement::O]), rule: GraphAromaticityRule::Hmo { stabilization_threshold: 0.375 }, tie_break: GraphAromaticityTieBreak::MinElectronCount },
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::O.into()]),
            }, rule: AromaticityRule::Hmo { stabilization_threshold: 0.375 }, tie_break: AromaticityTieBreak::MinElectronCount }
    )]
    #[case::clar(
        GraphAromaticityModel { element_scope: GraphElementScope::AllowList(vec![ChemElement::C]), exocyclic_scope: GraphElementScope::AllowList(vec![]), rule: GraphAromaticityRule::Clar, tie_break: GraphAromaticityTieBreak::Strict },
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![]),
            }, rule: AromaticityRule::Clar {}, tie_break: AromaticityTieBreak::Strict }
    )]
    fn test_aromaticity_model_from_rust(
        #[case] model: GraphAromaticityModel,
        #[case] expected: AromaticityModel,
    ) {
        assert_eq!(AromaticityModel::from_rust(&model), expected);
    }

    #[rstest]
    #[case::hueckel(
        AromaticityModel { element_scope: ElementScope::Any {}, exocyclic_scope: ElementScope::Any {}, rule: AromaticityRule::Hueckel { ring_limits: RingLimits::new(4, 18, false, 3, 2_000) }, tie_break: AromaticityTieBreak::Strict },
        GraphAromaticityModel { element_scope: GraphElementScope::Any, exocyclic_scope: GraphElementScope::Any, rule: GraphAromaticityRule::Hueckel { ring_limits: GraphRingLimits {
                min_ring_size: 4,
                max_ring_size: 18,
                include_unions: false,
                max_ring_count: 3,
                max_unions: 2_000,
            } }, tie_break: GraphAromaticityTieBreak::Strict }
    )]
    #[case::hmo(
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::O.into()]),
            }, rule: AromaticityRule::Hmo { stabilization_threshold: 0.375 }, tie_break: AromaticityTieBreak::MinElectronCount },
        GraphAromaticityModel { element_scope: GraphElementScope::AllowList(vec![ChemElement::C, ChemElement::N]), exocyclic_scope: GraphElementScope::AllowList(vec![ChemElement::O]), rule: GraphAromaticityRule::Hmo { stabilization_threshold: 0.375 }, tie_break: GraphAromaticityTieBreak::MinElectronCount }
    )]
    #[case::clar(
        AromaticityModel { element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into()]),
            }, exocyclic_scope: ElementScope::AllowList {
                elements: TupleItems(vec![]),
            }, rule: AromaticityRule::Clar {}, tie_break: AromaticityTieBreak::Strict },
        GraphAromaticityModel { element_scope: GraphElementScope::AllowList(vec![ChemElement::C]), exocyclic_scope: GraphElementScope::AllowList(vec![]), rule: GraphAromaticityRule::Clar, tie_break: GraphAromaticityTieBreak::Strict }
    )]
    fn test_aromaticity_model_to_rust(
        #[case] model: AromaticityModel,
        #[case] expected: GraphAromaticityModel,
    ) {
        assert_eq!(model.to_rust(), expected);
    }
}
