//! Transformation configuration and selection values and the owned stereo iterator.

use std::collections::BTreeSet;

use pyo3::prelude::*;
use umol_graph::ops::transform::{
    AddStereoConfig as GraphAddStereoConfig, EnumerateStereoConfig as GraphEnumerateStereoConfig,
    EnumerateStereoIter as GraphEnumerateStereoIter,
    FoldHydrogensSelection as GraphFoldHydrogensSelection, KekulizeConfig as GraphKekulizeConfig,
    RemoveStereoConfig as GraphRemoveStereoConfig, RemoveStereoMode as GraphRemoveStereoMode,
    UnfoldHydrogensSelection as GraphUnfoldHydrogensSelection,
};
use umol_graph_ir::ir::AtomId as GraphIrAtomId;

use crate::algorithm::{AutomorphismAlgorithm, MaximumMatchingAlgorithm};
use crate::convert::FrozenSetItems;
use crate::molecule::Molecule;
use crate::ring::RingConfig;
use crate::stereo::{StereoConfigurationForm, StereoSelection};

fn extract_atom_ids(
    values: Option<&Bound<'_, PyAny>>,
) -> PyResult<Option<BTreeSet<GraphIrAtomId>>> {
    values
        .map(|values| {
            values
                .try_iter()?
                .map(|value| Ok(GraphIrAtomId(value?.extract::<u32>()?)))
                .collect::<PyResult<_>>()
        })
        .transpose()
}

/// Explicit-hydrogen selection for `Molecule.fold_hydrogens` and `Molecule.fold_hydrogens_into`.
///
/// None is unrestricted; an empty collection selects nothing. Atom IDs are checked
/// against a molecule during transformation, not during construction.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FoldHydrogensSelection(GraphFoldHydrogensSelection);

#[pymethods]
impl FoldHydrogensSelection {
    #[new]
    #[pyo3(signature = (*, hydrogens=None))]
    fn new(hydrogens: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        Ok(Self::from_rust(GraphFoldHydrogensSelection {
            hydrogens: extract_atom_ids(hydrogens)?,
        }))
    }

    /// Selected explicit hydrogen atom IDs, or `None` when unrestricted.
    #[getter]
    fn hydrogens(&self) -> Option<FrozenSetItems<BTreeSet<u32>>> {
        self.to_rust()
            .hydrogens
            .as_ref()
            .map(|values| values.iter().map(|atom| atom.0).collect())
    }

    /// Test whether an atom ID belongs to this selection without looking up a molecule.
    fn matches(&self, atom: u32) -> bool {
        self.to_rust().matches(GraphIrAtomId(atom))
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "FoldHydrogensSelection(hydrogens={})",
            self.hydrogens()
                .into_pyobject(py)?
                .repr()?
                .extract::<String>()?
        ))
    }
}

impl FoldHydrogensSelection {
    pub(crate) fn from_rust(selection: GraphFoldHydrogensSelection) -> Self {
        Self(selection)
    }

    pub(crate) fn to_rust(&self) -> &GraphFoldHydrogensSelection {
        &self.0
    }
}

/// Partner-atom selection for `Molecule.unfold_hydrogens` and `Molecule.unfold_hydrogens_into`.
///
/// None is unrestricted; an empty collection selects nothing. Atom IDs are checked
/// against a molecule during transformation, not during construction.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UnfoldHydrogensSelection(GraphUnfoldHydrogensSelection);

#[pymethods]
impl UnfoldHydrogensSelection {
    #[new]
    #[pyo3(signature = (*, partners=None))]
    fn new(partners: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        Ok(Self::from_rust(GraphUnfoldHydrogensSelection {
            partners: extract_atom_ids(partners)?,
        }))
    }

    /// Selected partner atom IDs, or `None` when unrestricted.
    #[getter]
    fn partners(&self) -> Option<FrozenSetItems<BTreeSet<u32>>> {
        self.to_rust()
            .partners
            .as_ref()
            .map(|values| values.iter().map(|atom| atom.0).collect())
    }

    /// Test whether an atom ID belongs to this selection without looking up a molecule.
    fn matches(&self, atom: u32) -> bool {
        self.to_rust().matches(GraphIrAtomId(atom))
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "UnfoldHydrogensSelection(partners={})",
            self.partners()
                .into_pyobject(py)?
                .repr()?
                .extract::<String>()?
        ))
    }
}

impl UnfoldHydrogensSelection {
    pub(crate) fn from_rust(selection: GraphUnfoldHydrogensSelection) -> Self {
        Self(selection)
    }

    pub(crate) fn to_rust(&self) -> &GraphUnfoldHydrogensSelection {
        &self.0
    }
}

/// Operational configuration for kekulization.
///
/// The algorithm is immutable and defaults to Edmonds, matching the Rust default.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct KekulizeConfig(GraphKekulizeConfig);

#[pymethods]
impl KekulizeConfig {
    #[new]
    #[pyo3(signature = (*, algorithm=MaximumMatchingAlgorithm::Edmonds()))]
    fn new(algorithm: MaximumMatchingAlgorithm) -> Self {
        Self::from_rust(GraphKekulizeConfig::new(algorithm.to_rust()))
    }

    /// Maximum-matching algorithm used during kekulization.
    #[getter]
    fn algorithm(&self) -> MaximumMatchingAlgorithm {
        MaximumMatchingAlgorithm::from_rust(self.0.algorithm)
    }

    fn __repr__(&self) -> String {
        format!("KekulizeConfig(algorithm={})", self.algorithm().repr())
    }
}

impl KekulizeConfig {
    pub(crate) fn from_rust(config: GraphKekulizeConfig) -> Self {
        Self(config)
    }

    pub(crate) fn to_rust(self) -> GraphKekulizeConfig {
        self.0
    }
}

/// Which stored configuration states stereo removal accepts.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemoveStereoMode {
    All,
    Undetermined,
}

#[pymethods]
impl RemoveStereoMode {
    /// Test the stored configuration without classification or resolution.
    fn matches(&self, py: Python<'_>, configuration: &StereoConfigurationForm) -> bool {
        self.to_rust().matches(&configuration.to_rust(py))
    }

    fn __repr__(&self) -> String {
        format!("RemoveStereoMode.{self:?}")
    }
}

impl RemoveStereoMode {
    pub(crate) fn from_rust(mode: GraphRemoveStereoMode) -> Self {
        match mode {
            GraphRemoveStereoMode::All => Self::All,
            GraphRemoveStereoMode::Undetermined => Self::Undetermined,
        }
    }
    pub(crate) fn to_rust(self) -> GraphRemoveStereoMode {
        match self {
            Self::All => GraphRemoveStereoMode::All,
            Self::Undetermined => GraphRemoveStereoMode::Undetermined,
        }
    }
}

/// Immutable operational configuration corresponding to Rust AddStereoConfig.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AddStereoConfig(GraphAddStereoConfig);

#[pymethods]
impl AddStereoConfig {
    #[new]
    #[pyo3(signature = (*, selection=None, automorphism_algorithm=AutomorphismAlgorithm::TrailIr(), ring_config=None, max_classification_trials=4096))]
    fn new(
        selection: Option<&StereoSelection>,
        automorphism_algorithm: AutomorphismAlgorithm,
        ring_config: Option<RingConfig>,
        max_classification_trials: u32,
    ) -> Self {
        Self::from_rust(GraphAddStereoConfig {
            selection: selection.map_or_else(
                || GraphAddStereoConfig::default().selection,
                |value| value.to_rust().clone(),
            ),
            automorphism_algorithm: automorphism_algorithm.to_rust(),
            ring_config: ring_config.unwrap_or_default().to_rust(),
            max_classification_trials,
        })
    }

    /// Stereo-site selection filter for addition.
    #[getter]
    fn selection(&self) -> StereoSelection {
        StereoSelection::from_rust(self.to_rust().selection.clone())
    }

    /// Automorphism algorithm used for site classification.
    #[getter]
    fn automorphism_algorithm(&self) -> AutomorphismAlgorithm {
        AutomorphismAlgorithm::from_rust(self.to_rust().automorphism_algorithm)
    }

    /// Ring-perception configuration used for stereo site analysis.
    #[getter]
    fn ring_config(&self) -> RingConfig {
        RingConfig::from_rust(self.to_rust().ring_config)
    }

    /// Upper bound on symmetry-classification trials per site.
    #[getter]
    fn max_classification_trials(&self) -> u32 {
        self.to_rust().max_classification_trials
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "AddStereoConfig(selection={}, automorphism_algorithm={}, ring_config={}, max_classification_trials={})",
            self.selection().__repr__(py)?,
            self.automorphism_algorithm().repr(),
            self.ring_config().__repr__(),
            self.max_classification_trials(),
        ))
    }
}

impl AddStereoConfig {
    pub(crate) fn from_rust(config: GraphAddStereoConfig) -> Self {
        Self(config)
    }
    pub(crate) fn to_rust(&self) -> &GraphAddStereoConfig {
        &self.0
    }
}

/// Immutable operational configuration corresponding to Rust RemoveStereoConfig.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RemoveStereoConfig(GraphRemoveStereoConfig);

#[pymethods]
impl RemoveStereoConfig {
    #[new]
    #[pyo3(signature = (*, selection=None, mode=RemoveStereoMode::All, automorphism_algorithm=AutomorphismAlgorithm::TrailIr(), max_classification_trials=4096))]
    fn new(
        selection: Option<&StereoSelection>,
        mode: RemoveStereoMode,
        automorphism_algorithm: AutomorphismAlgorithm,
        max_classification_trials: u32,
    ) -> Self {
        Self::from_rust(GraphRemoveStereoConfig {
            selection: selection.map_or_else(
                || GraphRemoveStereoConfig::default().selection,
                |value| value.to_rust().clone(),
            ),
            mode: mode.to_rust(),
            automorphism_algorithm: automorphism_algorithm.to_rust(),
            max_classification_trials,
        })
    }

    /// Stereo-site selection filter for removal.
    #[getter]
    fn selection(&self) -> StereoSelection {
        StereoSelection::from_rust(self.to_rust().selection.clone())
    }

    /// Automorphism algorithm used for site classification.
    #[getter]
    fn automorphism_algorithm(&self) -> AutomorphismAlgorithm {
        AutomorphismAlgorithm::from_rust(self.to_rust().automorphism_algorithm)
    }

    /// Stored configuration states eligible for removal.
    #[getter]
    fn mode(&self) -> RemoveStereoMode {
        RemoveStereoMode::from_rust(self.to_rust().mode)
    }

    /// Upper bound on symmetry-classification trials per site.
    #[getter]
    fn max_classification_trials(&self) -> u32 {
        self.to_rust().max_classification_trials
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("RemoveStereoConfig(selection={}, mode=RemoveStereoMode.{:?}, automorphism_algorithm={}, max_classification_trials={})", self.selection().__repr__(py)?, self.mode(), self.automorphism_algorithm().repr(), self.max_classification_trials()))
    }
}

impl RemoveStereoConfig {
    pub(crate) fn from_rust(config: GraphRemoveStereoConfig) -> Self {
        Self(config)
    }
    pub(crate) fn to_rust(&self) -> &GraphRemoveStereoConfig {
        &self.0
    }
}

/// Immutable operational configuration corresponding to Rust EnumerateStereoConfig.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct EnumerateStereoConfig(GraphEnumerateStereoConfig);

#[pymethods]
impl EnumerateStereoConfig {
    #[new]
    #[pyo3(signature = (*, selection=None, automorphism_algorithm=AutomorphismAlgorithm::TrailIr(), max_classification_trials=4096))]
    fn new(
        selection: Option<&StereoSelection>,
        automorphism_algorithm: AutomorphismAlgorithm,
        max_classification_trials: u32,
    ) -> Self {
        Self::from_rust(GraphEnumerateStereoConfig {
            selection: selection.map_or_else(
                || GraphEnumerateStereoConfig::default().selection,
                |value| value.to_rust().clone(),
            ),
            automorphism_algorithm: automorphism_algorithm.to_rust(),
            max_classification_trials,
        })
    }

    /// Stereo-site selection filter for enumeration.
    #[getter]
    fn selection(&self) -> StereoSelection {
        StereoSelection::from_rust(self.to_rust().selection.clone())
    }

    /// Automorphism algorithm used for site classification.
    #[getter]
    fn automorphism_algorithm(&self) -> AutomorphismAlgorithm {
        AutomorphismAlgorithm::from_rust(self.to_rust().automorphism_algorithm)
    }

    /// Upper bound on symmetry-classification trials per site.
    #[getter]
    fn max_classification_trials(&self) -> u32 {
        self.to_rust().max_classification_trials
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "EnumerateStereoConfig(selection={}, automorphism_algorithm={}, max_classification_trials={})",
            self.selection().__repr__(py)?,
            self.automorphism_algorithm().repr(),
            self.max_classification_trials(),
        ))
    }
}

impl EnumerateStereoConfig {
    pub(crate) fn from_rust(config: GraphEnumerateStereoConfig) -> Self {
        Self(config)
    }
    pub(crate) fn to_rust(&self) -> &GraphEnumerateStereoConfig {
        &self.0
    }
}

#[pyclass(skip_from_py_object, module = "umol")]
pub(crate) struct EnumerateStereoIter {
    inner: GraphEnumerateStereoIter,
}

impl EnumerateStereoIter {
    pub(crate) fn from_rust(inner: GraphEnumerateStereoIter) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl EnumerateStereoIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    fn __next__(&mut self) -> Option<Molecule> {
        self.inner.next().map(Molecule::from_rust)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use rstest::rstest;
    use umol_graph::ops::stereo::{
        StereoSelection as GraphStereoSelection, StereoSite as GraphStereoSite,
    };
    use umol_graph::ops::transform::MaximumMatchingAlgorithm as GraphMaximumMatchingAlgorithm;
    use umol_graph_ir::ir::{
        BondId as GraphIrBondId, StereoKind as GraphIrStereoKind,
        StereogenicSiteKind as GraphIrStereogenicSiteKind,
    };

    use super::*;

    #[rstest]
    #[case::unrestricted(GraphFoldHydrogensSelection::default(), None, true, true)]
    #[case::empty(
        GraphFoldHydrogensSelection {
            hydrogens: Some(BTreeSet::new()),
        },
        Some(BTreeSet::new()),
        false,
        false,
    )]
    #[case::selected(
        GraphFoldHydrogensSelection {
            hydrogens: Some(BTreeSet::from([GraphIrAtomId(1), GraphIrAtomId(4)])),
        },
        Some(BTreeSet::from([1, 4])),
        true,
        false,
    )]
    fn test_fold_hydrogens_selection_from_rust(
        #[case] selection: GraphFoldHydrogensSelection,
        #[case] expected_hydrogens: Option<BTreeSet<u32>>,
        #[case] matches_1: bool,
        #[case] matches_2: bool,
    ) {
        let bound = FoldHydrogensSelection::from_rust(selection.clone());
        assert_eq!(bound.to_rust(), &selection);
        assert_eq!(bound.hydrogens().map(|items| items.0), expected_hydrogens);
        assert_eq!(bound.matches(1), matches_1);
        assert_eq!(bound.matches(2), matches_2);
    }

    #[rstest]
    #[case::unrestricted(GraphUnfoldHydrogensSelection::default(), None, true, true)]
    #[case::empty(
        GraphUnfoldHydrogensSelection {
            partners: Some(BTreeSet::new()),
        },
        Some(BTreeSet::new()),
        false,
        false,
    )]
    #[case::selected(
        GraphUnfoldHydrogensSelection {
            partners: Some(BTreeSet::from([GraphIrAtomId(1), GraphIrAtomId(4)])),
        },
        Some(BTreeSet::from([1, 4])),
        true,
        false,
    )]
    fn test_unfold_hydrogens_selection_from_rust(
        #[case] selection: GraphUnfoldHydrogensSelection,
        #[case] expected_partners: Option<BTreeSet<u32>>,
        #[case] matches_1: bool,
        #[case] matches_2: bool,
    ) {
        let bound = UnfoldHydrogensSelection::from_rust(selection.clone());
        assert_eq!(bound.to_rust(), &selection);
        assert_eq!(bound.partners().map(|items| items.0), expected_partners);
        assert_eq!(bound.matches(1), matches_1);
        assert_eq!(bound.matches(2), matches_2);
    }

    #[rstest]
    #[case::edmonds(GraphKekulizeConfig::default(), MaximumMatchingAlgorithm::Edmonds())]
    #[case::hopcroft_karp(
        GraphKekulizeConfig::new(GraphMaximumMatchingAlgorithm::HopcroftKarp),
        MaximumMatchingAlgorithm::HopcroftKarp()
    )]
    fn test_kekulize_config_from_rust(
        #[case] config: GraphKekulizeConfig,
        #[case] expected_algorithm: MaximumMatchingAlgorithm,
    ) {
        let bound = KekulizeConfig::from_rust(config);
        assert_eq!(bound.algorithm(), expected_algorithm);
        assert_eq!(bound.to_rust(), config);
    }

    #[rstest]
    #[case::unrestricted(GraphStereoSelection::default())]
    #[case::empty(GraphStereoSelection { sites: Some(BTreeSet::new()), kinds: Some(BTreeSet::new()), stereogenic_site_kinds: Some(BTreeSet::new()) })]
    #[case::selected(GraphStereoSelection {
        sites: Some(BTreeSet::from([GraphStereoSite::Bond(GraphIrBondId(3))])),
        kinds: Some(BTreeSet::from([GraphIrStereoKind::SquarePlanar])),
        stereogenic_site_kinds: Some(BTreeSet::from([GraphIrStereogenicSiteKind::Prostereogenic])),
    })]
    fn test_add_stereo_config_from_rust(
        #[case] selection: GraphStereoSelection,
        #[values(1, 8, 25)] max_classification_trials: u32,
    ) {
        let config = GraphAddStereoConfig {
            selection: selection.clone(),
            max_classification_trials,
            ..Default::default()
        };
        let bound = AddStereoConfig::from_rust(config.clone());
        assert_eq!(bound.to_rust(), &config);
        assert_eq!(bound.selection().to_rust(), &selection);
        assert_eq!(
            bound.automorphism_algorithm().to_rust(),
            config.automorphism_algorithm
        );
        assert_eq!(bound.ring_config().to_rust(), config.ring_config);
        assert_eq!(bound.max_classification_trials(), max_classification_trials);
    }

    #[rstest]
    #[case::unrestricted(GraphStereoSelection::default())]
    #[case::empty(GraphStereoSelection { sites: Some(BTreeSet::new()), kinds: Some(BTreeSet::new()), stereogenic_site_kinds: Some(BTreeSet::new()) })]
    #[case::selected(GraphStereoSelection {
        sites: Some(BTreeSet::from([GraphStereoSite::Bond(GraphIrBondId(3))])),
        kinds: Some(BTreeSet::from([GraphIrStereoKind::SquarePlanar])),
        stereogenic_site_kinds: Some(BTreeSet::from([GraphIrStereogenicSiteKind::Prostereogenic])),
    })]
    fn test_remove_stereo_config_from_rust(
        #[case] selection: GraphStereoSelection,
        #[values(1, 8, 25)] max_classification_trials: u32,
    ) {
        let config = GraphRemoveStereoConfig {
            selection: selection.clone(),
            mode: GraphRemoveStereoMode::Undetermined,
            max_classification_trials,
            ..Default::default()
        };
        let bound = RemoveStereoConfig::from_rust(config.clone());
        assert_eq!(bound.to_rust(), &config);
        assert_eq!(bound.selection().to_rust(), &selection);
        assert_eq!(
            bound.automorphism_algorithm().to_rust(),
            config.automorphism_algorithm
        );
        assert_eq!(bound.mode().to_rust(), config.mode);
        assert_eq!(bound.max_classification_trials(), max_classification_trials);
    }

    #[rstest]
    #[case::unrestricted(GraphStereoSelection::default())]
    #[case::empty(GraphStereoSelection { sites: Some(BTreeSet::new()), kinds: Some(BTreeSet::new()), stereogenic_site_kinds: Some(BTreeSet::new()) })]
    #[case::selected(GraphStereoSelection {
        sites: Some(BTreeSet::from([GraphStereoSite::Bond(GraphIrBondId(3))])),
        kinds: Some(BTreeSet::from([GraphIrStereoKind::SquarePlanar])),
        stereogenic_site_kinds: Some(BTreeSet::from([GraphIrStereogenicSiteKind::Prostereogenic])),
    })]
    fn test_enumerate_stereo_config_from_rust(
        #[case] selection: GraphStereoSelection,
        #[values(1, 8, 25)] max_classification_trials: u32,
    ) {
        let config = GraphEnumerateStereoConfig {
            selection: selection.clone(),
            max_classification_trials,
            ..Default::default()
        };
        let bound = EnumerateStereoConfig::from_rust(config.clone());
        assert_eq!(bound.to_rust(), &config);
        assert_eq!(bound.max_classification_trials(), max_classification_trials);
        assert_eq!(bound.selection().to_rust(), &selection);
        assert_eq!(
            bound.automorphism_algorithm().to_rust(),
            config.automorphism_algorithm
        );
    }
}
