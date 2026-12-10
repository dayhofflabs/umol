//! Exact and form-valued unpaired-electron representations.
#![allow(clippy::absolute_paths)] // the `#[pyclass(hash)]` macro expands to absolute paths

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use umol_chem::spin::{SpinState as ChemSpinState, UnpairedElectrons as ChemUnpairedElectrons};
use umol_graph_ir::ir::{
    AsLit, UnpairedElectronsForm as GraphIrUnpairedElectronsForm,
    UnpairedElectronsUpdate as GraphIrUnpairedElectronsUpdate,
};

use crate::convert::{hash_rust, into_py_variant};
use crate::lattice::impl_py_lattice;
use crate::num::{NumForm, NumLike};

/// Exact unpaired-electron count and spin multiplicity without physical validation.
#[pyclass(eq, hash, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct UnpairedElectrons(ChemUnpairedElectrons);

#[pymethods]
impl UnpairedElectrons {
    #[new]
    fn new(count: i64, multiplicity: i64) -> Self {
        Self::from_rust(ChemUnpairedElectrons {
            count,
            multiplicity,
        })
    }

    /// Number of unpaired electrons.
    #[getter]
    fn count(&self) -> i64 {
        self.0.count
    }

    /// Spin multiplicity (`2S + 1`).
    #[getter]
    fn multiplicity(&self) -> i64 {
        self.0.multiplicity
    }

    fn __repr__(&self) -> String {
        let unpaired_electrons = self.to_rust();
        format!(
            "UnpairedElectrons(count={}, multiplicity={})",
            unpaired_electrons.count, unpaired_electrons.multiplicity,
        )
    }
}

impl UnpairedElectrons {
    pub(crate) fn from_rust(unpaired_electrons: ChemUnpairedElectrons) -> Self {
        Self(unpaired_electrons)
    }

    pub(crate) fn to_rust(self) -> ChemUnpairedElectrons {
        self.0
    }
}

/// A physically valid unpaired-electron count and spin multiplicity.
#[pyclass(eq, hash, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SpinState(ChemSpinState);

#[pymethods]
impl SpinState {
    #[new]
    #[pyo3(signature = (*, unpaired_electrons, multiplicity))]
    fn new(unpaired_electrons: i64, multiplicity: i64) -> PyResult<Self> {
        ChemSpinState::try_from(ChemUnpairedElectrons {
            count: unpaired_electrons,
            multiplicity,
        })
        .map(Self::from_rust)
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Number of unpaired electrons.
    #[getter]
    fn unpaired_electrons(&self) -> u8 {
        self.0.unpaired_electrons()
    }

    /// Spin multiplicity (`2S + 1`).
    #[getter]
    fn multiplicity(&self) -> u8 {
        self.0.multiplicity().into()
    }

    fn __repr__(&self) -> String {
        let spin_state = self.to_rust();
        format!(
            "SpinState(unpaired_electrons={}, multiplicity={})",
            spin_state.unpaired_electrons(),
            u8::from(spin_state.multiplicity()),
        )
    }
}

impl SpinState {
    pub(crate) fn from_rust(spin_state: ChemSpinState) -> Self {
        Self(spin_state)
    }

    pub(crate) fn to_rust(self) -> ChemSpinState {
        self.0
    }
}

/// Unpaired-electron count and multiplicity as independent value fields.
#[pyclass(module = "umol")]
pub struct UnpairedElectronsForm {
    /// Unpaired-electron count form.
    #[pyo3(get)]
    count: Py<NumForm>,
    /// Spin-multiplicity (`2S + 1`) form.
    #[pyo3(get)]
    multiplicity: Py<NumForm>,
}

#[pymethods]
impl UnpairedElectronsForm {
    #[new]
    fn new(py: Python<'_>, count: NumLike, multiplicity: NumLike) -> PyResult<Self> {
        Ok(UnpairedElectronsForm {
            count: count.to_py(py)?,
            multiplicity: multiplicity.to_py(py)?,
        })
    }

    /// Return the exact pair when both component expressions are literal.
    fn as_lit(&self, py: Python<'_>) -> Option<UnpairedElectrons> {
        Some(UnpairedElectrons::from_rust(self.to_rust(py).as_lit()?))
    }

    fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "UnpairedElectronsForm({}, {})",
            self.count.bind(py).as_any().repr()?.extract::<String>()?,
            self.multiplicity
                .bind(py)
                .as_any()
                .repr()?
                .extract::<String>()?,
        ))
    }
}

impl UnpairedElectronsForm {
    pub(crate) fn from_rust(
        py: Python<'_>,
        form: &GraphIrUnpairedElectronsForm,
    ) -> PyResult<UnpairedElectronsForm> {
        Ok(UnpairedElectronsForm {
            count: into_py_variant(py, NumForm::from_rust(py, &form.count)?)?,
            multiplicity: into_py_variant(py, NumForm::from_rust(py, &form.multiplicity)?)?,
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrUnpairedElectronsForm {
        GraphIrUnpairedElectronsForm {
            count: self.count.bind(py).borrow().to_rust(py),
            multiplicity: self.multiplicity.bind(py).borrow().to_rust(py),
        }
    }
}

impl_py_lattice!(
    UnpairedElectronsForm,
    GraphIrUnpairedElectronsForm,
    |value: &UnpairedElectronsForm, py: Python<'_>| -> PyResult<GraphIrUnpairedElectronsForm> {
        Ok(value.to_rust(py))
    },
    |py: Python<'_>, value: GraphIrUnpairedElectronsForm| -> PyResult<UnpairedElectronsForm> {
        UnpairedElectronsForm::from_rust(py, &value)
    }
);

/// Independent updates to the unpaired-electron count and multiplicity.
///
/// `None` leaves a component unchanged. A `NumForm`, including
/// `NumForm.Undetermined()`, sets that component exactly.
#[pyclass(module = "umol")]
pub struct UnpairedElectronsUpdate {
    count: Option<Py<NumForm>>,
    multiplicity: Option<Py<NumForm>>,
}

#[pymethods]
impl UnpairedElectronsUpdate {
    #[new]
    #[pyo3(signature = (*, count=None, multiplicity=None))]
    fn new(
        py: Python<'_>,
        count: Option<NumLike>,
        multiplicity: Option<NumLike>,
    ) -> PyResult<Self> {
        Self::from_rust(
            py,
            &GraphIrUnpairedElectronsUpdate {
                count: count.map(|value| value.to_rust(py)),
                multiplicity: multiplicity.map(|value| value.to_rust(py)),
            },
        )
    }

    /// Unpaired-electron count update, or `None` to leave unchanged.
    #[getter]
    fn count(&self, py: Python<'_>) -> Option<Py<NumForm>> {
        self.count.as_ref().map(|value| value.clone_ref(py))
    }

    /// Spin-multiplicity update, or `None` to leave unchanged.
    #[getter]
    fn multiplicity(&self, py: Python<'_>) -> Option<Py<NumForm>> {
        self.multiplicity.as_ref().map(|value| value.clone_ref(py))
    }

    fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let count = match &self.count {
            Some(value) => value.bind(py).as_any().repr()?.extract::<String>()?,
            None => "None".to_string(),
        };
        let multiplicity = match &self.multiplicity {
            Some(value) => value.bind(py).as_any().repr()?.extract::<String>()?,
            None => "None".to_string(),
        };
        Ok(format!(
            "UnpairedElectronsUpdate(count={count}, multiplicity={multiplicity})"
        ))
    }
}

impl UnpairedElectronsUpdate {
    pub(crate) fn from_rust(
        py: Python<'_>,
        update: &GraphIrUnpairedElectronsUpdate,
    ) -> PyResult<Self> {
        Ok(Self {
            count: update
                .count
                .as_ref()
                .map(|value| {
                    NumForm::from_rust(py, value).and_then(|value| into_py_variant(py, value))
                })
                .transpose()?,
            multiplicity: update
                .multiplicity
                .as_ref()
                .map(|value| {
                    NumForm::from_rust(py, value).and_then(|value| into_py_variant(py, value))
                })
                .transpose()?,
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrUnpairedElectronsUpdate {
        GraphIrUnpairedElectronsUpdate {
            count: self
                .count
                .as_ref()
                .map(|value| value.bind(py).borrow().to_rust(py)),
            multiplicity: self
                .multiplicity
                .as_ref()
                .map(|value| value.bind(py).borrow().to_rust(py)),
        }
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_chem::spin::{
        SpinMultiplicity, SpinState as ChemSpinState, UnpairedElectrons as ChemUnpairedElectrons,
    };
    use umol_graph_ir::ir::{
        NumForm as GraphIrNumForm, UnpairedElectronsForm as GraphIrUnpairedElectronsForm,
        UnpairedElectronsUpdate as GraphIrUnpairedElectronsUpdate,
    };

    use super::*;

    #[rstest]
    #[case::closed_shell(ChemUnpairedElectrons { count: 0, multiplicity: 1 })]
    #[case::open_shell(ChemUnpairedElectrons { count: 2, multiplicity: 3 })]
    #[case::physics_invalid(ChemUnpairedElectrons { count: -1, multiplicity: 0 })]
    fn test_unpaired_electrons_roundtrip(#[case] unpaired_electrons: ChemUnpairedElectrons) {
        assert_eq!(
            UnpairedElectrons::from_rust(unpaired_electrons).to_rust(),
            unpaired_electrons,
        );
    }

    #[rstest]
    #[case::closed_shell(ChemSpinState::closed_shell())]
    #[case::doublet(ChemSpinState::new(1, SpinMultiplicity::DOUBLET).unwrap())]
    #[case::open_shell_singlet(ChemSpinState::new(2, SpinMultiplicity::SINGLET).unwrap())]
    #[case::triplet(ChemSpinState::new(2, SpinMultiplicity::TRIPLET).unwrap())]
    fn test_spin_state_roundtrip(#[case] spin_state: ChemSpinState) {
        assert_eq!(SpinState::from_rust(spin_state).to_rust(), spin_state);
    }

    #[rstest]
    #[case::complete(
        GraphIrUnpairedElectronsForm {
            count: GraphIrNumForm::Lit(2),
            multiplicity: GraphIrNumForm::Lit(3),
        },
        Some(ChemUnpairedElectrons { count: 2, multiplicity: 3 }),
    )]
    #[case::physics_invalid(
        GraphIrUnpairedElectronsForm {
            count: GraphIrNumForm::Lit(2),
            multiplicity: GraphIrNumForm::Lit(2),
        },
        Some(ChemUnpairedElectrons { count: 2, multiplicity: 2 }),
    )]
    #[case::count_partial(
        GraphIrUnpairedElectronsForm {
            count: GraphIrNumForm::Undetermined,
            multiplicity: GraphIrNumForm::Lit(3),
        },
        None,
    )]
    #[case::multiplicity_partial(
        GraphIrUnpairedElectronsForm {
            count: GraphIrNumForm::Lit(2),
            multiplicity: GraphIrNumForm::Undetermined,
        },
        None,
    )]
    fn test_unpaired_electrons_form_as_lit(
        #[case] form: GraphIrUnpairedElectronsForm,
        #[case] expected: Option<ChemUnpairedElectrons>,
    ) {
        Python::attach(|py| {
            let form = UnpairedElectronsForm::from_rust(py, &form).unwrap();
            assert_eq!(form.as_lit(py).map(UnpairedElectrons::to_rust), expected);
        });
    }

    #[rstest]
    #[case::complete(GraphIrUnpairedElectronsForm {
        count: GraphIrNumForm::Lit(1),
        multiplicity: GraphIrNumForm::Lit(2),
    })]
    #[case::physics_invalid(GraphIrUnpairedElectronsForm {
        count: GraphIrNumForm::Lit(2),
        multiplicity: GraphIrNumForm::Lit(2),
    })]
    #[case::partial(GraphIrUnpairedElectronsForm {
        count: GraphIrNumForm::Undetermined,
        multiplicity: GraphIrNumForm::Undetermined,
    })]
    fn test_unpaired_electrons_form_roundtrip(#[case] form: GraphIrUnpairedElectronsForm) {
        Python::attach(|py| {
            assert_eq!(
                UnpairedElectronsForm::from_rust(py, &form)
                    .unwrap()
                    .to_rust(py),
                form
            );
        });
    }

    #[rstest]
    #[case::empty(GraphIrUnpairedElectronsUpdate::default())]
    #[case::single(GraphIrUnpairedElectronsUpdate {
        count: Some(GraphIrNumForm::Lit(2)),
        multiplicity: None,
    })]
    #[case::both(GraphIrUnpairedElectronsUpdate {
        count: Some(GraphIrNumForm::Lit(2)),
        multiplicity: Some(GraphIrNumForm::Lit(3)),
    })]
    #[case::explicit_undetermined(GraphIrUnpairedElectronsUpdate {
        count: Some(GraphIrNumForm::Undetermined),
        multiplicity: Some(GraphIrNumForm::Undetermined),
    })]
    fn test_unpaired_electrons_update_roundtrip(#[case] update: GraphIrUnpairedElectronsUpdate) {
        Python::attach(|py| {
            assert_eq!(
                UnpairedElectronsUpdate::from_rust(py, &update)
                    .unwrap()
                    .to_rust(py),
                update,
            );
        });
    }
}
