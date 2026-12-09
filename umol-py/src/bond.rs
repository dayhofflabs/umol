//! Owned bond forms and molecule-backed bond views.

use std::str::FromStr;
use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use umol_graph_ir::ir::{
    AtomId as GraphIrAtomId, BondConstraintForm as GraphIrBondConstraintForm,
    BondForm as GraphIrBondForm, BondId as GraphIrBondId, BondUpdate as GraphIrBondUpdate,
    Molecule as GraphIrMolecule,
};

use crate::constraint::bond::{
    bond_constraints_asdict, BondConstraintsForm, BondConstraintsLike, BondConstraintsStorage,
    BondConstraintsView,
};
use crate::convert::hash_rust;
use crate::entity::EntityForm;
use crate::error::parse_error;
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};
use crate::spin::{UnpairedElectronsForm, UnpairedElectronsUpdate};

/// Attribute updates for a localized bond.
#[pyclass(frozen, skip_from_py_object, module = "umol")]
#[derive(Clone)]
pub struct BondUpdate(GraphIrBondUpdate);

#[pymethods]
impl BondUpdate {
    #[new]
    #[pyo3(signature = (*, order=None, charge=None, unpaired_electrons=None, constraints=None))]
    fn new(
        py: Python<'_>,
        order: Option<NumLike>,
        charge: Option<NumLike>,
        unpaired_electrons: Option<PyRef<'_, UnpairedElectronsUpdate>>,
        constraints: Option<BondConstraintsLike>,
    ) -> PyResult<Self> {
        Ok(Self::from_rust(&GraphIrBondUpdate {
            order: order.map(|value| value.to_rust(py)),
            charge: charge.map(|value| value.to_rust(py)),
            unpaired_electrons: unpaired_electrons
                .map(|value| value.to_rust(py))
                .unwrap_or_default(),
            constraints: constraints
                .map(|value| value.to_rust(py))
                .transpose()?
                .unwrap_or_default(),
        }))
    }

    /// Parse a bond-update DSL string into a `BondUpdate`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrBondUpdate::from_str(s)
            .map(Self)
            .map_err(parse_error)
    }

    fn __str__(&self) -> String {
        self.0.to_string()
    }

    fn __repr__(&self) -> String {
        format!("BondUpdate.parse('{}')", self.0)
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    /// Bond-order update, or `None` to leave unchanged.
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<Option<NumForm>> {
        self.0
            .order
            .as_ref()
            .map(|value| NumForm::from_rust(py, value))
            .transpose()
    }

    /// Formal-charge update on the bond, or `None` to leave unchanged.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<Option<NumForm>> {
        self.0
            .charge
            .as_ref()
            .map(|value| NumForm::from_rust(py, value))
            .transpose()
    }

    /// Unpaired-electron and spin-multiplicity update on the bond.
    #[getter]
    fn unpaired_electrons(&self, py: Python<'_>) -> PyResult<UnpairedElectronsUpdate> {
        UnpairedElectronsUpdate::from_rust(py, &self.0.unpaired_electrons)
    }

    /// Read-only constraints borrowed from this update.
    #[getter]
    fn constraints(slf: Py<Self>) -> BondConstraintsView {
        BondConstraintsView {
            storage: BondConstraintsStorage::Update(slf),
            rings: None,
        }
    }
}

impl BondUpdate {
    pub(crate) fn from_rust(update: &GraphIrBondUpdate) -> Self {
        Self(update.clone())
    }

    pub(crate) fn to_rust(&self) -> &GraphIrBondUpdate {
        &self.0
    }
}

/// A bond: order, charge, unpaired electrons, and bond-scope constraints.
#[pyclass(eq, module = "umol")]
pub struct BondForm {
    value: GraphIrBondForm,
    readonly: bool,
}

impl PartialEq for BondForm {
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

#[pymethods]
impl BondForm {
    /// Construct from an order — an `int` or a `NumForm` expression — optionally
    /// setting fields.
    #[new]
    #[pyo3(signature = (order, *, charge=None, unpaired_electrons=None, constraints=None))]
    fn new(
        py: Python<'_>,
        order: NumLike,
        charge: Option<NumLike>,
        unpaired_electrons: Option<PyRef<'_, UnpairedElectronsForm>>,
        constraints: Option<Py<BondConstraintsForm>>,
    ) -> Self {
        let mut bond = GraphIrBondForm::new(order.to_rust(py));
        if let Some(charge) = charge {
            bond = bond.with_charge(charge.to_rust(py));
        }
        if let Some(unpaired_electrons) = unpaired_electrons {
            bond = bond.with_unpaired_electrons(unpaired_electrons.to_rust(py));
        }
        if let Some(constraints) = constraints {
            bond.constraints = constraints.bind(py).borrow().to_rust().clone();
        }
        BondForm::from_rust(bond)
    }

    /// Construct the canonical `:single` bond shape.
    #[staticmethod]
    fn single() -> Self {
        Self::from_rust(GraphIrBondForm::from_order(1))
    }

    /// Construct the canonical `:double` bond shape.
    #[staticmethod]
    fn double() -> Self {
        Self::from_rust(GraphIrBondForm::from_order(2))
    }

    /// Construct the canonical `:triple` bond shape.
    #[staticmethod]
    fn triple() -> Self {
        Self::from_rust(GraphIrBondForm::from_order(3))
    }

    /// Construct the canonical `:quadruple` bond shape.
    #[staticmethod]
    fn quadruple() -> Self {
        Self::from_rust(GraphIrBondForm::from_order(4))
    }

    /// Construct the canonical `:aromatic` shape: an order-1 localized bond
    /// carrying the aromatic constraint, not an aromatic bond order.
    #[staticmethod]
    fn aromatic() -> Self {
        Self::from_rust(
            GraphIrBondForm::from_order(1)
                .with_constraint(GraphIrBondConstraintForm::aromatic(true)),
        )
    }

    /// Parse a bond-DSL string (e.g. `"2#c-1"`) into a `BondForm`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrBondForm::from_str(s)
            .map(Self::from_rust)
            .map_err(parse_error)
    }

    /// Whether the stored bond order is undetermined.
    fn is_wildcard(&self) -> bool {
        self.value.is_wildcard()
    }

    fn __str__(&self) -> String {
        self.value.to_string()
    }

    fn __repr__(&self) -> String {
        format!("BondForm.parse('{}')", self.value)
    }

    /// Localized bond order.
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, &self.value.order)
    }

    #[setter]
    fn set_order(&mut self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.to_rust_mut()?.order = value.to_rust(py);
        Ok(())
    }

    /// Formal charge on the bond.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, &self.value.charge)
    }

    #[setter]
    fn set_charge(&mut self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.to_rust_mut()?.charge = value.to_rust(py);
        Ok(())
    }

    /// Unpaired electrons and spin multiplicity on the bond.
    #[getter]
    fn unpaired_electrons(&self, py: Python<'_>) -> PyResult<UnpairedElectronsForm> {
        UnpairedElectronsForm::from_rust(py, &self.value.unpaired_electrons)
    }

    #[setter]
    fn set_unpaired_electrons(
        &mut self,
        py: Python<'_>,
        value: PyRef<'_, UnpairedElectronsForm>,
    ) -> PyResult<()> {
        self.to_rust_mut()?.unpaired_electrons = value.to_rust(py);
        Ok(())
    }

    /// The bond's constraints as a live handle onto this bond: reads borrow the
    /// current state, mutators write through to the bond in place.
    #[getter]
    fn constraints(slf: Py<Self>) -> BondConstraintsView {
        BondConstraintsView {
            rings: None,
            storage: BondConstraintsStorage::Bond(slf),
        }
    }

    /// Replace the whole constraint set (wipe-and-set) from a value container or
    /// a live view. Takes `slf` by handle and snapshots `value` *before* the write
    /// borrow, so `bond.constraints = bond.constraints` (a view over the same bond)
    /// reads while the bond is unborrowed instead of a double-borrow panic.
    #[setter]
    fn set_constraints(slf: Py<Self>, py: Python<'_>, value: BondConstraintsLike) -> PyResult<()> {
        let snapshot = value.to_rust(py)?;
        slf.borrow_mut(py).to_rust_mut()?.constraints = snapshot;
        Ok(())
    }

    /// Whether this form is read-only.
    #[getter]
    fn readonly(&self) -> bool {
        self.readonly
    }

    /// Return an independent writable copy of this bond form.
    fn copy(&self) -> Self {
        Self::from_rust(self.to_rust().clone())
    }

    /// The fields as a dict keyed by field name; values are Python objects.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("order", self.order(py)?)?;
        dict.set_item("charge", self.charge(py)?)?;
        dict.set_item("unpaired_electrons", self.unpaired_electrons(py)?)?;
        dict.set_item(
            "constraints",
            bond_constraints_asdict(py, &self.value.constraints)?,
        )?;
        Ok(dict)
    }
}

impl BondForm {
    /// The wrapped IR bond — read access for the bond-backed constraints view.
    pub(crate) fn to_rust(&self) -> &GraphIrBondForm {
        &self.value
    }

    /// Mutable access to the wrapped IR bond — write access for the bond-backed
    /// constraints view.
    pub(crate) fn to_rust_mut(&mut self) -> PyResult<&mut GraphIrBondForm> {
        if self.readonly {
            Err(PyTypeError::new_err("read-only entity form"))
        } else {
            Ok(&mut self.value)
        }
    }

    /// Wrap an owned Rust bond form.
    pub(crate) fn from_rust(bond: GraphIrBondForm) -> Self {
        Self {
            value: bond,
            readonly: false,
        }
    }
}

impl EntityForm for BondForm {
    type RustForm = GraphIrBondForm;

    fn to_rust(&self) -> &Self::RustForm {
        &self.value
    }

    fn new_readonly(py: Python<'_>, value: Self::RustForm) -> PyResult<Py<Self>> {
        Py::new(
            py,
            Self {
                value,
                readonly: true,
            },
        )
    }
}

impl_py_lattice!(
    borrowed,
    BondForm,
    GraphIrBondForm,
    |_py: Python<'_>, value: GraphIrBondForm| -> PyResult<BondForm> {
        Ok(BondForm::from_rust(value))
    }
);

/// A view of one bond within a molecule: a handle to the molecule plus the bond's
/// index. Field reads rebuild the transient Rust view; the molecule is never copied.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct BondView {
    owner: Py<Molecule>,
    counter: u64,
    id: GraphIrBondId,
}

impl BondView {
    fn bond<'a>(&self, molecule: &'a GraphIrMolecule) -> PyResult<&'a GraphIrBondForm> {
        molecule
            .bonds()
            .get(self.id)
            .map(|view| view.attributes())
            .ok_or_else(|| PyIndexError::new_err("bond id out of range"))
    }
}

#[pymethods]
impl BondView {
    /// Integer ID of this bond within its owning molecule.
    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<u32> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        Ok(self.id.0)
    }

    /// The two atom indices incident to this bond (read-only — endpoints are
    /// topology, not part of the bond value).
    #[getter]
    fn atom_ids(&self, py: Python<'_>) -> PyResult<(u32, u32)> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        let view = molecule
            .to_rust()
            .bonds()
            .get(self.id)
            .ok_or_else(|| PyIndexError::new_err("bond id out of range"))?;
        let [first, second] = view.atom_ids();
        Ok((first.0, second.0))
    }

    /// Whether the stored bond order is undetermined.
    fn is_wildcard(&self, py: Python<'_>) -> PyResult<bool> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        Ok(self.bond(molecule.to_rust())?.is_wildcard())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        Ok(format!("BondView(id={})", self.id.0))
    }

    /// Localized bond order.
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<NumForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        NumForm::from_rust(py, &self.bond(molecule.to_rust())?.order)
    }

    #[setter]
    fn set_order(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        molecule
            .to_rust_mut()
            .bond_mut(self.id)
            .attributes_mut()
            .order = value;
        Ok(())
    }

    /// Formal charge on the bond.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<NumForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        NumForm::from_rust(py, &self.bond(molecule.to_rust())?.charge)
    }

    #[setter]
    fn set_charge(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        molecule
            .to_rust_mut()
            .bond_mut(self.id)
            .attributes_mut()
            .charge = value;
        Ok(())
    }

    /// Unpaired electrons and spin multiplicity on the bond.
    #[getter]
    fn unpaired_electrons(&self, py: Python<'_>) -> PyResult<UnpairedElectronsForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        UnpairedElectronsForm::from_rust(py, &self.bond(molecule.to_rust())?.unpaired_electrons)
    }

    #[setter]
    fn set_unpaired_electrons(
        &self,
        py: Python<'_>,
        value: PyRef<'_, UnpairedElectronsForm>,
    ) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        molecule
            .to_rust_mut()
            .bond_mut(self.id)
            .attributes_mut()
            .unpaired_electrons = value;
        Ok(())
    }

    /// The bond's constraints as a live handle onto the molecule: reads borrow the
    /// current state, mutators write through to the bond in place.
    #[getter]
    fn constraints(&self, py: Python<'_>) -> PyResult<BondConstraintsView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        Ok(BondConstraintsView {
            rings: None,
            storage: BondConstraintsStorage::Molecule {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id: self.id,
            },
        })
    }

    /// Replace the whole constraint set of the backing bond in place (wipe-and-set)
    /// from a value container or a live view.
    #[setter]
    fn set_constraints(&self, py: Python<'_>, value: BondConstraintsLike) -> PyResult<()> {
        let value = value.to_rust(py)?;
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        molecule
            .to_rust_mut()
            .bond_mut(self.id)
            .attributes_mut()
            .constraints = value;
        Ok(())
    }

    /// The fields as a dict keyed by field name; values are Python objects —
    /// symmetric with `BondForm.asdict`, read through the view.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondView))?;
        let bond = self.bond(molecule.to_rust())?;
        let dict = PyDict::new(py);
        dict.set_item("order", NumForm::from_rust(py, &bond.order)?)?;
        dict.set_item("charge", NumForm::from_rust(py, &bond.charge)?)?;
        dict.set_item(
            "unpaired_electrons",
            UnpairedElectronsForm::from_rust(py, &bond.unpaired_electrons)?,
        )?;
        dict.set_item(
            "constraints",
            bond_constraints_asdict(py, &bond.constraints)?,
        )?;
        Ok(dict)
    }
}

/// Resolve a possibly-negative Python index (negative counts from the end) into an
/// existing bond id, or `IndexError`.
fn resolve_bond_index(molecule: &GraphIrMolecule, index: isize) -> PyResult<GraphIrBondId> {
    let count = molecule.bonds().count();
    let resolved = if index < 0 {
        index + count as isize
    } else {
        index
    };
    if resolved < 0 {
        return Err(PyIndexError::new_err("bond id out of range"));
    }
    let id = GraphIrBondId(resolved as u32);
    if molecule.bonds().contains(id) {
        Ok(id)
    } else {
        Err(PyIndexError::new_err("bond id out of range"))
    }
}

/// The bonds of a molecule, indexed by integer position.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct BondViews {
    owner: Py<Molecule>,
    counter: u64,
}

#[pymethods]
impl BondViews {
    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        Ok(molecule.to_rust().bonds().count())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        Ok(format!(
            "BondViews(len={})",
            molecule.to_rust().bonds().count()
        ))
    }

    fn __getitem__(&self, py: Python<'_>, index: isize) -> PyResult<BondView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        let id = resolve_bond_index(molecule.to_rust(), index)?;
        Ok(BondView {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            id,
        })
    }

    /// Replace the whole bond value at `index` in place (endpoints unchanged).
    fn __setitem__(&self, py: Python<'_>, index: isize, bond: PyRef<'_, BondForm>) -> PyResult<()> {
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        let id = resolve_bond_index(molecule.to_rust(), index)?;
        *molecule.to_rust_mut().bond_mut(id).attributes_mut() = bond.to_rust().clone();
        Ok(())
    }

    /// The bond between atoms `first` and `second`, or `None`.
    fn of(&self, py: Python<'_>, first: u32, second: u32) -> PyResult<Option<BondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        Ok(molecule
            .to_rust()
            .bonds()
            .of_id(GraphIrAtomId(first), GraphIrAtomId(second))
            .map(|id| BondView {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id,
            }))
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<BondViewIter> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViews))?;
        let ids = molecule.to_rust().bonds().ids().collect::<Vec<_>>();
        Ok(BondViewIter {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            ids: ids.into_iter(),
        })
    }
}

impl BondViews {
    /// Build the bond-views handle for `owner` (the `.bonds` accessor on the molecule).
    pub(crate) fn new(owner: Py<Molecule>, py: Python<'_>) -> PyResult<BondViews> {
        let counter = owner.try_borrow(py)?.view_counter();
        Ok(BondViews { owner, counter })
    }
}

#[pyclass(module = "umol")]
struct BondViewIter {
    owner: Py<Molecule>,
    counter: u64,
    ids: IntoIter<GraphIrBondId>,
}

#[pymethods]
impl BondViewIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        slf.owner
            .try_borrow(slf.py())?
            .check_access(slf.counter, stringify!(BondViewIter))?;
        Ok(slf)
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<BondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(BondViewIter))?;
        Ok(self.ids.next().map(|id| BondView {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            id,
        }))
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_chem::element::Element as ChemElement;
    use umol_graph_ir::ir::{
        AtomForm as GraphIrAtomForm, BondConstraintForm as GraphIrBondConstraintForm,
        BondConstraintKey as GraphIrBondConstraintKey,
        BondConstraintsForm as GraphIrBondConstraintsForm, BooleanForm as GraphIrBooleanForm,
        CisTransStereoForm as GraphIrCisTransStereoForm, MoleculeEntries as GraphIrMoleculeEntries,
        NumForm as GraphIrNumForm, RingScope as GraphIrRingScope,
    };

    use super::*;
    use crate::boolean::BooleanLike;
    use crate::constraint::bond::{BondConstraintForm, BondConstraintKey, BondConstraintsUpdate};
    use crate::convert::into_py_variant;
    use crate::stereo::CisTransStereoLike;

    /// A two-carbon molecule joined by one double bond (bond id 0, atoms 0–1).
    fn ethene(py: Python<'_>) -> Py<Molecule> {
        let molecule = GraphIrMolecule::from_entries(GraphIrMoleculeEntries {
            atoms: vec![
                GraphIrAtomForm::from_element(ChemElement::C),
                GraphIrAtomForm::from_element(ChemElement::C),
            ],
            bonds: vec![(
                GraphIrAtomId(0),
                GraphIrAtomId(1),
                GraphIrBondForm::from_order(2),
            )],
            ..Default::default()
        });
        Py::new(py, Molecule::from_rust(molecule)).unwrap()
    }

    #[rstest]
    #[case::single("1")]
    #[case::charge("2#c-")]
    #[case::aromatic("1#a")]
    #[case::ring_size("1#R(6)")]
    fn test_bond_form_parse(#[case] dsl: &str) {
        let bond = BondForm::parse(dsl).unwrap();
        assert_eq!(bond.__str__(), dsl);
        assert_eq!(bond.__repr__(), format!("BondForm.parse('{dsl}')"));
    }

    #[rstest]
    fn test_bond_form_parse_error() {
        assert!(BondForm::parse("x#").is_err());
    }

    #[rstest]
    fn test_bond_form_constraints() {
        let bond = BondForm::from_rust(GraphIrBondForm::from_order(1).with_constraint(
            GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
        ));
        assert_eq!(bond.to_rust().constraints.len(), 1);
    }

    #[rstest]
    fn test_bond_form_set_constraints_from_view() {
        Python::attach(|py| {
            let src = Py::new(
                py,
                BondForm::from_rust(GraphIrBondForm::from_order(1).with_constraint(
                    GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = Py::new(
                py,
                BondConstraintsView {
                    rings: None,
                    storage: BondConstraintsStorage::Bond(src),
                },
            )
            .unwrap();
            let dst = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(2))).unwrap();
            BondForm::set_constraints(dst.clone_ref(py), py, BondConstraintsLike::View(view))
                .unwrap();
            assert_eq!(
                *dst.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    #[case(GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)))]
    #[case(GraphIrBondConstraintForm::cis_trans_stereo(GraphIrCisTransStereoForm::NotStereo))]
    #[case(GraphIrBondConstraintForm::cis_trans_stereo(GraphIrCisTransStereoForm::Stereo))]
    #[case(GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::All, 2))]
    #[case(GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::Size(6), 1))]
    fn test_bond_constraint_form_roundtrip(#[case] form: GraphIrBondConstraintForm) {
        Python::attach(|py| {
            assert_eq!(
                BondConstraintForm::from_rust(py, &form)
                    .unwrap()
                    .to_rust(py),
                form
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_len_contains() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = BondConstraintsForm::new(py, vec![aromatic, ring]);
            assert_eq!(constraints.__len__(), 2);
            assert!(constraints.__contains__(
                py,
                into_py_variant(py, BondConstraintKey::Aromatic()).unwrap()
            ));
            assert!(!constraints.__contains__(
                py,
                into_py_variant(py, BondConstraintKey::CisTransStereo()).unwrap()
            ));
        });
    }

    #[rstest]
    fn test_bond_constraints_form_keys_values_items() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = BondConstraintsForm::new(py, vec![aromatic, ring]);

            let mut keys = constraints.__iter__(py).unwrap();
            assert_eq!(
                keys.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrBondConstraintKey::Aromatic
            );
            assert_eq!(
                keys.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrBondConstraintKey::RingMembership(GraphIrRingScope::All)
            );
            assert!(keys.__next__().is_none());

            let mut values = constraints.values(py).unwrap();
            assert_eq!(
                values.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true))
            );

            let mut items = constraints.items(py).unwrap();
            let (key, value) = items.__next__().unwrap();
            assert_eq!(
                key.bind(py).borrow().to_rust(py),
                GraphIrBondConstraintKey::Aromatic
            );
            assert_eq!(
                value.bind(py).borrow().to_rust(py),
                GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true))
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_get() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = BondConstraintsForm::new(py, vec![aromatic]);
            let present = constraints
                .get(
                    py,
                    into_py_variant(py, BondConstraintKey::Aromatic()).unwrap(),
                    None,
                )
                .unwrap();
            let expected = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap()
            .into_any();
            assert!(present.bind(py).eq(expected.bind(py)).unwrap());
            let absent = constraints
                .get(
                    py,
                    into_py_variant(py, BondConstraintKey::CisTransStereo()).unwrap(),
                    None,
                )
                .unwrap();
            assert!(absent.bind(py).is_none());
            let sentinel = into_py_variant(py, BondConstraintKey::CisTransStereo())
                .unwrap()
                .into_any();
            let defaulted = constraints
                .get(
                    py,
                    into_py_variant(py, BondConstraintKey::CisTransStereo()).unwrap(),
                    Some(sentinel.clone_ref(py)),
                )
                .unwrap();
            assert_eq!(defaulted.as_ptr(), sentinel.as_ptr());
        });
    }

    #[rstest]
    fn test_bond_constraints_form_aromatic() {
        Python::attach(|py| {
            let empty = BondConstraintsForm::new(py, vec![]);
            assert_eq!(empty.aromatic().to_rust(), GraphIrBooleanForm::Undetermined);
            assert_eq!(
                empty.cis_trans_stereo().to_rust(),
                GraphIrCisTransStereoForm::Undetermined
            );
            assert_eq!(
                empty.ring_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = BondConstraintsForm::new(py, vec![aromatic]);
            assert_eq!(
                constraints.aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_ring_size_count() {
        Python::attach(|py| {
            let membership = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::Size(6), 1),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![membership])).unwrap();
            let proxy = BondConstraintsForm::ring_size_count(constraints.clone_ref(py));
            assert_eq!(
                proxy.__getitem__(py, 6).unwrap().to_rust(py),
                GraphIrNumForm::Lit(1)
            );
            assert_eq!(
                proxy.__getitem__(py, 5).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
            assert_eq!(
                constraints
                    .bind(py)
                    .borrow()
                    .ring_count(py)
                    .unwrap()
                    .to_rust(py),
                GraphIrNumForm::Undetermined
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_set() {
        Python::attach(|py| {
            let mut constraints = BondConstraintsForm::new(py, vec![]);
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            constraints.set(py, aromatic);
            assert_eq!(constraints.__len__(), 1);
            assert_eq!(
                constraints.aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_pop() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let mut constraints = BondConstraintsForm::new(py, vec![aromatic]);
            let removed = constraints
                .pop(
                    py,
                    into_py_variant(py, BondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap();
            match removed {
                Some(BondConstraintForm::Aromatic(b)) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected removed Aromatic(Lit(true))"),
            }
            assert_eq!(constraints.__len__(), 0);
        });
    }

    #[rstest]
    fn test_bond_constraints_form_update() {
        Python::attach(|py| {
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![])).unwrap();
            let mut other = GraphIrBondConstraintsForm::new();
            other.set(GraphIrBondConstraintForm::aromatic(
                GraphIrBooleanForm::Lit(true),
            ));
            other.set(GraphIrBondConstraintForm::ring_membership(
                GraphIrRingScope::All,
                2,
            ));
            BondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                BondConstraintsUpdate::Container(
                    Py::new(py, BondConstraintsForm::from_rust(other)).unwrap(),
                ),
            )
            .unwrap();
            let c = constraints.bind(py).borrow();
            assert_eq!(c.__len__(), 2);
            assert_eq!(c.aromatic().to_rust(), GraphIrBooleanForm::Lit(true));
            assert_eq!(
                c.ring_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(2)
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_update_entries() {
        Python::attach(|py| {
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![])).unwrap();
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            BondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                BondConstraintsUpdate::Entries(vec![aromatic, ring]),
            )
            .unwrap();
            assert_eq!(constraints.bind(py).borrow().__len__(), 2);
        });
    }

    /// Regression: a container updating itself resolves `other` before the write borrow,
    /// so it is an idempotent no-op, not a RefCell double-borrow panic.
    #[rstest]
    fn test_bond_constraints_form_update_self() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![aromatic])).unwrap();
            BondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                BondConstraintsUpdate::Container(constraints.clone_ref(py)),
            )
            .unwrap();
            assert_eq!(
                constraints.bind(py).borrow().aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    /// Regression: assigning a bond's own constraints view back to it snapshots before
    /// the write borrow, so it is a no-op, not a double-borrow panic
    /// (`bond.constraints = bond.constraints`).
    #[rstest]
    fn test_bond_form_set_constraints_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                BondForm::from_rust(GraphIrBondForm::from_order(1).with_constraint(
                    GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let own_view = Py::new(
                py,
                BondConstraintsView {
                    rings: None,
                    storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            BondForm::set_constraints(bond.clone_ref(py), py, BondConstraintsLike::View(own_view))
                .unwrap();
            assert_eq!(
                *bond.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    /// Regression: a view updating from a view over the same bond resolves `other`
    /// before the write borrow, so it is an idempotent no-op, not a double-borrow panic
    /// (`bond.constraints.update(bond.constraints)`).
    #[rstest]
    fn test_bond_constraints_view_update_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                BondForm::from_rust(GraphIrBondForm::from_order(1).with_constraint(
                    GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            let other = Py::new(
                py,
                BondConstraintsView {
                    rings: None,
                    storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            view.update(py, BondConstraintsUpdate::View(other)).unwrap();
            assert_eq!(
                *bond.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_set_aromatic() {
        Python::attach(|py| {
            let mut constraints = BondConstraintsForm::new(py, vec![]);
            constraints.set_aromatic(py, BooleanLike::Lit(true));
            assert_eq!(
                constraints.aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
            constraints.set_aromatic(py, BooleanLike::Lit(false));
            assert_eq!(
                constraints.aromatic().to_rust(),
                GraphIrBooleanForm::Lit(false)
            );
        });
    }

    #[rstest]
    #[case::negative(false, GraphIrCisTransStereoForm::NotStereo)]
    #[case::positive(true, GraphIrCisTransStereoForm::Stereo)]
    fn test_bond_constraints_form_set_cis_trans_stereo(
        #[case] value: bool,
        #[case] expected: GraphIrCisTransStereoForm,
    ) {
        Python::attach(|py| {
            let mut constraints = BondConstraintsForm::new(py, vec![]);
            constraints.set_cis_trans_stereo(py, CisTransStereoLike::Flag(value));
            assert_eq!(constraints.cis_trans_stereo().to_rust(), expected);
        });
    }

    #[rstest]
    fn test_bond_constraints_form_set_ring_count() {
        Python::attach(|py| {
            let mut constraints = BondConstraintsForm::new(py, vec![]);
            constraints.set_ring_count(py, NumLike::Lit(2));
            assert_eq!(
                constraints.ring_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(2)
            );
        });
    }

    #[rstest]
    fn test_bond_constraints_form_getitem_error() {
        Python::attach(|py| {
            let constraints = BondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, BondConstraintKey::Aromatic()).unwrap();
            assert!(constraints.__getitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_bond_constraints_form_delitem_error() {
        Python::attach(|py| {
            let mut constraints = BondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, BondConstraintKey::Aromatic()).unwrap();
            assert!(constraints.__delitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_bond_constraints_view_set() {
        Python::attach(|py| {
            let bond = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, aromatic).unwrap();
            // a fresh view proves the write hit the standalone bond, not a copy
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            match fresh
                .__getitem__(
                    py,
                    into_py_variant(py, BondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap()
            {
                BondConstraintForm::Aromatic(b) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected Aromatic(Lit(true))"),
            }
        });
    }

    #[rstest]
    fn test_bond_constraints_view_pop() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                BondForm::from_rust(GraphIrBondForm::from_order(1).with_constraint(
                    GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            let removed = view
                .pop(
                    py,
                    into_py_variant(py, BondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap();
            match removed {
                Some(BondConstraintForm::Aromatic(b)) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected removed Aromatic(Lit(true))"),
            }
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 0);
        });
    }

    #[rstest]
    fn test_bond_constraints_view_update() {
        Python::attach(|py| {
            let bond = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            let mut other = GraphIrBondConstraintsForm::new();
            other.set(GraphIrBondConstraintForm::aromatic(
                GraphIrBooleanForm::Lit(true),
            ));
            other.set(GraphIrBondConstraintForm::ring_membership(
                GraphIrRingScope::All,
                2,
            ));
            view.update(
                py,
                BondConstraintsUpdate::Container(
                    Py::new(py, BondConstraintsForm::from_rust(other)).unwrap(),
                ),
            )
            .unwrap();
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 2);
        });
    }

    #[rstest]
    fn test_bond_constraints_view_set_aromatic() {
        Python::attach(|py| {
            let bond = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            assert_eq!(
                view.aromatic(py).unwrap().to_rust(),
                GraphIrBooleanForm::Undetermined
            );
            view.set_aromatic(py, BooleanLike::Lit(true)).unwrap();
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond),
            };
            assert_eq!(
                fresh.aromatic(py).unwrap().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_bond_ring_size_counts_value_backed() {
        Python::attach(|py| {
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![])).unwrap();
            let proxy = BondConstraintsForm::ring_size_count(constraints.clone_ref(py));
            proxy.__setitem__(py, 6, NumLike::Lit(3)).unwrap();
            assert_eq!(
                proxy.__getitem__(py, 6).unwrap().to_rust(py),
                GraphIrNumForm::Lit(3)
            );
            proxy.__delitem__(py, 6).unwrap();
            assert_eq!(
                proxy.__getitem__(py, 6).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
        });
    }

    #[rstest]
    fn test_bond_ring_size_counts_bond_backed() {
        Python::attach(|py| {
            let bond = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond.clone_ref(py)),
            };
            view.ring_size_count(py)
                .unwrap()
                .__setitem__(py, 5, NumLike::Lit(1))
                .unwrap();
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Bond(bond),
            };
            assert_eq!(
                fresh
                    .ring_size_count(py)
                    .unwrap()
                    .__getitem__(py, 5)
                    .unwrap()
                    .to_rust(py),
                GraphIrNumForm::Lit(1)
            );
        });
    }

    #[rstest]
    fn test_bond_ring_size_counts_len_iter_contains() {
        Python::attach(|py| {
            let constraints = Py::new(py, BondConstraintsForm::new(py, vec![])).unwrap();
            let proxy = BondConstraintsForm::ring_size_count(constraints.clone_ref(py));
            proxy.__setitem__(py, 6, NumLike::Lit(3)).unwrap();
            proxy.__setitem__(py, 5, NumLike::Lit(1)).unwrap();
            assert_eq!(proxy.__len__(py).unwrap(), 2);
            assert!(proxy.__contains__(py, 6).unwrap());
            assert!(!proxy.__contains__(py, 4).unwrap());
            let mut iter = proxy.__iter__(py).unwrap();
            let mut sizes = Vec::new();
            while let Some(size) = iter.__next__() {
                sizes.push(size);
            }
            sizes.sort_unstable();
            assert_eq!(sizes, vec![5, 6]);
        });
    }

    #[rstest]
    fn test_bond_view_order() {
        Python::attach(|py| {
            let view = BondView {
                owner: ethene(py),
                counter: 0,
                id: GraphIrBondId(0),
            };
            assert_eq!(view.id(py).unwrap(), 0);
            assert_eq!(view.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(2));
        });
    }

    #[rstest]
    fn test_bond_view_atom_ids() {
        Python::attach(|py| {
            let view = BondView {
                owner: ethene(py),
                counter: 0,
                id: GraphIrBondId(0),
            };
            assert_eq!(view.atom_ids(py).unwrap(), (0, 1));
        });
    }

    #[rstest]
    fn test_bond_view_set_order() {
        Python::attach(|py| {
            let owner = ethene(py);
            let view = BondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrBondId(0),
            };
            view.set_order(py, NumLike::Lit(1)).unwrap();
            let fresh = BondView {
                owner,
                counter: 0,
                id: GraphIrBondId(0),
            };
            assert_eq!(fresh.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(1));
        });
    }

    #[rstest]
    fn test_bond_view_set_charge() {
        Python::attach(|py| {
            let owner = ethene(py);
            let view = BondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrBondId(0),
            };
            view.set_charge(py, NumLike::Lit(-1)).unwrap();
            let fresh = BondView {
                owner,
                counter: 0,
                id: GraphIrBondId(0),
            };
            assert_eq!(
                fresh.charge(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(-1)
            );
        });
    }

    #[rstest]
    fn test_bond_view_constraints() {
        Python::attach(|py| {
            let view = BondView {
                owner: ethene(py),
                counter: 0,
                id: GraphIrBondId(0),
            };
            match view.constraints(py).unwrap().storage {
                BondConstraintsStorage::Molecule { id, .. } => assert_eq!(id, GraphIrBondId(0)),
                _ => panic!("expected molecule-backed view"),
            }
        });
    }

    #[rstest]
    fn test_bond_constraints_view_set_molecule_backed() {
        Python::attach(|py| {
            let owner = ethene(py);
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: 0,
                    id: GraphIrBondId(0),
                },
            };
            let aromatic = into_py_variant(
                py,
                BondConstraintForm::from_rust(
                    py,
                    &GraphIrBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, aromatic).unwrap();
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Molecule {
                    owner,
                    counter: 0,
                    id: GraphIrBondId(0),
                },
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            assert_eq!(
                fresh.aromatic(py).unwrap().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_bond_ring_size_counts_molecule_backed() {
        Python::attach(|py| {
            let owner = ethene(py);
            let view = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: 0,
                    id: GraphIrBondId(0),
                },
            };
            view.ring_size_count(py)
                .unwrap()
                .__setitem__(py, 6, NumLike::Lit(1))
                .unwrap();
            let fresh = BondConstraintsView {
                rings: None,
                storage: BondConstraintsStorage::Molecule {
                    owner,
                    counter: 0,
                    id: GraphIrBondId(0),
                },
            };
            assert_eq!(
                fresh
                    .ring_size_count(py)
                    .unwrap()
                    .__getitem__(py, 6)
                    .unwrap()
                    .to_rust(py),
                GraphIrNumForm::Lit(1)
            );
        });
    }

    #[rstest]
    fn test_bond_views_len_and_getitem() {
        Python::attach(|py| {
            let views = BondViews {
                owner: ethene(py),
                counter: 0,
            };
            assert_eq!(views.__len__(py).unwrap(), 1);
            assert_eq!(views.__getitem__(py, 0).unwrap().id(py).unwrap(), 0);
            assert_eq!(views.__getitem__(py, -1).unwrap().id(py).unwrap(), 0);
            assert!(views.__getitem__(py, 5).is_err());
            assert!(views.__getitem__(py, -2).is_err());
        });
    }

    #[rstest]
    fn test_bond_views_setitem() {
        Python::attach(|py| {
            let owner = ethene(py);
            let views = BondViews {
                owner: owner.clone_ref(py),
                counter: 0,
            };
            let single = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            views.__setitem__(py, 0, single.bind(py).borrow()).unwrap();
            let view = views.__getitem__(py, 0).unwrap();
            // value replaced, endpoints preserved
            assert_eq!(view.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(1));
            assert_eq!(view.atom_ids(py).unwrap(), (0, 1));
        });
    }

    #[rstest]
    fn test_bond_views_setitem_error() {
        Python::attach(|py| {
            let views = BondViews {
                owner: ethene(py),
                counter: 0,
            };
            let single = Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap();
            assert!(views.__setitem__(py, 5, single.bind(py).borrow()).is_err());
        });
    }

    #[rstest]
    fn test_bond_views_of() {
        Python::attach(|py| {
            // three carbons, one bond 0–1; atom 2 is isolated
            let molecule = GraphIrMolecule::from_entries(GraphIrMoleculeEntries {
                atoms: vec![
                    GraphIrAtomForm::from_element(ChemElement::C),
                    GraphIrAtomForm::from_element(ChemElement::C),
                    GraphIrAtomForm::from_element(ChemElement::C),
                ],
                bonds: vec![(
                    GraphIrAtomId(0),
                    GraphIrAtomId(1),
                    GraphIrBondForm::from_order(1),
                )],
                ..Default::default()
            });
            let owner = Py::new(py, Molecule::from_rust(molecule)).unwrap();
            let views = BondViews { owner, counter: 0 };
            assert_eq!(views.of(py, 0, 1).unwrap().unwrap().id(py).unwrap(), 0);
            assert_eq!(views.of(py, 1, 0).unwrap().unwrap().id(py).unwrap(), 0);
            assert!(views.of(py, 1, 2).unwrap().is_none());
        });
    }
}
