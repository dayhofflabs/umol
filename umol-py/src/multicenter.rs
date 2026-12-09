//! Owned multicenter-bond forms and molecule-backed multicenter-bond views.

use std::str::FromStr;
use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyTuple};
use umol_graph_ir::ir::{
    AtomId as GraphIrAtomId, Molecule as GraphIrMolecule,
    MulticenterBondForm as GraphIrMulticenterBondForm,
    MulticenterBondId as GraphIrMulticenterBondId,
    MulticenterBondUpdate as GraphIrMulticenterBondUpdate,
    MulticenterBondView as GraphIrMulticenterBondView,
};

use crate::constraint::multicenter::{
    multicenter_bond_constraints_asdict, MulticenterBondConstraintsForm,
    MulticenterBondConstraintsLike, MulticenterBondConstraintsStorage,
    MulticenterBondConstraintsView,
};
#[cfg(test)]
use crate::constraint::multicenter::{
    MulticenterBondConstraintForm, MulticenterBondConstraintKey, MulticenterBondConstraintsUpdate,
};
use crate::convert::hash_rust;
use crate::electrons::{ElectronCountsForm, ElectronCountsLike};
use crate::entity::EntityForm;
use crate::error::parse_error;
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};
use crate::spin::{UnpairedElectronsForm, UnpairedElectronsUpdate};

/// Attribute updates for a multicenter bond.
#[pyclass(frozen, skip_from_py_object, module = "umol")]
#[derive(Clone)]
pub struct MulticenterBondUpdate(GraphIrMulticenterBondUpdate);

#[pymethods]
impl MulticenterBondUpdate {
    #[new]
    #[pyo3(signature = (*, electrons=None, charge=None, unpaired_electrons=None, constraints=None))]
    fn new(
        py: Python<'_>,
        electrons: Option<ElectronCountsLike>,
        charge: Option<NumLike>,
        unpaired_electrons: Option<PyRef<'_, UnpairedElectronsUpdate>>,
        constraints: Option<MulticenterBondConstraintsLike>,
    ) -> PyResult<Self> {
        Ok(Self::from_rust(&GraphIrMulticenterBondUpdate {
            electrons: electrons.map(|value| value.to_rust(py)),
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

    /// Parse a multicenter-bond-update DSL string into a `MulticenterBondUpdate`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrMulticenterBondUpdate::from_str(s)
            .map(Self)
            .map_err(parse_error)
    }

    fn __str__(&self) -> String {
        self.0.to_string()
    }

    fn __repr__(&self) -> String {
        format!("MulticenterBondUpdate.parse('{}')", self.0)
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    /// Per-atom electron-count update, or `None` to leave unchanged.
    #[getter]
    fn electrons(&self) -> Option<ElectronCountsForm> {
        self.0.electrons.as_ref().map(ElectronCountsForm::from_rust)
    }

    /// Formal-charge update on the multicenter bond, or `None` to leave unchanged.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<Option<NumForm>> {
        self.0
            .charge
            .as_ref()
            .map(|value| NumForm::from_rust(py, value))
            .transpose()
    }

    /// Unpaired-electron and spin-multiplicity update on the multicenter bond.
    #[getter]
    fn unpaired_electrons(&self, py: Python<'_>) -> PyResult<UnpairedElectronsUpdate> {
        UnpairedElectronsUpdate::from_rust(py, &self.0.unpaired_electrons)
    }

    /// Read-only constraints borrowed from this update.
    #[getter]
    fn constraints(slf: Py<Self>) -> MulticenterBondConstraintsView {
        MulticenterBondConstraintsView {
            storage: MulticenterBondConstraintsStorage::Update(slf),
        }
    }
}

impl MulticenterBondUpdate {
    pub(crate) fn from_rust(update: &GraphIrMulticenterBondUpdate) -> Self {
        Self(update.clone())
    }

    pub(crate) fn to_rust(&self) -> &GraphIrMulticenterBondUpdate {
        &self.0
    }
}

/// A multicenter bond: a positional per-member-atom `electrons` vector, charge,
/// unpaired electrons, and multicenter-bond-scope constraints. The member atoms are
/// the participants of the owning molecule's multicenter relation (the view half); the
/// `electrons` vector is positional, aligned to that atom order.
#[pyclass(eq, module = "umol")]
pub struct MulticenterBondForm {
    value: GraphIrMulticenterBondForm,
    readonly: bool,
}

impl PartialEq for MulticenterBondForm {
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

#[pymethods]
impl MulticenterBondForm {
    /// Construct from an electron-count vector — a `list[int]` or an
    /// `ElectronCountsForm` — optionally setting fields.
    #[new]
    #[pyo3(signature = (electrons, *, charge=None, unpaired_electrons=None, constraints=None))]
    fn new(
        py: Python<'_>,
        electrons: ElectronCountsLike,
        charge: Option<NumLike>,
        unpaired_electrons: Option<PyRef<'_, UnpairedElectronsForm>>,
        constraints: Option<Py<MulticenterBondConstraintsForm>>,
    ) -> Self {
        let mut bond = GraphIrMulticenterBondForm::new(electrons.to_rust(py));
        if let Some(charge) = charge {
            bond = bond.with_charge(charge.to_rust(py));
        }
        if let Some(unpaired_electrons) = unpaired_electrons {
            bond = bond.with_unpaired_electrons(unpaired_electrons.to_rust(py));
        }
        if let Some(constraints) = constraints {
            bond.constraints = constraints.bind(py).borrow().to_rust().clone();
        }
        MulticenterBondForm::from_rust(bond)
    }

    /// Parse a multicenter-bond-DSL string (e.g. `"[1,1,1]#e6"`) into a `MulticenterBondForm`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrMulticenterBondForm::from_str(s)
            .map(Self::from_rust)
            .map_err(parse_error)
    }

    /// Whether the stored electron counts are undetermined.
    fn is_wildcard(&self) -> bool {
        self.value.is_wildcard()
    }

    fn __str__(&self) -> String {
        self.value.to_string()
    }

    fn __repr__(&self) -> String {
        format!("MulticenterBondForm.parse('{}')", self.value)
    }

    /// The per-member-atom electron counts (positional, aligned to `atom_ids`).
    #[getter]
    fn electrons(&self) -> ElectronCountsForm {
        ElectronCountsForm::from_rust(&self.value.electrons)
    }

    #[setter]
    fn set_electrons(&mut self, py: Python<'_>, value: ElectronCountsLike) -> PyResult<()> {
        self.to_rust_mut()?.electrons = value.to_rust(py);
        Ok(())
    }

    /// Formal charge on the multicenter bond.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, &self.value.charge)
    }

    #[setter]
    fn set_charge(&mut self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.to_rust_mut()?.charge = value.to_rust(py);
        Ok(())
    }

    /// Unpaired electrons and spin multiplicity on the multicenter bond.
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
    fn constraints(slf: Py<Self>) -> MulticenterBondConstraintsView {
        MulticenterBondConstraintsView {
            storage: MulticenterBondConstraintsStorage::MulticenterBond(slf),
        }
    }

    /// Replace the whole constraint set (wipe-and-set) from a value container or a
    /// live view.
    #[setter]
    fn set_constraints(
        slf: Py<Self>,
        py: Python<'_>,
        value: MulticenterBondConstraintsLike,
    ) -> PyResult<()> {
        let snapshot = value.to_rust(py)?;
        slf.borrow_mut(py).to_rust_mut()?.constraints = snapshot;
        Ok(())
    }

    /// Whether this form is read-only.
    #[getter]
    fn readonly(&self) -> bool {
        self.readonly
    }

    /// Return an independent writable copy of this multicenter-bond form.
    fn copy(&self) -> Self {
        Self::from_rust(self.to_rust().clone())
    }

    /// The fields as a dict keyed by field name; values are Python objects.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("electrons", self.electrons())?;
        dict.set_item("charge", self.charge(py)?)?;
        dict.set_item("unpaired_electrons", self.unpaired_electrons(py)?)?;
        dict.set_item(
            "constraints",
            multicenter_bond_constraints_asdict(py, &self.value.constraints)?,
        )?;
        Ok(dict)
    }
}

impl MulticenterBondForm {
    /// The wrapped IR bond — read access for the bond-backed constraints view.
    pub(crate) fn to_rust(&self) -> &GraphIrMulticenterBondForm {
        &self.value
    }

    /// Mutable access to the wrapped IR bond — write access for the bond-backed
    /// constraints view.
    pub(crate) fn to_rust_mut(&mut self) -> PyResult<&mut GraphIrMulticenterBondForm> {
        if self.readonly {
            Err(PyTypeError::new_err("read-only entity form"))
        } else {
            Ok(&mut self.value)
        }
    }

    /// Wrap an owned Rust multicenter-bond form.
    pub(crate) fn from_rust(bond: GraphIrMulticenterBondForm) -> Self {
        Self {
            value: bond,
            readonly: false,
        }
    }
}

impl EntityForm for MulticenterBondForm {
    type RustForm = GraphIrMulticenterBondForm;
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
    MulticenterBondForm,
    GraphIrMulticenterBondForm,
    |_py: Python<'_>, value: GraphIrMulticenterBondForm| -> PyResult<MulticenterBondForm> {
        Ok(MulticenterBondForm::from_rust(value))
    }
);

/// A view of one multicenter bond within a molecule: a handle to the molecule plus
/// the bond's index. Field reads rebuild the transient Rust view; the molecule is
/// never copied. The member atom indices are read-only topology; the electrons,
/// charge, unpaired electrons, and constraints are the mutable bond value.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct MulticenterBondView {
    owner: Py<Molecule>,
    counter: u64,
    id: GraphIrMulticenterBondId,
}

impl MulticenterBondView {
    fn multicenter_bond<'a>(
        &self,
        molecule: &'a GraphIrMolecule,
    ) -> PyResult<GraphIrMulticenterBondView<'a>> {
        molecule
            .multicenter_bonds()
            .get(self.id)
            .ok_or_else(|| PyIndexError::new_err("multicenter bond id out of range"))
    }
}

#[pymethods]
impl MulticenterBondView {
    /// Integer ID of this multicenter bond within its owning molecule.
    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<u32> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        Ok(self.id.0)
    }

    /// The member atom indices (read-only — participants are topology, not part of
    /// the bond value).
    #[getter]
    fn atom_ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        let atom_ids: Vec<u32> = self
            .multicenter_bond(molecule.to_rust())?
            .atom_ids()
            .map(|atom| atom.0)
            .collect();
        PyTuple::new(py, atom_ids)
    }

    /// Whether the stored electron counts are undetermined.
    fn is_wildcard(&self, py: Python<'_>) -> PyResult<bool> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        Ok(self
            .multicenter_bond(molecule.to_rust())?
            .attributes()
            .is_wildcard())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        Ok(format!("MulticenterBondView(id={})", self.id.0))
    }

    /// The per-member-atom electron counts (positional, aligned to `atom_ids`).
    #[getter]
    fn electrons(&self, py: Python<'_>) -> PyResult<ElectronCountsForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        Ok(ElectronCountsForm::from_rust(
            &self
                .multicenter_bond(molecule.to_rust())?
                .attributes()
                .electrons,
        ))
    }

    #[setter]
    fn set_electrons(&self, py: Python<'_>, value: ElectronCountsLike) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        if !molecule.to_rust().multicenter_bonds().contains(self.id) {
            return Err(PyIndexError::new_err("multicenter bond id out of range"));
        }
        molecule
            .to_rust_mut()
            .multicenter_bond_mut(self.id)
            .attributes_mut()
            .electrons = value;
        Ok(())
    }

    /// Formal charge on the multicenter bond.
    #[getter]
    fn charge(&self, py: Python<'_>) -> PyResult<NumForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        NumForm::from_rust(
            py,
            &self
                .multicenter_bond(molecule.to_rust())?
                .attributes()
                .charge,
        )
    }

    #[setter]
    fn set_charge(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        if !molecule.to_rust().multicenter_bonds().contains(self.id) {
            return Err(PyIndexError::new_err("multicenter bond id out of range"));
        }
        molecule
            .to_rust_mut()
            .multicenter_bond_mut(self.id)
            .attributes_mut()
            .charge = value;
        Ok(())
    }

    /// Unpaired electrons and spin multiplicity on the multicenter bond.
    #[getter]
    fn unpaired_electrons(&self, py: Python<'_>) -> PyResult<UnpairedElectronsForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        UnpairedElectronsForm::from_rust(
            py,
            &self
                .multicenter_bond(molecule.to_rust())?
                .attributes()
                .unpaired_electrons,
        )
    }

    #[setter]
    fn set_unpaired_electrons(
        &self,
        py: Python<'_>,
        value: PyRef<'_, UnpairedElectronsForm>,
    ) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        if !molecule.to_rust().multicenter_bonds().contains(self.id) {
            return Err(PyIndexError::new_err("multicenter bond id out of range"));
        }
        molecule
            .to_rust_mut()
            .multicenter_bond_mut(self.id)
            .attributes_mut()
            .unpaired_electrons = value;
        Ok(())
    }

    /// The bond's constraints as a live handle onto the molecule: reads borrow the
    /// current state, mutators write through to the bond in place.
    #[getter]
    fn constraints(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintsView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        Ok(MulticenterBondConstraintsView {
            storage: MulticenterBondConstraintsStorage::Molecule {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id: self.id,
            },
        })
    }

    /// Replace the whole constraint set of the backing bond in place (wipe-and-set)
    /// from a value container or a live view.
    #[setter]
    fn set_constraints(
        &self,
        py: Python<'_>,
        value: MulticenterBondConstraintsLike,
    ) -> PyResult<()> {
        let value = value.to_rust(py)?;
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        if !molecule.to_rust().multicenter_bonds().contains(self.id) {
            return Err(PyIndexError::new_err("multicenter bond id out of range"));
        }
        molecule
            .to_rust_mut()
            .multicenter_bond_mut(self.id)
            .attributes_mut()
            .constraints = value;
        Ok(())
    }

    /// The value fields as a dict keyed by field name; values are Python objects —
    /// symmetric with `MulticenterBondForm.asdict`, read through the view.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondView))?;
        let bond = self.multicenter_bond(molecule.to_rust())?.attributes();
        let dict = PyDict::new(py);
        dict.set_item("electrons", ElectronCountsForm::from_rust(&bond.electrons))?;
        dict.set_item("charge", NumForm::from_rust(py, &bond.charge)?)?;
        dict.set_item(
            "unpaired_electrons",
            UnpairedElectronsForm::from_rust(py, &bond.unpaired_electrons)?,
        )?;
        dict.set_item(
            "constraints",
            multicenter_bond_constraints_asdict(py, &bond.constraints)?,
        )?;
        Ok(dict)
    }
}

/// Resolve a possibly-negative Python index (negative counts from the end) into an
/// existing multicenter bond id, or `IndexError`. `MulticenterBondId` is `RelationId`-
/// backed but contiguous for fresh molecules, so integer positions address it directly.
fn resolve_multicenter_bond_index(
    molecule: &GraphIrMolecule,
    index: isize,
) -> PyResult<GraphIrMulticenterBondId> {
    let count = molecule.multicenter_bonds().count();
    let resolved = if index < 0 {
        index + count as isize
    } else {
        index
    };
    if resolved < 0 {
        return Err(PyIndexError::new_err("multicenter bond id out of range"));
    }
    let id = GraphIrMulticenterBondId(resolved as u32);
    if molecule.multicenter_bonds().contains(id) {
        Ok(id)
    } else {
        Err(PyIndexError::new_err("multicenter bond id out of range"))
    }
}

/// The multicenter bonds of a molecule, indexed by integer position.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct MulticenterBondViews {
    owner: Py<Molecule>,
    counter: u64,
}

#[pymethods]
impl MulticenterBondViews {
    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        Ok(molecule.to_rust().multicenter_bonds().count())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        Ok(format!(
            "MulticenterBondViews(len={})",
            molecule.to_rust().multicenter_bonds().count()
        ))
    }

    fn __getitem__(&self, py: Python<'_>, index: isize) -> PyResult<MulticenterBondView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        let id = resolve_multicenter_bond_index(molecule.to_rust(), index)?;
        Ok(MulticenterBondView {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            id,
        })
    }

    /// Replace the whole multicenter bond value at `index` in place (members unchanged).
    fn __setitem__(
        &self,
        py: Python<'_>,
        index: isize,
        bond: PyRef<'_, MulticenterBondForm>,
    ) -> PyResult<()> {
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        let id = resolve_multicenter_bond_index(molecule.to_rust(), index)?;
        let bond = bond.to_rust().clone();
        *molecule
            .to_rust_mut()
            .multicenter_bond_mut(id)
            .attributes_mut() = bond;
        Ok(())
    }

    /// The multicenter bond whose member atom set equals `atoms`, or `None`.
    fn of(&self, py: Python<'_>, atoms: Vec<u32>) -> PyResult<Option<MulticenterBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        Ok(molecule
            .to_rust()
            .multicenter_bonds()
            .of_id(atoms.into_iter().map(GraphIrAtomId))
            .map(|id| MulticenterBondView {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id,
            }))
    }

    /// The multicenter bonds `atom` is a member of.
    fn incident(&self, py: Python<'_>, atom: u32) -> PyResult<Vec<MulticenterBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        Ok(molecule
            .to_rust()
            .multicenter_bonds()
            .incident_ids(GraphIrAtomId(atom))
            .map(|id| MulticenterBondView {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id,
            })
            .collect())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<MulticenterBondViewIter> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViews))?;
        let ids = molecule
            .to_rust()
            .multicenter_bonds()
            .ids()
            .collect::<Vec<_>>();
        Ok(MulticenterBondViewIter {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            ids: ids.into_iter(),
        })
    }
}

impl MulticenterBondViews {
    /// Build the multicenter-bond-views handle for `owner` (the `.multicenter_bonds` accessor).
    pub(crate) fn new(owner: Py<Molecule>, py: Python<'_>) -> PyResult<MulticenterBondViews> {
        let counter = owner.try_borrow(py)?.view_counter();
        Ok(MulticenterBondViews { owner, counter })
    }
}

#[pyclass(module = "umol")]
struct MulticenterBondViewIter {
    owner: Py<Molecule>,
    counter: u64,
    ids: IntoIter<GraphIrMulticenterBondId>,
}

#[pymethods]
impl MulticenterBondViewIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        slf.owner
            .try_borrow(slf.py())?
            .check_access(slf.counter, stringify!(MulticenterBondViewIter))?;
        Ok(slf)
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<MulticenterBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(MulticenterBondViewIter))?;
        Ok(self.ids.next().map(|id| MulticenterBondView {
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
        AtomForm as GraphIrAtomForm, AtomId as GraphIrAtomId,
        ElectronCountsForm as GraphIrElectronCountsForm, MoleculeEntries,
        MulticenterBondConstraintForm as GraphIrMulticenterBondConstraintForm,
        MulticenterBondConstraintKey as GraphIrMulticenterBondConstraintKey,
        MulticenterBondConstraintsForm as GraphIrMulticenterBondConstraintsForm,
        NumForm as GraphIrNumForm, UnpairedElectronsForm as GraphIrUnpairedElectronsForm,
    };

    use super::*;
    use crate::convert::{into_py_variant, TupleItems};

    /// Three borons (atom ids 0–2) joined by one 3-center multicenter bond over all
    /// three (electrons `[1,1,1]`), multicenter bond id 0.
    fn three_center_bond(py: Python<'_>) -> Py<Molecule> {
        let molecule = GraphIrMolecule::from_entries(MoleculeEntries {
            atoms: vec![GraphIrAtomForm::from_element(ChemElement::B); 3],
            multicenter: vec![(
                (0u32..3).map(GraphIrAtomId).collect(),
                GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1]),
            )],
            ..Default::default()
        });
        Py::new(py, Molecule::from_rust(molecule)).unwrap()
    }

    #[rstest]
    fn test_multicenter_bond_form_new() {
        Python::attach(|py| {
            let unpaired_electrons_form = GraphIrUnpairedElectronsForm::from((0_u8, 1_u8));
            let unpaired_electrons = Py::new(
                py,
                UnpairedElectronsForm::from_rust(py, &unpaired_electrons_form).unwrap(),
            )
            .unwrap();
            let bond = MulticenterBondForm::new(
                py,
                ElectronCountsLike::Lit(vec![1, 1, 1]),
                Some(NumLike::Lit(-2)),
                Some(unpaired_electrons.bind(py).borrow()),
                None,
            );
            assert_eq!(
                bond.to_rust().electrons,
                GraphIrElectronCountsForm::Lit(vec![1, 1, 1])
            );
            assert_eq!(bond.to_rust().charge, GraphIrNumForm::Lit(-2));
            assert_eq!(bond.to_rust().unpaired_electrons, unpaired_electrons_form);
        });
    }

    #[rstest]
    fn test_multicenter_bond_form_new_constraints() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints =
                Py::new(py, MulticenterBondConstraintsForm::new(py, vec![ec])).unwrap();
            let bond = MulticenterBondForm::new(
                py,
                ElectronCountsLike::Lit(vec![1, 1, 1]),
                None,
                None,
                Some(constraints),
            );
            assert_eq!(
                bond.to_rust().constraints.electron_count(),
                &GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    #[case::undetermined("*")]
    #[case::electron_count("[1,1,1]#e6")]
    #[case::charge("[1,1,1]#c-2")]
    fn test_multicenter_bond_form_parse(#[case] dsl: &str) {
        let bond = MulticenterBondForm::parse(dsl).unwrap();
        assert_eq!(bond.__str__(), dsl);
        assert_eq!(
            bond.__repr__(),
            format!("MulticenterBondForm.parse('{dsl}')")
        );
    }

    #[rstest]
    fn test_multicenter_bond_form_parse_error() {
        assert!(MulticenterBondForm::parse("z").is_err());
    }

    #[rstest]
    fn test_multicenter_bond_form_electrons() {
        Python::attach(|py| {
            let mut bond =
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ]));
            assert_eq!(
                bond.electrons().to_rust(),
                GraphIrElectronCountsForm::Lit(vec![1, 1, 1])
            );
            bond.set_electrons(py, ElectronCountsLike::Lit(vec![2, 2]))
                .unwrap();
            assert_eq!(
                bond.electrons().to_rust(),
                GraphIrElectronCountsForm::Lit(vec![2, 2])
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_form_charge() {
        Python::attach(|py| {
            let mut bond =
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ]));
            bond.set_charge(py, NumLike::Lit(-1)).unwrap();
            assert_eq!(
                bond.charge(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(-1)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_form_unpaired_electrons() {
        Python::attach(|py| {
            let unpaired_electrons_form = GraphIrUnpairedElectronsForm::from((0_u8, 1_u8));
            let unpaired_electrons = Py::new(
                py,
                UnpairedElectronsForm::from_rust(py, &unpaired_electrons_form).unwrap(),
            )
            .unwrap();
            let mut bond =
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ]));
            bond.set_unpaired_electrons(py, unpaired_electrons.bind(py).borrow())
                .unwrap();
            assert_eq!(
                bond.unpaired_electrons(py).unwrap().to_rust(py),
                unpaired_electrons_form
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_form_set_constraints_from_view() {
        Python::attach(|py| {
            let src = Py::new(
                py,
                MulticenterBondForm::from_rust(
                    GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1])
                        .with_constraint(GraphIrMulticenterBondConstraintForm::electron_count(6)),
                ),
            )
            .unwrap();
            let view = Py::new(
                py,
                MulticenterBondConstraintsView {
                    storage: MulticenterBondConstraintsStorage::MulticenterBond(src),
                },
            )
            .unwrap();
            let dst = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ])),
            )
            .unwrap();
            MulticenterBondForm::set_constraints(
                dst.clone_ref(py),
                py,
                MulticenterBondConstraintsLike::View(view),
            )
            .unwrap();
            assert_eq!(
                dst.bind(py).borrow().to_rust().constraints.electron_count(),
                &GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_form_asdict() {
        Python::attach(|py| {
            let bond = MulticenterBondForm::from_rust(
                GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1])
                    .with_constraint(GraphIrMulticenterBondConstraintForm::electron_count(6)),
            );
            let dict = bond.asdict(py).unwrap();
            assert_eq!(dict.len(), 4);
            let electrons = dict.get_item("electrons").unwrap().unwrap();
            let expected =
                into_py_variant(py, ElectronCountsForm::Lit(TupleItems(vec![1, 1, 1]))).unwrap();
            assert!(electrons.eq(expected.bind(py)).unwrap());
            assert!(dict.contains("charge").unwrap());
            assert!(dict.contains("unpaired_electrons").unwrap());
            assert!(dict.contains("constraints").unwrap());
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_atom_ids() {
        Python::attach(|py| {
            let view = MulticenterBondView {
                owner: three_center_bond(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(view.id(py).unwrap(), 0);
            let atom_ids: Vec<u32> = view.atom_ids(py).unwrap().extract().unwrap();
            assert_eq!(atom_ids, vec![0, 1, 2]);
            assert_eq!(view.__repr__(py).unwrap(), "MulticenterBondView(id=0)");
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_electrons() {
        Python::attach(|py| {
            let owner = three_center_bond(py);
            let view = MulticenterBondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(
                view.electrons(py).unwrap().to_rust(),
                GraphIrElectronCountsForm::Lit(vec![1, 1, 1])
            );
            view.set_electrons(py, ElectronCountsLike::Lit(vec![2, 2, 2]))
                .unwrap();
            let fresh = MulticenterBondView {
                owner,
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(
                fresh.electrons(py).unwrap().to_rust(),
                GraphIrElectronCountsForm::Lit(vec![2, 2, 2])
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_charge() {
        Python::attach(|py| {
            let owner = three_center_bond(py);
            let view = MulticenterBondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            view.set_charge(py, NumLike::Lit(-1)).unwrap();
            let fresh = MulticenterBondView {
                owner,
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(
                fresh.charge(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(-1)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_unpaired_electrons() {
        Python::attach(|py| {
            let unpaired_electrons_form = GraphIrUnpairedElectronsForm::from((0_u8, 1_u8));
            let unpaired_electrons = Py::new(
                py,
                UnpairedElectronsForm::from_rust(py, &unpaired_electrons_form).unwrap(),
            )
            .unwrap();
            let owner = three_center_bond(py);
            let view = MulticenterBondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            view.set_unpaired_electrons(py, unpaired_electrons.bind(py).borrow())
                .unwrap();
            let fresh = MulticenterBondView {
                owner,
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(
                fresh.unpaired_electrons(py).unwrap().to_rust(py),
                unpaired_electrons_form
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_constraints() {
        Python::attach(|py| {
            let view = MulticenterBondView {
                owner: three_center_bond(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            match view.constraints(py).unwrap().storage {
                MulticenterBondConstraintsStorage::Molecule { id, .. } => {
                    assert_eq!(id, GraphIrMulticenterBondId(0))
                }
                _ => panic!("expected molecule-backed view"),
            }
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_set_constraints() {
        Python::attach(|py| {
            let owner = three_center_bond(py);
            let view = MulticenterBondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            let constraints = Py::new(
                py,
                MulticenterBondConstraintsForm::new(
                    py,
                    vec![into_py_variant(
                        py,
                        MulticenterBondConstraintForm::from_rust(
                            py,
                            &GraphIrMulticenterBondConstraintForm::electron_count(6),
                        )
                        .unwrap(),
                    )
                    .unwrap()],
                ),
            )
            .unwrap();
            view.set_constraints(py, MulticenterBondConstraintsLike::Container(constraints))
                .unwrap();
            let fresh = MulticenterBondView {
                owner,
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            assert_eq!(
                fresh
                    .constraints(py)
                    .unwrap()
                    .electron_count(py)
                    .unwrap()
                    .to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_view_asdict() {
        Python::attach(|py| {
            let view = MulticenterBondView {
                owner: three_center_bond(py),
                counter: 0,
                id: GraphIrMulticenterBondId(0),
            };
            let dict = view.asdict(py).unwrap();
            assert_eq!(dict.len(), 4);
            let electrons = dict.get_item("electrons").unwrap().unwrap();
            let expected =
                into_py_variant(py, ElectronCountsForm::Lit(TupleItems(vec![1, 1, 1]))).unwrap();
            assert!(electrons.eq(expected.bind(py)).unwrap());
            assert!(dict.contains("charge").unwrap());
            assert!(dict.contains("unpaired_electrons").unwrap());
            assert!(dict.contains("constraints").unwrap());
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_len_and_getitem() {
        Python::attach(|py| {
            let views = MulticenterBondViews {
                owner: three_center_bond(py),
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
    fn test_multicenter_bond_views_repr() {
        Python::attach(|py| {
            let views = MulticenterBondViews {
                owner: three_center_bond(py),
                counter: 0,
            };
            assert_eq!(views.__repr__(py).unwrap(), "MulticenterBondViews(len=1)");
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_setitem() {
        Python::attach(|py| {
            let owner = three_center_bond(py);
            let views = MulticenterBondViews {
                owner: owner.clone_ref(py),
                counter: 0,
            };
            let replacement = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    2, 2, 2,
                ])),
            )
            .unwrap();
            views
                .__setitem__(py, 0, replacement.bind(py).borrow())
                .unwrap();
            let view = views.__getitem__(py, 0).unwrap();
            // value replaced, members preserved
            assert_eq!(
                view.electrons(py).unwrap().to_rust(),
                GraphIrElectronCountsForm::Lit(vec![2, 2, 2])
            );
            let atom_ids: Vec<u32> = view.atom_ids(py).unwrap().extract().unwrap();
            assert_eq!(atom_ids, vec![0, 1, 2]);
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_setitem_error() {
        Python::attach(|py| {
            let views = MulticenterBondViews {
                owner: three_center_bond(py),
                counter: 0,
            };
            let replacement = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ])),
            )
            .unwrap();
            assert!(views
                .__setitem__(py, 5, replacement.bind(py).borrow())
                .is_err());
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_of() {
        Python::attach(|py| {
            let views = MulticenterBondViews {
                owner: three_center_bond(py),
                counter: 0,
            };
            assert_eq!(
                views
                    .of(py, vec![0, 1, 2])
                    .unwrap()
                    .unwrap()
                    .id(py)
                    .unwrap(),
                0
            );
            // a subset is not the bond's exact atom set
            assert!(views.of(py, vec![0, 1]).unwrap().is_none());
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_incident() {
        Python::attach(|py| {
            // three borons bonded plus one isolated boron (atom id 3)
            let molecule = GraphIrMolecule::from_entries(MoleculeEntries {
                atoms: vec![GraphIrAtomForm::from_element(ChemElement::B); 4],
                multicenter: vec![(
                    (0u32..3).map(GraphIrAtomId).collect(),
                    GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1]),
                )],
                ..Default::default()
            });
            let views = MulticenterBondViews {
                owner: Py::new(py, Molecule::from_rust(molecule)).unwrap(),
                counter: 0,
            };
            assert_eq!(
                views
                    .incident(py, 0)
                    .unwrap()
                    .iter()
                    .map(|v| v.id(py).unwrap())
                    .collect::<Vec<_>>(),
                vec![0]
            );
            assert!(views.incident(py, 3).unwrap().is_empty());
        });
    }

    #[rstest]
    fn test_multicenter_bond_views_iter() {
        Python::attach(|py| {
            let views = MulticenterBondViews {
                owner: three_center_bond(py),
                counter: 0,
            };
            let mut iter = views.__iter__(py).unwrap();
            assert_eq!(iter.__next__(py).unwrap().unwrap().id(py).unwrap(), 0);
            assert!(iter.__next__(py).unwrap().is_none());
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraint_key_roundtrip() {
        let key = MulticenterBondConstraintKey::from_rust(
            &GraphIrMulticenterBondConstraintKey::ElectronCount,
        );
        assert_eq!(
            key.to_rust(),
            GraphIrMulticenterBondConstraintKey::ElectronCount
        );
    }

    #[rstest]
    fn test_multicenter_bond_constraint_form_key() {
        Python::attach(|py| {
            let constraint = GraphIrMulticenterBondConstraintForm::electron_count(6);
            let key = MulticenterBondConstraintForm::from_rust(py, &constraint)
                .unwrap()
                .key(py);
            assert_eq!(
                key.to_rust(),
                GraphIrMulticenterBondConstraintKey::ElectronCount
            );
        });
    }

    #[rstest]
    #[case(GraphIrMulticenterBondConstraintForm::electron_count(6))]
    #[case(GraphIrMulticenterBondConstraintForm::electron_count(GraphIrNumForm::Undetermined))]
    fn test_multicenter_bond_constraint_form_roundtrip(
        #[case] form: GraphIrMulticenterBondConstraintForm,
    ) {
        Python::attach(|py| {
            assert_eq!(
                MulticenterBondConstraintForm::from_rust(py, &form)
                    .unwrap()
                    .to_rust(py),
                form
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_new() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            assert_eq!(constraints.__len__(), 1);
            assert_eq!(
                constraints.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_repr() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            assert_eq!(
                constraints.__repr__(py).unwrap(),
                "MulticenterBondConstraintsForm([MulticenterBondConstraintForm.ElectronCount(NumForm.Lit(6))])"
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_set() {
        Python::attach(|py| {
            let mut constraints = MulticenterBondConstraintsForm::new(py, vec![]);
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            constraints.set(py, ec);
            assert_eq!(constraints.__len__(), 1);
            assert_eq!(
                constraints.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_pop() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let mut constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            let key = into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap();
            let removed = constraints.pop(py, key).unwrap();
            match removed {
                Some(MulticenterBondConstraintForm::ElectronCount(v)) => {
                    assert_eq!(v.bind(py).borrow().to_rust(py), GraphIrNumForm::Lit(6))
                }
                _ => panic!("expected removed ElectronCount(Lit(6))"),
            }
            assert_eq!(constraints.__len__(), 0);
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_update() {
        Python::attach(|py| {
            let constraints = Py::new(py, MulticenterBondConstraintsForm::new(py, vec![])).unwrap();
            let mut other = GraphIrMulticenterBondConstraintsForm::new();
            other.set(GraphIrMulticenterBondConstraintForm::electron_count(6));
            MulticenterBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                MulticenterBondConstraintsUpdate::Container(
                    Py::new(py, MulticenterBondConstraintsForm::from_rust(other)).unwrap(),
                ),
            )
            .unwrap();
            let c = constraints.bind(py).borrow();
            assert_eq!(c.__len__(), 1);
            assert_eq!(
                c.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_update_entries() {
        Python::attach(|py| {
            let constraints = Py::new(py, MulticenterBondConstraintsForm::new(py, vec![])).unwrap();
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            MulticenterBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                MulticenterBondConstraintsUpdate::Entries(vec![ec]),
            )
            .unwrap();
            let c = constraints.bind(py).borrow();
            assert_eq!(c.__len__(), 1);
            assert_eq!(
                c.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    /// Regression: a container updating itself resolves `other` before the write borrow,
    /// so it is an idempotent no-op, not a RefCell double-borrow panic.
    #[rstest]
    fn test_multicenter_bond_constraints_form_update_self() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints =
                Py::new(py, MulticenterBondConstraintsForm::new(py, vec![ec])).unwrap();
            MulticenterBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                MulticenterBondConstraintsUpdate::Container(constraints.clone_ref(py)),
            )
            .unwrap();
            assert_eq!(
                constraints
                    .bind(py)
                    .borrow()
                    .electron_count(py)
                    .unwrap()
                    .to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    /// Regression: assigning a bond's own constraints view back to it snapshots before
    /// the write borrow, so it is a no-op, not a double-borrow panic.
    #[rstest]
    fn test_multicenter_bond_form_set_constraints_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(
                    GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1])
                        .with_constraint(GraphIrMulticenterBondConstraintForm::electron_count(6)),
                ),
            )
            .unwrap();
            let own_view = Py::new(
                py,
                MulticenterBondConstraintsView {
                    storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            MulticenterBondForm::set_constraints(
                bond.clone_ref(py),
                py,
                MulticenterBondConstraintsLike::View(own_view),
            )
            .unwrap();
            assert_eq!(
                bond.bind(py)
                    .borrow()
                    .to_rust()
                    .constraints
                    .electron_count(),
                &GraphIrNumForm::Lit(6)
            );
        });
    }

    /// Regression: a view updating from a view over the same bond resolves `other`
    /// before the write borrow, so it is an idempotent no-op, not a double-borrow panic.
    #[rstest]
    fn test_multicenter_bond_constraints_view_update_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(
                    GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1])
                        .with_constraint(GraphIrMulticenterBondConstraintForm::electron_count(6)),
                ),
            )
            .unwrap();
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
            };
            let other = Py::new(
                py,
                MulticenterBondConstraintsView {
                    storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            view.update(py, MulticenterBondConstraintsUpdate::View(other))
                .unwrap();
            assert_eq!(
                bond.bind(py)
                    .borrow()
                    .to_rust()
                    .constraints
                    .electron_count(),
                &GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_len_contains() {
        Python::attach(|py| {
            let empty = MulticenterBondConstraintsForm::new(py, vec![]);
            assert_eq!(empty.__len__(), 0);
            assert!(!empty.__contains__(
                py,
                into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap()
            ));
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            assert!(constraints.__contains__(
                py,
                into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap()
            ));
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_keys_values_items() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);

            let mut keys = constraints.__iter__(py).unwrap();
            assert_eq!(
                keys.__next__().unwrap().bind(py).borrow().to_rust(),
                GraphIrMulticenterBondConstraintKey::ElectronCount
            );
            assert!(keys.__next__().is_none());

            let mut values = constraints.values(py).unwrap();
            assert_eq!(
                values.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrMulticenterBondConstraintForm::electron_count(6)
            );

            let mut items = constraints.items(py).unwrap();
            let (key, value) = items.__next__().unwrap();
            assert_eq!(
                key.bind(py).borrow().to_rust(),
                GraphIrMulticenterBondConstraintKey::ElectronCount
            );
            assert_eq!(
                value.bind(py).borrow().to_rust(py),
                GraphIrMulticenterBondConstraintForm::electron_count(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_get() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            let present = constraints
                .get(
                    py,
                    into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap(),
                    None,
                )
                .unwrap();
            let expected = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap()
            .into_any();
            assert!(present.bind(py).eq(expected.bind(py)).unwrap());

            let empty = MulticenterBondConstraintsForm::new(py, vec![]);
            let absent = empty
                .get(
                    py,
                    into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap(),
                    None,
                )
                .unwrap();
            assert!(absent.bind(py).is_none());

            // a caller-supplied default is returned verbatim when the key is absent
            let sentinel = into_py_variant(py, MulticenterBondConstraintKey::ElectronCount())
                .unwrap()
                .into_any();
            let defaulted = empty
                .get(
                    py,
                    into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap(),
                    Some(sentinel.clone_ref(py)),
                )
                .unwrap();
            assert_eq!(defaulted.as_ptr(), sentinel.as_ptr());
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_electron_count() {
        Python::attach(|py| {
            let empty = MulticenterBondConstraintsForm::new(py, vec![]);
            assert_eq!(
                empty.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            assert_eq!(
                constraints.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_set_electron_count() {
        Python::attach(|py| {
            let mut constraints = MulticenterBondConstraintsForm::new(py, vec![]);
            constraints.set_electron_count(py, NumLike::Lit(6));
            assert_eq!(
                constraints.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_getitem_error() {
        Python::attach(|py| {
            let constraints = MulticenterBondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap();
            assert!(constraints.__getitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_delitem_error() {
        Python::attach(|py| {
            let mut constraints = MulticenterBondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap();
            assert!(constraints.__delitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_form_asdict() {
        Python::attach(|py| {
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = MulticenterBondConstraintsForm::new(py, vec![ec]);
            let dict = constraints.asdict(py).unwrap();
            assert_eq!(dict.len(), 1);
            let value = dict.get_item("electron_count").unwrap().unwrap();
            let expected =
                into_py_variant(py, NumForm::from_rust(py, &GraphIrNumForm::Lit(6)).unwrap())
                    .unwrap();
            assert!(value.eq(expected.bind(py)).unwrap());
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_set() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ])),
            )
            .unwrap();
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
            };
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, ec).unwrap();
            // a fresh view proves the write hit the standalone bond, not a copy
            let fresh = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            assert_eq!(
                fresh.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_pop() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(
                    GraphIrMulticenterBondForm::from_electrons(vec![1, 1, 1])
                        .with_constraint(GraphIrMulticenterBondConstraintForm::electron_count(6)),
                ),
            )
            .unwrap();
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
            };
            let removed = view
                .pop(
                    py,
                    into_py_variant(py, MulticenterBondConstraintKey::ElectronCount()).unwrap(),
                )
                .unwrap();
            match removed {
                Some(MulticenterBondConstraintForm::ElectronCount(v)) => {
                    assert_eq!(v.bind(py).borrow().to_rust(py), GraphIrNumForm::Lit(6))
                }
                _ => panic!("expected removed ElectronCount(Lit(6))"),
            }
            let fresh = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 0);
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_update() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ])),
            )
            .unwrap();
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
            };
            let mut other = GraphIrMulticenterBondConstraintsForm::new();
            other.set(GraphIrMulticenterBondConstraintForm::electron_count(6));
            view.update(
                py,
                MulticenterBondConstraintsUpdate::Container(
                    Py::new(py, MulticenterBondConstraintsForm::from_rust(other)).unwrap(),
                ),
            )
            .unwrap();
            let fresh = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            assert_eq!(
                fresh.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_set_electron_count() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(vec![
                    1, 1, 1,
                ])),
            )
            .unwrap();
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond.clone_ref(py)),
            };
            assert_eq!(
                view.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
            view.set_electron_count(py, NumLike::Lit(6)).unwrap();
            let fresh = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::MulticenterBond(bond),
            };
            assert_eq!(
                fresh.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_set_molecule_backed() {
        Python::attach(|py| {
            let owner = three_center_bond(py);
            let view = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: 0,
                    id: GraphIrMulticenterBondId(0),
                },
            };
            let ec = into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(
                    py,
                    &GraphIrMulticenterBondConstraintForm::electron_count(6),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, ec).unwrap();
            let fresh = MulticenterBondConstraintsView {
                storage: MulticenterBondConstraintsStorage::Molecule {
                    owner,
                    counter: 0,
                    id: GraphIrMulticenterBondId(0),
                },
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            assert_eq!(
                fresh.electron_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(6)
            );
        });
    }
}
