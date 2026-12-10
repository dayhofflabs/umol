//! Owned dative-bond forms and molecule-backed dative-bond views.

use std::str::FromStr;
use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyTuple};
use umol_graph_ir::ir::{
    AtomId as GraphIrAtomId, DativeBondForm as GraphIrDativeBondForm,
    DativeBondId as GraphIrDativeBondId, DativeBondUpdate as GraphIrDativeBondUpdate,
    DativeBondView as GraphIrDativeBondView, Molecule as GraphIrMolecule,
};

use crate::constraint::dative::{
    dative_bond_constraints_asdict, DativeBondConstraintsForm, DativeBondConstraintsLike,
    DativeBondConstraintsStorage, DativeBondConstraintsView,
};
#[cfg(test)]
use crate::constraint::dative::{
    DativeBondConstraintForm, DativeBondConstraintKey, DativeBondConstraintsUpdate,
};
use crate::convert::{hash_rust, TupleItems};
use crate::entity::EntityForm;
use crate::error::parse_error;
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};

/// Attribute updates for a dative bond.
#[pyclass(frozen, skip_from_py_object, module = "umol")]
#[derive(Clone)]
pub struct DativeBondUpdate(GraphIrDativeBondUpdate);

#[pymethods]
impl DativeBondUpdate {
    #[new]
    #[pyo3(signature = (*, order=None, constraints=None))]
    fn new(
        py: Python<'_>,
        order: Option<NumLike>,
        constraints: Option<DativeBondConstraintsLike>,
    ) -> PyResult<Self> {
        Ok(Self::from_rust(&GraphIrDativeBondUpdate {
            order: order.map(|value| value.to_rust(py)),
            constraints: constraints
                .map(|value| value.to_rust(py))
                .transpose()?
                .unwrap_or_default(),
        }))
    }

    /// Parse a dative-bond-update DSL string into a `DativeBondUpdate`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrDativeBondUpdate::from_str(s)
            .map(Self)
            .map_err(parse_error)
    }

    fn __str__(&self) -> String {
        self.0.to_string()
    }

    fn __repr__(&self) -> String {
        format!("DativeBondUpdate.parse('{}')", self.0)
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    /// Dative bond-order update, or `None` to leave unchanged.
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<Option<NumForm>> {
        self.0
            .order
            .as_ref()
            .map(|value| NumForm::from_rust(py, value))
            .transpose()
    }

    /// Read-only constraints borrowed from this update.
    #[getter]
    fn constraints(slf: Py<Self>) -> DativeBondConstraintsView {
        DativeBondConstraintsView {
            storage: DativeBondConstraintsStorage::Update(slf),
        }
    }
}

impl DativeBondUpdate {
    pub(crate) fn from_rust(update: &GraphIrDativeBondUpdate) -> Self {
        Self(update.clone())
    }

    pub(crate) fn to_rust(&self) -> &GraphIrDativeBondUpdate {
        &self.0
    }
}

/// A dative bond: order and bond-scope constraints.
#[pyclass(eq, module = "umol")]
pub struct DativeBondForm {
    value: GraphIrDativeBondForm,
    readonly: bool,
}

impl PartialEq for DativeBondForm {
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

#[pymethods]
impl DativeBondForm {
    /// Construct from an order — an `int` or a `NumForm` expression — optionally
    /// setting constraints.
    #[new]
    #[pyo3(signature = (order, *, constraints=None))]
    fn new(
        py: Python<'_>,
        order: NumLike,
        constraints: Option<Py<DativeBondConstraintsForm>>,
    ) -> Self {
        let mut bond = GraphIrDativeBondForm::new(order.to_rust(py));
        if let Some(constraints) = constraints {
            bond.constraints = constraints.bind(py).borrow().to_rust().clone();
        }
        DativeBondForm::from_rust(bond)
    }

    /// Parse a dative-bond-DSL string (e.g. `"1#R(6)"`) into a `DativeBondForm`.
    #[staticmethod]
    fn parse(s: &str) -> PyResult<Self> {
        GraphIrDativeBondForm::from_str(s)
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
        format!("DativeBondForm.parse('{}')", self.value)
    }

    /// Dative bond order (number of donated electron pairs).
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, &self.value.order)
    }

    #[setter]
    fn set_order(&mut self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.to_rust_mut()?.order = value.to_rust(py);
        Ok(())
    }

    /// The dative bond's constraints as a live handle onto this bond: reads borrow
    /// the current state, mutators write through to the bond in place.
    #[getter]
    fn constraints(slf: Py<Self>) -> DativeBondConstraintsView {
        DativeBondConstraintsView {
            storage: DativeBondConstraintsStorage::DativeBond(slf),
        }
    }

    /// Replace the whole constraint set (wipe-and-set) from a value container or
    /// a live view.
    #[setter]
    fn set_constraints(
        slf: Py<Self>,
        py: Python<'_>,
        value: DativeBondConstraintsLike,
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

    /// Return an independent writable copy of this dative-bond form.
    fn copy(&self) -> Self {
        Self::from_rust(self.to_rust().clone())
    }

    /// The fields as a dict keyed by field name; values are Python objects.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        dict.set_item("order", self.order(py)?)?;
        dict.set_item(
            "constraints",
            dative_bond_constraints_asdict(py, &self.value.constraints)?,
        )?;
        Ok(dict)
    }
}

impl DativeBondForm {
    /// The wrapped IR bond — read access for the bond-backed constraints view.
    pub(crate) fn to_rust(&self) -> &GraphIrDativeBondForm {
        &self.value
    }

    /// Mutable access to the wrapped IR bond — write access for the bond-backed
    /// constraints view.
    pub(crate) fn to_rust_mut(&mut self) -> PyResult<&mut GraphIrDativeBondForm> {
        if self.readonly {
            Err(PyTypeError::new_err("read-only entity form"))
        } else {
            Ok(&mut self.value)
        }
    }

    /// Wrap an owned Rust dative-bond form.
    pub(crate) fn from_rust(bond: GraphIrDativeBondForm) -> Self {
        Self {
            value: bond,
            readonly: false,
        }
    }
}

impl EntityForm for DativeBondForm {
    type RustForm = GraphIrDativeBondForm;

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
    DativeBondForm,
    GraphIrDativeBondForm,
    |_py: Python<'_>, value: GraphIrDativeBondForm| -> PyResult<DativeBondForm> {
        Ok(DativeBondForm::from_rust(value))
    }
);

/// A view of one dative bond within a molecule: a handle to the molecule plus the
/// bond's index. Field reads rebuild the transient Rust view; the molecule is never
/// copied. The acceptor and donor atom indices are read-only topology; the order
/// and constraints are the mutable bond value.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct DativeBondView {
    owner: Py<Molecule>,
    counter: u64,
    id: GraphIrDativeBondId,
}

impl DativeBondView {
    fn dative_bond<'a>(
        &self,
        molecule: &'a GraphIrMolecule,
    ) -> PyResult<GraphIrDativeBondView<'a>> {
        molecule
            .dative_bonds()
            .get(self.id)
            .ok_or_else(|| PyIndexError::new_err("dative bond id out of range"))
    }
}

#[pymethods]
impl DativeBondView {
    /// Integer ID of this dative bond within its owning molecule.
    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<u32> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(self.id.0)
    }

    /// The acceptor atom index (read-only — participants are topology, not part of
    /// the bond value).
    #[getter]
    fn acceptor(&self, py: Python<'_>) -> PyResult<u32> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(self.dative_bond(molecule.to_rust())?.acceptor_id().0)
    }

    /// The donor atom indices (read-only).
    #[getter]
    fn donors(&self, py: Python<'_>) -> PyResult<TupleItems<Vec<u32>>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(TupleItems(
            self.dative_bond(molecule.to_rust())?
                .donor_ids()
                .map(|donor| donor.0)
                .collect(),
        ))
    }

    /// All atom indices incident to this dative bond — the donors followed by the
    /// acceptor (read-only).
    #[getter]
    fn atom_ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        let atom_ids: Vec<u32> = self
            .dative_bond(molecule.to_rust())?
            .atom_ids()
            .map(|atom| atom.0)
            .collect();
        PyTuple::new(py, atom_ids)
    }

    /// Whether the stored bond order is undetermined.
    fn is_wildcard(&self, py: Python<'_>) -> PyResult<bool> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(self
            .dative_bond(molecule.to_rust())?
            .attributes()
            .is_wildcard())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(format!("DativeBondView(id={})", self.id.0))
    }

    /// Dative bond order (number of donated electron pairs).
    #[getter]
    fn order(&self, py: Python<'_>) -> PyResult<NumForm> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        NumForm::from_rust(
            py,
            &self.dative_bond(molecule.to_rust())?.attributes().order,
        )
    }

    #[setter]
    fn set_order(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        let value = value.to_rust(py);
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        molecule
            .to_rust_mut()
            .dative_bond_mut(self.id)
            .attributes_mut()
            .order = value;
        Ok(())
    }

    /// The dative bond's constraints as a live handle onto the molecule: reads borrow
    /// the current state, mutators write through to the bond in place.
    #[getter]
    fn constraints(&self, py: Python<'_>) -> PyResult<DativeBondConstraintsView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        Ok(DativeBondConstraintsView {
            storage: DativeBondConstraintsStorage::Molecule {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id: self.id,
            },
        })
    }

    /// Replace the whole constraint set of the backing bond in place (wipe-and-set)
    /// from a value container or a live view.
    #[setter]
    fn set_constraints(&self, py: Python<'_>, value: DativeBondConstraintsLike) -> PyResult<()> {
        let value = value.to_rust(py)?;
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        molecule
            .to_rust_mut()
            .dative_bond_mut(self.id)
            .attributes_mut()
            .constraints = value;
        Ok(())
    }

    /// The value fields as a dict keyed by field name; values are Python objects —
    /// symmetric with `DativeBondForm.asdict`, read through the view.
    fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondView))?;
        let bond = self.dative_bond(molecule.to_rust())?.attributes();
        let dict = PyDict::new(py);
        dict.set_item("order", NumForm::from_rust(py, &bond.order)?)?;
        dict.set_item(
            "constraints",
            dative_bond_constraints_asdict(py, &bond.constraints)?,
        )?;
        Ok(dict)
    }
}

/// Resolve a possibly-negative Python index (negative counts from the end) into an
/// existing dative bond id, or `IndexError`. `DativeBondId` is `RelationId`-backed
/// but contiguous for fresh molecules, so integer positions address it directly.
fn resolve_dative_bond_index(
    molecule: &GraphIrMolecule,
    index: isize,
) -> PyResult<GraphIrDativeBondId> {
    let count = molecule.dative_bonds().count();
    let resolved = if index < 0 {
        index + count as isize
    } else {
        index
    };
    if resolved < 0 {
        return Err(PyIndexError::new_err("dative bond id out of range"));
    }
    let id = GraphIrDativeBondId(resolved as u32);
    if molecule.dative_bonds().contains(id) {
        Ok(id)
    } else {
        Err(PyIndexError::new_err("dative bond id out of range"))
    }
}

/// The dative bonds of a molecule, indexed by integer position.
/// Whole-molecule mutation invalidates this accessor; ordinary attribute changes remain visible.
#[pyclass(module = "umol")]
pub struct DativeBondViews {
    owner: Py<Molecule>,
    counter: u64,
}

#[pymethods]
impl DativeBondViews {
    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        Ok(molecule.to_rust().dative_bonds().count())
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        Ok(format!(
            "DativeBondViews(len={})",
            molecule.to_rust().dative_bonds().count()
        ))
    }

    fn __getitem__(&self, py: Python<'_>, index: isize) -> PyResult<DativeBondView> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        let id = resolve_dative_bond_index(molecule.to_rust(), index)?;
        Ok(DativeBondView {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            id,
        })
    }

    /// Replace the whole dative bond value at `index` in place (participants unchanged).
    fn __setitem__(
        &self,
        py: Python<'_>,
        index: isize,
        bond: PyRef<'_, DativeBondForm>,
    ) -> PyResult<()> {
        let mut molecule = self.owner.try_borrow_mut(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        let id = resolve_dative_bond_index(molecule.to_rust(), index)?;
        *molecule.to_rust_mut().dative_bond_mut(id).attributes_mut() = bond.to_rust().clone();
        Ok(())
    }

    /// The dative bond with exactly this acceptor and donor set, or `None`.
    fn of(
        &self,
        py: Python<'_>,
        donors: Vec<u32>,
        acceptor: u32,
    ) -> PyResult<Option<DativeBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        let donor_ids: Vec<GraphIrAtomId> = donors.into_iter().map(GraphIrAtomId).collect();
        Ok(molecule
            .to_rust()
            .dative_bonds()
            .of_id(GraphIrAtomId(acceptor), &donor_ids)
            .map(|id| DativeBondView {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id,
            }))
    }

    /// The dative bonds incident on `atom` (as acceptor or donor).
    fn incident(&self, py: Python<'_>, atom: u32) -> PyResult<Vec<DativeBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        Ok(molecule
            .to_rust()
            .dative_bonds()
            .incident_ids(GraphIrAtomId(atom))
            .map(|id| DativeBondView {
                owner: self.owner.clone_ref(py),
                counter: self.counter,
                id,
            })
            .collect())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<DativeBondViewIter> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViews))?;
        let ids = molecule.to_rust().dative_bonds().ids().collect::<Vec<_>>();
        Ok(DativeBondViewIter {
            owner: self.owner.clone_ref(py),
            counter: self.counter,
            ids: ids.into_iter(),
        })
    }
}

impl DativeBondViews {
    /// Build the dative-bond-views handle for `owner` (the `.dative_bonds` accessor).
    pub(crate) fn new(owner: Py<Molecule>, py: Python<'_>) -> PyResult<DativeBondViews> {
        let counter = owner.try_borrow(py)?.view_counter();
        Ok(DativeBondViews { owner, counter })
    }
}

#[pyclass(module = "umol")]
struct DativeBondViewIter {
    owner: Py<Molecule>,
    counter: u64,
    ids: IntoIter<GraphIrDativeBondId>,
}

#[pymethods]
impl DativeBondViewIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        slf.owner
            .try_borrow(slf.py())?
            .check_access(slf.counter, stringify!(DativeBondViewIter))?;
        Ok(slf)
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<DativeBondView>> {
        let molecule = self.owner.try_borrow(py)?;
        molecule.check_access(self.counter, stringify!(DativeBondViewIter))?;
        Ok(self.ids.next().map(|id| DativeBondView {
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
        AtomForm as GraphIrAtomForm, BooleanForm as GraphIrBooleanForm,
        DativeBondConstraintForm as GraphIrDativeBondConstraintForm,
        DativeBondConstraintKey as GraphIrDativeBondConstraintKey,
        DativeBondConstraintsForm as GraphIrDativeBondConstraintsForm, MoleculeEntries,
        NumForm as GraphIrNumForm, RingScope as GraphIrRingScope,
    };

    use super::*;
    use crate::boolean::BooleanLike;
    use crate::constraint::ring::RingScope;
    use crate::convert::into_py_variant;

    /// An ammonia-borane adduct: borane B (id 0) accepts from ammonia N (id 1),
    /// dative bond id 0 (acceptor B, donor N, order 1).
    fn ammonia_borane(py: Python<'_>) -> Py<Molecule> {
        let molecule = GraphIrMolecule::from_entries(MoleculeEntries {
            atoms: vec![
                GraphIrAtomForm::from_element(ChemElement::B),
                GraphIrAtomForm::from_element(ChemElement::N),
            ],
            dative: vec![(
                vec![GraphIrAtomId(1)],
                GraphIrAtomId(0),
                GraphIrDativeBondForm::from_order(1),
            )],
            ..Default::default()
        });
        Py::new(py, Molecule::from_rust(molecule)).unwrap()
    }

    #[rstest]
    #[case::single("1")]
    #[case::aromatic("1#a")]
    #[case::ring_size("1#R(6)")]
    fn test_dative_bond_form_parse(#[case] dsl: &str) {
        let bond = DativeBondForm::parse(dsl).unwrap();
        assert_eq!(bond.__str__(), dsl);
        assert_eq!(bond.__repr__(), format!("DativeBondForm.parse('{dsl}')"));
    }

    #[rstest]
    fn test_dative_bond_form_parse_error() {
        assert!(DativeBondForm::parse("x#").is_err());
    }

    #[rstest]
    fn test_dative_bond_form_constraints() {
        let bond = DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1).with_constraint(
            GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
        ));
        assert_eq!(bond.to_rust().constraints.len(), 1);
    }

    #[rstest]
    fn test_dative_bond_form_set_constraints_from_view() {
        Python::attach(|py| {
            let src = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1).with_constraint(
                    GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = Py::new(
                py,
                DativeBondConstraintsView {
                    storage: DativeBondConstraintsStorage::DativeBond(src),
                },
            )
            .unwrap();
            let dst = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(2)),
            )
            .unwrap();
            DativeBondForm::set_constraints(
                dst.clone_ref(py),
                py,
                DativeBondConstraintsLike::View(view),
            )
            .unwrap();
            assert_eq!(
                *dst.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_dative_bond_view_order() {
        Python::attach(|py| {
            let view = DativeBondView {
                owner: ammonia_borane(py),
                counter: 0,
                id: GraphIrDativeBondId(0),
            };
            assert_eq!(view.id(py).unwrap(), 0);
            assert_eq!(view.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(1));
        });
    }

    #[rstest]
    fn test_dative_bond_view_participants() {
        Python::attach(|py| {
            let view = DativeBondView {
                owner: ammonia_borane(py),
                counter: 0,
                id: GraphIrDativeBondId(0),
            };
            assert_eq!(view.acceptor(py).unwrap(), 0);
            assert_eq!(view.donors(py).unwrap().0, vec![1]);
            // atom_ids is donors-then-acceptor
            let atom_ids: Vec<u32> = view.atom_ids(py).unwrap().extract().unwrap();
            assert_eq!(atom_ids, vec![1, 0]);
        });
    }

    #[rstest]
    fn test_dative_bond_view_set_order() {
        Python::attach(|py| {
            let owner = ammonia_borane(py);
            let view = DativeBondView {
                owner: owner.clone_ref(py),
                counter: 0,
                id: GraphIrDativeBondId(0),
            };
            view.set_order(py, NumLike::Lit(2)).unwrap();
            let fresh = DativeBondView {
                owner,
                counter: 0,
                id: GraphIrDativeBondId(0),
            };
            assert_eq!(fresh.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(2));
        });
    }

    #[rstest]
    fn test_dative_bond_view_constraints() {
        Python::attach(|py| {
            let view = DativeBondView {
                owner: ammonia_borane(py),
                counter: 0,
                id: GraphIrDativeBondId(0),
            };
            match view.constraints(py).unwrap().storage {
                DativeBondConstraintsStorage::Molecule { id, .. } => {
                    assert_eq!(id, GraphIrDativeBondId(0))
                }
                _ => panic!("expected molecule-backed view"),
            }
        });
    }

    #[rstest]
    fn test_dative_bond_views_len_and_getitem() {
        Python::attach(|py| {
            let views = DativeBondViews {
                owner: ammonia_borane(py),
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
    fn test_dative_bond_views_setitem() {
        Python::attach(|py| {
            let owner = ammonia_borane(py);
            let views = DativeBondViews {
                owner: owner.clone_ref(py),
                counter: 0,
            };
            let single = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(2)),
            )
            .unwrap();
            views.__setitem__(py, 0, single.bind(py).borrow()).unwrap();
            let view = views.__getitem__(py, 0).unwrap();
            // value replaced, participants preserved
            assert_eq!(view.order(py).unwrap().to_rust(py), GraphIrNumForm::Lit(2));
            assert_eq!(view.acceptor(py).unwrap(), 0);
            assert_eq!(view.donors(py).unwrap().0, vec![1]);
        });
    }

    #[rstest]
    fn test_dative_bond_views_setitem_error() {
        Python::attach(|py| {
            let views = DativeBondViews {
                owner: ammonia_borane(py),
                counter: 0,
            };
            let single = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(2)),
            )
            .unwrap();
            assert!(views.__setitem__(py, 5, single.bind(py).borrow()).is_err());
        });
    }

    #[rstest]
    fn test_dative_bond_views_of() {
        Python::attach(|py| {
            let views = DativeBondViews {
                owner: ammonia_borane(py),
                counter: 0,
            };
            // acceptor B(0), donor N(1)
            assert_eq!(
                views.of(py, vec![1], 0).unwrap().unwrap().id(py).unwrap(),
                0
            );
            // roles swapped: no such dative bond
            assert!(views.of(py, vec![0], 1).unwrap().is_none());
        });
    }

    #[rstest]
    fn test_dative_bond_views_incident() {
        Python::attach(|py| {
            // B(0) accepts from N(1); C(2) isolated
            let molecule = GraphIrMolecule::from_entries(MoleculeEntries {
                atoms: vec![
                    GraphIrAtomForm::from_element(ChemElement::B),
                    GraphIrAtomForm::from_element(ChemElement::N),
                    GraphIrAtomForm::from_element(ChemElement::C),
                ],
                dative: vec![(
                    vec![GraphIrAtomId(1)],
                    GraphIrAtomId(0),
                    GraphIrDativeBondForm::from_order(1),
                )],
                ..Default::default()
            });
            let views = DativeBondViews {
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
            assert_eq!(
                views
                    .incident(py, 1)
                    .unwrap()
                    .iter()
                    .map(|v| v.id(py).unwrap())
                    .collect::<Vec<_>>(),
                vec![0]
            );
            assert!(views.incident(py, 2).unwrap().is_empty());
        });
    }

    #[rstest]
    #[case(GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)))]
    #[case(GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::All, 2))]
    #[case(GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::Size(6), 1))]
    fn test_dative_bond_constraint_form_roundtrip(#[case] form: GraphIrDativeBondConstraintForm) {
        Python::attach(|py| {
            assert_eq!(
                DativeBondConstraintForm::from_rust(py, &form)
                    .unwrap()
                    .to_rust(py),
                form
            );
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_len_contains() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = DativeBondConstraintsForm::new(py, vec![aromatic, ring]);
            assert_eq!(constraints.__len__(), 2);
            assert!(constraints.__contains__(
                py,
                into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap()
            ));
            assert!(!constraints.__contains__(
                py,
                into_py_variant(
                    py,
                    DativeBondConstraintKey::RingMembership(
                        into_py_variant(py, RingScope::Size(5)).unwrap()
                    ),
                )
                .unwrap()
            ));
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_keys_values_items() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = DativeBondConstraintsForm::new(py, vec![aromatic, ring]);

            let mut keys = constraints.__iter__(py).unwrap();
            assert_eq!(
                keys.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrDativeBondConstraintKey::Aromatic
            );
            assert_eq!(
                keys.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrDativeBondConstraintKey::RingMembership(GraphIrRingScope::All)
            );
            assert!(keys.__next__().is_none());

            let mut values = constraints.values(py).unwrap();
            assert_eq!(
                values.__next__().unwrap().bind(py).borrow().to_rust(py),
                GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true))
            );

            let mut items = constraints.items(py).unwrap();
            let (key, value) = items.__next__().unwrap();
            assert_eq!(
                key.bind(py).borrow().to_rust(py),
                GraphIrDativeBondConstraintKey::Aromatic
            );
            assert_eq!(
                value.bind(py).borrow().to_rust(py),
                GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true))
            );
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_get() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = DativeBondConstraintsForm::new(py, vec![aromatic]);
            let present = constraints
                .get(
                    py,
                    into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap(),
                    None,
                )
                .unwrap();
            let expected = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap()
            .into_any();
            assert!(present.bind(py).eq(expected.bind(py)).unwrap());
            let sentinel_key = into_py_variant(
                py,
                DativeBondConstraintKey::RingMembership(
                    into_py_variant(py, RingScope::All()).unwrap(),
                ),
            )
            .unwrap();
            let absent = constraints
                .get(py, sentinel_key.clone_ref(py), None)
                .unwrap();
            assert!(absent.bind(py).is_none());
            let sentinel = sentinel_key.into_any();
            let defaulted = constraints
                .get(
                    py,
                    into_py_variant(
                        py,
                        DativeBondConstraintKey::RingMembership(
                            into_py_variant(py, RingScope::All()).unwrap(),
                        ),
                    )
                    .unwrap(),
                    Some(sentinel.clone_ref(py)),
                )
                .unwrap();
            assert_eq!(defaulted.as_ptr(), sentinel.as_ptr());
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_aromatic() {
        Python::attach(|py| {
            let empty = DativeBondConstraintsForm::new(py, vec![]);
            assert_eq!(empty.aromatic().to_rust(), GraphIrBooleanForm::Undetermined);
            assert_eq!(
                empty.ring_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Undetermined
            );
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints = DativeBondConstraintsForm::new(py, vec![aromatic]);
            assert_eq!(
                constraints.aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_ring_size_count() {
        Python::attach(|py| {
            let membership = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::Size(6), 1),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints =
                Py::new(py, DativeBondConstraintsForm::new(py, vec![membership])).unwrap();
            let proxy = DativeBondConstraintsForm::ring_size_count(constraints.clone_ref(py));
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
    fn test_dative_bond_constraints_form_set() {
        Python::attach(|py| {
            let mut constraints = DativeBondConstraintsForm::new(py, vec![]);
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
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
    fn test_dative_bond_constraints_form_pop() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let mut constraints = DativeBondConstraintsForm::new(py, vec![aromatic]);
            let removed = constraints
                .pop(
                    py,
                    into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap();
            match removed {
                Some(DativeBondConstraintForm::Aromatic(b)) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected removed Aromatic(Lit(true))"),
            }
            assert_eq!(constraints.__len__(), 0);
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_update() {
        Python::attach(|py| {
            let constraints = Py::new(py, DativeBondConstraintsForm::new(py, vec![])).unwrap();
            let mut other = GraphIrDativeBondConstraintsForm::new();
            other.set(GraphIrDativeBondConstraintForm::aromatic(
                GraphIrBooleanForm::Lit(true),
            ));
            other.set(GraphIrDativeBondConstraintForm::ring_membership(
                GraphIrRingScope::All,
                2,
            ));
            DativeBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                DativeBondConstraintsUpdate::Container(
                    Py::new(py, DativeBondConstraintsForm::from_rust(other)).unwrap(),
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
    fn test_dative_bond_constraints_form_update_entries() {
        Python::attach(|py| {
            let constraints = Py::new(py, DativeBondConstraintsForm::new(py, vec![])).unwrap();
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let ring = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::ring_membership(GraphIrRingScope::All, 2),
                )
                .unwrap(),
            )
            .unwrap();
            DativeBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                DativeBondConstraintsUpdate::Entries(vec![aromatic, ring]),
            )
            .unwrap();
            assert_eq!(constraints.bind(py).borrow().__len__(), 2);
        });
    }

    /// Regression: a container updating itself resolves `other` before the write borrow,
    /// so it is an idempotent no-op, not a RefCell double-borrow panic.
    #[rstest]
    fn test_dative_bond_constraints_form_update_self() {
        Python::attach(|py| {
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            let constraints =
                Py::new(py, DativeBondConstraintsForm::new(py, vec![aromatic])).unwrap();
            DativeBondConstraintsForm::update(
                constraints.clone_ref(py),
                py,
                DativeBondConstraintsUpdate::Container(constraints.clone_ref(py)),
            )
            .unwrap();
            assert_eq!(
                constraints.bind(py).borrow().aromatic().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    /// Regression: assigning a bond's own constraints view back to it snapshots before
    /// the write borrow, so it is a no-op, not a double-borrow panic.
    #[rstest]
    fn test_dative_bond_form_set_constraints_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1).with_constraint(
                    GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let own_view = Py::new(
                py,
                DativeBondConstraintsView {
                    storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            DativeBondForm::set_constraints(
                bond.clone_ref(py),
                py,
                DativeBondConstraintsLike::View(own_view),
            )
            .unwrap();
            assert_eq!(
                *bond.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    /// Regression: a view updating from a view over the same bond resolves `other`
    /// before the write borrow, so it is an idempotent no-op, not a double-borrow panic.
    #[rstest]
    fn test_dative_bond_constraints_view_update_self() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1).with_constraint(
                    GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            let other = Py::new(
                py,
                DativeBondConstraintsView {
                    storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
                },
            )
            .unwrap();
            view.update(py, DativeBondConstraintsUpdate::View(other))
                .unwrap();
            assert_eq!(
                *bond.bind(py).borrow().to_rust().constraints.aromatic(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_set_aromatic() {
        Python::attach(|py| {
            let mut constraints = DativeBondConstraintsForm::new(py, vec![]);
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
    fn test_dative_bond_constraints_form_set_ring_count() {
        Python::attach(|py| {
            let mut constraints = DativeBondConstraintsForm::new(py, vec![]);
            constraints.set_ring_count(py, NumLike::Lit(2));
            assert_eq!(
                constraints.ring_count(py).unwrap().to_rust(py),
                GraphIrNumForm::Lit(2)
            );
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_getitem_error() {
        Python::attach(|py| {
            let constraints = DativeBondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap();
            assert!(constraints.__getitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_form_delitem_error() {
        Python::attach(|py| {
            let mut constraints = DativeBondConstraintsForm::new(py, vec![]);
            let key = into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap();
            assert!(constraints.__delitem__(py, key).is_err());
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_view_set() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1)),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, aromatic).unwrap();
            // a fresh view proves the write hit the standalone bond, not a copy
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 1);
            match fresh
                .__getitem__(
                    py,
                    into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap()
            {
                DativeBondConstraintForm::Aromatic(b) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected Aromatic(Lit(true))"),
            }
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_view_pop() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1).with_constraint(
                    GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            let removed = view
                .pop(
                    py,
                    into_py_variant(py, DativeBondConstraintKey::Aromatic()).unwrap(),
                )
                .unwrap();
            match removed {
                Some(DativeBondConstraintForm::Aromatic(b)) => {
                    assert_eq!(b.bind(py).borrow().to_rust(), GraphIrBooleanForm::Lit(true))
                }
                _ => panic!("expected removed Aromatic(Lit(true))"),
            }
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 0);
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_view_update() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1)),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            let mut other = GraphIrDativeBondConstraintsForm::new();
            other.set(GraphIrDativeBondConstraintForm::aromatic(
                GraphIrBooleanForm::Lit(true),
            ));
            other.set(GraphIrDativeBondConstraintForm::ring_membership(
                GraphIrRingScope::All,
                2,
            ));
            view.update(
                py,
                DativeBondConstraintsUpdate::Container(
                    Py::new(py, DativeBondConstraintsForm::from_rust(other)).unwrap(),
                ),
            )
            .unwrap();
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond),
            };
            assert_eq!(fresh.__len__(py).unwrap(), 2);
        });
    }

    #[rstest]
    fn test_dative_bond_constraints_view_set_aromatic() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1)),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            assert_eq!(
                view.aromatic(py).unwrap().to_rust(),
                GraphIrBooleanForm::Undetermined
            );
            view.set_aromatic(py, BooleanLike::Lit(true)).unwrap();
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond),
            };
            assert_eq!(
                fresh.aromatic(py).unwrap().to_rust(),
                GraphIrBooleanForm::Lit(true)
            );
        });
    }

    #[rstest]
    fn test_dative_bond_ring_size_counts_value_backed() {
        Python::attach(|py| {
            let constraints = Py::new(py, DativeBondConstraintsForm::new(py, vec![])).unwrap();
            let proxy = DativeBondConstraintsForm::ring_size_count(constraints.clone_ref(py));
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
    fn test_dative_bond_ring_size_counts_bond_backed() {
        Python::attach(|py| {
            let bond = Py::new(
                py,
                DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1)),
            )
            .unwrap();
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond.clone_ref(py)),
            };
            view.ring_size_count(py)
                .unwrap()
                .__setitem__(py, 5, NumLike::Lit(1))
                .unwrap();
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::DativeBond(bond),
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
    fn test_dative_bond_ring_size_counts_len_iter_contains() {
        Python::attach(|py| {
            let constraints = Py::new(py, DativeBondConstraintsForm::new(py, vec![])).unwrap();
            let proxy = DativeBondConstraintsForm::ring_size_count(constraints.clone_ref(py));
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
    fn test_dative_bond_constraints_view_set_molecule_backed() {
        Python::attach(|py| {
            let owner = ammonia_borane(py);
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: 0,
                    id: GraphIrDativeBondId(0),
                },
            };
            let aromatic = into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(
                    py,
                    &GraphIrDativeBondConstraintForm::aromatic(GraphIrBooleanForm::Lit(true)),
                )
                .unwrap(),
            )
            .unwrap();
            view.set(py, aromatic).unwrap();
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::Molecule {
                    owner,
                    counter: 0,
                    id: GraphIrDativeBondId(0),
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
    fn test_dative_bond_ring_size_counts_molecule_backed() {
        Python::attach(|py| {
            let owner = ammonia_borane(py);
            let view = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: 0,
                    id: GraphIrDativeBondId(0),
                },
            };
            view.ring_size_count(py)
                .unwrap()
                .__setitem__(py, 6, NumLike::Lit(1))
                .unwrap();
            let fresh = DativeBondConstraintsView {
                storage: DativeBondConstraintsStorage::Molecule {
                    owner,
                    counter: 0,
                    id: GraphIrDativeBondId(0),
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
}
