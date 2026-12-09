//! Multicenter-bond constraint values, containers, and live views.

use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict};
use umol_graph_ir::ir::{
    MulticenterBondConstraintForm as GraphIrMulticenterBondConstraintForm,
    MulticenterBondConstraintKey as GraphIrMulticenterBondConstraintKey,
    MulticenterBondConstraintsForm as GraphIrMulticenterBondConstraintsForm,
    MulticenterBondConstraintsView as GraphIrMulticenterBondConstraintsView,
    MulticenterBondId as GraphIrMulticenterBondId,
};

use crate::convert::{hash_rust, into_py_variant, variant_repr};
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::multicenter::{MulticenterBondForm, MulticenterBondUpdate};
use crate::num::{NumForm, NumLike};

/// The key (identity) of a multicenter-bond constraint, for keyed lookup. The
/// single key `ElectronCount` is the bare discriminant (no sub-key).
#[pyclass(module = "umol")]
pub enum MulticenterBondConstraintKey {
    ElectronCount(),
}

#[pymethods]
impl MulticenterBondConstraintKey {
    pub(crate) fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    pub(crate) fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            MulticenterBondConstraintKey::ElectronCount() => ("ElectronCount", 0),
        };
        variant_repr(
            slf.bind(py).as_any(),
            "MulticenterBondConstraintKey",
            variant,
            arity,
        )
    }
}

impl MulticenterBondConstraintKey {
    pub(crate) fn from_rust(key: &GraphIrMulticenterBondConstraintKey) -> Self {
        match key {
            GraphIrMulticenterBondConstraintKey::ElectronCount => Self::ElectronCount(),
        }
    }

    pub(crate) fn to_rust(&self) -> GraphIrMulticenterBondConstraintKey {
        match self {
            Self::ElectronCount() => GraphIrMulticenterBondConstraintKey::ElectronCount,
        }
    }
}

/// A multicenter-bond-scope constraint: the asserted total electron count of the
/// bond (cross-checked against `sum(MulticenterBondForm::electrons)`).
#[pyclass(frozen, module = "umol")]
pub enum MulticenterBondConstraintForm {
    ElectronCount(Py<NumForm>),
}

#[pymethods]
impl MulticenterBondConstraintForm {
    /// The constraint's key (identity).
    #[getter]
    pub(crate) fn key(&self, py: Python<'_>) -> MulticenterBondConstraintKey {
        MulticenterBondConstraintKey::from_rust(&self.to_rust(py).key())
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let variant = match &*slf.bind(py).borrow() {
            MulticenterBondConstraintForm::ElectronCount(_) => "ElectronCount",
        };
        variant_repr(
            slf.bind(py).as_any(),
            "MulticenterBondConstraintForm",
            variant,
            1,
        )
    }
}

impl_py_lattice!(
    MulticenterBondConstraintForm,
    GraphIrMulticenterBondConstraintForm,
    |value: &MulticenterBondConstraintForm,
     py: Python<'_>|
     -> PyResult<GraphIrMulticenterBondConstraintForm> { Ok(value.to_rust(py)) },
    |py: Python<'_>,
     value: GraphIrMulticenterBondConstraintForm|
     -> PyResult<MulticenterBondConstraintForm> {
        MulticenterBondConstraintForm::from_rust(py, &value)
    }
);

impl MulticenterBondConstraintForm {
    pub(crate) fn from_rust(
        py: Python<'_>,
        form: &GraphIrMulticenterBondConstraintForm,
    ) -> PyResult<Self> {
        Ok(match form {
            GraphIrMulticenterBondConstraintForm::ElectronCount(v) => {
                Self::ElectronCount(into_py_variant(py, NumForm::from_rust(py, v)?)?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrMulticenterBondConstraintForm {
        match self {
            Self::ElectronCount(v) => {
                GraphIrMulticenterBondConstraintForm::ElectronCount(v.bind(py).borrow().to_rust(py))
            }
        }
    }
}

/// The argument to `update`: another constraint container (value or live view) or an
/// iterable of `MulticenterBondConstraintForm` (each `set`, last-wins).
#[derive(FromPyObject)]
pub(crate) enum MulticenterBondConstraintsUpdate {
    Container(Py<MulticenterBondConstraintsForm>),
    View(Py<MulticenterBondConstraintsView>),
    Entries(Vec<Py<MulticenterBondConstraintForm>>),
}

impl MulticenterBondConstraintsUpdate {
    /// Read every Python object into owned data — no write target is touched. Callers
    /// resolve *before* taking the write borrow so a view (or container) that aliases the
    /// same bond is read while nothing is borrowed (otherwise
    /// `bond.constraints.update(bond.constraints)` self-aliases into a double-borrow panic).
    pub(crate) fn resolve(
        &self,
        py: Python<'_>,
    ) -> PyResult<ResolvedMulticenterBondConstraintsUpdate> {
        Ok(match self {
            MulticenterBondConstraintsUpdate::Container(c) => {
                ResolvedMulticenterBondConstraintsUpdate::Overlay(
                    c.bind(py).borrow().to_rust().clone(),
                )
            }
            MulticenterBondConstraintsUpdate::View(v) => {
                ResolvedMulticenterBondConstraintsUpdate::Overlay(
                    v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))?,
                )
            }
            MulticenterBondConstraintsUpdate::Entries(entries) => {
                ResolvedMulticenterBondConstraintsUpdate::Entries(
                    entries
                        .iter()
                        .map(|entry| entry.bind(py).borrow().to_rust(py))
                        .collect(),
                )
            }
        })
    }
}

/// A `MulticenterBondConstraintsUpdate` with all Python-object reads already done, so it
/// can be applied under a write borrow without re-entering Python.
pub(crate) enum ResolvedMulticenterBondConstraintsUpdate {
    /// A whole container (from another container or a live view): overlaid via `update`
    /// (last-wins per key; undetermined entries remove).
    Overlay(GraphIrMulticenterBondConstraintsForm),
    /// Loose entries: `set` each (last-wins; undetermined entries stored, not removed).
    Entries(Vec<GraphIrMulticenterBondConstraintForm>),
}

impl ResolvedMulticenterBondConstraintsUpdate {
    /// Overlay onto `target` in place. No Python reads.
    pub(crate) fn apply(self, target: &mut GraphIrMulticenterBondConstraintsForm) {
        match self {
            ResolvedMulticenterBondConstraintsUpdate::Overlay(overlay) => target.update(&overlay),
            ResolvedMulticenterBondConstraintsUpdate::Entries(entries) => {
                for entry in entries {
                    target.set(entry);
                }
            }
        }
    }
}

/// A whole-container argument that snapshots either a value container or a live view
/// — for the multicenter bond `constraints` setter, which accepts either.
#[derive(FromPyObject)]
pub(crate) enum MulticenterBondConstraintsLike {
    Container(Py<MulticenterBondConstraintsForm>),
    View(Py<MulticenterBondConstraintsView>),
}

impl MulticenterBondConstraintsLike {
    pub(crate) fn to_rust(
        &self,
        py: Python<'_>,
    ) -> PyResult<GraphIrMulticenterBondConstraintsForm> {
        match self {
            MulticenterBondConstraintsLike::Container(c) => {
                Ok(c.bind(py).borrow().to_rust().clone())
            }
            MulticenterBondConstraintsLike::View(v) => {
                v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))
            }
        }
    }
}

/// The multicenter-bond-scope constraints on a multicenter bond, in kind-sorted order.
/// Mutable, hence value-equal but unhashable (matching `MulticenterBondForm`).
#[pyclass(eq, module = "umol")]
#[derive(PartialEq)]
pub struct MulticenterBondConstraintsForm(GraphIrMulticenterBondConstraintsForm);

#[pymethods]
impl MulticenterBondConstraintsForm {
    /// Build from a sequence of constraints (a later entry of the same key replaces
    /// an earlier one, last-wins).
    #[new]
    pub(crate) fn new(py: Python<'_>, entries: Vec<Py<MulticenterBondConstraintForm>>) -> Self {
        let mut constraints = GraphIrMulticenterBondConstraintsForm::new();
        constraints.extend(
            entries
                .into_iter()
                .map(|entry| entry.bind(py).borrow().to_rust(py)),
        );
        MulticenterBondConstraintsForm(constraints)
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut parts = Vec::with_capacity(self.0.len());
        for entry in self.0.iter() {
            let value = into_py_variant(py, MulticenterBondConstraintForm::from_rust(py, entry)?)?;
            parts.push(value.bind(py).as_any().repr()?.extract::<String>()?);
        }
        Ok(format!(
            "MulticenterBondConstraintsForm([{}])",
            parts.join(", ")
        ))
    }

    /// Insert `c`, replacing any existing entry of the same key (last-wins).
    pub(crate) fn set(&mut self, py: Python<'_>, c: Py<MulticenterBondConstraintForm>) {
        self.0.set(c.bind(py).borrow().to_rust(py));
    }

    /// Remove the entry with the given key, returning it if present (dict `pop`).
    pub(crate) fn pop(
        &mut self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        self.0
            .remove(key.bind(py).borrow().to_rust())
            .map(|c| MulticenterBondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Overlay `other` onto self in place — another container, a live view, or an
    /// iterable of `MulticenterBondConstraintForm` (last-wins per key; undetermined entries
    /// remove). Takes `slf` by handle so `other` is fully read *before* the write borrow —
    /// `cs.update(cs)` on the same container is then a no-op, not a double-borrow panic.
    pub(crate) fn update(
        slf: Py<Self>,
        py: Python<'_>,
        other: MulticenterBondConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        resolved.apply(&mut slf.borrow_mut(py).0);
        Ok(())
    }

    pub(crate) fn __len__(&self) -> usize {
        self.0.len()
    }

    /// Iterate the constraint keys (mapping-style, canonical order).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintKeyIter> {
        multicenter_bond_constraint_keys(py, &self.0)
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintKeyIter> {
        multicenter_bond_constraint_keys(py, &self.0)
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintIter> {
        multicenter_bond_constraints_iter(py, &self.0)
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintItemsIter> {
        multicenter_bond_constraint_items(py, &self.0)
    }

    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.0
            .asserted(key)
            .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.0
            .asserted_complete(key)
            .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.0.get(key.bind(py).borrow().to_rust()) {
            Some(constraint) => Ok(into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(py, constraint)?,
            )?
            .into_any()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    /// The constraint with the given key; raises `KeyError` if absent.
    pub(crate) fn __getitem__(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<MulticenterBondConstraintForm> {
        match self.0.get(key.bind(py).borrow().to_rust()) {
            Some(constraint) => MulticenterBondConstraintForm::from_rust(py, constraint),
            None => Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            )),
        }
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &mut self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<()> {
        if self.0.remove(key.bind(py).borrow().to_rust()).is_some() {
            Ok(())
        } else {
            Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            ))
        }
    }

    pub(crate) fn __contains__(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> bool {
        self.0.contains(key.bind(py).borrow().to_rust())
    }

    /// The asserted total electron count; `Undetermined` when no `ElectronCount`
    /// constraint is present (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn electron_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, self.0.electron_count())
    }

    #[setter]
    pub(crate) fn set_electron_count(&mut self, py: Python<'_>, value: NumLike) {
        self.0
            .set(GraphIrMulticenterBondConstraintForm::electron_count(
                value.to_rust(py),
            ));
    }

    /// The present constraints as a dict keyed by snake_case name; values are the
    /// Python values.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        multicenter_bond_constraints_asdict(py, &self.0)
    }
}

impl MulticenterBondConstraintsForm {
    /// The wrapped IR constraints — read access for multicenter bond construction.
    pub(crate) fn to_rust(&self) -> &GraphIrMulticenterBondConstraintsForm {
        &self.0
    }

    /// Wrap IR constraints (the hold-the-value `from_rust` bridge). Test-only —
    /// in-crate construction wraps `MulticenterBondConstraintsForm(..)` directly.
    #[allow(
        dead_code,
        reason = "Rust-to-Python conversion for standalone constraint values"
    )]
    pub(crate) fn from_rust(constraints: GraphIrMulticenterBondConstraintsForm) -> Self {
        MulticenterBondConstraintsForm(constraints)
    }
}

impl_py_lattice!(
    borrowed,
    MulticenterBondConstraintsForm,
    GraphIrMulticenterBondConstraintsForm,
    |_py: Python<'_>,
     value: GraphIrMulticenterBondConstraintsForm|
     -> PyResult<MulticenterBondConstraintsForm> { Ok(MulticenterBondConstraintsForm(value)) }
);

/// Build the per-constraint iterator handle from a borrowed container.
pub(crate) fn multicenter_bond_constraints_iter(
    py: Python<'_>,
    constraints: &GraphIrMulticenterBondConstraintsForm,
) -> PyResult<MulticenterBondConstraintIter> {
    let entries = constraints
        .iter()
        .map(|constraint| {
            into_py_variant(
                py,
                MulticenterBondConstraintForm::from_rust(py, constraint)?,
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(MulticenterBondConstraintIter {
        entries: entries.into_iter(),
    })
}

/// Build the key iterator handle from a borrowed container (mapping-style keys).
pub(crate) fn multicenter_bond_constraint_keys(
    py: Python<'_>,
    constraints: &GraphIrMulticenterBondConstraintsForm,
) -> PyResult<MulticenterBondConstraintKeyIter> {
    let keys = constraints
        .iter()
        .map(|constraint| {
            into_py_variant(
                py,
                MulticenterBondConstraintKey::from_rust(&constraint.key()),
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(MulticenterBondConstraintKeyIter {
        keys: keys.into_iter(),
    })
}

/// Build the item iterator handle (`(key, constraint)` pairs) from a borrowed container.
pub(crate) fn multicenter_bond_constraint_items(
    py: Python<'_>,
    constraints: &GraphIrMulticenterBondConstraintsForm,
) -> PyResult<MulticenterBondConstraintItemsIter> {
    let items = constraints
        .iter()
        .map(|constraint| {
            Ok((
                into_py_variant(
                    py,
                    MulticenterBondConstraintKey::from_rust(&constraint.key()),
                )?,
                into_py_variant(
                    py,
                    MulticenterBondConstraintForm::from_rust(py, constraint)?,
                )?,
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(MulticenterBondConstraintItemsIter {
        items: items.into_iter(),
    })
}

/// The present constraints as a dict keyed by snake_case name; values are the
/// Python values.
pub(crate) fn multicenter_bond_constraints_asdict<'py>(
    py: Python<'py>,
    constraints: &GraphIrMulticenterBondConstraintsForm,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for entry in constraints.iter() {
        match entry {
            GraphIrMulticenterBondConstraintForm::ElectronCount(v) => {
                dict.set_item("electron_count", NumForm::from_rust(py, v)?)?
            }
        }
    }
    Ok(dict)
}

/// Owner of the constraints exposed by MulticenterBondConstraintsView.
pub(crate) enum MulticenterBondConstraintsStorage {
    Update(Py<MulticenterBondUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrMulticenterBondId,
    },
    MulticenterBond(Py<MulticenterBondForm>),
}

/// A view of one multicenter bond's constraints, retaining its molecule, MulticenterBondForm,
/// or MulticenterBondUpdate owner. Reads borrow the stored constraints; mutations write
/// through when the owner is mutable. Whole-molecule mutation invalidates
/// molecule-backed views.
/// Semantic readings return independent normal values; None is bottom.
/// Derivation, evidence, and comparisons require molecule context.
/// Views obtained from MulticenterBondUpdate are read-only; writes raise TypeError.
#[pyclass(module = "umol")]
pub struct MulticenterBondConstraintsView {
    pub(crate) storage: MulticenterBondConstraintsStorage,
}

impl MulticenterBondConstraintsView {
    fn read_view<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(GraphIrMulticenterBondConstraintsView<'_>) -> PyResult<R>,
    ) -> PyResult<R> {
        let MulticenterBondConstraintsStorage::Molecule { owner, counter, id } = &self.storage
        else {
            return Err(PyValueError::new_err(
                "MulticenterBondConstraintsView requires molecule context",
            ));
        };
        let molecule = owner.try_borrow(py)?;
        molecule.check_access(*counter, stringify!(MulticenterBondConstraintsView))?;
        let entity = molecule
            .to_rust()
            .multicenter_bonds()
            .get(*id)
            .ok_or_else(|| PyIndexError::new_err("multicenter bond id out of range"))?;
        let view = entity.constraints();
        f(view)
    }

    /// Borrow the backing bond's constraints and read one item through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrMulticenterBondConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            MulticenterBondConstraintsStorage::Update(owner) => {
                f(&owner.try_borrow(py)?.to_rust().constraints)
            }
            MulticenterBondConstraintsStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(MulticenterBondConstraintsView))?;
                let view = molecule
                    .to_rust()
                    .multicenter_bonds()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("multicenter bond id out of range"))?;
                f(&view.attributes().constraints)
            }
            MulticenterBondConstraintsStorage::MulticenterBond(bond) => {
                let bond = bond.bind(py).borrow();
                f(&bond.to_rust().constraints)
            }
        }
    }

    /// Set one constraint on the backing bond in place (last-wins per key).
    pub(crate) fn set_form(
        &self,
        py: Python<'_>,
        constraint: GraphIrMulticenterBondConstraintForm,
    ) -> PyResult<()> {
        match &self.storage {
            MulticenterBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "MulticenterBondUpdate constraints are read-only",
            )),
            MulticenterBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(MulticenterBondConstraintsView))?;
                if !molecule.to_rust().multicenter_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("multicenter bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().multicenter_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                cs.set(constraint);
                Ok(())
            }
            MulticenterBondConstraintsStorage::MulticenterBond(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                cs.set(constraint);
                Ok(())
            }
        }
    }

    /// Remove one key from the backing bond in place, returning the removed entry.
    pub(crate) fn remove_form(
        &self,
        py: Python<'_>,
        key: GraphIrMulticenterBondConstraintKey,
    ) -> PyResult<Option<GraphIrMulticenterBondConstraintForm>> {
        match &self.storage {
            MulticenterBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "MulticenterBondUpdate constraints are read-only",
            )),
            MulticenterBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(MulticenterBondConstraintsView))?;
                if !molecule.to_rust().multicenter_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("multicenter bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().multicenter_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                Ok(cs.remove(key))
            }
            MulticenterBondConstraintsStorage::MulticenterBond(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                Ok(cs.remove(key))
            }
        }
    }
}

#[pymethods]
impl MulticenterBondConstraintsView {
    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read(py, |view| {
            view.asserted(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read(py, |view| {
            view.asserted_complete(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection; None is bottom and undetermined is top.
    /// Raises ValueError without molecule context.
    fn derived(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.derived(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection with closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn derived_complete(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.derived_complete(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Meet the own assertion with derived and additional evidence; None is bottom.
    /// Raises ValueError without molecule context.
    fn evidenced(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.evidenced(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read combined evidence with relation closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn evidenced_complete(
        &self,
        py: Python<'_>,
        key: &MulticenterBondConstraintKey,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.evidenced_complete(key)
                .map(|value| MulticenterBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Whether complete evidence satisfies every pattern entry.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn satisfies(
        &self,
        py: Python<'_>,
        pattern: &MulticenterBondConstraintsForm,
    ) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.satisfies(&pattern.0)))
    }

    /// Whether open evidence is compatible with every entry of other.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn is_compatible(
        &self,
        py: Python<'_>,
        other: &MulticenterBondConstraintsForm,
    ) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.is_compatible(&other.0)))
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let count = self.read(py, |cs| Ok(cs.len()))?;
        Ok(format!("MulticenterBondConstraintsView({count} entries)"))
    }

    /// Insert `c` on the bond in place, replacing any existing entry of the same key
    /// (last-wins).
    pub(crate) fn set(&self, py: Python<'_>, c: Py<MulticenterBondConstraintForm>) -> PyResult<()> {
        self.set_form(py, c.bind(py).borrow().to_rust(py))
    }

    /// Remove the entry with the given key from the bond in place, returning it if
    /// present (dict `pop`).
    pub(crate) fn pop(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<Option<MulticenterBondConstraintForm>> {
        self.remove_form(py, key.bind(py).borrow().to_rust())?
            .map(|c| MulticenterBondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<()> {
        if self
            .remove_form(py, key.bind(py).borrow().to_rust())?
            .is_some()
        {
            Ok(())
        } else {
            Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            ))
        }
    }

    /// Overlay `other` onto the bond's constraints in place — another container, a live
    /// view, or an iterable of `MulticenterBondConstraintForm` (last-wins per key;
    /// undetermined entries remove). Resolves `other` to owned data *before* the write
    /// borrow, so a view aliasing the same bond is not a double-borrow panic.
    pub(crate) fn update(
        &self,
        py: Python<'_>,
        other: MulticenterBondConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        match &self.storage {
            MulticenterBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "MulticenterBondUpdate constraints are read-only",
            )),
            MulticenterBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(MulticenterBondConstraintsView))?;
                if !molecule.to_rust().multicenter_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("multicenter bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().multicenter_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                resolved.apply(cs);
                Ok(())
            }
            MulticenterBondConstraintsStorage::MulticenterBond(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                resolved.apply(cs);
                Ok(())
            }
        }
    }

    pub(crate) fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        self.read(py, |cs| Ok(cs.len()))
    }

    /// Iterate the constraint keys (mapping-style, canonical order).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintKeyIter> {
        self.read(py, |cs| multicenter_bond_constraint_keys(py, cs))
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintKeyIter> {
        self.read(py, |cs| multicenter_bond_constraint_keys(py, cs))
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintIter> {
        self.read(py, |cs| multicenter_bond_constraints_iter(py, cs))
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<MulticenterBondConstraintItemsIter> {
        self.read(py, |cs| multicenter_bond_constraint_items(py, cs))
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let key = key.bind(py).borrow().to_rust();
        let found = self.read(py, |cs| {
            cs.get(key)
                .map(|constraint| MulticenterBondConstraintForm::from_rust(py, constraint))
                .transpose()
        })?;
        match found {
            Some(constraint) => Ok(into_py_variant(py, constraint)?.into_any()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    /// The constraint with the given key; raises `KeyError` if absent.
    pub(crate) fn __getitem__(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<MulticenterBondConstraintForm> {
        let rust_key = key.bind(py).borrow().to_rust();
        let found = self.read(py, |cs| {
            cs.get(rust_key)
                .map(|constraint| MulticenterBondConstraintForm::from_rust(py, constraint))
                .transpose()
        })?;
        match found {
            Some(constraint) => Ok(constraint),
            None => Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            )),
        }
    }

    pub(crate) fn __contains__(
        &self,
        py: Python<'_>,
        key: Py<MulticenterBondConstraintKey>,
    ) -> PyResult<bool> {
        let key = key.bind(py).borrow().to_rust();
        self.read(py, |cs| Ok(cs.contains(key)))
    }

    /// The asserted total electron count; `Undetermined` when no `ElectronCount`
    /// constraint is present (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn electron_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        self.read(py, |cs| NumForm::from_rust(py, cs.electron_count()))
    }

    #[setter]
    pub(crate) fn set_electron_count(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.set_form(
            py,
            GraphIrMulticenterBondConstraintForm::electron_count(value.to_rust(py)),
        )
    }

    /// The present constraints as a dict keyed by snake_case name.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.read(py, |cs| multicenter_bond_constraints_asdict(py, cs))
    }
}

#[pyclass(module = "umol")]
pub(crate) struct MulticenterBondConstraintIter {
    entries: IntoIter<Py<MulticenterBondConstraintForm>>,
}

#[pymethods]
impl MulticenterBondConstraintIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<MulticenterBondConstraintForm>> {
        self.entries.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct MulticenterBondConstraintKeyIter {
    keys: IntoIter<Py<MulticenterBondConstraintKey>>,
}

#[pymethods]
impl MulticenterBondConstraintKeyIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<MulticenterBondConstraintKey>> {
        self.keys.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct MulticenterBondConstraintItemsIter {
    items: IntoIter<(
        Py<MulticenterBondConstraintKey>,
        Py<MulticenterBondConstraintForm>,
    )>,
}

#[pymethods]
impl MulticenterBondConstraintItemsIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(
        &mut self,
    ) -> Option<(
        Py<MulticenterBondConstraintKey>,
        Py<MulticenterBondConstraintForm>,
    )> {
        self.items.next()
    }
}
