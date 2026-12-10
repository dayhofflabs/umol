//! Aromatic-system constraint values, containers, and live views.

use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict};
use umol_graph_ir::ir::{
    AromaticSystemConstraintForm as GraphIrAromaticSystemConstraintForm,
    AromaticSystemConstraintKey as GraphIrAromaticSystemConstraintKey,
    AromaticSystemConstraintsForm as GraphIrAromaticSystemConstraintsForm,
    AromaticSystemConstraintsView as GraphIrAromaticSystemConstraintsView,
    AromaticSystemId as GraphIrAromaticSystemId,
};

use crate::aromatic::{AromaticSystemForm, AromaticSystemUpdate};
use crate::convert::{hash_rust, into_py_variant, variant_repr};
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};

/// The key (identity) of an aromatic-system constraint, for keyed lookup. The
/// single key `ElectronCount` is the bare discriminant (no sub-key).
#[pyclass(module = "umol")]
pub enum AromaticSystemConstraintKey {
    ElectronCount(),
}

#[pymethods]
impl AromaticSystemConstraintKey {
    pub(crate) fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    pub(crate) fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            AromaticSystemConstraintKey::ElectronCount() => ("ElectronCount", 0),
        };
        variant_repr(
            slf.bind(py).as_any(),
            "AromaticSystemConstraintKey",
            variant,
            arity,
        )
    }
}

impl AromaticSystemConstraintKey {
    pub(crate) fn from_rust(key: &GraphIrAromaticSystemConstraintKey) -> Self {
        match key {
            GraphIrAromaticSystemConstraintKey::ElectronCount => Self::ElectronCount(),
        }
    }

    pub(crate) fn to_rust(&self) -> GraphIrAromaticSystemConstraintKey {
        match self {
            Self::ElectronCount() => GraphIrAromaticSystemConstraintKey::ElectronCount,
        }
    }
}

/// An aromatic-system-scope constraint: the asserted total π-electron count of the
/// system (cross-checked against `sum(AromaticSystemForm::electrons)`).
#[pyclass(frozen, module = "umol")]
pub enum AromaticSystemConstraintForm {
    ElectronCount(Py<NumForm>),
}

#[pymethods]
impl AromaticSystemConstraintForm {
    /// The constraint's key (identity).
    #[getter]
    pub(crate) fn key(&self, py: Python<'_>) -> AromaticSystemConstraintKey {
        AromaticSystemConstraintKey::from_rust(&self.to_rust(py).key())
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let variant = match &*slf.bind(py).borrow() {
            AromaticSystemConstraintForm::ElectronCount(_) => "ElectronCount",
        };
        variant_repr(
            slf.bind(py).as_any(),
            "AromaticSystemConstraintForm",
            variant,
            1,
        )
    }
}

impl_py_lattice!(
    AromaticSystemConstraintForm,
    GraphIrAromaticSystemConstraintForm,
    |value: &AromaticSystemConstraintForm,
     py: Python<'_>|
     -> PyResult<GraphIrAromaticSystemConstraintForm> { Ok(value.to_rust(py)) },
    |py: Python<'_>,
     value: GraphIrAromaticSystemConstraintForm|
     -> PyResult<AromaticSystemConstraintForm> {
        AromaticSystemConstraintForm::from_rust(py, &value)
    }
);

impl AromaticSystemConstraintForm {
    pub(crate) fn from_rust(
        py: Python<'_>,
        form: &GraphIrAromaticSystemConstraintForm,
    ) -> PyResult<Self> {
        Ok(match form {
            GraphIrAromaticSystemConstraintForm::ElectronCount(v) => {
                Self::ElectronCount(into_py_variant(py, NumForm::from_rust(py, v)?)?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrAromaticSystemConstraintForm {
        match self {
            Self::ElectronCount(v) => {
                GraphIrAromaticSystemConstraintForm::ElectronCount(v.bind(py).borrow().to_rust(py))
            }
        }
    }
}

/// The argument to `update`: another constraint container (value or live view) or an
/// iterable of `AromaticSystemConstraintForm` (each `set`, last-wins).
#[derive(FromPyObject)]
pub(crate) enum AromaticSystemConstraintsUpdate {
    Container(Py<AromaticSystemConstraintsForm>),
    View(Py<AromaticSystemConstraintsView>),
    Entries(Vec<Py<AromaticSystemConstraintForm>>),
}

impl AromaticSystemConstraintsUpdate {
    /// Read every Python object into owned data — no write target is touched. Callers
    /// resolve *before* taking the write borrow so a view (or container) that aliases the
    /// same system is read while nothing is borrowed (otherwise
    /// `sys.constraints.update(sys.constraints)` self-aliases into a double-borrow panic).
    pub(crate) fn resolve(
        &self,
        py: Python<'_>,
    ) -> PyResult<ResolvedAromaticSystemConstraintsUpdate> {
        Ok(match self {
            AromaticSystemConstraintsUpdate::Container(c) => {
                ResolvedAromaticSystemConstraintsUpdate::Overlay(
                    c.bind(py).borrow().to_rust().clone(),
                )
            }
            AromaticSystemConstraintsUpdate::View(v) => {
                ResolvedAromaticSystemConstraintsUpdate::Overlay(
                    v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))?,
                )
            }
            AromaticSystemConstraintsUpdate::Entries(entries) => {
                ResolvedAromaticSystemConstraintsUpdate::Entries(
                    entries
                        .iter()
                        .map(|entry| entry.bind(py).borrow().to_rust(py))
                        .collect(),
                )
            }
        })
    }
}

/// An `AromaticSystemConstraintsUpdate` with all Python-object reads already done, so it
/// can be applied under a write borrow without re-entering Python.
pub(crate) enum ResolvedAromaticSystemConstraintsUpdate {
    /// A whole container (from another container or a live view): overlaid via `update`
    /// (last-wins per key; undetermined entries remove).
    Overlay(GraphIrAromaticSystemConstraintsForm),
    /// Loose entries: `set` each (last-wins; undetermined entries stored, not removed).
    Entries(Vec<GraphIrAromaticSystemConstraintForm>),
}

impl ResolvedAromaticSystemConstraintsUpdate {
    /// Overlay onto `target` in place. No Python reads.
    pub(crate) fn apply(self, target: &mut GraphIrAromaticSystemConstraintsForm) {
        match self {
            ResolvedAromaticSystemConstraintsUpdate::Overlay(overlay) => target.update(&overlay),
            ResolvedAromaticSystemConstraintsUpdate::Entries(entries) => {
                for entry in entries {
                    target.set(entry);
                }
            }
        }
    }
}

/// A whole-container argument that snapshots either a value container or a live view
/// — for the aromatic system `constraints` setter, which accepts either.
#[derive(FromPyObject)]
pub(crate) enum AromaticSystemConstraintsLike {
    Container(Py<AromaticSystemConstraintsForm>),
    View(Py<AromaticSystemConstraintsView>),
}

impl AromaticSystemConstraintsLike {
    pub(crate) fn to_rust(&self, py: Python<'_>) -> PyResult<GraphIrAromaticSystemConstraintsForm> {
        match self {
            AromaticSystemConstraintsLike::Container(c) => {
                Ok(c.bind(py).borrow().to_rust().clone())
            }
            AromaticSystemConstraintsLike::View(v) => {
                v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))
            }
        }
    }
}

/// The aromatic-system-scope constraints on an aromatic system, in kind-sorted order.
/// Mutable, hence value-equal but unhashable (matching `AromaticSystemForm`).
#[pyclass(eq, module = "umol")]
#[derive(PartialEq)]
pub struct AromaticSystemConstraintsForm(GraphIrAromaticSystemConstraintsForm);

#[pymethods]
impl AromaticSystemConstraintsForm {
    /// Build from a sequence of constraints (a later entry of the same key replaces
    /// an earlier one, last-wins).
    #[new]
    pub(crate) fn new(py: Python<'_>, entries: Vec<Py<AromaticSystemConstraintForm>>) -> Self {
        let mut constraints = GraphIrAromaticSystemConstraintsForm::new();
        constraints.extend(
            entries
                .into_iter()
                .map(|entry| entry.bind(py).borrow().to_rust(py)),
        );
        AromaticSystemConstraintsForm(constraints)
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut parts = Vec::with_capacity(self.0.len());
        for entry in self.0.iter() {
            let value = into_py_variant(py, AromaticSystemConstraintForm::from_rust(py, entry)?)?;
            parts.push(value.bind(py).as_any().repr()?.extract::<String>()?);
        }
        Ok(format!(
            "AromaticSystemConstraintsForm([{}])",
            parts.join(", ")
        ))
    }

    /// Insert `c`, replacing any existing entry of the same key (last-wins).
    pub(crate) fn set(&mut self, py: Python<'_>, c: Py<AromaticSystemConstraintForm>) {
        self.0.set(c.bind(py).borrow().to_rust(py));
    }

    /// Remove the entry with the given key, returning it if present (dict `pop`).
    pub(crate) fn pop(
        &mut self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        self.0
            .remove(key.bind(py).borrow().to_rust())
            .map(|c| AromaticSystemConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Overlay `other` onto self in place — another container, a live view, or an
    /// iterable of `AromaticSystemConstraintForm` (last-wins per key; undetermined entries
    /// remove). Takes `slf` by handle so `other` is fully read *before* the write borrow —
    /// `cs.update(cs)` on the same container is then a no-op, not a double-borrow panic.
    pub(crate) fn update(
        slf: Py<Self>,
        py: Python<'_>,
        other: AromaticSystemConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        resolved.apply(&mut slf.borrow_mut(py).0);
        Ok(())
    }

    pub(crate) fn __len__(&self) -> usize {
        self.0.len()
    }

    /// Iterate the constraint keys (mapping-style, canonical order).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintKeyIter> {
        aromatic_system_constraint_keys(py, &self.0)
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintKeyIter> {
        aromatic_system_constraint_keys(py, &self.0)
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintIter> {
        aromatic_system_constraints_iter(py, &self.0)
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintItemsIter> {
        aromatic_system_constraint_items(py, &self.0)
    }

    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.0
            .asserted(key)
            .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.0
            .asserted_complete(key)
            .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.0.get(key.bind(py).borrow().to_rust()) {
            Some(constraint) => Ok(into_py_variant(
                py,
                AromaticSystemConstraintForm::from_rust(py, constraint)?,
            )?
            .into_any()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    /// The constraint with the given key; raises `KeyError` if absent.
    pub(crate) fn __getitem__(
        &self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
    ) -> PyResult<AromaticSystemConstraintForm> {
        match self.0.get(key.bind(py).borrow().to_rust()) {
            Some(constraint) => AromaticSystemConstraintForm::from_rust(py, constraint),
            None => Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            )),
        }
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &mut self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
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
        key: Py<AromaticSystemConstraintKey>,
    ) -> bool {
        self.0.contains(key.bind(py).borrow().to_rust())
    }

    /// The asserted total π-electron count; `Undetermined` when no `ElectronCount`
    /// constraint is present (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn electron_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, self.0.electron_count())
    }

    #[setter]
    pub(crate) fn set_electron_count(&mut self, py: Python<'_>, value: NumLike) {
        self.0
            .set(GraphIrAromaticSystemConstraintForm::electron_count(
                value.to_rust(py),
            ));
    }

    /// The present constraints as a dict keyed by snake_case name; values are the
    /// Python values.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        aromatic_system_constraints_asdict(py, &self.0)
    }
}

impl AromaticSystemConstraintsForm {
    /// The wrapped IR constraints — read access for aromatic system construction.
    pub(crate) fn to_rust(&self) -> &GraphIrAromaticSystemConstraintsForm {
        &self.0
    }

    /// Wrap owned IR constraints.
    #[allow(
        dead_code,
        reason = "Rust-to-Python conversion for standalone constraint values"
    )]
    pub(crate) fn from_rust(constraints: GraphIrAromaticSystemConstraintsForm) -> Self {
        AromaticSystemConstraintsForm(constraints)
    }
}

impl_py_lattice!(
    borrowed,
    AromaticSystemConstraintsForm,
    GraphIrAromaticSystemConstraintsForm,
    |_py: Python<'_>,
     value: GraphIrAromaticSystemConstraintsForm|
     -> PyResult<AromaticSystemConstraintsForm> { Ok(AromaticSystemConstraintsForm(value)) }
);

/// Build the per-constraint iterator handle from a borrowed container.
pub(crate) fn aromatic_system_constraints_iter(
    py: Python<'_>,
    constraints: &GraphIrAromaticSystemConstraintsForm,
) -> PyResult<AromaticSystemConstraintIter> {
    let entries = constraints
        .iter()
        .map(|constraint| {
            into_py_variant(py, AromaticSystemConstraintForm::from_rust(py, constraint)?)
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(AromaticSystemConstraintIter {
        entries: entries.into_iter(),
    })
}

/// Build the key iterator handle from a borrowed container (mapping-style keys).
pub(crate) fn aromatic_system_constraint_keys(
    py: Python<'_>,
    constraints: &GraphIrAromaticSystemConstraintsForm,
) -> PyResult<AromaticSystemConstraintKeyIter> {
    let keys = constraints
        .iter()
        .map(|constraint| {
            into_py_variant(
                py,
                AromaticSystemConstraintKey::from_rust(&constraint.key()),
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(AromaticSystemConstraintKeyIter {
        keys: keys.into_iter(),
    })
}

/// Build the item iterator handle (`(key, constraint)` pairs) from a borrowed container.
pub(crate) fn aromatic_system_constraint_items(
    py: Python<'_>,
    constraints: &GraphIrAromaticSystemConstraintsForm,
) -> PyResult<AromaticSystemConstraintItemsIter> {
    let items = constraints
        .iter()
        .map(|constraint| {
            Ok((
                into_py_variant(
                    py,
                    AromaticSystemConstraintKey::from_rust(&constraint.key()),
                )?,
                into_py_variant(py, AromaticSystemConstraintForm::from_rust(py, constraint)?)?,
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(AromaticSystemConstraintItemsIter {
        items: items.into_iter(),
    })
}

/// The present constraints as a dict keyed by snake_case name; values are the
/// Python values.
pub(crate) fn aromatic_system_constraints_asdict<'py>(
    py: Python<'py>,
    constraints: &GraphIrAromaticSystemConstraintsForm,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for entry in constraints.iter() {
        match entry {
            GraphIrAromaticSystemConstraintForm::ElectronCount(v) => {
                dict.set_item("electron_count", NumForm::from_rust(py, v)?)?
            }
        }
    }
    Ok(dict)
}

/// Owner of the constraints exposed by AromaticSystemConstraintsView.
pub(crate) enum AromaticSystemConstraintsStorage {
    Update(Py<AromaticSystemUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrAromaticSystemId,
    },
    AromaticSystem(Py<AromaticSystemForm>),
}

/// A view of one aromatic system's constraints, retaining its molecule, AromaticSystemForm,
/// or AromaticSystemUpdate owner. Reads borrow the stored constraints; mutations write
/// through when the owner is mutable. Whole-molecule mutation invalidates
/// molecule-backed views.
/// Semantic readings return independent normal values; None is bottom.
/// Derivation, evidence, and comparisons require molecule context.
/// Views obtained from AromaticSystemUpdate are read-only; writes raise TypeError.
#[pyclass(module = "umol")]
pub struct AromaticSystemConstraintsView {
    pub(crate) storage: AromaticSystemConstraintsStorage,
}

impl AromaticSystemConstraintsView {
    fn read_view<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(GraphIrAromaticSystemConstraintsView<'_>) -> PyResult<R>,
    ) -> PyResult<R> {
        let AromaticSystemConstraintsStorage::Molecule { owner, counter, id } = &self.storage
        else {
            return Err(PyValueError::new_err(
                "AromaticSystemConstraintsView requires molecule context",
            ));
        };
        let molecule = owner.try_borrow(py)?;
        molecule.check_access(*counter, stringify!(AromaticSystemConstraintsView))?;
        let entity = molecule
            .to_rust()
            .aromatic_systems()
            .get(*id)
            .ok_or_else(|| PyIndexError::new_err("aromatic system id out of range"))?;
        let view = entity.constraints();
        f(view)
    }

    /// Borrow the backing system's constraints and read one item through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrAromaticSystemConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            AromaticSystemConstraintsStorage::Update(owner) => {
                f(&owner.try_borrow(py)?.to_rust().constraints)
            }
            AromaticSystemConstraintsStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(AromaticSystemConstraintsView))?;
                let view = molecule
                    .to_rust()
                    .aromatic_systems()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("aromatic system id out of range"))?;
                f(&view.attributes().constraints)
            }
            AromaticSystemConstraintsStorage::AromaticSystem(system) => {
                let system = system.bind(py).borrow();
                f(&system.to_rust().constraints)
            }
        }
    }

    /// Set one constraint on the backing system in place (last-wins per key).
    pub(crate) fn set_form(
        &self,
        py: Python<'_>,
        constraint: GraphIrAromaticSystemConstraintForm,
    ) -> PyResult<()> {
        match &self.storage {
            AromaticSystemConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "AromaticSystemUpdate constraints are read-only",
            )),
            AromaticSystemConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(AromaticSystemConstraintsView))?;
                if !molecule.to_rust().aromatic_systems().contains(*id) {
                    return Err(PyIndexError::new_err("aromatic system id out of range"));
                }
                let mut view = molecule.to_rust_mut().aromatic_system_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                cs.set(constraint);
                Ok(())
            }
            AromaticSystemConstraintsStorage::AromaticSystem(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                cs.set(constraint);
                Ok(())
            }
        }
    }

    /// Remove one key from the backing system in place, returning the removed entry.
    pub(crate) fn remove_form(
        &self,
        py: Python<'_>,
        key: GraphIrAromaticSystemConstraintKey,
    ) -> PyResult<Option<GraphIrAromaticSystemConstraintForm>> {
        match &self.storage {
            AromaticSystemConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "AromaticSystemUpdate constraints are read-only",
            )),
            AromaticSystemConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(AromaticSystemConstraintsView))?;
                if !molecule.to_rust().aromatic_systems().contains(*id) {
                    return Err(PyIndexError::new_err("aromatic system id out of range"));
                }
                let mut view = molecule.to_rust_mut().aromatic_system_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                Ok(cs.remove(key))
            }
            AromaticSystemConstraintsStorage::AromaticSystem(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                Ok(cs.remove(key))
            }
        }
    }
}

#[pymethods]
impl AromaticSystemConstraintsView {
    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read(py, |view| {
            view.asserted(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read(py, |view| {
            view.asserted_complete(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection; None is bottom and undetermined is top.
    /// Raises ValueError without molecule context.
    fn derived(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.derived(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection with closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn derived_complete(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.derived_complete(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Meet the own assertion with derived and additional evidence; None is bottom.
    /// Raises ValueError without molecule context.
    fn evidenced(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.evidenced(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read combined evidence with relation closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn evidenced_complete(
        &self,
        py: Python<'_>,
        key: &AromaticSystemConstraintKey,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        let key = key.to_rust();
        self.read_view(py, |view| {
            view.evidenced_complete(key)
                .map(|value| AromaticSystemConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Whether complete evidence satisfies every pattern entry.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn satisfies(&self, py: Python<'_>, pattern: &AromaticSystemConstraintsForm) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.satisfies(&pattern.0)))
    }

    /// Whether open evidence is compatible with every entry of other.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn is_compatible(
        &self,
        py: Python<'_>,
        other: &AromaticSystemConstraintsForm,
    ) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.is_compatible(&other.0)))
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let count = self.read(py, |cs| Ok(cs.len()))?;
        Ok(format!("AromaticSystemConstraintsView({count} entries)"))
    }

    /// Insert `c` on the system in place, replacing any existing entry of the same key
    /// (last-wins).
    pub(crate) fn set(&self, py: Python<'_>, c: Py<AromaticSystemConstraintForm>) -> PyResult<()> {
        self.set_form(py, c.bind(py).borrow().to_rust(py))
    }

    /// Remove the entry with the given key from the system in place, returning it if
    /// present (dict `pop`).
    pub(crate) fn pop(
        &self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
    ) -> PyResult<Option<AromaticSystemConstraintForm>> {
        self.remove_form(py, key.bind(py).borrow().to_rust())?
            .map(|c| AromaticSystemConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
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

    /// Overlay `other` onto the system's constraints in place — another container, a live
    /// view, or an iterable of `AromaticSystemConstraintForm` (last-wins per key;
    /// undetermined entries remove). Resolves `other` to owned data *before* the write
    /// borrow, so a view aliasing the same system is not a double-borrow panic.
    pub(crate) fn update(
        &self,
        py: Python<'_>,
        other: AromaticSystemConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        match &self.storage {
            AromaticSystemConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "AromaticSystemUpdate constraints are read-only",
            )),
            AromaticSystemConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(AromaticSystemConstraintsView))?;
                if !molecule.to_rust().aromatic_systems().contains(*id) {
                    return Err(PyIndexError::new_err("aromatic system id out of range"));
                }
                let mut view = molecule.to_rust_mut().aromatic_system_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                resolved.apply(cs);
                Ok(())
            }
            AromaticSystemConstraintsStorage::AromaticSystem(value) => {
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
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintKeyIter> {
        self.read(py, |cs| aromatic_system_constraint_keys(py, cs))
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintKeyIter> {
        self.read(py, |cs| aromatic_system_constraint_keys(py, cs))
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintIter> {
        self.read(py, |cs| aromatic_system_constraints_iter(py, cs))
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<AromaticSystemConstraintItemsIter> {
        self.read(py, |cs| aromatic_system_constraint_items(py, cs))
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<AromaticSystemConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let key = key.bind(py).borrow().to_rust();
        let found = self.read(py, |cs| {
            cs.get(key)
                .map(|constraint| AromaticSystemConstraintForm::from_rust(py, constraint))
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
        key: Py<AromaticSystemConstraintKey>,
    ) -> PyResult<AromaticSystemConstraintForm> {
        let rust_key = key.bind(py).borrow().to_rust();
        let found = self.read(py, |cs| {
            cs.get(rust_key)
                .map(|constraint| AromaticSystemConstraintForm::from_rust(py, constraint))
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
        key: Py<AromaticSystemConstraintKey>,
    ) -> PyResult<bool> {
        let key = key.bind(py).borrow().to_rust();
        self.read(py, |cs| Ok(cs.contains(key)))
    }

    /// The asserted total π-electron count; `Undetermined` when no `ElectronCount`
    /// constraint is present (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn electron_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        self.read(py, |cs| NumForm::from_rust(py, cs.electron_count()))
    }

    #[setter]
    pub(crate) fn set_electron_count(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.set_form(
            py,
            GraphIrAromaticSystemConstraintForm::electron_count(value.to_rust(py)),
        )
    }

    /// The present constraints as a dict keyed by snake_case name.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.read(py, |cs| aromatic_system_constraints_asdict(py, cs))
    }
}

#[pyclass(module = "umol")]
pub(crate) struct AromaticSystemConstraintIter {
    entries: IntoIter<Py<AromaticSystemConstraintForm>>,
}

#[pymethods]
impl AromaticSystemConstraintIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<AromaticSystemConstraintForm>> {
        self.entries.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct AromaticSystemConstraintKeyIter {
    keys: IntoIter<Py<AromaticSystemConstraintKey>>,
}

#[pymethods]
impl AromaticSystemConstraintKeyIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<AromaticSystemConstraintKey>> {
        self.keys.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct AromaticSystemConstraintItemsIter {
    items: IntoIter<(
        Py<AromaticSystemConstraintKey>,
        Py<AromaticSystemConstraintForm>,
    )>,
}

#[pymethods]
impl AromaticSystemConstraintItemsIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(
        &mut self,
    ) -> Option<(
        Py<AromaticSystemConstraintKey>,
        Py<AromaticSystemConstraintForm>,
    )> {
        self.items.next()
    }
}
