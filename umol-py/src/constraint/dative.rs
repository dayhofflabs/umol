//! Dative-bond constraint values, containers, and live views.

use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict};
use umol_graph_ir::ir::{
    DativeBondConstraintForm as GraphIrDativeBondConstraintForm,
    DativeBondConstraintKey as GraphIrDativeBondConstraintKey,
    DativeBondConstraintsForm as GraphIrDativeBondConstraintsForm,
    DativeBondConstraintsView as GraphIrDativeBondConstraintsView,
    DativeBondId as GraphIrDativeBondId, RingScope as GraphIrRingScope,
};

use super::ring::{RingMembershipForm, RingScope};
use crate::boolean::{BooleanForm, BooleanLike};
use crate::convert::{hash_rust, into_py_variant, variant_repr};
use crate::dative::{DativeBondForm, DativeBondUpdate};
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};

/// The key (identity) of a dative bond constraint, for keyed lookup. The
/// ring-membership key carries its ring scope; all other keys are the bare
/// discriminant.
#[pyclass(module = "umol")]
pub enum DativeBondConstraintKey {
    Aromatic(),
    RingMembership(Py<RingScope>),
}

#[pymethods]
impl DativeBondConstraintKey {
    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            DativeBondConstraintKey::Aromatic() => ("Aromatic", 0),
            DativeBondConstraintKey::RingMembership(_) => ("RingMembership", 1),
        };
        variant_repr(
            slf.bind(py).as_any(),
            "DativeBondConstraintKey",
            variant,
            arity,
        )
    }
}

impl DativeBondConstraintKey {
    pub(crate) fn from_rust(
        py: Python<'_>,
        key: &GraphIrDativeBondConstraintKey,
    ) -> PyResult<Self> {
        Ok(match key {
            GraphIrDativeBondConstraintKey::Aromatic => Self::Aromatic(),
            GraphIrDativeBondConstraintKey::RingMembership(scope) => {
                Self::RingMembership(into_py_variant(py, RingScope::from_rust(scope))?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrDativeBondConstraintKey {
        match self {
            Self::Aromatic() => GraphIrDativeBondConstraintKey::Aromatic,
            Self::RingMembership(scope) => {
                GraphIrDativeBondConstraintKey::RingMembership(scope.bind(py).borrow().to_rust())
            }
        }
    }
}

/// A dative-bond-scope constraint: the aromatic flag or a ring membership of a
/// single dative bond.
#[pyclass(frozen, module = "umol")]
pub enum DativeBondConstraintForm {
    Aromatic(Py<BooleanForm>),
    RingMembership(Py<RingMembershipForm>),
}

#[pymethods]
impl DativeBondConstraintForm {
    /// The constraint's key (identity).
    #[getter]
    pub(crate) fn key(&self, py: Python<'_>) -> PyResult<DativeBondConstraintKey> {
        DativeBondConstraintKey::from_rust(py, &self.to_rust(py).key())
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let variant = match &*slf.bind(py).borrow() {
            DativeBondConstraintForm::Aromatic(_) => "Aromatic",
            DativeBondConstraintForm::RingMembership(_) => "RingMembership",
        };
        variant_repr(
            slf.bind(py).as_any(),
            "DativeBondConstraintForm",
            variant,
            1,
        )
    }
}

impl_py_lattice!(
    DativeBondConstraintForm,
    GraphIrDativeBondConstraintForm,
    |value: &DativeBondConstraintForm,
     py: Python<'_>|
     -> PyResult<GraphIrDativeBondConstraintForm> { Ok(value.to_rust(py)) },
    |py: Python<'_>,
     value: GraphIrDativeBondConstraintForm|
     -> PyResult<DativeBondConstraintForm> { DativeBondConstraintForm::from_rust(py, &value) }
);

impl DativeBondConstraintForm {
    pub(crate) fn from_rust(
        py: Python<'_>,
        form: &GraphIrDativeBondConstraintForm,
    ) -> PyResult<Self> {
        Ok(match form {
            GraphIrDativeBondConstraintForm::Aromatic(b) => {
                Self::Aromatic(into_py_variant(py, BooleanForm::from_rust(b))?)
            }
            GraphIrDativeBondConstraintForm::RingMembership(m) => {
                Self::RingMembership(into_py_variant(py, RingMembershipForm::from_rust(py, m)?)?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrDativeBondConstraintForm {
        match self {
            Self::Aromatic(b) => {
                GraphIrDativeBondConstraintForm::Aromatic(b.bind(py).borrow().to_rust())
            }
            Self::RingMembership(m) => {
                GraphIrDativeBondConstraintForm::RingMembership(m.bind(py).borrow().to_rust(py))
            }
        }
    }
}

/// The argument to `update`: another constraint container (value or live view) or
/// an iterable of `DativeBondConstraintForm` (each `set`, last-wins).
#[derive(FromPyObject)]
pub(crate) enum DativeBondConstraintsUpdate {
    Container(Py<DativeBondConstraintsForm>),
    View(Py<DativeBondConstraintsView>),
    Entries(Vec<Py<DativeBondConstraintForm>>),
}

impl DativeBondConstraintsUpdate {
    /// Read every Python object into owned data — no write target is touched. Callers
    /// resolve *before* taking the write borrow so a view (or container) that aliases
    /// the same bond is read while nothing is borrowed (otherwise
    /// `bond.constraints.update(bond.constraints)` self-aliases into a double-borrow panic).
    pub(crate) fn resolve(&self, py: Python<'_>) -> PyResult<ResolvedDativeBondConstraintsUpdate> {
        Ok(match self {
            DativeBondConstraintsUpdate::Container(c) => {
                ResolvedDativeBondConstraintsUpdate::Overlay(c.bind(py).borrow().to_rust().clone())
            }
            DativeBondConstraintsUpdate::View(v) => ResolvedDativeBondConstraintsUpdate::Overlay(
                v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))?,
            ),
            DativeBondConstraintsUpdate::Entries(entries) => {
                ResolvedDativeBondConstraintsUpdate::Entries(
                    entries
                        .iter()
                        .map(|entry| entry.bind(py).borrow().to_rust(py))
                        .collect(),
                )
            }
        })
    }
}

/// A `DativeBondConstraintsUpdate` with all Python-object reads already done, so it can
/// be applied under a write borrow without re-entering Python.
pub(crate) enum ResolvedDativeBondConstraintsUpdate {
    /// A whole container (from another container or a live view): overlaid via `update`
    /// (last-wins per key; undetermined entries remove).
    Overlay(GraphIrDativeBondConstraintsForm),
    /// Loose entries: `set` each (last-wins; undetermined entries stored, not removed).
    Entries(Vec<GraphIrDativeBondConstraintForm>),
}

impl ResolvedDativeBondConstraintsUpdate {
    /// Overlay onto `target` in place. No Python reads.
    pub(crate) fn apply(self, target: &mut GraphIrDativeBondConstraintsForm) {
        match self {
            ResolvedDativeBondConstraintsUpdate::Overlay(overlay) => target.update(&overlay),
            ResolvedDativeBondConstraintsUpdate::Entries(entries) => {
                for entry in entries {
                    target.set(entry);
                }
            }
        }
    }
}

/// A whole-container argument that snapshots either a value container or a live
/// view — for the dative bond `constraints` setter, which accepts either.
#[derive(FromPyObject)]
pub(crate) enum DativeBondConstraintsLike {
    Container(Py<DativeBondConstraintsForm>),
    View(Py<DativeBondConstraintsView>),
}

impl DativeBondConstraintsLike {
    pub(crate) fn to_rust(&self, py: Python<'_>) -> PyResult<GraphIrDativeBondConstraintsForm> {
        match self {
            DativeBondConstraintsLike::Container(c) => Ok(c.bind(py).borrow().to_rust().clone()),
            DativeBondConstraintsLike::View(v) => v.bind(py).borrow().read(py, |cs| Ok(cs.clone())),
        }
    }
}

/// The dative-bond-scope constraints on a dative bond, in kind-sorted order.
/// Mutable, hence value-equal but unhashable (matching `DativeBondForm`).
#[pyclass(eq, module = "umol")]
#[derive(PartialEq)]
pub struct DativeBondConstraintsForm(GraphIrDativeBondConstraintsForm);

#[pymethods]
impl DativeBondConstraintsForm {
    /// Build from a sequence of constraints (kind-sorted; a unique kind replaces
    /// an earlier one, ring memberships accumulate per scope).
    #[new]
    pub(crate) fn new(py: Python<'_>, entries: Vec<Py<DativeBondConstraintForm>>) -> Self {
        let mut constraints = GraphIrDativeBondConstraintsForm::new();
        constraints.extend(
            entries
                .into_iter()
                .map(|entry| entry.bind(py).borrow().to_rust(py)),
        );
        DativeBondConstraintsForm(constraints)
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut parts = Vec::with_capacity(self.0.len());
        for entry in self.0.iter() {
            let value = into_py_variant(py, DativeBondConstraintForm::from_rust(py, entry)?)?;
            parts.push(value.bind(py).as_any().repr()?.extract::<String>()?);
        }
        Ok(format!("DativeBondConstraintsForm([{}])", parts.join(", ")))
    }

    /// Insert `c`, replacing any existing entry of the same key (last-wins).
    pub(crate) fn set(&mut self, py: Python<'_>, c: Py<DativeBondConstraintForm>) {
        self.0.set(c.bind(py).borrow().to_rust(py));
    }

    /// Remove the entry with the given key, returning it if present (dict `pop`).
    pub(crate) fn pop(
        &mut self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        self.0
            .remove(key.bind(py).borrow().to_rust(py))
            .map(|c| DativeBondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Overlay `other` onto self in place — another container, a live view, or an
    /// iterable of `DativeBondConstraintForm` (last-wins per key; undetermined entries
    /// remove). Takes `slf` by handle so `other` is fully read *before* the write borrow
    /// — `cs.update(cs)` on the same container is then a no-op, not a double-borrow panic.
    pub(crate) fn update(
        slf: Py<Self>,
        py: Python<'_>,
        other: DativeBondConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        resolved.apply(&mut slf.borrow_mut(py).0);
        Ok(())
    }

    pub(crate) fn __len__(&self) -> usize {
        self.0.len()
    }

    /// Iterate the constraint keys (mapping-style, canonical order).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<DativeBondConstraintKeyIter> {
        dative_bond_constraint_keys(py, &self.0)
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<DativeBondConstraintKeyIter> {
        dative_bond_constraint_keys(py, &self.0)
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<DativeBondConstraintIter> {
        dative_bond_constraints_iter(py, &self.0)
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<DativeBondConstraintItemsIter> {
        dative_bond_constraint_items(py, &self.0)
    }

    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.0
            .asserted(key)
            .map(|value| DativeBondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.0
            .asserted_complete(key)
            .map(|value| DativeBondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.0.get(key.bind(py).borrow().to_rust(py)) {
            Some(constraint) => Ok(into_py_variant(
                py,
                DativeBondConstraintForm::from_rust(py, constraint)?,
            )?
            .into_any()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    /// The constraint with the given key; raises `KeyError` if absent.
    pub(crate) fn __getitem__(
        &self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<DativeBondConstraintForm> {
        match self.0.get(key.bind(py).borrow().to_rust(py)) {
            Some(constraint) => DativeBondConstraintForm::from_rust(py, constraint),
            None => Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            )),
        }
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &mut self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<()> {
        if self.0.remove(key.bind(py).borrow().to_rust(py)).is_some() {
            Ok(())
        } else {
            Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            ))
        }
    }

    pub(crate) fn __contains__(&self, py: Python<'_>, key: Py<DativeBondConstraintKey>) -> bool {
        self.0.contains(key.bind(py).borrow().to_rust(py))
    }

    /// The aromatic value; `Undetermined` when no `Aromatic` constraint is present
    /// (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn aromatic(&self) -> BooleanForm {
        BooleanForm::from_rust(self.0.aromatic())
    }

    #[setter]
    pub(crate) fn set_aromatic(&mut self, py: Python<'_>, value: BooleanLike) {
        self.0
            .set(GraphIrDativeBondConstraintForm::aromatic(value.to_rust(py)));
    }

    /// The ring-membership constraints.
    pub(crate) fn ring_memberships(&self, py: Python<'_>) -> PyResult<Vec<RingMembershipForm>> {
        self.0
            .ring_memberships()
            .map(|m| RingMembershipForm::from_rust(py, m))
            .collect()
    }

    /// The all-rings membership count (undetermined if absent).
    #[getter]
    pub(crate) fn ring_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        NumForm::from_rust(py, self.0.ring_count())
    }

    #[setter]
    pub(crate) fn set_ring_count(&mut self, py: Python<'_>, value: NumLike) {
        self.0.set(GraphIrDativeBondConstraintForm::ring_membership(
            GraphIrRingScope::All,
            value.to_rust(py),
        ));
    }

    /// The sized-ring membership counts, as a subscriptable proxy keyed by ring
    /// size: `constraints.ring_size_count[6]`, `[6] = 3`, `del [6]`.
    #[getter]
    pub(crate) fn ring_size_count(slf: Py<Self>) -> DativeBondRingSizeCounts {
        DativeBondRingSizeCounts {
            storage: DativeBondRingSizeStorage::Value(slf),
        }
    }

    /// The present constraints as a dict keyed by snake_case name; values are the
    /// Python values. Ring memberships key by scope: `ring_count` for the
    /// all-rings scope, `ring_size_count_<n>` for a specific ring size.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        dative_bond_constraints_asdict(py, &self.0)
    }
}

impl DativeBondConstraintsForm {
    /// The wrapped IR constraints — read access for dative bond construction.
    pub(crate) fn to_rust(&self) -> &GraphIrDativeBondConstraintsForm {
        &self.0
    }

    /// Mutable access to the wrapped IR constraints — for the value-backed proxy.
    pub(crate) fn to_rust_mut(&mut self) -> &mut GraphIrDativeBondConstraintsForm {
        &mut self.0
    }

    /// Wrap IR constraints (the hold-the-value `from_rust` bridge). Test-only —
    /// in-crate construction wraps `DativeBondConstraintsForm(..)` directly.
    #[allow(
        dead_code,
        reason = "Rust-to-Python conversion for standalone constraint values"
    )]
    pub(crate) fn from_rust(constraints: GraphIrDativeBondConstraintsForm) -> Self {
        DativeBondConstraintsForm(constraints)
    }
}

impl_py_lattice!(
    borrowed,
    DativeBondConstraintsForm,
    GraphIrDativeBondConstraintsForm,
    |_py: Python<'_>,
     value: GraphIrDativeBondConstraintsForm|
     -> PyResult<DativeBondConstraintsForm> { Ok(DativeBondConstraintsForm(value)) }
);

/// Build the per-constraint iterator handle from a borrowed container.
pub(crate) fn dative_bond_constraints_iter(
    py: Python<'_>,
    constraints: &GraphIrDativeBondConstraintsForm,
) -> PyResult<DativeBondConstraintIter> {
    let entries = constraints
        .iter()
        .map(|constraint| into_py_variant(py, DativeBondConstraintForm::from_rust(py, constraint)?))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(DativeBondConstraintIter {
        entries: entries.into_iter(),
    })
}

/// Build the key iterator handle from a borrowed container (mapping-style keys).
pub(crate) fn dative_bond_constraint_keys(
    py: Python<'_>,
    constraints: &GraphIrDativeBondConstraintsForm,
) -> PyResult<DativeBondConstraintKeyIter> {
    let keys = constraints
        .iter()
        .map(|constraint| {
            into_py_variant(
                py,
                DativeBondConstraintKey::from_rust(py, &constraint.key())?,
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(DativeBondConstraintKeyIter {
        keys: keys.into_iter(),
    })
}

/// Build the item iterator handle (`(key, constraint)` pairs) from a borrowed container.
pub(crate) fn dative_bond_constraint_items(
    py: Python<'_>,
    constraints: &GraphIrDativeBondConstraintsForm,
) -> PyResult<DativeBondConstraintItemsIter> {
    let items = constraints
        .iter()
        .map(|constraint| {
            Ok((
                into_py_variant(
                    py,
                    DativeBondConstraintKey::from_rust(py, &constraint.key())?,
                )?,
                into_py_variant(py, DativeBondConstraintForm::from_rust(py, constraint)?)?,
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(DativeBondConstraintItemsIter {
        items: items.into_iter(),
    })
}

/// The present constraints as a dict keyed by snake_case name; values are the
/// Python values. Ring memberships key by scope: `ring_count` for the
/// all-rings scope, `ring_size_count_<n>` for a specific ring size.
pub(crate) fn dative_bond_constraints_asdict<'py>(
    py: Python<'py>,
    constraints: &GraphIrDativeBondConstraintsForm,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for entry in constraints.iter() {
        match entry {
            GraphIrDativeBondConstraintForm::Aromatic(b) => {
                dict.set_item("aromatic", BooleanForm::from_rust(b))?
            }
            GraphIrDativeBondConstraintForm::RingMembership(m) => {
                let key = match m.scope {
                    GraphIrRingScope::All => "ring_count".to_string(),
                    GraphIrRingScope::Size(size) => format!("ring_size_count_{size}"),
                };
                dict.set_item(key, NumForm::from_rust(py, &m.count)?)?
            }
        }
    }
    Ok(dict)
}

/// Owner of the constraints exposed by DativeBondConstraintsView.
pub(crate) enum DativeBondConstraintsStorage {
    Update(Py<DativeBondUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrDativeBondId,
    },
    DativeBond(Py<DativeBondForm>),
}

/// A view of one dative bond's constraints, retaining its molecule, DativeBondForm,
/// or DativeBondUpdate owner. Reads borrow the stored constraints; mutations write
/// through when the owner is mutable. Whole-molecule mutation invalidates
/// molecule-backed views.
/// Semantic readings return independent normal values; None is bottom.
/// Derivation, evidence, and comparisons require molecule context.
/// Views obtained from DativeBondUpdate are read-only; writes raise TypeError.
#[pyclass(module = "umol")]
pub struct DativeBondConstraintsView {
    pub(crate) storage: DativeBondConstraintsStorage,
}

impl DativeBondConstraintsView {
    fn read_view<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(GraphIrDativeBondConstraintsView<'_>) -> PyResult<R>,
    ) -> PyResult<R> {
        let DativeBondConstraintsStorage::Molecule { owner, counter, id } = &self.storage else {
            return Err(PyValueError::new_err(
                "DativeBondConstraintsView requires molecule context",
            ));
        };
        let molecule = owner.try_borrow(py)?;
        molecule.check_access(*counter, stringify!(DativeBondConstraintsView))?;
        let entity = molecule
            .to_rust()
            .dative_bonds()
            .get(*id)
            .ok_or_else(|| PyIndexError::new_err("dative bond id out of range"))?;
        let view = entity.constraints();
        f(view)
    }

    /// Borrow the backing bond's constraints and read one item through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrDativeBondConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            DativeBondConstraintsStorage::Update(owner) => {
                f(&owner.try_borrow(py)?.to_rust().constraints)
            }
            DativeBondConstraintsStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(DativeBondConstraintsView))?;
                let view = molecule
                    .to_rust()
                    .dative_bonds()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("dative bond id out of range"))?;
                f(&view.attributes().constraints)
            }
            DativeBondConstraintsStorage::DativeBond(bond) => {
                let bond = bond.bind(py).borrow();
                f(&bond.to_rust().constraints)
            }
        }
    }

    /// Set one constraint on the backing bond in place (last-wins per key).
    pub(crate) fn set_form(
        &self,
        py: Python<'_>,
        constraint: GraphIrDativeBondConstraintForm,
    ) -> PyResult<()> {
        match &self.storage {
            DativeBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "DativeBondUpdate constraints are read-only",
            )),
            DativeBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(DativeBondConstraintsView))?;
                if !molecule.to_rust().dative_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("dative bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().dative_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                cs.set(constraint);
                Ok(())
            }
            DativeBondConstraintsStorage::DativeBond(value) => {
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
        key: GraphIrDativeBondConstraintKey,
    ) -> PyResult<Option<GraphIrDativeBondConstraintForm>> {
        match &self.storage {
            DativeBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "DativeBondUpdate constraints are read-only",
            )),
            DativeBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(DativeBondConstraintsView))?;
                if !molecule.to_rust().dative_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("dative bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().dative_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                Ok(cs.remove(key))
            }
            DativeBondConstraintsStorage::DativeBond(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                Ok(cs.remove(key))
            }
        }
    }
}

#[pymethods]
impl DativeBondConstraintsView {
    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read(py, |view| {
            view.asserted(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read(py, |view| {
            view.asserted_complete(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection; None is bottom and undetermined is top.
    /// Raises ValueError without molecule context.
    fn derived(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, |view| {
            view.derived(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection with closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn derived_complete(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, |view| {
            view.derived_complete(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Meet the own assertion with derived and additional evidence; None is bottom.
    /// Raises ValueError without molecule context.
    fn evidenced(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, |view| {
            view.evidenced(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read combined evidence with relation closure; None remains bottom.
    /// Raises ValueError without molecule context.
    fn evidenced_complete(
        &self,
        py: Python<'_>,
        key: &DativeBondConstraintKey,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, |view| {
            view.evidenced_complete(key)
                .map(|value| DativeBondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Whether complete evidence satisfies every pattern entry.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn satisfies(&self, py: Python<'_>, pattern: &DativeBondConstraintsForm) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.satisfies(&pattern.0)))
    }

    /// Whether open evidence is compatible with every entry of other.
    /// Raises ValueError without molecule context, including for empty inputs.
    fn is_compatible(&self, py: Python<'_>, other: &DativeBondConstraintsForm) -> PyResult<bool> {
        self.read_view(py, |view| Ok(view.is_compatible(&other.0)))
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let count = self.read(py, |cs| Ok(cs.len()))?;
        Ok(format!("DativeBondConstraintsView({count} entries)"))
    }

    /// Insert `c` on the bond in place, replacing any existing entry of the same
    /// key (last-wins).
    pub(crate) fn set(&self, py: Python<'_>, c: Py<DativeBondConstraintForm>) -> PyResult<()> {
        self.set_form(py, c.bind(py).borrow().to_rust(py))
    }

    /// Remove the entry with the given key from the bond in place, returning it if
    /// present (dict `pop`).
    pub(crate) fn pop(
        &self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<Option<DativeBondConstraintForm>> {
        self.remove_form(py, key.bind(py).borrow().to_rust(py))?
            .map(|c| DativeBondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<()> {
        if self
            .remove_form(py, key.bind(py).borrow().to_rust(py))?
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
    /// view, or an iterable of `DativeBondConstraintForm` (last-wins per key; undetermined
    /// entries remove). Resolves `other` to owned data *before* the write borrow, so a
    /// view aliasing the same bond is not a double-borrow panic.
    pub(crate) fn update(
        &self,
        py: Python<'_>,
        other: DativeBondConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        match &self.storage {
            DativeBondConstraintsStorage::Update(_) => Err(PyTypeError::new_err(
                "DativeBondUpdate constraints are read-only",
            )),
            DativeBondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(DativeBondConstraintsView))?;
                if !molecule.to_rust().dative_bonds().contains(*id) {
                    return Err(PyIndexError::new_err("dative bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().dative_bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                resolved.apply(cs);
                Ok(())
            }
            DativeBondConstraintsStorage::DativeBond(value) => {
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
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<DativeBondConstraintKeyIter> {
        self.read(py, |cs| dative_bond_constraint_keys(py, cs))
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<DativeBondConstraintKeyIter> {
        self.read(py, |cs| dative_bond_constraint_keys(py, cs))
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<DativeBondConstraintIter> {
        self.read(py, |cs| dative_bond_constraints_iter(py, cs))
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<DativeBondConstraintItemsIter> {
        self.read(py, |cs| dative_bond_constraint_items(py, cs))
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<DativeBondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let key = key.bind(py).borrow().to_rust(py);
        let found = self.read(py, |cs| {
            cs.get(key)
                .map(|constraint| DativeBondConstraintForm::from_rust(py, constraint))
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
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<DativeBondConstraintForm> {
        let rust_key = key.bind(py).borrow().to_rust(py);
        let found = self.read(py, |cs| {
            cs.get(rust_key)
                .map(|constraint| DativeBondConstraintForm::from_rust(py, constraint))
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
        key: Py<DativeBondConstraintKey>,
    ) -> PyResult<bool> {
        let key = key.bind(py).borrow().to_rust(py);
        self.read(py, |cs| Ok(cs.contains(key)))
    }

    /// The aromatic value; `Undetermined` when no `Aromatic` constraint is present
    /// (matching the non-optional Rust accessor).
    #[getter]
    pub(crate) fn aromatic(&self, py: Python<'_>) -> PyResult<BooleanForm> {
        self.read(py, |cs| Ok(BooleanForm::from_rust(cs.aromatic())))
    }

    #[setter]
    pub(crate) fn set_aromatic(&self, py: Python<'_>, value: BooleanLike) -> PyResult<()> {
        self.set_form(
            py,
            GraphIrDativeBondConstraintForm::aromatic(value.to_rust(py)),
        )
    }

    /// The ring-membership constraints.
    pub(crate) fn ring_memberships(&self, py: Python<'_>) -> PyResult<Vec<RingMembershipForm>> {
        self.read(py, |cs| {
            cs.ring_memberships()
                .map(|m| RingMembershipForm::from_rust(py, m))
                .collect()
        })
    }

    /// The all-rings membership count (undetermined if absent).
    #[getter]
    pub(crate) fn ring_count(&self, py: Python<'_>) -> PyResult<NumForm> {
        self.read(py, |cs| NumForm::from_rust(py, cs.ring_count()))
    }

    #[setter]
    pub(crate) fn set_ring_count(&self, py: Python<'_>, value: NumLike) -> PyResult<()> {
        self.set_form(
            py,
            GraphIrDativeBondConstraintForm::ring_membership(
                GraphIrRingScope::All,
                value.to_rust(py),
            ),
        )
    }

    /// The sized-ring membership counts, as a subscriptable proxy keyed by ring
    /// size: `constraints.ring_size_count[6]`, `[6] = 3`, `del [6]`.
    #[getter]
    pub(crate) fn ring_size_count(&self, py: Python<'_>) -> PyResult<DativeBondRingSizeCounts> {
        let storage = match &self.storage {
            DativeBondConstraintsStorage::Update(owner) => {
                DativeBondRingSizeStorage::Update(owner.clone_ref(py))
            }
            DativeBondConstraintsStorage::Molecule { owner, counter, id } => {
                owner
                    .try_borrow(py)?
                    .check_access(*counter, stringify!(DativeBondConstraintsView))?;
                DativeBondRingSizeStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: *counter,
                    id: *id,
                }
            }
            DativeBondConstraintsStorage::DativeBond(bond) => {
                DativeBondRingSizeStorage::DativeBond(bond.clone_ref(py))
            }
        };
        Ok(DativeBondRingSizeCounts { storage })
    }

    /// The present constraints as a dict keyed by snake_case name.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.read(py, |cs| dative_bond_constraints_asdict(py, cs))
    }
}

/// Owner of the constraints exposed by DativeBondRingSizeCounts.
pub(crate) enum DativeBondRingSizeStorage {
    Update(Py<DativeBondUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrDativeBondId,
    },
    DativeBond(Py<DativeBondForm>),
    Value(Py<DativeBondConstraintsForm>),
}

/// A subscriptable view of a dative bond's sized-ring membership counts.
/// `proxy[size]` reads, `proxy[size] = count` sets, and `del proxy[size]` removes.
/// The proxy retains its owner. Writes raise TypeError for DativeBondUpdate owners.
#[pyclass(module = "umol")]
pub struct DativeBondRingSizeCounts {
    pub(crate) storage: DativeBondRingSizeStorage,
}

impl DativeBondRingSizeCounts {
    /// Borrow the backing constraints and read through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrDativeBondConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            DativeBondRingSizeStorage::Update(owner) => {
                f(&owner.try_borrow(py)?.to_rust().constraints)
            }
            DativeBondRingSizeStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(DativeBondRingSizeCounts))?;
                let view = molecule
                    .to_rust()
                    .dative_bonds()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("dative bond id out of range"))?;
                f(&view.attributes().constraints)
            }
            DativeBondRingSizeStorage::DativeBond(bond) => {
                f(&bond.bind(py).borrow().to_rust().constraints)
            }
            DativeBondRingSizeStorage::Value(value) => f(value.bind(py).borrow().to_rust()),
        }
    }

    /// Mutate the backing constraints in place through `f`.
    pub(crate) fn write(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&mut GraphIrDativeBondConstraintsForm),
    ) -> PyResult<()> {
        match &self.storage {
            DativeBondRingSizeStorage::Update(_) => {
                return Err(PyTypeError::new_err(
                    "DativeBondUpdate constraints are read-only",
                ))
            }
            DativeBondRingSizeStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(DativeBondRingSizeCounts))?;
                f(&mut molecule
                    .to_rust_mut()
                    .dative_bond_mut(*id)
                    .attributes_mut()
                    .constraints);
            }
            DativeBondRingSizeStorage::DativeBond(bond) => {
                f(&mut bond.borrow_mut(py).to_rust_mut()?.constraints)
            }
            DativeBondRingSizeStorage::Value(value) => f(value.borrow_mut(py).to_rust_mut()),
        }
        Ok(())
    }
}

#[pymethods]
impl DativeBondRingSizeCounts {
    /// The membership count for rings of `size` (undetermined if absent).
    pub(crate) fn __getitem__(&self, py: Python<'_>, size: u8) -> PyResult<NumForm> {
        self.read(py, |cs| NumForm::from_rust(py, cs.ring_size_count(size)))
    }

    /// The number of distinct ring sizes with a membership constraint.
    pub(crate) fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        self.read(py, |cs| Ok(ring_sizes(cs).count()))
    }

    pub(crate) fn __contains__(&self, py: Python<'_>, size: u8) -> PyResult<bool> {
        self.read(py, |cs| {
            Ok(cs.contains(GraphIrDativeBondConstraintKey::RingMembership(
                GraphIrRingScope::Size(size),
            )))
        })
    }

    /// Iterate the present ring sizes (as ints).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<DativeBondRingSizeIter> {
        let sizes = self.read(py, |cs| Ok(ring_sizes(cs).collect::<Vec<u8>>()))?;
        Ok(DativeBondRingSizeIter {
            sizes: sizes.into_iter(),
        })
    }

    /// Set the membership count for rings of `size` in place.
    pub(crate) fn __setitem__(&self, py: Python<'_>, size: u8, count: NumLike) -> PyResult<()> {
        let constraint = GraphIrDativeBondConstraintForm::ring_membership(
            GraphIrRingScope::Size(size),
            count.to_rust(py),
        );
        self.write(py, |cs| cs.set(constraint))
    }

    /// Remove the sized-ring membership for `size` in place.
    pub(crate) fn __delitem__(&self, py: Python<'_>, size: u8) -> PyResult<()> {
        self.write(py, |cs| {
            cs.remove(GraphIrDativeBondConstraintKey::RingMembership(
                GraphIrRingScope::Size(size),
            ));
        })
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |cs| {
            let mut parts = Vec::new();
            for entry in cs.iter() {
                if let GraphIrDativeBondConstraintForm::RingMembership(m) = entry {
                    if let GraphIrRingScope::Size(size) = m.scope {
                        let count = into_py_variant(py, NumForm::from_rust(py, &m.count)?)?;
                        parts.push(format!(
                            "{size}: {}",
                            count.bind(py).as_any().repr()?.extract::<String>()?
                        ));
                    }
                }
            }
            Ok(format!(
                "DativeBondRingSizeCounts({{{}}})",
                parts.join(", ")
            ))
        })
    }
}

/// The ring sizes with a membership constraint, in kind-sorted order.
pub(crate) fn ring_sizes(
    constraints: &GraphIrDativeBondConstraintsForm,
) -> impl Iterator<Item = u8> + '_ {
    constraints.iter().filter_map(|entry| match entry {
        GraphIrDativeBondConstraintForm::RingMembership(m) => match m.scope {
            GraphIrRingScope::Size(size) => Some(size),
            GraphIrRingScope::All => None,
        },
        _ => None,
    })
}

#[pyclass(module = "umol")]
pub(crate) struct DativeBondRingSizeIter {
    sizes: IntoIter<u8>,
}

#[pymethods]
impl DativeBondRingSizeIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<u8> {
        self.sizes.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct DativeBondConstraintIter {
    entries: IntoIter<Py<DativeBondConstraintForm>>,
}

#[pymethods]
impl DativeBondConstraintIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<DativeBondConstraintForm>> {
        self.entries.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct DativeBondConstraintKeyIter {
    keys: IntoIter<Py<DativeBondConstraintKey>>,
}

#[pymethods]
impl DativeBondConstraintKeyIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<DativeBondConstraintKey>> {
        self.keys.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct DativeBondConstraintItemsIter {
    items: IntoIter<(Py<DativeBondConstraintKey>, Py<DativeBondConstraintForm>)>,
}

#[pymethods]
impl DativeBondConstraintItemsIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(
        &mut self,
    ) -> Option<(Py<DativeBondConstraintKey>, Py<DativeBondConstraintForm>)> {
        self.items.next()
    }
}
