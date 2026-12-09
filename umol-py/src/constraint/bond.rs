//! Bond constraint values, containers, and live views.

use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyDict};
use umol_graph_ir::ir::{
    BondConstraintForm as GraphIrBondConstraintForm, BondConstraintKey as GraphIrBondConstraintKey,
    BondConstraintsForm as GraphIrBondConstraintsForm,
    BondConstraintsView as GraphIrBondConstraintsView, BondId as GraphIrBondId,
    RingScope as GraphIrRingScope,
};

use super::ring::{RingMembershipForm, RingScope};
use crate::bond::{BondForm, BondUpdate};
use crate::boolean::{BooleanForm, BooleanLike};
use crate::convert::{hash_rust, into_py_variant, variant_repr};
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::num::{NumForm, NumLike};
use crate::ring::RingSet;
use crate::stereo::{CisTransStereoForm, CisTransStereoLike};

/// The key (identity) of a bond constraint, for keyed lookup. The ring-membership
/// key carries its ring scope; all other keys are the bare discriminant.
#[pyclass(module = "umol")]
pub enum BondConstraintKey {
    Aromatic(),
    CisTransStereo(),
    RingMembership(Py<RingScope>),
}

#[pymethods]
impl BondConstraintKey {
    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            BondConstraintKey::Aromatic() => ("Aromatic", 0),
            BondConstraintKey::CisTransStereo() => ("CisTransStereo", 0),
            BondConstraintKey::RingMembership(_) => ("RingMembership", 1),
        };
        variant_repr(slf.bind(py).as_any(), "BondConstraintKey", variant, arity)
    }
}

impl BondConstraintKey {
    pub(crate) fn from_rust(py: Python<'_>, key: &GraphIrBondConstraintKey) -> PyResult<Self> {
        Ok(match key {
            GraphIrBondConstraintKey::Aromatic => Self::Aromatic(),
            GraphIrBondConstraintKey::CisTransStereo => Self::CisTransStereo(),
            GraphIrBondConstraintKey::RingMembership(scope) => {
                Self::RingMembership(into_py_variant(py, RingScope::from_rust(scope))?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrBondConstraintKey {
        match self {
            Self::Aromatic() => GraphIrBondConstraintKey::Aromatic,
            Self::CisTransStereo() => GraphIrBondConstraintKey::CisTransStereo,
            Self::RingMembership(scope) => {
                GraphIrBondConstraintKey::RingMembership(scope.bind(py).borrow().to_rust())
            }
        }
    }
}

/// A bond-scope constraint: the aromatic flag, cis/trans stereo, or a ring
/// membership of a single bond.
#[pyclass(frozen, module = "umol")]
pub enum BondConstraintForm {
    Aromatic(Py<BooleanForm>),
    CisTransStereo(Py<CisTransStereoForm>),
    RingMembership(Py<RingMembershipForm>),
}

#[pymethods]
impl BondConstraintForm {
    /// The constraint's key (identity).
    #[getter]
    pub(crate) fn key(&self, py: Python<'_>) -> PyResult<BondConstraintKey> {
        BondConstraintKey::from_rust(py, &self.to_rust(py).key())
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let variant = match &*slf.bind(py).borrow() {
            BondConstraintForm::Aromatic(_) => "Aromatic",
            BondConstraintForm::CisTransStereo(_) => "CisTransStereo",
            BondConstraintForm::RingMembership(_) => "RingMembership",
        };
        variant_repr(slf.bind(py).as_any(), "BondConstraintForm", variant, 1)
    }
}

impl_py_lattice!(
    BondConstraintForm,
    GraphIrBondConstraintForm,
    |value: &BondConstraintForm, py: Python<'_>| -> PyResult<GraphIrBondConstraintForm> {
        Ok(value.to_rust(py))
    },
    |py: Python<'_>, value: GraphIrBondConstraintForm| -> PyResult<BondConstraintForm> {
        BondConstraintForm::from_rust(py, &value)
    }
);

impl BondConstraintForm {
    pub(crate) fn from_rust(py: Python<'_>, form: &GraphIrBondConstraintForm) -> PyResult<Self> {
        Ok(match form {
            GraphIrBondConstraintForm::Aromatic(b) => {
                Self::Aromatic(into_py_variant(py, BooleanForm::from_rust(b))?)
            }
            GraphIrBondConstraintForm::CisTransStereo(c) => {
                Self::CisTransStereo(into_py_variant(py, CisTransStereoForm::from_rust(c))?)
            }
            GraphIrBondConstraintForm::RingMembership(m) => {
                Self::RingMembership(into_py_variant(py, RingMembershipForm::from_rust(py, m)?)?)
            }
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrBondConstraintForm {
        match self {
            Self::Aromatic(b) => GraphIrBondConstraintForm::Aromatic(b.bind(py).borrow().to_rust()),
            Self::CisTransStereo(c) => {
                GraphIrBondConstraintForm::CisTransStereo(c.bind(py).borrow().to_rust())
            }
            Self::RingMembership(m) => {
                GraphIrBondConstraintForm::RingMembership(m.bind(py).borrow().to_rust(py))
            }
        }
    }
}

/// The argument to `update`: another constraint container (value or live view) or
/// an iterable of `BondConstraintForm` (each `set`, last-wins).
#[derive(FromPyObject)]
pub(crate) enum BondConstraintsUpdate {
    Container(Py<BondConstraintsForm>),
    View(Py<BondConstraintsView>),
    Entries(Vec<Py<BondConstraintForm>>),
}

impl BondConstraintsUpdate {
    /// Read every Python object into owned data — no write target is touched. Callers
    /// resolve *before* taking the write borrow so a view (or container) that aliases
    /// the same bond is read while nothing is borrowed (otherwise
    /// `bond.constraints.update(bond.constraints)` self-aliases into a double-borrow panic).
    pub(crate) fn resolve(&self, py: Python<'_>) -> PyResult<ResolvedBondConstraintsUpdate> {
        Ok(match self {
            BondConstraintsUpdate::Container(c) => {
                ResolvedBondConstraintsUpdate::Overlay(c.bind(py).borrow().to_rust().clone())
            }
            BondConstraintsUpdate::View(v) => ResolvedBondConstraintsUpdate::Overlay(
                v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))?,
            ),
            BondConstraintsUpdate::Entries(entries) => ResolvedBondConstraintsUpdate::Entries(
                entries
                    .iter()
                    .map(|entry| entry.bind(py).borrow().to_rust(py))
                    .collect(),
            ),
        })
    }
}

/// A `BondConstraintsUpdate` with all Python-object reads already done, so it can be
/// applied under a write borrow without re-entering Python.
pub(crate) enum ResolvedBondConstraintsUpdate {
    /// A whole container (from another container or a live view): overlaid via `update`
    /// (last-wins per key; undetermined entries remove).
    Overlay(GraphIrBondConstraintsForm),
    /// Loose entries: `set` each (last-wins; undetermined entries stored, not removed).
    Entries(Vec<GraphIrBondConstraintForm>),
}

impl ResolvedBondConstraintsUpdate {
    /// Overlay onto `target` in place. No Python reads.
    pub(crate) fn apply(self, target: &mut GraphIrBondConstraintsForm) {
        match self {
            ResolvedBondConstraintsUpdate::Overlay(overlay) => target.update(&overlay),
            ResolvedBondConstraintsUpdate::Entries(entries) => {
                for entry in entries {
                    target.set(entry);
                }
            }
        }
    }
}

/// A whole-container argument that snapshots either a value container or a live
/// view — for the bond `constraints` setter, which accepts either.
#[derive(FromPyObject)]
pub(crate) enum BondConstraintsLike {
    Container(Py<BondConstraintsForm>),
    View(Py<BondConstraintsView>),
}

impl BondConstraintsLike {
    pub(crate) fn to_rust(&self, py: Python<'_>) -> PyResult<GraphIrBondConstraintsForm> {
        match self {
            BondConstraintsLike::Container(c) => Ok(c.bind(py).borrow().to_rust().clone()),
            BondConstraintsLike::View(v) => v.bind(py).borrow().read(py, |cs| Ok(cs.clone())),
        }
    }
}

/// The bond-scope constraints on a bond, in kind-sorted order. Mutable, hence
/// value-equal but unhashable (matching `BondForm`).
#[pyclass(eq, module = "umol")]
#[derive(PartialEq)]
pub struct BondConstraintsForm(GraphIrBondConstraintsForm);

#[pymethods]
impl BondConstraintsForm {
    /// Build from a sequence of constraints (kind-sorted; a unique kind replaces
    /// an earlier one, ring memberships accumulate per scope).
    #[new]
    pub(crate) fn new(py: Python<'_>, entries: Vec<Py<BondConstraintForm>>) -> Self {
        let mut constraints = GraphIrBondConstraintsForm::new();
        constraints.extend(
            entries
                .into_iter()
                .map(|entry| entry.bind(py).borrow().to_rust(py)),
        );
        BondConstraintsForm(constraints)
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let mut parts = Vec::with_capacity(self.0.len());
        for entry in self.0.iter() {
            let value = into_py_variant(py, BondConstraintForm::from_rust(py, entry)?)?;
            parts.push(value.bind(py).as_any().repr()?.extract::<String>()?);
        }
        Ok(format!("BondConstraintsForm([{}])", parts.join(", ")))
    }

    /// Insert `c`, replacing any existing entry of the same key (last-wins).
    pub(crate) fn set(&mut self, py: Python<'_>, c: Py<BondConstraintForm>) {
        self.0.set(c.bind(py).borrow().to_rust(py));
    }

    /// Remove the entry with the given key, returning it if present (dict `pop`).
    pub(crate) fn pop(
        &mut self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
    ) -> PyResult<Option<BondConstraintForm>> {
        self.0
            .remove(key.bind(py).borrow().to_rust(py))
            .map(|c| BondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Overlay `other` onto self in place — another container, a live view, or an
    /// iterable of `BondConstraintForm` (last-wins per key; undetermined entries remove).
    /// Takes `slf` by handle so `other` is fully read *before* the write borrow —
    /// `cs.update(cs)` on the same container is then a no-op, not a double-borrow panic.
    pub(crate) fn update(
        slf: Py<Self>,
        py: Python<'_>,
        other: BondConstraintsUpdate,
    ) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        resolved.apply(&mut slf.borrow_mut(py).0);
        Ok(())
    }

    pub(crate) fn __len__(&self) -> usize {
        self.0.len()
    }

    /// Iterate the constraint keys (mapping-style, canonical order).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<BondConstraintKeyIter> {
        bond_constraint_keys(py, &self.0)
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<BondConstraintKeyIter> {
        bond_constraint_keys(py, &self.0)
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<BondConstraintIter> {
        bond_constraints_iter(py, &self.0)
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<BondConstraintItemsIter> {
        bond_constraint_items(py, &self.0)
    }

    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.0
            .asserted(key)
            .map(|value| BondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.0
            .asserted_complete(key)
            .map(|value| BondConstraintForm::from_rust(py, &value))
            .transpose()
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.0.get(key.bind(py).borrow().to_rust(py)) {
            Some(constraint) => {
                Ok(into_py_variant(py, BondConstraintForm::from_rust(py, constraint)?)?.into_any())
            }
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    /// The constraint with the given key; raises `KeyError` if absent.
    pub(crate) fn __getitem__(
        &self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
    ) -> PyResult<BondConstraintForm> {
        match self.0.get(key.bind(py).borrow().to_rust(py)) {
            Some(constraint) => BondConstraintForm::from_rust(py, constraint),
            None => Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            )),
        }
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(
        &mut self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
    ) -> PyResult<()> {
        if self.0.remove(key.bind(py).borrow().to_rust(py)).is_some() {
            Ok(())
        } else {
            Err(PyKeyError::new_err(
                key.bind(py).as_any().repr()?.extract::<String>()?,
            ))
        }
    }

    pub(crate) fn __contains__(&self, py: Python<'_>, key: Py<BondConstraintKey>) -> bool {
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
            .set(GraphIrBondConstraintForm::aromatic(value.to_rust(py)));
    }

    /// The cis/trans-stereo state (undetermined if absent).
    #[getter]
    pub(crate) fn cis_trans_stereo(&self) -> CisTransStereoForm {
        CisTransStereoForm::from_rust(self.0.cis_trans_stereo())
    }

    #[setter]
    pub(crate) fn set_cis_trans_stereo(&mut self, py: Python<'_>, value: CisTransStereoLike) {
        self.0.set(GraphIrBondConstraintForm::cis_trans_stereo(
            value.to_rust(py),
        ));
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
        self.0.set(GraphIrBondConstraintForm::ring_membership(
            GraphIrRingScope::All,
            value.to_rust(py),
        ));
    }

    /// The sized-ring membership counts, as a subscriptable proxy keyed by ring
    /// size: `constraints.ring_size_count[6]`, `[6] = 3`, `del [6]`.
    #[getter]
    pub(crate) fn ring_size_count(slf: Py<Self>) -> BondRingSizeCounts {
        BondRingSizeCounts {
            storage: BondRingSizeStorage::Value(slf),
        }
    }

    /// The present constraints as a dict keyed by snake_case name; values are the
    /// Python values. Ring memberships key by scope: `ring_count` for the
    /// all-rings scope, `ring_size_count_<n>` for a specific ring size.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        bond_constraints_asdict(py, &self.0)
    }
}

impl BondConstraintsForm {
    /// The wrapped IR constraints — read access for bond construction.
    pub(crate) fn to_rust(&self) -> &GraphIrBondConstraintsForm {
        &self.0
    }

    /// Mutable access to the wrapped IR constraints — for the value-backed proxy.
    pub(crate) fn to_rust_mut(&mut self) -> &mut GraphIrBondConstraintsForm {
        &mut self.0
    }

    /// Wrap IR constraints (the hold-the-value `from_rust` bridge). Test-only —
    /// in-crate construction wraps `BondConstraintsForm(..)` directly.
    #[allow(
        dead_code,
        reason = "Rust-to-Python conversion for standalone constraint values"
    )]
    pub(crate) fn from_rust(constraints: GraphIrBondConstraintsForm) -> Self {
        BondConstraintsForm(constraints)
    }
}

impl_py_lattice!(
    borrowed,
    BondConstraintsForm,
    GraphIrBondConstraintsForm,
    |_py: Python<'_>, value: GraphIrBondConstraintsForm| -> PyResult<BondConstraintsForm> {
        Ok(BondConstraintsForm(value))
    }
);

/// Build the per-constraint iterator handle from a borrowed container.
pub(crate) fn bond_constraints_iter(
    py: Python<'_>,
    constraints: &GraphIrBondConstraintsForm,
) -> PyResult<BondConstraintIter> {
    let entries = constraints
        .iter()
        .map(|constraint| into_py_variant(py, BondConstraintForm::from_rust(py, constraint)?))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(BondConstraintIter {
        entries: entries.into_iter(),
    })
}

/// Build the key iterator handle from a borrowed container (mapping-style keys).
pub(crate) fn bond_constraint_keys(
    py: Python<'_>,
    constraints: &GraphIrBondConstraintsForm,
) -> PyResult<BondConstraintKeyIter> {
    let keys = constraints
        .iter()
        .map(|constraint| into_py_variant(py, BondConstraintKey::from_rust(py, &constraint.key())?))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(BondConstraintKeyIter {
        keys: keys.into_iter(),
    })
}

/// Build the item iterator handle (`(key, constraint)` pairs) from a borrowed container.
pub(crate) fn bond_constraint_items(
    py: Python<'_>,
    constraints: &GraphIrBondConstraintsForm,
) -> PyResult<BondConstraintItemsIter> {
    let items = constraints
        .iter()
        .map(|constraint| {
            Ok((
                into_py_variant(py, BondConstraintKey::from_rust(py, &constraint.key())?)?,
                into_py_variant(py, BondConstraintForm::from_rust(py, constraint)?)?,
            ))
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(BondConstraintItemsIter {
        items: items.into_iter(),
    })
}

/// The present constraints as a dict keyed by snake_case name; values are the
/// Python values. Ring memberships key by scope: `ring_count` for the
/// all-rings scope, `ring_size_count_<n>` for a specific ring size.
pub(crate) fn bond_constraints_asdict<'py>(
    py: Python<'py>,
    constraints: &GraphIrBondConstraintsForm,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for entry in constraints.iter() {
        match entry {
            GraphIrBondConstraintForm::Aromatic(b) => {
                dict.set_item("aromatic", BooleanForm::from_rust(b))?
            }
            GraphIrBondConstraintForm::CisTransStereo(c) => {
                dict.set_item("cis_trans_stereo", CisTransStereoForm::from_rust(c))?
            }
            GraphIrBondConstraintForm::RingMembership(m) => {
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

/// Owner of the constraints exposed by BondConstraintsView.
pub(crate) enum BondConstraintsStorage {
    Update(Py<BondUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrBondId,
    },
    Bond(Py<BondForm>),
}

/// A view of one bond's constraints, retaining its molecule, BondForm,
/// or BondUpdate owner. Reads borrow the stored constraints; mutations write
/// through when the owner is mutable. Whole-molecule mutation invalidates
/// molecule-backed views.
/// Semantic readings return independent normal values; None is bottom.
/// Derivation, evidence, and comparisons require molecule context.
/// Views obtained from BondUpdate are read-only; writes raise TypeError.
#[pyclass(module = "umol")]
pub struct BondConstraintsView {
    pub(crate) storage: BondConstraintsStorage,
    pub(crate) rings: Option<Py<RingSet>>,
}

impl BondConstraintsView {
    fn read_view<R>(
        &self,
        py: Python<'_>,
        keys: impl IntoIterator<Item = GraphIrBondConstraintKey>,
        f: impl FnOnce(GraphIrBondConstraintsView<'_>) -> PyResult<R>,
    ) -> PyResult<R> {
        let BondConstraintsStorage::Molecule { owner, counter, id } = &self.storage else {
            return Err(PyValueError::new_err(
                "BondConstraintsView requires molecule context",
            ));
        };
        let molecule = owner.try_borrow(py)?;
        molecule.check_access(*counter, stringify!(BondConstraintsView))?;
        let entity = molecule
            .to_rust()
            .bonds()
            .get(*id)
            .ok_or_else(|| PyIndexError::new_err("bond id out of range"))?;
        let view = entity.constraints();
        if let Some(rings) = &self.rings {
            let rings = rings.try_borrow(py)?;
            f(view.with_rings(rings.to_rust()))
        } else {
            if keys
                .into_iter()
                .any(|key| matches!(key, GraphIrBondConstraintKey::RingMembership(_)))
            {
                return Err(PyValueError::new_err(
                    "BondConstraintsView requires ring context; use with_rings",
                ));
            }
            f(view)
        }
    }

    /// Borrow the backing bond's constraints and read one item through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrBondConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            BondConstraintsStorage::Update(owner) => {
                f(&owner.try_borrow(py)?.to_rust().constraints)
            }
            BondConstraintsStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(BondConstraintsView))?;
                let view = molecule
                    .to_rust()
                    .bonds()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("bond id out of range"))?;
                f(&view.attributes().constraints)
            }
            BondConstraintsStorage::Bond(bond) => {
                let bond = bond.bind(py).borrow();
                f(&bond.to_rust().constraints)
            }
        }
    }

    /// Set one constraint on the backing bond in place (last-wins per key).
    pub(crate) fn set_form(
        &self,
        py: Python<'_>,
        constraint: GraphIrBondConstraintForm,
    ) -> PyResult<()> {
        match &self.storage {
            BondConstraintsStorage::Update(_) => {
                Err(PyTypeError::new_err("BondUpdate constraints are read-only"))
            }
            BondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(BondConstraintsView))?;
                if !molecule.to_rust().bonds().contains(*id) {
                    return Err(PyIndexError::new_err("bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                cs.set(constraint);
                Ok(())
            }
            BondConstraintsStorage::Bond(value) => {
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
        key: GraphIrBondConstraintKey,
    ) -> PyResult<Option<GraphIrBondConstraintForm>> {
        match &self.storage {
            BondConstraintsStorage::Update(_) => {
                Err(PyTypeError::new_err("BondUpdate constraints are read-only"))
            }
            BondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(BondConstraintsView))?;
                if !molecule.to_rust().bonds().contains(*id) {
                    return Err(PyIndexError::new_err("bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                Ok(cs.remove(key))
            }
            BondConstraintsStorage::Bond(value) => {
                let mut value = value.try_borrow_mut(py)?;
                let cs = &mut value.to_rust_mut()?.constraints;
                Ok(cs.remove(key))
            }
        }
    }
}

#[pymethods]
impl BondConstraintsView {
    /// Return a view of the same molecule entity with borrowed ring context.
    /// Retains rings without copying; topology must agree for meaningful readings.
    /// Raises ValueError on a standalone form. The source view is unchanged.
    fn with_rings(&self, py: Python<'_>, rings: Py<RingSet>) -> PyResult<Self> {
        let BondConstraintsStorage::Molecule { owner, counter, id } = &self.storage else {
            return Err(PyValueError::new_err(
                "BondConstraintsView requires molecule context",
            ));
        };
        owner
            .try_borrow(py)?
            .check_access(*counter, stringify!(BondConstraintsView))?;
        Ok(Self {
            storage: BondConstraintsStorage::Molecule {
                owner: owner.clone_ref(py),
                counter: *counter,
                id: *id,
            },
            rings: Some(rings),
        })
    }

    /// Read the normalized own assertion; absence is top and None is bottom.
    fn asserted(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read(py, |view| {
            view.asserted(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the own assertion with closure of top; None remains bottom.
    fn asserted_complete(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read(py, |view| {
            view.asserted_complete(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection; None is bottom and undetermined is top.
    /// Raises ValueError without molecule context or required ring context.
    fn derived(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, [key], |view| {
            view.derived(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read the relation projection with closure; None remains bottom.
    /// Raises ValueError without molecule context or required ring context.
    fn derived_complete(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, [key], |view| {
            view.derived_complete(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Meet the own assertion with derived and additional evidence; None is bottom.
    /// Raises ValueError without molecule context or required ring context.
    fn evidenced(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, [key], |view| {
            view.evidenced(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Read combined evidence with relation closure; None remains bottom.
    /// Raises ValueError without molecule context or required ring context.
    fn evidenced_complete(
        &self,
        py: Python<'_>,
        key: &BondConstraintKey,
    ) -> PyResult<Option<BondConstraintForm>> {
        let key = key.to_rust(py);
        self.read_view(py, [key], |view| {
            view.evidenced_complete(key)
                .map(|value| BondConstraintForm::from_rust(py, &value))
                .transpose()
        })
    }

    /// Whether complete evidence satisfies every pattern entry.
    /// Requires molecule context even for empty inputs. Missing molecule or required
    /// ring context raises ValueError.
    fn satisfies(&self, py: Python<'_>, pattern: &BondConstraintsForm) -> PyResult<bool> {
        self.read_view(
            py,
            pattern.0.iter().map(GraphIrBondConstraintForm::key),
            |view| Ok(view.satisfies(&pattern.0)),
        )
    }

    /// Whether open evidence is compatible with every entry of other.
    /// Requires molecule context even for empty inputs. Missing molecule or required
    /// ring context raises ValueError.
    fn is_compatible(&self, py: Python<'_>, other: &BondConstraintsForm) -> PyResult<bool> {
        self.read_view(
            py,
            other.0.iter().map(GraphIrBondConstraintForm::key),
            |view| Ok(view.is_compatible(&other.0)),
        )
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let count = self.read(py, |cs| Ok(cs.len()))?;
        Ok(format!("BondConstraintsView({count} entries)"))
    }

    /// Insert `c` on the bond in place, replacing any existing entry of the same
    /// key (last-wins).
    pub(crate) fn set(&self, py: Python<'_>, c: Py<BondConstraintForm>) -> PyResult<()> {
        self.set_form(py, c.bind(py).borrow().to_rust(py))
    }

    /// Remove the entry with the given key from the bond in place, returning it if
    /// present (dict `pop`).
    pub(crate) fn pop(
        &self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
    ) -> PyResult<Option<BondConstraintForm>> {
        self.remove_form(py, key.bind(py).borrow().to_rust(py))?
            .map(|c| BondConstraintForm::from_rust(py, &c))
            .transpose()
    }

    /// Remove the entry with the given key; raises `KeyError` if absent.
    pub(crate) fn __delitem__(&self, py: Python<'_>, key: Py<BondConstraintKey>) -> PyResult<()> {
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
    /// view, or an iterable of `BondConstraintForm` (last-wins per key; undetermined
    /// entries remove). Resolves `other` to owned data *before* the write borrow, so a
    /// view aliasing the same bond is not a double-borrow panic.
    pub(crate) fn update(&self, py: Python<'_>, other: BondConstraintsUpdate) -> PyResult<()> {
        let resolved = other.resolve(py)?;
        match &self.storage {
            BondConstraintsStorage::Update(_) => {
                Err(PyTypeError::new_err("BondUpdate constraints are read-only"))
            }
            BondConstraintsStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(BondConstraintsView))?;
                if !molecule.to_rust().bonds().contains(*id) {
                    return Err(PyIndexError::new_err("bond id out of range"));
                }
                let mut view = molecule.to_rust_mut().bond_mut(*id);
                let cs = &mut view.attributes_mut().constraints;
                resolved.apply(cs);
                Ok(())
            }
            BondConstraintsStorage::Bond(value) => {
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
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<BondConstraintKeyIter> {
        self.read(py, |cs| bond_constraint_keys(py, cs))
    }

    /// The constraint keys, in canonical order.
    pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<BondConstraintKeyIter> {
        self.read(py, |cs| bond_constraint_keys(py, cs))
    }

    /// The constraints, in canonical order.
    pub(crate) fn values(&self, py: Python<'_>) -> PyResult<BondConstraintIter> {
        self.read(py, |cs| bond_constraints_iter(py, cs))
    }

    /// The `(key, constraint)` pairs, in canonical order.
    pub(crate) fn items(&self, py: Python<'_>) -> PyResult<BondConstraintItemsIter> {
        self.read(py, |cs| bond_constraint_items(py, cs))
    }

    /// The constraint with the given key, or `default` (`None`) if absent.
    #[pyo3(signature = (key, default=None))]
    pub(crate) fn get(
        &self,
        py: Python<'_>,
        key: Py<BondConstraintKey>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let key = key.bind(py).borrow().to_rust(py);
        let found = self.read(py, |cs| {
            cs.get(key)
                .map(|constraint| BondConstraintForm::from_rust(py, constraint))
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
        key: Py<BondConstraintKey>,
    ) -> PyResult<BondConstraintForm> {
        let rust_key = key.bind(py).borrow().to_rust(py);
        let found = self.read(py, |cs| {
            cs.get(rust_key)
                .map(|constraint| BondConstraintForm::from_rust(py, constraint))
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
        key: Py<BondConstraintKey>,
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
        self.set_form(py, GraphIrBondConstraintForm::aromatic(value.to_rust(py)))
    }

    /// The cis/trans-stereo state (undetermined if absent).
    #[getter]
    pub(crate) fn cis_trans_stereo(&self, py: Python<'_>) -> PyResult<CisTransStereoForm> {
        self.read(py, |cs| {
            Ok(CisTransStereoForm::from_rust(cs.cis_trans_stereo()))
        })
    }

    #[setter]
    pub(crate) fn set_cis_trans_stereo(
        &self,
        py: Python<'_>,
        value: CisTransStereoLike,
    ) -> PyResult<()> {
        self.set_form(
            py,
            GraphIrBondConstraintForm::cis_trans_stereo(value.to_rust(py)),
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
            GraphIrBondConstraintForm::ring_membership(GraphIrRingScope::All, value.to_rust(py)),
        )
    }

    /// The sized-ring membership counts, as a subscriptable proxy keyed by ring
    /// size: `constraints.ring_size_count[6]`, `[6] = 3`, `del [6]`.
    #[getter]
    pub(crate) fn ring_size_count(&self, py: Python<'_>) -> PyResult<BondRingSizeCounts> {
        let storage = match &self.storage {
            BondConstraintsStorage::Update(owner) => {
                BondRingSizeStorage::Update(owner.clone_ref(py))
            }
            BondConstraintsStorage::Molecule { owner, counter, id } => {
                owner
                    .try_borrow(py)?
                    .check_access(*counter, stringify!(BondConstraintsView))?;
                BondRingSizeStorage::Molecule {
                    owner: owner.clone_ref(py),
                    counter: *counter,
                    id: *id,
                }
            }
            BondConstraintsStorage::Bond(bond) => BondRingSizeStorage::Bond(bond.clone_ref(py)),
        };
        Ok(BondRingSizeCounts { storage })
    }

    /// The present constraints as a dict keyed by snake_case name.
    pub(crate) fn asdict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.read(py, |cs| bond_constraints_asdict(py, cs))
    }
}

/// Owner of the constraints exposed by BondRingSizeCounts.
pub(crate) enum BondRingSizeStorage {
    Update(Py<BondUpdate>),
    Molecule {
        owner: Py<Molecule>,
        counter: u64,
        id: GraphIrBondId,
    },
    Bond(Py<BondForm>),
    Value(Py<BondConstraintsForm>),
}

/// A subscriptable view of a bond's sized-ring membership counts.
/// `proxy[size]` reads, `proxy[size] = count` sets, and `del proxy[size]` removes.
/// The proxy retains its owner. Writes raise TypeError for BondUpdate owners.
#[pyclass(module = "umol")]
pub struct BondRingSizeCounts {
    pub(crate) storage: BondRingSizeStorage,
}

impl BondRingSizeCounts {
    /// Borrow the backing constraints and read through `f` — no clone.
    pub(crate) fn read<R>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&GraphIrBondConstraintsForm) -> PyResult<R>,
    ) -> PyResult<R> {
        match &self.storage {
            BondRingSizeStorage::Update(owner) => f(&owner.try_borrow(py)?.to_rust().constraints),
            BondRingSizeStorage::Molecule { owner, counter, id } => {
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!(BondRingSizeCounts))?;
                let view = molecule
                    .to_rust()
                    .bonds()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err("bond id out of range"))?;
                f(&view.attributes().constraints)
            }
            BondRingSizeStorage::Bond(bond) => f(&bond.bind(py).borrow().to_rust().constraints),
            BondRingSizeStorage::Value(value) => f(value.bind(py).borrow().to_rust()),
        }
    }

    /// Mutate the backing constraints in place through `f`.
    pub(crate) fn write(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&mut GraphIrBondConstraintsForm),
    ) -> PyResult<()> {
        match &self.storage {
            BondRingSizeStorage::Update(_) => {
                return Err(PyTypeError::new_err("BondUpdate constraints are read-only"))
            }
            BondRingSizeStorage::Molecule { owner, counter, id } => {
                let mut molecule = owner.try_borrow_mut(py)?;
                molecule.check_access(*counter, stringify!(BondRingSizeCounts))?;
                f(&mut molecule
                    .to_rust_mut()
                    .bond_mut(*id)
                    .attributes_mut()
                    .constraints);
            }
            BondRingSizeStorage::Bond(bond) => {
                f(&mut bond.borrow_mut(py).to_rust_mut()?.constraints)
            }
            BondRingSizeStorage::Value(value) => f(value.borrow_mut(py).to_rust_mut()),
        }
        Ok(())
    }
}

#[pymethods]
impl BondRingSizeCounts {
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
            Ok(cs.contains(GraphIrBondConstraintKey::RingMembership(
                GraphIrRingScope::Size(size),
            )))
        })
    }

    /// Iterate the present ring sizes (as ints).
    pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<BondRingSizeIter> {
        let sizes = self.read(py, |cs| Ok(ring_sizes(cs).collect::<Vec<u8>>()))?;
        Ok(BondRingSizeIter {
            sizes: sizes.into_iter(),
        })
    }

    /// Set the membership count for rings of `size` in place.
    pub(crate) fn __setitem__(&self, py: Python<'_>, size: u8, count: NumLike) -> PyResult<()> {
        let constraint = GraphIrBondConstraintForm::ring_membership(
            GraphIrRingScope::Size(size),
            count.to_rust(py),
        );
        self.write(py, |cs| cs.set(constraint))
    }

    /// Remove the sized-ring membership for `size` in place.
    pub(crate) fn __delitem__(&self, py: Python<'_>, size: u8) -> PyResult<()> {
        self.write(py, |cs| {
            cs.remove(GraphIrBondConstraintKey::RingMembership(
                GraphIrRingScope::Size(size),
            ));
        })
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        self.read(py, |cs| {
            let mut parts = Vec::new();
            for entry in cs.iter() {
                if let GraphIrBondConstraintForm::RingMembership(m) = entry {
                    if let GraphIrRingScope::Size(size) = m.scope {
                        let count = into_py_variant(py, NumForm::from_rust(py, &m.count)?)?;
                        parts.push(format!(
                            "{size}: {}",
                            count.bind(py).as_any().repr()?.extract::<String>()?
                        ));
                    }
                }
            }
            Ok(format!("BondRingSizeCounts({{{}}})", parts.join(", ")))
        })
    }
}

/// The ring sizes with a membership constraint, in kind-sorted order.
pub(crate) fn ring_sizes(
    constraints: &GraphIrBondConstraintsForm,
) -> impl Iterator<Item = u8> + '_ {
    constraints.iter().filter_map(|entry| match entry {
        GraphIrBondConstraintForm::RingMembership(m) => match m.scope {
            GraphIrRingScope::Size(size) => Some(size),
            GraphIrRingScope::All => None,
        },
        _ => None,
    })
}

#[pyclass(module = "umol")]
pub(crate) struct BondRingSizeIter {
    sizes: IntoIter<u8>,
}

#[pymethods]
impl BondRingSizeIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<u8> {
        self.sizes.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct BondConstraintIter {
    entries: IntoIter<Py<BondConstraintForm>>,
}

#[pymethods]
impl BondConstraintIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<BondConstraintForm>> {
        self.entries.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct BondConstraintKeyIter {
    keys: IntoIter<Py<BondConstraintKey>>,
}

#[pymethods]
impl BondConstraintKeyIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<Py<BondConstraintKey>> {
        self.keys.next()
    }
}

#[pyclass(module = "umol")]
pub(crate) struct BondConstraintItemsIter {
    items: IntoIter<(Py<BondConstraintKey>, Py<BondConstraintForm>)>,
}

#[pymethods]
impl BondConstraintItemsIter {
    pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    pub(crate) fn __next__(&mut self) -> Option<(Py<BondConstraintKey>, Py<BondConstraintForm>)> {
        self.items.next()
    }
}
