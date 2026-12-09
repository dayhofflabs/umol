//! Stereo-atom and stereo-bond constraint values, containers, and live views.
#![allow(clippy::absolute_paths)]

use std::collections::BTreeSet;
use std::vec::IntoIter;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use umol_graph_ir::ir::{
    LigandSymmetryForm as GraphIrLigandSymmetryForm,
    StereoAtomConstraintForm as GraphIrStereoAtomConstraintForm,
    StereoAtomConstraintKey as GraphIrStereoAtomConstraintKey,
    StereoAtomConstraintsForm as GraphIrStereoAtomConstraintsForm,
    StereoAtomConstraintsView as GraphIrStereoAtomConstraintsView,
    StereoAtomId as GraphIrStereoAtomId,
    StereoBondConstraintForm as GraphIrStereoBondConstraintForm,
    StereoBondConstraintKey as GraphIrStereoBondConstraintKey,
    StereoBondConstraintsForm as GraphIrStereoBondConstraintsForm,
    StereoBondConstraintsView as GraphIrStereoBondConstraintsView,
    StereoBondId as GraphIrStereoBondId,
    StereoConfigurationUpdate as GraphIrStereoConfigurationUpdate, StereoKind as GraphIrStereoKind,
    StereogenicityForm as GraphIrStereogenicityForm, TopicityForm as GraphIrTopicityForm,
    TopicityRelationForm as GraphIrTopicityRelationForm,
};

use crate::boolean::{BooleanForm, BooleanLike};
use crate::convert::{hash_rust, into_py_variant, variant_repr, FrozenSetItems};
use crate::lattice::impl_py_lattice;
use crate::molecule::Molecule;
use crate::stereo::{
    OrientedLigandPermutation, StereoAtomForm, StereoAtomUpdate, StereoBondForm, StereoBondUpdate,
    StereoLigandPair, Stereogenicity, Topicity,
};
use crate::symmetry::GraphSymmetry;

/// A topicity relation constraint value: the undetermined wildcard, a single topicity, a set
/// of admissible topicities, or the complement of a set. A finite-domain subset lattice over
/// `Topicity`. Corresponds to the Rust `TopicityRelationForm`.
#[pyclass(module = "umol")]
pub enum TopicityRelationForm {
    Undetermined(),
    Lit(Topicity),
    LitSet(FrozenSetItems<BTreeSet<Topicity>>),
    NotSet(FrozenSetItems<BTreeSet<Topicity>>),
}

#[pymethods]
impl TopicityRelationForm {
    /// The single topicity this resolves to, or `None` when it is not a bare literal.
    pub(crate) fn as_lit(&self) -> Option<Topicity> {
        match self {
            Self::Lit(topicity) => Some(*topicity),
            _ => None,
        }
    }

    pub(crate) fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    pub(crate) fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            TopicityRelationForm::Undetermined() => ("Undetermined", 0),
            TopicityRelationForm::Lit(_) => ("Lit", 1),
            TopicityRelationForm::LitSet(_) => ("LitSet", 1),
            TopicityRelationForm::NotSet(_) => ("NotSet", 1),
        };
        variant_repr(
            slf.bind(py).as_any(),
            "TopicityRelationForm",
            variant,
            arity,
        )
    }
}

impl_py_lattice!(
    TopicityRelationForm,
    GraphIrTopicityRelationForm,
    |value: &TopicityRelationForm, _py: Python<'_>| -> PyResult<GraphIrTopicityRelationForm> {
        Ok(value.to_rust())
    },
    |_py: Python<'_>, value: GraphIrTopicityRelationForm| -> PyResult<TopicityRelationForm> {
        Ok(TopicityRelationForm::from_rust(&value))
    }
);

impl TopicityRelationForm {
    pub(crate) fn from_rust(form: &GraphIrTopicityRelationForm) -> Self {
        match form {
            GraphIrTopicityRelationForm::Undetermined => Self::Undetermined(),
            GraphIrTopicityRelationForm::Lit(topicity) => Self::Lit(Topicity::from_rust(*topicity)),
            GraphIrTopicityRelationForm::LitSet(topicities) => {
                Self::LitSet(topicities.iter().map(|t| Topicity::from_rust(*t)).collect())
            }
            GraphIrTopicityRelationForm::NotSet(topicities) => {
                Self::NotSet(topicities.iter().map(|t| Topicity::from_rust(*t)).collect())
            }
        }
    }

    pub(crate) fn to_rust(&self) -> GraphIrTopicityRelationForm {
        match self {
            Self::Undetermined() => GraphIrTopicityRelationForm::Undetermined,
            Self::Lit(topicity) => GraphIrTopicityRelationForm::Lit(topicity.to_rust()),
            Self::LitSet(topicities) => GraphIrTopicityRelationForm::LitSet(
                topicities.iter().map(|t| t.to_rust()).collect(),
            ),
            Self::NotSet(topicities) => GraphIrTopicityRelationForm::NotSet(
                topicities.iter().map(|t| t.to_rust()).collect(),
            ),
        }
    }
}

/// Setter coercion for a topicity relation: a `Topicity` literal (→ `Lit`) or a
/// `TopicityRelationForm` passthrough (matching `impl From<Topicity>`).
#[derive(FromPyObject)]
pub(crate) enum TopicityRelationLike {
    Lit(Topicity),
    Form(Py<TopicityRelationForm>),
}

impl TopicityRelationLike {
    /// Coerce to a `Py<TopicityRelationForm>` (for the `TopicityForm.relation` field).
    pub(crate) fn to_py(&self, py: Python<'_>) -> PyResult<Py<TopicityRelationForm>> {
        match self {
            TopicityRelationLike::Lit(topicity) => {
                into_py_variant(py, TopicityRelationForm::Lit(*topicity))
            }
            TopicityRelationLike::Form(relation) => Ok(relation.clone_ref(py)),
        }
    }
}

/// A stereogenicity constraint value: the undetermined wildcard, a single classification, a
/// set of admissible classifications, or the complement of a set. A finite-domain subset
/// lattice over `Stereogenicity`. Corresponds to the Rust `StereogenicityForm`.
#[pyclass(module = "umol")]
pub enum StereogenicityForm {
    Undetermined(),
    Lit(Stereogenicity),
    LitSet(FrozenSetItems<BTreeSet<Stereogenicity>>),
    NotSet(FrozenSetItems<BTreeSet<Stereogenicity>>),
}

#[pymethods]
impl StereogenicityForm {
    /// The single classification this resolves to, or `None` when it is not a bare literal.
    pub(crate) fn as_lit(&self) -> Option<Stereogenicity> {
        match self {
            Self::Lit(stereogenicity) => Some(*stereogenicity),
            _ => None,
        }
    }

    pub(crate) fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    pub(crate) fn __hash__(&self) -> u64 {
        hash_rust(&self.to_rust())
    }

    pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
        let (variant, arity) = match &*slf.bind(py).borrow() {
            StereogenicityForm::Undetermined() => ("Undetermined", 0),
            StereogenicityForm::Lit(_) => ("Lit", 1),
            StereogenicityForm::LitSet(_) => ("LitSet", 1),
            StereogenicityForm::NotSet(_) => ("NotSet", 1),
        };
        variant_repr(slf.bind(py).as_any(), "StereogenicityForm", variant, arity)
    }
}

impl_py_lattice!(
    StereogenicityForm,
    GraphIrStereogenicityForm,
    |value: &StereogenicityForm, _py: Python<'_>| -> PyResult<GraphIrStereogenicityForm> {
        Ok(value.to_rust())
    },
    |_py: Python<'_>, value: GraphIrStereogenicityForm| -> PyResult<StereogenicityForm> {
        Ok(StereogenicityForm::from_rust(&value))
    }
);

impl StereogenicityForm {
    pub(crate) fn from_rust(form: &GraphIrStereogenicityForm) -> Self {
        match form {
            GraphIrStereogenicityForm::Undetermined => Self::Undetermined(),
            GraphIrStereogenicityForm::Lit(stereogenicity) => {
                Self::Lit(Stereogenicity::from_rust(*stereogenicity))
            }
            GraphIrStereogenicityForm::LitSet(stereogenicities) => Self::LitSet(
                stereogenicities
                    .iter()
                    .map(|g| Stereogenicity::from_rust(*g))
                    .collect(),
            ),
            GraphIrStereogenicityForm::NotSet(stereogenicities) => Self::NotSet(
                stereogenicities
                    .iter()
                    .map(|g| Stereogenicity::from_rust(*g))
                    .collect(),
            ),
        }
    }

    pub(crate) fn to_rust(&self) -> GraphIrStereogenicityForm {
        match self {
            Self::Undetermined() => GraphIrStereogenicityForm::Undetermined,
            Self::Lit(stereogenicity) => GraphIrStereogenicityForm::Lit(stereogenicity.to_rust()),
            Self::LitSet(stereogenicities) => GraphIrStereogenicityForm::LitSet(
                stereogenicities.iter().map(|g| g.to_rust()).collect(),
            ),
            Self::NotSet(stereogenicities) => GraphIrStereogenicityForm::NotSet(
                stereogenicities.iter().map(|g| g.to_rust()).collect(),
            ),
        }
    }
}

/// A ligand-symmetry constraint value: an oriented ligand permutation with a presence
/// assertion (whether the permutation is a ligand symmetry). Corresponds to the Rust
/// `LigandSymmetryForm`.
#[pyclass(module = "umol")]
pub struct LigandSymmetryForm {
    pub(crate) permutation: OrientedLigandPermutation,
    pub(crate) invariant: Py<BooleanForm>,
}

#[pymethods]
impl LigandSymmetryForm {
    #[new]
    pub(crate) fn new(
        py: Python<'_>,
        permutation: OrientedLigandPermutation,
        invariant: BooleanLike,
    ) -> PyResult<Self> {
        Ok(LigandSymmetryForm {
            permutation,
            invariant: into_py_variant(py, BooleanForm::from_rust(&invariant.to_rust(py)))?,
        })
    }

    /// Oriented ligand permutation tested by this constraint.
    #[getter]
    pub(crate) fn permutation(&self) -> OrientedLigandPermutation {
        self.permutation
    }

    /// Whether the permutation is required to be a ligand symmetry.
    #[getter]
    pub(crate) fn invariant(&self, py: Python<'_>) -> Py<BooleanForm> {
        self.invariant.clone_ref(py)
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "LigandSymmetryForm({}, {})",
            self.permutation.__repr__(),
            self.invariant
                .bind(py)
                .as_any()
                .repr()?
                .extract::<String>()?,
        ))
    }
}

impl_py_lattice!(
    LigandSymmetryForm,
    GraphIrLigandSymmetryForm,
    |value: &LigandSymmetryForm, py: Python<'_>| -> PyResult<GraphIrLigandSymmetryForm> {
        Ok(value.to_rust(py))
    },
    |py: Python<'_>, value: GraphIrLigandSymmetryForm| -> PyResult<LigandSymmetryForm> {
        LigandSymmetryForm::from_rust(py, &value)
    }
);

impl LigandSymmetryForm {
    pub(crate) fn from_rust(py: Python<'_>, form: &GraphIrLigandSymmetryForm) -> PyResult<Self> {
        Ok(LigandSymmetryForm {
            permutation: OrientedLigandPermutation::from_rust(form.permutation),
            invariant: into_py_variant(py, BooleanForm::from_rust(&form.invariant))?,
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrLigandSymmetryForm {
        GraphIrLigandSymmetryForm {
            permutation: self.permutation.to_rust(),
            invariant: self.invariant.bind(py).borrow().to_rust(),
        }
    }
}

/// A per-pair topicity constraint value: a relation between a pair of ligand positions.
/// Corresponds to the Rust `TopicityForm`.
#[pyclass(module = "umol")]
pub struct TopicityForm {
    pub(crate) pair: StereoLigandPair,
    pub(crate) relation: Py<TopicityRelationForm>,
}

#[pymethods]
impl TopicityForm {
    #[new]
    pub(crate) fn new(
        py: Python<'_>,
        pair: StereoLigandPair,
        relation: TopicityRelationLike,
    ) -> PyResult<Self> {
        Ok(TopicityForm {
            pair,
            relation: relation.to_py(py)?,
        })
    }

    /// Normalized unordered pair of ligand frame positions.
    #[getter]
    pub(crate) fn pair(&self) -> StereoLigandPair {
        self.pair
    }

    /// Constrained topicity relation between `pair`.
    #[getter]
    pub(crate) fn relation(&self, py: Python<'_>) -> Py<TopicityRelationForm> {
        self.relation.clone_ref(py)
    }

    pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
        self.to_rust(py) == other.to_rust(py)
    }

    pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
        hash_rust(&self.to_rust(py))
    }

    pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "TopicityForm({}, {})",
            self.pair.__repr__(),
            self.relation
                .bind(py)
                .as_any()
                .repr()?
                .extract::<String>()?,
        ))
    }
}

impl_py_lattice!(
    TopicityForm,
    GraphIrTopicityForm,
    |value: &TopicityForm, py: Python<'_>| -> PyResult<GraphIrTopicityForm> {
        Ok(value.to_rust(py))
    },
    |py: Python<'_>, value: GraphIrTopicityForm| -> PyResult<TopicityForm> {
        TopicityForm::from_rust(py, &value)
    }
);

impl TopicityForm {
    pub(crate) fn from_rust(py: Python<'_>, form: &GraphIrTopicityForm) -> PyResult<Self> {
        Ok(TopicityForm {
            pair: StereoLigandPair::from_rust(form.pair),
            relation: into_py_variant(py, TopicityRelationForm::from_rust(&form.relation))?,
        })
    }

    pub(crate) fn to_rust(&self, py: Python<'_>) -> GraphIrTopicityForm {
        GraphIrTopicityForm {
            pair: self.pair.to_rust(),
            relation: self.relation.bind(py).borrow().to_rust(),
        }
    }
}

/// Per-entity stereo constraint surface — key + constraint enum + container + args —
/// macro-generated for the two stereo entities (`StereoAtom`, `StereoBond`), which share the
/// value types (`LigandSymmetryForm`/`TopicityForm`/`StereogenicityForm`) and
/// key sub-types (`OrientedLigandPermutation`/`StereoLigandPair`); only
/// the enum/container/key names and their Rust IR peers differ.
macro_rules! stereo_constraints {
    (
        $key:ident, $constraint:ident, $constraints:ident,
        $update:ident, $resolved:ident, $like:ident,
        $key_iter:ident, $iter:ident, $items_iter:ident,
        $rust_key:ident, $rust_constraint:ident, $rust_constraints:ident,
        $value:ident, $entity_update:ident, $view:ident, $storage:ident, $rust_view:ident,
        $rust_id:ident, $namespace:ident, $entity_mut:ident, $id_error:literal $(,)?
    ) => {
        /// The key (identity) of a stereo constraint: the sub-keyed oriented
        /// permutation or ligand pair for the per-permutation / per-pair constraints; the
        /// bare discriminant for stereogenicity.
        #[pyclass(module = "umol")]
        pub enum $key {
            LigandSymmetry(Py<OrientedLigandPermutation>),
            Topicity(Py<StereoLigandPair>),
            Stereogenicity(),
        }

        #[pymethods]
        impl $key {
            pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
                self.to_rust(py) == other.to_rust(py)
            }

            pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
                hash_rust(&self.to_rust(py))
            }

            pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
                let (variant, arity) = match &*slf.bind(py).borrow() {
                    $key::LigandSymmetry(_) => ("LigandSymmetry", 1),
                    $key::Topicity(_) => ("Topicity", 1),
                    $key::Stereogenicity() => ("Stereogenicity", 0),
                };
                variant_repr(slf.bind(py).as_any(), stringify!($key), variant, arity)
            }
        }

        impl $key {
            pub(crate) fn from_rust(py: Python<'_>, key: &$rust_key) -> PyResult<Self> {
                Ok(match key {
                    $rust_key::LigandSymmetry(permutation) => Self::LigandSymmetry(
                        into_py_variant(py, OrientedLigandPermutation::from_rust(*permutation))?,
                    ),
                    $rust_key::Topicity(pair) => {
                        Self::Topicity(into_py_variant(py, StereoLigandPair::from_rust(*pair))?)
                    }
                    $rust_key::Stereogenicity => Self::Stereogenicity(),
                })
            }

            pub(crate) fn to_rust(&self, py: Python<'_>) -> $rust_key {
                match self {
                    Self::LigandSymmetry(permutation) => {
                        $rust_key::LigandSymmetry(permutation.bind(py).borrow().to_rust())
                    }
                    Self::Topicity(pair) => $rust_key::Topicity(pair.bind(py).borrow().to_rust()),
                    Self::Stereogenicity() => $rust_key::Stereogenicity,
                }
            }
        }

        /// A stereo constraint: a ligand-symmetry, topicity, or stereogenicity
        /// predicate on a stereo atom / bond.
        #[pyclass(frozen, module = "umol")]
        pub enum $constraint {
            LigandSymmetry(Py<LigandSymmetryForm>),
            Topicity(Py<TopicityForm>),
            Stereogenicity(Py<StereogenicityForm>),
        }

        #[pymethods]
        impl $constraint {
            /// The constraint's key (identity).
            #[getter]
            pub(crate) fn key(&self, py: Python<'_>) -> PyResult<$key> {
                $key::from_rust(py, &self.to_rust(py).key())
            }

            pub(crate) fn __eq__(&self, other: &Self, py: Python<'_>) -> bool {
                self.to_rust(py) == other.to_rust(py)
            }

            pub(crate) fn __hash__(&self, py: Python<'_>) -> u64 {
                hash_rust(&self.to_rust(py))
            }

            pub(crate) fn __repr__(slf: Py<Self>, py: Python<'_>) -> PyResult<String> {
                let variant = match &*slf.bind(py).borrow() {
                    $constraint::LigandSymmetry(_) => "LigandSymmetry",
                    $constraint::Topicity(_) => "Topicity",
                    $constraint::Stereogenicity(_) => "Stereogenicity",
                };
                variant_repr(slf.bind(py).as_any(), stringify!($constraint), variant, 1)
            }
        }

        impl_py_lattice!(
            $constraint,
            $rust_constraint,
            |value: &$constraint, py: Python<'_>| -> PyResult<$rust_constraint> {
                Ok(value.to_rust(py))
            },
            |py: Python<'_>, value: $rust_constraint| -> PyResult<$constraint> {
                $constraint::from_rust(py, &value)
            }
        );

        impl $constraint {
            pub(crate) fn from_rust(py: Python<'_>, form: &$rust_constraint) -> PyResult<Self> {
                Ok(match form {
                    $rust_constraint::LigandSymmetry(value) => Self::LigandSymmetry(
                        into_py_variant(py, LigandSymmetryForm::from_rust(py, value)?)?,
                    ),
                    $rust_constraint::Topicity(value) => {
                        Self::Topicity(into_py_variant(py, TopicityForm::from_rust(py, value)?)?)
                    }
                    $rust_constraint::Stereogenicity(value) => Self::Stereogenicity(
                        into_py_variant(py, StereogenicityForm::from_rust(value))?,
                    ),
                })
            }

            pub(crate) fn to_rust(&self, py: Python<'_>) -> $rust_constraint {
                match self {
                    Self::LigandSymmetry(value) => {
                        $rust_constraint::LigandSymmetry(value.bind(py).borrow().to_rust(py))
                    }
                    Self::Topicity(value) => {
                        $rust_constraint::Topicity(value.bind(py).borrow().to_rust(py))
                    }
                    Self::Stereogenicity(value) => {
                        $rust_constraint::Stereogenicity(value.bind(py).borrow().to_rust())
                    }
                }
            }
        }

        /// Argument to the container's `update`: another container, a live view, or a loose
        /// iterable of constraints.
        #[derive(FromPyObject)]
        pub(crate) enum $update {
            Container(Py<$constraints>),
            View(Py<$view>),
            Entries(Vec<Py<$constraint>>),
        }

        impl $update {
            /// Read every Python object into owned data before any write borrow is taken, so a
            /// container or view that aliases the same entity is read while nothing is borrowed
            /// (otherwise `cs.update(cs)` self-aliases into a double-borrow panic).
            pub(crate) fn resolve(&self, py: Python<'_>) -> PyResult<$resolved> {
                Ok(match self {
                    $update::Container(c) => {
                        $resolved::Overlay(c.bind(py).borrow().to_rust().clone())
                    }
                    $update::View(v) => {
                        $resolved::Overlay(v.bind(py).borrow().read(py, |cs| Ok(cs.clone()))?)
                    }
                    $update::Entries(entries) => $resolved::Entries(
                        entries
                            .iter()
                            .map(|entry| entry.bind(py).borrow().to_rust(py))
                            .collect(),
                    ),
                })
            }
        }

        /// A `$update` with all Python reads done, applicable under a write borrow.
        pub(crate) enum $resolved {
            Overlay($rust_constraints),
            Entries(Vec<$rust_constraint>),
        }

        impl $resolved {
            pub(crate) fn apply(self, target: &mut $rust_constraints) {
                match self {
                    $resolved::Overlay(overlay) => target.update(&overlay),
                    $resolved::Entries(entries) => {
                        for entry in entries {
                            target.set(entry);
                        }
                    }
                }
            }
        }

        /// A whole-container argument for the entity `constraints` setter: a value container
        /// or a live view (which is read while unborrowed, self-alias safe).
        #[derive(FromPyObject)]
        pub(crate) enum $like {
            Container(Py<$constraints>),
            View(Py<$view>),
        }

        impl $like {
            pub(crate) fn to_rust(&self, py: Python<'_>) -> PyResult<$rust_constraints> {
                match self {
                    $like::Container(c) => Ok(c.bind(py).borrow().to_rust().clone()),
                    $like::View(v) => v.bind(py).borrow().read(py, |cs| Ok(cs.clone())),
                }
            }
        }

        /// The stereo constraints on a stereo atom / bond, in kind-sorted order. Mutable,
        /// hence value-equal but unhashable.
        #[pyclass(eq, module = "umol")]
        #[derive(PartialEq)]
        pub struct $constraints($rust_constraints);

        #[pymethods]
        impl $constraints {
            /// Build from a sequence of constraints (kind-sorted; a unique key replaces an
            /// earlier one; per-permutation / per-pair entries accumulate).
            #[new]
            pub(crate) fn new(py: Python<'_>, entries: Vec<Py<$constraint>>) -> Self {
                let mut constraints = $rust_constraints::new();
                constraints.extend(
                    entries
                        .into_iter()
                        .map(|entry| entry.bind(py).borrow().to_rust(py)),
                );
                $constraints(constraints)
            }

            pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
                let mut parts = Vec::with_capacity(self.0.len());
                for entry in self.0.iter() {
                    let value = into_py_variant(py, $constraint::from_rust(py, entry)?)?;
                    parts.push(value.bind(py).as_any().repr()?.extract::<String>()?);
                }
                Ok(format!(
                    "{}([{}])",
                    stringify!($constraints),
                    parts.join(", ")
                ))
            }

            /// Insert `c`, replacing any existing entry of the same key (last-wins).
            pub(crate) fn set(&mut self, py: Python<'_>, c: Py<$constraint>) {
                self.0.set(c.bind(py).borrow().to_rust(py));
            }

            /// Remove the entry with the given key, returning it if present (dict `pop`).
            pub(crate) fn pop(
                &mut self,
                py: Python<'_>,
                key: Py<$key>,
            ) -> PyResult<Option<$constraint>> {
                self.0
                    .remove(key.bind(py).borrow().to_rust(py))
                    .map(|c| $constraint::from_rust(py, &c))
                    .transpose()
            }

            /// Overlay `other` onto self in place — another container or an iterable of
            /// constraints (last-wins per key; undetermined entries remove). Takes `slf` by
            /// handle so `other` is fully read before the write borrow (`cs.update(cs)` is a
            /// no-op, not a double-borrow panic).
            pub(crate) fn update(slf: Py<Self>, py: Python<'_>, other: $update) -> PyResult<()> {
                let resolved = other.resolve(py)?;
                resolved.apply(&mut slf.borrow_mut(py).0);
                Ok(())
            }

            pub(crate) fn __len__(&self) -> usize {
                self.0.len()
            }

            /// Iterate the constraint keys (mapping-style, canonical order).
            pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<$key_iter> {
                self.keys(py)
            }

            /// The constraint keys, in canonical order.
            pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<$key_iter> {
                let keys = self
                    .0
                    .iter()
                    .map(|c| into_py_variant(py, $key::from_rust(py, &c.key())?))
                    .collect::<PyResult<Vec<_>>>()?;
                Ok($key_iter {
                    keys: keys.into_iter(),
                })
            }

            /// The constraints, in canonical order.
            pub(crate) fn values(&self, py: Python<'_>) -> PyResult<$iter> {
                let entries = self
                    .0
                    .iter()
                    .map(|c| into_py_variant(py, $constraint::from_rust(py, c)?))
                    .collect::<PyResult<Vec<_>>>()?;
                Ok($iter {
                    entries: entries.into_iter(),
                })
            }

            /// The `(key, constraint)` pairs, in canonical order.
            pub(crate) fn items(&self, py: Python<'_>) -> PyResult<$items_iter> {
                let items = self
                    .0
                    .iter()
                    .map(|c| {
                        Ok((
                            into_py_variant(py, $key::from_rust(py, &c.key())?)?,
                            into_py_variant(py, $constraint::from_rust(py, c)?)?,
                        ))
                    })
                    .collect::<PyResult<Vec<_>>>()?;
                Ok($items_iter {
                    items: items.into_iter(),
                })
            }

            /// Read the normalized own assertion; absence is top and None is bottom.
            fn asserted(&self, py: Python<'_>, key: &$key) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.0
                    .asserted(key)
                    .map(|value| $constraint::from_rust(py, &value))
                    .transpose()
            }

            /// Read the own assertion with closure of top; None remains bottom.
            fn asserted_complete(
                &self,
                py: Python<'_>,
                key: &$key,
            ) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.0
                    .asserted_complete(key)
                    .map(|value| $constraint::from_rust(py, &value))
                    .transpose()
            }

            /// The constraint with the given key, or `default` (`None`) if absent.
            #[pyo3(signature = (key, default=None))]
            pub(crate) fn get(
                &self,
                py: Python<'_>,
                key: Py<$key>,
                default: Option<Py<PyAny>>,
            ) -> PyResult<Py<PyAny>> {
                match self.0.get(key.bind(py).borrow().to_rust(py)) {
                    Some(constraint) => Ok(into_py_variant(
                        py,
                        $constraint::from_rust(py, constraint)?,
                    )?
                    .into_any()),
                    None => Ok(default.unwrap_or_else(|| py.None())),
                }
            }

            /// The constraint with the given key; raises `KeyError` if absent.
            pub(crate) fn __getitem__(
                &self,
                py: Python<'_>,
                key: Py<$key>,
            ) -> PyResult<$constraint> {
                match self.0.get(key.bind(py).borrow().to_rust(py)) {
                    Some(constraint) => $constraint::from_rust(py, constraint),
                    None => Err(PyKeyError::new_err(
                        key.bind(py).as_any().repr()?.extract::<String>()?,
                    )),
                }
            }

            /// Remove the entry with the given key; raises `KeyError` if absent.
            pub(crate) fn __delitem__(&mut self, py: Python<'_>, key: Py<$key>) -> PyResult<()> {
                if self.0.remove(key.bind(py).borrow().to_rust(py)).is_some() {
                    Ok(())
                } else {
                    Err(PyKeyError::new_err(
                        key.bind(py).as_any().repr()?.extract::<String>()?,
                    ))
                }
            }

            pub(crate) fn __contains__(&self, py: Python<'_>, key: Py<$key>) -> bool {
                self.0.contains(key.bind(py).borrow().to_rust(py))
            }

            /// The ligand-symmetry constraints.
            pub(crate) fn ligand_symmetries(
                &self,
                py: Python<'_>,
            ) -> PyResult<Vec<LigandSymmetryForm>> {
                self.0
                    .ligand_symmetries()
                    .map(|ls| LigandSymmetryForm::from_rust(py, ls))
                    .collect()
            }

            /// The ligand-symmetry `invariant` value at `permutation` (undetermined if absent).
            pub(crate) fn ligand_symmetry(
                &self,
                permutation: OrientedLigandPermutation,
            ) -> BooleanForm {
                BooleanForm::from_rust(self.0.ligand_symmetry(permutation.to_rust()))
            }

            /// The topicity constraints.
            pub(crate) fn topicities(&self, py: Python<'_>) -> PyResult<Vec<TopicityForm>> {
                self.0
                    .topicities()
                    .map(|t| TopicityForm::from_rust(py, t))
                    .collect()
            }

            /// The topicity relation at ligand `pair` (undetermined if absent).
            pub(crate) fn topicity(&self, pair: StereoLigandPair) -> TopicityRelationForm {
                TopicityRelationForm::from_rust(self.0.topicity(pair.to_rust()))
            }

            /// The stereogenicity constraint (undetermined if absent).
            pub(crate) fn stereogenicity(&self) -> StereogenicityForm {
                StereogenicityForm::from_rust(self.0.stereogenicity())
            }
        }

        impl $constraints {
            pub(crate) fn to_rust(&self) -> &$rust_constraints {
                &self.0
            }

            #[allow(
                dead_code,
                reason = "Rust-to-Python conversion for standalone constraint values"
            )]

            pub(crate) fn from_rust(constraints: $rust_constraints) -> Self {
                $constraints(constraints)
            }
        }

        impl_py_lattice!(
            borrowed,
            $constraints,
            $rust_constraints,
            |_py: Python<'_>, value: $rust_constraints| -> PyResult<$constraints> {
                Ok($constraints(value))
            }
        );

        #[pyclass(module = "umol")]
        pub struct $key_iter {
            pub(crate) keys: IntoIter<Py<$key>>,
        }

        #[pymethods]
        impl $key_iter {
            pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
                slf
            }

            pub(crate) fn __next__(&mut self) -> Option<Py<$key>> {
                self.keys.next()
            }
        }

        #[pyclass(module = "umol")]
        pub struct $iter {
            pub(crate) entries: IntoIter<Py<$constraint>>,
        }

        #[pymethods]
        impl $iter {
            pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
                slf
            }

            pub(crate) fn __next__(&mut self) -> Option<Py<$constraint>> {
                self.entries.next()
            }
        }

        #[pyclass(module = "umol")]
        pub struct $items_iter {
            pub(crate) items: IntoIter<(Py<$key>, Py<$constraint>)>,
        }

        #[pymethods]
        impl $items_iter {
            pub(crate) fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
                slf
            }

            pub(crate) fn __next__(&mut self) -> Option<(Py<$key>, Py<$constraint>)> {
                self.items.next()
            }
        }

        /// Owner of the constraints exposed by the stereo constraint view.
        pub(crate) enum $storage {
            Update(Py<$entity_update>),
            Molecule {
                owner: Py<Molecule>,
                counter: u64,
                id: $rust_id,
            },
            Value(Py<$value>),
        }

        /// A view of one stereo entity's constraints, retaining its molecule, form,
        /// or Update owner. Reads borrow the stored constraints; mutations write
        /// through when the owner is mutable. Whole-molecule mutation invalidates
        /// molecule-backed views.
        /// Semantic readings return independent normal values; None is bottom.
        /// Kindless assertions are vacuous; raw access and mutation retain their payload.
        /// Derivation, evidence, and comparisons require molecule context. Kinded derivation
        /// also requires attached symmetry data; kindless keyed readings remain vacuous.
        /// Views obtained from an Update are read-only; writes raise TypeError.
        #[pyclass(module = "umol")]
        pub struct $view {
            pub(crate) storage: $storage,
            pub(crate) symmetry: Option<Py<GraphSymmetry>>,
        }

        impl $view {
            fn read_view<R>(
                &self,
                py: Python<'_>,
                keys: impl IntoIterator<Item = $rust_key>,
                f: impl FnOnce($rust_view<'_>, bool) -> PyResult<R>,
            ) -> PyResult<R> {
                let $storage::Molecule { owner, counter, id } = &self.storage else {
                    return Err(PyValueError::new_err(concat!(
                        stringify!($view),
                        " requires molecule context"
                    )));
                };
                let molecule = owner.try_borrow(py)?;
                molecule.check_access(*counter, stringify!($view))?;
                let entity = molecule
                    .to_rust()
                    .$namespace()
                    .get(*id)
                    .ok_or_else(|| PyIndexError::new_err($id_error))?;
                let kinded = entity.attributes().configuration.kind().is_some();
                if kinded {
                    for key in keys {
                        if let $rust_key::Topicity(pair) = key {
                            if pair.first().0 as usize >= entity.ligand_count()
                                || pair.second().0 as usize >= entity.ligand_count()
                            {
                                return Err(PyIndexError::new_err(
                                    "stereo ligand position out of range",
                                ));
                            }
                        }
                    }
                }
                let view = entity.constraints();
                if let Some(symmetry) = &self.symmetry {
                    let symmetry = symmetry.try_borrow(py)?;
                    f(view.with_symmetry(symmetry.to_rust()), kinded)
                } else {
                    f(view, kinded)
                }
            }

            /// Borrow the backing entity's constraints and read through `f` — no clone.
            pub(crate) fn read<R>(
                &self,
                py: Python<'_>,
                f: impl FnOnce(&$rust_constraints) -> PyResult<R>,
            ) -> PyResult<R> {
                self.read_with_kind(py, |_, constraints| f(constraints))
            }

            fn read_with_kind<R>(
                &self,
                py: Python<'_>,
                f: impl FnOnce(Option<GraphIrStereoKind>, &$rust_constraints) -> PyResult<R>,
            ) -> PyResult<R> {
                match &self.storage {
                    $storage::Update(owner) => {
                        let owner = owner.try_borrow(py)?;
                        let update = owner.to_rust();
                        let kind = match update.configuration {
                            GraphIrStereoConfigurationUpdate::Kinded { kind, .. } => Some(kind),
                            _ => None,
                        };
                        f(kind, &update.constraints)
                    }
                    $storage::Molecule { owner, counter, id } => {
                        let molecule = owner.try_borrow(py)?;
                        molecule.check_access(*counter, stringify!($view))?;
                        let view = molecule
                            .to_rust()
                            .$namespace()
                            .get(*id)
                            .ok_or_else(|| PyIndexError::new_err($id_error))?;
                        f(
                            view.attributes().configuration.kind(),
                            &view.attributes().constraints,
                        )
                    }
                    $storage::Value(entity) => {
                        let entity = entity.bind(py).borrow();
                        f(
                            entity.to_rust().configuration.kind(),
                            &entity.to_rust().constraints,
                        )
                    }
                }
            }
        }

        #[pymethods]
        impl $view {
            /// Attach borrowed symmetry data to a new molecule-backed constraints accessor.
            /// The source is unchanged; the data/molecule relationship is not validated.
            fn with_symmetry(&self, py: Python<'_>, symmetry: Py<GraphSymmetry>) -> PyResult<Self> {
                let $storage::Molecule { owner, counter, id } = &self.storage else {
                    return Err(PyValueError::new_err(concat!(
                        stringify!($view),
                        " requires molecule context"
                    )));
                };
                owner
                    .try_borrow(py)?
                    .check_access(*counter, stringify!($view))?;
                Ok(Self {
                    storage: $storage::Molecule {
                        owner: owner.clone_ref(py),
                        counter: *counter,
                        id: *id,
                    },
                    symmetry: Some(symmetry),
                })
            }

            /// Read the normalized own assertion; absence is top and None is bottom.
            /// Stored constraints are vacuous when the owning entity has no stereo kind.
            fn asserted(&self, py: Python<'_>, key: &$key) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.read_with_kind(py, |kind, constraints| {
                    let value = if kind.is_none() {
                        Some($rust_constraint::undetermined(key))
                    } else {
                        constraints.asserted(key)
                    };
                    value
                        .map(|value| $constraint::from_rust(py, &value))
                        .transpose()
                })
            }

            /// Read the own assertion; stereo has no closure negative, so this agrees with asserted.
            fn asserted_complete(
                &self,
                py: Python<'_>,
                key: &$key,
            ) -> PyResult<Option<$constraint>> {
                self.asserted(py, key)
            }

            /// Read the derived stereo value as a literal form; kindless records are vacuous.
            /// Raises ValueError when required molecule or symmetry context is absent.
            fn derived(&self, py: Python<'_>, key: &$key) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.read_view(py, [key], |view, kinded| {
                    if kinded && self.symmetry.is_none() {
                        return Err(PyValueError::new_err(concat!(
                            stringify!($view),
                            " requires symmetry context; use with_symmetry"
                        )));
                    }
                    view.derived(key)
                        .map(|value| $constraint::from_rust(py, &value))
                        .transpose()
                })
            }

            /// Read derived with closure; stereo completion agrees with derived.
            /// Raises ValueError when required molecule or symmetry context is absent.
            fn derived_complete(
                &self,
                py: Python<'_>,
                key: &$key,
            ) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.read_view(py, [key], |view, kinded| {
                    if kinded && self.symmetry.is_none() {
                        return Err(PyValueError::new_err(concat!(
                            stringify!($view),
                            " requires symmetry context; use with_symmetry"
                        )));
                    }
                    view.derived_complete(key)
                        .map(|value| $constraint::from_rust(py, &value))
                        .transpose()
                })
            }

            /// Meet the own assertion with derived and additional evidence; None is bottom.
            /// Raises ValueError when required molecule or symmetry context is absent.
            fn evidenced(&self, py: Python<'_>, key: &$key) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.read_view(py, [key], |view, kinded| {
                    if kinded && self.symmetry.is_none() && view.asserted(key).is_some() {
                        return Err(PyValueError::new_err(concat!(
                            stringify!($view),
                            " requires symmetry context; use with_symmetry"
                        )));
                    }
                    view.evidenced(key)
                        .map(|value| $constraint::from_rust(py, &value))
                        .transpose()
                })
            }

            /// Read combined evidence with relation closure; None remains bottom.
            /// Raises ValueError when required molecule or symmetry context is absent.
            fn evidenced_complete(
                &self,
                py: Python<'_>,
                key: &$key,
            ) -> PyResult<Option<$constraint>> {
                let key = key.to_rust(py);
                self.read_view(py, [key], |view, kinded| {
                    if kinded && self.symmetry.is_none() && view.asserted(key).is_some() {
                        return Err(PyValueError::new_err(concat!(
                            stringify!($view),
                            " requires symmetry context; use with_symmetry"
                        )));
                    }
                    view.evidenced_complete(key)
                        .map(|value| $constraint::from_rust(py, &value))
                        .transpose()
                })
            }

            /// Whether complete evidence satisfies every pattern entry.
            /// Requires molecule context. Empty patterns succeed without symmetry data.
            fn satisfies(&self, py: Python<'_>, pattern: &$constraints) -> PyResult<bool> {
                self.read_view(
                    py,
                    pattern.0.iter().map(|entry| entry.key()),
                    |view, kinded| {
                        if kinded
                            && self.symmetry.is_none()
                            && pattern
                                .0
                                .iter()
                                .next()
                                .is_some_and(|entry| view.asserted(entry.key()).is_some())
                        {
                            return Err(PyValueError::new_err(concat!(
                                stringify!($view),
                                " requires symmetry context; use with_symmetry"
                            )));
                        }
                        Ok(view.satisfies(&pattern.0))
                    },
                )
            }

            /// Whether open evidence is compatible with every entry of other.
            /// Requires molecule context. Empty patterns succeed without symmetry data.
            fn is_compatible(&self, py: Python<'_>, other: &$constraints) -> PyResult<bool> {
                self.read_view(
                    py,
                    other.0.iter().map(|entry| entry.key()),
                    |view, kinded| {
                        if kinded
                            && self.symmetry.is_none()
                            && other
                                .0
                                .iter()
                                .next()
                                .is_some_and(|entry| view.asserted(entry.key()).is_some())
                        {
                            return Err(PyValueError::new_err(concat!(
                                stringify!($view),
                                " requires symmetry context; use with_symmetry"
                            )));
                        }
                        Ok(view.is_compatible(&other.0))
                    },
                )
            }

            pub(crate) fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
                let count = self.read(py, |cs| Ok(cs.len()))?;
                Ok(format!("{}({count} entries)", stringify!($view)))
            }

            /// Insert `c` on the entity in place, replacing any existing entry of the same key
            /// (last-wins).
            pub(crate) fn set(&self, py: Python<'_>, c: Py<$constraint>) -> PyResult<()> {
                let constraint = c.bind(py).borrow().to_rust(py);
                match &self.storage {
                    $storage::Update(_) => {
                        return Err(PyTypeError::new_err(concat!(
                            stringify!($entity_update),
                            " constraints are read-only"
                        )))
                    }
                    $storage::Molecule { owner, counter, id } => {
                        let mut molecule = owner.try_borrow_mut(py)?;
                        molecule.check_access(*counter, stringify!($view))?;
                        if !molecule.to_rust().$namespace().contains(*id) {
                            return Err(PyIndexError::new_err($id_error));
                        }
                        let mut view = molecule.to_rust_mut().$entity_mut(*id);
                        let cs = &mut view.attributes_mut().constraints;
                        cs.set(constraint);
                        Ok(())
                    }
                    $storage::Value(value) => {
                        let mut value = value.try_borrow_mut(py)?;
                        let cs = &mut value.to_rust_mut()?.constraints;
                        cs.set(constraint);
                        Ok(())
                    }
                }
            }

            /// Remove the entry with the given key, returning it if present (dict `pop`).
            pub(crate) fn pop(
                &self,
                py: Python<'_>,
                key: Py<$key>,
            ) -> PyResult<Option<$constraint>> {
                let rust_key = key.bind(py).borrow().to_rust(py);
                let removed = match &self.storage {
                    $storage::Update(_) => {
                        return Err(PyTypeError::new_err(concat!(
                            stringify!($entity_update),
                            " constraints are read-only"
                        )))
                    }
                    $storage::Molecule { owner, counter, id } => {
                        let mut molecule = owner.try_borrow_mut(py)?;
                        molecule.check_access(*counter, stringify!($view))?;
                        if !molecule.to_rust().$namespace().contains(*id) {
                            return Err(PyIndexError::new_err($id_error));
                        }
                        let mut view = molecule.to_rust_mut().$entity_mut(*id);
                        let cs = &mut view.attributes_mut().constraints;
                        cs.remove(rust_key)
                    }
                    $storage::Value(value) => {
                        let mut value = value.try_borrow_mut(py)?;
                        let cs = &mut value.to_rust_mut()?.constraints;
                        cs.remove(rust_key)
                    }
                };
                removed.map(|c| $constraint::from_rust(py, &c)).transpose()
            }

            /// Remove the entry with the given key; raises `KeyError` if absent.
            pub(crate) fn __delitem__(&self, py: Python<'_>, key: Py<$key>) -> PyResult<()> {
                let rust_key = key.bind(py).borrow().to_rust(py);
                let removed = match &self.storage {
                    $storage::Update(_) => {
                        return Err(PyTypeError::new_err(concat!(
                            stringify!($entity_update),
                            " constraints are read-only"
                        )))
                    }
                    $storage::Molecule { owner, counter, id } => {
                        let mut molecule = owner.try_borrow_mut(py)?;
                        molecule.check_access(*counter, stringify!($view))?;
                        if !molecule.to_rust().$namespace().contains(*id) {
                            return Err(PyIndexError::new_err($id_error));
                        }
                        let mut view = molecule.to_rust_mut().$entity_mut(*id);
                        let cs = &mut view.attributes_mut().constraints;
                        cs.remove(rust_key)
                    }
                    $storage::Value(value) => {
                        let mut value = value.try_borrow_mut(py)?;
                        let cs = &mut value.to_rust_mut()?.constraints;
                        cs.remove(rust_key)
                    }
                };
                if removed.is_some() {
                    Ok(())
                } else {
                    Err(PyKeyError::new_err(
                        key.bind(py).as_any().repr()?.extract::<String>()?,
                    ))
                }
            }

            /// Overlay `other` onto the entity's constraints in place — another container, a
            /// live view, or an iterable of constraints (last-wins per key; undetermined
            /// entries remove). Resolves `other` before the write borrow (self-alias safe).
            pub(crate) fn update(&self, py: Python<'_>, other: $update) -> PyResult<()> {
                let resolved = other.resolve(py)?;
                match &self.storage {
                    $storage::Update(_) => {
                        return Err(PyTypeError::new_err(concat!(
                            stringify!($entity_update),
                            " constraints are read-only"
                        )))
                    }
                    $storage::Molecule { owner, counter, id } => {
                        let mut molecule = owner.try_borrow_mut(py)?;
                        molecule.check_access(*counter, stringify!($view))?;
                        if !molecule.to_rust().$namespace().contains(*id) {
                            return Err(PyIndexError::new_err($id_error));
                        }
                        let mut view = molecule.to_rust_mut().$entity_mut(*id);
                        let cs = &mut view.attributes_mut().constraints;
                        resolved.apply(cs);
                        Ok(())
                    }
                    $storage::Value(value) => {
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
            pub(crate) fn __iter__(&self, py: Python<'_>) -> PyResult<$key_iter> {
                self.keys(py)
            }

            /// The constraint keys, in canonical order.
            pub(crate) fn keys(&self, py: Python<'_>) -> PyResult<$key_iter> {
                let keys = self.read(py, |cs| {
                    cs.iter()
                        .map(|c| into_py_variant(py, $key::from_rust(py, &c.key())?))
                        .collect::<PyResult<Vec<_>>>()
                })?;
                Ok($key_iter {
                    keys: keys.into_iter(),
                })
            }

            /// The constraints, in canonical order.
            pub(crate) fn values(&self, py: Python<'_>) -> PyResult<$iter> {
                let entries = self.read(py, |cs| {
                    cs.iter()
                        .map(|c| into_py_variant(py, $constraint::from_rust(py, c)?))
                        .collect::<PyResult<Vec<_>>>()
                })?;
                Ok($iter {
                    entries: entries.into_iter(),
                })
            }

            /// The `(key, constraint)` pairs, in canonical order.
            pub(crate) fn items(&self, py: Python<'_>) -> PyResult<$items_iter> {
                let items = self.read(py, |cs| {
                    cs.iter()
                        .map(|c| {
                            Ok((
                                into_py_variant(py, $key::from_rust(py, &c.key())?)?,
                                into_py_variant(py, $constraint::from_rust(py, c)?)?,
                            ))
                        })
                        .collect::<PyResult<Vec<_>>>()
                })?;
                Ok($items_iter {
                    items: items.into_iter(),
                })
            }

            /// The constraint with the given key, or `default` (`None`) if absent.
            #[pyo3(signature = (key, default=None))]
            pub(crate) fn get(
                &self,
                py: Python<'_>,
                key: Py<$key>,
                default: Option<Py<PyAny>>,
            ) -> PyResult<Py<PyAny>> {
                let rust_key = key.bind(py).borrow().to_rust(py);
                let found = self.read(py, |cs| {
                    cs.get(rust_key)
                        .map(|constraint| $constraint::from_rust(py, constraint))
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
                key: Py<$key>,
            ) -> PyResult<$constraint> {
                let rust_key = key.bind(py).borrow().to_rust(py);
                let found = self.read(py, |cs| {
                    cs.get(rust_key)
                        .map(|constraint| $constraint::from_rust(py, constraint))
                        .transpose()
                })?;
                match found {
                    Some(constraint) => Ok(constraint),
                    None => Err(PyKeyError::new_err(
                        key.bind(py).as_any().repr()?.extract::<String>()?,
                    )),
                }
            }

            pub(crate) fn __contains__(&self, py: Python<'_>, key: Py<$key>) -> PyResult<bool> {
                let rust_key = key.bind(py).borrow().to_rust(py);
                self.read(py, |cs| Ok(cs.contains(rust_key)))
            }

            /// The ligand-symmetry constraints.
            pub(crate) fn ligand_symmetries(
                &self,
                py: Python<'_>,
            ) -> PyResult<Vec<LigandSymmetryForm>> {
                self.read(py, |cs| {
                    cs.ligand_symmetries()
                        .map(|ls| LigandSymmetryForm::from_rust(py, ls))
                        .collect()
                })
            }

            /// The ligand-symmetry `invariant` value at `permutation` (undetermined if absent).
            pub(crate) fn ligand_symmetry(
                &self,
                py: Python<'_>,
                permutation: OrientedLigandPermutation,
            ) -> PyResult<BooleanForm> {
                self.read(py, |cs| {
                    Ok(BooleanForm::from_rust(
                        cs.ligand_symmetry(permutation.to_rust()),
                    ))
                })
            }

            /// The topicity constraints.
            pub(crate) fn topicities(&self, py: Python<'_>) -> PyResult<Vec<TopicityForm>> {
                self.read(py, |cs| {
                    cs.topicities()
                        .map(|t| TopicityForm::from_rust(py, t))
                        .collect()
                })
            }

            /// The topicity relation at ligand `pair` (undetermined if absent).
            pub(crate) fn topicity(
                &self,
                py: Python<'_>,
                pair: StereoLigandPair,
            ) -> PyResult<TopicityRelationForm> {
                self.read(py, |cs| {
                    Ok(TopicityRelationForm::from_rust(cs.topicity(pair.to_rust())))
                })
            }

            /// The stereogenicity constraint (undetermined if absent).
            pub(crate) fn stereogenicity(&self, py: Python<'_>) -> PyResult<StereogenicityForm> {
                self.read(py, |cs| {
                    Ok(StereogenicityForm::from_rust(cs.stereogenicity()))
                })
            }
        }
    };
}

stereo_constraints! {
    StereoAtomConstraintKey, StereoAtomConstraintForm, StereoAtomConstraintsForm,
    StereoAtomConstraintsUpdate, ResolvedStereoAtomConstraintsUpdate, StereoAtomConstraintsLike,
    StereoAtomConstraintKeyIter, StereoAtomConstraintIter, StereoAtomConstraintItemsIter,
    GraphIrStereoAtomConstraintKey, GraphIrStereoAtomConstraintForm, GraphIrStereoAtomConstraintsForm,
    StereoAtomForm, StereoAtomUpdate, StereoAtomConstraintsView, StereoAtomConstraintsStorage, GraphIrStereoAtomConstraintsView,
    GraphIrStereoAtomId, stereo_atoms, stereo_atom_mut, "stereo atom id out of range",
}

stereo_constraints! {
    StereoBondConstraintKey, StereoBondConstraintForm, StereoBondConstraintsForm,
    StereoBondConstraintsUpdate, ResolvedStereoBondConstraintsUpdate, StereoBondConstraintsLike,
    StereoBondConstraintKeyIter, StereoBondConstraintIter, StereoBondConstraintItemsIter,
    GraphIrStereoBondConstraintKey, GraphIrStereoBondConstraintForm, GraphIrStereoBondConstraintsForm,
    StereoBondForm, StereoBondUpdate, StereoBondConstraintsView, StereoBondConstraintsStorage, GraphIrStereoBondConstraintsView,
    GraphIrStereoBondId, stereo_bonds, stereo_bond_mut, "stereo bond id out of range",
}
