//! Constraint reading of an entity, reached by accessor chaining:
//! `molecule.atom(id).constraints()`, `molecule.bond(id).constraints()`.
//!
//! Typed getters and iterators borrow raw storage. The six keyed readers return
//! normalized owned forms: `None` is bottom, and `Some(undetermined(key))` is
//! top, including absent evidence. These are the same result semantics as meet.
//! `asserted` reads own assertions; `derived` projects present relations or
//! computes stereo readings with attached graph-symmetry data.
//! `evidenced` meets those readings and applicable incident-bond evidence.
//! `asserted_complete` closes top own assertions for overlay keys;
//! `derived_complete` closes absent overlays. `evidenced_complete` applies
//! relation closure only when the combined evidence is top.
//! Stereo projections transport the stored configuration to neighbor order,
//! with virtual ligands last, within each endpoint block for cis-trans.
//! A configuration that cannot be transported yields bottom; model-dependent
//! realizability remains a separate check.
//!
//! # Semantic properties
//!
//! Readings do not mutate storage. Normalizing a molecule successfully preserves
//! own assertions and non-symmetry projections in the same ring context.
//! Symmetry-derived stereo keys read the supplied forms directly; their values
//! need not be invariant under molecule normalization. Evidence is the meet of
//! the own assertion and derivation. Contradiction in a contributing source
//! yields bottom; unrelated fields do not participate in the reading.
//! Successful participant reframing preserves the atom and bond stereo readings.

use std::ops::ControlFlow;
use std::slice::Iter;

use super::super::boolean::{BooleanForm, BooleanValue};
use super::super::components::ConnectedComponents;
use super::super::constraint::{
    read_atom_assertion, AromaticSystemConstraintForm, AromaticSystemConstraintKey,
    AromaticSystemConstraintsForm, AromaticValenceForm, AtomConstraintForm, AtomConstraintKey,
    AtomConstraintsForm, BondConstraintForm, BondConstraintKey, BondConstraintsForm, Constraint,
    DativeBondConstraintForm, DativeBondConstraintKey, DativeBondConstraintsForm,
    LigandSymmetryForm, MoleculeConstraint, MulticenterBondConstraintForm,
    MulticenterBondConstraintKey, MulticenterBondConstraintsForm, MulticenterValenceForm,
    NoncovalentBondConstraintForm, NoncovalentBondConstraintKey, NoncovalentBondConstraintsForm,
    OrientedLigandPermutation, RingMembershipForm, StereoAtomConstraintForm,
    StereoAtomConstraintKey, StereoAtomConstraintsForm, StereoBondConstraintForm,
    StereoBondConstraintKey, StereoBondConstraintsForm, StereoLigandPair, StereogenicityForm,
    TopicityForm, TopicityRelationForm,
};
use super::super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::super::molecule::{GraphSymmetry, Molecule};
use super::super::num::NumForm;
use super::super::ring::RingSet;
use super::super::stereo::{CisTransStereoForm, TetrahedralStereoForm};
use super::super::traits::Lattice;
use super::aromatic::{aromatic_system_asserted_constraints, aromatic_system_derived_constraint};
use super::atom::{atom_asserted_constraints, atom_derived_constraint};
use super::bond::{bond_asserted_constraints, bond_derived_constraint};
use super::dative::{dative_bond_asserted_constraints, dative_bond_derived_constraint};
use super::multicenter::{
    multicenter_bond_asserted_constraints, multicenter_bond_derived_constraint,
};
use super::noncovalent::{
    noncovalent_bond_asserted_constraints, noncovalent_bond_derived_constraint,
};
use super::stereo::{
    stereo_atom_asserted_constraints, stereo_atom_derived_constraint,
    stereo_bond_asserted_constraints, stereo_bond_derived_constraint,
};

mod path;

/// Constraint reading of a molecule: stored molecule-scope
/// [`Constraints`](crate::ir::constraint::Constraints) under the container's
/// read API, and derived 3-valued readings of [`MoleculeConstraint`] predicates
/// against molecule topology and attributes.
///
/// Construct via [`Molecule::constraints`]. Attach ring context with
/// [`Self::with_rings`] when reading path constraints containing `#R`
/// ([`PathExpr::has_ring_constraints`](crate::ir::constraint::PathExpr::has_ring_constraints)).
/// Attach precomputed [`ConnectedComponents`] with [`Self::with_components`] to
/// accelerate reachability and disconnected short-circuiting to `O(1)`;
/// omitting components falls back to single-pair traversal.
///
/// Derived path readings use [`umol_graph_core::ShortestPathAlgorithm::Bfs`]
/// for unconstrained distance checks and
/// [`umol_graph_core::PathEnumerationAlgorithm::Dfs`] for general simple-path
/// search.
///
/// # Semantic properties
///
/// - Paths are simple paths (no repeated vertices) over localized bonds only;
///   overlays do not carry paths.
/// - For `Path` with `start == end`, the only simple path is the trivial 0-edge
///   path.
/// - Attaching a matching [`ConnectedComponents`] preserves every reading.
///   Mismatched components do not panic but have no specified semantic result.
#[derive(Clone, Copy, Debug)]
pub struct MoleculeConstraintsView<'a> {
    molecule: &'a Molecule,
    rings: Option<&'a RingSet>,
    components: Option<&'a ConnectedComponents>,
}

impl<'a> MoleculeConstraintsView<'a> {
    pub(crate) fn new(molecule: &'a Molecule) -> Self {
        Self {
            molecule,
            rings: None,
            components: None,
        }
    }

    /// Attach ring context required for `#R` predicates in path constraints.
    pub fn with_rings(mut self, rings: &'a RingSet) -> Self {
        self.rings = Some(rings);
        self
    }

    /// Attach precomputed localized-bond connected components for `O(1)`
    /// reachability and disconnected short-circuiting.
    pub fn with_components(mut self, components: &'a ConnectedComponents) -> Self {
        self.components = Some(components);
        self
    }

    /// Derive the 3-valued truth of `constraint` from molecule structure and
    /// open (`evidenced`) bond readings.
    ///
    /// Currently supports [`MoleculeConstraint::Path`].
    ///
    /// # Panics
    ///
    /// Panics if `constraint` is not yet supported, if `start` or `end` is not
    /// an atom in this molecule, or if `expr.has_ring_constraints()` is `true` and
    /// [`Self::with_rings`] was not called.
    pub fn derived(&self, constraint: &MoleculeConstraint) -> BooleanValue {
        self.derived_with_closure(constraint, false)
    }

    /// Derive the 3-valued truth of `constraint` from molecule structure and
    /// closed (`evidenced_complete`) bond readings.
    ///
    /// Currently supports [`MoleculeConstraint::Path`].
    ///
    /// # Panics
    ///
    /// Panics if `constraint` is not yet supported, if `start` or `end` is not
    /// an atom in this molecule, or if `expr.has_ring_constraints()` is `true` and
    /// [`Self::with_rings`] was not called.
    pub fn derived_complete(&self, constraint: &MoleculeConstraint) -> BooleanValue {
        self.derived_with_closure(constraint, true)
    }

    /// Whether this molecule's closed structure definitely satisfies `constraint`.
    ///
    /// Currently supports [`MoleculeConstraint::Path`].
    ///
    /// # Panics
    ///
    /// Panics if `constraint` is not yet supported, if `start` or `end` is not
    /// an atom in this molecule, or if `expr.has_ring_constraints()` is `true` and
    /// [`Self::with_rings`] was not called.
    ///
    /// # Semantic properties
    ///
    /// For every supported `constraint` with valid context,
    /// `self.satisfies(constraint) == (self.derived_complete(constraint) == BooleanValue::True)`.
    pub fn satisfies(&self, constraint: &MoleculeConstraint) -> bool {
        self.derived_complete(constraint) == BooleanValue::True
    }

    fn derived_with_closure(
        &self,
        constraint: &MoleculeConstraint,
        complete: bool,
    ) -> BooleanValue {
        match constraint {
            MoleculeConstraint::Path { start, end, expr } => {
                self.derived_path(*start, *end, expr, complete)
            }
            other => {
                unimplemented!("MoleculeConstraintsView::derived does not yet support {other:?}")
            }
        }
    }

    // The stored container's read API, inherited with its meanings intact.

    pub fn is_empty(&self) -> bool {
        self.molecule.raw_constraints().is_empty()
    }

    pub fn len(&self) -> usize {
        self.molecule.raw_constraints().len()
    }

    pub fn as_slice(&self) -> &'a [Constraint] {
        self.molecule.raw_constraints().as_slice()
    }

    pub fn iter(&self) -> Iter<'a, Constraint> {
        self.molecule.raw_constraints().iter()
    }

    /// Whether any stored molecule-scope constraint carries a ring constraint (`#x`, `#y`, `#R`).
    pub fn has_ring_constraints(&self) -> bool {
        self.molecule.raw_constraints().has_ring_constraints()
    }

    /// Visit every non-combinator leaf across all stored molecule-scope constraints in order.
    pub fn visit_leaves<B>(
        &self,
        visitor: impl FnMut(&Constraint) -> ControlFlow<B>,
    ) -> ControlFlow<B> {
        self.molecule.raw_constraints().visit_leaves(visitor)
    }

    /// Whether any non-combinator leaf across all stored molecule-scope constraints satisfies `predicate`.
    pub fn any_leaf(&self, predicate: impl FnMut(&Constraint) -> bool) -> bool {
        self.molecule.raw_constraints().any_leaf(predicate)
    }
}

// Both inputs are normal readings at the same key.
fn meet_readings<F: Lattice>(left: F, right: F) -> Option<F> {
    if left.is_undetermined() {
        Some(right)
    } else if right.is_undetermined() || left == right {
        Some(left)
    } else {
        left.meet(&right)
    }
}

/// Constraint reading of one atom: the asserted side under the container's
/// read API, and both sides under the keyed accessors.
#[derive(Clone, Copy, Debug)]
pub struct AtomConstraintsView<'a> {
    molecule: &'a Molecule,
    atom: AtomId,
    rings: Option<&'a RingSet>,
}

impl<'a> AtomConstraintsView<'a> {
    pub(crate) fn new(molecule: &'a Molecule, atom: AtomId) -> Self {
        Self {
            molecule,
            atom,
            rings: None,
        }
    }

    /// Attach ring context for the ring keys (`#R`, `#x`, `#y`).
    pub fn with_rings(mut self, rings: &'a RingSet) -> Self {
        self.rings = Some(rings);
        self
    }

    /// The normalized own assertion: absence is top; contradiction is `None`.
    pub fn asserted(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        atom_asserted_constraints(self.molecule, self.atom).asserted(key)
    }

    /// Close top own assertions to the definite negative for overlay keys.
    /// Topology keys retain top. Bottom remains bottom. Incident bond assertions
    /// enter [`Self::evidenced`], not this reading.
    pub fn asserted_complete(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        atom_asserted_constraints(self.molecule, self.atom).asserted_complete(key)
    }

    /// The derived side of `key`, obtained by projection from present
    /// relations only; vacuous on absence.
    ///
    /// # Panics
    ///
    /// A ring key without ring context ([`Self::with_rings`]) is a caller
    /// error — the caller scanning keys decides whether to build the ring
    /// set.
    pub fn derived(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        atom_derived_constraint(self.molecule, self.atom, self.rings, key, false)
    }

    /// The derived side of `key` under the closure: absence of a
    /// resolution-written overlay yields its definite negative. Positive
    /// incidence and the topology keys agree with [`Self::derived`].
    ///
    /// # Panics
    ///
    /// A ring key without ring context ([`Self::with_rings`]) is a caller
    /// error — the caller scanning keys decides whether to build the ring
    /// set.
    pub fn derived_complete(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        atom_derived_constraint(self.molecule, self.atom, self.rings, key, true)
    }

    /// Meet of the own assertion, relation projection, and applicable bond evidence.
    /// None denotes bottom; absent evidence is the key's undetermined form.
    pub fn evidenced(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        self.read_evidence(key, false)
    }

    /// Evidence with relation closure applied only when the evidence is top.
    pub fn evidenced_complete(&self, key: AtomConstraintKey) -> Option<AtomConstraintForm> {
        self.read_evidence(key, true)
    }

    fn read_evidence(&self, key: AtomConstraintKey, complete: bool) -> Option<AtomConstraintForm> {
        let assertion = atom_asserted_constraints(self.molecule, self.atom).get(key);
        if key != AtomConstraintKey::AromaticValence
            && assertion.is_none_or(Lattice::is_undetermined)
        {
            return atom_derived_constraint(self.molecule, self.atom, self.rings, key, complete);
        }
        let mut value = match assertion {
            Some(value) => read_atom_assertion(value)?,
            None => AtomConstraintForm::undetermined(key),
        };
        if key == AtomConstraintKey::AromaticValence
            && !matches!(
                value,
                AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(_))
            )
            && self
                .molecule
                .neighbors(self.atom)
                .any(|n| matches!(n.bond().constraints().aromatic(), BooleanForm::Lit(true)))
        {
            value = meet_readings(
                value,
                AtomConstraintForm::aromatic_valence(AromaticValenceForm::Aromatic(
                    NumForm::Undetermined,
                )),
            )?;
        }
        let derived = atom_derived_constraint(
            self.molecule,
            self.atom,
            self.rings,
            key,
            complete && value.is_undetermined(),
        )?;
        meet_readings(value, derived)
    }

    /// Whether this atom's constraint reading satisfies `pattern`: every
    /// pattern entry is refined by [`Self::evidenced_complete`] at its key —
    /// the query-against-host
    /// reading. An internally conflicted key (the sides meet to `⊥`)
    /// satisfies nothing. Evaluation is driven by the pattern's keys; an
    /// empty pattern is satisfied.
    ///
    /// # Panics
    ///
    /// A ring key in `pattern` without ring context ([`Self::with_rings`]) is
    /// a caller error.
    pub fn satisfies(&self, pattern: &AtomConstraintsForm) -> bool {
        pattern.iter().all(|entry| {
            self.evidenced_complete(entry.key())
                .is_some_and(|host| host.satisfies(entry))
        })
    }

    /// Whether `other` is compatible with this atom's constraint reading:
    /// for every key of `other`, a meet with [`Self::evidenced`] exists —
    /// the narrowing-admissibility reading.
    /// A key on which this atom carries nothing constrains nothing; an
    /// internally conflicted key (the sides meet to `⊥`) is compatible with
    /// nothing. Evaluation is driven by `other`'s keys; an empty `other` is
    /// compatible.
    ///
    /// # Panics
    ///
    /// A ring key in `other` without ring context ([`Self::with_rings`]) is a
    /// caller error.
    pub fn is_compatible(&self, other: &AtomConstraintsForm) -> bool {
        other.iter().all(|entry| {
            self.evidenced(entry.key())
                .is_some_and(|host| host.is_compatible(entry))
        })
    }

    // The stored container's read API, inherited with its meanings intact:
    // every accessor below reads the asserted side.

    pub fn valence(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).valence()
    }

    pub fn aromatic_valence(&self) -> &'a AromaticValenceForm {
        atom_asserted_constraints(self.molecule, self.atom).aromatic_valence()
    }

    pub fn multicenter_valence(&self) -> &'a MulticenterValenceForm {
        atom_asserted_constraints(self.molecule, self.atom).multicenter_valence()
    }

    pub fn tetrahedral_stereo(&self) -> &'a TetrahedralStereoForm {
        atom_asserted_constraints(self.molecule, self.atom).tetrahedral_stereo()
    }

    pub fn degree(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).degree()
    }

    pub fn total_degree(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).total_degree()
    }

    pub fn total_valence(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).total_valence()
    }

    pub fn ring_degree(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).ring_degree()
    }

    pub fn ring_valence(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).ring_valence()
    }

    pub fn total_hydrogens(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).total_hydrogens()
    }

    pub fn donated_pairs(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).donated_pairs()
    }

    pub fn accepted_pairs(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).accepted_pairs()
    }

    pub fn ring_memberships(&self) -> impl Iterator<Item = &'a RingMembershipForm> {
        atom_asserted_constraints(self.molecule, self.atom).ring_memberships()
    }

    pub fn ring_count(&self) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).ring_count()
    }

    pub fn ring_size_count(&self, s: u8) -> &'a NumForm {
        atom_asserted_constraints(self.molecule, self.atom).ring_size_count(s)
    }

    /// Whether this atom stores any ring constraint (`#x`, `#y`, `#R`, `#R(s)`).
    pub fn has_ring_constraints(&self) -> bool {
        atom_asserted_constraints(self.molecule, self.atom).has_ring_constraints()
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &'a AtomConstraintForm> {
        atom_asserted_constraints(self.molecule, self.atom).iter()
    }

    pub fn is_empty(&self) -> bool {
        atom_asserted_constraints(self.molecule, self.atom).is_empty()
    }

    pub fn len(&self) -> usize {
        atom_asserted_constraints(self.molecule, self.atom).len()
    }
}

/// Constraint reading of one bond: the asserted side under the container's
/// read API, and both sides under the keyed accessors.
#[derive(Clone, Copy, Debug)]
pub struct BondConstraintsView<'a> {
    molecule: &'a Molecule,
    bond: BondId,
    rings: Option<&'a RingSet>,
}

impl<'a> BondConstraintsView<'a> {
    pub(crate) fn new(molecule: &'a Molecule, bond: BondId) -> Self {
        Self {
            molecule,
            bond,
            rings: None,
        }
    }

    /// Attach ring context for the ring key (`#R`).
    pub fn with_rings(mut self, rings: &'a RingSet) -> Self {
        self.rings = Some(rings);
        self
    }

    /// The normalized own assertion: absence is top; contradiction is `None`.
    pub fn asserted(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        bond_asserted_constraints(self.molecule, self.bond).asserted(key)
    }

    /// Close top own assertions to the definite negative for overlay keys.
    /// Reads no relations; bottom remains bottom.
    pub fn asserted_complete(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        bond_asserted_constraints(self.molecule, self.bond).asserted_complete(key)
    }

    /// The derived side of `key`, obtained by projection from present
    /// relations only; vacuous on absence.
    ///
    /// # Panics
    ///
    /// A ring key without ring context ([`Self::with_rings`]) is a caller
    /// error — the caller scanning keys decides whether to build the ring
    /// set.
    pub fn derived(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        bond_derived_constraint(self.molecule, self.bond, self.rings, key, false)
    }

    /// The derived side of `key` under the closure: absence of a
    /// resolution-written overlay yields its definite negative. Positive
    /// incidence and the topology keys agree with [`Self::derived`].
    ///
    /// # Panics
    ///
    /// A ring key without ring context ([`Self::with_rings`]) is a caller
    /// error — the caller scanning keys decides whether to build the ring
    /// set.
    pub fn derived_complete(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        bond_derived_constraint(self.molecule, self.bond, self.rings, key, true)
    }

    /// Meet of the own assertion and relation projection.
    /// None denotes bottom; absent evidence is the key's undetermined form.
    pub fn evidenced(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        let value = meet_readings(self.asserted(key)?, self.derived(key)?)?;
        Some(value)
    }

    /// Evidence with relation closure applied only when the evidence is top.
    pub fn evidenced_complete(&self, key: BondConstraintKey) -> Option<BondConstraintForm> {
        let asserted = self.asserted(key)?;
        let derived = bond_derived_constraint(
            self.molecule,
            self.bond,
            self.rings,
            key,
            asserted.is_undetermined(),
        )?;
        meet_readings(asserted, derived)
    }

    /// Whether this bond's constraint reading satisfies `pattern`: every
    /// pattern entry is refined by [`Self::evidenced_complete`] at its key —
    /// the query-against-host
    /// reading. An internally conflicted key (the sides meet to `⊥`)
    /// satisfies nothing. Evaluation is driven by the pattern's keys; an
    /// empty pattern is satisfied.
    ///
    /// # Panics
    ///
    /// A ring key in `pattern` without ring context ([`Self::with_rings`]) is
    /// a caller error.
    pub fn satisfies(&self, pattern: &BondConstraintsForm) -> bool {
        pattern.iter().all(|entry| {
            self.evidenced_complete(entry.key())
                .is_some_and(|host| host.satisfies(entry))
        })
    }

    /// Whether `other` is compatible with this bond's constraint reading:
    /// for every key of `other`, a meet with [`Self::evidenced`] exists —
    /// the narrowing-admissibility reading.
    /// A key on which this bond carries nothing constrains nothing; an
    /// internally conflicted key (the sides meet to `⊥`) is compatible with
    /// nothing. Evaluation is driven by `other`'s keys; an empty `other` is
    /// compatible.
    ///
    /// # Panics
    ///
    /// A ring key in `other` without ring context ([`Self::with_rings`]) is a
    /// caller error.
    pub fn is_compatible(&self, other: &BondConstraintsForm) -> bool {
        other.iter().all(|entry| {
            self.evidenced(entry.key())
                .is_some_and(|host| host.is_compatible(entry))
        })
    }

    // The stored container's read API, inherited with its meanings intact:
    // every accessor below reads the asserted side.

    pub fn aromatic(&self) -> &'a BooleanForm {
        bond_asserted_constraints(self.molecule, self.bond).aromatic()
    }

    pub fn cis_trans_stereo(&self) -> &'a CisTransStereoForm {
        bond_asserted_constraints(self.molecule, self.bond).cis_trans_stereo()
    }

    pub fn ring_memberships(&self) -> impl Iterator<Item = &'a RingMembershipForm> {
        bond_asserted_constraints(self.molecule, self.bond).ring_memberships()
    }

    pub fn ring_count(&self) -> &'a NumForm {
        bond_asserted_constraints(self.molecule, self.bond).ring_count()
    }

    pub fn ring_size_count(&self, s: u8) -> &'a NumForm {
        bond_asserted_constraints(self.molecule, self.bond).ring_size_count(s)
    }

    /// Whether this bond stores any ring constraint (`#R`, `#R(s)`).
    pub fn has_ring_constraints(&self) -> bool {
        bond_asserted_constraints(self.molecule, self.bond).has_ring_constraints()
    }

    pub fn iter(&self) -> impl Iterator<Item = &'a BondConstraintForm> {
        bond_asserted_constraints(self.molecule, self.bond).iter()
    }

    pub fn is_empty(&self) -> bool {
        bond_asserted_constraints(self.molecule, self.bond).is_empty()
    }

    pub fn len(&self) -> usize {
        bond_asserted_constraints(self.molecule, self.bond).len()
    }
}

/// Generates the chained constraint view of an entity kind without ring context:
/// the keyed core and the comparisons; the container's positional read API
/// (`iter`/`is_empty`/`len`) is included, and kind-specific getters follow in
/// per-kind impl blocks.
macro_rules! constraints_view {
    (@asserted $view:ident, $key:ident, $method:ident, $form:ty, $stored:path) => {
        $stored($view.molecule, $view.id).$method($key)
    };
    (@asserted $view:ident, $key:ident, $method:ident, $form:ty, $stored:path, $entity:ident) => {{
        let attributes = $view.molecule.$entity($view.id).attributes();
        if attributes.configuration.kind().is_none() {
            Some(<$form>::undetermined($key))
        } else {
            attributes.constraints.$method($key)
        }
    }};
    ($view:ident, $entity:literal, $id:ty, $form:ty, $key:ty, $container:ty,
     $asserted:path, $derived:path $(, kind: $entity_view:ident, $symmetry:ident)?) => {
        #[doc = concat!("Constraint reading of one ", $entity, ": the asserted side under")]
        #[doc = "the container's read API, and both sides under the keyed accessors."]
        /// Keyed readings use the owning entity's semantics. Typed getters and iteration
        /// expose raw storage. A kindless stereo entity has vacuous own assertions.
        #[derive(Clone, Copy, Debug)]
        pub struct $view<'a> {
            molecule: &'a Molecule,
            id: $id,
            $($symmetry: Option<&'a GraphSymmetry>,)?
        }

        impl<'a> $view<'a> {
            pub(crate) fn new(molecule: &'a Molecule, id: $id) -> Self {
                Self { molecule, id, $($symmetry: None,)? }
            }

            $(
            /// Attach borrowed graph-symmetry data for the derived readings.
            ///
            /// The data must describe the unchanged molecule for meaningful results. That
            /// relationship is not validated; mismatched context has no specified result.
            pub fn with_symmetry(mut self, $symmetry: &'a GraphSymmetry) -> Self {
                self.$symmetry = Some($symmetry);
                self
            }
            )?

            /// The normalized own assertion: absence is top; contradiction is `None`.
            pub fn asserted(&self, key: $key) -> Option<$form> {
                constraints_view!(@asserted self, key, asserted, $form, $asserted $(, $entity_view)?)
            }

            /// Close the normalized own assertion under the container's closure rule.
            /// Reads no relations; bottom remains bottom.
            pub fn asserted_complete(&self, key: $key) -> Option<$form> {
                constraints_view!(@asserted self, key, asserted_complete, $form, $asserted $(, $entity_view)?)
            }

            /// The derived side of `key`, obtained from present relations or
            /// attached graph-symmetry data. A kindless stereo entity is vacuous;
            /// a kinded one returns the raw-input stereo reading as a literal form.
            ///
            /// # Panics
            ///
            /// Panics for a kinded stereo entity without attached symmetry data,
            /// or for a topicity key with an unavailable ligand position.
            pub fn derived(&self, key: $key) -> Option<$form> {
                $derived(self.molecule, self.id, $(self.$symmetry,)? key, false)
            }

            /// The derived side of `key` under the closure; agrees with
            /// [`Self::derived`] wherever no absence cell exists.
            /// The same context and position requirements apply as in [`Self::derived`].
            pub fn derived_complete(&self, key: $key) -> Option<$form> {
                $derived(self.molecule, self.id, $(self.$symmetry,)? key, true)
            }

            /// Meet of the own assertion and derivation; None is bottom.
            /// A bottom own assertion returns immediately. Otherwise, the context
            /// and position requirements of [`Self::derived`] apply.
            pub fn evidenced(&self, key: $key) -> Option<$form> {
                meet_readings(self.asserted(key)?, self.derived(key)?)
            }

            /// Evidence closed only where it is top; None remains bottom.
            /// A bottom own assertion returns immediately. Otherwise, the context
            /// and position requirements of [`Self::derived`] apply.
            pub fn evidenced_complete(&self, key: $key) -> Option<$form> {
                let asserted = self.asserted(key)?;
                let derived = $derived(self.molecule, self.id, $(self.$symmetry,)? key, asserted.is_undetermined())?;
                meet_readings(asserted, derived)
            }

            /// Whether this entity's constraint reading satisfies `pattern`:
            /// every pattern entry is refined by [`Self::evidenced_complete`]
            /// at its key. An internally conflicted key satisfies nothing; an
            /// empty pattern is satisfied. Evaluated keys have the context and
            /// position requirements of [`Self::derived`].
            pub fn satisfies(&self, pattern: &$container) -> bool {
                pattern.iter().all(|entry| {
                    self.evidenced_complete(entry.key())
                        .is_some_and(|host| host.satisfies(entry))
                })
            }

            /// Whether `other` is compatible with this entity's constraint
            /// reading: for every key of `other`, a meet with
            /// [`Self::evidenced`] exists. Top evidence at a key constrains
            /// nothing; an internally conflicted key is compatible with nothing;
            /// an empty `other` is compatible. Evaluated keys have the context
            /// and position requirements of [`Self::derived`].
            pub fn is_compatible(&self, other: &$container) -> bool {
                other.iter().all(|entry| {
                    self.evidenced(entry.key())
                        .is_some_and(|host| host.is_compatible(entry))
                })
            }

            pub fn iter(&self) -> std::slice::Iter<'a, $form> {
                $asserted(self.molecule, self.id).iter()
            }

            pub fn is_empty(&self) -> bool {
                $asserted(self.molecule, self.id).is_empty()
            }

            pub fn len(&self) -> usize {
                $asserted(self.molecule, self.id).len()
            }
        }
    };
}

constraints_view!(
    DativeBondConstraintsView,
    "dative bond",
    DativeBondId,
    DativeBondConstraintForm,
    DativeBondConstraintKey,
    DativeBondConstraintsForm,
    dative_bond_asserted_constraints,
    dative_bond_derived_constraint
);

constraints_view!(
    AromaticSystemConstraintsView,
    "aromatic system",
    AromaticSystemId,
    AromaticSystemConstraintForm,
    AromaticSystemConstraintKey,
    AromaticSystemConstraintsForm,
    aromatic_system_asserted_constraints,
    aromatic_system_derived_constraint
);

constraints_view!(
    MulticenterBondConstraintsView,
    "multicenter bond",
    MulticenterBondId,
    MulticenterBondConstraintForm,
    MulticenterBondConstraintKey,
    MulticenterBondConstraintsForm,
    multicenter_bond_asserted_constraints,
    multicenter_bond_derived_constraint
);

constraints_view!(
    NoncovalentBondConstraintsView,
    "noncovalent bond",
    NoncovalentBondId,
    NoncovalentBondConstraintForm,
    NoncovalentBondConstraintKey,
    NoncovalentBondConstraintsForm,
    noncovalent_bond_asserted_constraints,
    noncovalent_bond_derived_constraint
);

constraints_view!(
    StereoAtomConstraintsView,
    "stereo atom",
    StereoAtomId,
    StereoAtomConstraintForm,
    StereoAtomConstraintKey,
    StereoAtomConstraintsForm,
    stereo_atom_asserted_constraints,
    stereo_atom_derived_constraint,
    kind: stereo_atom, symmetry
);

constraints_view!(
    StereoBondConstraintsView,
    "stereo bond",
    StereoBondId,
    StereoBondConstraintForm,
    StereoBondConstraintKey,
    StereoBondConstraintsForm,
    stereo_bond_asserted_constraints,
    stereo_bond_derived_constraint,
    kind: stereo_bond, symmetry
);

// The stored containers' typed read API, inherited per entity kind with its
// meanings intact: every getter reads the asserted side.

impl<'a> DativeBondConstraintsView<'a> {
    pub fn aromatic(&self) -> &'a BooleanForm {
        dative_bond_asserted_constraints(self.molecule, self.id).aromatic()
    }

    pub fn ring_memberships(&self) -> impl Iterator<Item = &'a RingMembershipForm> {
        dative_bond_asserted_constraints(self.molecule, self.id).ring_memberships()
    }

    pub fn ring_count(&self) -> &'a NumForm {
        dative_bond_asserted_constraints(self.molecule, self.id).ring_count()
    }

    pub fn ring_size_count(&self, s: u8) -> &'a NumForm {
        dative_bond_asserted_constraints(self.molecule, self.id).ring_size_count(s)
    }

    /// Whether this dative bond stores any ring constraint (`#R`, `#R(s)`).
    pub fn has_ring_constraints(&self) -> bool {
        dative_bond_asserted_constraints(self.molecule, self.id).has_ring_constraints()
    }
}

impl<'a> AromaticSystemConstraintsView<'a> {
    pub fn electron_count(&self) -> &'a NumForm {
        aromatic_system_asserted_constraints(self.molecule, self.id).electron_count()
    }
}

impl<'a> MulticenterBondConstraintsView<'a> {
    pub fn electron_count(&self) -> &'a NumForm {
        multicenter_bond_asserted_constraints(self.molecule, self.id).electron_count()
    }
}

impl<'a> NoncovalentBondConstraintsView<'a> {
    pub fn intramolecular(&self) -> &'a BooleanForm {
        noncovalent_bond_asserted_constraints(self.molecule, self.id).intramolecular()
    }
}

impl<'a> StereoAtomConstraintsView<'a> {
    pub fn ligand_symmetries(&self) -> impl Iterator<Item = &'a LigandSymmetryForm> {
        stereo_atom_asserted_constraints(self.molecule, self.id).ligand_symmetries()
    }

    pub fn ligand_symmetry(&self, permutation: OrientedLigandPermutation) -> &'a BooleanForm {
        stereo_atom_asserted_constraints(self.molecule, self.id).ligand_symmetry(permutation)
    }

    pub fn topicities(&self) -> impl Iterator<Item = &'a TopicityForm> {
        stereo_atom_asserted_constraints(self.molecule, self.id).topicities()
    }

    pub fn topicity(&self, pair: StereoLigandPair) -> &'a TopicityRelationForm {
        stereo_atom_asserted_constraints(self.molecule, self.id).topicity(pair)
    }

    pub fn stereogenicity(&self) -> &'a StereogenicityForm {
        stereo_atom_asserted_constraints(self.molecule, self.id).stereogenicity()
    }
}

impl<'a> StereoBondConstraintsView<'a> {
    pub fn ligand_symmetries(&self) -> impl Iterator<Item = &'a LigandSymmetryForm> {
        stereo_bond_asserted_constraints(self.molecule, self.id).ligand_symmetries()
    }

    pub fn ligand_symmetry(&self, permutation: OrientedLigandPermutation) -> &'a BooleanForm {
        stereo_bond_asserted_constraints(self.molecule, self.id).ligand_symmetry(permutation)
    }

    pub fn topicities(&self) -> impl Iterator<Item = &'a TopicityForm> {
        stereo_bond_asserted_constraints(self.molecule, self.id).topicities()
    }

    pub fn topicity(&self, pair: StereoLigandPair) -> &'a TopicityRelationForm {
        stereo_bond_asserted_constraints(self.molecule, self.id).topicity(pair)
    }

    pub fn stereogenicity(&self) -> &'a StereogenicityForm {
        stereo_bond_asserted_constraints(self.molecule, self.id).stereogenicity()
    }
}

#[cfg(test)]
mod tests {
    mod stereo_atom;
    mod stereo_bond;

    use std::ops::ControlFlow;

    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_core::{GraphRemapping, NodeId, Remapping};
    use umol_perm::{Orientation, Permutation};

    use crate::ir::aromatic::AromaticSystemForm;
    use crate::ir::atom::AtomForm;
    use crate::ir::bond::BondForm;
    use crate::ir::boolean::BooleanForm;
    use crate::ir::constraint::{
        AromaticSystemConstraintForm, AromaticSystemConstraintKey, AromaticSystemConstraintsForm,
        AromaticValenceForm, AtomConstraintForm, AtomConstraintKey, AtomConstraintsForm,
        BondConstraintForm, BondConstraintKey, BondConstraintsForm, Constraint, Constraints,
        DativeBondConstraintForm, DativeBondConstraintKey, DativeBondConstraintsForm,
        LigandPermutation, LigandSymmetryForm, MoleculeConstraint, MulticenterBondConstraintForm,
        MulticenterBondConstraintKey, MulticenterBondConstraintsForm, MulticenterValenceForm,
        NoncovalentBondConstraintForm, NoncovalentBondConstraintKey,
        NoncovalentBondConstraintsForm, OrientedLigandPermutation, PathExpr, RingMembershipForm,
        RingScope, StereoAtomConstraintForm, StereoAtomConstraintKey, StereoAtomConstraintsForm,
        StereoBondConstraintForm, StereoBondConstraintKey, StereoBondConstraintsForm,
        StereoLigandPair, StereogenicityForm, TopicityForm, TopicityRelationForm,
    };
    use crate::ir::dative::DativeBondForm;
    use crate::ir::id::{
        AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
        StereoAtomId, StereoBondId, StereoLigandPosition,
    };
    use crate::ir::ligand::{StereoLigand, StereoLigandKind};
    use crate::ir::molecule::{Molecule, MoleculeEntries};
    use crate::ir::multicenter::MulticenterBondForm;
    use crate::ir::noncovalent::{NoncovalentBondForm, NoncovalentBondKind};
    use crate::ir::num::NumForm;
    use crate::ir::ring::{RingConfig, RingModel};
    use crate::ir::stereo::{
        CisTransStereoForm, StereoAtomForm, StereoBondForm, StereoConfigurationForm, StereoCoset,
        StereoKind, StereoTerm, Stereogenicity, TetrahedralStereoForm, Topicity,
    };
    use crate::ir::traits::Normalize;
    use crate::ir::MoleculeRemapping;
    use crate::mol_dsl;

    #[rstest]
    #[case::empty(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#), Vec::new())]
    #[case::populated(
        mol_dsl!(
            r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]] :constraints [:connected {:path {:start 0 :end 1 :expr {:bond "1"}}}]}"#
        ),
        vec![
            Constraint::Molecule(MoleculeConstraint::Connected),
            Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::bond(BondForm::from_order(1)),
            }),
        ],
    )]
    fn test_molecule_constraints_view_stored(
        #[case] molecule: Molecule,
        #[case] expected: Vec<Constraint>,
    ) {
        let view = molecule.constraints();
        assert_eq!(view.is_empty(), expected.is_empty());
        assert_eq!(view.len(), expected.len());
        assert_eq!(view.as_slice(), expected.as_slice());
        assert_eq!(view.iter().cloned().collect::<Vec<_>>(), expected);
        assert_eq!(molecule.raw_constraints(), &Constraints::from(expected));
    }

    #[rstest]
    #[case::connected(MoleculeConstraint::Connected)]
    #[case::charge_sum(MoleculeConstraint::ChargeSum {
        atoms: None,
        sum: NumForm::Lit(0),
    })]
    #[should_panic(expected = "does not yet support")]
    fn test_molecule_constraints_view_derived_unsupported_error(
        #[case] constraint: MoleculeConstraint,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        let _ = molecule.constraints().derived(&constraint);
    }

    #[rstest]
    #[case::connected(MoleculeConstraint::Connected)]
    #[case::charge_sum(MoleculeConstraint::ChargeSum {
        atoms: None,
        sum: NumForm::Lit(0),
    })]
    #[should_panic(expected = "does not yet support")]
    fn test_molecule_constraints_view_satisfies_unsupported_error(
        #[case] constraint: MoleculeConstraint,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        let _ = molecule.constraints().satisfies(&constraint);
    }

    #[rstest]
    fn test_constraints_views_has_ring_constraints_and_leaves() {
        let ring_mol = mol_dsl!(
            r#"{:atoms ["C#R1" "C"]
                :bonds [[0 1 "1#R1"]]
                :dative-bonds [{:donors [0] :acceptor 1 :attrs "1#R1"}]
                :constraints [{:not {:path {:start 0 :end 1 :expr {:bond "1#R1"}}}}]}"#
        );
        assert!(ring_mol
            .atom(AtomId(0))
            .constraints()
            .has_ring_constraints());
        assert!(!ring_mol
            .atom(AtomId(1))
            .constraints()
            .has_ring_constraints());
        assert!(ring_mol
            .bond(BondId(0))
            .constraints()
            .has_ring_constraints());
        assert!(ring_mol
            .dative_bond(DativeBondId(0))
            .constraints()
            .has_ring_constraints());
        assert!(ring_mol.constraints().has_ring_constraints());

        let mut leaves = Vec::new();
        let _: ControlFlow<()> = ring_mol.constraints().visit_leaves(|leaf| {
            leaves.push(leaf.clone());
            ControlFlow::Continue(())
        });
        assert_eq!(leaves.len(), 1);
        assert!(ring_mol.constraints().any_leaf(|leaf| matches!(
            leaf,
            Constraint::Molecule(MoleculeConstraint::Path { .. })
        )));

        let plain_mol = mol_dsl!(
            r#"{:atoms ["C" "N"]
                :bonds [[0 1 "1"]]
                :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]
                :constraints [:connected]}"#
        );
        assert!(!plain_mol
            .bond(BondId(0))
            .constraints()
            .has_ring_constraints());
        assert!(!plain_mol
            .dative_bond(DativeBondId(0))
            .constraints()
            .has_ring_constraints());
        assert!(!plain_mol.constraints().has_ring_constraints());
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::present(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(true))),
    )]
    #[case::aromatic_absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(false))),
    )]
    #[case::aromatic_in_system_unasserted(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![1, 1]),
            )],
            ..Default::default()
        }),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(false))),
    )]
    #[case::cis_trans_absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        BondConstraintKey::CisTransStereo,
        Some(BondConstraintForm::cis_trans_stereo(CisTransStereoForm::NotStereo)),
    )]
    #[case::ring_absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintKey::RingMembership(RingScope::All), Some(BondConstraintForm::undetermined(BondConstraintKey::RingMembership(RingScope::All))),
    )]
    fn test_bond_constraints_view_asserted_complete(
        #[case] molecule: Molecule,
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        assert_eq!(
            molecule.bond(BondId(0)).constraints().asserted_complete(key),
            expected
        );
    }

    #[rstest]
    #[case::cis_trans_coset_plural(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(2)),
                (AtomId(2), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_bonds: vec![(
                BondId(1),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::lit_set([0, 1])),
            )],
            ..Default::default()
        }),
        BondId(1),
        BondConstraintKey::CisTransStereo,
        Some(BondConstraintForm::cis_trans_stereo(
            CisTransStereoForm::stereo(),
        )),
    )]
    fn test_bond_constraints_view_derived_complete_determination(
        #[case] molecule: Molecule,
        #[case] bond: BondId,
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        assert_eq!(
            molecule.bond(bond).constraints().derived_complete(key),
            expected
        );
    }

    #[rstest]
    #[case::present(
        Some(AtomConstraintForm::valence(4)),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(4))
    )]
    #[case::absent(
        None,
        AtomConstraintKey::Degree,
        Some(AtomConstraintForm::undetermined(AtomConstraintKey::Degree))
    )]
    fn test_atom_constraints_view_asserted(
        #[case] set: Option<AtomConstraintForm>,
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        let mut atom = AtomForm::from_element(Element::C);
        if let Some(constraint) = set {
            atom.constraints.set(constraint);
        }
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().asserted(key),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::present(
        mol_dsl!(r#"{:atoms ["C#v4"] :bonds []}"#),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(4)),
    )]
    #[case::aromatic_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic)),
    )]
    #[case::aromatic_bond_adjacent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(
            AromaticValenceForm::NotAromatic,
        )),
    )]
    #[case::aromatic_in_system_unasserted(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(vec![AtomId(0)], AromaticSystemForm::from_electrons(vec![1]))],
            ..Default::default()
        }),
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic)),
    )]
    #[case::stereo_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::NotStereo)),
    )]
    #[case::multicenter_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::MulticenterValence,
        Some(AtomConstraintForm::multicenter_valence(MulticenterValenceForm::NotMulticenter)),
    )]
    #[case::donated_pairs_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::DonatedPairs,
        Some(AtomConstraintForm::donated_pairs(NumForm::Lit(0))),
    )]
    #[case::accepted_pairs_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::AcceptedPairs,
        Some(AtomConstraintForm::accepted_pairs(NumForm::Lit(0))),
    )]
    #[case::topology_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::Valence, Some(AtomConstraintForm::undetermined(AtomConstraintKey::Valence)),
    )]
    fn test_atom_constraints_view_asserted_complete(
        #[case] molecule: Molecule,
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().asserted_complete(key),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::valence(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(2)),
    )]
    #[case::valence_hydrogen_pair(
        mol_dsl!(r#"{:atoms ["H" "H"] :bonds [[0 1 "1"]]}"#),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(1)),
    )]
    #[case::valence_mixed_neighbors(
        mol_dsl!(r#"{:atoms ["C" "C" "H"] :bonds [[0 1 "2"] [0 2 "1"]]}"#),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(3)),
    )]
    #[case::valence_implicit_hydrogens(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(0)),
    )]
    #[case::degree(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintKey::Degree,
        Some(AtomConstraintForm::degree(1)),
    )]
    #[case::total_degree(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomConstraintKey::TotalDegree,
        Some(AtomConstraintForm::total_degree(4)),
    )]
    #[case::total_hydrogens(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomConstraintKey::TotalHydrogens,
        Some(AtomConstraintForm::total_hydrogens(4)),
    )]
    #[case::total_valence(
        mol_dsl!(r#"{:atoms ["C#h4"] :bonds []}"#),
        AtomConstraintKey::TotalValence,
        Some(AtomConstraintForm::total_valence(4)),
    )]
    #[case::donated_pairs_absent(
        mol_dsl!(r#"{:atoms ["N"] :bonds []}"#),
        AtomConstraintKey::DonatedPairs, Some(AtomConstraintForm::undetermined(AtomConstraintKey::DonatedPairs)),
    )]
    #[case::donated_pairs_present(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        AtomConstraintKey::DonatedPairs,
        Some(AtomConstraintForm::donated_pairs(1)),
    )]
    #[case::aromatic_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::AromaticValence, Some(AtomConstraintForm::undetermined(AtomConstraintKey::AromaticValence)),
    )]
    #[case::aromatic_present(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(vec![AtomId(0)], AromaticSystemForm::from_electrons(vec![1]))],
            ..Default::default()
        }),
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(
            AromaticValenceForm::aromatic(NumForm::Lit(1)),
        )),
    )]
    #[case::aromatic_bond_marked(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        AtomConstraintKey::AromaticValence, Some(AtomConstraintForm::undetermined(AtomConstraintKey::AromaticValence)),
    )]
    #[case::multicenter_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::MulticenterValence, Some(AtomConstraintForm::undetermined(AtomConstraintKey::MulticenterValence)),
    )]
    #[case::tetrahedral_absent(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::TetrahedralStereo, Some(AtomConstraintForm::undetermined(AtomConstraintKey::TetrahedralStereo)),
    )]
    #[case::tetrahedral_present(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 5],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(4), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)),
            )],
            ..Default::default()
        }),
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(
            TetrahedralStereoForm::stereo(),
        )),
    )]
    #[case::tetrahedral_three_ligands(
        mol_dsl!(r#"{
            :atoms ["C#T+" "F" "Cl" "Br"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3] :attrs "Th1"}]
        }"#),
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::Stereo)),
    )]
    #[case::tetrahedral_undetermined_configuration(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 5],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(4), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm {
                    configuration: StereoConfigurationForm::Undetermined,
                    ..StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(0))
                },
            )],
            ..Default::default()
        }),
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(
            TetrahedralStereoForm::Undetermined,
        )),
    )]
    fn test_atom_constraints_view_derived(
        #[case] molecule: Molecule,
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().derived(key),
            expected
        );
    }

    #[rstest]
    #[case::actual_swap(mol_dsl!(r#"{
        :atoms ["C#T+" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
        :stereo-atoms [{:site 0 :ligands [2 1 3 4] :attrs "Th0"}]
    }"#))]
    #[case::virtual_last(mol_dsl!(r#"{
        :atoms ["C#h#T+" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
        :stereo-atoms [{:site 0 :ligands [[:h 0] 1 2 3] :attrs "Th0"}]
    }"#))]
    #[case::lone_pair_last(mol_dsl!(r#"{
        :atoms ["N#T+" "F" "Cl" "Br"]
        :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
        :stereo-atoms [{:site 0 :ligands [[:lp 0] 1 2 3] :attrs "Th0"}]
    }"#))]
    fn test_atom_constraints_view_derived_frame(#[case] molecule: Molecule) {
        let original = molecule.clone();
        let view = molecule.atom(AtomId(0)).constraints();
        let key = AtomConstraintKey::TetrahedralStereo;
        let expected = Some(AtomConstraintForm::tetrahedral_stereo(
            TetrahedralStereoForm::stereo(),
        ));
        assert_eq!(view.derived(key), expected);
        assert_eq!(view.derived_complete(key), expected);
        assert_eq!(view.evidenced(key), expected);
        assert_eq!(view.evidenced_complete(key), expected);
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::tetrahedral(Some(StereoKind::Tetrahedral), TetrahedralStereoForm::Stereo)]
    #[case::other_kind(Some(StereoKind::SquarePlanar), TetrahedralStereoForm::NotStereo)]
    #[case::unknown_kind(None, TetrahedralStereoForm::Undetermined)]
    fn test_atom_constraints_view_derived_stereo(
        #[case] kind: Option<StereoKind>,
        #[case] expected: TetrahedralStereoForm,
        #[values(StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::Undetermined,
            StereoCoset::lit_set([0, 1]), StereoCoset::term(StereoTerm::var("configuration")))]
        coset: StereoCoset,
        #[values(false, true)] relabel: bool,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 5],
            bonds: (1..5)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                [1, 2, 3, 4]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
                StereoAtomForm {
                    configuration: kind.map_or(StereoConfigurationForm::Undetermined, |kind| {
                        StereoConfigurationForm::kinded(kind, coset)
                    }),
                    ..Default::default()
                },
            )],
            ..Default::default()
        });
        let molecule = if relabel {
            molecule.remap(&MoleculeRemapping::new(
                GraphRemapping::new(
                    Remapping::new((0..5).rev().map(NodeId).collect()).unwrap(),
                    Remapping::identity(4),
                ),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(1),
                Remapping::identity(0),
            ))
        } else {
            molecule
        };
        let original = molecule.clone();
        let view = molecule
            .atom(AtomId(if relabel { 4 } else { 0 }))
            .constraints();
        let key = AtomConstraintKey::TetrahedralStereo;
        let expected = Some(AtomConstraintForm::tetrahedral_stereo(expected));
        assert_eq!(view.derived(key), expected);
        assert_eq!(view.derived_complete(key), expected);
        assert_eq!(view.evidenced(key), expected);
        assert_eq!(view.evidenced_complete(key), expected);
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::valence_agrees(AtomConstraintKey::Valence, Some(AtomConstraintForm::valence(0)))]
    #[case::donated_pairs_closed(
        AtomConstraintKey::DonatedPairs,
        Some(AtomConstraintForm::donated_pairs(0))
    )]
    #[case::accepted_pairs_closed(
        AtomConstraintKey::AcceptedPairs,
        Some(AtomConstraintForm::accepted_pairs(0))
    )]
    #[case::aromatic_closed(
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic))
    )]
    #[case::multicenter_closed(
        AtomConstraintKey::MulticenterValence,
        Some(AtomConstraintForm::multicenter_valence(MulticenterValenceForm::NotMulticenter,))
    )]
    #[case::tetrahedral_closed(
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::NotStereo))
    )]
    fn test_atom_constraints_view_derived_complete(
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().derived_complete(key),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::valence_bond_order_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::default())],
            ..Default::default()
        }),
        AtomConstraintKey::Valence,
        Some(AtomConstraintForm::valence(NumForm::Undetermined)),
    )]
    #[case::degree_bond_order_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::default())],
            ..Default::default()
        }),
        AtomConstraintKey::Degree,
        Some(AtomConstraintForm::degree(1)),
    )]
    #[case::total_degree_hydrogens_open(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomConstraintKey::TotalDegree,
        Some(AtomConstraintForm::total_degree(NumForm::Undetermined)),
    )]
    #[case::total_hydrogens_explicit_neighbor(
        mol_dsl!(r#"{:atoms ["C#h3" "H#h0"] :bonds [[0 1 "1"]]}"#),
        AtomConstraintKey::TotalHydrogens,
        Some(AtomConstraintForm::total_hydrogens(4)),
    )]
    #[case::total_hydrogens_neighbor_element_open(
        mol_dsl!(r#"{:atoms ["C#h0" "*#h0"] :bonds [[0 1 "1"]]}"#),
        AtomConstraintKey::TotalHydrogens,
        Some(AtomConstraintForm::total_hydrogens(NumForm::Undetermined)),
    )]
    #[case::total_valence_bond_order_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                {
                    let mut atom = AtomForm::from_element(Element::C);
                    atom.implicit_hydrogens = NumForm::Lit(3);
                    atom
                },
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::default())],
            ..Default::default()
        }),
        AtomConstraintKey::TotalValence,
        Some(AtomConstraintForm::total_valence(NumForm::Undetermined)),
    )]
    #[case::donated_pairs_order_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::default())],
            ..Default::default()
        }),
        AtomConstraintKey::DonatedPairs,
        Some(AtomConstraintForm::donated_pairs(NumForm::Undetermined)),
    )]
    #[case::aromatic_electrons_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            aromatic: vec![(vec![AtomId(0)], AromaticSystemForm::default())],
            ..Default::default()
        }),
        AtomConstraintKey::AromaticValence,
        Some(AtomConstraintForm::aromatic_valence(
            AromaticValenceForm::aromatic(NumForm::Undetermined),
        )),
    )]
    #[case::multicenter_electrons_open(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::default(),
            )],
            ..Default::default()
        }),
        AtomConstraintKey::MulticenterValence,
        Some(AtomConstraintForm::multicenter_valence(
            MulticenterValenceForm::multicenter(NumForm::Undetermined),
        )),
    )]
    #[case::tetrahedral_coset_plural(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 5],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(0), AtomId(4), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::lit_set([0, 1])),
            )],
            ..Default::default()
        }),
        AtomConstraintKey::TetrahedralStereo,
        Some(AtomConstraintForm::tetrahedral_stereo(
            TetrahedralStereoForm::stereo(),
        )),
    )]
    fn test_atom_constraints_view_derived_complete_determination(
        #[case] molecule: Molecule,
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().derived_complete(key),
            expected
        );
    }

    #[rstest]
    fn test_atom_constraints_view_derived_complete_bond_marked() {
        // Derived reads relations only: a bond-carried aromatic mark is an
        // assertion, merged by `evidenced`; the derived closure
        // reads the absent relation as its definite negative.
        let molecule = mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#);
        assert_eq!(
            molecule
                .atom(AtomId(0))
                .constraints()
                .derived_complete(AtomConstraintKey::AromaticValence),
            Some(AtomConstraintForm::aromatic_valence(
                AromaticValenceForm::NotAromatic,
            )),
        );
    }

    #[rstest]
    #[case::ring_degree(
        AtomConstraintKey::RingDegree,
        Some(AtomConstraintForm::ring_degree(2))
    )]
    #[case::ring_valence(
        AtomConstraintKey::RingValence,
        Some(AtomConstraintForm::ring_valence(2))
    )]
    #[case::membership_all(
        AtomConstraintKey::RingMembership(RingScope::All),
        Some(AtomConstraintForm::ring_membership(RingScope::All, 1))
    )]
    #[case::membership_size_match(
        AtomConstraintKey::RingMembership(RingScope::Size(6)),
        Some(AtomConstraintForm::ring_membership(RingScope::Size(6), 1))
    )]
    #[case::membership_size_no_match(
        AtomConstraintKey::RingMembership(RingScope::Size(5)),
        Some(AtomConstraintForm::ring_membership(RingScope::Size(5), 0))
    )]
    fn test_atom_constraints_view_derived_ring(
        #[case] key: AtomConstraintKey,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#
        );
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        assert_eq!(
            molecule
                .atom(AtomId(0))
                .constraints()
                .with_rings(&rings)
                .derived(key),
            expected
        );
    }

    #[rstest]
    #[should_panic(expected = "ring constraint key requires ring context")]
    fn test_atom_constraints_view_derived_error() {
        let molecule = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        molecule
            .atom(AtomId(0))
            .constraints()
            .derived(AtomConstraintKey::RingDegree);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::new(),
        true,
    )]
    #[case::valence_match(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(2)]),
        true,
    )]
    #[case::valence_mismatch(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(3)]),
        false,
    )]
    #[case::vacuous_entry(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(NumForm::Undetermined)]),
        true,
    )]
    #[case::closure_not_aromatic(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic),
        ]),
        true,
    )]
    #[case::closure_aromatic_mismatch(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::aromatic(NumForm::Lit(1))),
        ]),
        false,
    )]
    #[case::conflicted_host_mismatching_pattern(
        mol_dsl!(r#"{:atoms ["C#v4" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(2)]),
        false,
    )]
    #[case::conflicted_host_matching_pattern(
        mol_dsl!(r#"{:atoms ["C#v4" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(4)]),
        false,
    )]
    fn test_atom_constraints_view_satisfies(
        #[case] molecule: Molecule,
        #[case] pattern: AtomConstraintsForm,
        #[case] expected: bool,
    ) {
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().satisfies(&pattern),
            expected
        );
    }

    #[rstest]
    fn test_atom_constraints_view_satisfies_ring() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#
        );
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        let pattern = AtomConstraintsForm::from_iter([AtomConstraintForm::ring_membership(
            RingScope::Size(6),
            1,
        )]);
        assert!(molecule
            .atom(AtomId(0))
            .constraints()
            .with_rings(&rings)
            .satisfies(&pattern));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::new(),
        true,
    )]
    #[case::shared_key_compatible(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(2)]),
        true,
    )]
    #[case::shared_key_conflict(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(3)]),
        false,
    )]
    #[case::absent_overlay_skipped(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic),
        ]),
        true,
    )]
    #[case::absent_stereo_skipped(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([
            AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::NotStereo),
        ]),
        true,
    )]
    #[case::asserted_conflict(
        mol_dsl!(r#"{:atoms ["C#a1"] :bonds []}"#),
        AtomConstraintsForm::from_iter([
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::NotAromatic),
        ]),
        false,
    )]
    #[case::conflicted_host(
        mol_dsl!(r#"{:atoms ["C#v4" "C"] :bonds [[0 1 "2"]]}"#),
        AtomConstraintsForm::from_iter([AtomConstraintForm::valence(4)]),
        false,
    )]
    fn test_atom_constraints_view_is_compatible(
        #[case] molecule: Molecule,
        #[case] other: AtomConstraintsForm,
        #[case] expected: bool,
    ) {
        assert_eq!(
            molecule.atom(AtomId(0)).constraints().is_compatible(&other),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::stored(
        vec![
            AtomConstraintForm::valence(4),
            AtomConstraintForm::donated_pairs(1),
            AtomConstraintForm::accepted_pairs(2),
            AtomConstraintForm::aromatic_valence(AromaticValenceForm::aromatic(NumForm::Lit(1))),
            AtomConstraintForm::multicenter_valence(MulticenterValenceForm::NotMulticenter),
            AtomConstraintForm::tetrahedral_stereo(TetrahedralStereoForm::NotStereo),
            AtomConstraintForm::degree(3),
            AtomConstraintForm::total_degree(4),
            AtomConstraintForm::total_valence(4),
            AtomConstraintForm::ring_degree(2),
            AtomConstraintForm::ring_valence(2),
            AtomConstraintForm::total_hydrogens(1),
            AtomConstraintForm::ring_membership(RingScope::All, 1),
            AtomConstraintForm::ring_membership(RingScope::Size(6), 1),
        ],
        [
            NumForm::Lit(4), NumForm::Lit(1), NumForm::Lit(2), NumForm::Lit(3), NumForm::Lit(4),
            NumForm::Lit(4), NumForm::Lit(2), NumForm::Lit(2), NumForm::Lit(1), NumForm::Lit(1),
            NumForm::Lit(1),
        ],
        AromaticValenceForm::Aromatic(NumForm::Lit(1)),
        MulticenterValenceForm::NotMulticenter,
        TetrahedralStereoForm::NotStereo,
        vec![
            RingMembershipForm::new(RingScope::All, 1),
            RingMembershipForm::new(RingScope::Size(6), 1),
        ],
    )]
    #[case::absent(
        vec![],
        [
            NumForm::Undetermined, NumForm::Undetermined, NumForm::Undetermined,
            NumForm::Undetermined, NumForm::Undetermined, NumForm::Undetermined,
            NumForm::Undetermined, NumForm::Undetermined, NumForm::Undetermined,
            NumForm::Undetermined, NumForm::Undetermined,
        ],
        AromaticValenceForm::Undetermined,
        MulticenterValenceForm::Undetermined,
        TetrahedralStereoForm::Undetermined,
        vec![],
    )]
    fn test_atom_constraints_view_container_methods(
        #[case] constraints: Vec<AtomConstraintForm>,
        #[case] counts: [NumForm; 11],
        #[case] aromatic_valence: AromaticValenceForm,
        #[case] multicenter_valence: MulticenterValenceForm,
        #[case] tetrahedral_stereo: TetrahedralStereoForm,
        #[case] ring_memberships: Vec<RingMembershipForm>,
    ) {
        // The container read API is inherited with its meanings intact: every
        // getter reads the asserted side.
        let mut atom = AtomForm::from_element(Element::C);
        atom.constraints = AtomConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        let view = molecule.atom(AtomId(0)).constraints();
        assert_eq!(
            [
                view.valence(),
                view.donated_pairs(),
                view.accepted_pairs(),
                view.degree(),
                view.total_degree(),
                view.total_valence(),
                view.ring_degree(),
                view.ring_valence(),
                view.total_hydrogens(),
                view.ring_count(),
                view.ring_size_count(6),
            ],
            counts.each_ref()
        );
        assert_eq!(view.aromatic_valence(), &aromatic_valence);
        assert_eq!(view.multicenter_valence(), &multicenter_valence);
        assert_eq!(view.tetrahedral_stereo(), &tetrahedral_stereo);
        assert_eq!(
            view.ring_memberships().collect::<Vec<_>>(),
            ring_memberships.iter().collect::<Vec<_>>()
        );
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(view.iter().collect::<Vec<_>>(), constraints.iter().collect::<Vec<_>>());
    }

    #[rstest]
    #[case::present(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(true)))
    )]
    #[case::absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::Aromatic(BooleanForm::Undetermined))
    )]
    fn test_bond_constraints_view_asserted(
        #[case] molecule: Molecule,
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        assert_eq!(
            molecule.bond(BondId(0)).constraints().asserted(key),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::aromatic_in_system(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(1)),
                (AtomId(2), AtomId(0), BondForm::from_order(1)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::from_electrons(vec![1, 1, 1]),
            )],
            ..Default::default()
        }),
        BondId(0),
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(true))),
    )]
    #[case::aromatic_absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondId(0),
        BondConstraintKey::Aromatic, Some(BondConstraintForm::undetermined(BondConstraintKey::Aromatic)),
    )]
    #[case::cis_trans_present(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(2)),
                (AtomId(2), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_bonds: vec![(
                BondId(1),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(1)),
            )],
            ..Default::default()
        }),
        BondId(1),
        BondConstraintKey::CisTransStereo,
        Some(BondConstraintForm::cis_trans_stereo(
            CisTransStereoForm::stereo(),
        )),
    )]
    #[case::cis_trans_undetermined_configuration(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 6],
            bonds: vec![
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(2), AtomId(3), BondForm::from_order(2)),
                (AtomId(3), AtomId(1), BondForm::from_order(1)),
                (AtomId(2), AtomId(4), BondForm::from_order(1)),
                (AtomId(3), AtomId(5), BondForm::from_order(1)),
            ],
            stereo_bonds: vec![(
                BondId(1),
                vec![
                    StereoLigand::new(AtomId(0), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
                ],
                StereoBondForm {
                    configuration: StereoConfigurationForm::Undetermined,
                    ..StereoBondForm::new(StereoKind::CisTrans, StereoCoset::Lit(0))
                },
            )],
            ..Default::default()
        }),
        BondId(1),
        BondConstraintKey::CisTransStereo,
        Some(BondConstraintForm::cis_trans_stereo(
            CisTransStereoForm::Undetermined,
        )),
    )]
    #[case::cis_trans_absent(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondId(0),
        BondConstraintKey::CisTransStereo, Some(BondConstraintForm::undetermined(BondConstraintKey::CisTransStereo)),
    )]
    fn test_bond_constraints_view_derived(
        #[case] molecule: Molecule,
        #[case] bond: BondId,
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        assert_eq!(molecule.bond(bond).constraints().derived(key), expected);
    }

    #[rstest]
    #[case::side_swap(mol_dsl!(r#"{
        :atoms ["C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2#C+"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]
        :stereo-bonds [{:site 0 :ligands [3 2 4 5] :attrs "Ct0"}]
    }"#))]
    #[case::endpoint_swap(mol_dsl!(r#"{
        :atoms ["C" "C" "F" "Cl" "Br" "I"]
        :bonds [[0 1 "2#C+"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]
        :stereo-bonds [{:site 0 :ligands [5 4 2 3] :attrs "Ct0"}]
    }"#))]
    #[case::virtual_last(mol_dsl!(r#"{
        :atoms ["C#h" "C#h" "F" "Cl"]
        :bonds [[0 1 "2#C+"] [0 2 "1"] [1 3 "1"]]
        :stereo-bonds [{:site 0 :ligands [[:h 0] 2 3 [:h 1]] :attrs "Ct0"}]
    }"#))]
    fn test_bond_constraints_view_derived_frame(#[case] molecule: Molecule) {
        let original = molecule.clone();
        let view = molecule.bond(BondId(0)).constraints();
        let key = BondConstraintKey::CisTransStereo;
        let expected = Some(BondConstraintForm::cis_trans_stereo(
            CisTransStereoForm::stereo(),
        ));
        assert_eq!(view.derived(key), expected);
        assert_eq!(view.derived_complete(key), expected);
        assert_eq!(view.evidenced(key), expected);
        assert_eq!(view.evidenced_complete(key), expected);
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::bond_kind(Some(StereoKind::CisTrans), CisTransStereoForm::Stereo)]
    #[case::other_kind(Some(StereoKind::Axial), CisTransStereoForm::NotStereo)]
    #[case::unknown_kind(None, CisTransStereoForm::Undetermined)]
    fn test_bond_constraints_view_derived_stereo(
        #[case] kind: Option<StereoKind>,
        #[case] expected: CisTransStereoForm,
        #[values(StereoCoset::Lit(0), StereoCoset::Lit(1), StereoCoset::Undetermined,
            StereoCoset::lit_set([0, 1]), StereoCoset::term(StereoTerm::var("configuration")))]
        coset: StereoCoset,
        #[values(false, true)] relabel: bool,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 6],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(2)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
                (AtomId(1), AtomId(4), BondForm::from_order(1)),
                (AtomId(1), AtomId(5), BondForm::from_order(1)),
            ],
            stereo_bonds: vec![(
                BondId(0),
                [2, 3, 4, 5]
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .to_vec(),
                StereoBondForm {
                    configuration: kind.map_or(StereoConfigurationForm::Undetermined, |kind| {
                        StereoConfigurationForm::kinded(kind, coset)
                    }),
                    ..Default::default()
                },
            )],
            ..Default::default()
        });
        let molecule = if relabel {
            molecule.remap(&MoleculeRemapping::new(
                GraphRemapping::new(
                    Remapping::new((0..6).rev().map(NodeId).collect()).unwrap(),
                    Remapping::identity(5),
                ),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(0),
                Remapping::identity(1),
            ))
        } else {
            molecule
        };
        let original = molecule.clone();
        let view = molecule.bond(BondId(0)).constraints();
        let key = BondConstraintKey::CisTransStereo;
        let expected = Some(BondConstraintForm::cis_trans_stereo(expected));
        assert_eq!(view.derived(key), expected);
        assert_eq!(view.derived_complete(key), expected);
        assert_eq!(view.evidenced(key), expected);
        assert_eq!(view.evidenced_complete(key), expected);
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::aromatic_closed(
        BondConstraintKey::Aromatic,
        Some(BondConstraintForm::aromatic(BooleanForm::Lit(false)))
    )]
    #[case::cis_trans_closed(
        BondConstraintKey::CisTransStereo,
        Some(BondConstraintForm::cis_trans_stereo(CisTransStereoForm::NotStereo))
    )]
    fn test_bond_constraints_view_derived_complete(
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#);
        assert_eq!(
            molecule.bond(BondId(0)).constraints().derived_complete(key),
            expected
        );
    }

    #[rstest]
    #[case::membership_all(
        BondConstraintKey::RingMembership(RingScope::All),
        Some(BondConstraintForm::ring_membership(RingScope::All, 1))
    )]
    #[case::membership_size_match(
        BondConstraintKey::RingMembership(RingScope::Size(6)),
        Some(BondConstraintForm::ring_membership(RingScope::Size(6), 1))
    )]
    #[case::membership_size_no_match(
        BondConstraintKey::RingMembership(RingScope::Size(5)),
        Some(BondConstraintForm::ring_membership(RingScope::Size(5), 0))
    )]
    fn test_bond_constraints_view_derived_ring(
        #[case] key: BondConstraintKey,
        #[case] expected: Option<BondConstraintForm>,
    ) {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#
        );
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        assert_eq!(
            molecule
                .bond(BondId(0))
                .constraints()
                .with_rings(&rings)
                .derived(key),
            expected
        );
    }

    #[rstest]
    #[should_panic(expected = "ring constraint key requires ring context")]
    fn test_bond_constraints_view_derived_error() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#);
        molecule
            .bond(BondId(0))
            .constraints()
            .derived(BondConstraintKey::RingMembership(RingScope::All));
    }

    #[rstest]
    #[case::empty(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintsForm::new(),
        true
    )]
    #[case::closure_not_aromatic(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(false))]),
        true
    )]
    #[case::closure_aromatic_mismatch(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(true))]),
        false
    )]
    #[case::asserted_aromatic(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(true))]),
        true
    )]
    #[case::in_system(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(1), AtomId(2), BondForm::from_order(1)),
                (AtomId(2), AtomId(0), BondForm::from_order(1)),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::from_electrons(vec![1, 1, 1]),
            )],
            ..Default::default()
        }),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(true))]),
        true
    )]
    fn test_bond_constraints_view_satisfies(
        #[case] molecule: Molecule,
        #[case] pattern: BondConstraintsForm,
        #[case] expected: bool,
    ) {
        assert_eq!(
            molecule.bond(BondId(0)).constraints().satisfies(&pattern),
            expected
        );
    }

    #[rstest]
    #[case::empty(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintsForm::new(),
        true
    )]
    #[case::absent_overlay_skipped(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(false))]),
        true
    )]
    #[case::asserted_conflict(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1#a"]]}"#),
        BondConstraintsForm::from_iter([BondConstraintForm::aromatic(BooleanForm::Lit(false))]),
        false
    )]
    fn test_bond_constraints_view_is_compatible(
        #[case] molecule: Molecule,
        #[case] other: BondConstraintsForm,
        #[case] expected: bool,
    ) {
        assert_eq!(
            molecule.bond(BondId(0)).constraints().is_compatible(&other),
            expected
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::stored(
        vec![
            BondConstraintForm::aromatic(BooleanForm::Lit(true)),
            BondConstraintForm::cis_trans_stereo(CisTransStereoForm::NotStereo),
            BondConstraintForm::ring_membership(RingScope::All, 1),
        ],
        BooleanForm::Lit(true),
        CisTransStereoForm::NotStereo,
        NumForm::Lit(1),
        NumForm::Undetermined,
        vec![RingMembershipForm::new(RingScope::All, 1)],
    )]
    #[case::absent(
        vec![],
        BooleanForm::Undetermined,
        CisTransStereoForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Undetermined,
        vec![],
    )]
    fn test_bond_constraints_view_container_methods(
        #[case] constraints: Vec<BondConstraintForm>,
        #[case] aromatic: BooleanForm,
        #[case] cis_trans_stereo: CisTransStereoForm,
        #[case] ring_count: NumForm,
        #[case] ring_size_count: NumForm,
        #[case] ring_memberships: Vec<RingMembershipForm>,
    ) {
        let mut bond = BondForm::from_order(1);
        bond.constraints = BondConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), bond)],
            ..Default::default()
        });
        let view = molecule.bond(BondId(0)).constraints();
        assert_eq!(view.aromatic(), &aromatic);
        assert_eq!(view.cis_trans_stereo(), &cis_trans_stereo);
        assert_eq!(
            view.ring_memberships().collect::<Vec<_>>(),
            ring_memberships.iter().collect::<Vec<_>>()
        );
        assert_eq!(view.ring_count(), &ring_count);
        assert_eq!(view.ring_size_count(6), &ring_size_count);
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(view.iter().collect::<Vec<_>>(), constraints.iter().collect::<Vec<_>>());
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::binary_shared_system(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![1, 1]),
            )],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        false,
        Some(DativeBondConstraintForm::aromatic(true)),
    )]
    #[case::binary_unshared(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        false,
        Some(DativeBondConstraintForm::Aromatic(BooleanForm::Undetermined)),
    )]
    #[case::binary_unshared_complete(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        }),
        true,
        Some(DativeBondConstraintForm::aromatic(false)),
    )]
    #[case::multi_donor_complete(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            dative: vec![(
                vec![AtomId(0), AtomId(1)],
                AtomId(2),
                DativeBondForm::from_order(1),
            )],
            ..Default::default()
        }),
        true,
        Some(DativeBondConstraintForm::Aromatic(BooleanForm::Undetermined)),
    )]
    fn test_dative_bond_constraints_view_derived(
        #[case] molecule: Molecule,
        #[case] complete: bool,
        #[case] expected: Option<DativeBondConstraintForm>,
    ) {
        let view = molecule.dative_bond(DativeBondId(0)).constraints();
        let derived = if complete {
            view.derived_complete(DativeBondConstraintKey::Aromatic)
        } else {
            view.derived(DativeBondConstraintKey::Aromatic)
        };
        assert_eq!(derived, expected);
    }

    #[rstest]
    #[case::present(
        Some(DativeBondConstraintForm::aromatic(true)),
        DativeBondConstraintKey::Aromatic,
        Some(DativeBondConstraintForm::aromatic(true))
    )]
    #[case::aromatic_absent(
        None,
        DativeBondConstraintKey::Aromatic,
        Some(DativeBondConstraintForm::aromatic(false))
    )]
    #[case::ring_absent(
        None,
        DativeBondConstraintKey::RingMembership(RingScope::All),
        Some(
            DativeBondConstraintForm::undetermined(DativeBondConstraintKey::RingMembership(
                RingScope::All
            ))
        )
    )]
    fn test_dative_bond_constraints_view_asserted_complete(
        #[case] set: Option<DativeBondConstraintForm>,
        #[case] key: DativeBondConstraintKey,
        #[case] expected: Option<DativeBondConstraintForm>,
    ) {
        let mut form = DativeBondForm::from_order(1);
        if let Some(constraint) = set {
            form.constraints.set(constraint);
        }
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), form)],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .dative_bond(DativeBondId(0))
                .constraints()
                .asserted_complete(key),
            expected
        );
    }

    #[rstest]
    fn test_dative_bond_constraints_view_derived_ring() {
        // The ring key has no projection for dative bonds.
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .dative_bond(DativeBondId(0))
                .constraints()
                .derived_complete(DativeBondConstraintKey::RingMembership(RingScope::All)),
            Some(DativeBondConstraintForm::ring_membership(
                RingScope::All,
                NumForm::Undetermined
            ))
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::stored(
        vec![
            DativeBondConstraintForm::aromatic(BooleanForm::Lit(false)),
            DativeBondConstraintForm::ring_membership(RingScope::Size(5), 1),
        ],
        BooleanForm::Lit(false),
        NumForm::Undetermined,
        NumForm::Lit(1),
        vec![RingMembershipForm::new(RingScope::Size(5), 1)],
    )]
    #[case::absent(
        vec![],
        BooleanForm::Undetermined,
        NumForm::Undetermined,
        NumForm::Undetermined,
        vec![],
    )]
    fn test_dative_bond_constraints_view_container_methods(
        #[case] constraints: Vec<DativeBondConstraintForm>,
        #[case] aromatic: BooleanForm,
        #[case] ring_count: NumForm,
        #[case] ring_size_count: NumForm,
        #[case] ring_memberships: Vec<RingMembershipForm>,
    ) {
        let mut bond = DativeBondForm::from_order(1);
        bond.constraints = DativeBondConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            dative: vec![(vec![AtomId(0)], AtomId(1), bond)],
            ..Default::default()
        });
        let view = molecule.dative_bond(DativeBondId(0)).constraints();
        assert_eq!(view.aromatic(), &aromatic);
        assert_eq!(
            view.ring_memberships().collect::<Vec<_>>(),
            ring_memberships.iter().collect::<Vec<_>>()
        );
        assert_eq!(view.ring_count(), &ring_count);
        assert_eq!(view.ring_size_count(5), &ring_size_count);
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(view.iter().collect::<Vec<_>>(), constraints.iter().collect::<Vec<_>>());
    }

    #[rstest]
    #[case::count_match(
        AromaticSystemConstraintsForm::from_iter([
            AromaticSystemConstraintForm::electron_count(6),
        ]),
        true
    )]
    #[case::count_mismatch(
        AromaticSystemConstraintsForm::from_iter([
            AromaticSystemConstraintForm::electron_count(5),
        ]),
        false
    )]
    fn test_aromatic_system_constraints_view_satisfies(
        #[case] pattern: AromaticSystemConstraintsForm,
        #[case] expected: bool,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::from_electrons(vec![2, 2, 2]),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .aromatic_system(AromaticSystemId(0))
                .constraints()
                .satisfies(&pattern),
            expected
        );
    }

    #[rstest]
    fn test_aromatic_system_constraints_view_derived() {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::from_electrons(vec![2, 2, 2]),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .aromatic_system(AromaticSystemId(0))
                .constraints()
                .derived(AromaticSystemConstraintKey::ElectronCount),
            Some(AromaticSystemConstraintForm::electron_count(6))
        );
    }

    #[rstest]
    #[case::present(
        AromaticSystemConstraintsForm::from_iter([
            AromaticSystemConstraintForm::electron_count(6),
        ]),
        Some(AromaticSystemConstraintForm::electron_count(6))
    )]
    #[case::absent(
        AromaticSystemConstraintsForm::default(),
        Some(AromaticSystemConstraintForm::undetermined(
            AromaticSystemConstraintKey::ElectronCount
        ))
    )]
    fn test_aromatic_system_constraints_view_asserted_complete(
        #[case] constraints: AromaticSystemConstraintsForm,
        #[case] expected: Option<AromaticSystemConstraintForm>,
    ) {
        let mut form = AromaticSystemForm::from_electrons(vec![2, 2, 2]);
        form.constraints = constraints;
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], form)],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .aromatic_system(AromaticSystemId(0))
                .constraints()
                .asserted_complete(AromaticSystemConstraintKey::ElectronCount),
            expected
        );
    }

    #[rstest]
    fn test_aromatic_system_constraints_view_derived_complete_determination() {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::default(),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .aromatic_system(AromaticSystemId(0))
                .constraints()
                .derived_complete(AromaticSystemConstraintKey::ElectronCount),
            Some(AromaticSystemConstraintForm::electron_count(
                NumForm::Undetermined,
            ))
        );
    }

    #[rstest]
    #[case::stored(
        vec![AromaticSystemConstraintForm::electron_count(6)],
        NumForm::Lit(6)
    )]
    #[case::absent(vec![], NumForm::Undetermined)]
    fn test_aromatic_system_constraints_view_container_methods(
        #[case] constraints: Vec<AromaticSystemConstraintForm>,
        #[case] electron_count: NumForm,
    ) {
        let mut form = AromaticSystemForm::from_electrons(vec![2, 2, 2]);
        form.constraints = AromaticSystemConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], form)],
            ..Default::default()
        });
        let view = molecule.aromatic_system(AromaticSystemId(0)).constraints();
        assert_eq!(view.electron_count(), &electron_count);
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(
            view.iter().collect::<Vec<_>>(),
            constraints.iter().collect::<Vec<_>>()
        );
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_derived() {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::B); 3],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::from_electrons(vec![1, 0, 1]),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .multicenter_bond(MulticenterBondId(0))
                .constraints()
                .derived(MulticenterBondConstraintKey::ElectronCount),
            Some(MulticenterBondConstraintForm::electron_count(2))
        );
    }

    #[rstest]
    #[case::present(
        MulticenterBondConstraintsForm::from_iter([
            MulticenterBondConstraintForm::electron_count(2),
        ]),
        Some(MulticenterBondConstraintForm::electron_count(2))
    )]
    #[case::absent(
        MulticenterBondConstraintsForm::default(),
        Some(MulticenterBondConstraintForm::undetermined(
            MulticenterBondConstraintKey::ElectronCount
        ))
    )]
    fn test_multicenter_bond_constraints_view_asserted_complete(
        #[case] constraints: MulticenterBondConstraintsForm,
        #[case] expected: Option<MulticenterBondConstraintForm>,
    ) {
        let mut form = MulticenterBondForm::from_electrons(vec![1, 1, 0]);
        form.constraints = constraints;
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::B); 3],
            multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], form)],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .multicenter_bond(MulticenterBondId(0))
                .constraints()
                .asserted_complete(MulticenterBondConstraintKey::ElectronCount),
            expected
        );
    }

    #[rstest]
    fn test_multicenter_bond_constraints_view_derived_complete_determination() {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::B); 3],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                MulticenterBondForm::default(),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .multicenter_bond(MulticenterBondId(0))
                .constraints()
                .derived_complete(MulticenterBondConstraintKey::ElectronCount),
            Some(MulticenterBondConstraintForm::electron_count(
                NumForm::Undetermined,
            ))
        );
    }

    #[rstest]
    #[case::stored(
        vec![MulticenterBondConstraintForm::electron_count(2)],
        NumForm::Lit(2)
    )]
    #[case::absent(vec![], NumForm::Undetermined)]
    fn test_multicenter_bond_constraints_view_container_methods(
        #[case] constraints: Vec<MulticenterBondConstraintForm>,
        #[case] electron_count: NumForm,
    ) {
        let mut form = MulticenterBondForm::from_electrons(vec![1, 0, 1]);
        form.constraints = MulticenterBondConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::B); 3],
            multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], form)],
            ..Default::default()
        });
        let view = molecule
            .multicenter_bond(MulticenterBondId(0))
            .constraints();
        assert_eq!(view.electron_count(), &electron_count);
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(
            view.iter().collect::<Vec<_>>(),
            constraints.iter().collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::same_component(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            noncovalent: vec![([AtomId(0), AtomId(1)],
                NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        }),
        Some(NoncovalentBondConstraintForm::intramolecular(true)),
    )]
    #[case::cross_component(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(2), AtomId(3), BondForm::from_order(1)),
            ],
            noncovalent: vec![([AtomId(0), AtomId(2)],
                NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        }),
        Some(NoncovalentBondConstraintForm::intramolecular(false)),
    )]
    fn test_noncovalent_bond_constraints_view_derived(
        #[case] molecule: Molecule,
        #[case] expected: Option<NoncovalentBondConstraintForm>,
    ) {
        assert_eq!(
            molecule
                .noncovalent_bond(NoncovalentBondId(0))
                .constraints()
                .derived(NoncovalentBondConstraintKey::Intramolecular),
            expected
        );
    }

    #[rstest]
    #[case::empty(NoncovalentBondConstraintsForm::new(), true)]
    #[case::conflict(
        NoncovalentBondConstraintsForm::from_iter([
            NoncovalentBondConstraintForm::intramolecular(false),
        ]),
        false
    )]
    fn test_noncovalent_bond_constraints_view_is_compatible(
        #[case] other: NoncovalentBondConstraintsForm,
        #[case] expected: bool,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            noncovalent: vec![(
                [AtomId(0), AtomId(1)],
                NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .noncovalent_bond(NoncovalentBondId(0))
                .constraints()
                .is_compatible(&other),
            expected
        );
    }

    #[rstest]
    #[case::present(
        NoncovalentBondConstraintsForm::from_iter([
            NoncovalentBondConstraintForm::intramolecular(true),
        ]),
        Some(NoncovalentBondConstraintForm::intramolecular(true))
    )]
    #[case::absent(
        NoncovalentBondConstraintsForm::default(),
        Some(NoncovalentBondConstraintForm::undetermined(
            NoncovalentBondConstraintKey::Intramolecular
        ))
    )]
    fn test_noncovalent_bond_constraints_view_asserted_complete(
        #[case] constraints: NoncovalentBondConstraintsForm,
        #[case] expected: Option<NoncovalentBondConstraintForm>,
    ) {
        let mut form = NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond);
        form.constraints = constraints;
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::O),
                AtomForm::from_element(Element::O),
            ],
            noncovalent: vec![([AtomId(0), AtomId(1)], form)],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .noncovalent_bond(NoncovalentBondId(0))
                .constraints()
                .asserted_complete(NoncovalentBondConstraintKey::Intramolecular),
            expected
        );
    }

    #[rstest]
    #[case::stored(
        vec![NoncovalentBondConstraintForm::intramolecular(true)],
        BooleanForm::Lit(true)
    )]
    #[case::absent(vec![], BooleanForm::Undetermined)]
    fn test_noncovalent_bond_constraints_view_container_methods(
        #[case] constraints: Vec<NoncovalentBondConstraintForm>,
        #[case] intramolecular: BooleanForm,
    ) {
        let mut form = NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond);
        form.constraints = NoncovalentBondConstraintsForm::from(constraints.clone());
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::O),
                AtomForm::from_element(Element::O),
            ],
            noncovalent: vec![([AtomId(0), AtomId(1)], form)],
            ..Default::default()
        });
        let view = molecule
            .noncovalent_bond(NoncovalentBondId(0))
            .constraints();
        assert_eq!(view.intramolecular(), &intramolecular);
        assert_eq!(view.len(), constraints.len());
        assert_eq!(view.is_empty(), constraints.is_empty());
        assert_eq!(
            view.iter().collect::<Vec<_>>(),
            constraints.iter().collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::absent(None, Some(AtomConstraintForm::Valence(NumForm::Undetermined)))]
    #[case::top(
        Some(NumForm::Undetermined),
        Some(AtomConstraintForm::Valence(NumForm::Undetermined))
    )]
    #[case::literal(
        Some(NumForm::Lit(2)),
        Some(AtomConstraintForm::Valence(NumForm::Lit(2)))
    )]
    #[case::singleton(Some(NumForm::lit_set([2])), Some(AtomConstraintForm::Valence(NumForm::Lit(2))))]
    #[case::bottom(Some(NumForm::lit_set([])), None)]
    fn test_atom_constraints_view_asserted_normalization(
        #[case] assertion: Option<NumForm>,
        #[case] expected: Option<AtomConstraintForm>,
    ) {
        let mut atom = AtomForm::from_element(Element::C);
        if let Some(value) = assertion {
            atom.constraints.set(AtomConstraintForm::Valence(value));
        }
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom],
            ..Default::default()
        });
        assert_eq!(
            molecule
                .atom(AtomId(0))
                .constraints()
                .asserted(AtomConstraintKey::Valence),
            expected
        );
    }

    #[rstest]
    #[case::absent(
        None,
        false,
        Some(AromaticValenceForm::NotAromatic),
        Some(AromaticValenceForm::NotAromatic)
    )]
    #[case::vacuous(
        Some(AromaticValenceForm::Undetermined),
        false,
        Some(AromaticValenceForm::NotAromatic),
        Some(AromaticValenceForm::NotAromatic)
    )]
    #[case::bond_only(
        None,
        true,
        Some(AromaticValenceForm::NotAromatic),
        Some(AromaticValenceForm::Aromatic(NumForm::Undetermined))
    )]
    #[case::own_positive(
        Some(AromaticValenceForm::Aromatic(NumForm::Lit(1))),
        true,
        Some(AromaticValenceForm::Aromatic(NumForm::Lit(1))),
        Some(AromaticValenceForm::Aromatic(NumForm::Lit(1)))
    )]
    #[case::own_singleton(
        Some(AromaticValenceForm::Aromatic(NumForm::lit_set([1]))),
        true,
        Some(AromaticValenceForm::Aromatic(NumForm::Lit(1))),
        Some(AromaticValenceForm::Aromatic(NumForm::Lit(1)))
    )]
    #[case::own_bottom(Some(AromaticValenceForm::Aromatic(NumForm::lit_set([]))), true, None, None)]
    #[case::conflict(
        Some(AromaticValenceForm::NotAromatic),
        true,
        Some(AromaticValenceForm::NotAromatic),
        None
    )]
    fn test_atom_constraints_view_evidenced_complete_sources(
        #[case] own: Option<AromaticValenceForm>,
        #[case] bond_marked: bool,
        #[case] expected_asserted: Option<AromaticValenceForm>,
        #[case] expected: Option<AromaticValenceForm>,
    ) {
        let mut atom = AtomForm::from_element(Element::C);
        if let Some(value) = own {
            atom.constraints
                .set(AtomConstraintForm::AromaticValence(value));
        }
        let mut bond = BondForm::from_order(1);
        if bond_marked {
            bond.constraints.set(BondConstraintForm::aromatic(true));
        }
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![atom, AtomForm::from_element(Element::C)],
            bonds: vec![(AtomId(0), AtomId(1), bond)],
            ..Default::default()
        });
        let constraints = molecule.atom(AtomId(0)).constraints();
        assert_eq!(
            constraints.evidenced_complete(AtomConstraintKey::AromaticValence),
            expected.map(AtomConstraintForm::AromaticValence)
        );
        assert_eq!(
            constraints.asserted_complete(AtomConstraintKey::AromaticValence),
            expected_asserted.map(AtomConstraintForm::AromaticValence)
        );
        assert_eq!(
            constraints.derived(AtomConstraintKey::DonatedPairs),
            Some(AtomConstraintForm::DonatedPairs(NumForm::Undetermined))
        );
        assert_eq!(
            constraints.derived_complete(AtomConstraintKey::DonatedPairs),
            Some(AtomConstraintForm::DonatedPairs(NumForm::Lit(0)))
        );
    }

    #[rstest]
    fn test_atom_constraints_view_derived_mutation() {
        let mut molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        molecule.bond_mut(BondId(0)).attributes_mut().order = NumForm::lit_set([]);
        assert_eq!(molecule.atom(AtomId(0)).valence(), None);
        assert_eq!(molecule.bond(BondId(0)).order(), &NumForm::lit_set([]));
        molecule.bond_mut(BondId(0)).attributes_mut().order = NumForm::lit_set([2]);
        assert_eq!(molecule.atom(AtomId(0)).valence(), Some(NumForm::Lit(2)));
        assert_eq!(molecule.bond(BondId(0)).order(), &NumForm::lit_set([2]));
        molecule.atom_mut(AtomId(1)).attributes_mut().charge = NumForm::lit_set([]);
        assert_eq!(molecule.atom(AtomId(0)).valence(), Some(NumForm::Lit(2)));
    }

    #[rstest]
    #[case::literal(NumForm::Lit(2))]
    #[case::singleton(NumForm::lit_set([2]))]
    #[case::set(NumForm::lit_set([1, 2]))]
    #[case::unknown(NumForm::Undetermined)]
    fn test_atom_constraints_view_normalization(#[case] value: NumForm) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C).with_implicit_hydrogens(value.clone());
                3
            ],
            bonds: vec![
                (
                    AtomId(0),
                    AtomId(1),
                    BondForm {
                        order: value.clone(),
                        ..Default::default()
                    },
                ),
                (AtomId(1), AtomId(2), BondForm::from_order(1)),
                (AtomId(2), AtomId(0), BondForm::from_order(1)),
            ],
            ..Default::default()
        });
        let normal = molecule.clone().normalize().unwrap();
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        let before = molecule.atom(AtomId(0)).constraints().with_rings(&rings);
        let after = normal.atom(AtomId(0)).constraints().with_rings(&rings);
        for key in [
            AtomConstraintKey::Valence,
            AtomConstraintKey::TotalDegree,
            AtomConstraintKey::TotalHydrogens,
            AtomConstraintKey::TotalValence,
            AtomConstraintKey::RingValence,
        ] {
            assert_eq!(before.asserted(key), after.asserted(key));
            assert_eq!(before.asserted_complete(key), after.asserted_complete(key));
            assert_eq!(before.derived(key), after.derived(key));
            assert_eq!(before.derived_complete(key), after.derived_complete(key));
            assert_eq!(before.evidenced(key), after.evidenced(key));
            assert_eq!(
                before.evidenced_complete(key),
                after.evidenced_complete(key)
            );
        }
    }
}
