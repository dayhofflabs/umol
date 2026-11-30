//! Molecule-scope constraints, the `Constraint` combinator tree, and the
//! molecule-level `Constraints` store.

use std::collections::{HashMap, HashSet};
use std::mem;
use std::ops::ControlFlow;
use std::slice::Iter;
use std::vec::IntoIter;

use umol_perm::{DynPermutation, Permutation};

use super::super::bond::BondForm;
use super::super::boolean::BooleanValue;
use super::super::compact::MoleculeCompaction;
use super::super::correspondence::MoleculeCorrespondence;
use super::super::edit::{CascadedConstraints, ModifiedConstraint, RemovedConstraint};
use super::super::entity::{Entity, EntityKind};
use super::super::error::Contradiction;
use super::super::frame::OverlaysFrameAction;
use super::super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::super::num::NumForm;
use super::super::spin::UnpairedElectronsForm;
use super::super::stereo::StereoKind;
use super::super::traits::{FrameTransport, Lattice, Normalize, ReframeKind};
use super::aromatic::AromaticSystemConstraintForm;
use super::atom::AtomConstraintForm;
use super::bond::BondConstraintForm;
use super::dative::DativeBondConstraintForm;
use super::multicenter::MulticenterBondConstraintForm;
use super::noncovalent::NoncovalentBondConstraintForm;
use super::relational::RelationalConstraint;
use super::stereo::{StereoAtomConstraintForm, StereoBondConstraintForm};

pub(crate) trait ConstraintFrameActions {
    fn dative_bond_action(&self, id: DativeBondId) -> Option<&DynPermutation>;
    fn aromatic_system_action(&self, id: AromaticSystemId) -> Option<&DynPermutation>;
    fn multicenter_bond_action(&self, id: MulticenterBondId) -> Option<&DynPermutation>;
    fn noncovalent_bond_action(&self, id: NoncovalentBondId) -> Option<&DynPermutation>;
    fn stereo_atom_action(&self, id: StereoAtomId) -> Option<&Permutation>;
    fn stereo_bond_action(&self, id: StereoBondId) -> Option<&Permutation>;
}

#[derive(Default)]
pub(crate) struct ConstraintFrameActionMap {
    dative_bonds: HashMap<DativeBondId, DynPermutation>,
    aromatic_systems: HashMap<AromaticSystemId, DynPermutation>,
    multicenter_bonds: HashMap<MulticenterBondId, DynPermutation>,
    noncovalent_bonds: HashMap<NoncovalentBondId, DynPermutation>,
    stereo_atoms: HashMap<StereoAtomId, Permutation>,
    stereo_bonds: HashMap<StereoBondId, Permutation>,
}

impl ConstraintFrameActionMap {
    pub(crate) fn insert_dative_bond(&mut self, id: DativeBondId, action: DynPermutation) {
        self.dative_bonds.insert(id, action);
    }

    pub(crate) fn insert_aromatic_system(&mut self, id: AromaticSystemId, action: DynPermutation) {
        self.aromatic_systems.insert(id, action);
    }

    pub(crate) fn insert_multicenter_bond(
        &mut self,
        id: MulticenterBondId,
        action: DynPermutation,
    ) {
        self.multicenter_bonds.insert(id, action);
    }

    pub(crate) fn insert_noncovalent_bond(
        &mut self,
        id: NoncovalentBondId,
        action: DynPermutation,
    ) {
        self.noncovalent_bonds.insert(id, action);
    }

    pub(crate) fn insert_stereo_atom(&mut self, id: StereoAtomId, action: Permutation) {
        self.stereo_atoms.insert(id, action);
    }

    pub(crate) fn insert_stereo_bond(&mut self, id: StereoBondId, action: Permutation) {
        self.stereo_bonds.insert(id, action);
    }
}

impl ConstraintFrameActions for ConstraintFrameActionMap {
    fn dative_bond_action(&self, id: DativeBondId) -> Option<&DynPermutation> {
        self.dative_bonds.get(&id)
    }

    fn aromatic_system_action(&self, id: AromaticSystemId) -> Option<&DynPermutation> {
        self.aromatic_systems.get(&id)
    }

    fn multicenter_bond_action(&self, id: MulticenterBondId) -> Option<&DynPermutation> {
        self.multicenter_bonds.get(&id)
    }

    fn noncovalent_bond_action(&self, id: NoncovalentBondId) -> Option<&DynPermutation> {
        self.noncovalent_bonds.get(&id)
    }

    fn stereo_atom_action(&self, id: StereoAtomId) -> Option<&Permutation> {
        self.stereo_atoms.get(&id)
    }

    fn stereo_bond_action(&self, id: StereoBondId) -> Option<&Permutation> {
        self.stereo_bonds.get(&id)
    }
}

impl ConstraintFrameActions for OverlaysFrameAction {
    fn dative_bond_action(&self, id: DativeBondId) -> Option<&DynPermutation> {
        self.dative_bonds().action(id)
    }

    fn aromatic_system_action(&self, id: AromaticSystemId) -> Option<&DynPermutation> {
        self.aromatic_systems().action(id)
    }

    fn multicenter_bond_action(&self, id: MulticenterBondId) -> Option<&DynPermutation> {
        self.multicenter_bonds().action(id)
    }

    fn noncovalent_bond_action(&self, id: NoncovalentBondId) -> Option<&DynPermutation> {
        self.noncovalent_bonds().action(id)
    }

    fn stereo_atom_action(&self, id: StereoAtomId) -> Option<&Permutation> {
        self.stereo_atoms().action(id)
    }

    fn stereo_bond_action(&self, id: StereoBondId) -> Option<&Permutation> {
        self.stereo_bonds().action(id)
    }
}

#[derive(Default)]
pub(crate) struct ConstraintFrameActionDomain {
    dative_bonds: HashSet<DativeBondId>,
    aromatic_systems: HashSet<AromaticSystemId>,
    multicenter_bonds: HashSet<MulticenterBondId>,
    noncovalent_bonds: HashSet<NoncovalentBondId>,
    stereo_atoms: HashSet<StereoAtomId>,
    stereo_bonds: HashSet<StereoBondId>,
}

impl ConstraintFrameActionDomain {
    pub(crate) fn insert_dative_bond(&mut self, id: DativeBondId) {
        self.dative_bonds.insert(id);
    }

    pub(crate) fn insert_aromatic_system(&mut self, id: AromaticSystemId) {
        self.aromatic_systems.insert(id);
    }

    pub(crate) fn insert_multicenter_bond(&mut self, id: MulticenterBondId) {
        self.multicenter_bonds.insert(id);
    }

    pub(crate) fn insert_noncovalent_bond(&mut self, id: NoncovalentBondId) {
        self.noncovalent_bonds.insert(id);
    }

    pub(crate) fn insert_stereo_atom(&mut self, id: StereoAtomId) {
        self.stereo_atoms.insert(id);
    }

    pub(crate) fn insert_stereo_bond(&mut self, id: StereoBondId) {
        self.stereo_bonds.insert(id);
    }

    pub(crate) fn contains_dative_bond(&self, id: DativeBondId) -> bool {
        self.dative_bonds.contains(&id)
    }

    pub(crate) fn contains_aromatic_system(&self, id: AromaticSystemId) -> bool {
        self.aromatic_systems.contains(&id)
    }

    pub(crate) fn contains_multicenter_bond(&self, id: MulticenterBondId) -> bool {
        self.multicenter_bonds.contains(&id)
    }

    pub(crate) fn contains_noncovalent_bond(&self, id: NoncovalentBondId) -> bool {
        self.noncovalent_bonds.contains(&id)
    }

    pub(crate) fn contains_stereo_atom(&self, id: StereoAtomId) -> bool {
        self.stereo_atoms.contains(&id)
    }

    pub(crate) fn contains_stereo_bond(&self, id: StereoBondId) -> bool {
        self.stereo_bonds.contains(&id)
    }

    pub(crate) fn count(&self, entity_kind: EntityKind) -> usize {
        match entity_kind {
            EntityKind::Atom | EntityKind::Bond => 0,
            EntityKind::DativeBond => self.dative_bonds.len(),
            EntityKind::AromaticSystem => self.aromatic_systems.len(),
            EntityKind::MulticenterBond => self.multicenter_bonds.len(),
            EntityKind::NoncovalentBond => self.noncovalent_bonds.len(),
            EntityKind::StereoAtom => self.stereo_atoms.len(),
            EntityKind::StereoBond => self.stereo_bonds.len(),
        }
    }
}

/// Tree node type: per-entity leaf, molecule-scope leaf, relational leaf, or
/// combinator. The bare entity-leaf forms appear only inside a combinator
/// (e.g. `And(Atom(..), Bond(..))`) or a molecule-scope predicate;
/// unconditional per-entity value-only constraints live inline on the entity
/// form and are lifted there at DSL → IR conversion time. Cross-entity
/// ref-bearing constraints (e.g. a dative-bond donor identity, aromatic
/// system membership, noncovalent endpoints) live only at molecule scope
/// via `Relational`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Constraint {
    Atom(AtomId, AtomConstraintForm),
    Bond(BondId, BondConstraintForm),
    DativeBond(DativeBondId, DativeBondConstraintForm),
    AromaticSystem(AromaticSystemId, AromaticSystemConstraintForm),
    MulticenterBond(MulticenterBondId, MulticenterBondConstraintForm),
    NoncovalentBond(NoncovalentBondId, NoncovalentBondConstraintForm),
    StereoAtom(StereoAtomId, StereoKind, StereoAtomConstraintForm),
    StereoBond(StereoBondId, StereoKind, StereoBondConstraintForm),
    Relational(RelationalConstraint),
    Molecule(MoleculeConstraint),
    And(Vec<Constraint>),
    Or(Vec<Constraint>),
    Not(Box<Constraint>),
}

impl Constraint {
    /// A constraint is vacuous when it asserts nothing: the entity-leaf
    /// variants delegate to their inner `is_undetermined`; molecule-scope
    /// leaves delegate to `MoleculeConstraint::is_vacuous`. Combinators
    /// (`And`/`Or`) are vacuous only when empty; `Not(c)` is treated as
    /// non-vacuous (negating a vacuous claim is a meaningful unsat claim).
    /// `Relational` is always non-vacuous (no `Undetermined` payload to
    /// elide); the stereo leaves delegate to the inner `is_undetermined` (a
    /// `#o`/`#g` with an `Undetermined` relation constrains nothing).
    pub fn is_vacuous(&self) -> bool {
        match self {
            Self::Atom(_, c) => c.is_undetermined(),
            Self::Bond(_, c) => c.is_undetermined(),
            Self::DativeBond(_, c) => c.is_undetermined(),
            Self::AromaticSystem(_, c) => c.is_undetermined(),
            Self::MulticenterBond(_, c) => c.is_undetermined(),
            Self::NoncovalentBond(_, c) => c.is_undetermined(),
            Self::StereoAtom(_, _, c) => c.is_undetermined(),
            Self::StereoBond(_, _, c) => c.is_undetermined(),
            Self::Relational(_) => false,
            Self::Molecule(c) => c.is_vacuous(),
            Self::And(xs) | Self::Or(xs) => xs.is_empty(),
            Self::Not(_) => false,
        }
    }

    /// Whether any leaf in this constraint tree carries a ring constraint (`#x`, `#y`, `#R`).
    pub fn has_ring_constraints(&self) -> bool {
        self.any_leaf(|leaf| match leaf {
            Self::Atom(_, c) => c.key().is_ring(),
            Self::Bond(_, c) => c.key().is_ring(),
            Self::DativeBond(_, c) => c.key().is_ring(),
            Self::Relational(r) => r.has_ring_constraints(),
            Self::Molecule(m) => m.has_ring_constraints(),
            Self::AromaticSystem(..)
            | Self::MulticenterBond(..)
            | Self::NoncovalentBond(..)
            | Self::StereoAtom(..)
            | Self::StereoBond(..) => false,
            Self::And(_) | Self::Or(_) | Self::Not(_) => {
                unreachable!("leaf visitor skips combinators")
            }
        })
    }

    /// Visit every non-combinator leaf (`Atom`..`StereoBond`, `Relational`, `Molecule`)
    /// in left-to-right pre-order until traversal completes or `visitor` returns
    /// [`ControlFlow::Break`].
    pub fn visit_leaves<B>(
        &self,
        mut visitor: impl FnMut(&Constraint) -> ControlFlow<B>,
    ) -> ControlFlow<B> {
        fn visit<B>(
            constraint: &Constraint,
            visitor: &mut impl FnMut(&Constraint) -> ControlFlow<B>,
        ) -> ControlFlow<B> {
            match constraint {
                Constraint::And(children) | Constraint::Or(children) => {
                    for child in children {
                        visit(child, visitor)?;
                    }
                    ControlFlow::Continue(())
                }
                Constraint::Not(inner) => visit(inner, visitor),
                leaf => visitor(leaf),
            }
        }
        visit(self, &mut visitor)
    }

    /// Whether any non-combinator leaf satisfies `predicate`.
    pub fn any_leaf(&self, mut predicate: impl FnMut(&Constraint) -> bool) -> bool {
        self.visit_leaves(|leaf| {
            if predicate(leaf) {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        })
        .is_break()
    }

    /// Evaluate the propositional combinators (`And`, `Or`, `Not`) under strong
    /// Kleene (`K₃`) logic using `leaf` to evaluate each non-combinator leaf.
    ///
    /// Empty `And([])` and `Or([])` both evaluate to [`BooleanValue::True`]
    /// (matching [`Self::is_vacuous`] and [`Normalize`]); `And` short-circuits
    /// on `False` and `Or` on `True`.
    pub fn evaluate(&self, mut leaf: impl FnMut(&Constraint) -> BooleanValue) -> BooleanValue {
        fn evaluate_rec(
            constraint: &Constraint,
            leaf: &mut impl FnMut(&Constraint) -> BooleanValue,
        ) -> BooleanValue {
            match constraint {
                Constraint::And(children) => {
                    BooleanValue::all(children.iter().map(|child| evaluate_rec(child, leaf)))
                }
                Constraint::Or(children) => {
                    if children.is_empty() {
                        BooleanValue::True
                    } else {
                        BooleanValue::any(children.iter().map(|child| evaluate_rec(child, leaf)))
                    }
                }
                Constraint::Not(inner) => !evaluate_rec(inner, leaf),
                other => leaf(other),
            }
        }
        evaluate_rec(self, &mut leaf)
    }

    pub fn compact(self, compaction: &MoleculeCompaction) -> Option<Self> {
        match self {
            Constraint::Atom(id, c) => {
                let i = compaction.compact_atom(id)?;
                c.compact(compaction).map(|c| Constraint::Atom(i, c))
            }
            Constraint::Bond(id, c) => {
                let i = compaction.compact_bond(id)?;
                c.compact(compaction).map(|c| Constraint::Bond(i, c))
            }
            Constraint::DativeBond(id, c) => {
                let i = compaction.compact_dative_bond(id)?;
                c.compact(compaction).map(|c| Constraint::DativeBond(i, c))
            }
            Constraint::AromaticSystem(id, c) => {
                let i = compaction.compact_aromatic_system(id)?;
                c.compact(compaction)
                    .map(|c| Constraint::AromaticSystem(i, c))
            }
            Constraint::MulticenterBond(id, c) => {
                let i = compaction.compact_multicenter_bond(id)?;
                c.compact(compaction)
                    .map(|c| Constraint::MulticenterBond(i, c))
            }
            Constraint::NoncovalentBond(id, c) => {
                let i = compaction.compact_noncovalent_bond(id)?;
                c.compact(compaction)
                    .map(|c| Constraint::NoncovalentBond(i, c))
            }
            Constraint::StereoAtom(id, kind, c) => {
                let i = compaction.compact_stereo_atom(id)?;
                c.compact(compaction)
                    .map(|c| Constraint::StereoAtom(i, kind, c))
            }
            Constraint::StereoBond(id, kind, c) => {
                let i = compaction.compact_stereo_bond(id)?;
                c.compact(compaction)
                    .map(|c| Constraint::StereoBond(i, kind, c))
            }
            Constraint::Relational(r) => r.compact(compaction).map(Constraint::Relational),
            Constraint::Molecule(m) => m.compact(compaction).map(Constraint::Molecule),
            Constraint::And(xs) => xs
                .into_iter()
                .map(|c| c.compact(compaction))
                .collect::<Option<Vec<_>>>()
                .map(Constraint::And),
            Constraint::Or(xs) => xs
                .into_iter()
                .map(|c| c.compact(compaction))
                .collect::<Option<Vec<_>>>()
                .map(Constraint::Or),
            Constraint::Not(x) => x.compact(compaction).map(|c| Constraint::Not(Box::new(c))),
        }
    }

    /// Map every entity reference, preserving predicates and frame positions.
    ///
    /// # Panics
    /// Panics when a referenced entity has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every constraint reference")
    }

    /// Map every entity reference, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images. No constraint is dropped.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            Constraint::Atom(id, c) => {
                let i = correspondence.atoms().right_of(id)?;
                Constraint::Atom(i, c)
            }
            Constraint::Bond(id, c) => {
                let i = correspondence.bonds().right_of(id)?;
                Constraint::Bond(i, c)
            }
            Constraint::DativeBond(id, c) => {
                Constraint::DativeBond(correspondence.dative_bonds().right_of(id)?, c)
            }
            Constraint::AromaticSystem(id, c) => {
                Constraint::AromaticSystem(correspondence.aromatic_systems().right_of(id)?, c)
            }
            Constraint::MulticenterBond(id, c) => {
                Constraint::MulticenterBond(correspondence.multicenter_bonds().right_of(id)?, c)
            }
            Constraint::NoncovalentBond(id, c) => {
                Constraint::NoncovalentBond(correspondence.noncovalent_bonds().right_of(id)?, c)
            }
            Constraint::StereoAtom(id, kind, c) => {
                Constraint::StereoAtom(correspondence.stereo_atoms().right_of(id)?, kind, c)
            }
            Constraint::StereoBond(id, kind, c) => {
                Constraint::StereoBond(correspondence.stereo_bonds().right_of(id)?, kind, c)
            }
            Constraint::Relational(r) => Constraint::Relational(r.try_map(correspondence)?),
            Constraint::Molecule(m) => Constraint::Molecule(m.try_map(correspondence)?),
            Constraint::And(xs) => Constraint::And(
                xs.into_iter()
                    .map(|c| c.try_map(correspondence))
                    .collect::<Option<Vec<_>>>()?,
            ),
            Constraint::Or(xs) => Constraint::Or(
                xs.into_iter()
                    .map(|c| c.try_map(correspondence))
                    .collect::<Option<Vec<_>>>()?,
            ),
            Constraint::Not(x) => Constraint::Not(Box::new(x.try_map(correspondence)?)),
        })
    }

    pub(crate) fn collect_frame_action_domain(&self, domain: &mut ConstraintFrameActionDomain) {
        match self {
            Self::DativeBond(id, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_dative_bond(*id)
            }
            Self::AromaticSystem(id, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_aromatic_system(*id)
            }
            Self::MulticenterBond(id, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_multicenter_bond(*id)
            }
            Self::NoncovalentBond(id, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_noncovalent_bond(*id)
            }
            Self::StereoAtom(id, _, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_stereo_atom(*id)
            }
            Self::StereoBond(id, _, constraint)
                if constraint.key().reframe_kind() != ReframeKind::Independent =>
            {
                domain.insert_stereo_bond(*id)
            }
            Self::Relational(constraint) => constraint.collect_frame_action_domain(domain),
            Self::And(constraints) | Self::Or(constraints) => {
                for constraint in constraints {
                    constraint.collect_frame_action_domain(domain);
                }
            }
            Self::Not(constraint) => constraint.collect_frame_action_domain(domain),
            Self::Atom(..)
            | Self::Bond(..)
            | Self::DativeBond(..)
            | Self::AromaticSystem(..)
            | Self::MulticenterBond(..)
            | Self::NoncovalentBond(..)
            | Self::StereoAtom(..)
            | Self::StereoBond(..)
            | Self::Molecule(..) => {}
        }
    }

    pub(crate) fn reframe_by_actions(
        self,
        actions: &impl ConstraintFrameActions,
    ) -> Result<Self, Entity> {
        Ok(match self {
            Self::DativeBond(id, constraint) => {
                if constraint.key().reframe_kind() != ReframeKind::Independent {
                    let action = actions
                        .dative_bond_action(id)
                        .ok_or(Entity::DativeBond(id))?;
                    Self::DativeBond(
                        id,
                        constraint
                            .reframe_by(action)
                            .ok_or(Entity::DativeBond(id))?,
                    )
                } else {
                    Self::DativeBond(id, constraint)
                }
            }
            Self::AromaticSystem(id, constraint) => {
                if constraint.key().reframe_kind() != ReframeKind::Independent {
                    let action = actions
                        .aromatic_system_action(id)
                        .ok_or(Entity::AromaticSystem(id))?;
                    Self::AromaticSystem(
                        id,
                        constraint
                            .reframe_by(action)
                            .ok_or(Entity::AromaticSystem(id))?,
                    )
                } else {
                    Self::AromaticSystem(id, constraint)
                }
            }
            Self::MulticenterBond(id, constraint) => {
                if constraint.key().reframe_kind() != ReframeKind::Independent {
                    let action = actions
                        .multicenter_bond_action(id)
                        .ok_or(Entity::MulticenterBond(id))?;
                    Self::MulticenterBond(
                        id,
                        constraint
                            .reframe_by(action)
                            .ok_or(Entity::MulticenterBond(id))?,
                    )
                } else {
                    Self::MulticenterBond(id, constraint)
                }
            }
            Self::NoncovalentBond(id, constraint) => {
                if constraint.key().reframe_kind() != ReframeKind::Independent {
                    let action = actions
                        .noncovalent_bond_action(id)
                        .ok_or(Entity::NoncovalentBond(id))?;
                    Self::NoncovalentBond(
                        id,
                        constraint
                            .reframe_by(action)
                            .ok_or(Entity::NoncovalentBond(id))?,
                    )
                } else {
                    Self::NoncovalentBond(id, constraint)
                }
            }
            Self::StereoAtom(id, kind, constraint) => {
                if constraint.key().reframe_kind() == ReframeKind::Independent {
                    Self::StereoAtom(id, kind, constraint)
                } else {
                    let entity = Entity::StereoAtom(id);
                    let action = actions.stereo_atom_action(id).ok_or(entity)?;
                    if !kind.class_key().space().allows(*action) {
                        return Err(entity);
                    }
                    Self::StereoAtom(id, kind, constraint.reframe_by(action).ok_or(entity)?)
                }
            }
            Self::StereoBond(id, kind, constraint) => {
                if constraint.key().reframe_kind() == ReframeKind::Independent {
                    Self::StereoBond(id, kind, constraint)
                } else {
                    let entity = Entity::StereoBond(id);
                    let action = actions.stereo_bond_action(id).ok_or(entity)?;
                    if !kind.class_key().space().allows(*action) {
                        return Err(entity);
                    }
                    Self::StereoBond(id, kind, constraint.reframe_by(action).ok_or(entity)?)
                }
            }
            Self::Relational(constraint) => {
                Self::Relational(constraint.reframe_by_actions(actions)?)
            }
            Self::And(constraints) => Self::And(
                constraints
                    .into_iter()
                    .map(|constraint| constraint.reframe_by_actions(actions))
                    .collect::<Result<Vec<_>, _>>()?,
            ),
            Self::Or(constraints) => Self::Or(
                constraints
                    .into_iter()
                    .map(|constraint| constraint.reframe_by_actions(actions))
                    .collect::<Result<Vec<_>, _>>()?,
            ),
            Self::Not(constraint) => Self::Not(Box::new(constraint.reframe_by_actions(actions)?)),
            invariant @ (Self::Atom(..) | Self::Bond(..) | Self::Molecule(..)) => invariant,
        })
    }
}

impl FrameTransport for Constraint {
    type Action = OverlaysFrameAction;

    fn reframe_by(self, actions: &Self::Action) -> Option<Self> {
        self.reframe_by_actions(actions).ok()
    }
}

impl Normalize for Constraint {
    /// Normalize the inner predicate of each leaf; for `And`/`Or`, recurse,
    /// flatten the same combinator, drop empty `And`/`Or`, sort + dedup
    /// children by the `Constraint` order, then reduce a trivial wrapper — a
    /// singleton `And`/`Or` is its element. `Not` canonicalizes its inner
    /// node.
    fn normalize(self) -> Result<Self, Contradiction> {
        Ok(match self {
            Self::Atom(id, c) => Self::Atom(id, c.normalize()?),
            Self::Bond(id, c) => Self::Bond(id, c.normalize()?),
            Self::DativeBond(id, c) => Self::DativeBond(id, c.normalize()?),
            Self::AromaticSystem(id, c) => Self::AromaticSystem(id, c.normalize()?),
            Self::MulticenterBond(id, c) => Self::MulticenterBond(id, c.normalize()?),
            Self::NoncovalentBond(id, c) => Self::NoncovalentBond(id, c.normalize()?),
            Self::StereoAtom(id, kind, c) => Self::StereoAtom(id, kind, c.normalize()?),
            Self::StereoBond(id, kind, c) => Self::StereoBond(id, kind, c.normalize()?),
            Self::Relational(r) => Self::Relational(r.normalize()?),
            Self::Molecule(m) => Self::Molecule(m.normalize()?),
            Self::And(xs) => {
                let mut children = normalize_logical_constraints(xs, true)?;
                if children.len() == 1 {
                    children.remove(0)
                } else {
                    Self::And(children)
                }
            }
            Self::Or(xs) => {
                let mut children = normalize_logical_constraints(xs, false)?;
                if children.len() == 1 {
                    children.remove(0)
                } else {
                    Self::Or(children)
                }
            }
            Self::Not(c) => Self::Not(Box::new((*c).normalize()?)),
        })
    }
}

impl Normalize for Constraints {
    /// Normalize each stored constraint on its own: a top-level `And` stays one constraint, as an
    /// `Or` does. Drop empty `And`/`Or`, then sort + dedup.
    fn normalize(self) -> Result<Self, Contradiction> {
        let mut constraints = Vec::with_capacity(self.0.len());
        for constraint in self.0 {
            match constraint.normalize()? {
                Constraint::And(inner) | Constraint::Or(inner) if inner.is_empty() => {}
                other => constraints.push(other),
            }
        }
        constraints.sort();
        constraints.dedup();
        Ok(Self(constraints))
    }
}

impl FrameTransport for Constraints {
    type Action = OverlaysFrameAction;

    fn reframe_by(self, actions: &Self::Action) -> Option<Self> {
        self.reframe_by_actions(actions).ok()
    }
}

impl Constraints {
    pub(crate) fn frame_action_domain(&self) -> ConstraintFrameActionDomain {
        let mut domain = ConstraintFrameActionDomain::default();
        for constraint in &self.0 {
            constraint.collect_frame_action_domain(&mut domain);
        }
        domain
    }

    pub(crate) fn reframe_by_actions(
        self,
        actions: &impl ConstraintFrameActions,
    ) -> Result<Self, Entity> {
        self.into_iter()
            .map(|constraint| constraint.reframe_by_actions(actions))
            .collect::<Result<Vec<_>, _>>()
            .map(Self)
    }
}

/// Normalize each child, splice same-combinator children (flatten), drop
/// empty `And`/`Or`, then sort + dedup. `is_and` selects which combinator is the
/// parent: `true` flattens nested `And`, `false` flattens nested `Or`.
fn normalize_logical_constraints(
    constraints: Vec<Constraint>,
    is_and: bool,
) -> Result<Vec<Constraint>, Contradiction> {
    let mut out = Vec::new();
    for child in constraints {
        match child.normalize()? {
            Constraint::And(inner) if is_and => out.extend(inner),
            Constraint::Or(inner) if !is_and => out.extend(inner),
            Constraint::And(inner) | Constraint::Or(inner) if inner.is_empty() => {}
            other => out.push(other),
        }
    }
    out.sort();
    out.dedup();
    Ok(out)
}

/// Molecule-level constraint store: a flat list of `Constraint` tree nodes
/// (molecule-scope predicates, combinators, and entity-leaves that appear
/// inside combinators). Unconditional per-entity constraints live on the
/// entity form's own `constraints` field; the DSL parser lifts them there.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Constraints(Vec<Constraint>);

impl Constraints {
    pub fn new() -> Self {
        Self(Vec::new())
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn as_slice(&self) -> &[Constraint] {
        &self.0
    }

    pub fn iter(&self) -> Iter<'_, Constraint> {
        self.0.iter()
    }

    /// Whether any stored constraint carries a ring constraint (`#x`, `#y`, `#R`).
    pub fn has_ring_constraints(&self) -> bool {
        self.0.iter().any(Constraint::has_ring_constraints)
    }

    /// Visit every non-combinator leaf across all stored constraints in order
    /// until traversal completes or `visitor` returns [`ControlFlow::Break`].
    pub fn visit_leaves<B>(
        &self,
        mut visitor: impl FnMut(&Constraint) -> ControlFlow<B>,
    ) -> ControlFlow<B> {
        for constraint in &self.0 {
            constraint.visit_leaves(&mut visitor)?;
        }
        ControlFlow::Continue(())
    }

    /// Whether any non-combinator leaf across all stored constraints satisfies `predicate`.
    pub fn any_leaf(&self, mut predicate: impl FnMut(&Constraint) -> bool) -> bool {
        self.visit_leaves(|leaf| {
            if predicate(leaf) {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        })
        .is_break()
    }

    /// Evaluate all stored constraints as a strong Kleene (`K₃`) conjunction
    /// using `leaf` to evaluate each non-combinator leaf (`True` when empty).
    pub fn evaluate(&self, mut leaf: impl FnMut(&Constraint) -> BooleanValue) -> BooleanValue {
        BooleanValue::all(
            self.0
                .iter()
                .map(|constraint| constraint.evaluate(&mut leaf)),
        )
    }

    pub fn push(&mut self, c: Constraint) {
        self.0.push(c);
    }

    /// Append constraints in order, preserving duplicates and raw forms.
    ///
    /// Entries move into storage without normalization or reference checks.
    /// Empty input leaves the collection unchanged.
    pub fn extend(&mut self, constraints: impl IntoIterator<Item = Constraint>) {
        self.0.extend(constraints);
    }

    pub fn remove_at(&mut self, position: usize) -> Constraint {
        self.0.remove(position)
    }

    pub fn retain(&mut self, mut f: impl FnMut(&Constraint) -> bool) {
        self.0.retain(|c| f(c));
    }

    pub fn take(&mut self) -> Vec<Constraint> {
        mem::take(&mut self.0)
    }

    pub fn clear(&mut self) {
        self.0.clear();
    }

    /// Remap entity indices. Entries that reference a removed entity (directly
    /// or via a combinator subtree) are dropped.
    pub fn compact(self, compaction: &MoleculeCompaction) -> Self {
        Self(
            self.0
                .into_iter()
                .filter_map(|c| c.compact(compaction))
                .collect(),
        )
    }

    /// Remap entity ids and record removed or rewritten constraints at their original positions.
    ///
    /// Entries referencing a removed entity are dropped, including compound entries
    /// with such a reference in a subtree. Surviving entries retain their order.
    ///
    /// # Semantic properties
    ///
    /// Produces the same constraints as [`Self::compact`]. Restoring the returned
    /// changes recovers the original list, including its order and duplicates.
    pub fn tracked_compact(self, compaction: &MoleculeCompaction) -> (Self, CascadedConstraints) {
        let mut update = CascadedConstraints::default();
        let mut next = Vec::new();
        for (position, constraint) in self.0.into_iter().enumerate() {
            match constraint.clone().compact(compaction) {
                Some(mapped) => {
                    if mapped != constraint {
                        update.modified.push(ModifiedConstraint {
                            position,
                            old: constraint,
                            new: mapped.clone(),
                        });
                    }
                    next.push(mapped);
                }
                None => update.removed.push(RemovedConstraint {
                    position,
                    constraint,
                }),
            }
        }
        (Self(next), update)
    }

    /// Restore removed entries and rewritten values at their recorded positions.
    ///
    /// Changes must describe the removal or compaction being undone. Saved values
    /// are cloned; surviving entries move without normalization or reference checks.
    /// Manipulated or mismatched history does not panic; its result is unspecified.
    ///
    /// # Semantic properties
    ///
    /// Matching history recovers the original list with its order and duplicates.
    /// Entries not recorded as modified retain their current values. Empty changes
    /// leave storage unchanged. Public-API properties in `tests/property/constraint.rs`
    /// exercise compaction/restoration and manipulated-history panic freedom.
    pub fn restore(&mut self, changes: &CascadedConstraints) {
        if changes.is_empty() {
            return;
        }
        let mut restored = vec![None; self.0.len() + changes.removed.len()];
        for entry in &changes.removed {
            if let Some(slot) = restored.get_mut(entry.position) {
                *slot = Some(entry.constraint.clone());
            }
        }
        let mut current = mem::take(&mut self.0).into_iter();
        for slot in &mut restored {
            if slot.is_none() {
                *slot = current.next();
            }
        }
        for entry in &changes.modified {
            if let Some(slot) = restored.get_mut(entry.position) {
                *slot = Some(entry.old.clone());
            }
        }
        self.0 = restored.into_iter().flatten().collect();
    }
}

impl FromIterator<Constraint> for Constraints {
    fn from_iter<I: IntoIterator<Item = Constraint>>(iter: I) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl IntoIterator for Constraints {
    type Item = Constraint;
    type IntoIter = IntoIter<Constraint>;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl From<Constraint> for Constraints {
    fn from(c: Constraint) -> Self {
        Self(vec![c])
    }
}

impl From<Vec<Constraint>> for Constraints {
    fn from(cs: Vec<Constraint>) -> Self {
        Self(cs)
    }
}

/// Recursive simple-path predicate over localized bonds.
///
/// A path expression describes the bond-label sequence of a simple path
/// (no repeated vertices) between two endpoints in a molecule's localized-bond
/// topology.
///
/// # Semantic properties
///
/// [`Normalize::normalize`] normalizes nested [`BondForm`] and [`NumForm`] values
/// and collapses single-step repetitions (`Repeat { expr, count: NumForm::Lit(1) }`)
/// to their inner expression. Normalization is idempotent and returns
/// `Err(Contradiction)` when an inner form is unsatisfiable.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PathExpr {
    /// One localized bond satisfying the pattern.
    Bond(BondForm),
    /// The inner expression repeated a number of times satisfying `count`.
    Repeat { expr: Box<PathExpr>, count: NumForm },
}

impl PathExpr {
    /// Construct a single-bond path step.
    pub fn bond(bond: BondForm) -> Self {
        Self::Bond(bond)
    }

    /// Construct a repeated path expression.
    pub fn repeat(expr: Self, count: NumForm) -> Self {
        Self::Repeat {
            expr: Box::new(expr),
            count,
        }
    }

    /// Reverse the traversal direction of this path expression.
    ///
    /// On an undirected localized-bond graph, `Path(start, end, expr)` is
    /// equivalent to `Path(end, start, expr.reverse())`.
    pub fn reverse(self) -> Self {
        match self {
            Self::Bond(bond) => Self::Bond(bond),
            Self::Repeat { expr, count } => Self::Repeat {
                expr: Box::new(expr.reverse()),
                count,
            },
        }
    }

    /// Whether this expression contains any ring constraint (`#R`).
    pub fn has_ring_constraints(&self) -> bool {
        match self {
            Self::Bond(bond) => bond.constraints.has_ring_constraints(),
            Self::Repeat { expr, .. } => expr.has_ring_constraints(),
        }
    }

    /// Whether this expression contains any `Repeat` layer.
    pub fn has_repeat(&self) -> bool {
        match self {
            Self::Bond(_) => false,
            Self::Repeat { .. } => true,
        }
    }

    /// Whether this expression is a single localized-bond step (`PathExpr::Bond`).
    pub fn is_single_bond(&self) -> bool {
        matches!(self, Self::Bond(_))
    }
}

impl Normalize for PathExpr {
    fn normalize(self) -> Result<Self, Contradiction> {
        match self {
            Self::Bond(bond) => Ok(Self::Bond(bond.normalize()?)),
            Self::Repeat { expr, count } => {
                let expr = expr.normalize()?;
                let count = count.normalize()?;
                if count == NumForm::Lit(1) {
                    Ok(expr)
                } else {
                    Ok(Self::Repeat {
                        expr: Box::new(expr),
                        count,
                    })
                }
            }
        }
    }
}

/// Molecule-scope predicates: non-logical, unanchored assertions whose scope
/// is the molecule as a whole, a declared subset of entities, or an atom pair.
///
/// For `ChargeSum` / `UnpairedElectronCoupling` / `BondOrderSum`, an `atoms`
/// (or `bonds`) value of `None` denotes the entire molecule's atoms (or bonds),
/// making the predicate stable across structural growth. `Some(vec)` denotes a
/// fixed subset. `Connected` asserts whole-molecule localized-bond connectivity
/// (at most one connected component). `Path` relates two endpoints through the
/// localized-bond simple paths between them.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MoleculeConstraint {
    ChargeSum {
        atoms: Option<Vec<AtomId>>,
        sum: NumForm,
    },
    UnpairedElectronCoupling {
        atoms: Option<Vec<AtomId>>,
        unpaired_electrons: UnpairedElectronsForm,
    },
    BondOrderSum {
        bonds: Option<Vec<BondId>>,
        sum: NumForm,
    },
    Connected,
    Path {
        start: AtomId,
        end: AtomId,
        expr: PathExpr,
    },
}

impl MoleculeConstraint {
    /// A constraint is vacuous when its value-bearing payload is
    /// `Undetermined`: `ChargeSum`/`BondOrderSum` with `Undetermined` sum,
    /// `UnpairedElectronCoupling` with both unpaired-electron fields
    /// `Undetermined`. `Connected` and `Path` are structural and never vacuous
    /// in this sense.
    pub fn is_vacuous(&self) -> bool {
        match self {
            Self::ChargeSum { sum, .. } => sum.is_undetermined(),
            Self::BondOrderSum { sum, .. } => sum.is_undetermined(),
            Self::UnpairedElectronCoupling {
                unpaired_electrons, ..
            } => unpaired_electrons.is_undetermined(),
            Self::Connected | Self::Path { .. } => false,
        }
    }

    /// Whether this constraint carries any ring constraint (`#R`).
    pub fn has_ring_constraints(&self) -> bool {
        match self {
            Self::Path { expr, .. } => expr.has_ring_constraints(),
            Self::ChargeSum { .. }
            | Self::UnpairedElectronCoupling { .. }
            | Self::BondOrderSum { .. }
            | Self::Connected => false,
        }
    }

    pub fn compact(self, compaction: &MoleculeCompaction) -> Option<Self> {
        match self {
            MoleculeConstraint::ChargeSum { atoms, sum } => {
                let atoms = compact_atom_subset(atoms, compaction)?;
                Some(MoleculeConstraint::ChargeSum { atoms, sum })
            }
            MoleculeConstraint::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => {
                let atoms = compact_atom_subset(atoms, compaction)?;
                Some(MoleculeConstraint::UnpairedElectronCoupling {
                    atoms,
                    unpaired_electrons,
                })
            }
            MoleculeConstraint::BondOrderSum { bonds, sum } => {
                let bonds = compact_bond_subset(bonds, compaction)?;
                Some(MoleculeConstraint::BondOrderSum { bonds, sum })
            }
            MoleculeConstraint::Connected => Some(MoleculeConstraint::Connected),
            MoleculeConstraint::Path { start, end, expr } => {
                let start = compaction.compact_atom(start)?;
                let end = compaction.compact_atom(end)?;
                Some(MoleculeConstraint::Path { start, end, expr })
            }
        }
    }

    /// Map every entity reference, preserving predicates and frame positions.
    ///
    /// # Panics
    /// Panics when a referenced entity has no image in `correspondence`.
    pub fn map(self, correspondence: &MoleculeCorrespondence) -> Self {
        self.try_map(correspondence)
            .expect("correspondence must cover every constraint reference")
    }

    /// Map every entity reference, or return `None` if any reference has no image.
    /// Unreferenced entities need not have images. No constraint is dropped.
    pub fn try_map(self, correspondence: &MoleculeCorrespondence) -> Option<Self> {
        Some(match self {
            MoleculeConstraint::ChargeSum { atoms, sum } => MoleculeConstraint::ChargeSum {
                atoms: map_atom_subset(atoms, correspondence)?,
                sum,
            },
            MoleculeConstraint::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => MoleculeConstraint::UnpairedElectronCoupling {
                atoms: map_atom_subset(atoms, correspondence)?,
                unpaired_electrons,
            },
            MoleculeConstraint::BondOrderSum { bonds, sum } => MoleculeConstraint::BondOrderSum {
                bonds: map_bond_subset(bonds, correspondence)?,
                sum,
            },
            MoleculeConstraint::Connected => MoleculeConstraint::Connected,
            MoleculeConstraint::Path { start, end, expr } => MoleculeConstraint::Path {
                start: correspondence.atoms().right_of(start)?,
                end: correspondence.atoms().right_of(end)?,
                expr,
            },
        })
    }
}

impl Normalize for MoleculeConstraint {
    /// Normalize value payloads (`sum`, `unpaired_electrons`, `expr`), sort and
    /// deduplicate each atom/bond subset, and orient `Path` endpoints so
    /// `start <= end` (reversing `expr` when swapped).
    fn normalize(self) -> Result<Self, Contradiction> {
        fn normalize_subset<T: Ord>(mut values: Vec<T>) -> Vec<T> {
            values.sort_unstable();
            values.dedup();
            values
        }
        Ok(match self {
            Self::ChargeSum { atoms, sum } => Self::ChargeSum {
                atoms: atoms.map(normalize_subset),
                sum: sum.normalize()?,
            },
            Self::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => Self::UnpairedElectronCoupling {
                atoms: atoms.map(normalize_subset),
                unpaired_electrons: unpaired_electrons.normalize()?,
            },
            Self::BondOrderSum { bonds, sum } => Self::BondOrderSum {
                bonds: bonds.map(normalize_subset),
                sum: sum.normalize()?,
            },
            Self::Connected => Self::Connected,
            Self::Path { start, end, expr } => {
                let expr = expr.normalize()?;
                if start <= end {
                    Self::Path { start, end, expr }
                } else {
                    Self::Path {
                        start: end,
                        end: start,
                        expr: expr.reverse(),
                    }
                }
            }
        })
    }
}

/// Remap an `Option<Vec<AtomId>>`. `None` (all atoms) passes through.
/// `Some(vec)` compacts each element; if any atom was removed the whole
/// constraint is dropped (returns outer `None`).
fn compact_atom_subset(
    atoms: Option<Vec<AtomId>>,
    compaction: &MoleculeCompaction,
) -> Option<Option<Vec<AtomId>>> {
    match atoms {
        None => Some(None),
        Some(vec) => vec
            .into_iter()
            .map(|a| compaction.compact_atom(a))
            .collect::<Option<Vec<_>>>()
            .map(Some),
    }
}

/// Remap an `Option<Vec<BondId>>`. Same semantics as `compact_atom_subset`.
fn compact_bond_subset(
    bonds: Option<Vec<BondId>>,
    compaction: &MoleculeCompaction,
) -> Option<Option<Vec<BondId>>> {
    match bonds {
        None => Some(None),
        Some(vec) => vec
            .into_iter()
            .map(|b| compaction.compact_bond(b))
            .collect::<Option<Vec<_>>>()
            .map(Some),
    }
}

fn map_atom_subset(
    atoms: Option<Vec<AtomId>>,
    correspondence: &MoleculeCorrespondence,
) -> Option<Option<Vec<AtomId>>> {
    match atoms {
        None => Some(None),
        Some(ids) => ids
            .into_iter()
            .map(|id| correspondence.atoms().right_of(id))
            .collect::<Option<Vec<_>>>()
            .map(Some),
    }
}

fn map_bond_subset(
    bonds: Option<Vec<BondId>>,
    correspondence: &MoleculeCorrespondence,
) -> Option<Option<Vec<BondId>>> {
    match bonds {
        None => Some(None),
        Some(ids) => ids
            .into_iter()
            .map(|id| correspondence.bonds().right_of(id))
            .collect::<Option<Vec<_>>>()
            .map(Some),
    }
}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;

    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_graph_core::{Compaction, Correspondence, EdgeId, GraphCompaction, NodeId};
    use umol_perm::{DynPermutation, Permutation};

    use super::*;
    use crate::ir::constraint::RingScope;
    use crate::ir::frame::{
        AromaticSystemsFrameAction, DativeBondsFrameAction, MulticenterBondsFrameAction,
        NoncovalentBondsFrameAction, StereoAtomsFrameAction, StereoBondsFrameAction,
    };
    use crate::ir::id::{
        AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
        StereoLigandPosition,
    };
    use crate::ir::num::{ArithExpr, NumForm};
    use crate::ir::spin::UnpairedElectronsForm;
    use crate::ir::{
        BooleanForm, StereoLigandPair, Stereogenicity, StereogenicityForm, Topicity, TopicityForm,
        TopicityRelationForm,
    };

    #[fixture]
    fn overlays_frame_action() -> OverlaysFrameAction {
        OverlaysFrameAction::new(
            DativeBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            AromaticSystemsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            MulticenterBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
            NoncovalentBondsFrameAction::from_vec(vec![
                DynPermutation::try_from(vec![1, 0]).expect("action is a permutation")
            ])
            .expect("action is admissible"),
            StereoAtomsFrameAction::from_vec(vec![Permutation::from_image(&[1, 0, 2, 3])])
                .expect("action is admissible"),
            StereoBondsFrameAction::from_vec(vec![]).expect("actions are admissible"),
        )
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::frame_invariant(
        Constraints::from(vec![Constraint::And(vec![
            Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(true)),
            Constraint::AromaticSystem(AromaticSystemId(0), AromaticSystemConstraintForm::electron_count(6)),
            Constraint::MulticenterBond(MulticenterBondId(0), MulticenterBondConstraintForm::electron_count(2)),
            Constraint::NoncovalentBond(NoncovalentBondId(0), NoncovalentBondConstraintForm::intramolecular(true)),
            Constraint::StereoAtom(
                StereoAtomId(0),
                StereoKind::Tetrahedral,
                StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic)),
            ),
            Constraint::StereoBond(
                StereoBondId(0),
                StereoKind::CisTrans,
                StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic)),
            ),
        ])]),
        [false, false, false, false, false, false],
    )]
    #[case::frame_relative(
        Constraints::from(vec![Constraint::Not(Box::new(Constraint::And(vec![
            Constraint::Relational(RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::valence(4)),
                    Box::new(AtomConstraintForm::degree(2)),
                ],
            }),
            Constraint::StereoAtom(
                StereoAtomId(0),
                StereoKind::Tetrahedral,
                StereoAtomConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(1)),
                    relation: TopicityRelationForm::Lit(Topicity::Homotopic),
                }),
            ),
            Constraint::StereoBond(
                StereoBondId(0),
                StereoKind::CisTrans,
                StereoBondConstraintForm::Topicity(TopicityForm {
                    pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(1)),
                    relation: TopicityRelationForm::Lit(Topicity::Enantiotopic),
                }),
            ),
        ])))]),
        [false, false, false, true, true, true],
    )]
    fn test_constraints_frame_action_domain(
        #[case] constraints: Constraints,
        #[case] expected: [bool; 6],
    ) {
        let domain = constraints.frame_action_domain();

        assert_eq!(domain.contains_dative_bond(DativeBondId(0)), expected[0]);
        assert_eq!(domain.contains_aromatic_system(AromaticSystemId(0)), expected[1]);
        assert_eq!(domain.contains_multicenter_bond(MulticenterBondId(0)), expected[2]);
        assert_eq!(domain.contains_noncovalent_bond(NoncovalentBondId(0)), expected[3]);
        assert_eq!(domain.contains_stereo_atom(StereoAtomId(0)), expected[4]);
        assert_eq!(domain.contains_stereo_bond(StereoBondId(0)), expected[5]);
        assert_eq!(domain.count(EntityKind::DativeBond), usize::from(expected[0]));
        assert_eq!(domain.count(EntityKind::AromaticSystem), usize::from(expected[1]));
        assert_eq!(domain.count(EntityKind::MulticenterBond), usize::from(expected[2]));
        assert_eq!(domain.count(EntityKind::NoncovalentBond), usize::from(expected[3]));
        assert_eq!(domain.count(EntityKind::StereoAtom), usize::from(expected[4]));
        assert_eq!(domain.count(EntityKind::StereoBond), usize::from(expected[5]));
    }

    fn id_compaction(removed_nodes: Vec<u32>, removed_edges: Vec<u32>) -> MoleculeCompaction {
        MoleculeCompaction::new(
            GraphCompaction::new(
                Compaction::new(6, removed_nodes.into_iter().map(NodeId).collect()).unwrap(),
                Compaction::new(6, removed_edges.into_iter().map(EdgeId).collect()).unwrap(),
            ),
            Compaction::identity(6),
            Compaction::identity(6),
            Compaction::identity(6),
            Compaction::identity(6),
            Compaction::identity(6),
            Compaction::identity(6),
        )
    }

    fn relation_compaction(
        removed_dative: Vec<u32>,
        removed_aromatic: Vec<u32>,
        removed_multicenter: Vec<u32>,
        removed_noncovalent: Vec<u32>,
        removed_stereo_atoms: Vec<u32>,
        removed_stereo_bonds: Vec<u32>,
    ) -> MoleculeCompaction {
        MoleculeCompaction::new(
            GraphCompaction::new(Compaction::identity(6), Compaction::identity(6)),
            Compaction::new(6, removed_dative.into_iter().map(DativeBondId).collect()).unwrap(),
            Compaction::new(
                6,
                removed_aromatic.into_iter().map(AromaticSystemId).collect(),
            )
            .unwrap(),
            Compaction::new(
                6,
                removed_multicenter
                    .into_iter()
                    .map(MulticenterBondId)
                    .collect(),
            )
            .unwrap(),
            Compaction::new(
                6,
                removed_noncovalent
                    .into_iter()
                    .map(NoncovalentBondId)
                    .collect(),
            )
            .unwrap(),
            Compaction::new(
                6,
                removed_stereo_atoms.into_iter().map(StereoAtomId).collect(),
            )
            .unwrap(),
            Compaction::new(
                6,
                removed_stereo_bonds.into_iter().map(StereoBondId).collect(),
            )
            .unwrap(),
        )
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_lit(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)), false)]
    #[case::atom_undetermined(Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::Undetermined)), true)]
    #[case::bond_lit(Constraint::Bond(BondId(0), BondConstraintForm::ring_membership(RingScope::Size(6), 1)), false)]
    #[case::bond_undetermined(Constraint::Bond(BondId(0), BondConstraintForm::ring_membership(RingScope::All, NumForm::Undetermined)), true)]
    #[case::bond_aromatic_flag(Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))), false)]
    #[case::dative_undetermined(Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::ring_membership(RingScope::All, NumForm::Undetermined)), true)]
    #[case::aromatic_system_undetermined(Constraint::AromaticSystem(AromaticSystemId(0),
        AromaticSystemConstraintForm::ElectronCount(NumForm::Undetermined)), true)]
    #[case::multicenter_undetermined(Constraint::MulticenterBond(MulticenterBondId(0),
        MulticenterBondConstraintForm::ElectronCount(NumForm::Undetermined)), true)]
    #[case::relational(Constraint::Relational(RelationalConstraint::DativeBondDonor {
        bond: DativeBondId(0), atom: AtomId(0) }), false)]
    #[case::molecule_undetermined(Constraint::Molecule(MoleculeConstraint::ChargeSum {
        atoms: None, sum: NumForm::Undetermined }), true)]
    #[case::molecule_lit(Constraint::Molecule(MoleculeConstraint::ChargeSum {
        atoms: None, sum: NumForm::Lit(0) }), false)]
    #[case::and_empty(Constraint::And(vec![]), true)]
    #[case::and_nonempty(Constraint::And(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]), false)]
    #[case::or_empty(Constraint::Or(vec![]), true)]
    #[case::or_nonempty(Constraint::Or(vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))]), false)]
    #[case::not(Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)))), false)]
    fn test_constraint_is_vacuous(#[case] c: Constraint, #[case] expected: bool) {
        assert_eq!(c.is_vacuous(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::leaf_folds(
        Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::arith_expr(ArithExpr::Lit(4)))),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::and_flattens_nested(
        Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::And(vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))]),
        ]),
        Ok(Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ])),
    )]
    #[case::and_drops_empty_or_child_and_reduces(
        Constraint::And(vec![Constraint::Or(vec![]), Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::and_sorts_and_dedups(
        Constraint::And(vec![
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
        ]),
        Ok(Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ])),
    )]
    #[case::or_flattens_nested(
        Constraint::Or(vec![
            Constraint::Or(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ]),
        Ok(Constraint::Or(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ])),
    )]
    #[case::or_drops_empty_and_child_and_reduces(
        Constraint::Or(vec![Constraint::And(vec![]), Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))]),
        Ok(Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
    )]
    #[case::and_singleton_reduces(
        Constraint::And(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::or_singleton_reduces(
        Constraint::Or(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::and_dedup_reduces_to_element(
        Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
        ]),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::cross_combinator_singleton_reduces(
        Constraint::And(vec![Constraint::Or(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))])]),
        Ok(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))),
    )]
    #[case::not_singleton_child_reduces(
        Constraint::Not(Box::new(Constraint::Or(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))]))),
        Ok(Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))))),
    )]
    #[case::not_folds_child(
        Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::arith_expr(ArithExpr::Lit(4)))))),
        Ok(Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))))),
    )]
    #[case::inner_contradiction_propagates(
        Constraint::And(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::lit_set(Vec::<i64>::new())))]),
        Err(Contradiction),
    )]
    fn test_constraint_normalize(
        #[case] input: Constraint,
        #[case] expected: Result<Constraint, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::dative_bond(
        Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(true)),
        Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::aromatic(true)),
    )]
    #[case::aromatic_system(
        Constraint::AromaticSystem(AromaticSystemId(0), AromaticSystemConstraintForm::electron_count(6)),
        Constraint::AromaticSystem(AromaticSystemId(0), AromaticSystemConstraintForm::electron_count(6)),
    )]
    #[case::multicenter_bond(
        Constraint::MulticenterBond(MulticenterBondId(0), MulticenterBondConstraintForm::electron_count(2)),
        Constraint::MulticenterBond(MulticenterBondId(0), MulticenterBondConstraintForm::electron_count(2)),
    )]
    #[case::noncovalent_bond(
        Constraint::NoncovalentBond(NoncovalentBondId(1), NoncovalentBondConstraintForm::intramolecular(true)),
        Constraint::NoncovalentBond(NoncovalentBondId(1), NoncovalentBondConstraintForm::intramolecular(true)),
    )]
    #[case::stereo_atom_stereogenicity(
        Constraint::StereoAtom(StereoAtomId(1), StereoKind::Tetrahedral, StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        Constraint::StereoAtom(StereoAtomId(1), StereoKind::Tetrahedral, StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
    )]
    #[case::stereo_bond_stereogenicity(
        Constraint::StereoBond(StereoBondId(0), StereoKind::CisTrans, StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        Constraint::StereoBond(StereoBondId(0), StereoKind::CisTrans, StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
    )]
    #[case::recursive_relational(
        Constraint::Not(Box::new(Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                ],
            },
        ))),
        Constraint::Not(Box::new(Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                ],
            },
        ))),
    )]
    #[case::stereo_atom_topicity(
        Constraint::StereoAtom(
            StereoAtomId(0),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(2)),
                relation: TopicityRelationForm::Undetermined,
            }),
        ),
        Constraint::StereoAtom(
            StereoAtomId(0),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(1), StereoLigandPosition(2)),
                relation: TopicityRelationForm::Undetermined,
            }),
        ),
    )]
    fn test_constraint_reframe_by(
        #[case] input: Constraint,
        #[case] expected: Constraint,
        overlays_frame_action: OverlaysFrameAction,
    ) {
        assert_eq!(input.reframe_by(&overlays_frame_action), Some(expected));
    }

    #[rstest]
    fn test_constraints_reframe_by(overlays_frame_action: OverlaysFrameAction) {
        let input = Constraints::from(vec![Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                ],
            },
        )]);
        let expected = Constraints::from(vec![Constraint::Relational(
            RelationalConstraint::NoncovalentBondEndsSatisfy {
                bond: NoncovalentBondId(0),
                predicates: [
                    Box::new(AtomConstraintForm::Degree(NumForm::Lit(2))),
                    Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))),
                ],
            },
        )]);

        assert_eq!(input.reframe_by(&overlays_frame_action), Some(expected));
    }

    #[rstest]
    #[case::atom_non_ring(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)), false)]
    #[case::atom_ring(Constraint::Atom(AtomId(0), AtomConstraintForm::ring_degree(2)), true)]
    #[case::bond_non_ring(Constraint::Bond(BondId(0), BondConstraintForm::aromatic(true)), false)]
    #[case::bond_ring(
        Constraint::Bond(BondId(0), BondConstraintForm::ring_membership(RingScope::All, 1)),
        true
    )]
    #[case::dative_ring(
        Constraint::DativeBond(
            DativeBondId(0),
            DativeBondConstraintForm::ring_membership(RingScope::Size(6), 1),
        ),
        true
    )]
    #[case::relational_ring(
        Constraint::Relational(RelationalConstraint::AromaticSystemAnyAtom {
            system: AromaticSystemId(0),
            predicate: Box::new(AtomConstraintForm::ring_valence(2)),
        }),
        true
    )]
    #[case::molecule_connected(Constraint::Molecule(MoleculeConstraint::Connected), false)]
    #[case::molecule_path_ring(
        Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::repeat(
                PathExpr::bond(BondForm::default().with_constraint(
                    BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
                )),
                NumForm::RangeFrom(1),
            ),
        }),
        true
    )]
    #[case::nested_not_and_ring(
        Constraint::Not(Box::new(Constraint::And(vec![
            Constraint::Molecule(MoleculeConstraint::Connected),
            Constraint::Atom(AtomId(0), AtomConstraintForm::ring_membership(RingScope::All, 1)),
        ]))),
        true
    )]
    #[case::empty_and(Constraint::And(vec![]), false)]
    fn test_constraint_has_ring_constraints(
        #[case] constraint: Constraint,
        #[case] expected: bool,
    ) {
        assert_eq!(constraint.has_ring_constraints(), expected);
    }

    #[rstest]
    fn test_constraint_visit_leaves() {
        let a = Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4));
        let b = Constraint::Bond(BondId(0), BondConstraintForm::aromatic(true));
        let c = Constraint::Molecule(MoleculeConstraint::Connected);
        let tree = Constraint::And(vec![
            a.clone(),
            Constraint::Not(Box::new(Constraint::Or(vec![b.clone(), c.clone()]))),
            Constraint::And(vec![]),
        ]);

        let mut visited = Vec::new();
        let flow: ControlFlow<()> = tree.visit_leaves(|leaf| {
            visited.push(leaf.clone());
            ControlFlow::Continue(())
        });
        assert_eq!(flow, ControlFlow::Continue(()));
        assert_eq!(visited, vec![a.clone(), b.clone(), c]);

        let mut before_break = Vec::new();
        let stopped = tree.visit_leaves(|leaf| {
            before_break.push(leaf.clone());
            if leaf == &b {
                ControlFlow::Break(leaf.clone())
            } else {
                ControlFlow::Continue(())
            }
        });
        assert_eq!(stopped, ControlFlow::Break(b.clone()));
        assert_eq!(before_break, vec![a, b]);
    }

    #[rstest]
    #[case::matching_nested(
        Constraint::Not(Box::new(Constraint::Or(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Molecule(MoleculeConstraint::Connected),
        ]))),
        true
    )]
    #[case::absent(
        Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::aromatic(true)),
        ]),
        false
    )]
    #[case::empty_combinator(Constraint::Or(vec![]), false)]
    fn test_constraint_any_leaf(#[case] constraint: Constraint, #[case] expected: bool) {
        assert_eq!(
            constraint.any_leaf(|leaf| matches!(
                leaf,
                Constraint::Molecule(MoleculeConstraint::Connected)
            )),
            expected,
        );
    }

    #[rstest]
    #[case::empty_and_vacuous(Constraint::And(vec![]), BooleanValue::True)]
    #[case::empty_or_vacuous(Constraint::Or(vec![]), BooleanValue::True)]
    #[case::not_empty_and(Constraint::Not(Box::new(Constraint::And(vec![]))), BooleanValue::False)]
    #[case::not_empty_or(Constraint::Not(Box::new(Constraint::Or(vec![]))), BooleanValue::False)]
    #[case::and_true_unknown(
        Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(1)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
        ]),
        BooleanValue::Unknown
    )]
    #[case::and_unknown_false(
        Constraint::And(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)),
        ]),
        BooleanValue::False
    )]
    #[case::or_unknown_true(
        Constraint::Or(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(1)),
        ]),
        BooleanValue::True
    )]
    #[case::or_unknown_false(
        Constraint::Or(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)),
        ]),
        BooleanValue::Unknown
    )]
    #[case::not_unknown(
        Constraint::Not(Box::new(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)))),
        BooleanValue::Unknown
    )]
    #[case::not_false(
        Constraint::Not(Box::new(Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)))),
        BooleanValue::True
    )]
    #[case::and_short_circuits_on_false(
        Constraint::And(vec![
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)),
            Constraint::Atom(AtomId(99), AtomConstraintForm::valence(0)),
        ]),
        BooleanValue::False
    )]
    #[case::or_short_circuits_on_true(
        Constraint::Or(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(1)),
            Constraint::Atom(AtomId(99), AtomConstraintForm::valence(0)),
        ]),
        BooleanValue::True
    )]
    fn test_constraint_evaluate(#[case] constraint: Constraint, #[case] expected: BooleanValue) {
        let actual = constraint.evaluate(|leaf| match leaf {
            Constraint::Atom(AtomId(0), _) => BooleanValue::True,
            Constraint::Atom(AtomId(1), _) => BooleanValue::Unknown,
            Constraint::Atom(AtomId(2), _) => BooleanValue::False,
            other => panic!("leaf should not have been evaluated: {other:?}"),
        });
        assert_eq!(actual, expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_shifts(
        Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4))),
    )]
    #[case::atom_dropped(
        Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::bond_shifts(
        Constraint::Bond(BondId(3), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        id_compaction(vec![], vec![1]),
        Some(Constraint::Bond(BondId(2), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
    )]
    #[case::bond_dropped(
        Constraint::Bond(BondId(1), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        id_compaction(vec![], vec![1]),
        None,
    )]
    #[case::dative_shifts(
        Constraint::DativeBond(DativeBondId(2), DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        relation_compaction(vec![0], vec![], vec![], vec![], vec![], vec![]),
        Some(Constraint::DativeBond(DativeBondId(1), DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
    )]
    #[case::dative_dropped(
        Constraint::DativeBond(DativeBondId(1), DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        relation_compaction(vec![1], vec![], vec![], vec![], vec![], vec![]),
        None,
    )]
    #[case::aromatic_system_shifts(
        Constraint::AromaticSystem(AromaticSystemId(2), AromaticSystemConstraintForm::electron_count(6)),
        relation_compaction(vec![], vec![0], vec![], vec![], vec![], vec![]),
        Some(Constraint::AromaticSystem(AromaticSystemId(1), AromaticSystemConstraintForm::electron_count(6))),
    )]
    #[case::aromatic_system_dropped(
        Constraint::AromaticSystem(AromaticSystemId(1), AromaticSystemConstraintForm::electron_count(6)),
        relation_compaction(vec![], vec![1], vec![], vec![], vec![], vec![]),
        None,
    )]
    #[case::multicenter_shifts(
        Constraint::MulticenterBond(MulticenterBondId(2), MulticenterBondConstraintForm::electron_count(2)),
        relation_compaction(vec![], vec![], vec![0], vec![], vec![], vec![]),
        Some(Constraint::MulticenterBond(MulticenterBondId(1), MulticenterBondConstraintForm::electron_count(2))),
    )]
    #[case::multicenter_dropped(
        Constraint::MulticenterBond(MulticenterBondId(1), MulticenterBondConstraintForm::electron_count(2)),
        relation_compaction(vec![], vec![], vec![1], vec![], vec![], vec![]),
        None,
    )]
    #[case::relational_dative_donor_shifts_atom(
        Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(2), atom: AtomId(3) }),
        id_compaction(vec![0], vec![]),
        Some(Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(2), atom: AtomId(2) })),
    )]
    #[case::relational_dative_donor_dropped_when_bond_removed(
        Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(1), atom: AtomId(0) }),
        relation_compaction(vec![1], vec![], vec![], vec![], vec![], vec![]),
        None,
    )]
    #[case::relational_aromatic_system_contains_shifts_atom(
        Constraint::Relational(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(1), atom: AtomId(2) }),
        id_compaction(vec![0], vec![]),
        Some(Constraint::Relational(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(1), atom: AtomId(1) })),
    )]
    #[case::relational_multicenter_contains_shifts_atom(
        Constraint::Relational(RelationalConstraint::MulticenterBondContains { bond: MulticenterBondId(0), atom: AtomId(2) }),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Relational(RelationalConstraint::MulticenterBondContains { bond: MulticenterBondId(0), atom: AtomId(1) })),
    )]
    #[case::relational_noncovalent_contains_shifts_atom(
        Constraint::Relational(RelationalConstraint::NoncovalentBondContains { bond: NoncovalentBondId(0), atom: AtomId(3) }),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Relational(RelationalConstraint::NoncovalentBondContains { bond: NoncovalentBondId(0), atom: AtomId(2) })),
    )]
    #[case::molecule_charge_sum_shifts(
        Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(2)]), sum: NumForm::Lit(1) }),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(1) })),
    )]
    #[case::and_all_survive(
        Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(2)),
        ]),
        id_compaction(vec![1], vec![]),
        Some(Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
        ])),
    )]
    #[case::and_drops_if_any_leaf_drops(
        Constraint::And(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(2)),
        ]),
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::or_all_survive(
        Constraint::Or(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(2)),
        ]),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Or(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
        ])),
    )]
    #[case::or_drops_if_any_leaf_drops(
        Constraint::Or(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(2)),
        ]),
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::not_wraps_child(
        Constraint::Not(Box::new(Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)))),
        id_compaction(vec![1], vec![]),
        Some(Constraint::Not(Box::new(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4))))),
    )]
    #[case::not_drops_child(
        Constraint::Not(Box::new(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)))),
        id_compaction(vec![1], vec![]),
        None,
    )]
    fn test_constraint_compact(
        #[case] c: Constraint,
        #[case] compaction: MoleculeCompaction,
        #[case] expected: Option<Constraint>,
    ) {
        assert_eq!(c.compact(&compaction), expected);
    }

    #[fixture]
    fn constraint_correspondence() -> MoleculeCorrespondence {
        MoleculeCorrespondence::new(
            Correspondence::new(vec![(AtomId(0), AtomId(3)), (AtomId(2), AtomId(5))], 4, 7)
                .unwrap(),
            Correspondence::new(vec![(BondId(0), BondId(3)), (BondId(2), BondId(5))], 4, 7)
                .unwrap(),
            Correspondence::new(
                vec![
                    (DativeBondId(0), DativeBondId(3)),
                    (DativeBondId(2), DativeBondId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
            Correspondence::new(
                vec![
                    (AromaticSystemId(0), AromaticSystemId(3)),
                    (AromaticSystemId(2), AromaticSystemId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
            Correspondence::new(
                vec![
                    (MulticenterBondId(0), MulticenterBondId(3)),
                    (MulticenterBondId(2), MulticenterBondId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
            Correspondence::new(
                vec![
                    (NoncovalentBondId(0), NoncovalentBondId(3)),
                    (NoncovalentBondId(2), NoncovalentBondId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
            Correspondence::new(
                vec![
                    (StereoAtomId(0), StereoAtomId(3)),
                    (StereoAtomId(2), StereoAtomId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
            Correspondence::new(
                vec![
                    (StereoBondId(0), StereoBondId(3)),
                    (StereoBondId(2), StereoBondId(5)),
                ],
                4,
                7,
            )
            .unwrap(),
        )
    }

    #[rstest]
    #[case::atom(
        Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)),
        Constraint::Atom(AtomId(5), AtomConstraintForm::valence(4))
    )]
    #[case::bond(
        Constraint::Bond(BondId(2), BondConstraintForm::aromatic(true)),
        Constraint::Bond(BondId(5), BondConstraintForm::aromatic(true))
    )]
    #[case::dative(
        Constraint::DativeBond(DativeBondId(2), DativeBondConstraintForm::aromatic(true)),
        Constraint::DativeBond(DativeBondId(5), DativeBondConstraintForm::aromatic(true))
    )]
    #[case::aromatic(
        Constraint::AromaticSystem(
            AromaticSystemId(2),
            AromaticSystemConstraintForm::electron_count(2)
        ),
        Constraint::AromaticSystem(
            AromaticSystemId(5),
            AromaticSystemConstraintForm::electron_count(2)
        )
    )]
    #[case::multicenter(
        Constraint::MulticenterBond(
            MulticenterBondId(2),
            MulticenterBondConstraintForm::electron_count(2)
        ),
        Constraint::MulticenterBond(
            MulticenterBondId(5),
            MulticenterBondConstraintForm::electron_count(2)
        )
    )]
    #[case::noncovalent(
        Constraint::NoncovalentBond(
            NoncovalentBondId(2),
            NoncovalentBondConstraintForm::intramolecular(true)
        ),
        Constraint::NoncovalentBond(
            NoncovalentBondId(5),
            NoncovalentBondConstraintForm::intramolecular(true)
        )
    )]
    #[case::stereo_atom(
        Constraint::StereoAtom(
            StereoAtomId(2),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
        ),
        Constraint::StereoAtom(
            StereoAtomId(5),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
        )
    )]
    #[case::stereo_bond(
        Constraint::StereoBond(
            StereoBondId(2),
            StereoKind::CisTrans,
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
        ),
        Constraint::StereoBond(
            StereoBondId(5),
            StereoKind::CisTrans,
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
        )
    )]
    #[case::charge(Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(2), AtomId(0)]), sum: NumForm::Lit(1) }), Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(5), AtomId(3)]), sum: NumForm::Lit(1) }))]
    #[case::unpaired(Constraint::Molecule(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(2), AtomId(0)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }), Constraint::Molecule(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(5), AtomId(3)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }))]
    #[case::order(Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(2), BondId(0)]), sum: NumForm::Lit(2) }), Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(5), BondId(3)]), sum: NumForm::Lit(2) }))]
    #[case::path(Constraint::Molecule(MoleculeConstraint::Path { start: AtomId(2), end: AtomId(0), expr: PathExpr::bond(BondForm::from_order(1)) }), Constraint::Molecule(MoleculeConstraint::Path { start: AtomId(5), end: AtomId(3), expr: PathExpr::bond(BondForm::from_order(1)) }))]
    #[case::relational_dative_donors(Constraint::Relational(RelationalConstraint::DativeBondDonors { bond: DativeBondId(2), atoms: vec![AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::DativeBondDonors { bond: DativeBondId(5), atoms: vec![AtomId(5), AtomId(3)] }))]
    #[case::relational_dative_donor(Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(2), atom: AtomId(0) }), Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(5), atom: AtomId(3) }))]
    #[case::relational_dative_parallel(Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(2), parallel: BondId(0) }), Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(5), parallel: BondId(3) }))]
    #[case::relational_aromatic(Constraint::Relational(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(2), atoms: vec![AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(5), atoms: vec![AtomId(5), AtomId(3)] }))]
    #[case::relational_multicenter(Constraint::Relational(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(2), atoms: vec![AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(5), atoms: vec![AtomId(5), AtomId(3)] }))]
    #[case::relational_noncovalent(Constraint::Relational(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(2), atoms: [AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(5), atoms: [AtomId(5), AtomId(3)] }))]
    #[case::relational_stereo_atom_ligands(Constraint::Relational(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(2), atoms: vec![AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(5), atoms: vec![AtomId(5), AtomId(3)] }))]
    #[case::relational_stereo_bond_ligands(Constraint::Relational(RelationalConstraint::StereoBondLigands { stereo_bond: StereoBondId(2), atoms: vec![AtomId(2), AtomId(0)] }), Constraint::Relational(RelationalConstraint::StereoBondLigands { stereo_bond: StereoBondId(5), atoms: vec![AtomId(5), AtomId(3)] }))]
    #[case::relational_stereo_bond_site(Constraint::Relational(RelationalConstraint::StereoBondSite { stereo_bond: StereoBondId(2), bond: BondId(0) }), Constraint::Relational(RelationalConstraint::StereoBondSite { stereo_bond: StereoBondId(5), bond: BondId(3) }))]
    #[case::relational_predicate(Constraint::Relational(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(2), predicate: Box::new(AtomConstraintForm::valence(4)) }), Constraint::Relational(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(5), predicate: Box::new(AtomConstraintForm::valence(4)) }))]
    #[case::nested(Constraint::And(vec![Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)), Constraint::Or(vec![Constraint::Not(Box::new(Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(2), parallel: BondId(0) })))])]), Constraint::And(vec![Constraint::Atom(AtomId(5), AtomConstraintForm::valence(4)), Constraint::Or(vec![Constraint::Not(Box::new(Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(5), parallel: BondId(3) })))])]))]
    fn test_constraint_map(
        constraint_correspondence: MoleculeCorrespondence,
        #[case] input: Constraint,
        #[case] expected: Constraint,
    ) {
        match (input.clone(), expected.clone()) {
            (Constraint::Molecule(input), Constraint::Molecule(expected)) => {
                assert_eq!(input.map(&constraint_correspondence), expected);
            }
            (Constraint::Relational(input), Constraint::Relational(expected)) => {
                assert_eq!(input.map(&constraint_correspondence), expected);
            }
            _ => {}
        }
        assert_eq!(
            input.clone().try_map(&constraint_correspondence),
            Some(expected.clone())
        );
        assert_eq!(input.clone().map(&constraint_correspondence), expected);
        assert_eq!(
            input.try_map(&MoleculeCorrespondence::new(
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty()
            )),
            None
        );
    }

    #[rstest]
    #[case::connected(Constraint::Molecule(MoleculeConstraint::Connected))]
    #[case::empty_subset(Constraint::Molecule(MoleculeConstraint::ChargeSum {
        atoms: Some(vec![]),
        sum: NumForm::Lit(0),
    }))]
    #[case::empty_and(Constraint::And(vec![]))]
    #[case::empty_or(Constraint::Or(vec![]))]
    fn test_constraint_map_identity(#[case] input: Constraint) {
        assert_eq!(
            input.clone().try_map(&MoleculeCorrespondence::new(
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty()
            )),
            Some(input.clone())
        );
        assert_eq!(
            input.clone().map(&MoleculeCorrespondence::new(
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty()
            )),
            input
        );
    }

    #[rstest]
    #[should_panic(expected = "correspondence must cover every constraint reference")]
    fn test_constraint_map_error() {
        Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4))
            .map(&MoleculeCorrespondence::empty());
    }

    #[rstest]
    #[case::atom(Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)))]
    #[case::bond(Constraint::Bond(BondId(1), BondConstraintForm::aromatic(true)))]
    #[case::dativebond(Constraint::DativeBond(
        DativeBondId(1),
        DativeBondConstraintForm::aromatic(true)
    ))]
    #[case::aromaticsystem(Constraint::AromaticSystem(
        AromaticSystemId(1),
        AromaticSystemConstraintForm::electron_count(2)
    ))]
    #[case::multicenterbond(Constraint::MulticenterBond(
        MulticenterBondId(1),
        MulticenterBondConstraintForm::electron_count(2)
    ))]
    #[case::noncovalentbond(Constraint::NoncovalentBond(
        NoncovalentBondId(1),
        NoncovalentBondConstraintForm::intramolecular(true)
    ))]
    #[case::stereoatom(Constraint::StereoAtom(
        StereoAtomId(1),
        StereoKind::Tetrahedral,
        StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
    ))]
    #[case::stereobond(Constraint::StereoBond(
        StereoBondId(1),
        StereoKind::CisTrans,
        StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Undetermined)
    ))]
    #[case::and(Constraint::And(vec![Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)), Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4))]))]
    #[case::or(Constraint::Or(vec![Constraint::Atom(AtomId(2), AtomConstraintForm::valence(4)), Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4))]))]
    #[case::not(Constraint::Not(Box::new(Constraint::Atom(
        AtomId(1),
        AtomConstraintForm::valence(4)
    ))))]
    #[case::atom_subset(Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(2), AtomId(1)]), sum: NumForm::Lit(0) }))]
    #[case::path_start(Constraint::Molecule(MoleculeConstraint::Path { start: AtomId(1), end: AtomId(2), expr: PathExpr::bond(BondForm::default()) }))]
    #[case::path_end(Constraint::Molecule(MoleculeConstraint::Path { start: AtomId(2), end: AtomId(1), expr: PathExpr::bond(BondForm::default()) }))]
    #[case::bond_subset(Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(2), BondId(1)]), sum: NumForm::Lit(2) }))]
    #[case::relational_atoms(Constraint::Relational(RelationalConstraint::StereoAtomLigands { stereo_atom: StereoAtomId(2), atoms: vec![AtomId(2), AtomId(1)] }))]
    #[case::relational_bond(Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(2), parallel: BondId(1) }))]
    #[case::out_of_range(Constraint::Atom(AtomId(4), AtomConstraintForm::valence(4)))]
    fn test_constraint_try_map_error(
        constraint_correspondence: MoleculeCorrespondence,
        #[case] input: Constraint,
    ) {
        assert_eq!(input.try_map(&constraint_correspondence), None);
    }

    #[rstest]
    fn test_constraints_new() {
        let cs = Constraints::new();
        assert!(cs.is_empty());
        assert_eq!(cs.len(), 0);
        assert_eq!(cs.as_slice(), &[] as &[Constraint]);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::empty(vec![], 0)]
    #[case::molecule_leaves(vec![
            Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(0) }),
            Constraint::Molecule(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }),
        ], 2)]
    #[case::combinator(vec![Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ])], 1)]
    fn test_constraints_push(
        #[case] items: Vec<Constraint>,
        #[case] expected_len: usize,
    ) {
        let mut cs = Constraints::new();
        for c in items {
            cs.push(c);
        }
        assert_eq!(cs.len(), expected_len);
        assert_eq!(cs.is_empty(), expected_len == 0);
    }

    #[rstest]
    #[case::empty(vec![], vec![], vec![])]
    #[case::unchanged(vec![Constraint::And(vec![])], vec![], vec![Constraint::And(vec![])])]
    #[case::raw_duplicates(
        vec![Constraint::And(vec![])],
        vec![Constraint::Or(vec![]), Constraint::And(vec![])],
        vec![Constraint::And(vec![]), Constraint::Or(vec![]), Constraint::And(vec![])],
    )]
    fn test_constraints_extend(
        #[case] initial: Vec<Constraint>,
        #[case] added: Vec<Constraint>,
        #[case] expected: Vec<Constraint>,
    ) {
        let mut constraints = Constraints::from(initial);
        constraints.extend(added);
        assert_eq!(constraints, Constraints::from(expected));
    }

    #[rstest]
    #[case::first(0)]
    #[case::middle(1)]
    #[case::last(2)]
    fn test_constraints_remove_at_roundtrip(#[case] position: usize) {
        let original = Constraints::from(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::degree(2)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
        ]);
        let mut constraints = original.clone();
        let constraint = constraints.remove_at(position);
        constraints.restore(&CascadedConstraints {
            removed: vec![RemovedConstraint {
                position,
                constraint,
            }],
            modified: vec![],
        });
        assert_eq!(constraints, original);
    }

    #[rstest]
    fn test_constraints_retain() {
        let mut cs = Constraints::new();
        cs.push(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: Some(vec![AtomId(0)]),
            sum: NumForm::Lit(0),
        }));
        cs.push(Constraint::And(vec![]));

        cs.retain(|c| matches!(c, Constraint::Molecule(_)));
        assert_eq!(cs.len(), 1);
    }

    #[rstest]
    fn test_constraints_take() {
        let mut cs = Constraints::new();
        cs.push(Constraint::Molecule(MoleculeConstraint::Connected));
        cs.push(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: Some(vec![AtomId(0)]),
            sum: NumForm::Lit(0),
        }));

        let taken = cs.take();
        assert_eq!(taken.len(), 2);
        assert!(cs.is_empty());
    }

    #[rstest]
    fn test_constraints_clear() {
        let mut cs = Constraints::new();
        cs.push(Constraint::Molecule(MoleculeConstraint::Connected));
        cs.clear();
        assert!(cs.is_empty());
    }

    #[rstest]
    fn test_constraints_iter() {
        let mut cs = Constraints::new();
        cs.push(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)));
        cs.push(Constraint::Bond(
            BondId(0),
            BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
        ));
        let collected: Vec<_> = cs.iter().cloned().collect();
        assert_eq!(
            collected,
            vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
                Constraint::Bond(
                    BondId(0),
                    BondConstraintForm::Aromatic(BooleanForm::Lit(true))
                ),
            ],
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::drops_entity_leaf_on_removed_atom(
        vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)),
        ],
        id_compaction(vec![1], vec![]),
        vec![Constraint::Atom(AtomId(1), AtomConstraintForm::valence(3))],
    )]
    #[case::shifts_remaining_leaves(
        vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(2), AtomConstraintForm::degree(3)),
        ],
        id_compaction(vec![1], vec![]),
        vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::degree(3)),
        ],
    )]
    #[case::drops_combinator_if_any_leaf_dropped(
        vec![Constraint::And(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::degree(3)),
        ])],
        id_compaction(vec![1], vec![]),
        vec![],
    )]
    fn test_constraints_compact(
        #[case] items: Vec<Constraint>,
        #[case] compaction: MoleculeCompaction,
        #[case] expected: Vec<Constraint>,
    ) {
        let mut cs = Constraints::new();
        for c in items {
            cs.push(c);
        }
        let cs = cs.compact(&compaction);
        assert_eq!(cs.as_slice(), expected.as_slice());
    }

    #[rstest]
    fn test_constraints_tracked_compact() {
        let mut cs = Constraints::new();
        cs.push(Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)));
        cs.push(Constraint::Atom(AtomId(1), AtomConstraintForm::degree(3)));
        cs.push(Constraint::Bond(
            BondId(2),
            BondConstraintForm::ring_membership(RingScope::Size(6), 1),
        ));
        cs.push(Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(2),
            expr: PathExpr::bond(BondForm::default()),
        }));

        let (cs, update) = cs.tracked_compact(&id_compaction(vec![1], vec![1]));

        assert_eq!(
            cs.as_slice(),
            &[
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
                Constraint::Bond(
                    BondId(1),
                    BondConstraintForm::ring_membership(RingScope::Size(6), 1)
                ),
                Constraint::Molecule(MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::bond(BondForm::default()),
                }),
            ],
        );
        assert_eq!(
            update,
            CascadedConstraints {
                removed: vec![RemovedConstraint {
                    position: 1,
                    constraint: Constraint::Atom(AtomId(1), AtomConstraintForm::degree(3)),
                }],
                modified: vec![
                    ModifiedConstraint {
                        position: 2,
                        old: Constraint::Bond(
                            BondId(2),
                            BondConstraintForm::ring_membership(RingScope::Size(6), 1)
                        ),
                        new: Constraint::Bond(
                            BondId(1),
                            BondConstraintForm::ring_membership(RingScope::Size(6), 1)
                        ),
                    },
                    ModifiedConstraint {
                        position: 3,
                        old: Constraint::Molecule(MoleculeConstraint::Path {
                            start: AtomId(0),
                            end: AtomId(2),
                            expr: PathExpr::bond(BondForm::default()),
                        }),
                        new: Constraint::Molecule(MoleculeConstraint::Path {
                            start: AtomId(0),
                            end: AtomId(1),
                            expr: PathExpr::bond(BondForm::default()),
                        }),
                    },
                ],
            },
        );
    }

    #[rstest]
    #[case::ordered(false)]
    #[case::reversed(true)]
    fn test_constraints_restore(#[case] reverse: bool) {
        let first = Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4));
        let removed = Constraint::Atom(AtomId(1), AtomConstraintForm::degree(2));
        let old = Constraint::Atom(AtomId(3), AtomConstraintForm::valence(3));
        let new = Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3));
        let last = Constraint::Or(vec![first.clone()]);
        let mut constraints = Constraints::from(vec![first.clone(), new.clone(), last.clone()]);
        let mut changes = CascadedConstraints {
            removed: vec![
                RemovedConstraint {
                    position: 1,
                    constraint: removed.clone(),
                },
                RemovedConstraint {
                    position: 3,
                    constraint: removed.clone(),
                },
            ],
            modified: vec![ModifiedConstraint {
                position: 2,
                old: old.clone(),
                new,
            }],
        };
        if reverse {
            changes.removed.reverse();
        }
        constraints.restore(&changes);
        assert_eq!(
            constraints,
            Constraints::from(vec![first, removed.clone(), old, removed, last])
        );
    }

    #[rstest]
    #[case::empty(vec![])]
    #[case::raw(vec![Constraint::Or(vec![]), Constraint::And(vec![]), Constraint::Or(vec![])])]
    fn test_constraints_restore_identity(#[case] entries: Vec<Constraint>) {
        let original = Constraints::from(entries);
        let mut restored = original.clone();
        restored.restore(&CascadedConstraints::default());
        assert_eq!(restored, original);
    }

    #[rstest]
    #[case::modified(0)]
    #[case::outside(7)]
    fn test_constraints_restore_history(#[case] position: usize) {
        let mut constraints = Constraints::from(vec![Constraint::And(vec![])]);
        constraints.restore(&CascadedConstraints {
            removed: vec![
                RemovedConstraint {
                    position,
                    constraint: Constraint::Or(vec![]),
                },
                RemovedConstraint {
                    position,
                    constraint: Constraint::And(vec![]),
                },
            ],
            modified: vec![
                ModifiedConstraint {
                    position,
                    old: Constraint::Or(vec![]),
                    new: Constraint::Not(Box::new(Constraint::And(vec![]))),
                },
                ModifiedConstraint {
                    position: 5,
                    old: Constraint::And(vec![]),
                    new: Constraint::Or(vec![]),
                },
            ],
        });
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::unwraps_single_conjunct_then_sorts(
        Constraints::from(vec![
            Constraint::And(vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))]),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
        ]),
        Ok(Constraints::from(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ])),
    )]
    #[case::keeps_top_level_and(
        Constraints::from(vec![
            Constraint::And(vec![
                Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            ]),
            Constraint::Atom(AtomId(1), AtomConstraintForm::degree(2)),
        ]),
        Ok(Constraints::from(vec![
            Constraint::Atom(AtomId(1), AtomConstraintForm::degree(2)),
            Constraint::And(vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
                Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            ]),
        ])),
    )]
    #[case::drops_empty_or_and_dedups(
        Constraints::from(vec![
            Constraint::Or(vec![]),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ]),
        Ok(Constraints::from(vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))])),
    )]
    #[case::inner_contradiction_propagates(
        Constraints::from(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::lit_set(Vec::<i64>::new())))]),
        Err(Contradiction),
    )]
    fn test_constraints_normalize(
        #[case] input: Constraints,
        #[case] expected: Result<Constraints, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rstest]
    #[case::empty(Constraints::new(), false)]
    #[case::non_ring(
        Constraints::from(Constraint::Molecule(MoleculeConstraint::Connected)),
        false
    )]
    #[case::ring_present(
        Constraints::from(vec![
            Constraint::Molecule(MoleculeConstraint::Connected),
            Constraint::Bond(BondId(0), BondConstraintForm::ring_membership(RingScope::All, 1)),
        ]),
        true
    )]
    fn test_constraints_has_ring_constraints(
        #[case] constraints: Constraints,
        #[case] expected: bool,
    ) {
        assert_eq!(constraints.has_ring_constraints(), expected);
    }

    #[rstest]
    fn test_constraints_visit_leaves_and_any_leaf() {
        let a = Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4));
        let b = Constraint::Molecule(MoleculeConstraint::Connected);
        let constraints = Constraints::from(vec![
            Constraint::Not(Box::new(a.clone())),
            Constraint::Or(vec![b.clone()]),
        ]);

        let mut leaves = Vec::new();
        let _: ControlFlow<()> = constraints.visit_leaves(|leaf| {
            leaves.push(leaf.clone());
            ControlFlow::Continue(())
        });
        assert_eq!(leaves, vec![a.clone(), b.clone()]);
        assert_eq!(
            constraints.visit_leaves(|leaf| ControlFlow::Break(leaf.clone())),
            ControlFlow::Break(a),
        );
        assert!(constraints.any_leaf(|leaf| leaf == &b));
        assert!(!constraints.any_leaf(|leaf| matches!(leaf, Constraint::Bond(..))));
    }

    #[rstest]
    #[case::empty(Constraints::new(), BooleanValue::True)]
    #[case::all_true(
        Constraints::from(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(1)),
            Constraint::Not(Box::new(Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)))),
        ]),
        BooleanValue::True
    )]
    #[case::unknown_retained(
        Constraints::from(vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(1)),
            Constraint::Atom(AtomId(1), AtomConstraintForm::valence(2)),
        ]),
        BooleanValue::Unknown
    )]
    #[case::short_circuits_on_false(
        Constraints::from(vec![
            Constraint::Atom(AtomId(2), AtomConstraintForm::valence(3)),
            Constraint::Atom(AtomId(99), AtomConstraintForm::valence(0)),
        ]),
        BooleanValue::False
    )]
    fn test_constraints_evaluate(#[case] constraints: Constraints, #[case] expected: BooleanValue) {
        let actual = constraints.evaluate(|leaf| match leaf {
            Constraint::Atom(AtomId(0), _) => BooleanValue::True,
            Constraint::Atom(AtomId(1), _) => BooleanValue::Unknown,
            Constraint::Atom(AtomId(2), _) => BooleanValue::False,
            other => panic!("leaf should not have been evaluated: {other:?}"),
        });
        assert_eq!(actual, expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond_any(PathExpr::bond(BondForm::default()), false)]
    #[case::bond_aromatic(
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
        false,
    )]
    #[case::bond_ring_all(
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)))),
        true,
    )]
    #[case::bond_ring_size(
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::Size(6), 1))),
        true,
    )]
    #[case::repeat_any(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        false,
    )]
    #[case::nested_repeat_ring(
        PathExpr::repeat(
            PathExpr::repeat(
                PathExpr::bond(BondForm::default().with_constraint(BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)))),
                NumForm::Lit(2),
            ),
            NumForm::RangeFrom(1),
        ),
        true,
    )]
    fn test_path_expr_has_ring_constraints(#[case] expr: PathExpr, #[case] expected: bool) {
        assert_eq!(expr.has_ring_constraints(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond_any(PathExpr::bond(BondForm::default()), false, true)]
    #[case::bond_order(PathExpr::bond(BondForm::from_order(2)), false, true)]
    #[case::repeat_lit_one(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(1)), true, false)]
    #[case::repeat_range_from(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)), true, false)]
    #[case::nested_repeat(
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(2)),
            NumForm::RangeFrom(1),
        ),
        true,
        false,
    )]
    fn test_path_expr_has_repeat_and_is_single_bond(
        #[case] expr: PathExpr,
        #[case] expected_has_repeat: bool,
        #[case] expected_is_single_bond: bool,
    ) {
        assert_eq!(expr.has_repeat(), expected_has_repeat);
        assert_eq!(expr.is_single_bond(), expected_is_single_bond);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond(PathExpr::bond(BondForm::from_order(1)))]
    #[case::repeat(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)))]
    #[case::nested_repeat(PathExpr::repeat(
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(2)), NumForm::Lit(2)),
        NumForm::RangeTo(4),
    ))]
    fn test_path_expr_reverse_identity(#[case] input: PathExpr) {
        assert_eq!(input.clone().reverse(), input);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond_folds_order(
        PathExpr::bond(BondForm::new(NumForm::arith_expr(ArithExpr::Lit(2)))),
        Ok(PathExpr::bond(BondForm::from_order(2))),
    )]
    #[case::repeat_lit_one_collapses(
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(1)),
        Ok(PathExpr::bond(BondForm::from_order(1))),
    )]
    #[case::repeat_singleton_one_collapses(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set([1_i64])),
        Ok(PathExpr::bond(BondForm::default())),
    )]
    #[case::repeat_arith_one_collapses(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::arith_expr(ArithExpr::Lit(1))),
        Ok(PathExpr::bond(BondForm::default())),
    )]
    #[case::nested_repeat_ones_collapse(
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(1)),
            NumForm::Lit(1),
        ),
        Ok(PathExpr::bond(BondForm::from_order(1))),
    )]
    #[case::repeat_folds_count_and_inner(
        PathExpr::repeat(
            PathExpr::bond(BondForm::new(NumForm::lit_set([1_i64]))),
            NumForm::arith_expr(ArithExpr::Lit(3)),
        ),
        Ok(PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(3))),
    )]
    #[case::contradictory_bond(
        PathExpr::bond(BondForm::new(NumForm::lit_set(Vec::<i64>::new()))),
        Err(Contradiction),
    )]
    #[case::contradictory_count(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set(Vec::<i64>::new())),
        Err(Contradiction),
    )]
    #[case::contradictory_inner_in_zero_repeat(
        PathExpr::repeat(
            PathExpr::bond(BondForm::new(NumForm::lit_set(Vec::<i64>::new()))),
            NumForm::Lit(0),
        ),
        Err(Contradiction),
    )]
    fn test_path_expr_normalize(
        #[case] input: PathExpr,
        #[case] expected: Result<PathExpr, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond(PathExpr::bond(BondForm::from_order(1)))]
    #[case::repeat_zero(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(0)))]
    #[case::repeat_range_from(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)))]
    #[case::repeat_undetermined(PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Undetermined))]
    fn test_path_expr_normalize_identity(#[case] input: PathExpr) {
        assert_eq!(input.clone().normalize(), Ok(input));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::charge_sum_lit(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }, false)]
    #[case::charge_sum_undetermined(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Undetermined }, true)]
    #[case::unpaired_electron_coupling_ground(MoleculeConstraint::UnpairedElectronCoupling { atoms: None, unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }, false)]
    #[case::unpaired_electron_coupling_undetermined(MoleculeConstraint::UnpairedElectronCoupling { atoms: None, unpaired_electrons: UnpairedElectronsForm::default() }, true)]
    #[case::bond_order_sum_lit(MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Lit(4) }, false)]
    #[case::bond_order_sum_undetermined(MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Undetermined }, true)]
    #[case::connected(MoleculeConstraint::Connected, false)]
    #[case::path_any_bond(MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::bond(BondForm::default()) }, false)]
    #[case::path_undetermined_repeat(MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Undetermined) }, false)]
    fn test_molecule_constraint_is_vacuous(
        #[case] c: MoleculeConstraint,
        #[case] expected: bool,
    ) {
        assert_eq!(c.is_vacuous(), expected);
    }

    #[rstest]
    #[case::connected(MoleculeConstraint::Connected, false)]
    #[case::charge_sum(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }, false)]
    #[case::bond_order_sum(
        MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Lit(2) },
        false
    )]
    #[case::unpaired_electron_coupling(
        MoleculeConstraint::UnpairedElectronCoupling {
            atoms: None,
            unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)),
        },
        false
    )]
    #[case::path_non_ring(
        MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::bond(BondForm::from_order(1)),
        },
        false
    )]
    #[case::path_ring(
        MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::bond(BondForm::default().with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
        },
        true
    )]
    fn test_molecule_constraint_has_ring_constraints(
        #[case] constraint: MoleculeConstraint,
        #[case] expected: bool,
    ) {
        assert_eq!(constraint.has_ring_constraints(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::charge_sum_sorts_and_folds(
        MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(2), AtomId(0), AtomId(2)]), sum: NumForm::arith_expr(ArithExpr::Lit(1)) },
        Ok(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(2)]), sum: NumForm::Lit(1) }),
    )]
    #[case::unpaired_electron_coupling_sorts_and_folds(
        MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(2), AtomId(0)]),
            unpaired_electrons: UnpairedElectronsForm { count: NumForm::arith_expr(ArithExpr::Lit(0)), multiplicity: NumForm::arith_expr(ArithExpr::Lit(1)) } },
        Ok(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0), AtomId(2)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }),
    )]
    #[case::bond_order_sum_sorts_and_folds(
        MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(2), BondId(0), BondId(2)]), sum: NumForm::arith_expr(ArithExpr::Lit(4)) },
        Ok(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0), BondId(2)]), sum: NumForm::Lit(4) }),
    )]
    #[case::path_orders_endpoints_and_folds(
        MoleculeConstraint::Path {
            start: AtomId(3),
            end: AtomId(1),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::new(NumForm::lit_set([1_i64]))), NumForm::Lit(1)),
        },
        Ok(MoleculeConstraint::Path {
            start: AtomId(1),
            end: AtomId(3),
            expr: PathExpr::bond(BondForm::from_order(1)),
        }),
    )]
    #[case::charge_sum_empty_litset_contradiction(
        MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::lit_set(Vec::<i64>::new()) },
        Err(Contradiction),
    )]
    #[case::path_contradictory_expr(
        MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set(Vec::<i64>::new())),
        },
        Err(Contradiction),
    )]
    fn test_molecule_constraint_normalize(
        #[case] input: MoleculeConstraint,
        #[case] expected: Result<MoleculeConstraint, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rstest]
    #[case::connected(MoleculeConstraint::Connected)]
    #[case::path_ordered(MoleculeConstraint::Path {
        start: AtomId(0),
        end: AtomId(2),
        expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
    })]
    #[case::path_same_endpoint(MoleculeConstraint::Path {
        start: AtomId(1),
        end: AtomId(1),
        expr: PathExpr::bond(BondForm::default()),
    })]
    fn test_molecule_constraint_normalize_identity(#[case] input: MoleculeConstraint) {
        assert_eq!(input.clone().normalize(), Ok(input));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::charge_before_connected(
        MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        MoleculeConstraint::Connected,
        Ordering::Less,
    )]
    #[case::connected_before_path(
        MoleculeConstraint::Connected,
        MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::bond(BondForm::default()) },
        Ordering::Less,
    )]
    fn test_molecule_constraint_cmp(
        #[case] a: MoleculeConstraint,
        #[case] b: MoleculeConstraint,
        #[case] expected: Ordering,
    ) {
        assert_eq!(a.cmp(&b), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::charge_sum_shifts(
        MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(2)]), sum: NumForm::Lit(1) },
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(1) }),
    )]
    #[case::charge_sum_drops_when_atom_removed(
        MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(1), AtomId(2)]), sum: NumForm::Lit(0) },
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::charge_sum_all_atoms_passes_through(
        MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) },
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }),
    )]
    #[case::unpaired_electron_coupling_shifts(
        MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0), AtomId(2)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) },
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0), AtomId(1)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }),
    )]
    #[case::unpaired_electron_coupling_drops_when_atom_removed(
        MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(1), AtomId(2)]), unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) },
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::unpaired_electron_coupling_all_atoms_passes_through(
        MoleculeConstraint::UnpairedElectronCoupling { atoms: None, unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) },
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::UnpairedElectronCoupling { atoms: None, unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)) }),
    )]
    #[case::bond_order_sum_shifts(
        MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0), BondId(2)]), sum: NumForm::Lit(4) },
        id_compaction(vec![], vec![1]),
        Some(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0), BondId(1)]), sum: NumForm::Lit(4) }),
    )]
    #[case::bond_order_sum_drops_when_bond_removed(
        MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(1)]), sum: NumForm::Lit(2) },
        id_compaction(vec![], vec![1]),
        None,
    )]
    #[case::bond_order_sum_all_bonds_passes_through(
        MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Lit(0) },
        id_compaction(vec![], vec![1]),
        Some(MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Lit(0) }),
    )]
    #[case::connected_passes_through(
        MoleculeConstraint::Connected,
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::Connected),
    )]
    #[case::path_shifts(
        MoleculeConstraint::Path { start: AtomId(0), end: AtomId(2), expr: PathExpr::bond(BondForm::from_order(1)) },
        id_compaction(vec![1], vec![]),
        Some(MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::bond(BondForm::from_order(1)) }),
    )]
    #[case::path_drops_when_start_removed(
        MoleculeConstraint::Path { start: AtomId(1), end: AtomId(2), expr: PathExpr::bond(BondForm::default()) },
        id_compaction(vec![1], vec![]),
        None,
    )]
    #[case::path_drops_when_end_removed(
        MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::bond(BondForm::default()) },
        id_compaction(vec![1], vec![]),
        None,
    )]
    fn test_molecule_constraint_compact(
        #[case] c: MoleculeConstraint,
        #[case] compaction: MoleculeCompaction,
        #[case] expected: Option<MoleculeConstraint>,
    ) {
        assert_eq!(c.compact(&compaction), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::single(
        vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))],
        vec![Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))],
    )]
    #[case::preserves_order_and_duplicates(
        vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3)),
        ],
        vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(3)),
        ],
    )]
    #[case::empty(vec![], vec![])]
    fn test_constraints_from_iter(
        #[case] input: Vec<Constraint>,
        #[case] expected: Vec<Constraint>,
    ) {
        let cs = Constraints::from_iter(input);
        assert_eq!(cs.as_slice(), expected.as_slice());
    }

    #[rstest]
    fn test_constraints_into_iter() {
        let cs = Constraints::from_iter([
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(
                BondId(0),
                BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
            ),
        ]);
        let collected: Vec<_> = cs.into_iter().collect();
        assert_eq!(
            collected,
            vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
                Constraint::Bond(
                    BondId(0),
                    BondConstraintForm::Aromatic(BooleanForm::Lit(true))
                ),
            ],
        );
    }

    #[rstest]
    fn test_constraints_from_constraint() {
        let cs: Constraints = Constraint::Bond(
            BondId(0),
            BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
        )
        .into();
        assert_eq!(
            cs.as_slice(),
            &[Constraint::Bond(
                BondId(0),
                BondConstraintForm::Aromatic(BooleanForm::Lit(true))
            )],
        );
    }

    #[rstest]
    fn test_constraints_from_vec() {
        let cs: Constraints = vec![
            Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
            Constraint::Bond(
                BondId(0),
                BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
            ),
        ]
        .into();
        assert_eq!(
            cs.as_slice(),
            &[
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
                Constraint::Bond(
                    BondId(0),
                    BondConstraintForm::Aromatic(BooleanForm::Lit(true))
                ),
            ],
        );
    }
}
