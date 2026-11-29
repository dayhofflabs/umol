//! Error types for molecule graph-IR operations.

use thiserror::Error;

use super::entity::Entity;
use super::molecule::{MoleculeIntegrityError, TransactionError};
use super::reaction::DpoContradiction;

/// Unsatisfiable operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
#[error("reached a contradiction")]
pub struct Contradiction;

/// No join: elements have no least upper bound (meet-semilattice).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
#[error("no join: elements have no least upper bound")]
pub struct NoJoinError;

/// Failure of molecule edit application or the integrity check on its result.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum MoleculeApplyError {
    /// The edit batch could not be applied to the evolving draft.
    #[error("edit application failed: {0}")]
    Transaction(#[from] TransactionError),
    /// The modified draft could not be published as a representation-integral molecule.
    #[error("modified molecule failed integrity checking: {0}")]
    Integrity(#[from] MoleculeIntegrityError),
}

/// Error from applying a reaction onto a host molecule (`Reaction::apply_at`).
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ApplyError {
    /// The reaction's deltas are inconsistent (normalization failed).
    #[error("inconsistent reaction deltas")]
    Inconsistent,
    /// The reaction violates its rule-intrinsic DPO condition on `lhs` (a removed atom or bond
    /// leaves a retained `lhs` bond or overlay dangling, or a `#h`/`#n` change contradicts a
    /// retained `lhs` stereo frame's virtual ligands).
    #[error("invalid reaction: {0}")]
    ReactionDpo(DpoContradiction),
    /// The lowered edits could not be applied to the host.
    #[error("apply transaction failed: {0}")]
    Transaction(#[from] TransactionError),
    /// The supplied or matcher-produced correspondence does not map an entity consistently into
    /// the host.
    #[error("application correspondence does not map {entity:?} consistently into the host")]
    CorrespondenceMismatch { entity: Entity },
    /// A matched stereo entity's rule and host ligand frames are not orderings of the same set.
    #[error("matched stereo frame differs for {entity:?}")]
    StereoFrameMismatch { entity: Entity },
    /// A condition established by reaction integrity validation or matching did not hold during
    /// lowering.
    #[error("application reached an internal invariant failure")]
    InternalInvariant,
}

/// A reaction or host does not satisfy the structural preconditions for application.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ApplyPreconditionError {
    /// The reaction's delta sequence cannot be normalized.
    #[error("inconsistent reaction deltas")]
    InconsistentReaction,
    /// The reaction violates its rule-intrinsic DPO condition on `lhs` (a removed atom or bond
    /// leaves a retained `lhs` bond or overlay dangling, or a `#h`/`#n` change contradicts a
    /// retained `lhs` stereo frame's virtual ligands).
    #[error("invalid reaction: {0}")]
    ReactionDpo(DpoContradiction),
}

impl From<Contradiction> for ApplyError {
    fn from(_: Contradiction) -> Self {
        Self::Inconsistent
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::ir::id::{AtomId, BondId, StereoAtomId};

    #[rstest]
    #[case::reaction_dpo_dangling(
        ApplyError::ReactionDpo(DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::Bond(BondId(0)),
        }),
        "invalid reaction: deleted atom 0 leaves dangling bond 0",
    )]
    #[case::reaction_dpo_virtual_ligand(
        ApplyError::ReactionDpo(DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }),
        "invalid reaction: modified atom 0 contradicts virtual ligands of stereo atom 0",
    )]
    #[case::correspondence(
        ApplyError::CorrespondenceMismatch { entity: Entity::Atom(AtomId(3)) },
        "application correspondence does not map Atom(AtomId(3)) consistently into the host",
    )]
    #[case::stereo_frame(
        ApplyError::StereoFrameMismatch {
            entity: Entity::StereoAtom(StereoAtomId(1)),
        },
        "matched stereo frame differs for StereoAtom(StereoAtomId(1))",
    )]
    #[case::internal(
        ApplyError::InternalInvariant,
        "application reached an internal invariant failure"
    )]
    fn test_apply_error_display(#[case] error: ApplyError, #[case] expected: &str) {
        assert_eq!(error.to_string(), expected);
    }
}
