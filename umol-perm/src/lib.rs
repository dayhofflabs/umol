//! Permutation and coset algebra for umol.
//!
//! [`DynPermutation`] supports arbitrary-degree actions, while the dense coset index over bounded
//! [`Permutation`] values reproduces the OpenSMILES arrangement number
//! (`@TH`/`@AL`/`@SP`/`@TB`/`@OH`).

mod class;
mod coset;
mod dyn_group;
mod dynamic;
mod error;
mod group;
mod order;
mod oriented;
mod permutation;
mod schreier;
mod stabilizer_chain;

pub use class::ClassKey;
pub use coset::{Coset, CosetSpace};
pub use dyn_group::{DynPermutationGroup, DynPermutationGroupIter};
pub use dynamic::DynPermutation;
pub use error::{ParseClassKeyError, PermutationError, PermutationGroupError};
pub use group::PermutationGroup;
pub use order::GroupOrder;
pub use oriented::{Orientation, OrientedPermutation, OrientedPermutationGroup};
pub use permutation::{Permutation, MAX_DEGREE};
pub use schreier::{SchreierTree, SimsFilter};
pub use stabilizer_chain::{StabilizerChain, SubgroupGenerators};
