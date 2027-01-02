//! Permutation groups, Schreier--Sims BSGS primitives, and stereochemical coset algebra for umol.
//!
//! This crate exposes a flat, zero-dependency public surface organized into two layers:
//!
//! - **Bounded stereochemical algebra** (`degree <= MAX_DEGREE`): `Copy` [`Permutation`],
//!   enumerated [`PermutationGroup`], [`OrientedPermutation`] / [`OrientedPermutationGroup`], and
//!   interned [`CosetSpace`] / [`Coset`] / [`ClassKey`] reproducing OpenSMILES arrangement numbers
//!   (`@TH`/`@AL`/`@SP`/`@TB`/`@OH`).
//! - **Arbitrary-degree permutation groups and Schreier--Sims primitives**: compact `u32`-backed
//!   [`DynPermutation`], exact-and-scientific [`GroupOrder`], [`SimsFilter`], BFS
//!   [`SchreierTree`], explicit-base [`StabilizerChain`] (with budgeted [`SubgroupGenerators`]),
//!   and exact deterministic BSGS [`DynPermutationGroup`] with lazy element traversal
//!   ([`DynPermutationGroupIter`]).
//!
//! # Conventions
//!
//! - **Composition direction:** `(f ∘ g)(x) = f(g(x))` throughout both [`Permutation`] and
//!   [`DynPermutation`]. Applying an action to a slice follows the position-pullback convention
//!   `new[i] = old[action[i]]`, so `(f ∘ g).act(xs) == g.act(&f.act(xs))`.
//! - **Index and storage boundary:** degrees, scalar point indices, point slices, and
//!   [`PermutationGroupError`] fields use `usize`; compact stored slices (`DynPermutation::image`,
//!   `SchreierTree::orbit`, `StabilizerChain::base`, `DynPermutationGroup::orbit_representatives`)
//!   return `&[u32]`.
//! - **Representatives:** orbits and cosets use minimum point or rank representatives
//!   (`representative` throughout).
//!
//! # Examples
//!
//! Build an exact BSGS group, query orbits and pointwise stabilizers, and iterate lazily:
//!
//! ```
//! use umol_perm::{DynPermutation, DynPermutationGroup, GroupOrder};
//!
//! let swap = DynPermutation::from_image(&[1, 0, 2, 3]);
//! let cycle = DynPermutation::from_image(&[1, 2, 3, 0]);
//! let s4 = DynPermutationGroup::generate(4, &[swap, cycle]);
//!
//! assert_eq!(s4.order(), GroupOrder::Exact(24));
//! assert_eq!(s4.orbit_count(), 1);
//!
//! let stab = s4.stabilize(&[0]).expect("point 0 is in range");
//! assert_eq!(stab.order(), GroupOrder::Exact(6));
//! assert_eq!(stab.iter_elements().count(), 6);
//! ```
//!
//! Extract a predicate-filtered subgroup along a partial base with [`StabilizerChain`]:
//!
//! ```
//! use umol_perm::{DynPermutation, StabilizerChain};
//!
//! // D_4 acting on 0..4; extract the subgroup preserving parity of point 0's image.
//! let rot = DynPermutation::from_image(&[1, 2, 3, 0]);
//! let flip = DynPermutation::from_image(&[0, 3, 2, 1]);
//! let chain = StabilizerChain::build(4, &[rot, flip], &[0]);
//! let subgroup = chain.subgroup_generators(None, |_depth, perm| perm.apply(0) % 2 == 0);
//!
//! assert!(subgroup.is_exact());
//! assert!(subgroup.generators().iter().all(|g| g.apply(0) % 2 == 0));
//! ```

mod chain;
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

pub use chain::{StabilizerChain, SubgroupGenerators};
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
