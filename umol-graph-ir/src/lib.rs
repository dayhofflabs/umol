//! umol DSL (surface) and graph IR representations.
//!
//! [`ir::CanonicalizeContext`] and [`ir::SubstructureMatchConfig`] take an
//! explicit [`AutomorphismAlgorithm`](umol_graph_core::AutomorphismAlgorithm).
//! `TrailIr` is always available. Enabling `nauty` forwards the feature to
//! `umol-graph-core`, adding `Nauty` as a choice.

pub mod dsl;
pub mod ir;
pub mod macros;

/// The `mol!` visual-literal macro (desugars to `MoleculeSpec` build).
pub use umol_graph_ir_macros::{frag, mol};
