//! Graph-based molecular models.
//!
//! Operation configs such as [`CanonicalizeConfig`](ops::canonicalize::CanonicalizeConfig)
//! default to [`TrailIr`](umol_graph_core::AutomorphismAlgorithm::TrailIr).
//! The `nauty` feature forwards through `umol-graph-ir` to `umol-graph-core`,
//! making `Nauty` available without changing the default.

pub mod export;
pub mod fingerprint;
pub mod hash;
pub mod ingest;
pub mod ops;
pub mod parse;
pub mod utils;
