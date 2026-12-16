//! Compare the constraints and orbit partitions themselves on the inputs used
//! for prepared search. Different reductions can yield the same embeddings.

use proptest::prelude::*;
use rstest::rstest;
use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};
use umol_graph_core::{AutomorphismScratch, QuerySymmetryConstraints, TargetSymmetry};

use super::{
    boundary_case, high_degree_cases, labeled_graph, masked_query, planted_masked_query,
    sparse_regime_case, target_orbits, LabeledGraph, MaskedQuery, SparseRegimeCase,
    NUM_EDGE_LABELS, NUM_NODE_LABELS,
};

fn assert_symmetry_parity(query: &MaskedQuery, target: &LabeledGraph) {
    let mut scratch = AutomorphismScratch::new();
    let [trail, nauty] = [TrailIr, Nauty].map(|algorithm| {
        QuerySymmetryConstraints::from_graph_with_scratch(
            &query.graph,
            |n| query.node_masks[n.index()],
            |e| query.edge_masks[e.index()],
            algorithm,
            &mut scratch,
        )
    });
    assert_eq!(trail.constraints(), nauty.constraints());

    let [trail, nauty] = [TrailIr, Nauty].map(|algorithm| {
        TargetSymmetry::from_graph_with_scratch(
            &target.graph,
            |n| target.node_labels[n.index()],
            |e| target.edge_labels[e.index()],
            algorithm,
            &mut scratch,
        )
    });
    assert_eq!(target_orbits(&trail), target_orbits(&nauty));
    assert_eq!(trail.orbit_count(), nauty.orbit_count());
}

#[rstest]
#[case::empty_in_empty(0, 0)]
#[case::empty_in_u64(0, 8)]
#[case::u64_exact_64(6, 64)]
#[case::u64_large_query_18(18, 64)]
#[case::u128_boundary_65(6, 65)]
#[case::u128_exact_128(6, 128)]
#[case::u128_large_query_18(18, 128)]
#[case::wide_boundary_129(6, 129)]
#[case::wide_large_query_18(18, 160)]
#[case::wide_above_eager_limit_1050(6, 1050)]
#[case::wide_above_lazy_limit_4120(6, 4120)]
fn test_symmetry_width_boundaries_parity(#[case] q_len: usize, #[case] n2: usize) {
    let case = boundary_case(q_len, n2);
    assert_symmetry_parity(&case.query, &case.target);
}

#[rstest]
fn test_symmetry_high_degree_parity(high_degree_cases: [SparseRegimeCase; 3]) {
    for case in high_degree_cases {
        assert_symmetry_parity(&case.query, &case.target);
    }
}

proptest! {
    #[test]
    fn test_symmetry_u64_parity(
        query in masked_query(0, 4, NUM_NODE_LABELS, NUM_EDGE_LABELS),
        target in labeled_graph(0, 6, NUM_NODE_LABELS as u8, NUM_EDGE_LABELS as u8),
    ) {
        assert_symmetry_parity(&query, &target);
    }

    #[test]
    fn test_symmetry_planted_u64_parity(
        (query, target, _) in planted_masked_query(),
    ) {
        assert_symmetry_parity(&query, &target);
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn test_symmetry_u128_parity(case in sparse_regime_case(65, 128)) {
        assert_symmetry_parity(&case.query, &case.target);
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn test_symmetry_wide_parity(case in sparse_regime_case(129, 196)) {
        assert_symmetry_parity(&case.query, &case.target);
    }
}
