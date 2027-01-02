use pretty_assertions::assert_eq;
use rstest::rstest;

use super::{parse_graph6, SIMPLE_GRAPHS_GRAPH6};
use crate::algorithms::automorphism::AutomorphismAlgorithm::{Nauty, TrailIr};
use crate::algorithms::automorphism::AutomorphismScratch;
use crate::algorithms::subgraph_isomorphism::{QuerySymmetryConstraints, TargetSymmetry};

#[rstest]
fn test_symmetry_simple_through_8_parity() {
    let mut trail_scratch = AutomorphismScratch::new();
    let mut nauty_scratch = AutomorphismScratch::new();
    let mut checked = 0usize;

    for line in SIMPLE_GRAPHS_GRAPH6.lines() {
        let graph = parse_graph6(line);
        checked += 1;

        let q_trail = QuerySymmetryConstraints::from_graph_with_scratch(
            &graph,
            |_| 0u8,
            |_| 0u8,
            TrailIr,
            &mut trail_scratch,
        );
        let q_nauty = QuerySymmetryConstraints::from_graph_with_scratch(
            &graph,
            |_| 0u8,
            |_| 0u8,
            Nauty,
            &mut nauty_scratch,
        );
        assert_eq!(q_trail.constraints(), q_nauty.constraints());
        assert_eq!(q_trail.is_trivial(), q_nauty.is_trivial());

        let t_trail = TargetSymmetry::from_graph_with_scratch(
            &graph,
            |_| 0u8,
            |_| 0u8,
            TrailIr,
            &mut trail_scratch,
        );
        let t_nauty = TargetSymmetry::from_graph_with_scratch(
            &graph,
            |_| 0u8,
            |_| 0u8,
            Nauty,
            &mut nauty_scratch,
        );
        assert_eq!(t_trail.orbit_count(), t_nauty.orbit_count());
        assert_eq!(t_trail.orbit_reps_u64(), t_nauty.orbit_reps_u64());
        for v in graph.node_ids() {
            assert_eq!(
                t_trail.orbit_representative(v),
                t_nauty.orbit_representative(v),
            );
        }
    }
    // All 1 + 2 + 4 + 11 + 34 + 156 + 1,044 + 12,346 = 13,598 simple graphs through order 8.
    assert_eq!(checked, 13_598);
}
