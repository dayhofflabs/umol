//! Compare the groups of both backends independently of generator choice
//! and canonical ordering.

use proptest::prelude::*;
use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};
use umol_graph_core::{EdgeId, NodeId};

use super::{colored_graph, generated_subgroup};

proptest! {
    #[test]
    fn test_graph_automorphisms_parity((input, _) in colored_graph()) {
        let node_color = |v: NodeId| input.node_colors[v.index()];
        let edge_color = |e: EdgeId| input.edge_colors[e.index()];
        let [trail, nauty] = [TrailIr, Nauty].map(|algorithm| {
            [
                input.graph.automorphisms(node_color, edge_color, algorithm),
                input.graph
                    .canonical_labeling(node_color, edge_color, algorithm)
                    .into_automorphisms(),
            ]
        });
        for (left, right) in trail.iter().zip(&nauty) {
            prop_assert_eq!(left.group_order(), right.group_order());
            prop_assert_eq!(left.orbit_count(), right.orbit_count());
            for v in input.graph.node_ids() {
                prop_assert_eq!(left.orbit_representative(v), right.orbit_representative(v));
            }
            prop_assert_eq!(generated_subgroup(left), generated_subgroup(right));
        }
    }
}
