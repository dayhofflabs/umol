use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rstest::rstest;
use umol_perm::GroupOrder;

use super::fixtures::{
    nucr_complex_fixtures, permute_colored_graph, representative_fixtures, simple_colored_graphs,
    stabilizer_fixtures, ColoredGraphCase,
};
use super::{generated_subgroup, SUBGROUP_CLOSURE_LIMIT};
use crate::algorithms::automorphism::AutomorphismAlgorithm::{Nauty, TrailIr};
use crate::algorithms::automorphism::AutomorphismGroup;
use crate::graph::Graph;
use crate::id::{EdgeId, NodeId};

fn assert_group_order_parity(label: &str, left: GroupOrder, right: GroupOrder) {
    match (left, right) {
        (
            GroupOrder::Scientific {
                mantissa: lm,
                exponent: le,
            },
            GroupOrder::Scientific {
                mantissa: rm,
                exponent: re,
            },
        ) => {
            let normalize = |mut m: f64, mut e: i32| {
                while m >= 10.0 {
                    m /= 10.0;
                    e += 1;
                }
                while m > 0.0 && m < 1.0 {
                    m *= 10.0;
                    e -= 1;
                }
                (m, e)
            };
            let (lm, le) = normalize(lm, le);
            let (rm, re) = normalize(rm, re);
            assert_eq!(
                le, re,
                "scientific group_order exponent differs on {label}: {left:?} vs {right:?}"
            );
            assert!(
                (lm - rm).abs() <= 1e-12 * lm.abs().max(1.0),
                "scientific group_order mantissa differs on {label}: {left:?} vs {right:?}"
            );
        }
        _ => assert_eq!(left, right, "group_order differs on {label}"),
    }
}

fn assert_group_parity(label: &str, left: &AutomorphismGroup, right: &AutomorphismGroup) {
    assert_eq!(left.node_count(), right.node_count(), "{label}");
    assert_eq!(left.orbit_count(), right.orbit_count(), "{label}");
    for v in 0..left.node_count() as u32 {
        let node = NodeId(v);
        assert_eq!(
            left.orbit_representative(node),
            right.orbit_representative(node),
            "{label} at {v}"
        );
    }
    assert_group_order_parity(label, left.group_order(), right.group_order());
    if left
        .group_order()
        .exact_value()
        .is_some_and(|order| order <= SUBGROUP_CLOSURE_LIMIT)
    {
        assert_eq!(
            generated_subgroup(left),
            generated_subgroup(right),
            "{label}"
        );
    }
}

fn assert_automorphism_parity(
    label: &str,
    graph: &Graph,
    node_colors: &[u32],
    edge_colors: &[u32],
) {
    let node_color = |node: NodeId| node_colors[node.index()];
    let edge_color = |edge: EdgeId| edge_colors[edge.index()];
    let trail = graph.automorphisms(node_color, edge_color, TrailIr);
    let nauty = graph.automorphisms(node_color, edge_color, Nauty);
    assert_group_parity(label, &trail, &nauty);

    let trail = graph.canonical_labeling(node_color, edge_color, TrailIr);
    let nauty = graph.canonical_labeling(node_color, edge_color, Nauty);
    assert_group_parity(label, trail.automorphisms(), nauty.automorphisms());
}

#[rstest]
#[case::representative(representative_fixtures(), 6)]
#[case::nucr(nucr_complex_fixtures(), 0)]
#[case::stabilizers(stabilizer_fixtures(), 0)]
fn test_graph_automorphisms_colored_parity(
    #[case] cases: Vec<ColoredGraphCase>,
    #[case] relabelings: usize,
) {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2540_0006_0000_0001);
    for case in cases {
        assert_automorphism_parity(case.name, &case.graph, &case.node_colors, &case.edge_colors);
        for _ in 0..relabelings {
            let (graph, nodes, edges) =
                permute_colored_graph(&case.graph, &case.node_colors, &case.edge_colors, &mut rng);
            assert_automorphism_parity(case.name, &graph, &nodes, &edges);
        }
    }
}

#[rstest]
fn test_graph_automorphisms_simple_through_8_parity() {
    let mut checked = 0;
    for (idx, case) in simple_colored_graphs().enumerate() {
        assert_automorphism_parity(
            &format!("simple_g6_{idx}"),
            &case.graph,
            &case.node_colors,
            &case.edge_colors,
        );
        checked += 1;
    }
    assert_eq!(checked, 13_598);
}
