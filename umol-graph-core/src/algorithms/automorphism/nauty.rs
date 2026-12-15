use umol_nauty_sys::{run_weighted, WeightedNautyInput};

use super::{AutomorphismGroup, AutomorphismGroupOrder, AutomorphismScratch};
use crate::graph::Graph;
use crate::id::NodeId;

pub(super) fn solve(
    graph: &Graph,
    scratch: &AutomorphismScratch,
    get_canon: bool,
) -> (AutomorphismGroup, Vec<NodeId>) {
    let node_count = graph.node_count();
    let edge_count = graph.edge_count();
    let mut offsets = Vec::with_capacity(node_count + 1);
    let mut neighbors = Vec::with_capacity(2 * edge_count);
    let mut weights = Vec::with_capacity(2 * edge_count);
    offsets.push(0);
    for node in graph.node_ids() {
        for neighbor in graph.neighbors(node) {
            neighbors.push(neighbor.node.0);
            weights.push(scratch.edge_ranks[neighbor.edge.index()]);
        }
        offsets.push(neighbors.len());
    }

    let input = WeightedNautyInput::try_new(
        node_count,
        offsets,
        neighbors,
        weights,
        scratch.node_ranks.clone(),
        scratch.node_order.clone(),
    )
    .expect("Graph produces valid weighted nauty input");
    let output = run_weighted(&input, get_canon).expect("weighted vendored nauty succeeds");
    let orbit_count = output
        .orbits
        .iter()
        .enumerate()
        .filter(|&(vertex, &rep)| vertex == rep as usize)
        .count();
    let group = AutomorphismGroup {
        orbits: output.orbits.into_iter().map(NodeId).collect(),
        node_count,
        orbit_count,
        group_order: AutomorphismGroupOrder::from_scientific(
            output.group_order.mantissa,
            output.group_order.exponent,
        ),
        generators: output
            .generators
            .into_iter()
            .map(|generator| generator.into_iter().map(NodeId).collect())
            .collect(),
    };
    let labels = output.canonical_labels.into_iter().map(NodeId).collect();
    (group, labels)
}
