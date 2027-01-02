//! Colored simple graphs through twelve vertices, with unrestricted colorings
//! or a known symmetry. Each backend's generators must preserve the colored
//! graph and induce the reported orbits. Relabeling transports the group
//! and preserves the canonical colored adjacency within a backend.
//!
//! Parity compares the groups from both public operations. The vertex bound
//! keeps orders exact. We enumerate subgroups through order 4,096.

#[cfg(feature = "nauty")]
#[path = "automorphism/parity.rs"]
mod parity;

use std::collections::{BTreeMap, HashSet, VecDeque};

use proptest::prelude::*;
use strum::VariantArray;
use umol_graph_core::{AutomorphismAlgorithm, AutomorphismGroup, EdgeId, Graph, NodeId, UnionFind};

#[derive(Clone, Debug, PartialEq, Eq)]
struct ColoredGraph {
    graph: Graph,
    node_colors: Vec<u8>,
    edge_colors: Vec<u8>,
}

impl ColoredGraph {
    // order[new] is the old vertex at that position, as in CanonicalLabeling.
    fn reordered(&self, order: &[NodeId]) -> Self {
        let mut edges = Vec::new();
        let mut edge_colors = Vec::new();
        for (i, &u) in order.iter().enumerate() {
            for (j, &v) in order.iter().enumerate().skip(i + 1) {
                if let Some(edge) = self.graph.find_edge(u, v) {
                    edges.push([i as u32, j as u32]);
                    edge_colors.push(self.edge_colors[edge.index()]);
                }
            }
        }
        Self {
            graph: Graph::new(order.len(), &edges),
            node_colors: order.iter().map(|v| self.node_colors[v.index()]).collect(),
            edge_colors,
        }
    }
}

fn colored_graph() -> impl Strategy<Value = (ColoredGraph, Vec<NodeId>)> {
    let sizes = prop_oneof![
        (0usize..=12).prop_map(|n| (n, 0)),
        (2usize..=12).prop_flat_map(|n| (Just(n), 1..=n / 2)),
    ];
    (sizes, 1u8..=4, 1u8..=4)
        .prop_flat_map(|((n, swaps), node_colors, edge_colors)| {
            let mut symmetry: Vec<_> = (0..n).map(NodeId::from).collect();
            for pair in symmetry[..2 * swaps].chunks_exact_mut(2) {
                pair.swap(0, 1);
            }
            // Choose presence and color once per orbit of unordered pairs.
            let mut pairs = Vec::new();
            for u in 0..n {
                for v in u + 1..n {
                    let pair = [u as u32, v as u32];
                    let mut image = [symmetry[u].0, symmetry[v].0];
                    image.sort_unstable();
                    if pair <= image {
                        pairs.push((pair, image));
                    }
                }
            }
            (
                Just(symmetry),
                prop::collection::vec(0..node_colors, n),
                prop::collection::vec(prop::option::of(0..edge_colors), pairs.len()),
                Just(pairs),
            )
        })
        .prop_map(|(symmetry, mut node_colors, colors, pairs)| {
            for (v, image) in symmetry.iter().enumerate() {
                node_colors[v] = node_colors[v.min(image.index())];
            }
            let mut colored_edges = BTreeMap::new();
            for ((pair, image), color) in pairs.into_iter().zip(colors) {
                if let Some(color) = color {
                    colored_edges.insert(pair, color);
                    colored_edges.insert(image, color);
                }
            }
            let (edges, edge_colors): (Vec<_>, Vec<_>) = colored_edges.into_iter().unzip();
            let graph = Graph::new(node_colors.len(), &edges);
            (
                ColoredGraph {
                    graph,
                    node_colors,
                    edge_colors,
                },
                symmetry,
            )
        })
}

fn generated_subgroup(group: &AutomorphismGroup) -> Option<HashSet<Vec<NodeId>>> {
    let order = group.group_order().exact_value().unwrap();
    if order > 4_096 {
        return None;
    }
    let identity: Vec<_> = (0..group.node_count()).map(NodeId::from).collect();
    let mut elements = HashSet::from([identity.clone()]);
    let mut queue = VecDeque::from([identity]);
    while let Some(current) = queue.pop_front() {
        for generator in group.generators() {
            let next: Vec<_> = current.iter().map(|v| generator[v.index()]).collect();
            if elements.insert(next.clone()) {
                assert!(elements.len() as u128 <= order);
                queue.push_back(next);
            }
        }
    }
    assert_eq!(elements.len() as u128, order);
    Some(elements)
}

fn assert_group(input: &ColoredGraph, group: &AutomorphismGroup, symmetry: &[NodeId]) {
    let graph = &input.graph;
    assert_eq!(group.node_count(), graph.node_count());
    let nodes: Vec<_> = graph.node_ids().collect();
    let mut orbits = UnionFind::new(nodes.len());
    for generator in group.generators() {
        let mut image = generator.clone();
        image.sort_unstable();
        assert_eq!(image, nodes);
        assert_eq!(input.reordered(generator), *input);
        for (v, target) in generator.iter().enumerate() {
            orbits.union(v, target.index());
        }
    }
    let mut representatives = BTreeMap::new();
    for v in graph.node_ids() {
        let first = representatives.entry(orbits.find(v.index())).or_insert(v);
        assert_eq!(group.orbit_representative(v), *first);
        assert_eq!(group.is_orbit_representative(v), *first == v);
        assert!(group.same_orbit(v, symmetry[v.index()]));
    }
    assert_eq!(group.orbit_count(), representatives.len());
    assert_eq!(group.orbits().len(), representatives.len());
}

proptest! {
    #[test]
    fn test_graph_automorphisms(
        (input, symmetry, order) in colored_graph().prop_flat_map(|(input, symmetry)| {
            let nodes = input.graph.node_ids().collect::<Vec<_>>();
            (Just(input), Just(symmetry), Just(nodes).prop_shuffle())
        }),
    ) {
        let reordered = input.reordered(&order);
        let nodes: Vec<_> = input.graph.node_ids().collect();
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let node_color = |v: NodeId| input.node_colors[v.index()];
            let edge_color = |e: EdgeId| input.edge_colors[e.index()];
            let group = input.graph.automorphisms(node_color, edge_color, algorithm);
            let labeling = input.graph.canonical_labeling(node_color, edge_color, algorithm);
            assert_group(&input, &group, &symmetry);
            assert_group(&input, labeling.automorphisms(), &symmetry);
            prop_assert_eq!(group.group_order(), labeling.automorphisms().group_order());
            for v in input.graph.node_ids() {
                prop_assert_eq!(
                    group.orbit_representative(v),
                    labeling.automorphisms().orbit_representative(v),
                );
            }

            let relabeled = reordered.graph.canonical_labeling(
                |v| reordered.node_colors[v.index()],
                |e| reordered.edge_colors[e.index()],
                algorithm,
            );
            for labels in [labeling.labels(), relabeled.labels()] {
                let mut image = labels.to_vec();
                image.sort_unstable();
                prop_assert_eq!(&image, &nodes);
            }
            prop_assert_eq!(
                input.reordered(labeling.labels()),
                reordered.reordered(relabeled.labels()),
            );
            prop_assert_eq!(group.group_order(), relabeled.automorphisms().group_order());
            for i in reordered.graph.node_ids() {
                for j in reordered.graph.node_ids() {
                    prop_assert_eq!(
                        group.same_orbit(order[i.index()], order[j.index()]),
                        relabeled.automorphisms().same_orbit(i, j),
                    );
                }
            }
            if let Some(elements) = generated_subgroup(&group) {
                prop_assert!(elements.contains(&symmetry));
                let mut original = nodes.clone();
                for permutation in generated_subgroup(relabeled.automorphisms()).unwrap() {
                    for (i, &v) in order.iter().enumerate() {
                        original[v.index()] = order[permutation[i].index()];
                    }
                    prop_assert!(elements.contains(&original));
                }
                prop_assert_eq!(generated_subgroup(labeling.automorphisms()), Some(elements));
            }
        }
    }
}
