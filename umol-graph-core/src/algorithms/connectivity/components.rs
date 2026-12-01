//! Connected components.
//!
//! Unrestricted breadth-first traversal supplies sorted component node sets.

use std::ops::ControlFlow;

use crate::algorithms::traversal::BreadthFirstEvent;
use crate::graph::Graph;
use crate::id::NodeId;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConnectedComponentsAlgorithm {
    Bfs,
}

/// Partition of a [`Graph`]'s vertices into connected components.
///
/// Issued by [`Graph::connected_components`]. Components are ordered by their
/// least [`NodeId`], and members within each component are sorted by [`NodeId`].
/// Queries taking a [`NodeId`] return `None` when the node id is out of range.
///
/// # Semantic properties
///
/// - `component_of(a) == component_of(b)` holds iff a path connects `a` and `b`.
/// - `is_connected()` holds iff `count() <= 1` (empty and singleton graphs are
///   connected).
/// - `iter()` yields the exact slices emitted by
///   [`Graph::visit_connected_components`].
/// - All [`ConnectedComponentsAlgorithm`] variants produce equal partitions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GraphComponents {
    components: Vec<u32>,
    members: Vec<NodeId>,
    offsets: Vec<usize>,
}

impl GraphComponents {
    /// Number of connected components (`0` for an empty graph).
    pub fn count(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Number of nodes covered by this partition.
    pub fn node_count(&self) -> usize {
        self.components.len()
    }

    /// Whether the graph has at most one connected component.
    pub fn is_connected(&self) -> bool {
        self.count() <= 1
    }

    /// Component index of `node` in `0..self.count()`, or `None` if out of range.
    pub fn component_of(&self, node: NodeId) -> Option<usize> {
        self.components.get(node.index()).map(|&c| c as usize)
    }

    /// Whether `a` and `b` lie in the same connected component, or `None` if either
    /// node is out of range.
    pub fn same_component(&self, a: NodeId, b: NodeId) -> Option<bool> {
        Some(self.component_of(a)? == self.component_of(b)?)
    }

    /// Sorted node slice of component `index`, or `None` if `index >= self.count()`.
    pub fn component(&self, index: usize) -> Option<&[NodeId]> {
        let start = *self.offsets.get(index)?;
        let end = *self.offsets.get(index + 1)?;
        Some(&self.members[start..end])
    }

    /// Sorted node slice of the component containing `node`, or `None` if `node`
    /// is out of range.
    pub fn members_of(&self, node: NodeId) -> Option<&[NodeId]> {
        self.component(self.component_of(node)?)
    }

    /// Iterate over the sorted node slices of all connected components in
    /// canonical order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[NodeId]> + '_ {
        self.offsets.windows(2).map(|w| &self.members[w[0]..w[1]])
    }
}

impl Graph {
    /// Partition this graph's vertices into connected components.
    pub fn connected_components(&self, algorithm: ConnectedComponentsAlgorithm) -> GraphComponents {
        let node_count = self.node_count();
        let mut components = vec![0u32; node_count];
        let mut members = Vec::with_capacity(node_count);
        let mut offsets = vec![0usize];
        let mut index = 0u32;
        let _: ControlFlow<()> = self.visit_connected_components(algorithm, |component| {
            for &node in component {
                components[node.index()] = index;
            }
            members.extend_from_slice(component);
            offsets.push(members.len());
            index += 1;
            ControlFlow::Continue(())
        });
        GraphComponents {
            components,
            members,
            offsets,
        }
    }

    /// Visits each connected component as a borrowed, sorted node slice.
    ///
    /// # Semantic properties
    ///
    /// On completion, the emitted components partition all nodes into maximal
    /// connected sets. Each slice is sorted by node id; components are ordered
    /// by their least node id. Empty graphs emit no components.
    ///
    /// Bfs collects one component through unrestricted breadth-first traversal
    /// and visits it at FinishTree. A visitor's [`ControlFlow::Break`] returns
    /// immediately, before another component is explored. Callback panics or
    /// nontermination remain caller-owned. The slice is borrowed for the call;
    /// copy it to retain the component.
    pub fn visit_connected_components<B, V>(
        &self,
        algorithm: ConnectedComponentsAlgorithm,
        mut visitor: V,
    ) -> ControlFlow<B>
    where
        V: FnMut(&[NodeId]) -> ControlFlow<B>,
    {
        match algorithm {
            ConnectedComponentsAlgorithm::Bfs => {
                let mut component = Vec::new();
                self.visit_breadth_first(self.node_ids(), None, |event| {
                    match event {
                        BreadthFirstEvent::Discover { node, .. } => component.push(node),
                        BreadthFirstEvent::FinishTree { .. } => {
                            component.sort_unstable();
                            visitor(&component)?;
                            component.clear();
                        }
                        BreadthFirstEvent::Finish { .. } => (),
                    }
                    ControlFlow::Continue(())
                })
            }
        }
    }

    /// Collects connected components as sorted node vectors.
    ///
    /// # Semantic properties
    ///
    /// The result is exactly the sequence emitted by
    /// [`Graph::visit_connected_components`] with the same algorithm and a
    /// visitor that always continues, preserving component and member order.
    pub fn enumerate_connected_components(
        &self,
        alg: ConnectedComponentsAlgorithm,
    ) -> Vec<Vec<NodeId>> {
        let mut components = Vec::new();
        let _: ControlFlow<()> = self.visit_connected_components(alg, |component| {
            components.push(component.to_vec());
            ControlFlow::Continue(())
        });
        components
    }
}

#[cfg(test)]
mod tests {
    use std::ops::ControlFlow;

    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::ConnectedComponentsAlgorithm::Bfs;
    use crate::graph::Graph;
    use crate::id::NodeId;

    fn n(i: u32) -> NodeId {
        NodeId(i)
    }

    #[rstest]
    #[case::empty(Graph::new(0, &[]), vec![])]
    #[case::isolated(Graph::new(3, &[]), vec![vec![NodeId(0)], vec![NodeId(1)], vec![NodeId(2)]])]
    #[case::interleaved(
        Graph::new(6, &[[0, 4], [4, 2], [2, 1], [3, 5]]),
        vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(4)], vec![NodeId(3), NodeId(5)]]
    )]
    #[case::two_pairs(
        Graph::new(4, &[[0, 2], [1, 3]]),
        vec![vec![NodeId(0), NodeId(2)], vec![NodeId(1), NodeId(3)]]
    )]
    fn test_graph_visit_connected_components(
        #[case] graph: Graph,
        #[case] expected: Vec<Vec<NodeId>>,
    ) {
        let mut actual = Vec::new();
        let result = graph.visit_connected_components(Bfs, |component| {
            actual.push(component.to_vec());
            ControlFlow::<()>::Continue(())
        });
        assert_eq!(result, ControlFlow::Continue(()));
        assert_eq!(actual, expected);
    }

    #[rstest]
    #[case::first(0)]
    #[case::middle(1)]
    #[case::last(2)]
    fn test_graph_visit_connected_components_break(#[case] stop: usize) {
        let graph = Graph::new(7, &[[0, 4], [4, 2], [1, 5], [3, 6]]);
        let expected = [
            vec![NodeId(0), NodeId(2), NodeId(4)],
            vec![NodeId(1), NodeId(5)],
            vec![NodeId(3), NodeId(6)],
        ];
        let mut actual = Vec::new();
        let result = graph.visit_connected_components(Bfs, |component| {
            actual.push(component.to_vec());
            if actual.len() == stop + 1 {
                ControlFlow::Break(component.to_vec())
            } else {
                ControlFlow::Continue(())
            }
        });
        assert_eq!(result, ControlFlow::Break(expected[stop].clone()));
        assert_eq!(actual, expected[..=stop]);
    }

    #[rstest]
    #[case::empty(0, vec![], vec![])]
    #[case::isolated(3, vec![], vec![vec![n(0)], vec![n(1)], vec![n(2)]])]
    #[case::single_edge(2, vec![[0, 1]], vec![vec![n(0), n(1)]])]
    #[case::triangle(3, vec![[0, 1], [1, 2], [0, 2]], vec![vec![n(0), n(1), n(2)]])]
    #[case::two_components(4, vec![[0, 1], [2, 3]], vec![vec![n(0), n(1)], vec![n(2), n(3)]])]
    fn test_graph_enumerate_connected_components(
        #[case] node_count: usize,
        #[case] edges: Vec<[u32; 2]>,
        #[case] expected: Vec<Vec<NodeId>>,
    ) {
        let g = Graph::new(node_count, &edges);
        assert_eq!(g.enumerate_connected_components(Bfs), expected);
    }

    #[rstest]
    #[case::empty(Graph::new(0, &[]), 0, 0, true, vec![], vec![(NodeId(0), NodeId(0), None)])]
    #[case::singleton(
        Graph::new(1, &[]),
        1,
        1,
        true,
        vec![vec![NodeId(0)]],
        vec![(NodeId(0), NodeId(0), Some(true)), (NodeId(0), NodeId(1), None)],
    )]
    #[case::isolated(
        Graph::new(3, &[]),
        3,
        3,
        false,
        vec![vec![NodeId(0)], vec![NodeId(1)], vec![NodeId(2)]],
        vec![(NodeId(0), NodeId(1), Some(false)), (NodeId(2), NodeId(2), Some(true))],
    )]
    #[case::interleaved(
        Graph::new(6, &[[0, 4], [4, 2], [2, 1], [3, 5]]),
        2,
        6,
        false,
        vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(4)], vec![NodeId(3), NodeId(5)]],
        vec![
            (NodeId(0), NodeId(4), Some(true)),
            (NodeId(1), NodeId(2), Some(true)),
            (NodeId(3), NodeId(5), Some(true)),
            (NodeId(0), NodeId(3), Some(false)),
            (NodeId(4), NodeId(5), Some(false)),
            (NodeId(0), NodeId(6), None),
        ],
    )]
    fn test_graph_connected_components(
        #[case] graph: Graph,
        #[case] expected_count: usize,
        #[case] expected_nodes: usize,
        #[case] expected_connected: bool,
        #[case] expected_slices: Vec<Vec<NodeId>>,
        #[case] pairs: Vec<(NodeId, NodeId, Option<bool>)>,
    ) {
        let cc = graph.connected_components(Bfs);
        assert_eq!(cc.count(), expected_count);
        assert_eq!(cc.node_count(), expected_nodes);
        assert_eq!(cc.is_connected(), expected_connected);
        let collected: Vec<Vec<NodeId>> = cc.iter().map(|slice| slice.to_vec()).collect();
        assert_eq!(collected, expected_slices);
        assert_eq!(cc.iter().len(), expected_count);
        assert_eq!(cc.component(expected_count), None);
        for (idx, expected_slice) in expected_slices.iter().enumerate() {
            assert_eq!(cc.component(idx), Some(expected_slice.as_slice()));
            for &node in expected_slice {
                assert_eq!(cc.component_of(node), Some(idx));
                assert_eq!(cc.members_of(node), Some(expected_slice.as_slice()));
            }
        }
        assert_eq!(cc.component_of(NodeId(expected_nodes as u32)), None);
        assert_eq!(cc.members_of(NodeId(expected_nodes as u32)), None);
        for (a, b, expected) in pairs {
            assert_eq!(cc.same_component(a, b), expected);
            assert_eq!(cc.same_component(b, a), expected);
        }
    }
}
