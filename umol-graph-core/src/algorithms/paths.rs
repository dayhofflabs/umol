//! Simple-path enumeration and pair-to-pair shortest-path / filtered simple-path
//! queries over undirected [`Graph`] edges.

use std::ops::ControlFlow;

use crate::algorithms::traversal::BreadthFirstEvent;
use crate::graph::{Graph, Neighbor};
use crate::id::{EdgeId, NodeId};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PathEnumerationAlgorithm {
    Dfs,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShortestPathAlgorithm {
    Bfs,
}

impl Graph {
    /// Shortest-path edge count between `start` and `end`, optionally bounded by
    /// `max_length`. Returns `None` when either endpoint is out of range or no
    /// path within the bound exists; returns `Some(0)` when `start == end` and
    /// `start` is in this graph.
    pub fn distance(
        &self,
        start: NodeId,
        end: NodeId,
        max_length: Option<usize>,
        algorithm: ShortestPathAlgorithm,
    ) -> Option<usize> {
        if !self.contains_node(start) || !self.contains_node(end) {
            return None;
        }
        if start == end {
            return Some(0);
        }
        match algorithm {
            ShortestPathAlgorithm::Bfs => {
                match self.visit_breadth_first([start], max_length, |event| match event {
                    BreadthFirstEvent::Discover { node, depth, .. } if node == end => {
                        ControlFlow::Break(depth)
                    }
                    _ => ControlFlow::Continue(()),
                }) {
                    ControlFlow::Break(depth) => Some(depth),
                    ControlFlow::Continue(()) => None,
                }
            }
        }
    }

    /// One shortest path from `start` to `end` as an ordered sequence of edges,
    /// optionally bounded by `max_length`. Returns `None` when either endpoint
    /// is out of range or no path within the bound exists; returns `Some(vec![])`
    /// when `start == end` and `start` is in this graph.
    ///
    /// # Semantic properties
    ///
    /// - `shortest_path(start, end, max_length, alg).map(|p| p.len())` equals
    ///   `distance(start, end, max_length, alg)`.
    /// - Consecutive edges share endpoints, starting at `start` and ending at
    ///   `end`, with no repeated vertices.
    pub fn shortest_path(
        &self,
        start: NodeId,
        end: NodeId,
        max_length: Option<usize>,
        algorithm: ShortestPathAlgorithm,
    ) -> Option<Vec<EdgeId>> {
        if !self.contains_node(start) || !self.contains_node(end) {
            return None;
        }
        if start == end {
            return Some(Vec::new());
        }
        match algorithm {
            ShortestPathAlgorithm::Bfs => {
                let mut parents: Vec<Option<Neighbor>> = vec![None; self.node_count()];
                let reached = self
                    .visit_breadth_first([start], max_length, |event| match event {
                        BreadthFirstEvent::Discover { node, parent, .. } => {
                            parents[node.index()] = parent;
                            if node == end {
                                ControlFlow::Break(())
                            } else {
                                ControlFlow::Continue(())
                            }
                        }
                        _ => ControlFlow::Continue(()),
                    })
                    .is_break();
                if !reached {
                    return None;
                }
                let mut edges = Vec::new();
                let mut cursor = end;
                while cursor != start {
                    let parent = parents[cursor.index()]
                        .expect("reached node in BFS tree must have a parent");
                    edges.push(parent.edge);
                    cursor = parent.node;
                }
                edges.reverse();
                Some(edges)
            }
        }
    }

    /// Visits each simple path (no repeated vertex) from `start` to `end` of at
    /// most `max_length` edges traversing only edges accepted by `edge_filter`,
    /// emitting each path as an ordered edge slice from `start` to `end`, until
    /// traversal completes or `visitor` returns [`ControlFlow::Break`].
    ///
    /// When `start == end` and `start` is in this graph, emits the trivial
    /// 0-edge path `&[]` once and never traverses cycles. Out-of-range endpoints
    /// emit nothing. Traversal is deterministic for a fixed graph
    /// representation, but its order is not a canonical ordering contract.
    pub fn visit_simple_paths_between<B, E, F>(
        &self,
        start: NodeId,
        end: NodeId,
        max_length: usize,
        mut edge_filter: E,
        algorithm: PathEnumerationAlgorithm,
        mut visitor: F,
    ) -> ControlFlow<B>
    where
        E: FnMut(EdgeId) -> bool,
        F: FnMut(&[EdgeId]) -> ControlFlow<B>,
    {
        if !self.contains_node(start) || !self.contains_node(end) {
            return ControlFlow::Continue(());
        }
        if start == end {
            return visitor(&[]);
        }
        if max_length == 0 {
            return ControlFlow::Continue(());
        }
        match algorithm {
            PathEnumerationAlgorithm::Dfs => self.visit_simple_paths_between_dfs(
                start,
                end,
                max_length,
                &mut edge_filter,
                &mut visitor,
            ),
        }
    }

    /// Collects every simple path from `start` to `end` of at most `max_length`
    /// edges accepted by `edge_filter` by collecting
    /// [`Graph::visit_simple_paths_between`].
    pub fn enumerate_simple_paths_between<E>(
        &self,
        start: NodeId,
        end: NodeId,
        max_length: usize,
        edge_filter: E,
        algorithm: PathEnumerationAlgorithm,
    ) -> Vec<Vec<EdgeId>>
    where
        E: FnMut(EdgeId) -> bool,
    {
        let mut result = Vec::new();
        let _: ControlFlow<()> = self.visit_simple_paths_between(
            start,
            end,
            max_length,
            edge_filter,
            algorithm,
            |edges| {
                result.push(edges.to_vec());
                ControlFlow::Continue(())
            },
        );
        result
    }

    fn visit_simple_paths_between_dfs<B, E, F>(
        &self,
        start: NodeId,
        end: NodeId,
        max_length: usize,
        edge_filter: &mut E,
        visitor: &mut F,
    ) -> ControlFlow<B>
    where
        E: FnMut(EdgeId) -> bool,
        F: FnMut(&[EdgeId]) -> ControlFlow<B>,
    {
        let mut visited = vec![false; self.node_count()];
        visited[start.index()] = true;
        let mut edges: Vec<EdgeId> = Vec::with_capacity(max_length.min(self.node_count()));
        let mut stack: Vec<(NodeId, usize)> = vec![(start, 0)];

        while let Some((node, next_idx)) = stack.last_mut() {
            let neighbors = self.neighbors(*node);
            if *next_idx >= neighbors.len() {
                let popped = *node;
                stack.pop();
                visited[popped.index()] = false;
                edges.pop();
                continue;
            }
            let neighbor = neighbors[*next_idx];
            *next_idx += 1;

            if !edge_filter(neighbor.edge) {
                continue;
            }
            if neighbor.node == end {
                edges.push(neighbor.edge);
                let result = visitor(&edges);
                edges.pop();
                if let ControlFlow::Break(value) = result {
                    return ControlFlow::Break(value);
                }
                continue;
            }
            if edges.len() + 1 < max_length && !visited[neighbor.node.index()] {
                visited[neighbor.node.index()] = true;
                edges.push(neighbor.edge);
                stack.push((neighbor.node, 0));
            }
        }
        ControlFlow::Continue(())
    }
    /// Visits each simple path (no repeated node) of 1..=`max_length` edges,
    /// each undirected path once as the ordered edge sequence from one
    /// endpoint, until traversal completes or the visitor returns
    /// [`ControlFlow::Break`]. The slice borrows the search's working buffer
    /// and is only valid for the duration of the call. Traversal is
    /// deterministic for a fixed graph representation, but its order is not a
    /// canonical ordering contract.
    pub fn visit_paths<B, F>(
        &self,
        max_length: u32,
        algorithm: PathEnumerationAlgorithm,
        mut visitor: F,
    ) -> ControlFlow<B>
    where
        F: FnMut(&[EdgeId]) -> ControlFlow<B>,
    {
        match algorithm {
            PathEnumerationAlgorithm::Dfs => self.visit_paths_dfs(max_length, &mut visitor),
        }
    }

    /// Collects every simple path as an owned edge sequence by collecting
    /// [`Graph::visit_paths`].
    pub fn enumerate_paths(
        &self,
        max_length: u32,
        algorithm: PathEnumerationAlgorithm,
    ) -> Vec<Vec<EdgeId>> {
        let mut result = Vec::new();
        let _: ControlFlow<()> = self.visit_paths(max_length, algorithm, |edges| {
            result.push(edges.to_vec());
            ControlFlow::Continue(())
        });
        result
    }

    fn visit_paths_dfs<B, F>(&self, max_length: u32, visitor: &mut F) -> ControlFlow<B>
    where
        F: FnMut(&[EdgeId]) -> ControlFlow<B>,
    {
        if max_length == 0 {
            return ControlFlow::Continue(());
        }
        let mut visited = vec![false; self.node_count()];
        let mut edges: Vec<EdgeId> = Vec::with_capacity(max_length as usize);
        for start in self.node_ids() {
            visited[start.index()] = true;
            let result = self.path_dfs(start, start, max_length, &mut visited, &mut edges, visitor);
            visited[start.index()] = false;
            if let ControlFlow::Break(value) = result {
                return ControlFlow::Break(value);
            }
        }
        ControlFlow::Continue(())
    }

    fn path_dfs<B, F>(
        &self,
        start: NodeId,
        current: NodeId,
        max_length: u32,
        visited: &mut [bool],
        edges: &mut Vec<EdgeId>,
        visitor: &mut F,
    ) -> ControlFlow<B>
    where
        F: FnMut(&[EdgeId]) -> ControlFlow<B>,
    {
        if edges.len() == max_length as usize {
            return ControlFlow::Continue(());
        }
        for neighbor in self.neighbors(current) {
            if visited[neighbor.node.index()] {
                continue;
            }
            visited[neighbor.node.index()] = true;
            edges.push(neighbor.edge);
            // Canonical orientation: emit each undirected path from its lower endpoint.
            let emitted = if start.0 < neighbor.node.0 {
                visitor(edges)
            } else {
                ControlFlow::Continue(())
            };
            let result = match emitted {
                ControlFlow::Continue(()) => {
                    self.path_dfs(start, neighbor.node, max_length, visited, edges, visitor)
                }
                ControlFlow::Break(value) => ControlFlow::Break(value),
            };
            edges.pop();
            visited[neighbor.node.index()] = false;
            if let ControlFlow::Break(value) = result {
                return ControlFlow::Break(value);
            }
        }
        ControlFlow::Continue(())
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;

    fn sorted_sets(mut sets: Vec<Vec<EdgeId>>) -> Vec<Vec<u32>> {
        let mut out: Vec<Vec<u32>> = sets
            .iter_mut()
            .map(|s| {
                let mut ids: Vec<u32> = s.iter().map(|e| e.0).collect();
                ids.sort_unstable();
                ids
            })
            .collect();
        out.sort_unstable();
        out
    }

    #[rstest]
    #[case::path3_len1(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]), 1,
        vec![vec![0], vec![1], vec![2]]
    )]
    #[case::path3_len3(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]), 3,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![1, 2], vec![0, 1, 2]]
    )]
    #[case::triangle(
        Graph::new(3, &[[0, 1], [1, 2], [0, 2]]), 3,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]
    )]
    #[case::star(
        Graph::new(4, &[[0, 1], [0, 2], [0, 3]]), 2,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]
    )]
    fn test_graph_visit_paths(
        #[case] graph: Graph,
        #[case] max_length: u32,
        #[case] expected: Vec<Vec<u32>>,
    ) {
        let mut collected: Vec<Vec<EdgeId>> = Vec::new();
        let flow: ControlFlow<()> =
            graph.visit_paths(max_length, PathEnumerationAlgorithm::Dfs, |edges| {
                collected.push(edges.to_vec());
                ControlFlow::Continue(())
            });
        assert_eq!(flow, ControlFlow::Continue(()));
        let mut expected = expected;
        expected.sort_unstable();
        assert_eq!(sorted_sets(collected), expected);
    }

    #[rstest]
    #[case::triangle(
        Graph::new(3, &[[0, 1], [1, 2], [0, 2]]), 3,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]
    )]
    fn test_graph_visit_paths_termination(
        #[case] graph: Graph,
        #[case] max_length: u32,
        #[case] expected: Vec<Vec<u32>>,
    ) {
        let flow = graph.visit_paths(max_length, PathEnumerationAlgorithm::Dfs, |edges| {
            ControlFlow::Break(edges.to_vec())
        });
        let ControlFlow::Break(first) = flow else {
            panic!("expected Break on first emission");
        };
        let mut ids: Vec<u32> = first.iter().map(|e| e.0).collect();
        ids.sort_unstable();
        assert!(expected.contains(&ids), "invalid path {ids:?}");
    }

    #[rstest]
    #[case::path3_len1(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]), 1,
        vec![vec![0], vec![1], vec![2]]
    )]
    #[case::path3_len3(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]), 3,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![1, 2], vec![0, 1, 2]]
    )]
    #[case::triangle(
        Graph::new(3, &[[0, 1], [1, 2], [0, 2]]), 3,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]
    )]
    #[case::star(
        Graph::new(4, &[[0, 1], [0, 2], [0, 3]]), 2,
        vec![vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]
    )]
    fn test_graph_enumerate_paths(
        #[case] graph: Graph,
        #[case] max_length: u32,
        #[case] expected: Vec<Vec<u32>>,
    ) {
        let paths = graph.enumerate_paths(max_length, PathEnumerationAlgorithm::Dfs);
        let mut expected = expected;
        expected.sort_unstable();
        assert_eq!(sorted_sets(paths), expected);
    }

    #[rstest]
    #[case::same_endpoint(Graph::new(2, &[[0, 1]]), NodeId(0), NodeId(0), None, Some(vec![]))]
    #[case::same_endpoint_zero_bound(Graph::new(2, &[[0, 1]]), NodeId(0), NodeId(0), Some(0), Some(vec![]))]
    #[case::adjacent(Graph::new(3, &[[0, 1], [1, 2]]), NodeId(0), NodeId(1), None, Some(vec![EdgeId(0)]))]
    #[case::chain_end_to_end(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]),
        NodeId(0),
        NodeId(3),
        None,
        Some(vec![EdgeId(0), EdgeId(1), EdgeId(2)]),
    )]
    #[case::chain_within_bound(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]),
        NodeId(0),
        NodeId(2),
        Some(2),
        Some(vec![EdgeId(0), EdgeId(1)]),
    )]
    #[case::chain_exceeds_bound(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3]]),
        NodeId(0),
        NodeId(3),
        Some(2),
        None,
    )]
    #[case::distinct_zero_bound(
        Graph::new(2, &[[0, 1]]),
        NodeId(0),
        NodeId(1),
        Some(0),
        None,
    )]
    #[case::disconnected(
        Graph::new(4, &[[0, 1], [2, 3]]),
        NodeId(0),
        NodeId(3),
        None,
        None,
    )]
    #[case::out_of_range_start(Graph::new(2, &[[0, 1]]), NodeId(2), NodeId(0), None, None)]
    #[case::out_of_range_end(Graph::new(2, &[[0, 1]]), NodeId(0), NodeId(2), None, None)]
    fn test_graph_shortest_path(
        #[case] graph: Graph,
        #[case] start: NodeId,
        #[case] end: NodeId,
        #[case] max_length: Option<usize>,
        #[case] expected: Option<Vec<EdgeId>>,
    ) {
        let path = graph.shortest_path(start, end, max_length, ShortestPathAlgorithm::Bfs);
        assert_eq!(path, expected);
        assert_eq!(
            graph.distance(start, end, max_length, ShortestPathAlgorithm::Bfs),
            expected.as_ref().map(Vec::len),
        );
    }

    #[rstest]
    #[case::same_endpoint(
        Graph::new(3, &[[0, 1], [1, 2], [2, 0]]),
        NodeId(0),
        NodeId(0),
        3,
        vec![],
        vec![vec![]],
    )]
    #[case::triangle_all(
        Graph::new(3, &[[0, 1], [1, 2], [2, 0]]),
        NodeId(0),
        NodeId(2),
        3,
        vec![],
        vec![vec![EdgeId(0), EdgeId(1)], vec![EdgeId(2)]],
    )]
    #[case::triangle_length_one(
        Graph::new(3, &[[0, 1], [1, 2], [2, 0]]),
        NodeId(0),
        NodeId(2),
        1,
        vec![],
        vec![vec![EdgeId(2)]],
    )]
    #[case::triangle_filtered(
        Graph::new(3, &[[0, 1], [1, 2], [2, 0]]),
        NodeId(0),
        NodeId(2),
        3,
        vec![EdgeId(2)],
        vec![vec![EdgeId(0), EdgeId(1)]],
    )]
    #[case::lollipop_no_path_through_end(
        Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 1]]),
        NodeId(0),
        NodeId(1),
        4,
        vec![],
        vec![vec![EdgeId(0)]],
    )]
    #[case::out_of_range(
        Graph::new(2, &[[0, 1]]),
        NodeId(0),
        NodeId(2),
        2,
        vec![],
        vec![],
    )]
    fn test_graph_enumerate_simple_paths_between(
        #[case] graph: Graph,
        #[case] start: NodeId,
        #[case] end: NodeId,
        #[case] max_length: usize,
        #[case] blocked_edges: Vec<EdgeId>,
        #[case] expected: Vec<Vec<EdgeId>>,
    ) {
        let mut actual = graph.enumerate_simple_paths_between(
            start,
            end,
            max_length,
            |e| !blocked_edges.contains(&e),
            PathEnumerationAlgorithm::Dfs,
        );
        let mut expected = expected;
        actual.sort();
        expected.sort();
        assert_eq!(actual, expected);
    }

    #[rstest]
    fn test_graph_visit_simple_paths_between_break() {
        let graph = Graph::new(3, &[[0, 1], [1, 2], [2, 0]]);
        let mut visited = 0usize;
        let result = graph.visit_simple_paths_between(
            NodeId(0),
            NodeId(2),
            3,
            |_| true,
            PathEnumerationAlgorithm::Dfs,
            |edges| {
                visited += 1;
                ControlFlow::Break(edges.to_vec())
            },
        );
        assert_eq!(visited, 1);
        assert!(matches!(result, ControlFlow::Break(_)));
    }
}
