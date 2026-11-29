//! Localized-bond connected-component partitions.

use umol_graph_core::{ConnectedComponentsAlgorithm, Graph, GraphComponents, NodeId};

use super::id::AtomId;

/// Partition of a molecule's localized-bond topology into connected components.
///
/// Owns its topology data independently of the source molecule. The partition
/// stays applicable while the molecule's localized-bond topology and atom ids
/// are unchanged; attribute-only mutations do not require recomputation.
///
/// Issued by `GraphView::connected_components` via [`crate::ir::Molecule::graph`].
/// Components are ordered by their least [`AtomId`], and members within each
/// component are sorted by [`AtomId`]. Atom queries return `None` when an atom
/// id is out of range for the partitioned molecule.
///
/// # Semantic properties
///
/// - For every atom in the source molecule, `component_of(a) == component_of(b)`
///   holds iff a localized-bond path connects `a` and `b`.
/// - `is_connected()` holds iff `count() <= 1` (the empty and singleton
///   molecules are connected).
/// - All [`ConnectedComponentsAlgorithm`] choices produce equal partitions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConnectedComponents {
    components: GraphComponents,
}

impl ConnectedComponents {
    pub(crate) fn from_graph(graph: &Graph, algorithm: ConnectedComponentsAlgorithm) -> Self {
        Self {
            components: graph.connected_components(algorithm),
        }
    }

    /// Number of connected components (`0` for an empty molecule).
    pub fn count(&self) -> usize {
        self.components.count()
    }

    /// Number of atoms covered by this partition.
    pub fn atom_count(&self) -> usize {
        self.components.node_count()
    }

    /// Whether the localized-bond topology has at most one connected component.
    pub fn is_connected(&self) -> bool {
        self.components.is_connected()
    }

    /// Component index of `atom` in `0..self.count()`, or `None` if `atom` is
    /// out of range.
    pub fn component_of(&self, atom: AtomId) -> Option<usize> {
        self.components.component_of(NodeId::from(atom))
    }

    /// Whether `a` and `b` lie in the same localized-bond component, or `None`
    /// if either atom is out of range.
    pub fn same_component(&self, a: AtomId, b: AtomId) -> Option<bool> {
        self.components
            .same_component(NodeId::from(a), NodeId::from(b))
    }

    /// Sorted atom iterator for component `index`, or `None` if
    /// `index >= self.count()`.
    pub fn component(&self, index: usize) -> Option<impl ExactSizeIterator<Item = AtomId> + '_> {
        self.components
            .component(index)
            .map(|slice| slice.iter().copied().map(AtomId::from))
    }

    /// Sorted atom iterator for the component containing `atom`, or `None` if
    /// `atom` is out of range.
    pub fn members_of(&self, atom: AtomId) -> Option<impl ExactSizeIterator<Item = AtomId> + '_> {
        self.components
            .members_of(NodeId::from(atom))
            .map(|slice| slice.iter().copied().map(AtomId::from))
    }

    /// Iterate over all connected components in canonical order.
    pub fn iter(
        &self,
    ) -> impl ExactSizeIterator<Item = impl ExactSizeIterator<Item = AtomId> + '_> + '_ {
        self.components
            .iter()
            .map(|slice| slice.iter().copied().map(AtomId::from))
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use umol_graph_core::ConnectedComponentsAlgorithm;

    use crate::ir::{AtomId, Molecule};
    use crate::mol_dsl;

    #[rstest]
    #[case::empty(
        mol_dsl!(r#"{:atoms [] :bonds []}"#),
        0,
        0,
        true,
        vec![],
        vec![],
    )]
    #[case::singleton(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        1,
        1,
        true,
        vec![vec![AtomId(0)]],
        vec![(AtomId(0), AtomId(0), Some(true))],
    )]
    #[case::connected_chain(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        1,
        3,
        true,
        vec![vec![AtomId(0), AtomId(1), AtomId(2)]],
        vec![
            (AtomId(0), AtomId(2), Some(true)),
            (AtomId(1), AtomId(2), Some(true)),
            (AtomId(0), AtomId(3), None),
        ],
    )]
    #[case::disconnected_two(
        mol_dsl!(r#"{:atoms ["C" "C" "O" "N"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        2,
        4,
        false,
        vec![vec![AtomId(0), AtomId(1)], vec![AtomId(2), AtomId(3)]],
        vec![
            (AtomId(0), AtomId(1), Some(true)),
            (AtomId(2), AtomId(3), Some(true)),
            (AtomId(0), AtomId(2), Some(false)),
            (AtomId(1), AtomId(3), Some(false)),
            (AtomId(4), AtomId(0), None),
        ],
    )]
    #[case::overlays_do_not_connect(
        mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        2,
        2,
        false,
        vec![vec![AtomId(0)], vec![AtomId(1)]],
        vec![(AtomId(0), AtomId(1), Some(false))],
    )]
    fn test_connected_components(
        #[case] molecule: Molecule,
        #[case] expected_count: usize,
        #[case] expected_atoms: usize,
        #[case] expected_connected: bool,
        #[case] expected_components: Vec<Vec<AtomId>>,
        #[case] pairs: Vec<(AtomId, AtomId, Option<bool>)>,
    ) {
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        assert_eq!(components.count(), expected_count);
        assert_eq!(components.atom_count(), expected_atoms);
        assert_eq!(components.is_connected(), expected_connected);
        let collected: Vec<Vec<AtomId>> = components.iter().map(Iterator::collect).collect();
        assert_eq!(collected, expected_components);
        assert_eq!(components.iter().len(), expected_count);
        assert!(components.component(expected_count).is_none());
        for (idx, expected_members) in expected_components.iter().enumerate() {
            let actual: Vec<AtomId> = components.component(idx).unwrap().collect();
            assert_eq!(actual, *expected_members);
            for &atom in expected_members {
                assert_eq!(components.component_of(atom), Some(idx));
                let members: Vec<AtomId> = components.members_of(atom).unwrap().collect();
                assert_eq!(members, *expected_members);
            }
        }
        for (a, b, expected) in pairs {
            assert_eq!(components.same_component(a, b), expected);
            assert_eq!(components.same_component(b, a), expected);
        }
        assert_eq!(components.component_of(AtomId(expected_atoms as u32)), None);
        assert!(components
            .members_of(AtomId(expected_atoms as u32))
            .is_none());
    }
}
