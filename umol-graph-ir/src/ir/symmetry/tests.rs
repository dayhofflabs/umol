//! Unit tests for the partitions and the search.

use std::ops::ControlFlow;

use rstest::rstest;
use strum::VariantArray;
use umol_chem::element::Element;

use super::*;
use crate::ir::{
    AromaticSystemForm, AtomForm, AtomId, BondForm, ElectronCountsForm, EntitySpan, Molecule,
    MoleculeEntries, ReactionSpan, ReactionSpanEntries,
};

fn direct_graph_adapter(source: &Graph) -> AutomorphismAdapter {
    AutomorphismAdapter {
        graph: source.clone(),
        node_colors: vec![0; source.node_count()],
        edge_colors: vec![0; source.edge_count()],
    }
}

#[rstest]
#[case::empty(
    4,
    Vec::new(),
    vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)],
)]
#[case::one_generator(
    4,
    vec![vec![NodeId(1), NodeId(0), NodeId(2), NodeId(3)]],
    vec![NodeId(0), NodeId(0), NodeId(2), NodeId(3)],
)]
#[case::generated_subgroup(
    4,
    vec![
        vec![NodeId(1), NodeId(0), NodeId(2), NodeId(3)],
        vec![NodeId(0), NodeId(2), NodeId(1), NodeId(3)],
    ],
    vec![NodeId(0), NodeId(0), NodeId(0), NodeId(3)],
)]
fn test_orbits_from_generators(
    #[case] node_count: usize,
    #[case] generators: Vec<Vec<NodeId>>,
    #[case] expected: Vec<NodeId>,
) {
    assert_eq!(orbits_from_generators(node_count, &generators), expected);
}

#[rstest]
#[case::ordered_classes(
        vec![2_u32, 0, 2, 1, 0],
        OrderedPartition {
            cells: vec![
                vec![NodeId(1), NodeId(4)],
                vec![NodeId(3)],
                vec![NodeId(0), NodeId(2)],
            ],
        },
    )]
fn test_ordered_partition_from_descriptors(
    #[case] descriptors: Vec<u32>,
    #[case] expected: OrderedPartition,
) {
    assert_eq!(OrderedPartition::from_descriptors(&descriptors), expected,);
}

#[rstest]
#[case::empty(
    OrderedPartition { cells: Vec::new() },
    Graph::new(0, &[]),
    Vec::new(),
    OrderedPartition { cells: Vec::new() },
)]
#[case::discrete(
    OrderedPartition {
        cells: vec![vec![NodeId(0)], vec![NodeId(1)], vec![NodeId(2)]],
    },
    Graph::new(3, &[[0, 1], [1, 2]]),
    vec![0, 0],
    OrderedPartition {
        cells: vec![vec![NodeId(0)], vec![NodeId(1)], vec![NodeId(2)]],
    },
)]
#[case::unsplit(
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)]],
    },
    Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 0]]),
    vec![0, 0, 0, 0],
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)]],
    },
)]
#[case::edge_color_square(
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)]],
    },
    Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 0]]),
    vec![1, 0, 0, 0],
    OrderedPartition {
        cells: vec![
            vec![NodeId(2), NodeId(3)],
            vec![NodeId(0), NodeId(1)],
        ],
    },
)]
#[case::edge_color_cascade(
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4), NodeId(5)]],
    },
    Graph::new(6, &[[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0]]),
    vec![1, 0, 0, 0, 0, 0],
    OrderedPartition {
        cells: vec![
            vec![NodeId(3), NodeId(4)],
            vec![NodeId(2), NodeId(5)],
            vec![NodeId(0), NodeId(1)],
        ],
    },
)]
#[case::edge_color_multiplicity(
    OrderedPartition {
        cells: vec![
            vec![NodeId(0), NodeId(1)],
            vec![NodeId(2), NodeId(3), NodeId(4)],
        ],
    },
    Graph::new(5, &[[0, 2], [0, 3], [0, 4], [1, 2], [1, 3], [1, 4]]),
    vec![0, 0, 1, 0, 1, 1],
    OrderedPartition {
        cells: vec![
            vec![NodeId(0)],
            vec![NodeId(1)],
            vec![NodeId(2)],
            vec![NodeId(3)],
            vec![NodeId(4)],
        ],
    },
)]
#[case::multiply_split(
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4)]],
    },
    Graph::new(5, &[[0, 1], [1, 2], [2, 3], [3, 4]]),
    vec![0, 0, 0, 0],
    OrderedPartition {
        cells: vec![
            vec![NodeId(2)],
            vec![NodeId(1), NodeId(3)],
            vec![NodeId(0), NodeId(4)],
        ],
    },
)]
#[case::disconnected(
    OrderedPartition {
        cells: vec![vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4)]],
    },
    Graph::new(5, &[[0, 1], [2, 3]]),
    vec![0, 0],
    OrderedPartition {
        cells: vec![
            vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)],
            vec![NodeId(4)],
        ],
    },
)]
#[case::individualized(
    OrderedPartition {
        cells: vec![
            vec![NodeId(2)],
            vec![NodeId(0), NodeId(1), NodeId(3)],
        ],
    },
    Graph::new(4, &[[0, 1], [0, 2], [0, 3]]),
    vec![0, 0, 0],
    OrderedPartition {
        cells: vec![
            vec![NodeId(2)],
            vec![NodeId(0)],
            vec![NodeId(1), NodeId(3)],
        ],
    },
)]
fn test_ordered_partition_refine(
    #[case] partition: OrderedPartition,
    #[case] graph: Graph,
    #[case] edge_colors: Vec<u32>,
    #[case] expected: OrderedPartition,
) {
    assert_eq!(partition.clone().refine(&graph, &edge_colors), expected);
    assert_eq!(
        partition
            .clone()
            .refine_by_active_cells(&graph, &edge_colors),
        expected,
    );
    assert_eq!(
        partition.refine_by_all_cells(&graph, &edge_colors),
        expected,
    );
}

#[rstest]
#[case::naphthalene(
    10,
    &[
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (5, 6), (6, 7), (7, 8), (8, 9), (9, 4),
    ],
    vec![0; 11],
)]
#[case::naphthalene_kekule(
    10,
    &[
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (5, 6), (6, 7), (7, 8), (8, 9), (9, 4),
    ],
    vec![2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 1],
)]
#[case::disconnected_rings(
    12,
    &[
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (6, 7), (7, 8), (8, 9), (9, 10), (10, 11), (11, 6),
    ],
    vec![0; 12],
)]
#[case::long_path(
    77,
    &(0_u32..76)
        .map(|first| (first, first + 1))
        .collect::<Vec<_>>(),
    vec![0; 76],
)]
#[case::long_colored_path(
    77,
    &(0_u32..76)
        .map(|first| (first, first + 1))
        .collect::<Vec<_>>(),
    (0_u32..76).map(|index| (index * 3 + 1) % 5).collect(),
)]
fn test_ordered_partition_refine_active_cell_equivalence(
    #[case] atom_count: usize,
    #[case] edges: &[(u32, u32)],
    #[case] edge_colors: Vec<u32>,
) {
    let graph = Graph::new(
        atom_count,
        &edges
            .iter()
            .map(|&(first, second)| [first, second])
            .collect::<Vec<_>>(),
    );
    let partition = OrderedPartition::from_descriptors(&vec![0_u32; atom_count]);

    assert_eq!(
        partition.clone().refine(&graph, &edge_colors),
        partition.clone().refine_by_all_cells(&graph, &edge_colors),
    );
    assert_eq!(
        partition
            .clone()
            .refine_by_active_cells(&graph, &edge_colors),
        partition.refine_by_all_cells(&graph, &edge_colors),
    );
}

#[rstest]
#[case::first_cell(
        OrderedPartition {
            cells: vec![vec![NodeId(0), NodeId(3)], vec![NodeId(1), NodeId(2)]],
        },
        0,
        NodeId(3),
        OrderedPartition {
            cells: vec![
                vec![NodeId(3)],
                vec![NodeId(0)],
                vec![NodeId(1), NodeId(2)],
            ],
        },
    )]
fn test_ordered_partition_individualize(
    #[case] partition: OrderedPartition,
    #[case] cell_index: usize,
    #[case] node: NodeId,
    #[case] expected: OrderedPartition,
) {
    assert_eq!(partition.individualize(cell_index, node), expected);
}

#[rstest]
#[case::singleton(
    1,
    CanonicalSearchStats {
        initial_residual_cell_sizes: vec![],
        refinement_calls: 1,
        branch_order_calls: 0,
        backend_calls: 0,
        visited_leaves: 1,
        leaf_comparisons: 0,
        orbit_pruned_branches: 0,
    },
)]
#[case::orbit_pruned(
    2,
    CanonicalSearchStats {
        initial_residual_cell_sizes: vec![2],
        refinement_calls: 2,
        branch_order_calls: 1,
        backend_calls: 1,
        visited_leaves: 1,
        leaf_comparisons: 0,
        orbit_pruned_branches: 1,
    },
)]
fn test_canonical_search_stats(#[case] node_count: usize, #[case] expected: CanonicalSearchStats) {
    let source = Graph::new(node_count, &[]);
    let adapter = direct_graph_adapter(&source);
    let leaf_candidate = |order: &[NodeId]| CanonicalCandidate {
        key: order.to_vec(),
        entity_order: order.to_vec(),
    };
    for &algorithm in AutomorphismAlgorithm::VARIANTS {
        let actual = canonical_search(&adapter, adapter.node_colors(), algorithm, &leaf_candidate);

        assert_eq!(actual.stats, expected);
    }
}

#[rstest]
#[case::empty(vec![], vec![], vec![vec![]])]
#[case::discrete(vec![0, 1, 2], vec![0, 1, 2], vec![vec![0, 1, 2]])]
#[case::unpruned(
    vec![0, 0, 0],
    vec![0, 0, 0],
    vec![vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2], vec![1, 2, 0], vec![2, 0, 1], vec![2, 1, 0]],
)]
#[case::incompatible(vec![0, 0, 0], vec![0, 1, 2], vec![])]
fn test_visit_remapping_candidates(
    #[case] source_colors: Vec<u32>,
    #[case] target_colors: Vec<u32>,
    #[case] expected: Vec<Vec<u32>>,
) {
    let adapter = AutomorphismAdapter {
        graph: Graph::new(source_colors.len(), &[]),
        node_colors: vec![0; source_colors.len()],
        edge_colors: Vec::new(),
    };
    for &algorithm in AutomorphismAlgorithm::VARIANTS {
        let mut actual = Vec::new();
        let flow: ControlFlow<()> = visit_remapping_candidates(
            &adapter,
            OrderedPartition::from_descriptors(&source_colors),
            &adapter,
            OrderedPartition::from_descriptors(&target_colors),
            algorithm,
            &mut |images: &[NodeId]| {
                actual.push(images.iter().map(|node| node.0).collect::<Vec<_>>());
                ControlFlow::Continue(())
            },
            true,
            &|generators| generators.clear(),
        );
        actual.sort();

        assert_eq!(flow, ControlFlow::Continue(()));
        assert_eq!(actual, expected);
    }
}

#[rstest]
#[case::first(vec![NodeId(0), NodeId(1), NodeId(2)])]
#[case::later(vec![NodeId(1), NodeId(0), NodeId(2)])]
fn test_visit_remapping_candidates_termination(#[case] accepted: Vec<NodeId>) {
    let adapter = AutomorphismAdapter {
        graph: Graph::new(3, &[]),
        node_colors: vec![0; 3],
        edge_colors: Vec::new(),
    };
    for &algorithm in AutomorphismAlgorithm::VARIANTS {
        let partition = OrderedPartition {
            cells: vec![vec![NodeId(0), NodeId(1), NodeId(2)]],
        };
        let mut found = false;
        let mut calls_after_break = 0;
        let flow = visit_remapping_candidates(
            &adapter,
            partition.clone(),
            &adapter,
            partition,
            algorithm,
            &mut |images: &[NodeId]| {
                if found {
                    calls_after_break += 1;
                }
                if images == accepted {
                    found = true;
                    ControlFlow::Break(images.to_vec())
                } else {
                    ControlFlow::Continue(())
                }
            },
            true,
            &|generators| generators.clear(),
        );

        assert_eq!(flow, ControlFlow::Break(accepted.clone()));
        assert_eq!((found, calls_after_break), (true, 0));
    }
}

#[rstest]
#[case::empty(Vec::new(), 2, vec![0, 1], vec![0, 1], 2)]
#[case::distinct(
    vec![(20, 0), (10, 1), (30, 2)],
    0,
    vec![0, 0, 0],
    vec![1, 0, 2],
    3
)]
#[case::equal(
    vec![(20, 0), (10, 1), (20, 2)],
    0,
    vec![0, 0, 0],
    vec![1, 0, 1],
    2
)]
#[case::first_above_zero(
    vec![(20, 2), (10, 3), (20, 4)],
    2,
    vec![0, 1, 0, 0, 0],
    vec![0, 1, 3, 2, 3],
    4
)]
fn test_rank_colors(
    #[case] colors: Vec<(i32, usize)>,
    #[case] first: u32,
    #[case] mut ranks: Vec<u32>,
    #[case] expected_ranks: Vec<u32>,
    #[case] expected_next: u32,
) {
    assert_eq!(rank_colors(colors, first, &mut ranks), expected_next);
    assert_eq!(ranks, expected_ranks);
}

#[rstest]
#[case::trivial_empty(
    DescriptionLevel::Topology,
    IncidenceLevel::Topology,
    3,
    Vec::new(),
    Vec::new(),
    true
)]
#[case::drops_identity(
    DescriptionLevel::Structure,
    IncidenceLevel::Full,
    3,
    vec![
        vec![NodeId(0), NodeId(1), NodeId(2)],
        vec![NodeId(1), NodeId(0), NodeId(2)],
    ],
    vec![vec![NodeId(1), NodeId(0), NodeId(2)]],
    false,
)]
fn test_automorphism_generators_from_raw(
    #[case] level: DescriptionLevel,
    #[case] domain: IncidenceLevel,
    #[case] node_count: usize,
    #[case] raw: Vec<Vec<NodeId>>,
    #[case] expected_raw: Vec<Vec<NodeId>>,
    #[case] expected_trivial: bool,
) {
    let generators = AutomorphismGenerators::from_raw(level, domain, node_count, raw);
    assert_eq!(generators.level(), level);
    assert_eq!(generators.domain(), domain);
    assert_eq!(generators.node_count(), node_count);
    assert_eq!(generators.is_trivial(), expected_trivial);
    assert_eq!(generators.as_raw(), expected_raw.as_slice());
}

#[rstest]
#[case::identity_projection_dropped(
    AutomorphismGenerators::from_raw(
        DescriptionLevel::Structure,
        IncidenceLevel::Full,
        4,
        vec![vec![NodeId(0), NodeId(1), NodeId(3), NodeId(2)]],
    ),
    IncidenceLevel::Topology,
    2,
    Vec::new(),
)]
#[case::nontrivial_prefix_retained(
    AutomorphismGenerators::from_raw(
        DescriptionLevel::Full,
        IncidenceLevel::Full,
        4,
        vec![vec![NodeId(1), NodeId(0), NodeId(2), NodeId(3)]],
    ),
    IncidenceLevel::Constitution,
    3,
    vec![vec![NodeId(1), NodeId(0), NodeId(2)]],
)]
fn test_automorphism_generators_project_prefix(
    #[case] generators: AutomorphismGenerators,
    #[case] target_domain: IncidenceLevel,
    #[case] prefix_len: usize,
    #[case] expected_raw: Vec<Vec<NodeId>>,
) {
    let projected = generators.project_prefix(target_domain, prefix_len);
    assert_eq!(projected.level(), generators.level());
    assert_eq!(projected.domain(), target_domain);
    assert_eq!(projected.node_count(), prefix_len);
    assert_eq!(projected.as_raw(), expected_raw.as_slice());
}

#[rstest]
fn test_automorphism_generators_project_incidence() {
    let lhs = Molecule::from_entries(MoleculeEntries {
        atoms: vec![AtomForm::from_element(Element::C); 3],
        bonds: vec![
            (AtomId(0), AtomId(1), BondForm::from_order(1)),
            (AtomId(1), AtomId(2), BondForm::from_order(1)),
            (AtomId(2), AtomId(0), BondForm::from_order(1)),
        ],
        aromatic: vec![(
            vec![AtomId(0), AtomId(1), AtomId(2)],
            AromaticSystemForm::new(ElectronCountsForm::Lit(vec![1, 1, 1])),
        )],
        ..Default::default()
    });
    let span = ReactionSpan::from_entries(ReactionSpanEntries {
        atoms: vec![
            EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            EntitySpan::Unchanged(AtomForm::from_element(Element::C)),
            EntitySpan::Added(AtomForm::from_element(Element::O)),
        ],
        bonds: vec![
            (
                AtomId(0),
                AtomId(1),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
            (
                AtomId(1),
                AtomId(2),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
            (
                AtomId(2),
                AtomId(0),
                EntitySpan::Unchanged(BondForm::from_order(1)),
            ),
        ],
        aromatic: vec![(
            vec![AtomId(0), AtomId(1), AtomId(2)],
            EntitySpan::Unchanged(AromaticSystemForm::new(ElectronCountsForm::Lit(vec![
                1, 1, 1,
            ]))),
        )],
        ..Default::default()
    });
    for &algorithm in AutomorphismAlgorithm::VARIANTS {
        let (span_incidence, span_gens) = span
            .proper_generators(algorithm)
            .expect("valid span yields generators");
        let lhs_incidence = lhs.incidence_graph(IncidenceLevel::Constitution);

        let projected = span_gens.project_incidence(
            &span_incidence,
            &lhs_incidence,
            IncidenceLevel::Constitution,
        );
        assert_eq!(projected.level(), DescriptionLevel::Full);
        assert_eq!(projected.domain(), IncidenceLevel::Constitution);
        assert_eq!(projected.node_count(), lhs_incidence.node_count());
        assert!(!projected.is_trivial());
        assert!(projected
            .to_query_symmetry(lhs_incidence.raw_graph())
            .is_some());
        assert!(!projected
            .to_target_symmetry(lhs_incidence.raw_graph())
            .is_trivial());
    }
}

#[rstest]
fn test_automorphism_generators_to_symmetry() {
    let graph = Graph::new(2, &[[0, 1]]);
    let trivial =
        AutomorphismGenerators::trivial(DescriptionLevel::Topology, IncidenceLevel::Topology, 2);
    assert!(trivial.to_query_symmetry(&graph).is_none());
    assert!(trivial.to_target_symmetry(&graph).is_trivial());

    let nontrivial = AutomorphismGenerators::from_raw(
        DescriptionLevel::Topology,
        IncidenceLevel::Topology,
        2,
        vec![vec![NodeId(1), NodeId(0)]],
    );
    assert!(nontrivial.to_query_symmetry(&graph).is_some());
    assert!(!nontrivial.to_target_symmetry(&graph).is_trivial());
}
