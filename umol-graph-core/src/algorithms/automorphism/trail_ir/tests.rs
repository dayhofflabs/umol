use std::collections::BTreeMap;

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rstest::rstest;

use super::super::tests::fixtures::{
    nucr_complex_fixtures, permute_colored_graph, representative_fixtures, simple_graphs,
    ColoredGraphCase,
};
use super::super::tests::{
    assert_automorphism_semantics, assert_labels, canonical_colored_adjacency,
};
use super::super::AutomorphismGroupOrder;
use super::components::{find_non_uniform_components, NucWorkspace};
use super::partition::{EdgeColoredView, Partition};
use super::refine::{refine, RefineWorkspace};
use super::search::NUCR_MIN_CELLS;
use super::TrailIrWorkspace;
use crate::graph::Graph;
use crate::id::NodeId;

fn partition_cells_sorted(part: &Partition) -> Vec<Vec<NodeId>> {
    let n = part.lab.len();
    let mut out = Vec::with_capacity(part.num_cells);
    let mut i = 0;
    while i < n {
        let len = part.cell_len[i] as usize;
        let mut cell: Vec<NodeId> = part.lab[i..i + len].iter().map(|&v| NodeId(v)).collect();
        cell.sort_unstable();
        out.push(cell);
        i += len;
    }
    out
}

fn assert_partition_is_edge_color_equitable(
    label: &str,
    graph: &Graph,
    edge_colors: &[u32],
    part: &Partition,
) {
    let n = graph.node_count();
    let mut i = 0;
    while i < n {
        let len = part.cell_len[i] as usize;
        if len > 1 {
            let signature = |v: u32| {
                let mut counts: BTreeMap<(u32, u32), usize> = BTreeMap::new();
                for nb in graph.neighbors(NodeId(v)) {
                    let cs = part.cell_start[nb.node.index()];
                    let wt = edge_colors[nb.edge.index()];
                    *counts.entry((cs, wt)).or_insert(0) += 1;
                }
                counts
            };
            let expected = signature(part.lab[i]);
            for &u in &part.lab[i + 1..i + len] {
                assert_eq!(
                    signature(u),
                    expected,
                    "partition not edge-color-equitable on {label}"
                );
            }
        }
        i += len;
    }
}

#[rstest]
fn test_partition_individualize_and_unwind() {
    let mut part = Partition::default();
    let mut initial = Vec::new();
    part.reset_from_colors(&[2, 0, 2, 1, 0, 2], &mut initial);

    assert_eq!(part.num_cells, 3);
    assert_eq!(initial, vec![0, 2, 3]);
    let root_cells = partition_cells_sorted(&part);
    assert_eq!(
        root_cells,
        vec![
            vec![NodeId(1), NodeId(4)],
            vec![NodeId(3)],
            vec![NodeId(0), NodeId(2), NodeId(5)],
        ]
    );

    let m0 = part.trail_mark();
    part.individualize(3, 5);
    assert_eq!(part.num_cells, 4);
    assert_eq!(part.cell_slice(3), &[5]);
    assert_eq!(part.cell_len[4], 2);

    let m1 = part.trail_mark();
    part.individualize(4, 2);
    assert_eq!(part.num_cells, 5);
    assert_eq!(part.cell_slice(4), &[2]);
    assert_eq!(part.cell_slice(5), &[0]);

    part.unwind(m1);
    assert_eq!(part.num_cells, 4);
    assert_eq!(part.cell_slice(3), &[5]);
    assert_eq!(part.cell_len[4], 2);
    for &u in part.cell_slice(4) {
        assert_eq!(part.cell_start[u as usize], 4);
    }

    part.unwind(m0);
    assert_eq!(part.num_cells, 3);
    assert_eq!(partition_cells_sorted(&part), root_cells);
    for (cell_start, cell) in [(0u32, &[1u32, 4][..]), (2, &[3]), (3, &[0, 2, 5])] {
        for &u in cell {
            assert_eq!(part.cell_start[u as usize], cell_start);
            assert_eq!(part.lab[part.inv_lab[u as usize] as usize], u);
        }
    }
}

#[rstest]
fn test_refine_equitability_and_code_invariance(representative_fixtures: Vec<ColoredGraphCase>) {
    let mut rng = ChaCha8Rng::seed_from_u64(0x2540_0005_0000_0001);
    let mut part = Partition::default();
    let mut ws = RefineWorkspace::default();
    let mut initial = Vec::new();

    for case in representative_fixtures {
        let view = EdgeColoredView::new(&case.graph, &case.edge_colors);
        part.reset_from_colors(&case.node_colors, &mut initial);
        let code = refine(view, &mut part, &initial, &mut ws);
        assert_partition_is_edge_color_equitable(case.name, &case.graph, &case.edge_colors, &part);

        let (pgraph, pnodes, pedges) =
            permute_colored_graph(&case.graph, &case.node_colors, &case.edge_colors, &mut rng);
        let pview = EdgeColoredView::new(&pgraph, &pedges);
        part.reset_from_colors(&pnodes, &mut initial);
        let pcode = refine(pview, &mut part, &initial, &mut ws);
        assert_partition_is_edge_color_equitable(case.name, &pgraph, &pedges, &part);
        assert_eq!(
            pcode, code,
            "refinement code not relabeling-invariant on {}",
            case.name
        );
    }

    let mut checked = 0usize;
    for (idx, graph) in simple_graphs().enumerate() {
        if graph.node_count() > 6 {
            continue;
        }
        let edge_colors: Vec<u32> = (0..graph.edge_count())
            .map(|e| ((idx + e) % 3) as u32)
            .collect();
        let node_colors: Vec<u32> = (0..graph.node_count())
            .map(|v| ((idx + v) % 2) as u32)
            .collect();
        let view = EdgeColoredView::new(&graph, &edge_colors);
        part.reset_from_colors(&node_colors, &mut initial);
        let code = refine(view, &mut part, &initial, &mut ws);
        assert_partition_is_edge_color_equitable("simple_g6", &graph, &edge_colors, &part);

        let (pgraph, pnodes, pedges) =
            permute_colored_graph(&graph, &node_colors, &edge_colors, &mut rng);
        let pview = EdgeColoredView::new(&pgraph, &pedges);
        part.reset_from_colors(&pnodes, &mut initial);
        let pcode = refine(pview, &mut part, &initial, &mut ws);
        assert_eq!(pcode, code);
        checked += 1;
    }
    assert_eq!(checked, 1 + 2 + 4 + 11 + 34 + 156);
}

#[rstest]
fn test_find_non_uniform_components_root(nucr_complex_fixtures: Vec<ColoredGraphCase>) {
    let mut part = Partition::default();
    let mut refine_ws = RefineWorkspace::default();
    let mut nuc_ws = NucWorkspace::default();
    let mut initial = Vec::new();

    for case in nucr_complex_fixtures {
        if case.name != "nucr_deep_two_half_scaffold" {
            let view = EdgeColoredView::new(&case.graph, &case.edge_colors);
            part.reset_from_colors(&case.node_colors, &mut initial);
            let _ = refine(view, &mut part, &initial, &mut refine_ws);
            assert!(
                find_non_uniform_components(
                    view,
                    &part,
                    &mut refine_ws,
                    &mut nuc_ws,
                    NUCR_MIN_CELLS
                ),
                "NUCR must activate at root on {}",
                case.name
            );
        }
    }
}

#[rstest]
#[case::max_edge_color_square(
    Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 0]]),
    vec![0, 0, 0, 0],
    vec![u32::MAX, 0, u32::MAX, 0],
    AutomorphismGroupOrder::Exact(4),
    1
)]
#[case::three_extreme_edge_colors_path(
    Graph::new(4, &[[0, 1], [1, 2], [2, 3]]),
    vec![0, 0, 0, 0],
    vec![0, u32::MAX - 1, u32::MAX],
    AutomorphismGroupOrder::Exact(1),
    4
)]
#[case::u32_max_k4_matching(
    Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 0], [0, 2], [1, 3]]),
    vec![0, 0, 0, 0],
    vec![u32::MAX, u32::MAX, u32::MAX, u32::MAX, u32::MAX - 1, u32::MAX - 1],
    AutomorphismGroupOrder::Exact(8),
    1
)]
fn test_trail_ir_workspace_solve_full_u32_edge_colors(
    #[case] graph: Graph,
    #[case] node_colors: Vec<u32>,
    #[case] edge_colors: Vec<u32>,
    #[case] expected_order: AutomorphismGroupOrder,
    #[case] expected_orbits: usize,
) {
    let mut workspace = TrailIrWorkspace::default();
    let canon = workspace.solve(&graph, &node_colors, &edge_colors, true);
    assert_eq!(canon.0.group_order(), expected_order);
    assert_eq!(canon.0.orbit_count(), expected_orbits);
    assert_labels(&graph, &canon.1);
    assert_automorphism_semantics(&graph, &node_colors, &edge_colors, &canon.0);

    let auto = workspace.solve(&graph, &node_colors, &edge_colors, false);
    assert_eq!(auto.0.group_order(), expected_order);
    assert_eq!(auto.0.orbit_count(), expected_orbits);
    assert!(auto.1.is_empty());
    assert_automorphism_semantics(&graph, &node_colors, &edge_colors, &auto.0);

    let key = canonical_colored_adjacency(&graph, &node_colors, &edge_colors, &canon.1);
    let mut rng = ChaCha8Rng::seed_from_u64(0x2540_000b_0000_0001);
    for _ in 0..6 {
        let (pgraph, pnodes, pedges) =
            permute_colored_graph(&graph, &node_colors, &edge_colors, &mut rng);
        let pcanon = workspace.solve(&pgraph, &pnodes, &pedges, true);
        assert_eq!(
            canonical_colored_adjacency(&pgraph, &pnodes, &pedges, &pcanon.1),
            key
        );
    }
}
