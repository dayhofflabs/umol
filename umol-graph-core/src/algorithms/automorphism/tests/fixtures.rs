use rand::seq::SliceRandom;
use rand::Rng;
use rstest::fixture;
use serde::Deserialize;

use crate::graph::Graph;
use crate::id::NodeId;

const SIMPLE_GRAPHS_GRAPH6: &str = include_str!("../../../../tests/data/simple-through-8.g6");
const FULLERENE_C60_TOML: &str =
    include_str!("../../../../tests/matching/data/fullerene_c60_planar.toml");

#[derive(Deserialize)]
struct GraphFixture {
    node_count: usize,
    edges: Vec<[u32; 2]>,
}

pub(in super::super) struct ColoredGraphCase {
    pub(in super::super) name: &'static str,
    pub(in super::super) graph: Graph,
    pub(in super::super) node_colors: Vec<u32>,
    pub(in super::super) edge_colors: Vec<u32>,
}

fn parse_graph6(source: &str) -> Graph {
    let bytes = source.as_bytes();
    let node_count = (bytes[0] - 63) as usize;
    let mut edges = Vec::new();
    let mut bit = 0usize;
    for second in 1..node_count {
        for first in 0..second {
            let value = bytes[1 + bit / 6] - 63;
            if value & (1u8 << (5 - bit % 6)) != 0 {
                edges.push([first as u32, second as u32]);
            }
            bit += 1;
        }
    }
    Graph::new(node_count, &edges)
}

pub(in super::super) fn simple_graphs() -> impl Iterator<Item = Graph> {
    SIMPLE_GRAPHS_GRAPH6.lines().map(parse_graph6)
}

pub(super) fn simple_colored_graphs() -> impl Iterator<Item = ColoredGraphCase> {
    simple_graphs().enumerate().map(|(idx, graph)| {
        let edge_mod = (idx % 3) + 2;
        let node_mod = (idx % 2) + 1;
        let edge_colors: Vec<u32> = (0..graph.edge_count())
            .map(|e| ((idx + e) % edge_mod) as u32)
            .collect();
        let node_colors: Vec<u32> = (0..graph.node_count())
            .map(|v| ((idx + v) % node_mod) as u32)
            .collect();
        ColoredGraphCase {
            name: "simple_g6",
            graph,
            node_colors,
            edge_colors,
        }
    })
}

pub(in super::super) fn permute_colored_graph(
    graph: &Graph,
    node_colors: &[u32],
    edge_colors: &[u32],
    rng: &mut impl Rng,
) -> (Graph, Vec<u32>, Vec<u32>) {
    let n = graph.node_count();
    let mut old_to_new: Vec<u32> = (0..n as u32).collect();
    old_to_new.shuffle(rng);

    let mut new_node_colors = vec![0u32; n];
    for old in 0..n {
        new_node_colors[old_to_new[old] as usize] = node_colors[old];
    }

    let mut raw_edges: Vec<([u32; 2], u32)> = graph
        .edge_ids()
        .map(|edge| {
            let [a, b] = graph.edge_endpoints(edge);
            (
                [old_to_new[a.index()], old_to_new[b.index()]],
                edge_colors[edge.index()],
            )
        })
        .collect();
    raw_edges.shuffle(rng);

    let edges: Vec<[u32; 2]> = raw_edges.iter().map(|&(pair, _)| pair).collect();
    let new_edge_colors: Vec<u32> = raw_edges.iter().map(|&(_, color)| color).collect();
    (Graph::new(n, &edges), new_node_colors, new_edge_colors)
}

fn edge_in_five_cycle(graph: &Graph, u: NodeId, v: NodeId) -> bool {
    for nu in graph.neighbors(u) {
        if nu.node == v {
            continue;
        }
        for nv in graph.neighbors(v) {
            if nv.node == u || nv.node == nu.node {
                continue;
            }
            for mid in graph.neighbors(nu.node) {
                if mid.node != u
                    && mid.node != v
                    && mid.node != nv.node
                    && graph.find_edge(mid.node, nv.node).is_some()
                {
                    return true;
                }
            }
        }
    }
    false
}

#[fixture]
pub(in super::super) fn representative_fixtures() -> Vec<ColoredGraphCase> {
    let mut cases = vec![
        ColoredGraphCase {
            name: "empty",
            graph: Graph::default(),
            node_colors: vec![],
            edge_colors: vec![],
        },
        ColoredGraphCase {
            name: "singleton",
            graph: Graph::new(1, &[]),
            node_colors: vec![0],
            edge_colors: vec![],
        },
        ColoredGraphCase {
            name: "propane_uniform",
            graph: Graph::new(
                11,
                &[
                    [0, 8],
                    [1, 8],
                    [2, 8],
                    [3, 9],
                    [4, 9],
                    [5, 9],
                    [6, 10],
                    [7, 10],
                    [8, 10],
                    [9, 10],
                ],
            ),
            node_colors: vec![0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1],
            edge_colors: vec![0; 10],
        },
        ColoredGraphCase {
            name: "ethane_radicals",
            graph: Graph::new(8, &[[6, 7]]),
            node_colors: vec![0, 0, 0, 0, 0, 0, 1, 1],
            edge_colors: vec![0],
        },
        ColoredGraphCase {
            name: "naphthalene_kekule",
            graph: Graph::new(
                10,
                &[
                    [0, 1],
                    [1, 2],
                    [2, 3],
                    [3, 4],
                    [4, 5],
                    [5, 0],
                    [5, 6],
                    [6, 7],
                    [7, 8],
                    [8, 9],
                    [9, 4],
                ],
            ),
            node_colors: vec![0; 10],
            edge_colors: vec![1, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0],
        },
        ColoredGraphCase {
            name: "disconnected_rings_kekule",
            graph: Graph::new(
                12,
                &[
                    [0, 1],
                    [1, 2],
                    [2, 3],
                    [3, 4],
                    [4, 5],
                    [5, 0],
                    [6, 7],
                    [7, 8],
                    [8, 9],
                    [9, 10],
                    [10, 11],
                    [11, 6],
                ],
            ),
            node_colors: vec![0; 12],
            edge_colors: vec![1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0],
        },
        ColoredGraphCase {
            name: "cubane_2color",
            graph: Graph::new(
                8,
                &[
                    [0, 1],
                    [1, 2],
                    [2, 3],
                    [3, 0],
                    [4, 5],
                    [5, 6],
                    [6, 7],
                    [7, 4],
                    [0, 4],
                    [1, 5],
                    [2, 6],
                    [3, 7],
                ],
            ),
            node_colors: vec![0; 8],
            edge_colors: vec![0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1],
        },
        ColoredGraphCase {
            name: "adamantane_2color",
            graph: Graph::new(
                10,
                &[
                    [0, 1],
                    [0, 2],
                    [0, 3],
                    [1, 4],
                    [1, 5],
                    [2, 4],
                    [2, 6],
                    [3, 5],
                    [3, 6],
                    [4, 7],
                    [5, 8],
                    [6, 9],
                    [7, 8],
                    [7, 9],
                    [8, 9],
                ],
            ),
            node_colors: vec![0, 1, 1, 1, 0, 0, 0, 1, 1, 1],
            edge_colors: vec![0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1],
        },
        ColoredGraphCase {
            name: "petersen_2color",
            graph: Graph::new(
                10,
                &[
                    [0, 1],
                    [1, 2],
                    [2, 3],
                    [3, 4],
                    [4, 0],
                    [5, 7],
                    [7, 9],
                    [9, 6],
                    [6, 8],
                    [8, 5],
                    [0, 5],
                    [1, 6],
                    [2, 7],
                    [3, 8],
                    [4, 9],
                ],
            ),
            node_colors: vec![0; 10],
            edge_colors: vec![0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1],
        },
        ColoredGraphCase {
            name: "dodecahedron_2color",
            graph: Graph::new(
                20,
                &[
                    [0, 1],
                    [1, 2],
                    [2, 3],
                    [3, 4],
                    [4, 0],
                    [0, 5],
                    [1, 6],
                    [2, 7],
                    [3, 8],
                    [4, 9],
                    [5, 10],
                    [5, 14],
                    [6, 10],
                    [6, 11],
                    [7, 11],
                    [7, 12],
                    [8, 12],
                    [8, 13],
                    [9, 13],
                    [9, 14],
                    [10, 15],
                    [11, 16],
                    [12, 17],
                    [13, 18],
                    [14, 19],
                    [15, 16],
                    [16, 17],
                    [17, 18],
                    [18, 19],
                    [19, 15],
                ],
            ),
            node_colors: vec![0; 20],
            edge_colors: (0..30)
                .map(|i| u32::from((5..10).contains(&i) || (20..25).contains(&i)))
                .collect(),
        },
    ];

    // Porphyrin core (24 atoms, 28 bonds, 3 bond colors).
    let mut por_edges = Vec::new();
    let mut por_edge_colors = Vec::new();
    let mut por_node_colors = vec![0u32; 24];
    for q in 0..4u32 {
        let base = q * 6;
        por_node_colors[base as usize] = 1;
        por_edges.push([base, base + 1]);
        por_edge_colors.push(2);
        por_edges.push([base + 1, base + 2]);
        por_edge_colors.push(0);
        por_edges.push([base + 2, base + 3]);
        por_edge_colors.push(1);
        por_edges.push([base + 3, base + 4]);
        por_edge_colors.push(0);
        por_edges.push([base + 4, base]);
        por_edge_colors.push(2);
        por_edges.push([base + 4, base + 5]);
        por_edge_colors.push(1);
        por_edges.push([base + 5, ((q + 1) % 4) * 6 + 1]);
        por_edge_colors.push(0);
    }
    cases.push(ColoredGraphCase {
        name: "porphyrin_core_3color",
        graph: Graph::new(24, &por_edges),
        node_colors: por_node_colors,
        edge_colors: por_edge_colors,
    });

    // Fullerene C60 Kekulé and 3-color variants.
    let fixture: GraphFixture =
        toml::from_str(FULLERENE_C60_TOML).expect("C60 fixture is valid TOML");
    let c60 = Graph::new(fixture.node_count, &fixture.edges);
    let c60_kekule_colors: Vec<u32> = c60
        .edge_ids()
        .map(|edge| {
            let [u, v] = c60.edge_endpoints(edge);
            u32::from(!edge_in_five_cycle(&c60, u, v))
        })
        .collect();
    let c60_3colors: Vec<u32> = (0..c60.edge_count()).map(|i| (i % 3) as u32).collect();
    cases.push(ColoredGraphCase {
        name: "c60_kekule",
        graph: c60.clone(),
        node_colors: vec![0; 60],
        edge_colors: c60_kekule_colors,
    });
    cases.push(ColoredGraphCase {
        name: "c60_3color",
        graph: c60,
        node_colors: vec![0; 60],
        edge_colors: c60_3colors,
    });

    // 8x8 grid with axis-colored and 3-colored edges.
    let mut grid_edges = Vec::new();
    let mut grid_axis_colors = Vec::new();
    for r in 0..8u32 {
        for c in 0..8u32 {
            let u = r * 8 + c;
            if c + 1 < 8 {
                grid_edges.push([u, u + 1]);
                grid_axis_colors.push(0);
            }
            if r + 1 < 8 {
                grid_edges.push([u, u + 8]);
                grid_axis_colors.push(1);
            }
        }
    }
    let grid = Graph::new(64, &grid_edges);
    let grid_3colors: Vec<u32> = (0..grid.edge_count()).map(|i| (i % 3) as u32).collect();
    cases.push(ColoredGraphCase {
        name: "grid_8x8_axes",
        graph: grid.clone(),
        node_colors: vec![0; 64],
        edge_colors: grid_axis_colors,
    });
    cases.push(ColoredGraphCase {
        name: "grid_8x8_3color",
        graph: grid,
        node_colors: vec![0; 64],
        edge_colors: grid_3colors,
    });

    // K10 with a 10-cycle distinguished in color 1.
    let mut k10_edges = Vec::new();
    let mut k10_colors = Vec::new();
    for u in 0..10u32 {
        for v in u + 1..10u32 {
            k10_edges.push([u, v]);
            let on_cycle = v == u + 1 || (u == 0 && v == 9);
            k10_colors.push(u32::from(on_cycle));
        }
    }
    cases.push(ColoredGraphCase {
        name: "k10_2factor",
        graph: Graph::new(10, &k10_edges),
        node_colors: vec![0; 10],
        edge_colors: k10_colors,
    });

    // Neopentane C(CH3)4 (false twins, |G| = 31,104).
    let mut neo_edges: Vec<[u32; 2]> = vec![[0, 1], [0, 2], [0, 3], [0, 4]];
    for methyl in 0..4u32 {
        let c = 1 + methyl;
        for h in 0..3u32 {
            neo_edges.push([c, 5 + methyl * 3 + h]);
        }
    }
    let mut neo_colors = vec![0u32; 5];
    neo_colors.resize(17, 1);
    cases.push(ColoredGraphCase {
        name: "neopentane",
        graph: Graph::new(17, &neo_edges),
        node_colors: neo_colors,
        edge_colors: vec![0; 16],
    });

    // Monochromatic true-twin K4 joined to hub + 3 isolated vertices (|G| = 144).
    let mut twin_edges: Vec<[u32; 2]> = vec![[0, 1], [0, 2], [0, 3], [0, 4]];
    for i in 1..=4u32 {
        for j in i + 1..=4u32 {
            twin_edges.push([i, j]);
        }
    }
    cases.push(ColoredGraphCase {
        name: "hub_k4_plus_isolated",
        graph: Graph::new(8, &twin_edges),
        node_colors: vec![0, 1, 1, 1, 1, 2, 2, 2],
        edge_colors: vec![0, 0, 0, 0, 1, 1, 1, 1, 1, 1],
    });

    // Non-monochromatic K4 (must not collapse as a monochromatic true-twin clique).
    cases.push(ColoredGraphCase {
        name: "two_color_k4",
        graph: Graph::new(4, &[[0, 1], [1, 2], [2, 3], [3, 0], [0, 2], [1, 3]]),
        node_colors: vec![0; 4],
        edge_colors: vec![0, 0, 0, 0, 1, 1],
    });

    cases
}

#[fixture]
pub(in super::super) fn nucr_complex_fixtures() -> Vec<ColoredGraphCase> {
    // 1) Nine disjoint alternating 4-cycles with distinct vertex colors (nnt = 9 >= NUCR_MIN_CELLS).
    let mut ring_edges = Vec::new();
    let mut ring_edge_colors = Vec::new();
    let mut ring_node_colors = Vec::new();
    for comp in 0..9u32 {
        let base = comp * 4;
        ring_node_colors.extend([comp; 4]);
        ring_edges.push([base, base + 1]);
        ring_edge_colors.push(1);
        ring_edges.push([base + 1, base + 2]);
        ring_edge_colors.push(0);
        ring_edges.push([base + 2, base + 3]);
        ring_edge_colors.push(1);
        ring_edges.push([base + 3, base]);
        ring_edge_colors.push(0);
    }

    // 2) Multi-ligand hub complex: central hub vertex 0 connected to 5 ligand pairs, each pair
    // consisting of two 2-color branches with two distinct non-singleton cells per pair (nnt = 10).
    let mut hub_edges = Vec::new();
    let mut hub_edge_colors = Vec::new();
    let mut hub_node_colors = vec![0u32];
    for pair in 0..5u32 {
        let alpha_color = 1 + 2 * pair;
        let beta_color = 2 + 2 * pair;
        let a0 = hub_node_colors.len() as u32;
        hub_node_colors.push(alpha_color);
        let a1 = hub_node_colors.len() as u32;
        hub_node_colors.push(alpha_color);
        let b0 = hub_node_colors.len() as u32;
        hub_node_colors.push(beta_color);
        let b1 = hub_node_colors.len() as u32;
        hub_node_colors.push(beta_color);
        let b2 = hub_node_colors.len() as u32;
        hub_node_colors.push(beta_color);
        let b3 = hub_node_colors.len() as u32;
        hub_node_colors.push(beta_color);

        hub_edges.push([0, a0]);
        hub_edge_colors.push(pair % 3);
        hub_edges.push([0, a1]);
        hub_edge_colors.push(pair % 3);
        hub_edges.push([a0, b0]);
        hub_edge_colors.push(0);
        hub_edges.push([a0, b1]);
        hub_edge_colors.push(1);
        hub_edges.push([a1, b2]);
        hub_edge_colors.push(0);
        hub_edges.push([a1, b3]);
        hub_edge_colors.push(1);
        hub_edges.push([b0, b1]);
        hub_edge_colors.push(2);
        hub_edges.push([b2, b3]);
        hub_edge_colors.push(2);
    }

    // 3) Symmetric two-half scaffold where NUCR activates at depth > 0 after breaking the top-level
    // symmetry between two identical multi-component halves.
    let mut deep_edges = vec![[0, 1]];
    let mut deep_edge_colors = vec![2u32];
    let mut deep_node_colors = vec![0u32, 0u32];
    for half in 0..2u32 {
        for branch in 0..5u32 {
            let base = deep_node_colors.len() as u32;
            let c_alpha = 1 + 2 * branch;
            let c_beta = 2 + 2 * branch;
            deep_node_colors.extend([c_alpha, c_alpha, c_beta, c_beta]);
            deep_edges.push([half, base]);
            deep_edge_colors.push(0);
            deep_edges.push([half, base + 1]);
            deep_edge_colors.push(0);
            deep_edges.push([base, base + 2]);
            deep_edge_colors.push(0);
            deep_edges.push([base + 1, base + 3]);
            deep_edge_colors.push(0);
            deep_edges.push([base + 2, base + 3]);
            deep_edge_colors.push(1);
        }
    }

    vec![
        ColoredGraphCase {
            name: "nucr_disjoint_colored_rings",
            graph: Graph::new(ring_node_colors.len(), &ring_edges),
            node_colors: ring_node_colors,
            edge_colors: ring_edge_colors,
        },
        ColoredGraphCase {
            name: "nucr_multi_ligand_hub",
            graph: Graph::new(hub_node_colors.len(), &hub_edges),
            node_colors: hub_node_colors,
            edge_colors: hub_edge_colors,
        },
        ColoredGraphCase {
            name: "nucr_deep_two_half_scaffold",
            graph: Graph::new(deep_node_colors.len(), &deep_edges),
            node_colors: deep_node_colors,
            edge_colors: deep_edge_colors,
        },
    ]
}

#[fixture]
pub(super) fn stabilizer_fixtures() -> Vec<ColoredGraphCase> {
    representative_fixtures()
        .into_iter()
        .filter(|case| case.graph.node_count() > 1)
        .map(|mut case| {
            case.node_colors[0] = case.node_colors.iter().max().unwrap() + 1;
            case
        })
        .collect()
}
