use pretty_assertions::assert_eq;
use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};

use super::*;

#[rstest]
fn test_molecule_proper_generators_parity(
    proper_generator_cases: Vec<(&'static str, Molecule, usize)>,
) {
    for (label, molecule, _) in proper_generator_cases {
        let incidence = molecule.incidence_graph(IncidenceLevel::Constitution);
        for (domain, graph) in [
            (IncidenceLevel::Topology, molecule.raw_graph()),
            (IncidenceLevel::Constitution, incidence.raw_graph()),
        ] {
            let [left, right] = [TrailIr, Nauty].map(|algorithm| {
                let generators =
                    molecule.proper_generators(DescriptionLevel::Structure, domain, algorithm);
                let group = subgroup_elements(graph.node_count(), generators.as_raw());
                let constraints = generators
                    .to_query_symmetry(graph)
                    .map(|symmetry| symmetry.constraints().to_vec());
                (group, constraints)
            });
            assert_eq!(left, right, "{label}, {domain:?}");
        }
    }
}

#[rstest]
fn test_molecule_proper_generators_levels_parity(
    proper_generator_level_cases: Vec<(&'static str, Molecule, [usize; 4])>,
) {
    for (label, molecule, orders) in proper_generator_level_cases {
        for (level, domain, count, _) in proper_generator_domains(&molecule, orders) {
            let [left, right] = [TrailIr, Nauty].map(|algorithm| {
                let generators = molecule.proper_generators(level, domain, algorithm);
                subgroup_elements(count, generators.as_raw())
            });
            assert_eq!(left, right, "{label}, {level:?}, {domain:?}");
        }
    }
}
