use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};

use super::*;

#[rstest]
fn test_reaction_span_proper_generators_parity(
    proper_generator_cases: Vec<(&'static str, ReactionSpan, Option<usize>)>,
) {
    for (label, span, _) in proper_generator_cases {
        let [left, right] = [TrailIr, Nauty].map(|algorithm| {
            span.proper_generators(algorithm)
                .map(|(incidence, generators)| {
                    let group = span_subgroup_elements(incidence.node_count(), generators.as_raw());
                    let constraints = generators
                        .to_query_symmetry(incidence.raw_graph())
                        .map(|symmetry| symmetry.constraints().to_vec());
                    (group, constraints)
                })
        });
        assert_eq!(left, right, "{label}");
    }
}
