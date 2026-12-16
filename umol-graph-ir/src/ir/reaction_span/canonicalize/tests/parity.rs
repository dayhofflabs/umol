use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};

use super::*;

#[rstest]
fn test_reaction_span_canonicalize_algorithm_parity(
    canonicalization_spans: Vec<(&'static str, ReactionSpan)>,
) {
    let [trail_ir, nauty] = [TrailIr, Nauty].map(|automorphism_algorithm| CanonicalizeContext {
        automorphism_algorithm,
    });
    for (label, span) in canonicalization_spans {
        for level in [
            DescriptionLevel::Topology,
            DescriptionLevel::Constitution,
            DescriptionLevel::Structure,
            DescriptionLevel::Full,
        ] {
            let [left, right] = [&trail_ir, &nauty].map(|context| {
                span.clone()
                    .tracked_canonicalize_at(level, context)
                    .expect(label)
                    .0
            });
            assert_eq!(left, right, "{label}, {level:?}");
        }
        assert_eq!(
            span.clone().canonicalize(&trail_ir),
            span.clone().canonicalize(&nauty),
            "{label}"
        );
        assert_eq!(
            span.canonical_hash(&trail_ir),
            span.canonical_hash(&nauty),
            "{label}"
        );
    }
}

#[rstest]
fn test_canonical_candidate_parity(
    canonical_candidate_cases: Vec<(
        &'static str,
        ReactionSpan,
        DescriptionLevel,
        RangeInclusive<usize>,
    )>,
) {
    for (label, span, level, _) in canonical_candidate_cases {
        let span = span.normalize().expect(label);
        let [left, right] = [TrailIr, Nauty].map(|automorphism_algorithm| {
            let context = CanonicalizeContext {
                automorphism_algorithm,
            };
            canonical_candidate(&span, level, &context)
                .expect(label)
                .candidate
                .key
        });
        assert_eq!(left, right, "{label}");
    }
}
