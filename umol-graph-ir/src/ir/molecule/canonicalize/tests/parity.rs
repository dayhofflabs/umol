use umol_graph_core::AutomorphismAlgorithm::{Nauty, TrailIr};

use super::*;

#[rstest]
fn test_molecule_canonicalize_algorithm_parity(
    canonicalization_molecules: Vec<(&'static str, Molecule)>,
) {
    let [trail_ir, nauty] = [TrailIr, Nauty].map(|automorphism_algorithm| CanonicalizeContext {
        automorphism_algorithm,
    });
    for (label, molecule) in canonicalization_molecules {
        for level in [
            DescriptionLevel::Topology,
            DescriptionLevel::Constitution,
            DescriptionLevel::Structure,
            DescriptionLevel::Full,
        ] {
            let [left, right] = [&trail_ir, &nauty].map(|context| {
                molecule
                    .clone()
                    .tracked_canonicalize_at(level, context)
                    .expect(label)
                    .0
            });
            assert_eq!(left, right, "{label}, {level:?}");
        }
        assert_eq!(
            molecule.clone().canonicalize(&trail_ir),
            molecule.clone().canonicalize(&nauty),
            "{label}"
        );
        assert_eq!(
            molecule.canonical_hash(&trail_ir),
            molecule.canonical_hash(&nauty),
            "{label}"
        );
    }
}

#[rstest]
fn test_canonicalize_structure_key_parity(
    structure_search_cases: Vec<(&'static str, Molecule, RangeInclusive<usize>)>,
) {
    for (label, molecule, _) in structure_search_cases {
        let molecule = molecule.normalize().expect(label);
        let incidence_graph = molecule.incidence_graph(IncidenceLevel::Full);
        let [left, right] = [TrailIr, Nauty].map(|algorithm| {
            structure_search(&molecule, &incidence_graph, algorithm)
                .candidate
                .key
        });
        assert_eq!(left, right, "{label}");
    }
}
