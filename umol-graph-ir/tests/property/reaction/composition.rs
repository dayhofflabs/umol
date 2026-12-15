//! Property tests for reaction composition and its DPO and normalization invariants.

use proptest::prelude::*;
use proptest::test_runner::{Config, FileFailurePersistence};
use strum::VariantArray;
use umol_chem::element::Element;
use umol_graph_core::{
    AutomorphismAlgorithm, CommonSubgraphEnumerationAlgorithm, RelevantCycleEnumerationAlgorithm,
    SubgraphIsomorphismAlgorithm,
};
use umol_graph_ir::ir::{
    AtomDelta, AtomFieldChange, AtomForm, AtomId, BondForm, Canonicalize, CanonicalizeContext,
    Delta, Deltas, Molecule, MoleculeEntries, NumForm, Reaction, StereoAtomDelta,
    StereoAtomFieldChange, StereoAtomForm, StereoAtomId, StereoKind, StereoLigand,
    StereoLigandKind, SubstructureMatchAlgorithm, SubstructureMatchConfig,
};

use crate::strategies::*;

const MATCH_ALGORITHM: SubstructureMatchAlgorithm = SubstructureMatchAlgorithm::GraphAndOverlays;
const SUBISO_ALGORITHM: SubgraphIsomorphismAlgorithm = SubgraphIsomorphismAlgorithm::BitsetRi;
const RELEVANT_CYCLE_ALGORITHM: RelevantCycleEnumerationAlgorithm =
    RelevantCycleEnumerationAlgorithm::Vismara;
const MATCH_CONFIG: SubstructureMatchConfig = SubstructureMatchConfig {
    match_algorithm: MATCH_ALGORITHM,
    subgraph_isomorphism_algorithm: SUBISO_ALGORITHM,
    relevant_cycle_algorithm: RELEVANT_CYCLE_ALGORITHM,
    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
    reduce_pattern_symmetry: false,
    reduce_host_symmetry: false,
};
const COMPOSITION_ALGORITHM: CommonSubgraphEnumerationAlgorithm =
    CommonSubgraphEnumerationAlgorithm::ModularProductBacktracking;

proptest! {
    #![proptest_config(Config {
        failure_persistence: Some(Box::new(FileFailurePersistence::Direct(
            super::REGRESSION_FILE,
        ))),
        ..Config::default()
    })]

    /// Every composite is itself a valid reaction: applying it at its own `lhs` reproduces its
    /// `right()`. Catches frame-algebra errors in the composite construction.
    #[test]
    fn test_reaction_compose_well_formed(
        a in reaction_strategy(),
        b in reaction_strategy(),
    ) {
        for composite in a.compose(&b, COMPOSITION_ALGORITHM) {
            prop_assert_eq!(
                Reaction::try_new(composite.lhs().clone(), composite.deltas().clone()),
                Ok(composite.clone()),
            );
            if let Ok(span) = composite.to_reaction_span() {
                let right = span.rhs();
                prop_assert!(composite
                    .apply(
                        composite.lhs(),
                        MATCH_CONFIG,
                    )
                    .unwrap()
                    .any(|product| product.unwrap() == right));
            }
        }
    }

    /// Soundness: every product of a composite applied to `A`'s reactant is also a product of
    /// applying B after A — `compose` invents no reactions.
    #[test]
    fn test_reaction_compose_sound(
        a in reaction_strategy(),
        b in reaction_strategy(),
    ) {
        let host = a.lhs().clone();
        let composites = a.compose(&b, COMPOSITION_ALGORITHM);
        let composed: Vec<Molecule> = composites
            .iter()
            .flat_map(|composite| {
                composite
                    .apply(
                        &host,
                        MATCH_CONFIG,
                    )
                    .unwrap()
                    .map(Result::unwrap)
                    .collect::<Vec<_>>()
            })
            .collect();

        let intermediates: Vec<Molecule> = a
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let mut sequential: Vec<Molecule> = Vec::new();
        for intermediate in &intermediates {
            sequential.extend(
                b.apply(
                    intermediate,
                    MATCH_CONFIG,
                )
                    .unwrap()
                    .map(Result::unwrap),
            );
        }

        for product in &composed {
            prop_assert!(sequential.contains(product));
        }
    }

    /// Every composite of two overlay reactions is a valid reaction: applying it at its own `lhs`
    /// reproduces its `right()`. Catches overlay frame-algebra errors in the composite, and (the
    /// reason it once failed) `apply_at` removing multiple same-kind overlays: composites routinely
    /// remove ≥2 overlays of one kind, which the pre-batching single-id lowering mishandled.
    #[test]
    fn test_reaction_compose_well_formed_overlay(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        for composite in a.compose(&b, COMPOSITION_ALGORITHM) {
            prop_assert_eq!(
                Reaction::try_new(composite.lhs().clone(), composite.deltas().clone()),
                Ok(composite.clone()),
            );
            if let Ok(span) = composite.to_reaction_span() {
                let right = span.rhs();
                prop_assert!(composite
                    .apply(
                        composite.lhs(),
                        MATCH_CONFIG,
                    )
                    .unwrap()
                    .any(|product| product.unwrap() == right));
            }
        }
    }

    /// Soundness with overlays: every product of a composite applied to A's reactant is also a
    /// product of applying B after A — compose invents no reactions, overlays included.
    #[test]
    fn test_reaction_compose_sound_overlay(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        let host = a.lhs().clone();
        let composed: Vec<Molecule> = a
            .compose(&b, COMPOSITION_ALGORITHM)
            .iter()
            .flat_map(|composite| {
                composite
                    .apply(
                        &host,
                        MATCH_CONFIG,
                    )
                    .unwrap()
                    .map(Result::unwrap)
                    .collect::<Vec<_>>()
            })
            .collect();

        let intermediates: Vec<Molecule> = a
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let mut sequential: Vec<Molecule> = Vec::new();
        for intermediate in &intermediates {
            sequential.extend(
                b.apply(
                    intermediate,
                    MATCH_CONFIG,
                )
                    .unwrap()
                    .map(Result::unwrap),
            );
        }

        for product in &composed {
            prop_assert!(sequential.contains(product));
        }
    }

    /// P1 completeness: every sequential product (B applied after A) is also some
    /// composite's product. Together with `compose_sound_overlay` (composed ⊆ seq) this is set
    /// equality at `host = a.lhs`. Covers stereo: the reactants carry stereo overlays and the deltas
    /// stereo ops, glued and applied across ligand frames by `meet_pushout` / `apply_at`.
    #[test]
    fn test_reaction_compose_complete_overlay(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        let host = a.lhs().clone();
        let composed: Vec<Molecule> = a
            .compose(&b, COMPOSITION_ALGORITHM)
            .iter()
            .flat_map(|composite| {
                composite
                    .apply(
                        &host,
                        MATCH_CONFIG,
                    )
                    .unwrap()
                    .map(Result::unwrap)
                    .collect::<Vec<_>>()
            })
            .collect();

        let intermediates: Vec<Molecule> = a
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let mut sequential: Vec<Molecule> = Vec::new();
        for intermediate in &intermediates {
            sequential.extend(
                b.apply(
                    intermediate,
                    MATCH_CONFIG,
                )
                    .unwrap()
                    .map(Result::unwrap),
            );
        }

        for product in &sequential {
            prop_assert!(
                composed.contains(product),
                "sequential product missing from composed set (P1 completeness)"
            );
        }
    }

    /// Every composite materializes a two-sided reaction span, so no deleted atom leaves a
    /// surviving bond or overlay dangling in the product projection.
    #[test]
    fn test_reaction_compose_dangling_free(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        for composite in a.compose(&b, COMPOSITION_ALGORITHM) {
            prop_assert!(composite.to_reaction_span().is_ok());
        }
    }

    /// P4 — determinism: `compose` returns the identical `Vec` on repeated calls and is invariant
    /// under pre-normalizing the input delta collections.
    #[test]
    fn test_reaction_compose_determinism(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        prop_assert_eq!(
            a.compose(&b, COMPOSITION_ALGORITHM),
            a.compose(&b, COMPOSITION_ALGORITHM)
        );
        if let (Ok(a_deltas), Ok(b_deltas)) =
            (
                a.deltas().clone().normalize(),
                b.deltas().clone().normalize(),
            )
        {
            let ac = Reaction::new(a.lhs().clone(), a_deltas);
            let bc = Reaction::new(b.lhs().clone(), b_deltas);
            prop_assert_eq!(
                a.compose(&b, COMPOSITION_ALGORITHM),
                ac.compose(&bc, COMPOSITION_ALGORITHM)
            );
        }
    }

    /// P3 — every composite's deltas are in normal form.
    #[test]
    fn test_reaction_compose_normalized_deltas(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        for c in a.compose(&b, COMPOSITION_ALGORITHM) {
            let normalized = c
                .deltas()
                .clone()
                .normalize()
                .map_err(|e| TestCaseError::fail(format!("composite deltas not normalized: {e:?}")))?;
            prop_assert_eq!(&normalized, c.deltas());
        }
    }

    /// P6 — no parallel overlays: within each kind a composite's overlays have distinct participant
    /// sets, so correspondence reuses an id and never duplicates (spec §4.1).
    #[test]
    fn test_reaction_compose_distinct_overlays(
        a in overlay_reaction_strategy(),
        b in overlay_reaction_strategy(),
    ) {
        for c in a.compose(&b, COMPOSITION_ALGORITHM) {
            let m = c.lhs();

            let mut dative: Vec<(Vec<AtomId>, AtomId)> = m
                .dative_bonds()
                .iter()
                .map(|x| {
                    let mut donors: Vec<AtomId> = x.donor_ids().collect();
                    donors.sort();
                    (donors, x.acceptor_id())
                })
                .collect();
            let dative_count = dative.len();
            dative.sort();
            dative.dedup();
            prop_assert_eq!(dative.len(), dative_count, "duplicate dative bonds");

            let mut aromatic: Vec<Vec<AtomId>> = m
                .aromatic_systems()
                .iter()
                .map(|x| {
                    let mut v: Vec<AtomId> = x.atom_ids().collect();
                    v.sort();
                    v
                })
                .collect();
            let aromatic_count = aromatic.len();
            aromatic.sort();
            aromatic.dedup();
            prop_assert_eq!(aromatic.len(), aromatic_count, "duplicate aromatic systems");

            let mut multicenter: Vec<Vec<AtomId>> = m
                .multicenter_bonds()
                .iter()
                .map(|x| {
                    let mut v: Vec<AtomId> = x.atom_ids().collect();
                    v.sort();
                    v
                })
                .collect();
            let multicenter_count = multicenter.len();
            multicenter.sort();
            multicenter.dedup();
            prop_assert_eq!(
                multicenter.len(),
                multicenter_count,
                "duplicate multicenter bonds"
            );

            let mut noncovalent: Vec<[AtomId; 2]> = m
                .noncovalent_bonds()
                .iter()
                .map(|x| {
                    let mut p = x.atom_ids();
                    p.sort();
                    p
                })
                .collect();
            let noncovalent_count = noncovalent.len();
            noncovalent.sort();
            noncovalent.dedup();
            prop_assert_eq!(
                noncovalent.len(),
                noncovalent_count,
                "duplicate noncovalent bonds"
            );
        }
    }

    /// Soundness, completeness, and Stage 1 well-formedness of `Reaction::compose` when `A`
    /// modifies `#h`/`#n` and `B` operates on a stereo atom carrying a virtual ligand (`[:h]`,
    /// `[:n]`, or `[:v]`) over arbitrary stereo frames on a Tier-2-consistent host.
    #[test]
    fn test_reaction_compose_stereo_virtual_ligands(
        ligand_choice in 0_u8..3,
        alt_count in 0_i64..=2,
        a_lhs_h_open in any::<bool>(),
        a_lhs_n_open in any::<bool>(),
        a_rhs_h_choice in 0_u8..4,
        a_rhs_n_choice in 0_u8..4,
        b_lhs_h_concrete in any::<bool>(),
        b_lhs_n_concrete in any::<bool>(),
        b_removes_stereo in any::<bool>(),
        coset in 0..StereoKind::Tetrahedral.count() as u32,
        host_perm in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
        b_perm in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
    ) {
        let (virtual_kind, host_h, host_n) = match ligand_choice {
            0 => (StereoLigandKind::ImplicitHydrogen, 1_i64, alt_count),
            1 => (StereoLigandKind::LonePair, alt_count, 1_i64),
            _ => (StereoLigandKind::Virtual, 1_i64, alt_count),
        };
        let to_form = |choice: u8| match choice {
            0 => NumForm::Undetermined,
            1 => NumForm::Lit(0),
            2 => NumForm::Lit(1),
            _ => NumForm::Lit(2),
        };
        let a_lhs_h = if a_lhs_h_open { NumForm::Undetermined } else { NumForm::Lit(host_h) };
        let a_lhs_n = if a_lhs_n_open { NumForm::Undetermined } else { NumForm::Lit(host_n) };
        let a_rhs_h = to_form(a_rhs_h_choice);
        let a_rhs_n = to_form(a_rhs_n_choice);

        let mut a_deltas = Vec::new();
        if a_lhs_h != a_rhs_h {
            a_deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: a_lhs_h.clone(),
                    new: a_rhs_h.clone(),
                },
            }));
        }
        if a_lhs_n != a_rhs_n {
            a_deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::LonePairs {
                    old: a_lhs_n.clone(),
                    new: a_rhs_n.clone(),
                },
            }));
        }
        let a = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(a_lhs_h)
                    .with_lone_pairs(a_lhs_n)],
                ..Default::default()
            }),
            Deltas::from_iter(a_deltas),
        );

        // Keep `L_B` compatible with `R_A` (never narrower than an open `R_A` field). For
        // `Virtual` combined with stereo removal in `B`, pin `#n` when `B` removes the frame so
        // intermediate disjunctive `#h || #n` survivability is expressible on the composite's LHS.
        let b_lhs_h = if b_lhs_h_concrete && !matches!(a_rhs_h, NumForm::Undetermined) {
            a_rhs_h.clone()
        } else {
            NumForm::Undetermined
        };
        let b_lhs_n = if (b_lhs_n_concrete
            || (b_removes_stereo && virtual_kind == StereoLigandKind::Virtual))
            && !matches!(a_rhs_n, NumForm::Undetermined)
        {
            a_rhs_n.clone()
        } else {
            NumForm::Undetermined
        };
        if b_removes_stereo
            && virtual_kind == StereoLigandKind::Virtual
            && matches!(b_lhs_n, NumForm::Undetermined)
        {
            return Ok(());
        }

        let base_ligands = vec![
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), virtual_kind),
        ];
        let base_atoms = vec![
            AtomForm::from_element(Element::C)
                .with_implicit_hydrogens(host_h)
                .with_lone_pairs(host_n),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(1)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(0), AtomId(3), BondForm::from_order(1)),
        ];
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: base_atoms,
            bonds: bonds.clone(),
            stereo_atoms: vec![(
                AtomId(0),
                host_perm.act(&base_ligands),
                StereoAtomForm::new(StereoKind::Tetrahedral, coset)
                    .apply(host_perm)
                    .expect("tetrahedral frame permutation is valid"),
            )],
            ..Default::default()
        });

        let b_ligands = b_perm.act(&base_ligands);
        let b_old_stereo = StereoAtomForm::new(StereoKind::Tetrahedral, coset)
            .apply(b_perm)
            .expect("tetrahedral frame permutation is valid");
        let b_new_stereo = StereoAtomForm::new(StereoKind::Tetrahedral, 1 - coset)
            .apply(b_perm)
            .expect("tetrahedral frame permutation is valid");
        let b_delta = if b_removes_stereo {
            Delta::StereoAtom(StereoAtomDelta::Remove {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: b_ligands.clone(),
                attributes: b_old_stereo.clone(),
            })
        } else {
            Delta::StereoAtom(StereoAtomDelta::ModifyField {
                id: StereoAtomId(0),
                change: StereoAtomFieldChange::Configuration {
                    old: b_old_stereo.configuration.clone(),
                    new: b_new_stereo.configuration,
                },
            })
        };
        let b = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C)
                        .with_implicit_hydrogens(b_lhs_h)
                        .with_lone_pairs(b_lhs_n),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                    AtomForm::from_element(Element::Br),
                ],
                bonds,
                stereo_atoms: vec![(AtomId(0), b_ligands, b_old_stereo)],
                ..Default::default()
            }),
            Deltas::from_iter([b_delta]),
        );

        let composites = a.compose(&b, COMPOSITION_ALGORITHM);
        let mut composed = Vec::new();
        for composite in &composites {
            prop_assert_eq!(
                Reaction::try_new(composite.lhs().clone(), composite.deltas().clone()),
                Ok(composite.clone()),
            );
            prop_assert!(composite.to_reaction_span().is_ok());
            let products: Vec<Molecule> = composite
                .apply(&host, MATCH_CONFIG)
                .map_err(|error| {
                    TestCaseError::fail(format!(
                        "composite failed Stage 1 precondition on host: {error}"
                    ))
                })?
                .collect::<Result<_, _>>()
                .unwrap();
            composed.extend(products);
        }

        let sequential: Vec<Molecule> = a
            .apply(&host, MATCH_CONFIG)
            .unwrap()
            .map(Result::unwrap)
            .flat_map(|intermediate| {
                b.apply(&intermediate, MATCH_CONFIG)
                    .unwrap()
                    .map(Result::unwrap)
                    .collect::<Vec<_>>()
            })
            .collect();

        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let context = CanonicalizeContext { automorphism_algorithm };
            for product in &composed {
                prop_assert!(
                    sequential
                        .iter()
                        .any(|expected| product.canonical_eq(expected, &context)),
                    "composed product missing from sequential set (soundness)"
                );
            }
            for product in &sequential {
                prop_assert!(
                    composed
                        .iter()
                        .any(|actual| product.canonical_eq(actual, &context)),
                    "sequential product missing from composed set (completeness)"
                );
            }
        }
    }
}
