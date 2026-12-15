//! Property tests for reaction application, including host-relative updates and rule-to-host
//! overlay-frame transport.

use proptest::prelude::*;
use proptest::test_runner::{Config, FileFailurePersistence};
use strum::VariantArray;
use umol_chem::element::Element;
use umol_graph_core::{
    AutomorphismAlgorithm, Correspondence, RelevantCycleEnumerationAlgorithm,
    SubgraphIsomorphismAlgorithm,
};
use umol_graph_ir::ir::{
    ApplyError, AtomDelta, AtomFieldChange, AtomForm, AtomId, BondDelta, BondForm, BondId,
    Canonicalize, CanonicalizeContext, Delta, Deltas, Entity, Lattice, Molecule,
    MoleculeCorrespondence, MoleculeEntries, Normalize, NumForm, PreparedReaction, React, Reaction,
    StereoAtomDelta, StereoAtomFieldChange, StereoAtomForm, StereoAtomId, StereoBondDelta,
    StereoBondFieldChange, StereoBondForm, StereoBondId, StereoKind, StereoLigand,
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

fn virtual_count_form_strategy() -> impl Strategy<Value = NumForm> {
    prop_oneof![
        2 => Just(NumForm::Undetermined),
        4 => (0_i64..=2).prop_map(NumForm::Lit),
        2 => prop::collection::vec(0_i64..=2, 2..=3).prop_map(NumForm::lit_set),
        1 => (0_i64..=2).prop_map(NumForm::range_from),
        1 => (0_i64..=3).prop_map(NumForm::range_to),
    ]
    .prop_map(|form| form.normalize().unwrap_or(NumForm::Undetermined))
}

fn virtual_ligand_subset_from_mask(mask: u8) -> Vec<StereoLigandKind> {
    let mut kinds = Vec::new();
    if mask & 1 != 0 {
        kinds.push(StereoLigandKind::ImplicitHydrogen);
    }
    if mask & 2 != 0 {
        kinds.push(StereoLigandKind::LonePair);
    }
    if mask & 4 != 0 {
        kinds.push(StereoLigandKind::Virtual);
    }
    kinds
}

fn virtual_ligands_compatible_with_counts(
    kinds: &[StereoLigandKind],
    post_h: &NumForm,
    post_n: &NumForm,
) -> bool {
    let has_h = kinds.contains(&StereoLigandKind::ImplicitHydrogen);
    let has_n = kinds.contains(&StereoLigandKind::LonePair);
    let has_v = kinds.contains(&StereoLigandKind::Virtual);
    let one = NumForm::Lit(1);
    let h_ok = post_h.is_compatible(&one);
    let n_ok = post_n.is_compatible(&one);
    match (has_h, has_n, has_v) {
        (false, false, false) => true,
        (true, false, false) => h_ok,
        (false, true, false) => n_ok,
        (false, false, true) => h_ok || n_ok,
        (true, true, false) | (true, false, true) | (false, true, true) => h_ok && n_ok,
        (true, true, true) => false,
    }
}

proptest! {
    #![proptest_config(Config {
        failure_persistence: Some(Box::new(FileFailurePersistence::Direct(
            super::REGRESSION_FILE,
        ))),
        ..Config::default()
    })]

    // These eight host-refinement properties deliberately have parallel shapes.
    // Each exercises the lowering path for a distinct entity delta; keeping them
    // separate makes a violation of host-relative old-value semantics local to
    // the affected entity kind.

    /// A pattern-relative atom update lowers against the matched host atom, including independent
    /// unpaired-electron components and keyed constraint set / replace / remove operations.
    #[test]
    fn test_reaction_apply_atom_update(
        host_atom in atom_form_strategy(),
        update in atom_update_strategy(),
    ) {
        let pattern_atom = AtomForm::default();
        let effective_update = pattern_atom.difference_to(&pattern_atom.update(&update));
        let expected_atom = host_atom.update(&effective_update).normalize().unwrap();
        let atom_deltas = AtomDelta::for_update(AtomId(0), &pattern_atom, &effective_update);
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::default()],
                ..Default::default()
            }),
            Deltas::from_iter(atom_deltas.into_iter().map(Delta::Atom)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![host_atom],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![expected_atom],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative localized-bond update lowers against the matched host bond.
    #[test]
    fn test_reaction_apply_bond_update(
        host_bond in bond_form_strategy(),
        update in bond_update_strategy(),
    ) {
        let pattern_bond = BondForm::default();
        let effective_update = pattern_bond.difference_to(&pattern_bond.update(&update));
        let expected_bond = host_bond.update(&effective_update).normalize().unwrap();
        let bond_deltas = BondDelta::for_update(BondId(0), &pattern_bond, &effective_update);
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::default())],
                ..Default::default()
            }),
            Deltas::from_iter(bond_deltas.into_iter().map(Delta::Bond)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), host_bond)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), expected_bond)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative dative-bond update lowers against the matched host relation.
    #[test]
    fn test_reaction_apply_dative_bond_update(
        host_bond in dative_bond_strategy(),
        update in dative_bond_update_strategy(),
    ) {
        let pattern_bond = DativeBondForm::default();
        let effective_update = pattern_bond.difference_to(&pattern_bond.update(&update));
        let expected_bond = host_bond.update(&effective_update).normalize().unwrap();
        let dative_deltas = DativeBondDelta::for_update(
            DativeBondId(0),
            &pattern_bond,
            &effective_update,
        );
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::default())],
                ..Default::default()
            }),
            Deltas::from_iter(dative_deltas.into_iter().map(Delta::DativeBond)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            dative: vec![(vec![AtomId(0)], AtomId(1), host_bond)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            dative: vec![(vec![AtomId(0)], AtomId(1), expected_bond)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative aromatic-system update lowers against the matched host relation.
    #[test]
    fn test_reaction_apply_aromatic_system_update(
        mut host_system in aromatic_system_form_for(3),
        update in aromatic_system_update_for(3),
    ) {
        host_system.unpaired_electrons = UnpairedElectronsForm::from((2_u8, 3_u8));
        let pattern_system = AromaticSystemForm::default();
        let effective_update = pattern_system.difference_to(&pattern_system.update(&update));
        let expected_system = host_system.update(&effective_update).normalize().unwrap();
        let aromatic_deltas = AromaticSystemDelta::for_update(
            AromaticSystemId(0),
            &pattern_system,
            &effective_update,
        );
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                    AtomForm::from_element(Element::O),
                ],
                aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], AromaticSystemForm::default())],
                ..Default::default()
            }),
            Deltas::from_iter(aromatic_deltas.into_iter().map(Delta::AromaticSystem)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], host_system)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            aromatic: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], expected_system)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative multicenter-bond update lowers against the matched host relation.
    #[test]
    fn test_reaction_apply_multicenter_bond_update(
        mut host_bond in multicenter_bond_form_for(3),
        update in multicenter_bond_update_for(3),
    ) {
        host_bond.unpaired_electrons = UnpairedElectronsForm::from((2_u8, 3_u8));
        let pattern_bond = MulticenterBondForm::default();
        let effective_update = pattern_bond.difference_to(&pattern_bond.update(&update));
        let expected_bond = host_bond.update(&effective_update).normalize().unwrap();
        let multicenter_deltas = MulticenterBondDelta::for_update(
            MulticenterBondId(0),
            &pattern_bond,
            &effective_update,
        );
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::N),
                    AtomForm::from_element(Element::O),
                ],
                multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], MulticenterBondForm::default())],
                ..Default::default()
            }),
            Deltas::from_iter(multicenter_deltas.into_iter().map(Delta::MulticenterBond)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], host_bond)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], expected_bond)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative noncovalent-bond update lowers against the matched host relation.
    #[test]
    fn test_reaction_apply_noncovalent_bond_update(
        host_bond in noncovalent_bond_form_strategy(),
        update in noncovalent_bond_update_strategy(),
    ) {
        let pattern_bond = NoncovalentBondForm::default();
        let effective_update = pattern_bond.difference_to(&pattern_bond.update(&update));
        let expected_bond = host_bond.update(&effective_update).normalize().unwrap();
        let noncovalent_deltas = NoncovalentBondDelta::for_update(
            NoncovalentBondId(0),
            &pattern_bond,
            &effective_update,
        );
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::default())],
                ..Default::default()
            }),
            Deltas::from_iter(noncovalent_deltas.into_iter().map(Delta::NoncovalentBond)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], host_bond)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            noncovalent: vec![([AtomId(0), AtomId(1)], expected_bond)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative stereo-atom update lowers against the matched host configuration and
    /// keyed constraints.
    #[test]
    fn test_reaction_apply_stereo_atom_update(
        host_coset in stereo_coset_for_kind(StereoKind::Tetrahedral),
        host_constraints in stereo_atom_constraints_strategy(StereoKind::Tetrahedral),
        update in stereo_atom_application_update_strategy(),
    ) {
        let ligands = vec![
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
        ];
        let pattern_atom = StereoAtomForm::new(
            StereoKind::Tetrahedral,
            StereoCoset::Undetermined,
        );
        let host_atom = StereoAtomForm::new(StereoKind::Tetrahedral, host_coset)
            .with_constraints(host_constraints);
        let effective_update = pattern_atom.difference_to(&pattern_atom.update(&update));
        let expected_atom = host_atom.update(&effective_update).normalize().unwrap();
        let stereo_atom_deltas =
            StereoAtomDelta::for_update(StereoAtomId(0), &pattern_atom, &effective_update);
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::N),
            AtomForm::from_element(Element::O),
            AtomForm::from_element(Element::F),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(1)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(0), AtomId(3), BondForm::from_order(1)),
        ];
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: atoms.clone(),
                bonds: bonds.clone(),
                stereo_atoms: vec![(AtomId(0), ligands.clone(), pattern_atom.clone())],
                ..Default::default()
            }),
            Deltas::from_iter(stereo_atom_deltas.into_iter().map(Delta::StereoAtom)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(AtomId(0), ligands.clone(), host_atom)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_atoms: vec![(AtomId(0), ligands, expected_atom)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// A pattern-relative stereo-bond update lowers against the matched host configuration and
    /// keyed constraints.
    #[test]
    fn test_reaction_apply_stereo_bond_update(
        host_coset in stereo_coset_for_kind(StereoKind::CisTrans),
        host_constraints in stereo_bond_constraints_strategy(StereoKind::CisTrans),
        update in stereo_bond_application_update_strategy(),
    ) {
        let ligands = vec![
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ];
        let pattern_bond = StereoBondForm::new(
            StereoKind::CisTrans,
            StereoCoset::Undetermined,
        );
        let host_bond = StereoBondForm::new(StereoKind::CisTrans, host_coset)
            .with_constraints(host_constraints);
        let effective_update = pattern_bond.difference_to(&pattern_bond.update(&update));
        let expected_bond = host_bond.update(&effective_update).normalize().unwrap();
        let stereo_bond_deltas =
            StereoBondDelta::for_update(StereoBondId(0), &pattern_bond, &effective_update);
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::N),
            AtomForm::from_element(Element::O),
            AtomForm::from_element(Element::F),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(2)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(1), AtomId(3), BondForm::from_order(1)),
        ];
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: atoms.clone(),
                bonds: bonds.clone(),
                stereo_bonds: vec![(BondId(0), ligands.clone(), pattern_bond.clone())],
                ..Default::default()
            }),
            Deltas::from_iter(stereo_bond_deltas.into_iter().map(Delta::StereoBond)),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(BondId(0), ligands.clone(), host_bond)],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_bonds: vec![(BondId(0), ligands, expected_bond)],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .unwrap()
            .map(Result::unwrap)
            .collect();

        prop_assert_eq!(products.len(), 1);
        prop_assert!(products[0].normalized_eq(&expected));
    }

    /// Span/reaction conversion preserves application at an explicit occurrence in a generated,
    /// non-identity host. Entity storage and correspondence agree exactly; molecule constraints
    /// agree after constraint normalization.
    #[test]
    fn test_reaction_tracked_apply_at_roundtrip(
        (reaction, host, correspondence) in reaction_application_strategy(),
    ) {
        let normalized = reaction
            .to_reaction_span()
            .expect("generated reaction materializes a span")
            .to_reaction();

        let [original, replay] = [&reaction, &normalized].map(|reaction| {
            reaction.tracked_apply_at(&host, &correspondence).map(|result| {
                result.map(|(product, witness)| (with_normalized_constraints(&product), witness))
            })
        });
        prop_assert_eq!(replay, original);
    }


    /// All supplied-match result forms agree on applicability and on the represented product;
    /// the tracked witness relates the host to that product, not the pattern to the host.
    #[test]
    fn test_reaction_tracked_apply_at(
        (reaction, host, occurrence) in reaction_application_strategy(),
    ) {
        let (product, witness) = reaction.tracked_apply_at(&host, &occurrence)
            .unwrap().expect("generated application is applicable");
        prop_assert_eq!(reaction.apply_at(&host, &occurrence), Ok(Some(product.clone())));
        prop_assert!(witness.is_compatible(&host, &product));
        let realized = reaction.apply_at_to_reaction(&host, &occurrence).unwrap().unwrap();
        let span = reaction.apply_at_to_reaction_span(&host, &occurrence).unwrap().unwrap();
        prop_assert_eq!(realized.lhs(), &host);
        prop_assert_eq!(with_normalized_constraints(&span.lhs()), with_normalized_constraints(&host));
        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let context = CanonicalizeContext { automorphism_algorithm };
            prop_assert!(product.canonical_eq(&span.rhs(), &context));
            prop_assert!(product.canonical_eq(&realized.to_reaction_span().unwrap().rhs(), &context));
        }
        prop_assert_eq!(realized.normalize(), span.to_reaction().normalize());
    }

    /// Replacement has fresh identity and uses the rule frame, independently of the host frame.
    #[test]
    fn test_reaction_tracked_apply_at_stereo_atom_replacement(
        old in 0_u32..2,
        new in 0_u32..2,
        explicit in any::<bool>(),
        permutation in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
    ) {
        let entries = MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 5],
            bonds: (1..=4).map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1))).collect(),
            ..Default::default()
        };
        let ligands: Vec<_> = (1..=4).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect();
        let before = StereoAtomForm::new(StereoKind::Tetrahedral, old);
        let after = StereoAtomForm::new(if explicit { StereoKind::Tetrahedral } else { StereoKind::SquarePlanar }, new);
        let lhs = Molecule::from_entries(MoleculeEntries {
            stereo_atoms: vec![(AtomId(0), ligands.clone(), before.clone())], ..entries.clone()
        });
        let host = Molecule::from_entries(MoleculeEntries {
            stereo_atoms: vec![(AtomId(0), permutation.act(&ligands), before.clone().apply(permutation).unwrap())],
            ..entries.clone()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            stereo_atoms: vec![(AtomId(0), ligands.clone(), after.clone())], ..entries
        });
        let deltas = if explicit {
            Deltas::from_iter([
                Delta::StereoAtom(StereoAtomDelta::Remove { id: StereoAtomId(0), site: AtomId(0), ligands: ligands.clone(), attributes: before }),
                Delta::StereoAtom(StereoAtomDelta::Add { id: StereoAtomId(1), site: AtomId(0), ligands, attributes: after }),
            ])
        } else {
            Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::ModifyField {
                id: StereoAtomId(0), change: StereoAtomFieldChange::Configuration { old: before.configuration, new: after.configuration },
            })])
        };
        let reaction = Reaction::new(lhs, deltas);
        let occurrence = MoleculeCorrespondence::new(
            Correspondence::identity(5), Correspondence::identity(4),
            Correspondence::empty(), Correspondence::empty(), Correspondence::empty(), Correspondence::empty(),
            Correspondence::identity(1),
            Correspondence::empty(),
        );
        let witness = MoleculeCorrespondence::new(
            Correspondence::identity(5), Correspondence::identity(4),
            Correspondence::empty(), Correspondence::empty(), Correspondence::empty(), Correspondence::empty(),
            Correspondence::new(vec![], 1, 1).unwrap(),
            Correspondence::empty(),
        );
        prop_assert_eq!(reaction.tracked_apply_at(&host, &occurrence), Ok(Some((expected.clone(), witness.clone()))));
        let realized = reaction.apply_at_to_reaction(&host, &occurrence).unwrap().unwrap();
        prop_assert_eq!(realized.tracked_apply_at(&host, &occurrence), Ok(Some((expected.clone(), witness.clone()))));
        let span = reaction.apply_at_to_reaction_span(&host, &occurrence).unwrap().unwrap();
        prop_assert_eq!(span.rhs(), expected);
        prop_assert_eq!(span.correspondence(), witness);
        prop_assert_eq!(realized.to_reaction_span().unwrap(), span);
    }

    /// Replacement has fresh identity and uses the rule frame, independently of the host frame.
    #[test]
    fn test_reaction_tracked_apply_at_stereo_bond_replacement(
        old in 0_u32..2,
        new in 0_u32..2,
        explicit in any::<bool>(),
        permutation in stereo_frame_permutation_strategy(StereoKind::CisTrans),
    ) {
        let entries = MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 6],
            bonds: [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)].map(|(a, b)| (AtomId(a), AtomId(b), BondForm::from_order(1))).to_vec(),
            ..Default::default()
        };
        let ligands: Vec<_> = (2..=5).map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect();
        let before = StereoBondForm::new(StereoKind::CisTrans, old);
        let after = StereoBondForm::new(if explicit { StereoKind::CisTrans } else { StereoKind::Axial }, new);
        let lhs = Molecule::from_entries(MoleculeEntries {
            stereo_bonds: vec![(BondId(0), ligands.clone(), before.clone())], ..entries.clone()
        });
        let host = Molecule::from_entries(MoleculeEntries {
            stereo_bonds: vec![(BondId(0), permutation.act(&ligands), before.clone().apply(permutation).unwrap())],
            ..entries.clone()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            stereo_bonds: vec![(BondId(0), ligands.clone(), after.clone())], ..entries
        });
        let deltas = if explicit {
            Deltas::from_iter([
                Delta::StereoBond(StereoBondDelta::Remove { id: StereoBondId(0), site: BondId(0), ligands: ligands.clone(), attributes: before }),
                Delta::StereoBond(StereoBondDelta::Add { id: StereoBondId(1), site: BondId(0), ligands, attributes: after }),
            ])
        } else {
            Deltas::from_iter([Delta::StereoBond(StereoBondDelta::ModifyField {
                id: StereoBondId(0), change: StereoBondFieldChange::Configuration { old: before.configuration, new: after.configuration },
            })])
        };
        let reaction = Reaction::new(lhs, deltas);
        let occurrence = MoleculeCorrespondence::new(
            Correspondence::identity(6), Correspondence::identity(5),
            Correspondence::empty(), Correspondence::empty(), Correspondence::empty(), Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::identity(1),
        );
        let witness = MoleculeCorrespondence::new(
            Correspondence::identity(6), Correspondence::identity(5),
            Correspondence::empty(), Correspondence::empty(), Correspondence::empty(), Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 1, 1).unwrap(),
        );
        prop_assert_eq!(reaction.tracked_apply_at(&host, &occurrence), Ok(Some((expected.clone(), witness.clone()))));
        let realized = reaction.apply_at_to_reaction(&host, &occurrence).unwrap().unwrap();
        prop_assert_eq!(realized.tracked_apply_at(&host, &occurrence), Ok(Some((expected.clone(), witness.clone()))));
        let span = reaction.apply_at_to_reaction_span(&host, &occurrence).unwrap().unwrap();
        prop_assert_eq!(span.rhs(), expected);
        prop_assert_eq!(span.correspondence(), witness);
        prop_assert_eq!(realized.to_reaction_span().unwrap(), span);
    }

    /// Adding one unavailable pattern atom to an otherwise valid explicit correspondence produces
    /// the same exact application failure before and after delta normalization.
    #[test]
    fn test_reaction_apply_at_roundtrip_error(
        (reaction, host, correspondence) in reaction_application_strategy(),
    ) {
        let defective_atoms = Correspondence::new(
            correspondence.atoms().matched_pairs().to_vec(),
            correspondence.atoms().left_count() + 1,
            correspondence.atoms().right_count(),
        ).expect("the named defect changes only the declared pattern size");
        let defective = MoleculeCorrespondence::new(
            defective_atoms,
            correspondence.bonds().clone(),
            correspondence.dative_bonds().clone(),
            correspondence.aromatic_systems().clone(),
            correspondence.multicenter_bonds().clone(),
            correspondence.noncovalent_bonds().clone(),
            correspondence.stereo_atoms().clone(),
            correspondence.stereo_bonds().clone(),
        );
        let normalized = reaction
            .to_reaction_span()
            .expect("generated reaction materializes a span")
            .to_reaction();
        let expected = Err(ApplyError::CorrespondenceMismatch {
            entity: Entity::Atom(AtomId(0)),
        });

        prop_assert_eq!(reaction.apply_at(&host, &defective), expected.clone());
        prop_assert_eq!(normalized.apply_at(&host, &defective), expected);
        let error = ApplyError::CorrespondenceMismatch { entity: Entity::Atom(AtomId(0)) };
        prop_assert_eq!(reaction.tracked_apply_at(&host, &defective), Err(error.clone()));
        prop_assert_eq!(reaction.apply_at_to_reaction(&host, &defective), Err(error.clone()));
        prop_assert_eq!(reaction.apply_at_to_reaction_span(&host, &defective), Err(error));
    }

    /// The tracked iterator is exactly explicit match enumeration followed by `tracked_apply_at`,
    /// including skipped inapplicable matches and termination after the first execution failure.
    #[test]
    fn test_reaction_apply(
        (reaction, host, _) in matchable_reaction_application_strategy(),
    ) {
        let mut expected = Vec::new();
        for correspondence in reaction.lhs().substructure_matches(&host, MATCH_CONFIG) {
            match reaction.tracked_apply_at(&host, &correspondence) {
                Ok(Some(result)) => expected.push(Ok(result)),
                Ok(None) => {}
                Err(error) => {
                    expected.push(Err(error));
                    break;
                }
            }
        }
        let actual = reaction
            .tracked_apply(&host, MATCH_CONFIG)
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error}")))?
            .collect::<Vec<_>>();

        prop_assert_eq!(&actual, &expected);
        let products = reaction.apply(&host, MATCH_CONFIG).unwrap().collect::<Vec<_>>();
        let expected_products = expected.iter().cloned().map(|result| result.map(|(product, _)| product)).collect::<Vec<_>>();
        prop_assert_eq!(products, expected_products);
        let realized = reaction.apply_to_reaction(&host, MATCH_CONFIG).unwrap().collect::<Vec<_>>();
        let spans = reaction.apply_to_reaction_span(&host, MATCH_CONFIG).unwrap().collect::<Vec<_>>();
        prop_assert_eq!(realized.len(), expected.len());
        prop_assert_eq!(spans.len(), expected.len());
        for ((application, realized), span) in expected.into_iter().zip(realized).zip(spans) {
            match application {
                Ok((product, witness)) => {
                    let realized = realized.unwrap();
                    let span = span.unwrap();
                    prop_assert!(witness.is_compatible(&host, &product));
                    prop_assert_eq!(realized.lhs(), &host);
                    prop_assert_eq!(with_normalized_constraints(&span.lhs()), with_normalized_constraints(&host));
                    for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
                        let context = CanonicalizeContext { automorphism_algorithm };
                        prop_assert!(product.canonical_eq(&span.rhs(), &context));
                    }
                    prop_assert_eq!(realized.normalize(), span.to_reaction().normalize());
                }
                Err(error) => {
                    prop_assert_eq!(realized, Err(error.clone()));
                    prop_assert_eq!(span, Err(error));
                }
            }
        }
    }

    /// `Molecule::react` is exactly reaction application followed by conservative splitting.
    #[test]
    fn test_react_react(
        (reaction, host, _) in matchable_reaction_application_strategy(),
    ) {
        let expected = reaction
            .apply(&host, MATCH_CONFIG)
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error}")))?
            .map(|application| {
                application.map(|product| product.split())
            })
            .collect::<Vec<_>>();
        let actual = host
            .react(&reaction, MATCH_CONFIG)
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error}")))?
            .collect::<Vec<_>>();

        prop_assert_eq!(actual, expected);
    }

    /// Slice reaction preserves manual combination, application, and split order and multiplicity.
    #[test]
    fn test_react_react_slice(
        reaction in matchable_reaction_strategy(),
        extra in molecule_strategy(),
    ) {
        let reactants = vec![reaction.lhs().clone(), extra];
        let host = Molecule::combine_all(&reactants);
        let expected = reaction
            .apply(&host, MATCH_CONFIG)
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error}")))?
            .map(|application| {
                application.map(|product| product.split())
            })
            .collect::<Vec<_>>();
        let actual = reactants
            .react(&reaction, MATCH_CONFIG)
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error}")))?
            .collect::<Vec<_>>();

        prop_assert_eq!(actual, expected);
    }

    /// A concrete application publishes an integral product and realized reaction.
    #[test]
    fn test_reaction_apply_integrity_preservation(
        (reaction, host, correspondence) in reaction_application_strategy(),
    ) {
        let published = reaction.apply_at(&host, &correspondence).map_err(|error| {
            TestCaseError::fail(format!("generated application failed: {error}"))
        })?.expect("generated application is applicable");
        let recovered = reaction.apply_at_to_reaction(&host, &correspondence).unwrap().unwrap();

        prop_assert_eq!(published.clone().edit().finish(), Ok(published));
        prop_assert_eq!(
            Reaction::try_new(recovered.lhs().clone(), recovered.deltas().clone()),
            Ok(recovered),
        );
    }

    /// Applying a reaction at the identity occurrence of its own `lhs` reproduces the span's
    /// `right()` — reaction application agrees with the span projection.
    #[test]
    fn test_reaction_apply_reproduces_right(reaction in reaction_strategy()) {
        let span = reaction
            .to_reaction_span()
            .expect("generated reaction materializes a span");
        let right = span.rhs();
        prop_assert!(reaction
            .apply(
                reaction.lhs(),
                MATCH_CONFIG,
            )
            .unwrap()
            .any(|product| product.unwrap() == right));
    }

    /// Isolation probe: a plain overlay reaction's `apply` at its own `lhs` reproduces its
    /// `right()`. If this fails, the discrepancy is in apply-vs-span for overlays, not compose.
    #[test]
    fn test_reaction_apply_reproduces_right_overlay(reaction in overlay_reaction_strategy()) {
        let span = reaction
            .to_reaction_span()
            .expect("generated overlay reaction materializes a span");
        let right = span.rhs();
        prop_assert!(reaction
            .apply(
                reaction.lhs(),
                MATCH_CONFIG,
            )
            .unwrap()
            .any(|product| product.unwrap() == right));
    }

    #[test]
    fn test_reaction_apply_reframes_stereo_atom_modification(
        old in 0..StereoKind::Tetrahedral.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
    ) {
        let new = 1 - old;
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
            AtomForm::from_element(Element::I),
        ];
        let bonds: Vec<(AtomId, AtomId, BondForm)> = (1..=4)
            .map(|ligand| (AtomId(0), AtomId(ligand), BondForm::from_order(1)))
            .collect();
        let rule_frame: Vec<StereoLigand> = (1..=4)
            .map(|ligand| StereoLigand::new(AtomId(ligand), StereoLigandKind::Atom))
            .collect();
        let old_form = StereoAtomForm::new(StereoKind::Tetrahedral, old);
        let new_form = StereoAtomForm::new(StereoKind::Tetrahedral, new);
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(AtomId(0), rule_frame.clone(), old_form.clone())],
            ..Default::default()
        });
        let reaction = Reaction::new(
            lhs,
            Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::ModifyField {
                id: StereoAtomId(0),
                change: StereoAtomFieldChange::Configuration {
                    old: old_form.configuration,
                    new: new_form.configuration,
                },
            })]),
        );
        let host_frame = permutation.act(&rule_frame);
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(
                AtomId(0),
                host_frame.clone(),
                StereoAtomForm::new(StereoKind::Tetrahedral, old).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_atoms: vec![(
                AtomId(0),
                host_frame,
                StereoAtomForm::new(StereoKind::Tetrahedral, new).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error:?}")))?
            .collect::<Result<_, _>>()
            .map_err(|error| TestCaseError::fail(format!("application failed: {error:?}")))?;

        prop_assert_eq!(products, vec![expected]);
    }

    #[test]
    fn test_reaction_apply_reframes_stereo_atom_removal(
        coset in 0..StereoKind::Tetrahedral.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
    ) {
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
            AtomForm::from_element(Element::I),
        ];
        let bonds: Vec<(AtomId, AtomId, BondForm)> = (1..=4)
            .map(|ligand| (AtomId(0), AtomId(ligand), BondForm::from_order(1)))
            .collect();
        let rule_frame: Vec<StereoLigand> = (1..=4)
            .map(|ligand| StereoLigand::new(AtomId(ligand), StereoLigandKind::Atom))
            .collect();
        let rule_attributes = StereoAtomForm::new(StereoKind::Tetrahedral, coset);
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(AtomId(0), rule_frame.clone(), rule_attributes.clone())],
            ..Default::default()
        });
        let reaction = Reaction::new(
            lhs,
            Deltas::from_iter([Delta::StereoAtom(StereoAtomDelta::Remove {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: rule_frame.clone(),
                attributes: rule_attributes,
            })]),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_atoms: vec![(
                AtomId(0),
                permutation.act(&rule_frame),
                StereoAtomForm::new(StereoKind::Tetrahedral, coset).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error:?}")))?
            .collect::<Result<_, _>>()
            .map_err(|error| TestCaseError::fail(format!("application failed: {error:?}")))?;

        prop_assert_eq!(products, vec![expected]);
    }

    #[test]
    fn test_reaction_apply_reframes_stereo_bond_modification(
        old in 0..StereoKind::CisTrans.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::CisTrans),
    ) {
        let new = 1 - old;
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
            AtomForm::from_element(Element::I),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(2)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(0), AtomId(3), BondForm::from_order(1)),
            (AtomId(1), AtomId(4), BondForm::from_order(1)),
            (AtomId(1), AtomId(5), BondForm::from_order(1)),
        ];
        let rule_frame: Vec<StereoLigand> = (2..=5)
            .map(|ligand| StereoLigand::new(AtomId(ligand), StereoLigandKind::Atom))
            .collect();
        let old_form = StereoBondForm::new(StereoKind::CisTrans, old);
        let new_form = StereoBondForm::new(StereoKind::CisTrans, new);
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(BondId(0), rule_frame.clone(), old_form.clone())],
            ..Default::default()
        });
        let reaction = Reaction::new(
            lhs,
            Deltas::from_iter([Delta::StereoBond(StereoBondDelta::ModifyField {
                id: StereoBondId(0),
                change: StereoBondFieldChange::Configuration {
                    old: old_form.configuration,
                    new: new_form.configuration,
                },
            })]),
        );
        let host_frame = permutation.act(&rule_frame);
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(
                BondId(0),
                host_frame.clone(),
                StereoBondForm::new(StereoKind::CisTrans, old).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_bonds: vec![(
                BondId(0),
                host_frame,
                StereoBondForm::new(StereoKind::CisTrans, new).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error:?}")))?
            .collect::<Result<_, _>>()
            .map_err(|error| TestCaseError::fail(format!("application failed: {error:?}")))?;

        prop_assert_eq!(products, vec![expected]);
    }

    #[test]
    fn test_reaction_apply_reframes_stereo_bond_removal(
        coset in 0..StereoKind::CisTrans.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::CisTrans),
    ) {
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
            AtomForm::from_element(Element::I),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(2)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(0), AtomId(3), BondForm::from_order(1)),
            (AtomId(1), AtomId(4), BondForm::from_order(1)),
            (AtomId(1), AtomId(5), BondForm::from_order(1)),
        ];
        let rule_frame: Vec<StereoLigand> = (2..=5)
            .map(|ligand| StereoLigand::new(AtomId(ligand), StereoLigandKind::Atom))
            .collect();
        let rule_attributes = StereoBondForm::new(StereoKind::CisTrans, coset);
        let lhs = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(BondId(0), rule_frame.clone(), rule_attributes.clone())],
            ..Default::default()
        });
        let reaction = Reaction::new(
            lhs,
            Deltas::from_iter([Delta::StereoBond(StereoBondDelta::Remove {
                id: StereoBondId(0),
                site: BondId(0),
                ligands: rule_frame.clone(),
                attributes: rule_attributes,
            })]),
        );
        let host = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(
                BondId(0),
                permutation.act(&rule_frame),
                StereoBondForm::new(StereoKind::CisTrans, coset).apply(permutation).expect("the permutation is a parent-group action of the form's kind"),
            )],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        });
        let products: Vec<Molecule> = reaction
            .apply(
                &host,
                MATCH_CONFIG,
            )
            .map_err(|error| TestCaseError::fail(format!("application precondition: {error:?}")))?
            .collect::<Result<_, _>>()
            .map_err(|error| TestCaseError::fail(format!("application failed: {error:?}")))?;

        prop_assert_eq!(products, vec![expected]);
    }

    /// Stage 2 virtual-ligand `#h`/`#n` compatibility on a retained `StereoAtom` is invariant
    /// under arbitrary stereo-frame permutations and agrees across all supplied-match, iterator,
    /// prepared-reaction, and `React` entry points.
    #[test]
    fn test_reaction_apply_stereo_atom_virtual_ligands_frame_invariance(
        host_h in 0_i64..=2,
        host_n in 0_i64..=2,
        mask in 1_u8..=7,
        new_h in prop::option::of(virtual_count_form_strategy()),
        new_n in prop::option::of(virtual_count_form_strategy()),
        coset in 0..StereoKind::Tetrahedral.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::Tetrahedral),
    ) {
        let virtual_kinds = virtual_ligand_subset_from_mask(mask);
        let mut base_ligands: Vec<StereoLigand> = (1..=(4 - virtual_kinds.len() as u32))
            .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
            .collect();
        base_ligands.extend(
            virtual_kinds
                .iter()
                .map(|&kind| StereoLigand::new(AtomId(0), kind)),
        );
        let host_frame = permutation.act(&base_ligands);
        let host_stereo = StereoAtomForm::new(StereoKind::Tetrahedral, coset)
            .apply(permutation)
            .expect("tetrahedral frame permutation is valid");
        let mut host_entries = MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(host_h)
                    .with_lone_pairs(host_n),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
                AtomForm::from_element(Element::Br),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(AtomId(0), host_frame, host_stereo)],
            ..Default::default()
        };
        let host = Molecule::from_entries(host_entries.clone());

        let mut rule_atom = AtomForm::from_element(Element::C);
        let mut deltas = Vec::new();
        if let Some(ref target_h) = new_h {
            let old_h = if matches!(target_h, NumForm::Undetermined) {
                NumForm::Lit(host_h)
            } else {
                NumForm::Undetermined
            };
            rule_atom.implicit_hydrogens = old_h.clone();
            deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: old_h,
                    new: target_h.clone(),
                },
            }));
        }
        if let Some(ref target_n) = new_n {
            let old_n = if matches!(target_n, NumForm::Undetermined) {
                NumForm::Lit(host_n)
            } else {
                NumForm::Undetermined
            };
            rule_atom.lone_pairs = old_n.clone();
            deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::LonePairs {
                    old: old_n,
                    new: target_n.clone(),
                },
            }));
        }
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![rule_atom],
                ..Default::default()
            }),
            Deltas::from_iter(deltas),
        );
        let occurrence = MoleculeCorrespondence::new(
            Correspondence::from_images(&[AtomId(0)], 4),
            Correspondence::new(vec![], 0, 3).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 0, 1).unwrap(),
            Correspondence::empty(),
        );

        let host_h_form = NumForm::Lit(host_h);
        let host_n_form = NumForm::Lit(host_n);
        let h_changed = new_h.as_ref().is_some_and(|new| !host_h_form.normalized_eq(new));
        let n_changed = new_n.as_ref().is_some_and(|new| !host_n_form.normalized_eq(new));
        let post_h = new_h.as_ref().unwrap_or(&host_h_form);
        let post_n = new_n.as_ref().unwrap_or(&host_n_form);
        let expected_applicable = (!h_changed && !n_changed)
            || virtual_ligands_compatible_with_counts(&virtual_kinds, post_h, post_n);
        let expected = expected_applicable.then(|| {
            if let Some(ref target_h) = new_h {
                host_entries.atoms[0].implicit_hydrogens = target_h.clone();
            }
            if let Some(ref target_n) = new_n {
                host_entries.atoms[0].lone_pairs = target_n.clone();
            }
            Molecule::from_entries(host_entries)
        });

        prop_assert_eq!(reaction.apply_at(&host, &occurrence), Ok(expected.clone()));
        prop_assert_eq!(
            reaction
                .tracked_apply_at(&host, &occurrence)
                .map(|applied| applied.map(|(product, _)| product)),
            Ok(expected.clone())
        );
        prop_assert_eq!(
            reaction
                .apply_at_to_reaction(&host, &occurrence)
                .map(|applied| applied.map(|r| r.to_reaction_span().unwrap().rhs())),
            Ok(expected.clone())
        );
        prop_assert_eq!(
            reaction
                .apply_at_to_reaction_span(&host, &occurrence)
                .map(|applied| applied.map(|span| span.rhs())),
            Ok(expected.clone())
        );

        let expected_products: Vec<Molecule> = expected.into_iter().collect();
        let applied: Vec<Molecule> = reaction
            .apply(&host, MATCH_CONFIG)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        let tracked: Vec<Molecule> = reaction
            .tracked_apply(&host, MATCH_CONFIG)
            .unwrap()
            .map(|item| item.map(|(product, _)| product))
            .collect::<Result<_, _>>()
            .unwrap();
        let realized: Vec<Molecule> = reaction
            .apply_to_reaction(&host, MATCH_CONFIG)
            .unwrap()
            .map(|item| item.map(|r| r.to_reaction_span().unwrap().rhs()))
            .collect::<Result<_, _>>()
            .unwrap();
        let spans: Vec<Molecule> = reaction
            .apply_to_reaction_span(&host, MATCH_CONFIG)
            .unwrap()
            .map(|item| item.map(|span| span.rhs()))
            .collect::<Result<_, _>>()
            .unwrap();
        let prepared: Vec<Molecule> = PreparedReaction::new(&reaction, MATCH_CONFIG)
            .unwrap()
            .apply(&host)
            .collect::<Result<_, _>>()
            .unwrap();
        let reacted: Vec<Vec<Molecule>> = host
            .react(&reaction, MATCH_CONFIG)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();

        prop_assert_eq!(&applied, &expected_products);
        prop_assert_eq!(&tracked, &expected_products);
        prop_assert_eq!(&realized, &expected_products);
        prop_assert_eq!(&spans, &expected_products);
        prop_assert_eq!(&prepared, &expected_products);
        prop_assert_eq!(
            reacted,
            expected_products
                .into_iter()
                .map(|product| product.split())
                .collect::<Vec<_>>()
        );
    }

    /// Stage 2 virtual-ligand `#h`/`#n` compatibility on a retained `StereoBond` is invariant
    /// under arbitrary stereo-bond frame permutations (including whole-block swaps) and agrees
    /// across all application entry points.
    #[test]
    fn test_reaction_apply_stereo_bond_virtual_ligands_frame_invariance(
        host_h in 0_i64..=2,
        host_n in 0_i64..=2,
        mask in 1_u8..=6,
        new_h in prop::option::of(virtual_count_form_strategy()),
        new_n in prop::option::of(virtual_count_form_strategy()),
        coset in 0..StereoKind::CisTrans.count() as u32,
        permutation in stereo_frame_permutation_strategy(StereoKind::CisTrans),
    ) {
        let virtual_kinds = virtual_ligand_subset_from_mask(mask);
        let mut block_a: Vec<StereoLigand> = virtual_kinds
            .iter()
            .map(|&kind| StereoLigand::new(AtomId(0), kind))
            .collect();
        if block_a.len() == 1 {
            block_a.push(StereoLigand::new(AtomId(2), StereoLigandKind::Atom));
        }
        let mut base_ligands = block_a;
        base_ligands.push(StereoLigand::new(AtomId(3), StereoLigandKind::Atom));
        base_ligands.push(StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen));
        let host_frame = permutation.act(&base_ligands);
        let host_stereo = StereoBondForm::new(StereoKind::CisTrans, coset)
            .apply(permutation)
            .expect("cis-trans frame permutation is valid");
        let mut host_entries = MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C)
                    .with_implicit_hydrogens(host_h)
                    .with_lone_pairs(host_n),
                AtomForm::from_element(Element::N).with_implicit_hydrogens(1),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(2)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(1), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_bonds: vec![(BondId(0), host_frame, host_stereo)],
            ..Default::default()
        };
        let host = Molecule::from_entries(host_entries.clone());

        let mut rule_atom = AtomForm::from_element(Element::C);
        let mut deltas = Vec::new();
        if let Some(ref target_h) = new_h {
            let old_h = if matches!(target_h, NumForm::Undetermined) {
                NumForm::Lit(host_h)
            } else {
                NumForm::Undetermined
            };
            rule_atom.implicit_hydrogens = old_h.clone();
            deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: old_h,
                    new: target_h.clone(),
                },
            }));
        }
        if let Some(ref target_n) = new_n {
            let old_n = if matches!(target_n, NumForm::Undetermined) {
                NumForm::Lit(host_n)
            } else {
                NumForm::Undetermined
            };
            rule_atom.lone_pairs = old_n.clone();
            deltas.push(Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::LonePairs {
                    old: old_n,
                    new: target_n.clone(),
                },
            }));
        }
        let reaction = Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![rule_atom],
                ..Default::default()
            }),
            Deltas::from_iter(deltas),
        );
        let occurrence = MoleculeCorrespondence::new(
            Correspondence::from_images(&[AtomId(0)], 4),
            Correspondence::new(vec![], 0, 3).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 0, 1).unwrap(),
        );

        let host_h_form = NumForm::Lit(host_h);
        let host_n_form = NumForm::Lit(host_n);
        let h_changed = new_h.as_ref().is_some_and(|new| !host_h_form.normalized_eq(new));
        let n_changed = new_n.as_ref().is_some_and(|new| !host_n_form.normalized_eq(new));
        let post_h = new_h.as_ref().unwrap_or(&host_h_form);
        let post_n = new_n.as_ref().unwrap_or(&host_n_form);
        let expected_applicable = (!h_changed && !n_changed)
            || virtual_ligands_compatible_with_counts(&virtual_kinds, post_h, post_n);
        let expected = expected_applicable.then(|| {
            if let Some(ref target_h) = new_h {
                host_entries.atoms[0].implicit_hydrogens = target_h.clone();
            }
            if let Some(ref target_n) = new_n {
                host_entries.atoms[0].lone_pairs = target_n.clone();
            }
            Molecule::from_entries(host_entries)
        });

        prop_assert_eq!(reaction.apply_at(&host, &occurrence), Ok(expected.clone()));
        prop_assert_eq!(
            reaction
                .tracked_apply_at(&host, &occurrence)
                .map(|applied| applied.map(|(product, _)| product)),
            Ok(expected.clone())
        );
        prop_assert_eq!(
            reaction
                .apply_at_to_reaction(&host, &occurrence)
                .map(|applied| applied.map(|r| r.to_reaction_span().unwrap().rhs())),
            Ok(expected.clone())
        );
        prop_assert_eq!(
            reaction
                .apply_at_to_reaction_span(&host, &occurrence)
                .map(|applied| applied.map(|span| span.rhs())),
            Ok(expected.clone())
        );

        let expected_products: Vec<Molecule> = expected.into_iter().collect();
        let applied: Vec<Molecule> = reaction
            .apply(&host, MATCH_CONFIG)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        let prepared: Vec<Molecule> = PreparedReaction::new(&reaction, MATCH_CONFIG)
            .unwrap()
            .apply(&host)
            .collect::<Result<_, _>>()
            .unwrap();
        let reacted: Vec<Vec<Molecule>> = host
            .react(&reaction, MATCH_CONFIG)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();

        prop_assert_eq!(&applied, &expected_products);
        prop_assert_eq!(&prepared, &expected_products);
        prop_assert_eq!(
            reacted,
            expected_products
                .into_iter()
                .map(|product| product.split())
                .collect::<Vec<_>>()
        );
    }
}
