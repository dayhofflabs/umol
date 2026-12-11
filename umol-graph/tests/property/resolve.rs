//! Forward atom completion and search-independence of aromatic completion selection.
//!
//! Completion checks resolve against independent atom states for carbon/radical/isotope
//! chains and mixed-element chains with charges, lone pairs, and localized bonds. The
//! input leaves electron fields undetermined; both valence sources and tie-breaks must
//! produce the expected complete molecule.
//! With a terminal wildcard, admission preserves that atom and completes the same neighbors.
//! Literal element and bond-order assignments are checked against the partial result, including
//! aromatic contributions, stereo frames, and assertions discharged by a relation.
//! The four aggregate entry points agree on outcomes, reports, and rollback for ring
//! skeletons and carbons with competing valence completions.
//!
//! Valence discharge compares complete outputs for independent NH3/BH3 pairs,
//! with or without a dative bond, literal or set-valued assertions, and complete
//! or undetermined electron fields. Both valence sources remove entailed assertions,
//! retain zero-pair assertions without dative incidence, and are idempotent.
//!
//! Aromatic discharge is checked against independently assembled results for
//! separate or linked benzene rings with mixed stored and newly added systems.
//! Entailed assertions are removed beside stored and new systems; unrelated keys
//! and negative linking-bond assertions survive. Resolution is idempotent.
//! Standalone aromaticity preserves #v; aggregate resolution discharges it.
//!
//! Added aromatic systems agree with the input atom evidence and contain no bond
//! asserting non-aromaticity. The skeleton domain retains open, contradictory,
//! and stored-system cases. A second rendering supplies complete carbon atoms
//! with one-electron contributions while preserving topology and bond assertions,
//! so successful additions are exercised independently of atom completion.
//!
//! Stored-system preservation compares resolution with and without the stored first ring.
//! One- and two-ring skeletons carry matching literal evidence and varied neighbouring
//! contributions. If whole-molecule perception cannot reproduce that ring, Error rejects
//! it during planning; Keep preserves it, and all determined results retain integrity.
//! This relation checks stored-system handling, not the shared perception algorithm.
//!
//! Under wildcard admission, stereo discharge is checked against independent results for mixtures of stored
//! and newly added tetrahedral and cis-trans entities with literal or open configurations.
//! Strict requires every site to have a stored literal coset.
//! Bearer hydrogen and lone-pair counts are explicit; unrelated inherent fields remain open.
//! Existing assertions and unrelated keys are preserved, and resolution is idempotent.
//!
//! Skeleton properties compare each determined standalone or composite result's exact
//! remaining assertions with those realized by its additions and completions. SMILES and
//! MOL renderings that resolve under Error policies discharge positive aromatic and stereo
//! assertions while retaining negative aromatic assertions without a supporting relation.
//! Projection followed by resolution reproduces the systems modulo participant frames
//! and removes the assertions written by projection under the same chemistry model.
//!
//! Search independence compares full and pruned depth-first enumeration through
//! Resolver::resolve_with_report, including contradictions and complete reports.
//! The domain uses one- and two-ring skeletons with undetermined hydrogen counts,
//! up to three varied C/N/O/S sites, and optional non-aromatic linking or ring bonds.
//! Both failure policies and tie-breaks are exercised under Hückel, HMO, and Clar.
//! The small number of flexible sites keeps both searches within their call bound;
//! no outcomes are discarded. The algorithms share perception and selection, so
//! this property specifically checks pruning soundness rather than those stages.

use std::collections::BTreeSet;
use std::mem;

use proptest::prelude::*;
use proptest::test_runner::TestCaseResult;
use umol_chem::element::Element;
use umol_graph::ops::aromaticity::{AromaticityContradiction, AromaticityInconsistency};
use umol_graph::ops::model::{
    AromaticityModel, AromaticityRule, AromaticityTieBreak, ChemistryModel, ElementScope,
    RingLimits, StereoModel, ValenceModel, ValenceTieBreak,
};
use umol_graph::ops::resolve::{
    AromaticityFailurePolicy, AromaticityResolveConfig, AromaticityResolver,
    AtomSelectionAlgorithm, IsotopePolicy, ProjectFlags, ResolveConfig, Resolver, StereoResolver,
    WildcardPolicy,
};
use umol_graph_ir::ir::{
    AromaticSystemForm, AromaticSystemId, AromaticValenceForm, AtomConstraintForm,
    AtomConstraintKey, AtomForm, AtomId, BondConstraintForm, BondConstraintKey, BondForm, BondId,
    BooleanForm, CisTransStereoForm, Constraint, DativeBondForm, ElectronCountsForm, ElementForm,
    IsotopeMassForm, Lattice, Molecule, MoleculeConstraint, MoleculeEntries, Normalize, NumForm,
    Reframe, RollbackMethod, StereoAtomForm, StereoBondForm, StereoCoset, StereoKind, StereoLigand,
    StereoLigandKind, TetrahedralStereoForm, TryIntoIr, UnpairedElectronsForm,
};
use umol_graph_ir::{atom_dsl, bond_dsl, mol_dsl_concrete};
use umol_io::ctfile::parser::parse_mol_to_ir;
use umol_io::smiles::Smiles;
use umol_utils::solution::Solution;

use crate::strategies::{
    aromatic_skeleton, atom_selection_skeleton, publication_molecule, stored_aromatic_skeleton,
};

proptest! {
    #[test]
    fn test_aromaticity_resolver_resolve_stored_aromatic_systems(input in stored_aromatic_skeleton()) {
        let model = AromaticityModel::daylight();
        let resolver = |failure| AromaticityResolver::with_config(&model, AromaticityResolveConfig {
            aromatic_valence_failure: AromaticityFailurePolicy::Keep,
            aromatic_system_failure: failure,
            ..Default::default()
        });
        let without_stored = Molecule::from_entries(MoleculeEntries {
            atoms: input.atoms().iter().map(|atom| atom.attributes().clone()).collect(),
            bonds: input.bonds().iter().map(|bond| {
                let [a, b] = bond.atom_ids(); (a, b, bond.attributes().clone())
            }).collect(),
            ..Default::default()
        });
        let Solution::Determined(perceived) = resolver(AromaticityFailurePolicy::Keep).resolve(without_stored).unwrap() else {
            return Err(TestCaseError::fail("literal Hueckel perception must be determined under Keep"));
        };
        let stored_members: BTreeSet<_> = input.aromatic_system(AromaticSystemId(0)).atom_ids().collect();
        let reproduced = perceived.aromatic_systems().iter().any(|aromatic_system| {
            aromatic_system.atom_ids().collect::<BTreeSet<_>>() == stored_members
        });
        for failure in [AromaticityFailurePolicy::Error, AromaticityFailurePolicy::Keep] {
            let resolver = resolver(failure);
            let outcome = resolver.resolve(input.clone()).unwrap();
            if !reproduced && failure == AromaticityFailurePolicy::Error {
                prop_assert_eq!(outcome, Solution::Contradictory(AromaticityContradiction::Inconsistency(
                    AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }
                )));
                let mut unchanged = input.clone();
                prop_assert_eq!(resolver.resolve_into(&mut unchanged).unwrap(), Solution::Contradictory(
                    AromaticityContradiction::Inconsistency(AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) })
                ));
                prop_assert_eq!(unchanged, input.clone());
            } else {
                let Solution::Determined(output) = outcome else {
                    return Err(TestCaseError::fail("reproducible or retained stored system must resolve"));
                };
                prop_assert_eq!(output.clone().edit().finish(), Ok(output.clone()));
                prop_assert_eq!(output.aromatic_system(AromaticSystemId(0)).atom_ids().collect::<Vec<_>>(),
                    input.aromatic_system(AromaticSystemId(0)).atom_ids().collect::<Vec<_>>());
                prop_assert_eq!(output.aromatic_system(AromaticSystemId(0)).attributes(), input.aromatic_system(AromaticSystemId(0)).attributes());
                let mut expected_aromatic_systems = vec![(
                    input.aromatic_system(AromaticSystemId(0)).atom_ids().collect::<Vec<_>>(),
                    input.aromatic_system(AromaticSystemId(0)).attributes().clone(),
                )];
                expected_aromatic_systems.extend(perceived.aromatic_systems().iter()
                    .filter(|aromatic_system| aromatic_system.atom_ids().all(|atom| !stored_members.contains(&atom)))
                    .map(|aromatic_system| (aromatic_system.atom_ids().collect::<Vec<_>>(), aromatic_system.attributes().clone())));
                prop_assert_eq!(output.aromatic_systems().iter().map(|aromatic_system|
                    (aromatic_system.atom_ids().collect::<Vec<_>>(), aromatic_system.attributes().clone())
                ).collect::<Vec<_>>(), expected_aromatic_systems);
                let mut in_place = input.clone();
                prop_assert_eq!(resolver.resolve_into(&mut in_place), Ok(Solution::Determined(())));
                prop_assert_eq!(in_place, output);
            }
        }
    }
}

proptest! {
    #[test]
    fn test_resolver_resolve_valence(
        pairs in prop::collection::vec((any::<bool>(), any::<bool>(), any::<bool>()), 1..5),
    ) {
        let mut source = MoleculeEntries::default();
        let mut expected = MoleculeEntries::default();
        for (dative, concrete, set) in pairs {
            let donor = AtomId::from(source.atoms.len());
            let acceptor = AtomId::from(source.atoms.len() + 1);
            let mut atoms = vec![
                atom_dsl!("N#i=#c0#h3#n0#u0#s"),
                atom_dsl!("B#i=#c0#h3#n0#u0#s"),
            ];
            if !dative {
                atoms[0].lone_pairs = NumForm::Lit(1);
                for atom in &mut atoms {
                    atom.constraints.set(AtomConstraintForm::DonatedPairs(NumForm::Lit(0)));
                    atom.constraints.set(AtomConstraintForm::AcceptedPairs(NumForm::Lit(0)));
                }
            }
            let mut asserted = atoms.clone();
            for (position, atom) in asserted.iter_mut().enumerate() {
                atom.constraints.set(AtomConstraintForm::Valence(
                    if set { NumForm::lit_set([0, 1]) } else { NumForm::Lit(0) }));
                if dative {
                    atom.constraints.set(AtomConstraintForm::DonatedPairs(
                        if set { NumForm::lit_set([0, 1]) } else { NumForm::Lit(i64::from(position == 0)) }));
                    atom.constraints.set(AtomConstraintForm::AcceptedPairs(
                        if set { NumForm::lit_set([0, 1]) } else { NumForm::Lit(i64::from(position == 1)) }));
                }
                if !concrete {
                    atom.lone_pairs = NumForm::Undetermined;
                    atom.unpaired_electrons = UnpairedElectronsForm::default();
                }
            }
            source.atoms.extend(asserted);
            expected.atoms.extend(atoms);
            if dative {
                let bond = (vec![donor], acceptor, DativeBondForm::from_order(1));
                source.dative.push(bond.clone());
                expected.dative.push(bond);
            }
        }
        let source = Molecule::from_entries(source);
        let expected = Molecule::from_entries(expected);
        for valence in [ValenceModel::smiles(), ValenceModel::default()] {
            let model = ChemistryModel { valence, ..Default::default() };
            let resolver = Resolver::new(&model);
            prop_assert_eq!(resolver.resolve(source.clone()), Ok(Solution::Determined(expected.clone())));
            for rollback in [RollbackMethod::Clone, RollbackMethod::Journal] {
                let mut actual = source.clone();
                prop_assert_eq!(resolver.resolve_into(&mut actual, rollback), Ok(Solution::Determined(())));
                prop_assert_eq!(&actual, &expected);
            }
            prop_assert_eq!(resolver.resolve(expected.clone()), Ok(Solution::Determined(expected.clone())));
        }
    }

    #[test]
    fn test_stereo_resolver_resolve_discharge(
        sites in prop::collection::vec((any::<bool>(), any::<bool>(), 0u32..3), 1..5),
    ) {
        let mut source = MoleculeEntries::default();
        let mut expected = MoleculeEntries::default();
        let mut added_atoms = Vec::new();
        let mut added_bonds = Vec::new();
        let mut open = false;
        for (cis_trans, stored, coset) in sites {
            open |= !stored || coset == 2;
            let coset = if coset == 2 { StereoCoset::Undetermined } else { StereoCoset::Lit(coset) };
            let offset = source.atoms.len();
            let a = AtomId::from(offset);
            let b = AtomId::from(offset + 1);
            let c = AtomId::from(offset + 2);
            let d = AtomId::from(offset + 3);
            let mut atoms = if cis_trans {
                vec![atom_dsl!("C#h#n0"), atom_dsl!("C#h#n0"), atom_dsl!("F"), atom_dsl!("Cl")]
            } else {
                vec![atom_dsl!("C#h#n0"), atom_dsl!("F"), atom_dsl!("Cl"), atom_dsl!("Br")]
            };
            atoms[0].constraints.set(AtomConstraintForm::Valence(NumForm::Lit(3)));
            let mut bonds = if cis_trans {
                vec![(a, b, bond_dsl!("2#R!")), (a, c, bond_dsl!("1")), (b, d, bond_dsl!("1"))]
            } else {
                vec![(a, b, bond_dsl!("1#R!")), (a, c, bond_dsl!("1")), (a, d, bond_dsl!("1"))]
            };
            let expected_atoms = atoms.clone();
            let expected_bonds = bonds.clone();
            if cis_trans {
                let assertion = BondConstraintForm::CisTransStereo(
                    CisTransStereoForm::Stereo);
                bonds[0].2.constraints.set(assertion.clone());
                let entity = (BondId::from(source.bonds.len()), vec![
                    StereoLigand::new(c, StereoLigandKind::Atom),
                    StereoLigand::new(a, StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(d, StereoLigandKind::Atom),
                    StereoLigand::new(b, StereoLigandKind::ImplicitHydrogen),
                ], StereoBondForm::new(StereoKind::CisTrans, if stored { coset.clone() } else { StereoCoset::Undetermined }));
                if stored {
                    source.stereo_bonds.push(entity.clone());
                    expected.stereo_bonds.push(entity);
                } else { added_bonds.push(entity); }
            } else {
                let assertion = AtomConstraintForm::TetrahedralStereo(
                    TetrahedralStereoForm::Stereo);
                atoms[0].constraints.set(assertion.clone());
                let entity = (a, vec![
                    StereoLigand::new(b, StereoLigandKind::Atom),
                    StereoLigand::new(c, StereoLigandKind::Atom),
                    StereoLigand::new(d, StereoLigandKind::Atom),
                    StereoLigand::new(a, StereoLigandKind::ImplicitHydrogen),
                ], StereoAtomForm::new(StereoKind::Tetrahedral, if stored { coset.clone() } else { StereoCoset::Undetermined }));
                if stored {
                    source.stereo_atoms.push(entity.clone());
                    expected.stereo_atoms.push(entity);
                } else { added_atoms.push(entity); }
            }
            source.atoms.extend(atoms);
            source.bonds.extend(bonds);
            expected.atoms.extend(expected_atoms);
            expected.bonds.extend(expected_bonds);
        }
        expected.stereo_atoms.extend(added_atoms);
        expected.stereo_bonds.extend(added_bonds);
        let mut molecule = Molecule::from_entries(source);
        let expected = Molecule::from_entries(expected);
        let strict = StereoResolver::new(&StereoModel::default());
        let mut strict_input = molecule.clone();
        if open {
            prop_assert_eq!(strict.resolve(molecule.clone()), Solution::Underdetermined(()));
            prop_assert_eq!(strict.resolve_into(&mut strict_input), Solution::Underdetermined(()));
            prop_assert_eq!(&strict_input, &molecule);
        } else {
            prop_assert_eq!(strict.resolve(molecule.clone()), Solution::Determined(expected.clone()));
            prop_assert_eq!(strict.resolve_into(&mut strict_input), Solution::Determined(()));
            prop_assert_eq!(&strict_input, &expected);
        }
        let resolver = StereoResolver::with_config(&StereoModel::default(), Default::default(), WildcardPolicy::Admit);
        prop_assert_eq!(resolver.resolve(molecule.clone()), Solution::Determined(expected.clone()));
        prop_assert_eq!(resolver.resolve_into(&mut molecule), Solution::Determined(()));
        prop_assert_eq!(&molecule, &expected);
        prop_assert_eq!(resolver.resolve(molecule), Solution::Determined(expected));
    }

    #[test]
    fn test_aromaticity_resolver_resolve_discharge(
        rings in prop::collection::vec((any::<bool>(), 0u8..3), 1..5),
        linked in any::<bool>(),
    ) {
        let mut source = MoleculeEntries::default();
        let mut expected = MoleculeEntries::default();
        let mut additions = Vec::new();
        for (ring, &(stored, bond_assertions)) in rings.iter().enumerate() {
            let offset = ring * 6;
            for position in 0..6 {
                let degree = 2 + i64::from(linked
                    && ((position == 0 && ring > 0)
                        || (position == 3 && ring + 1 < rings.len())));
                let mut atom = atom_dsl!("C#i=#c0#n0#u0#s");
                atom.implicit_hydrogens = NumForm::Lit(3 - degree);
                atom.constraints.set(AtomConstraintForm::Valence(NumForm::Lit(degree)));
                let mut asserted = atom.clone();
                asserted.constraints.set(AtomConstraintForm::AromaticValence(
                    AromaticValenceForm::Aromatic(NumForm::Lit(1))));
                expected.atoms.push(atom);
                source.atoms.push(asserted);

                let a = AtomId::from(offset + position);
                let b = AtomId::from(offset + (position + 1) % 6);
                let bond = bond_dsl!("1#c0#u0#s#R+");
                let mut asserted = bond.clone();
                if bond_assertions != 0 {
                    asserted.constraints.set(BondConstraintForm::Aromatic(
                        if bond_assertions == 1 { BooleanForm::Undetermined }
                        else { BooleanForm::Lit(true) }
                    ));
                }
                expected.bonds.push((a, b, bond));
                source.bonds.push((a, b, asserted));
            }
            let aromatic_system = ((offset..offset + 6).map(AtomId::from).collect(), AromaticSystemForm {
                electrons: ElectronCountsForm::Lit(vec![1; 6]),
                charge: NumForm::Lit(0),
                unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                constraints: Default::default(),
            });
            if stored {
                source.aromatic.push(aromatic_system.clone());
                expected.aromatic.push(aromatic_system);
            } else {
                additions.push(aromatic_system);
            }
            if linked && ring > 0 {
                let a = AtomId::from(offset - 3);
                let b = AtomId::from(offset);
                let bond = bond_dsl!("1#c0#u0#s");
                let mut asserted = bond.clone();
                asserted.constraints.set(BondConstraintForm::Aromatic(BooleanForm::Lit(false)));
                source.bonds.push((a, b, asserted.clone()));
                expected.bonds.push((a, b, asserted));
            }
        }
        expected.aromatic.extend(additions);
        let constraint = Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None, sum: NumForm::Lit(1),
        });
        source.constraints.push(constraint.clone());
        expected.constraints.push(constraint);
        let mut molecule = Molecule::from_entries(source);
        let mut composite_expected = expected.clone();
        for atom in &mut composite_expected.atoms {
            atom.constraints.remove(AtomConstraintKey::Valence);
        }
        let composite_expected = Molecule::from_entries(composite_expected);
        let expected = Molecule::from_entries(expected);
        let resolver = AromaticityResolver::new(&AromaticityModel::daylight());
        let model = ChemistryModel::default();
        let composite = Resolver::new(&model);
        prop_assert_eq!(composite.resolve(molecule.clone()), Ok(Solution::Determined(composite_expected.clone())));
        let mut borrowed = molecule.clone();
        prop_assert_eq!(composite.resolve_into(&mut borrowed, RollbackMethod::Journal), Ok(Solution::Determined(())));
        prop_assert_eq!(borrowed, composite_expected);
        prop_assert_eq!(resolver.resolve(molecule.clone()), Ok(Solution::Determined(expected.clone())));
        prop_assert_eq!(resolver.resolve_into(&mut molecule), Ok(Solution::Determined(())));
        prop_assert_eq!(&molecule, &expected);
        prop_assert_eq!(resolver.resolve(molecule), Ok(Solution::Determined(expected)));
    }

    #[test]
    fn test_resolver_resolve_discharge(
        skeleton in aromatic_skeleton(),
        typing in any::<bool>(),
    ) {
        let raw = skeleton.molecule();
        let mut editor = raw.clone().edit();
        for atom in raw.atoms().iter() {
            let degree = atom.neighbors().count() as i64;
            let mut target = editor.atom_mut(atom.id());
            let constraints = &mut target.attributes_mut().constraints;
            constraints.set(AtomConstraintForm::Valence(NumForm::Lit(degree)));
            constraints.set(AtomConstraintForm::Degree(NumForm::Lit(degree + 1)));
        }
        editor.constraints_mut().push(Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None, sum: NumForm::Lit(1),
        }));
        let input = editor.finish().unwrap();
        let mut model = ChemistryModel {
            valence: if typing { ValenceModel::default() } else { ValenceModel::smiles() },
            ..ChemistryModel::default()
        };
        model.valence.tie_break = ValenceTieBreak::MostSaturated;
        let resolver = Resolver::with_config(&model, ResolveConfig {
            isotope: IsotopePolicy::Natural, ..ResolveConfig::default()
        });
        let mut results = Vec::new();
        if let Ok(Solution::Determined(output)) = resolver.aromaticity.resolve(input.clone()) {
            results.push((true, false, false, output));
        }
        if let Solution::Determined(output) = resolver.stereo.resolve(input.clone()) {
            results.push((false, true, false, output));
        }
        if let Ok(Solution::Determined(output)) = resolver.resolve(input.clone()) {
            results.push((true, true, true, output));
        }
        for (aromatic, stereo, completes_atoms, output) in results {
            prop_assert_eq!(output.raw_constraints(), input.raw_constraints());
            let aromatic_members: BTreeSet<_> = output.aromatic_systems().iter()
                .flat_map(|aromatic_system| aromatic_system.atom_ids()).collect();
            let stereo_atoms: BTreeSet<_> = output.stereo_atoms().iter()
                .map(|site| site.site_id()).collect();
            let stereo_bonds: BTreeSet<_> = output.stereo_bonds().iter()
                .map(|site| site.site_id()).collect();
            for atom in input.atoms().iter() {
                let mut expected = atom.attributes().constraints.clone();
                if aromatic && aromatic_members.contains(&atom.id()) {
                    expected.remove(AtomConstraintKey::AromaticValence);
                }
                if stereo && stereo_atoms.contains(&atom.id()) {
                    expected.remove(AtomConstraintKey::TetrahedralStereo);
                }
                if completes_atoms {
                    expected.remove(AtomConstraintKey::Valence);
                }
                prop_assert_eq!(&output.atom(atom.id()).attributes().constraints, &expected);
            }
            for bond in input.bonds().iter() {
                let mut expected = bond.attributes().constraints.clone();
                if aromatic && output.bond(bond.id()).is_in_aromatic_system() {
                    expected.remove(BondConstraintKey::Aromatic);
                }
                if stereo && stereo_bonds.contains(&bond.id()) {
                    expected.remove(BondConstraintKey::CisTransStereo);
                }
                prop_assert_eq!(&output.bond(bond.id()).attributes().constraints, &expected);
            }
        }
    }

    #[test]
    fn test_resolver_resolve_renderings(
        skeleton in aromatic_skeleton(),
        typing in any::<bool>(),
    ) {
        let mut model = ChemistryModel {
            valence: if typing { ValenceModel::default() } else { ValenceModel::smiles() },
            ..ChemistryModel::default()
        };
        model.valence.tie_break = ValenceTieBreak::MostSaturated;
        let resolver = Resolver::with_config(&model, ResolveConfig {
            isotope: IsotopePolicy::Natural, ..ResolveConfig::default()
        });
        let smiles: Molecule = Smiles::parse(&skeleton.smiles()).unwrap()
            .as_table_ir().try_into_ir(&()).unwrap();
        let molfile = parse_mol_to_ir(&skeleton.molfile()).unwrap();
        for input in [smiles, molfile] {
            let Ok(Solution::Determined(output)) = resolver.resolve(input.clone()) else { continue; };
            for atom in output.atoms().iter() {
                let expected = input.atom(atom.id()).attributes().constraints
                    .get(AtomConstraintKey::AromaticValence)
                    .filter(|constraint| matches!(constraint, AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic)));
                prop_assert_eq!(atom.attributes().constraints.get(AtomConstraintKey::AromaticValence), expected);
                prop_assert_eq!(atom.attributes().constraints.get(AtomConstraintKey::TetrahedralStereo), None);
            }
            for bond in output.bonds().iter() {
                let expected = input.bond(bond.id()).attributes().constraints
                    .get(BondConstraintKey::Aromatic)
                    .filter(|constraint| matches!(constraint, BondConstraintForm::Aromatic(BooleanForm::Lit(false))));
                prop_assert_eq!(bond.attributes().constraints.get(BondConstraintKey::Aromatic), expected);
                prop_assert_eq!(bond.attributes().constraints.get(BondConstraintKey::CisTransStereo), None);
            }
        }
    }

    #[test]
    fn test_resolver_project_roundtrip(
        skeleton in aromatic_skeleton(),
        typing in any::<bool>(),
    ) {
        let mut model = ChemistryModel {
            valence: if typing { ValenceModel::default() } else { ValenceModel::smiles() },
            ..ChemistryModel::default()
        };
        model.valence.tie_break = ValenceTieBreak::MostSaturated;
        let resolver = Resolver::with_config(&model, ResolveConfig {
            isotope: IsotopePolicy::Natural, ..ResolveConfig::default()
        });
        let smiles: Molecule = Smiles::parse(&skeleton.smiles()).unwrap()
            .as_table_ir().try_into_ir(&()).unwrap();
        let molfile = parse_mol_to_ir(&skeleton.molfile()).unwrap();
        for input in [skeleton.molecule(), smiles, molfile] {
            let Ok(Solution::Determined(source)) = resolver.resolve(input) else { continue; };
            let Solution::Determined(projected) = resolver.project(source.clone(),
                ProjectFlags::AROMATICITY).unwrap() else {
                return Err(TestCaseError::fail("projection of a resolved skeleton was not determined"));
            };
            let mut expected = source.clone().edit();
            for aromatic_system in source.aromatic_systems().iter() {
                for atom in aromatic_system.atom_ids() {
                    expected.atom_mut(atom).attributes_mut().constraints.remove(AtomConstraintKey::AromaticValence);
                }
            }
            for bond in source.bonds().iter().filter(|bond| bond.is_in_aromatic_system()) {
                expected.bond_mut(bond.id()).attributes_mut().constraints.remove(BondConstraintKey::Aromatic);
            }
            for site in source.stereo_atoms().iter() {
                expected.atom_mut(site.site_id()).attributes_mut().constraints.remove(AtomConstraintKey::TetrahedralStereo);
            }
            for site in source.stereo_bonds().iter() {
                expected.bond_mut(site.site_id()).attributes_mut().constraints.remove(BondConstraintKey::CisTransStereo);
            }
            let expected = expected.finish().unwrap();
            let Solution::Determined(restored) = resolver.resolve(projected).unwrap() else {
                return Err(TestCaseError::fail("projected skeleton did not resolve under the same model"));
            };
            prop_assert!(restored.framed_eq(&expected));
        }
    }

    #[test]
    fn test_resolver_resolve_aromatic_constraints(
        skeleton in aromatic_skeleton(),
        rule in 0usize..3,
        keep in any::<bool>(),
    ) {
        let source = skeleton.molecule();
        let concrete = Molecule::from_entries(MoleculeEntries {
            atoms: source.atoms().iter().map(|atom| AtomForm {
                element: ElementForm::Lit(Element::C),
                isotope_mass: IsotopeMassForm::Natural,
                charge: NumForm::Lit(0),
                implicit_hydrogens: NumForm::Lit(3 - atom.neighbors().count() as i64),
                lone_pairs: NumForm::Lit(0),
                unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                constraints: AtomConstraintForm::AromaticValence(
                    AromaticValenceForm::Aromatic(NumForm::Lit(1)),
                ).into(),
            }).collect(),
            bonds: source.bonds().iter().map(|bond| {
                let [a, b] = bond.atom_ids();
                (a, b, BondForm {
                    order: NumForm::Lit(1), charge: NumForm::Lit(0),
                    unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                    constraints: bond.attributes().constraints.clone(),
                })
            }).collect(),
            ..MoleculeEntries::default()
        });
        let model = ChemistryModel {
            aromaticity: AromaticityModel {
                element_scope: ElementScope::Any,
                exocyclic_scope: ElementScope::Any,
                rule: match rule {
                    0 => AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
                    1 => AromaticityRule::Hmo { stabilization_threshold: 0.1 },
                    _ => AromaticityRule::Clar,
                },
                tie_break: AromaticityTieBreak::Strict,
            },
            ..ChemistryModel::default()
        };
        let config = AromaticityResolveConfig {
            aromatic_valence_failure: if keep { AromaticityFailurePolicy::Keep } else { AromaticityFailurePolicy::Error },
            aromatic_system_failure: if keep { AromaticityFailurePolicy::Keep } else { AromaticityFailurePolicy::Error },
            ..AromaticityResolveConfig::default()
        };
        let standalone = AromaticityResolver::with_config(&model.aromaticity, config);
        let composite = Resolver::with_config(&model, ResolveConfig {
            aromaticity: config, ..ResolveConfig::default()
        });
        for input in [source, concrete] {
            let mut outputs = Vec::new();
            if let Ok(Solution::Determined(output)) = standalone.resolve(input.clone()) {
                outputs.push(output);
            }
            if let Ok(Solution::Determined(output)) = composite.resolve(input.clone()) {
                outputs.push(output);
            }
            for output in outputs {
                for aromatic_system in output.aromatic_systems().iter().skip(input.aromatic_systems().count()) {
                    let ElectronCountsForm::Lit(electrons) = &aromatic_system.attributes().electrons else {
                        return Err(TestCaseError::fail("new system has nonliteral electron counts"));
                    };
                    let members: Vec<_> = aromatic_system.atom_ids().collect();
                    prop_assert_eq!(electrons.len(), members.len());
                    for (&atom, &electrons) in members.iter().zip(electrons) {
                        let literal = AtomConstraintForm::AromaticValence(
                            AromaticValenceForm::Aromatic(NumForm::Lit(electrons)),
                        );
                        let evidence = input.atom(atom).constraints().evidenced(AtomConstraintKey::AromaticValence);
                        prop_assert_eq!(evidence.and_then(|value| value.meet(&literal)), Some(literal));
                    }
                    for bond in input.bonds().iter() {
                        if matches!(bond.attributes().constraints.aromatic(), BooleanForm::Lit(false)) {
                            prop_assert!(!bond.atom_ids().iter().all(|atom| members.contains(atom)));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn test_resolver_resolve_with_report_search_independence(
        molecule in atom_selection_skeleton(),
        rule in prop_oneof![
            Just(AromaticityRule::Hueckel { ring_limits: RingLimits::default() }),
            Just(AromaticityRule::Hmo { stabilization_threshold: 0.1 }),
            Just(AromaticityRule::Hmo { stabilization_threshold: 0.2 }),
            Just(AromaticityRule::Clar),
        ],
        aromaticity_tie_break in prop_oneof![
            Just(AromaticityTieBreak::Strict), Just(AromaticityTieBreak::MinElectronCount),
        ],
        valence_tie_break in prop_oneof![
            Just(ValenceTieBreak::Strict), Just(ValenceTieBreak::MostSaturated),
        ],
        failure in prop_oneof![Just(AromaticityFailurePolicy::Error), Just(AromaticityFailurePolicy::Keep)],
        typing in any::<bool>(),
    ) {
        let mut model = ChemistryModel {
            valence: if typing { ValenceModel::default() } else { ValenceModel::smiles() },
            aromaticity: AromaticityModel {
                element_scope: ElementScope::Any,
                exocyclic_scope: ElementScope::Any,
                rule,
                tie_break: aromaticity_tie_break,
            },
            ..ChemistryModel::default()
        };
        model.valence.tie_break = valence_tie_break;
        let resolve = |atom_selection_algorithm| {
            Resolver::with_config(&model, ResolveConfig {
                aromaticity: AromaticityResolveConfig {
                    atom_selection_algorithm,
                    aromatic_valence_failure: failure,
                    ..AromaticityResolveConfig::default()
                },
                ..ResolveConfig::default()
            }).resolve_with_report(molecule.clone())
        };
        prop_assert_eq!(resolve(AtomSelectionAlgorithm::BacktrackingDfs), resolve(AtomSelectionAlgorithm::FullDfs));
    }
}

proptest! {
    #[test]
    fn test_resolver_resolve_carbon(
        radicals in prop::collection::vec(any::<bool>(), 1..24),
        isotope in prop_oneof![Just(IsotopeMassForm::Natural), Just(IsotopeMassForm::Lit(13))],
        typing in any::<bool>(),
        most_saturated in any::<bool>(),
    ) {
        let size = radicals.len();
        let atoms: Vec<_> = radicals.iter().enumerate().map(|(i, &radical)| {
            let valence = i64::from(i > 0) + i64::from(i + 1 < size);
            AtomForm {
                element: ElementForm::Lit(Element::C),
                isotope_mass: isotope.clone(),
                charge: NumForm::Lit(0),
                implicit_hydrogens: NumForm::Lit(4 - valence - i64::from(radical)),
                lone_pairs: NumForm::Lit(0),
                unpaired_electrons: UnpairedElectronsForm {
                    count: NumForm::Lit(i64::from(radical)),
                    multiplicity: NumForm::Lit(1 + i64::from(radical)),
                },
                constraints: Default::default(),
            }
        }).collect();
        let bonds = (1..size).map(|i| (AtomId((i-1) as u32), AtomId(i as u32), BondForm {
            order: NumForm::Lit(1), charge: NumForm::Lit(0),
            unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: Default::default(),
        })).collect();
        let original = Molecule::from_entries(MoleculeEntries {atoms, bonds, ..Default::default()});
        let mut input = original.clone();
        for index in 0..input.atoms().count() {
            let mut view = input.atom_mut(AtomId(index as u32));
            let atom = view.attributes_mut();
            atom.lone_pairs = NumForm::Undetermined;
            atom.unpaired_electrons = UnpairedElectronsForm::default();
        }
        let model = ChemistryModel {valence: ValenceModel {
            tie_break: if most_saturated {ValenceTieBreak::MostSaturated} else {ValenceTieBreak::Strict},
            ..if typing {ValenceModel::default()} else {ValenceModel::smiles()}
        }, ..Default::default()};
        check_chain_completion(&model, &input, &original)?;
    }

    #[test]
    fn test_resolver_resolve_into_heteroatoms(
        sites in prop::collection::vec((0usize..8, 0i64..3), 1..24),
    ) {
        let states = [
            (Element::C, 0, 4, 0),
            (Element::C, 1, 3, 0),
            (Element::C, -1, 3, 1),
            (Element::N, 0, 3, 1),
            (Element::N, 1, 4, 0),
            (Element::O, 0, 2, 2),
            (Element::O, -1, 1, 3),
            (Element::S, 0, 2, 2),
        ];
        let atoms = sites.iter().enumerate().map(|(i, &(choice, order))| {
            let valence = if i > 0 {order} else {0}
                + sites.get(i + 1).map_or(0, |&(_, next_order)| next_order);
            let eligible: Vec<_> = states.iter().filter(|&&(_, _, capacity, _)| capacity >= valence).collect();
            let &(element, charge, capacity, lone_pairs) = eligible[choice % eligible.len()];
            AtomForm {
                element: ElementForm::Lit(element),
                isotope_mass: IsotopeMassForm::Natural,
                charge: NumForm::Lit(charge),
                implicit_hydrogens: NumForm::Lit(capacity - valence),
                lone_pairs: NumForm::Lit(lone_pairs),
                unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                constraints: Default::default(),
            }
        }).collect();
        let bonds = sites.iter().enumerate().skip(1).filter(|&(_, &(_, order))| order > 0)
            .map(|(i, &(_, order))| (AtomId((i - 1) as u32), AtomId(i as u32), BondForm {
                order: NumForm::Lit(order), charge: NumForm::Lit(0),
                unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: Default::default(),
            })).collect();
        let source = Molecule::from_entries(MoleculeEntries {atoms, bonds, ..Default::default()});
        let mut input = source.clone();
        for index in 0..input.atoms().count() {
            let mut view = input.atom_mut(AtomId(index as u32));
            let atom = view.attributes_mut();
            atom.lone_pairs = NumForm::Undetermined;
            atom.unpaired_electrons = UnpairedElectronsForm::default();
        }
        for valence in [ValenceModel::smiles(), ValenceModel::default()] {
            for tie_break in [ValenceTieBreak::Strict, ValenceTieBreak::MostSaturated] {
                let model = ChemistryModel {
                    valence: ValenceModel {tie_break, ..valence.clone()},
                    ..Default::default()
                };
                check_chain_completion(&model, &input, &source)?;
            }
        }
    }

    #[test]
    fn test_resolver_resolve_refinement(
        site in 1u32..4, mass in prop_oneof![Just(IsotopeMassForm::Natural), Just(IsotopeMassForm::Lit(13))],
        frame in Just(vec![0u32, 6, 7, 8]).prop_shuffle(),
        typing in any::<bool>(), daylight in any::<bool>(),
    ) {
        let mut editor = mol_dsl_concrete!(r#"{:atoms ["C#a1" "C#h#a1" "C#h#a1" "C#h#a1" "N#h#n1#a2"
                "C#T+" "F#n3" "Cl#n3" "C#h2" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [0 5 "1"] [5 6 "1"] [5 7 "1"] [5 8 "1"] [8 9 "*"]]}"#).edit();
        let ligands: Vec<_> = frame.into_iter().map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom)).collect();
        editor.add_stereo_atom(AtomId(5), &ligands, StereoAtomForm::new(StereoKind::Tetrahedral, StereoCoset::Lit(1)));
        let site = AtomId(site);
        {
            let mut atom = editor.atom_mut(site);
            atom.attributes_mut().element = ElementForm::Undetermined;
            atom.attributes_mut().isotope_mass = mass;
            atom.attributes_mut().lone_pairs = NumForm::Undetermined;
        }
        let source = editor.finish().unwrap();
        let model = ChemistryModel {
            valence: if typing { ValenceModel::default() } else { ValenceModel::smiles() },
            aromaticity: if daylight { AromaticityModel::daylight() } else { AromaticityModel::permissive() },
            ..Default::default()
        };
        let config = ResolveConfig {
            aromaticity: AromaticityResolveConfig { aromatic_valence_failure: AromaticityFailurePolicy::Keep, ..Default::default() },
            ..Default::default()
        };
        let admitted = Resolver::with_config(&model, ResolveConfig { wildcards: WildcardPolicy::Admit, ..config });
        let strict = Resolver::with_config(&model, config);
        let partial = admitted.resolve(source.clone()).unwrap();
        prop_assert!(partial.is_determined(), "{partial:?}");
        let partial = partial.into_determined().unwrap().reframe().unwrap();
        prop_assert_eq!(partial.atom(site).element(), &ElementForm::Undetermined);
        prop_assert_eq!(partial.bond(BondId(9)).order(), &NumForm::Undetermined);
        prop_assert_eq!(partial.stereo_atoms().at(AtomId(5)).unwrap().coset_for(ligands), Some(StereoCoset::Lit(1)));
        prop_assert_eq!(partial.aromatic_systems().count(), usize::from(!daylight));
        let contribution = AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(1)));
        prop_assert_eq!(partial.atom(site).attributes().constraints.get(AtomConstraintKey::AromaticValence),
            daylight.then_some(&contribution));

        for element in [Element::C, Element::N, Element::O] {
            for order in 1..=3 {
                let mut assigned = source.clone();
                assigned.atom_mut(site).attributes_mut().element = ElementForm::Lit(element);
                assigned.bond_mut(BondId(9)).attributes_mut().order = NumForm::Lit(order);
                let result = strict.resolve(assigned).unwrap();
                if element == Element::C && order == 1 {
                    prop_assert!(result.is_determined(), "{result:?}");
                }
                let Solution::Determined(full) = result else { continue; };
                prop_assert!(full.is_concrete());
                let full = full.reframe().unwrap();
                prop_assert_eq!(full.atom(site).element(), &ElementForm::Lit(element));
                prop_assert_eq!(full.bond(BondId(9)).order(), &NumForm::Lit(order));
                if element == Element::C && order == 1 {
                    prop_assert_eq!(full.atom(site).attributes().constraints.get(AtomConstraintKey::AromaticValence), None);
                    prop_assert_eq!(full.atom(site).constraints().derived(AtomConstraintKey::AromaticValence), Some(contribution.clone()));
                }
                prop_assert_eq!(partial.atoms().count(), full.atoms().count());
                prop_assert_eq!(partial.bonds().count(), full.bonds().count());
                for atom in partial.atoms().iter() {
                    let target = full.atom(atom.id());
                    let mut pattern = atom.attributes().clone();
                    let assertions = mem::take(&mut pattern.constraints);
                    prop_assert!(pattern.matches(target.attributes()));
                    prop_assert!(target.constraints().satisfies(&assertions));
                }
                for bond in partial.bonds().iter() {
                    let target = full.bond(bond.id());
                    prop_assert_eq!(bond.atom_ids(), target.atom_ids());
                    prop_assert!(bond.attributes().matches(target.attributes()));
                }
                for system in partial.aromatic_systems().iter() {
                    let target = full.aromatic_systems().of(system.atom_ids()).unwrap();
                    prop_assert!(system.atom_ids().eq(target.atom_ids()));
                    prop_assert!(system.attributes().matches(target.attributes()));
                }
                for stereo in partial.stereo_atoms().iter() {
                    let target = full.stereo_atoms().at(stereo.site_id()).unwrap();
                    prop_assert_eq!(stereo.ligand_ids(), target.ligand_ids());
                    prop_assert!(stereo.attributes().matches(target.attributes()));
                }
            }
        }
    }

    #[test]
    fn test_resolver_resolve_with_report_outcomes(
        mut source in prop_oneof![
            publication_molecule(),
            (1usize..8).prop_map(|count| Molecule::from_entries(MoleculeEntries {
                atoms: vec![atom_dsl!("C#i=#c0"); count], ..Default::default()
            })),
        ],
        open_element in any::<bool>(), typing in any::<bool>(), saturated in any::<bool>(),
        rollback in prop_oneof![Just(RollbackMethod::Clone), Just(RollbackMethod::Journal)],
    ) {
        if open_element {
            source.atom_mut(AtomId(0)).attributes_mut().element = ElementForm::Undetermined;
        }
        let model = ChemistryModel {
            valence: ValenceModel {
                tie_break: if saturated { ValenceTieBreak::MostSaturated } else { ValenceTieBreak::Strict },
                ..if typing { ValenceModel::default() } else { ValenceModel::smiles() }
            },
            ..Default::default()
        };
        for wildcards in [WildcardPolicy::Strict, WildcardPolicy::Admit] {
            let resolver = Resolver::with_config(&model, ResolveConfig { isotope: IsotopePolicy::Natural, wildcards, ..Default::default() });
            let (owned, report) = match resolver.resolve_with_report(source.clone()) {
                Ok(Solution::Determined((molecule, report))) =>
                    (Ok(Solution::Determined(molecule)), Ok(Solution::Determined(report))),
                Ok(Solution::Underdetermined(report)) =>
                    (Ok(Solution::Underdetermined(())), Ok(Solution::Underdetermined(report))),
                Ok(Solution::Contradictory(cause)) =>
                    (Ok(Solution::Contradictory(cause.clone())), Ok(Solution::Contradictory(cause))),
                Err(error) => (Err(error.clone()), Err(error)),
            };
            let mut reported = source.clone();
            prop_assert_eq!(resolver.resolve_into_with_report(&mut reported, rollback), report.clone());
            let mut plain = source.clone();
            prop_assert_eq!(resolver.resolve_into(&mut plain, rollback), report.map(|outcome| outcome.map(|_| ())));
            prop_assert_eq!(&reported, &plain);
            if let Ok(Solution::Determined(expected)) = &owned {
                if wildcards == WildcardPolicy::Strict {
                    prop_assert!(expected.is_concrete());
                }
                prop_assert_eq!(&plain, expected);
            } else {
                prop_assert!(plain.normalized_eq(&source));
            }
            prop_assert_eq!(resolver.resolve(source.clone()), owned);
        }
    }
}

fn check_chain_completion(
    model: &ChemistryModel,
    input: &Molecule,
    completed: &Molecule,
) -> TestCaseResult {
    let terminal = AtomId::from(input.atoms().count() - 1);
    let mut wildcard = input.clone();
    wildcard.atom_mut(terminal).attributes_mut().element = ElementForm::Undetermined;
    let mut partial = completed.clone();
    *partial.atom_mut(terminal).attributes_mut() = wildcard.atom(terminal).attributes().clone();

    for (policy, source, expected) in [
        (WildcardPolicy::Strict, input, completed),
        (WildcardPolicy::Admit, input, completed),
        (WildcardPolicy::Admit, &wildcard, &partial),
    ] {
        let resolver = Resolver::with_config(
            model,
            ResolveConfig {
                wildcards: policy,
                ..Default::default()
            },
        );
        prop_assert_eq!(
            resolver.resolve(source.clone()),
            Ok(Solution::Determined(expected.clone()))
        );
        let mut actual = source.clone();
        prop_assert_eq!(
            resolver.resolve_into(&mut actual, RollbackMethod::Journal),
            Ok(Solution::Determined(()))
        );
        prop_assert_eq!(&actual, expected);
    }
    prop_assert_eq!(
        Resolver::new(model).resolve(wildcard),
        Ok(Solution::Underdetermined(()))
    );
    Ok(())
}
