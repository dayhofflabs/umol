//! Hydrogen transformation laws over independently constructed representations.
//!
//! Literal and partial chains mix implicit counts, ordinary explicit hydrogens,
//! protected hydrogens, and unrelated overlays. Expected products are constructed
//! from the generation parameters, then transported under arbitrary atom orders,
//! for both unrestricted and explicit-subset selections.
//! Conservation and retained-atom readings supply additional checks independent of
//! structural equality. Selective unfolding checks idempotence for arbitrary partner
//! subsets, and both selective operations check atom-relabeling equivariance under
//! transported selections over chain and stereo domains. Stereo cases vary both
//! atom numbering and stored frames; rejection cases are generated separately from
//! successful partial inputs, including error agreement between unrestricted
//! unfolding and selecting every atom.
//! Full and partial reconstruction use literal counts on known non-hydrogen partners,
//! literal localized assertions, compatible stereo, and no initially foldable
//! hydrogens. Their comparison is exact representation equality.

use std::collections::BTreeSet;
use std::iter::repeat_n;

use proptest::prelude::*;
use proptest::test_runner::{Config, FileFailurePersistence};
use umol_chem::element::Element;
use umol_graph::ops::transform::{
    FoldHydrogensError, FoldHydrogensSelection, HydrogenFolder, HydrogenUnfolder, Transformer,
    UnfoldHydrogensError, UnfoldHydrogensSelection,
};
use umol_graph_core::{GraphRemapping, NodeId, Remapping};
use umol_graph_ir::ir::{
    AromaticSystemForm, AsLit, AtomConstraintForm, AtomForm, AtomId, BondConstraintForm, BondForm,
    BondId, BooleanForm, CisTransStereoForm, Constraint, DativeBondForm, Entity, IsotopeMassForm,
    LigandPermutation, LigandSymmetryForm, Molecule, MoleculeEntries, MoleculeRemapping,
    MulticenterBondForm, NoncovalentBondForm, NumForm, OrientedLigandPermutation,
    StereoAtomConstraintForm, StereoAtomForm, StereoAtomId, StereoBondConstraintForm,
    StereoBondForm, StereoBondId, StereoKind, StereoLigand, StereoLigandKind,
    TetrahedralStereoForm,
};
use umol_perm::{Orientation, Permutation};

#[derive(Clone, Debug)]
struct HydrogenCase {
    source: Molecule,
    folded: Molecule,
    unfolded: Molecule,
    retained: Vec<(AtomId, AtomId)>,
}

#[derive(Clone, Debug)]
struct SelectiveHydrogenCase {
    source: Molecule,
    fold_selection: FoldHydrogensSelection,
    folded: Molecule,
    fold_retained: Vec<(AtomId, AtomId)>,
    unfold_selection: UnfoldHydrogensSelection,
    unfolded: Molecule,
}

type ChainAtomField = (NumForm, Vec<bool>, bool, u8, Element, i64, bool);

fn count_strategy(partial: bool) -> BoxedStrategy<NumForm> {
    if partial {
        prop_oneof![
            (0i64..5).prop_map(NumForm::Lit),
            Just(NumForm::Undetermined),
            Just(NumForm::var("h")),
            Just(NumForm::from(vec![0, 1])),
        ]
        .boxed()
    } else {
        (0i64..5).prop_map(NumForm::Lit).boxed()
    }
}

fn remap_molecule(molecule: Molecule, atoms: Vec<usize>, bonds: Vec<usize>) -> Molecule {
    let remapping = MoleculeRemapping::new(
        GraphRemapping::new(
            Remapping::new(atoms.into_iter().map(NodeId::from).collect()).unwrap(),
            Remapping::new(bonds.into_iter().map(Into::into).collect()).unwrap(),
        ),
        Remapping::identity(molecule.dative_bonds().count()),
        Remapping::identity(molecule.aromatic_systems().count()),
        Remapping::identity(molecule.multicenter_bonds().count()),
        Remapping::identity(molecule.noncovalent_bonds().count()),
        Remapping::identity(molecule.stereo_atoms().count()),
        Remapping::identity(molecule.stereo_bonds().count()),
    );
    molecule.remap(&remapping)
}

#[derive(Clone, Debug)]
struct UnremappedHydrogenCase {
    source: Molecule,
    folded: Molecule,
    unfolded: Molecule,
    retained: Vec<usize>,
    selected_hydrogens: Vec<usize>,
    selected_partners: Vec<usize>,
    new_partners: Vec<usize>,
}

fn build_hydrogen_case(fields: Vec<ChainAtomField>) -> UnremappedHydrogenCase {
    let size = fields.len();
    let mut source = MoleculeEntries::default();
    let mut folded = MoleculeEntries::default();
    let mut unfolded = MoleculeEntries::default();
    let mut retained: Vec<usize> = (0..size).collect();
    for (i, (count, explicit_fold, unfold_selected, protection, element, charge, isotope)) in
        fields.iter().enumerate()
    {
        let explicit = explicit_fold.len();
        let backbone_degree = i64::from(i > 0) + i64::from(i + 1 < size);
        let protected = i64::from(*protection != 0);
        let degree = backbone_degree + explicit as i64 + protected;
        let valence = degree + i64::from(*protection == 5);
        let mut attributes = AtomForm::from_element(*element).into_concrete();
        attributes.charge = NumForm::Lit(*charge);
        if *isotope {
            attributes.isotope_mass = IsotopeMassForm::Lit(13);
        }
        attributes.implicit_hydrogens = count.clone();
        attributes
            .constraints
            .set(AtomConstraintForm::Degree(NumForm::Lit(degree)));
        attributes
            .constraints
            .set(AtomConstraintForm::Valence(NumForm::Lit(valence)));
        attributes
            .constraints
            .set(AtomConstraintForm::TotalDegree(count + degree));
        attributes
            .constraints
            .set(AtomConstraintForm::TotalValence(count + valence));
        attributes
            .constraints
            .set(AtomConstraintForm::TotalHydrogens(
                count + explicit as i64 + protected,
            ));
        source.atoms.push(attributes.clone());
        let removed = if count.as_lit().is_some() {
            explicit_fold.iter().filter(|&&selected| selected).count() as i64
        } else {
            0
        };
        let added = if *unfold_selected {
            count.as_lit().unwrap_or(0)
        } else {
            0
        };
        let mut folded_atom = attributes.clone();
        if removed != 0 {
            folded_atom.implicit_hydrogens = count + removed;
            folded_atom
                .constraints
                .set(AtomConstraintForm::Degree(NumForm::Lit(degree - removed)));
            folded_atom
                .constraints
                .set(AtomConstraintForm::Valence(NumForm::Lit(valence - removed)));
        }
        folded.atoms.push(folded_atom);
        if added != 0 {
            attributes.implicit_hydrogens = NumForm::Lit(0);
            attributes
                .constraints
                .set(AtomConstraintForm::Degree(NumForm::Lit(degree + added)));
            attributes
                .constraints
                .set(AtomConstraintForm::Valence(NumForm::Lit(valence + added)));
        }
        unfolded.atoms.push(attributes);
    }
    for entries in [&mut source, &mut folded, &mut unfolded] {
        entries.bonds = (1..size)
            .map(|i| {
                (
                    AtomId::from(i - 1),
                    AtomId::from(i),
                    BondForm::from_order(1).into_concrete(),
                )
            })
            .collect();
        if size != 0 {
            entries.constraints = vec![Constraint::Not(Box::new(Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::Degree(NumForm::Lit(0)),
            )))]
            .into();
        }
        if size >= 3 {
            entries.dative.push((
                vec![AtomId(0)],
                AtomId(1),
                DativeBondForm::from_order(1).into_concrete(),
            ));
            entries.aromatic.push((
                vec![AtomId(2), AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![1, 0, 2]).into_concrete(),
            ));
            entries.multicenter.push((
                vec![AtomId(1), AtomId(2), AtomId(0)],
                MulticenterBondForm::from_electrons(vec![2, 0, 1]).into_concrete(),
            ));
            entries
                .noncovalent
                .push(([AtomId(0), AtomId(2)], NoncovalentBondForm::default()));
        }
    }
    let mut selected_hydrogens = Vec::new();
    for (i, (count, explicit_fold, _, protection, _, _, _)) in fields.iter().enumerate() {
        for &selected in explicit_fold {
            let hydrogen = AtomId::from(source.atoms.len());
            let attributes = AtomForm::from_element(Element::H).into_concrete();
            let bond = BondForm::from_order(1).into_concrete();
            source.atoms.push(attributes.clone());
            source.bonds.push((AtomId::from(i), hydrogen, bond.clone()));
            unfolded.atoms.push(attributes.clone());
            unfolded
                .bonds
                .push((AtomId::from(i), hydrogen, bond.clone()));
            if count.as_lit().is_some() && selected {
                selected_hydrogens.push(hydrogen.index());
            } else {
                retained.push(hydrogen.index());
                let target = AtomId::from(folded.atoms.len());
                folded.atoms.push(attributes);
                folded.bonds.push((AtomId::from(i), target, bond));
            }
        }
        if *protection == 0 {
            continue;
        }
        let mut attributes = AtomForm::from_element(Element::H).into_concrete();
        match protection {
            1 => attributes.isotope_mass = IsotopeMassForm::Lit(2),
            2 => attributes.charge = NumForm::Lit(-1),
            3 => {
                attributes
                    .constraints
                    .set(AtomConstraintForm::Degree(NumForm::Lit(1)));
            }
            _ => {}
        }
        let hydrogen = AtomId::from(source.atoms.len());
        let target = AtomId::from(folded.atoms.len());
        retained.push(hydrogen.index());
        for (entries, id) in [
            (&mut source, hydrogen),
            (&mut folded, target),
            (&mut unfolded, hydrogen),
        ] {
            entries.atoms.push(attributes.clone());
            entries.bonds.push((
                AtomId::from(i),
                id,
                BondForm::from_order(if *protection == 5 { 2 } else { 1 }).into_concrete(),
            ));
            if *protection == 4 {
                entries
                    .noncovalent
                    .push(([AtomId::from(i), id], NoncovalentBondForm::default()));
            }
        }
    }
    let mut selected_partners = Vec::new();
    let mut new_partners = Vec::new();
    for (i, (count, _, unfold_selected, _, _, _, _)) in fields.iter().enumerate() {
        if !*unfold_selected {
            continue;
        }
        let Some(lit_count) = count.as_lit() else {
            continue;
        };
        selected_partners.push(i);
        for _ in 0..lit_count {
            let hydrogen = AtomId::from(unfolded.atoms.len());
            unfolded
                .atoms
                .push(AtomForm::from_element(Element::H).into_concrete());
            unfolded.bonds.push((
                AtomId::from(i),
                hydrogen,
                BondForm::from_order(1).into_concrete(),
            ));
            new_partners.push(i);
        }
    }
    UnremappedHydrogenCase {
        source: Molecule::from_entries(source),
        folded: Molecule::from_entries(folded),
        unfolded: Molecule::from_entries(unfolded),
        retained,
        selected_hydrogens,
        selected_partners,
        new_partners,
    }
}

fn remap_hydrogen_case(
    UnremappedHydrogenCase {
        source,
        folded,
        unfolded,
        retained,
        selected_hydrogens,
        selected_partners,
        new_partners,
    }: UnremappedHydrogenCase,
    images: Vec<usize>,
) -> SelectiveHydrogenCase {
    let mut folded_order: Vec<_> = (0..retained.len()).collect();
    folded_order.sort_by_key(|&i| images[retained[i]]);
    let mut folded_images = vec![0; retained.len()];
    for (image, i) in folded_order.into_iter().enumerate() {
        folded_images[i] = image;
    }
    let fold_retained = retained
        .iter()
        .enumerate()
        .map(|(i, &old)| (AtomId::from(images[old]), AtomId::from(folded_images[i])))
        .collect();
    let fold_selection = FoldHydrogensSelection {
        hydrogens: Some(
            selected_hydrogens
                .into_iter()
                .map(|i| AtomId::from(images[i]))
                .collect(),
        ),
    };
    let unfold_selection = UnfoldHydrogensSelection {
        partners: Some(
            selected_partners
                .into_iter()
                .map(|i| AtomId::from(images[i]))
                .collect(),
        ),
    };
    let mut added_order: Vec<_> = (0..new_partners.len()).collect();
    added_order.sort_by_key(|&i| images[new_partners[i]]);
    let mut unfolded_images = images.clone();
    unfolded_images.resize(unfolded.atoms().count(), 0);
    for (image, i) in added_order.into_iter().enumerate() {
        unfolded_images[images.len() + i] = images.len() + image;
    }
    let original_bonds = source.bonds().count();
    let mut unfolded_bonds: Vec<_> = (0..unfolded.bonds().count()).collect();
    for i in 0..new_partners.len() {
        unfolded_bonds[original_bonds + i] =
            original_bonds + unfolded_images[images.len() + i] - images.len();
    }
    let folded_bonds = (0..folded.bonds().count()).collect();
    let [source, folded, unfolded] = [
        (source, images, (0..original_bonds).collect()),
        (folded, folded_images, folded_bonds),
        (unfolded, unfolded_images, unfolded_bonds),
    ]
    .map(|(molecule, atoms, bonds)| remap_molecule(molecule, atoms, bonds));
    SelectiveHydrogenCase {
        source,
        fold_selection,
        folded,
        fold_retained,
        unfold_selection,
        unfolded,
    }
}

fn hydrogen_cases(partial: bool) -> impl Strategy<Value = HydrogenCase> {
    prop::collection::vec(
        (
            count_strategy(partial),
            0usize..4,
            0u8..6,
            prop::sample::select(vec![Element::C, Element::N, Element::O, Element::S]),
            -2i64..3,
            any::<bool>(),
        ),
        0..9,
    )
    .prop_map(|fields| {
        build_hydrogen_case(
            fields
                .into_iter()
                .map(|(count, explicit, protection, element, charge, isotope)| {
                    (
                        count,
                        vec![true; explicit],
                        true,
                        protection,
                        element,
                        charge,
                        isotope,
                    )
                })
                .collect(),
        )
    })
    .prop_flat_map(|case| {
        let order = Just((0..case.source.atoms().count()).collect::<Vec<_>>()).prop_shuffle();
        (Just(case), order)
    })
    .prop_map(|(case, images)| {
        let case = remap_hydrogen_case(case, images);
        HydrogenCase {
            source: case.source,
            folded: case.folded,
            unfolded: case.unfolded,
            retained: case.fold_retained,
        }
    })
}

fn selective_hydrogen_cases(partial: bool) -> impl Strategy<Value = SelectiveHydrogenCase> {
    prop::collection::vec(
        (
            count_strategy(partial),
            prop::collection::vec(any::<bool>(), 0..4),
            any::<bool>(),
            0u8..6,
            prop::sample::select(vec![Element::C, Element::N, Element::O, Element::S]),
            -2i64..3,
            any::<bool>(),
        ),
        0..9,
    )
    .prop_map(build_hydrogen_case)
    .prop_flat_map(|case| {
        let order = Just((0..case.source.atoms().count()).collect::<Vec<_>>()).prop_shuffle();
        (Just(case), order)
    })
    .prop_map(|(case, images)| remap_hydrogen_case(case, images))
}

fn hydrogen_count(molecule: &Molecule) -> Option<i64> {
    let implicit: Option<i64> = molecule
        .atoms()
        .iter()
        .map(|atom| atom.implicit_hydrogens().as_lit())
        .sum();
    Some(
        implicit?
            + molecule
                .atoms()
                .iter()
                .filter(|atom| atom.element().as_lit() == Some(Element::H))
                .count() as i64,
    )
}

fn stereo_cases() -> impl Strategy<Value = (Molecule, Molecule, Molecule)> {
    (
        Just((0usize..6).collect::<Vec<_>>()).prop_shuffle(),
        Just((0usize..4).collect::<Vec<_>>()).prop_shuffle(),
        any::<bool>(),
        any::<bool>(),
        any::<bool>(),
        0u32..2,
        0u32..2,
    )
        .prop_map(
            |(images, frame, first_swap, second_swap, endpoints_swap, atom_coset, bond_coset)| {
                let mut retained: Vec<_> = (0..4).collect();
                retained.sort_by_key(|&i| images[i]);
                let mut implicit_images = vec![0; 4];
                for (image, i) in retained.into_iter().enumerate() {
                    implicit_images[i] = image;
                }
                let mut unfolded_images = implicit_images.clone();
                unfolded_images.extend(if implicit_images[0] < implicit_images[2] {
                    [4, 5]
                } else {
                    [5, 4]
                });
                let [explicit, implicit, unfolded] = [images, implicit_images, unfolded_images]
                    .into_iter()
                    .enumerate()
                    .map(|(representation, images)| {
                        let implicit = representation == 1;
                        let mut atoms: Vec<_> = [
                            Element::N,
                            Element::F,
                            Element::C,
                            Element::Cl,
                            Element::H,
                            Element::H,
                        ]
                        .into_iter()
                        .take(images.len())
                        .enumerate()
                        .map(|(i, element)| {
                            let mut atom = AtomForm::from_element(element).into_concrete();
                            atom.implicit_hydrogens =
                                NumForm::Lit(i64::from(implicit && (i == 0 || i == 2)));
                            if i == 0 {
                                atom.lone_pairs = NumForm::Lit(1);
                            }
                            (AtomId::from(images[i]), atom)
                        })
                        .collect();
                        atoms.sort_by_key(|(id, _)| *id);
                        let hydrogen = |bearer, id| {
                            StereoLigand::new(
                                AtomId::from(images[if implicit { bearer } else { id }]),
                                if implicit {
                                    StereoLigandKind::ImplicitHydrogen
                                } else {
                                    StereoLigandKind::Atom
                                },
                            )
                        };
                        let ligands = [
                            StereoLigand::new(AtomId::from(images[2]), StereoLigandKind::Atom),
                            hydrogen(0, 4),
                            StereoLigand::new(AtomId::from(images[1]), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId::from(images[0]), StereoLigandKind::LonePair),
                        ];
                        let atom_ligands: Vec<_> = frame.iter().map(|&i| ligands[i]).collect();
                        let mut bond_ligands = vec![
                            hydrogen(0, 4),
                            StereoLigand::new(AtomId::from(images[1]), StereoLigandKind::Atom),
                            StereoLigand::new(AtomId::from(images[3]), StereoLigandKind::Atom),
                            hydrogen(2, 5),
                        ];
                        if first_swap {
                            bond_ligands.swap(0, 1);
                        }
                        if second_swap {
                            bond_ligands.swap(2, 3);
                        }
                        if endpoints_swap {
                            bond_ligands.rotate_left(2);
                        }
                        atoms[images[0]]
                            .1
                            .constraints
                            .set(AtomConstraintForm::TetrahedralStereo(
                                TetrahedralStereoForm::Stereo,
                            ));
                        let mut bonds = vec![
                            (
                                AtomId::from(images[0]),
                                AtomId::from(images[2]),
                                BondForm::from_order(2)
                                    .with_constraint(BondConstraintForm::CisTransStereo(
                                        CisTransStereoForm::Stereo,
                                    ))
                                    .into_concrete(),
                            ),
                            (
                                AtomId::from(images[0]),
                                AtomId::from(images[1]),
                                BondForm::from_order(1).into_concrete(),
                            ),
                            (
                                AtomId::from(images[2]),
                                AtomId::from(images[3]),
                                BondForm::from_order(1).into_concrete(),
                            ),
                        ];
                        if !implicit {
                            let mut hydrogen_bonds = [
                                (
                                    AtomId::from(images[0]),
                                    AtomId::from(images[4]),
                                    BondForm::from_order(1).into_concrete(),
                                ),
                                (
                                    AtomId::from(images[2]),
                                    AtomId::from(images[5]),
                                    BondForm::from_order(1).into_concrete(),
                                ),
                            ];
                            if representation == 2 {
                                hydrogen_bonds.sort_by_key(|(bearer, _, _)| *bearer);
                            }
                            bonds.extend(hydrogen_bonds);
                        }
                        let ligand_symmetry = LigandSymmetryForm {
                            permutation: OrientedLigandPermutation {
                                permutation: LigandPermutation(Permutation::from_image(&[
                                    1, 0, 2, 3,
                                ])),
                                orientation: Orientation::Proper,
                            },
                            invariant: BooleanForm::Lit(true),
                        };
                        Molecule::from_entries(MoleculeEntries {
                            atoms: atoms.into_iter().map(|(_, atom)| atom).collect(),
                            bonds,
                            stereo_atoms: vec![(
                                AtomId::from(images[0]),
                                atom_ligands,
                                StereoAtomForm::new(StereoKind::Tetrahedral, atom_coset)
                                    .with_constraint(StereoAtomConstraintForm::LigandSymmetry(
                                        ligand_symmetry,
                                    )),
                            )],
                            stereo_bonds: vec![(
                                BondId(0),
                                bond_ligands,
                                StereoBondForm::new(StereoKind::CisTrans, bond_coset)
                                    .with_constraint(StereoBondConstraintForm::LigandSymmetry(
                                        ligand_symmetry,
                                    )),
                            )],
                            ..Default::default()
                        })
                    })
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap();
                (explicit, implicit, unfolded)
            },
        )
}

fn stereo_selective_fold_cases() -> impl Strategy<Value = (Molecule, FoldHydrogensSelection)> {
    (stereo_cases(), any::<[bool; 2]>()).prop_map(|((explicit, _, _), mask)| {
        let hydrogens = explicit
            .atoms()
            .iter()
            .filter(|atom| atom.element().as_lit() == Some(Element::H))
            .map(|atom| atom.id())
            .zip(mask)
            .filter_map(|(id, selected)| selected.then_some(id))
            .collect();
        (
            explicit,
            FoldHydrogensSelection {
                hydrogens: Some(hydrogens),
            },
        )
    })
}

fn stereo_selective_unfold_cases() -> impl Strategy<Value = (Molecule, UnfoldHydrogensSelection)> {
    (stereo_cases(), any::<[bool; 4]>()).prop_map(|((_, implicit, _), mask)| {
        let partners = (0..implicit.atoms().count())
            .zip(mask)
            .filter_map(|(i, selected)| selected.then_some(AtomId::from(i)))
            .collect();
        (
            implicit,
            UnfoldHydrogensSelection {
                partners: Some(partners),
            },
        )
    })
}

fn relabeling_fold_cases() -> impl Strategy<Value = (Molecule, FoldHydrogensSelection, Vec<usize>)>
{
    prop_oneof![
        selective_hydrogen_cases(false).prop_map(|case| (case.source, case.fold_selection)),
        selective_hydrogen_cases(true).prop_map(|case| (case.source, case.fold_selection)),
        stereo_selective_fold_cases(),
    ]
    .prop_flat_map(|(source, selection)| {
        let perm = Just((0..source.atoms().count()).collect::<Vec<_>>()).prop_shuffle();
        (Just(source), Just(selection), perm)
    })
}

fn relabeling_unfold_cases(
) -> impl Strategy<Value = (Molecule, UnfoldHydrogensSelection, Vec<usize>)> {
    prop_oneof![
        selective_hydrogen_cases(false).prop_map(|case| (case.source, case.unfold_selection)),
        selective_hydrogen_cases(true).prop_map(|case| (case.source, case.unfold_selection)),
        stereo_selective_unfold_cases(),
    ]
    .prop_flat_map(|(source, selection)| {
        let perm = Just((0..source.atoms().count()).collect::<Vec<_>>()).prop_shuffle();
        (Just(source), Just(selection), perm)
    })
}

fn partial_roundtrip_cases() -> impl Strategy<Value = (Molecule, UnfoldHydrogensSelection)> {
    prop_oneof![
        hydrogen_cases(false).prop_map(|case| case.folded),
        stereo_cases().prop_map(|(_, implicit, _)| implicit),
    ]
    .prop_flat_map(|source| {
        let mask = prop::collection::vec(any::<bool>(), source.atoms().count());
        (Just(source), mask)
    })
    .prop_map(|(source, mask)| {
        let partners = mask
            .into_iter()
            .enumerate()
            .filter_map(|(i, selected)| selected.then_some(AtomId::from(i)))
            .collect();
        (
            source,
            UnfoldHydrogensSelection {
                partners: Some(partners),
            },
        )
    })
}

proptest! {
    #![proptest_config(Config {
        failure_persistence: Some(Box::new(FileFailurePersistence::Direct(
            crate::REGRESSION_FILE,
        ))),
        ..Config::default()
    })]

    #[test]
    fn test_hydrogen_folder_transform(
        literal in hydrogen_cases(false),
        partial in hydrogen_cases(true),
    ) {
        for case in [literal, partial] {
            let result = HydrogenFolder::default().transform(case.source.clone()).unwrap();
            prop_assert_eq!(&result, &case.folded);
            let mut in_place = case.source.clone();
            prop_assert_eq!(HydrogenFolder::default().transform_into(&mut in_place), Ok(()));
            prop_assert_eq!(&in_place, &result);
            prop_assert_eq!(HydrogenFolder::default().transform(result.clone()), Ok(result.clone()));
            prop_assert_eq!(result.clone().edit().finish(), Ok(result.clone()));
            if let Some(count) = hydrogen_count(&case.source) {
                prop_assert_eq!(hydrogen_count(&result), Some(count));
            }
            for (before, after) in case.retained {
                let before = case.source.atom(before);
                let after = result.atom(after);
                prop_assert_eq!(
                    (
                        after.total_valence(),
                        after.total_degree(),
                        after.total_hydrogens()
                    ),
                    (
                        before.total_valence(),
                        before.total_degree(),
                        before.total_hydrogens()
                    )
                );
            }
        }
    }

    #[test]
    fn test_hydrogen_folder_transform_stereo((source, expected, _) in stereo_cases()) {
        let result = HydrogenFolder::default().transform(source.clone()).unwrap();
        prop_assert_eq!(&result, &expected);
        let mut in_place = source;
        prop_assert_eq!(HydrogenFolder::default().transform_into(&mut in_place), Ok(()));
        prop_assert_eq!(&in_place, &result);
        prop_assert_eq!(HydrogenFolder::default().transform(result.clone()), Ok(result.clone()));
        prop_assert_eq!(result.clone().edit().finish(), Ok(result));
    }

    #[test]
    fn test_hydrogen_folder_transform_error(
        (source, _, _) in stereo_cases(),
        count in 1i64..5,
    ) {
        for conflict in [false, true] {
            let mut source = source.clone();
            let stereo = source.stereo_atom(StereoAtomId(0));
            let atom = stereo.site_id();
            let hydrogen = stereo
                .atom_ligand_ids()
                .find(|&id| source.atom(id).element().as_lit() == Some(Element::H))
                .unwrap();
            source.atom_mut(atom).attributes_mut().implicit_hydrogens =
                NumForm::Lit(if conflict { count } else { -count });
            let expected = if conflict {
                FoldHydrogensError::StereoHydrogenConflict {
                    entity: Entity::StereoAtom(StereoAtomId(0)),
                    hydrogen,
                }
            } else {
                FoldHydrogensError::NegativeImplicitHydrogenCount {
                    atom,
                    count: -count,
                }
            };
            prop_assert_eq!(
                HydrogenFolder::default().transform(source.clone()),
                Err(expected.clone())
            );
            let mut in_place = source.clone();
            prop_assert_eq!(HydrogenFolder::default().transform_into(&mut in_place), Err(expected));
            prop_assert_eq!(in_place, source);
        }
    }

    #[test]
    fn test_hydrogen_unfolder_transform(
        literal in hydrogen_cases(false),
        partial in hydrogen_cases(true),
    ) {
        for case in [literal, partial] {
            let result = HydrogenUnfolder::default().transform(case.source.clone()).unwrap();
            prop_assert_eq!(&result, &case.unfolded);
            let mut in_place = case.source.clone();
            prop_assert_eq!(HydrogenUnfolder::default().transform_into(&mut in_place), Ok(()));
            prop_assert_eq!(&in_place, &result);
            prop_assert_eq!(
                HydrogenUnfolder::default().transform(result.clone()),
                Ok(result.clone())
            );
            prop_assert_eq!(result.clone().edit().finish(), Ok(result.clone()));
            if let Some(count) = hydrogen_count(&case.source) {
                prop_assert_eq!(hydrogen_count(&result), Some(count));
            }
            for before in case.source.atoms().iter() {
                let after = result.atom(before.id());
                prop_assert_eq!(
                    (
                        after.total_valence(),
                        after.total_degree(),
                        after.total_hydrogens()
                    ),
                    (
                        before.total_valence(),
                        before.total_degree(),
                        before.total_hydrogens()
                    )
                );
            }
        }
    }

    #[test]
    fn test_hydrogen_unfolder_transform_stereo((_, source, expected) in stereo_cases()) {
        let result = HydrogenUnfolder::default().transform(source.clone()).unwrap();
        prop_assert_eq!(&result, &expected);
        let mut in_place = source;
        prop_assert_eq!(HydrogenUnfolder::default().transform_into(&mut in_place), Ok(()));
        prop_assert_eq!(&in_place, &result);
        prop_assert_eq!(HydrogenUnfolder::default().transform(result.clone()), Ok(result.clone()));
        prop_assert_eq!(result.clone().edit().finish(), Ok(result));
    }

    #[test]
    fn test_hydrogen_unfolder_transform_error(
        (_, source, _) in stereo_cases(),
        negative in -5i64..0,
        mismatch in prop_oneof![Just(0i64), 2i64..5],
        nonliteral in prop_oneof![
            Just(NumForm::Undetermined),
            Just(NumForm::from(vec![0, 1])),
            Just(NumForm::var("h")),
        ],
        bond in any::<bool>(),
    ) {
        let atom = if bond {
            source
                .atoms()
                .iter()
                .find(|atom| atom.element().as_lit() == Some(Element::C))
                .unwrap()
                .id()
        } else {
            source.stereo_atom(StereoAtomId(0)).site_id()
        };
        let entity = if bond {
            Entity::StereoBond(StereoBondId(0))
        } else {
            Entity::StereoAtom(StereoAtomId(0))
        };
        for value in [NumForm::Lit(negative), NumForm::Lit(mismatch), nonliteral] {
            let mut source = source.clone();
            let expected = match &value {
                NumForm::Lit(count) if *count < 0 => {
                    UnfoldHydrogensError::NegativeImplicitHydrogenCount {
                        atom,
                        count: *count,
                    }
                }
                NumForm::Lit(count) => UnfoldHydrogensError::StereoHydrogenCountMismatch {
                    entity,
                    atom,
                    implicit_hydrogens: *count,
                    virtual_hydrogens: 1,
                },
                _ => UnfoldHydrogensError::NonConcreteStereoHydrogenCount {
                    entity,
                    atom,
                    value: value.clone(),
                },
            };
            source.atom_mut(atom).attributes_mut().implicit_hydrogens = value;
            prop_assert_eq!(
                HydrogenUnfolder::default().transform(source.clone()),
                Err(expected.clone())
            );
            let mut in_place = source.clone();
            prop_assert_eq!(HydrogenUnfolder::default().transform_into(&mut in_place), Err(expected));
            prop_assert_eq!(in_place, source);
        }
    }

    #[test]
    fn test_hydrogen_unfolder_transform_reconstruction(
        source in prop_oneof![
            hydrogen_cases(false).prop_map(|case| case.folded),
            stereo_cases().prop_map(|(_, implicit, _)| implicit),
        ],
    ) {
        let explicit = HydrogenUnfolder::default().transform(source.clone()).unwrap();
        prop_assert_eq!(HydrogenFolder::default().transform(explicit), Ok(source));
    }

    #[test]
    fn test_hydrogen_folder_selective_transform(
        literal in selective_hydrogen_cases(false),
        partial in selective_hydrogen_cases(true),
    ) {
        for case in [literal, partial] {
            let folder = HydrogenFolder::new(case.fold_selection);
            let result = folder.transform(case.source.clone()).unwrap();
            prop_assert_eq!(&result, &case.folded);
            let mut in_place = case.source.clone();
            prop_assert_eq!(folder.transform_into(&mut in_place), Ok(()));
            prop_assert_eq!(&in_place, &result);
            prop_assert_eq!(result.clone().edit().finish(), Ok(result.clone()));
            if let Some(count) = hydrogen_count(&case.source) {
                prop_assert_eq!(hydrogen_count(&result), Some(count));
            }
            for (before, after) in case.fold_retained {
                let before = case.source.atom(before);
                let after = result.atom(after);
                prop_assert_eq!(
                    (
                        after.total_valence(),
                        after.total_degree(),
                        after.total_hydrogens()
                    ),
                    (
                        before.total_valence(),
                        before.total_degree(),
                        before.total_hydrogens()
                    )
                );
            }
        }
    }

    #[test]
    fn test_hydrogen_unfolder_selective_transform(
        literal in selective_hydrogen_cases(false),
        partial in selective_hydrogen_cases(true),
    ) {
        for case in [literal, partial] {
            let unfolder = HydrogenUnfolder::new(case.unfold_selection);
            let result = unfolder.transform(case.source.clone()).unwrap();
            prop_assert_eq!(&result, &case.unfolded);
            let mut in_place = case.source.clone();
            prop_assert_eq!(unfolder.transform_into(&mut in_place), Ok(()));
            prop_assert_eq!(&in_place, &result);
            prop_assert_eq!(unfolder.transform(result.clone()), Ok(result.clone()));
            prop_assert_eq!(result.clone().edit().finish(), Ok(result.clone()));
            if let Some(count) = hydrogen_count(&case.source) {
                prop_assert_eq!(hydrogen_count(&result), Some(count));
            }
            for before in case.source.atoms().iter() {
                let after = result.atom(before.id());
                prop_assert_eq!(
                    (
                        after.total_valence(),
                        after.total_degree(),
                        after.total_hydrogens()
                    ),
                    (
                        before.total_valence(),
                        before.total_degree(),
                        before.total_hydrogens()
                    )
                );
            }
        }
    }

    #[test]
    fn test_hydrogen_folder_selective_relabeling_equivariance(
        (source, selection, perm) in relabeling_fold_cases(),
    ) {
        let selected = selection
            .hydrogens
            .as_ref()
            .expect("selective relabeling case carries an explicit selection");
        let folded = HydrogenFolder::new(selection.clone())
            .transform(source.clone())
            .unwrap();
        let transported = FoldHydrogensSelection {
            hydrogens: Some(
                selected
                    .iter()
                    .map(|id| AtomId::from(perm[id.index()]))
                    .collect(),
            ),
        };
        let remapped_source = remap_molecule(
            source.clone(),
            perm.clone(),
            (0..source.bonds().count()).collect(),
        );
        let remapped_folded = HydrogenFolder::new(transported)
            .transform(remapped_source)
            .unwrap();
        let retained: Vec<usize> = (0..source.atoms().count())
            .filter(|&i| !selected.contains(&AtomId::from(i)))
            .collect();
        let mut order: Vec<usize> = (0..retained.len()).collect();
        order.sort_by_key(|&k| perm[retained[k]]);
        let mut induced_atoms = vec![0; retained.len()];
        for (image, k) in order.into_iter().enumerate() {
            induced_atoms[k] = image;
        }
        let induced_bonds = (0..folded.bonds().count()).collect();
        prop_assert_eq!(
            remap_molecule(folded, induced_atoms, induced_bonds),
            remapped_folded
        );
    }

    #[test]
    fn test_hydrogen_unfolder_selective_relabeling_equivariance(
        (source, selection, perm) in relabeling_unfold_cases(),
    ) {
        let selected = selection
            .partners
            .as_ref()
            .expect("selective relabeling case carries an explicit selection");
        let unfolder = HydrogenUnfolder::new(selection.clone());
        let unfolded = unfolder.transform(source.clone()).unwrap();
        prop_assert_eq!(unfolder.transform(unfolded.clone()), Ok(unfolded.clone()));
        let transported = UnfoldHydrogensSelection {
            partners: Some(
                selected
                    .iter()
                    .map(|id| AtomId::from(perm[id.index()]))
                    .collect(),
            ),
        };
        let remapped_source = remap_molecule(
            source.clone(),
            perm.clone(),
            (0..source.bonds().count()).collect(),
        );
        let remapped_unfolded = HydrogenUnfolder::new(transported)
            .transform(remapped_source)
            .unwrap();
        let orig_atoms = source.atoms().count();
        let orig_bonds = source.bonds().count();
        let mut added_partners = Vec::new();
        for &partner in selected {
            let count = source
                .atom(partner)
                .implicit_hydrogens()
                .as_lit()
                .expect("selected partner carries a concrete count") as usize;
            added_partners.extend(repeat_n(partner.index(), count));
        }
        let mut added_order: Vec<usize> = (0..added_partners.len()).collect();
        added_order.sort_by_key(|&j| perm[added_partners[j]]);
        let mut induced_atoms = perm;
        induced_atoms.resize(orig_atoms + added_partners.len(), 0);
        let mut induced_bonds: Vec<usize> = (0..orig_bonds + added_partners.len()).collect();
        for (new_offset, old_offset) in added_order.into_iter().enumerate() {
            induced_atoms[orig_atoms + old_offset] = orig_atoms + new_offset;
            induced_bonds[orig_bonds + old_offset] = orig_bonds + new_offset;
        }
        prop_assert_eq!(
            remap_molecule(unfolded, induced_atoms, induced_bonds),
            remapped_unfolded
        );
    }

    #[test]
    fn test_hydrogen_selective_unfold_fold_roundtrip(
        (source, unfold_selection) in partial_roundtrip_cases(),
    ) {
        let explicit = HydrogenUnfolder::new(unfold_selection)
            .transform(source.clone())
            .unwrap();
        let added_hydrogens: BTreeSet<AtomId> = (source.atoms().count()..explicit.atoms().count())
            .map(AtomId::from)
            .collect();
        let roundtripped = HydrogenFolder::new(FoldHydrogensSelection {
            hydrogens: Some(added_hydrogens),
        })
        .transform(explicit);
        prop_assert_eq!(roundtripped, Ok(source));
    }

    #[test]
    fn test_hydrogen_unfolder_full_selection_error_agreement(
        (_, source, _) in stereo_cases(),
        negative in -5i64..0,
        mismatch in prop_oneof![Just(0i64), 2i64..5],
        nonliteral in prop_oneof![
            Just(NumForm::Undetermined),
            Just(NumForm::from(vec![0, 1])),
            Just(NumForm::var("h")),
        ],
        bond in any::<bool>(),
        non_stereo_nonliteral in any::<bool>(),
    ) {
        let atom = if bond {
            source
                .atoms()
                .iter()
                .find(|atom| atom.element().as_lit() == Some(Element::C))
                .unwrap()
                .id()
        } else {
            source.stereo_atom(StereoAtomId(0)).site_id()
        };
        let all_partners = UnfoldHydrogensSelection {
            partners: Some((0..source.atoms().count()).map(AtomId::from).collect()),
        };
        let full_unfolder = HydrogenUnfolder::new(all_partners);
        for value in [NumForm::Lit(negative), NumForm::Lit(mismatch), nonliteral.clone()] {
            let mut source = source.clone();
            if non_stereo_nonliteral {
                let non_stereo = source
                    .atoms()
                    .iter()
                    .find(|atom| atom.element().as_lit() == Some(Element::F))
                    .unwrap()
                    .id();
                source.atom_mut(non_stereo).attributes_mut().implicit_hydrogens =
                    nonliteral.clone();
            }
            source.atom_mut(atom).attributes_mut().implicit_hydrogens = value;
            let unrestricted = HydrogenUnfolder::default().transform(source.clone());
            prop_assert!(unrestricted.is_err());
            prop_assert_eq!(full_unfolder.transform(source.clone()), unrestricted.clone());
            let mut in_place = source.clone();
            prop_assert_eq!(
                full_unfolder.transform_into(&mut in_place),
                Err(unrestricted.unwrap_err())
            );
            prop_assert_eq!(in_place, source);
        }
    }
}
