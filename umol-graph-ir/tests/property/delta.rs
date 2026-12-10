//! Delta and entity-update algebra.
//!
//! The parallel property families are intentional. `*_delta_diff_apply` checks
//! delta derivation and application, `*_delta_diff_identity` checks the empty
//! delta representation, and `*_form_difference_to` checks the public update
//! value and `update` operation directly. Delta inversion has its own property
//! and is not folded into each diff/application property.
//!
//! Correspondence transport (`map` / `try_map`) is exercised over generated raw
//! deltas spanning all nine entity/constraint kinds (including all six overlay
//! kinds, virtual stereo ligands, and molecule/relational constraint trees) and
//! `Deltas` batches under injective non-surjective `MoleculeCorrespondence`
//! embeddings and targeted single-reference omissions.

use std::collections::BTreeSet;
use std::fmt::Debug;
use std::ops::ControlFlow;

use proptest::prelude::*;
use umol_graph_core::Correspondence;
use umol_graph_ir::ir::{
    AromaticSystemDelta, AromaticSystemFieldChange, AromaticSystemId, AtomDelta, AtomFieldChange,
    AtomId, BondDelta, BondFieldChange, BondId, Constraint, ConstraintDelta, DativeBondDelta,
    DativeBondFieldChange, DativeBondId, Delta, Deltas, Entity, EntityPatch, MoleculeConstraint,
    MoleculeCorrespondence, MulticenterBondDelta, MulticenterBondFieldChange, MulticenterBondId,
    NoncovalentBondDelta, NoncovalentBondFieldChange, NoncovalentBondId, Normalize, NumForm,
    RelationalConstraint, StereoAtomDelta, StereoAtomFieldChange, StereoAtomId, StereoBondDelta,
    StereoBondFieldChange, StereoBondId, StereoKind, StereoLigand,
};

use crate::strategies::*;

/// Apply a `diff` (only `ModifyField` / `ModifyConstraint` deltas) to an atom state.
fn apply_atom_diff(mut attributes: AtomForm, diff: Vec<AtomDelta>) -> AtomForm {
    for d in diff {
        match d {
            AtomDelta::ModifyField { change, .. } => {
                AtomDelta::apply_field(&mut attributes, change).unwrap()
            }
            AtomDelta::ModifyConstraint { old, new, .. } => {
                AtomDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

/// Apply a `diff` (only `ModifyField` / `ModifyConstraint` deltas) to a bond state.
fn apply_bond_diff(mut attributes: BondForm, diff: Vec<BondDelta>) -> BondForm {
    for d in diff {
        match d {
            BondDelta::ModifyField { change, .. } => {
                BondDelta::apply_field(&mut attributes, change).unwrap()
            }
            BondDelta::ModifyConstraint { old, new, .. } => {
                BondDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_dative_bond_diff(
    mut attributes: DativeBondForm,
    diff: Vec<DativeBondDelta>,
) -> DativeBondForm {
    for delta in diff {
        match delta {
            DativeBondDelta::ModifyField { change, .. } => {
                DativeBondDelta::apply_field(&mut attributes, change).unwrap()
            }
            DativeBondDelta::ModifyConstraint { old, new, .. } => {
                DativeBondDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_aromatic_system_diff(
    mut attributes: AromaticSystemForm,
    diff: Vec<AromaticSystemDelta>,
) -> AromaticSystemForm {
    for delta in diff {
        match delta {
            AromaticSystemDelta::ModifyField { change, .. } => {
                AromaticSystemDelta::apply_field(&mut attributes, change).unwrap()
            }
            AromaticSystemDelta::ModifyConstraint { old, new, .. } => {
                AromaticSystemDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_multicenter_bond_diff(
    mut attributes: MulticenterBondForm,
    diff: Vec<MulticenterBondDelta>,
) -> MulticenterBondForm {
    for delta in diff {
        match delta {
            MulticenterBondDelta::ModifyField { change, .. } => {
                MulticenterBondDelta::apply_field(&mut attributes, change).unwrap()
            }
            MulticenterBondDelta::ModifyConstraint { old, new, .. } => {
                MulticenterBondDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_noncovalent_bond_diff(
    mut attributes: NoncovalentBondForm,
    diff: Vec<NoncovalentBondDelta>,
) -> NoncovalentBondForm {
    for delta in diff {
        match delta {
            NoncovalentBondDelta::ModifyField { change, .. } => {
                NoncovalentBondDelta::apply_field(&mut attributes, change).unwrap()
            }
            NoncovalentBondDelta::ModifyConstraint { old, new, .. } => {
                NoncovalentBondDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_stereo_atom_diff(
    mut attributes: StereoAtomForm,
    diff: Vec<StereoAtomDelta>,
) -> StereoAtomForm {
    for delta in diff {
        match delta {
            StereoAtomDelta::ModifyField { change, .. } => {
                StereoAtomDelta::apply_field(&mut attributes, change).unwrap()
            }
            StereoAtomDelta::ModifyConstraint { old, new, .. } => {
                StereoAtomDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn apply_stereo_bond_diff(
    mut attributes: StereoBondForm,
    diff: Vec<StereoBondDelta>,
) -> StereoBondForm {
    for delta in diff {
        match delta {
            StereoBondDelta::ModifyField { change, .. } => {
                StereoBondDelta::apply_field(&mut attributes, change).unwrap()
            }
            StereoBondDelta::ModifyConstraint { old, new, .. } => {
                StereoBondDelta::apply_constraint(&mut attributes, old, new).unwrap()
            }
            other => unreachable!("diff yields only modify deltas, got {other:?}"),
        }
    }
    attributes
}

fn atom_id_strategy() -> impl Strategy<Value = AtomId> {
    (0u32..3).prop_map(AtomId)
}

fn bond_id_strategy() -> impl Strategy<Value = BondId> {
    (0u32..3).prop_map(BondId)
}

fn atoms_strategy() -> impl Strategy<Value = [AtomId; 2]> {
    (0u32..3, 0u32..3).prop_map(|(a, b)| [AtomId(a), AtomId(b)])
}

fn atom_delta_strategy() -> BoxedStrategy<AtomDelta> {
    prop_oneof![
        (atom_id_strategy(), atom_form_strategy())
            .prop_map(|(id, attributes)| AtomDelta::Add { id, attributes })
            .boxed(),
        (atom_id_strategy(), atom_form_strategy())
            .prop_map(|(id, attributes)| AtomDelta::Remove { id, attributes })
            .boxed(),
        (atom_id_strategy(), value_basic(0..=3), value_basic(0..=3))
            .prop_map(|(id, old, new)| {
                AtomDelta::ModifyField {
                    id,
                    change: AtomFieldChange::Charge { old, new },
                }
            })
            .boxed(),
        (
            atom_id_strategy(),
            prop::option::of(atom_constraint_strategy()),
            prop::option::of(atom_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| AtomDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn bond_delta_strategy() -> BoxedStrategy<BondDelta> {
    prop_oneof![
        (bond_id_strategy(), atoms_strategy(), bond_form_strategy())
            .prop_map(|(id, atoms, attributes)| BondDelta::Add {
                id,
                atoms,
                attributes
            })
            .boxed(),
        (bond_id_strategy(), atoms_strategy(), bond_form_strategy())
            .prop_map(|(id, atoms, attributes)| BondDelta::Remove {
                id,
                atoms,
                attributes
            })
            .boxed(),
        (bond_id_strategy(), value_basic(1..=3), value_basic(1..=3))
            .prop_map(|(id, old, new)| {
                BondDelta::ModifyField {
                    id,
                    change: BondFieldChange::Order { old, new },
                }
            })
            .boxed(),
        (
            bond_id_strategy(),
            prop::option::of(bond_constraint_strategy()),
            prop::option::of(bond_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| BondDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn constraint_delta_strategy() -> impl Strategy<Value = ConstraintDelta> {
    // A small set of distinct constraints so adds/removes collide and exercise the
    // set-difference fold.
    let constraint = (0i64..3).prop_map(|sum| {
        Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(sum),
        })
    });
    prop_oneof![
        constraint.clone().prop_map(ConstraintDelta::Add),
        constraint.prop_map(ConstraintDelta::Remove),
    ]
}

fn deltas_strategy() -> BoxedStrategy<Deltas> {
    let delta = prop_oneof![
        atom_delta_strategy().prop_map(Delta::Atom),
        bond_delta_strategy().prop_map(Delta::Bond),
        constraint_delta_strategy().prop_map(Delta::Constraint),
    ];
    prop::collection::vec(delta, 0..8)
        .prop_map(Deltas::from_iter)
        .boxed()
}

fn dative_bond_id_small_strategy() -> impl Strategy<Value = DativeBondId> {
    (0u32..3).prop_map(DativeBondId)
}

fn aromatic_system_id_small_strategy() -> impl Strategy<Value = AromaticSystemId> {
    (0u32..3).prop_map(AromaticSystemId)
}

fn multicenter_bond_id_small_strategy() -> impl Strategy<Value = MulticenterBondId> {
    (0u32..3).prop_map(MulticenterBondId)
}

fn noncovalent_bond_id_small_strategy() -> impl Strategy<Value = NoncovalentBondId> {
    (0u32..3).prop_map(NoncovalentBondId)
}

fn stereo_atom_id_small_strategy() -> impl Strategy<Value = StereoAtomId> {
    (0u32..3).prop_map(StereoAtomId)
}

fn stereo_bond_id_small_strategy() -> impl Strategy<Value = StereoBondId> {
    (0u32..3).prop_map(StereoBondId)
}

fn stereo_ligand_strategy() -> impl Strategy<Value = StereoLigand> {
    (atom_id_strategy(), stereo_ligand_kind_strategy())
        .prop_map(|(atom_id, kind)| StereoLigand::new(atom_id, kind))
}

fn dative_bond_delta_strategy() -> BoxedStrategy<DativeBondDelta> {
    prop_oneof![
        (
            dative_bond_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 1..=3),
            atom_id_strategy(),
            dative_bond_strategy(),
        )
            .prop_map(|(id, donors, acceptor, attributes)| DativeBondDelta::Add {
                id,
                donors,
                acceptor,
                attributes,
            })
            .boxed(),
        (
            dative_bond_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 1..=3),
            atom_id_strategy(),
            dative_bond_strategy(),
        )
            .prop_map(
                |(id, donors, acceptor, attributes)| DativeBondDelta::Remove {
                    id,
                    donors,
                    acceptor,
                    attributes,
                }
            )
            .boxed(),
        (
            dative_bond_id_small_strategy(),
            value_basic(1..=3),
            value_basic(1..=3),
        )
            .prop_map(|(id, old, new)| DativeBondDelta::ModifyField {
                id,
                change: DativeBondFieldChange::Order { old, new },
            })
            .boxed(),
        (
            dative_bond_id_small_strategy(),
            prop::option::of(dative_bond_constraint_strategy()),
            prop::option::of(dative_bond_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| DativeBondDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn aromatic_system_delta_strategy() -> BoxedStrategy<AromaticSystemDelta> {
    prop_oneof![
        (
            aromatic_system_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 2..=4),
            aromatic_system_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| AromaticSystemDelta::Add {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            aromatic_system_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 2..=4),
            aromatic_system_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| AromaticSystemDelta::Remove {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            aromatic_system_id_small_strategy(),
            value_basic(-2..=2),
            value_basic(-2..=2),
        )
            .prop_map(|(id, old, new)| AromaticSystemDelta::ModifyField {
                id,
                change: AromaticSystemFieldChange::Charge { old, new },
            })
            .boxed(),
        (
            aromatic_system_id_small_strategy(),
            prop::option::of(raw_aromatic_system_constraint_strategy()),
            prop::option::of(raw_aromatic_system_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| AromaticSystemDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn multicenter_bond_delta_strategy() -> BoxedStrategy<MulticenterBondDelta> {
    prop_oneof![
        (
            multicenter_bond_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 2..=4),
            multicenter_bond_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| MulticenterBondDelta::Add {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            multicenter_bond_id_small_strategy(),
            prop::collection::vec(atom_id_strategy(), 2..=4),
            multicenter_bond_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| MulticenterBondDelta::Remove {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            multicenter_bond_id_small_strategy(),
            value_basic(-2..=2),
            value_basic(-2..=2),
        )
            .prop_map(|(id, old, new)| MulticenterBondDelta::ModifyField {
                id,
                change: MulticenterBondFieldChange::Charge { old, new },
            })
            .boxed(),
        (
            multicenter_bond_id_small_strategy(),
            prop::option::of(raw_multicenter_bond_constraint_strategy()),
            prop::option::of(raw_multicenter_bond_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| MulticenterBondDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn noncovalent_bond_delta_strategy() -> BoxedStrategy<NoncovalentBondDelta> {
    prop_oneof![
        (
            noncovalent_bond_id_small_strategy(),
            atoms_strategy(),
            noncovalent_bond_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| NoncovalentBondDelta::Add {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            noncovalent_bond_id_small_strategy(),
            atoms_strategy(),
            noncovalent_bond_patch_form_strategy(),
        )
            .prop_map(|(id, atoms, attributes)| NoncovalentBondDelta::Remove {
                id,
                atoms,
                attributes,
            })
            .boxed(),
        (
            noncovalent_bond_id_small_strategy(),
            noncovalent_bond_kind_form_strategy(),
            noncovalent_bond_kind_form_strategy(),
        )
            .prop_map(|(id, old, new)| NoncovalentBondDelta::ModifyField {
                id,
                change: NoncovalentBondFieldChange::Kind { old, new },
            })
            .boxed(),
        (
            noncovalent_bond_id_small_strategy(),
            prop::option::of(noncovalent_bond_constraint_strategy()),
            prop::option::of(noncovalent_bond_constraint_strategy()),
        )
            .prop_map(|(id, old, new)| NoncovalentBondDelta::ModifyConstraint { id, old, new })
            .boxed(),
    ]
    .boxed()
}

fn stereo_atom_delta_strategy() -> BoxedStrategy<StereoAtomDelta> {
    prop_oneof![
        (
            stereo_atom_id_small_strategy(),
            atom_id_strategy(),
            prop::collection::vec(stereo_ligand_strategy(), 1..=4),
            stereo_atom_form_strategy(),
        )
            .prop_map(|(id, site, ligands, attributes)| StereoAtomDelta::Add {
                id,
                site,
                ligands,
                attributes,
            })
            .boxed(),
        (
            stereo_atom_id_small_strategy(),
            atom_id_strategy(),
            prop::collection::vec(stereo_ligand_strategy(), 1..=4),
            stereo_atom_form_strategy(),
        )
            .prop_map(|(id, site, ligands, attributes)| StereoAtomDelta::Remove {
                id,
                site,
                ligands,
                attributes,
            })
            .boxed(),
        (
            stereo_atom_id_small_strategy(),
            stereo_atom_form_strategy(),
            stereo_atom_form_strategy(),
        )
            .prop_map(|(id, old, new)| StereoAtomDelta::ModifyField {
                id,
                change: StereoAtomFieldChange::Configuration {
                    old: old.configuration,
                    new: new.configuration,
                },
            })
            .boxed(),
        (
            stereo_atom_id_small_strategy(),
            prop::option::of(Just(StereoKind::Tetrahedral)),
            prop::option::of(raw_stereo_atom_constraint_strategy()),
            prop::option::of(raw_stereo_atom_constraint_strategy()),
        )
            .prop_map(|(id, kind, old, new)| StereoAtomDelta::ModifyConstraint {
                id,
                kind,
                old,
                new,
            })
            .boxed(),
    ]
    .boxed()
}

fn stereo_bond_delta_strategy() -> BoxedStrategy<StereoBondDelta> {
    prop_oneof![
        (
            stereo_bond_id_small_strategy(),
            bond_id_strategy(),
            prop::collection::vec(stereo_ligand_strategy(), 1..=4),
            stereo_bond_form_strategy(),
        )
            .prop_map(|(id, site, ligands, attributes)| StereoBondDelta::Add {
                id,
                site,
                ligands,
                attributes,
            })
            .boxed(),
        (
            stereo_bond_id_small_strategy(),
            bond_id_strategy(),
            prop::collection::vec(stereo_ligand_strategy(), 1..=4),
            stereo_bond_form_strategy(),
        )
            .prop_map(|(id, site, ligands, attributes)| StereoBondDelta::Remove {
                id,
                site,
                ligands,
                attributes,
            })
            .boxed(),
        (
            stereo_bond_id_small_strategy(),
            stereo_bond_form_strategy(),
            stereo_bond_form_strategy(),
        )
            .prop_map(|(id, old, new)| StereoBondDelta::ModifyField {
                id,
                change: StereoBondFieldChange::Configuration {
                    old: old.configuration,
                    new: new.configuration,
                },
            })
            .boxed(),
        (
            stereo_bond_id_small_strategy(),
            prop::option::of(Just(StereoKind::CisTrans)),
            prop::option::of(raw_stereo_bond_constraint_strategy()),
            prop::option::of(raw_stereo_bond_constraint_strategy()),
        )
            .prop_map(|(id, kind, old, new)| StereoBondDelta::ModifyConstraint {
                id,
                kind,
                old,
                new,
            })
            .boxed(),
    ]
    .boxed()
}

fn full_constraint_delta_strategy() -> BoxedStrategy<ConstraintDelta> {
    prop_oneof![
        raw_constraint_tree_strategy().prop_map(ConstraintDelta::Add),
        raw_constraint_tree_strategy().prop_map(ConstraintDelta::Remove),
    ]
    .boxed()
}

fn any_delta_strategy() -> BoxedStrategy<Delta> {
    prop_oneof![
        atom_delta_strategy().prop_map(Delta::Atom),
        bond_delta_strategy().prop_map(Delta::Bond),
        dative_bond_delta_strategy().prop_map(Delta::DativeBond),
        aromatic_system_delta_strategy().prop_map(Delta::AromaticSystem),
        multicenter_bond_delta_strategy().prop_map(Delta::MulticenterBond),
        noncovalent_bond_delta_strategy().prop_map(Delta::NoncovalentBond),
        stereo_atom_delta_strategy().prop_map(Delta::StereoAtom),
        stereo_bond_delta_strategy().prop_map(Delta::StereoBond),
        full_constraint_delta_strategy().prop_map(Delta::Constraint),
    ]
    .boxed()
}

fn any_deltas_strategy() -> BoxedStrategy<Deltas> {
    prop::collection::vec(any_delta_strategy(), 0..8)
        .prop_map(Deltas::from_iter)
        .boxed()
}

fn injective_table_strategy<I: Copy + Ord + From<usize> + Debug + 'static>(
    source: usize,
    target: usize,
) -> BoxedStrategy<Correspondence<I>> {
    Just((0..target).collect::<Vec<_>>())
        .prop_shuffle()
        .prop_map(move |perm| {
            let pairs = (0..source)
                .map(|i| (I::from(i), I::from(perm[i])))
                .collect();
            Correspondence::new(pairs, source, target).expect("shuffled injection is valid")
        })
        .boxed()
}

fn injective_correspondence_strategy(
    source: usize,
    target: usize,
) -> BoxedStrategy<MoleculeCorrespondence> {
    (
        injective_table_strategy::<AtomId>(source, target),
        injective_table_strategy::<BondId>(source, target),
        injective_table_strategy::<DativeBondId>(source, target),
        injective_table_strategy::<AromaticSystemId>(source, target),
        injective_table_strategy::<MulticenterBondId>(source, target),
        injective_table_strategy::<NoncovalentBondId>(source, target),
        injective_table_strategy::<StereoAtomId>(source, target),
        injective_table_strategy::<StereoBondId>(source, target),
    )
        .prop_map(
            |(
                atoms,
                bonds,
                dative,
                aromatic,
                multicenter,
                noncovalent,
                stereo_atoms,
                stereo_bonds,
            )| {
                MoleculeCorrespondence::new(
                    atoms,
                    bonds,
                    dative,
                    aromatic,
                    multicenter,
                    noncovalent,
                    stereo_atoms,
                    stereo_bonds,
                )
            },
        )
        .boxed()
}

fn identity_molecule_correspondence(size: usize) -> MoleculeCorrespondence {
    MoleculeCorrespondence::new(
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
        Correspondence::identity(size),
    )
}

fn filter_correspondence(
    correspondence: &MoleculeCorrespondence,
    keep: impl Fn(Entity) -> bool,
) -> MoleculeCorrespondence {
    fn filter_table<I: Copy + Ord + From<usize> + Into<usize> + Debug>(
        table: &Correspondence<I>,
        wrap: fn(I) -> Entity,
        keep: &impl Fn(Entity) -> bool,
    ) -> Correspondence<I> {
        let pairs = (0..table.left_count())
            .filter_map(|i| {
                let left = I::from(i);
                keep(wrap(left)).then(|| table.right_of(left).map(|right| (left, right)))?
            })
            .collect();
        Correspondence::new(pairs, table.left_count(), table.right_count())
            .expect("subset of injective correspondence remains injective")
    }
    MoleculeCorrespondence::new(
        filter_table(correspondence.atoms(), Entity::Atom, &keep),
        filter_table(correspondence.bonds(), Entity::Bond, &keep),
        filter_table(correspondence.dative_bonds(), Entity::DativeBond, &keep),
        filter_table(
            correspondence.aromatic_systems(),
            Entity::AromaticSystem,
            &keep,
        ),
        filter_table(
            correspondence.multicenter_bonds(),
            Entity::MulticenterBond,
            &keep,
        ),
        filter_table(
            correspondence.noncovalent_bonds(),
            Entity::NoncovalentBond,
            &keep,
        ),
        filter_table(correspondence.stereo_atoms(), Entity::StereoAtom, &keep),
        filter_table(correspondence.stereo_bonds(), Entity::StereoBond, &keep),
    )
}

fn collect_constraint_references(constraint: &Constraint, out: &mut BTreeSet<Entity>) {
    let _ = constraint.visit_leaves(|leaf| {
        match leaf {
            Constraint::Atom(id, _) => {
                out.insert(Entity::Atom(*id));
            }
            Constraint::Bond(id, _) => {
                out.insert(Entity::Bond(*id));
            }
            Constraint::DativeBond(id, _) => {
                out.insert(Entity::DativeBond(*id));
            }
            Constraint::AromaticSystem(id, _) => {
                out.insert(Entity::AromaticSystem(*id));
            }
            Constraint::MulticenterBond(id, _) => {
                out.insert(Entity::MulticenterBond(*id));
            }
            Constraint::NoncovalentBond(id, _) => {
                out.insert(Entity::NoncovalentBond(*id));
            }
            Constraint::StereoAtom(id, _, _) => {
                out.insert(Entity::StereoAtom(*id));
            }
            Constraint::StereoBond(id, _, _) => {
                out.insert(Entity::StereoBond(*id));
            }
            Constraint::Molecule(mol) => match mol {
                MoleculeConstraint::ChargeSum { atoms, .. }
                | MoleculeConstraint::UnpairedElectronCoupling { atoms, .. } => {
                    if let Some(atoms) = atoms {
                        out.extend(atoms.iter().copied().map(Entity::Atom));
                    }
                }
                MoleculeConstraint::BondOrderSum { bonds, .. } => {
                    if let Some(bonds) = bonds {
                        out.extend(bonds.iter().copied().map(Entity::Bond));
                    }
                }
                MoleculeConstraint::Connected => {}
                MoleculeConstraint::Path { start, end, .. } => {
                    out.insert(Entity::Atom(*start));
                    out.insert(Entity::Atom(*end));
                }
            },
            Constraint::Relational(rel) => match rel {
                RelationalConstraint::DativeBondDonors { bond, atoms }
                | RelationalConstraint::DativeBondContainsAllDonors { bond, atoms } => {
                    out.insert(Entity::DativeBond(*bond));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::DativeBondDonor { bond, atom }
                | RelationalConstraint::DativeBondAcceptor { bond, atom } => {
                    out.insert(Entity::DativeBond(*bond));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::DativeBondAllDonors { bond, .. }
                | RelationalConstraint::DativeBondAnyDonor { bond, .. }
                | RelationalConstraint::DativeBondAcceptorSatisfies { bond, .. } => {
                    out.insert(Entity::DativeBond(*bond));
                }
                RelationalConstraint::DativeBondParallels { dative, parallel } => {
                    out.insert(Entity::DativeBond(*dative));
                    out.insert(Entity::Bond(*parallel));
                }
                RelationalConstraint::AromaticSystemAtoms { system, atoms }
                | RelationalConstraint::AromaticSystemContainsAll { system, atoms } => {
                    out.insert(Entity::AromaticSystem(*system));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::AromaticSystemContains { system, atom } => {
                    out.insert(Entity::AromaticSystem(*system));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::AromaticSystemAllAtoms { system, .. }
                | RelationalConstraint::AromaticSystemAnyAtom { system, .. } => {
                    out.insert(Entity::AromaticSystem(*system));
                }
                RelationalConstraint::MulticenterBondAtoms { bond, atoms }
                | RelationalConstraint::MulticenterBondContainsAll { bond, atoms } => {
                    out.insert(Entity::MulticenterBond(*bond));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::MulticenterBondContains { bond, atom } => {
                    out.insert(Entity::MulticenterBond(*bond));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::MulticenterBondAllAtoms { bond, .. }
                | RelationalConstraint::MulticenterBondAnyAtom { bond, .. } => {
                    out.insert(Entity::MulticenterBond(*bond));
                }
                RelationalConstraint::NoncovalentBondEnds { bond, atoms } => {
                    out.insert(Entity::NoncovalentBond(*bond));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::NoncovalentBondContains { bond, atom } => {
                    out.insert(Entity::NoncovalentBond(*bond));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::NoncovalentBondEndsSatisfy { bond, .. } => {
                    out.insert(Entity::NoncovalentBond(*bond));
                }
                RelationalConstraint::StereoAtomSite { stereo_atom, atom }
                | RelationalConstraint::StereoAtomContains { stereo_atom, atom } => {
                    out.insert(Entity::StereoAtom(*stereo_atom));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::StereoAtomLigands { stereo_atom, atoms } => {
                    out.insert(Entity::StereoAtom(*stereo_atom));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::StereoAtomAllLigands { stereo_atom, .. }
                | RelationalConstraint::StereoAtomAnyLigand { stereo_atom, .. } => {
                    out.insert(Entity::StereoAtom(*stereo_atom));
                }
                RelationalConstraint::StereoBondSite { stereo_bond, bond } => {
                    out.insert(Entity::StereoBond(*stereo_bond));
                    out.insert(Entity::Bond(*bond));
                }
                RelationalConstraint::StereoBondContains { stereo_bond, atom } => {
                    out.insert(Entity::StereoBond(*stereo_bond));
                    out.insert(Entity::Atom(*atom));
                }
                RelationalConstraint::StereoBondLigands { stereo_bond, atoms } => {
                    out.insert(Entity::StereoBond(*stereo_bond));
                    out.extend(atoms.iter().copied().map(Entity::Atom));
                }
                RelationalConstraint::StereoBondAllLigands { stereo_bond, .. }
                | RelationalConstraint::StereoBondAnyLigand { stereo_bond, .. } => {
                    out.insert(Entity::StereoBond(*stereo_bond));
                }
            },
            Constraint::And(_) | Constraint::Or(_) | Constraint::Not(_) => {
                unreachable!("visit_leaves only visits non-combinator leaves")
            }
        }
        ControlFlow::<()>::Continue(())
    });
}

fn collect_delta_references(delta: &Delta, out: &mut BTreeSet<Entity>) {
    match delta {
        Delta::Atom(d) => match d {
            AtomDelta::Add { id, .. }
            | AtomDelta::Remove { id, .. }
            | AtomDelta::ModifyField { id, .. }
            | AtomDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::Atom(*id));
            }
        },
        Delta::Bond(d) => match d {
            BondDelta::Add { id, atoms, .. } | BondDelta::Remove { id, atoms, .. } => {
                out.insert(Entity::Bond(*id));
                out.extend(atoms.iter().copied().map(Entity::Atom));
            }
            BondDelta::ModifyField { id, .. } | BondDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::Bond(*id));
            }
        },
        Delta::DativeBond(d) => match d {
            DativeBondDelta::Add {
                id,
                donors,
                acceptor,
                ..
            }
            | DativeBondDelta::Remove {
                id,
                donors,
                acceptor,
                ..
            } => {
                out.insert(Entity::DativeBond(*id));
                out.extend(donors.iter().copied().map(Entity::Atom));
                out.insert(Entity::Atom(*acceptor));
            }
            DativeBondDelta::ModifyField { id, .. }
            | DativeBondDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::DativeBond(*id));
            }
        },
        Delta::AromaticSystem(d) => match d {
            AromaticSystemDelta::Add { id, atoms, .. }
            | AromaticSystemDelta::Remove { id, atoms, .. } => {
                out.insert(Entity::AromaticSystem(*id));
                out.extend(atoms.iter().copied().map(Entity::Atom));
            }
            AromaticSystemDelta::ModifyField { id, .. }
            | AromaticSystemDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::AromaticSystem(*id));
            }
        },
        Delta::MulticenterBond(d) => match d {
            MulticenterBondDelta::Add { id, atoms, .. }
            | MulticenterBondDelta::Remove { id, atoms, .. } => {
                out.insert(Entity::MulticenterBond(*id));
                out.extend(atoms.iter().copied().map(Entity::Atom));
            }
            MulticenterBondDelta::ModifyField { id, .. }
            | MulticenterBondDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::MulticenterBond(*id));
            }
        },
        Delta::NoncovalentBond(d) => match d {
            NoncovalentBondDelta::Add { id, atoms, .. }
            | NoncovalentBondDelta::Remove { id, atoms, .. } => {
                out.insert(Entity::NoncovalentBond(*id));
                out.extend(atoms.iter().copied().map(Entity::Atom));
            }
            NoncovalentBondDelta::ModifyField { id, .. }
            | NoncovalentBondDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::NoncovalentBond(*id));
            }
        },
        Delta::StereoAtom(d) => match d {
            StereoAtomDelta::Add {
                id, site, ligands, ..
            }
            | StereoAtomDelta::Remove {
                id, site, ligands, ..
            } => {
                out.insert(Entity::StereoAtom(*id));
                out.insert(Entity::Atom(*site));
                out.extend(ligands.iter().map(|l| Entity::Atom(l.atom_id)));
            }
            StereoAtomDelta::ModifyField { id, .. }
            | StereoAtomDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::StereoAtom(*id));
            }
        },
        Delta::StereoBond(d) => match d {
            StereoBondDelta::Add {
                id, site, ligands, ..
            }
            | StereoBondDelta::Remove {
                id, site, ligands, ..
            } => {
                out.insert(Entity::StereoBond(*id));
                out.insert(Entity::Bond(*site));
                out.extend(ligands.iter().map(|l| Entity::Atom(l.atom_id)));
            }
            StereoBondDelta::ModifyField { id, .. }
            | StereoBondDelta::ModifyConstraint { id, .. } => {
                out.insert(Entity::StereoBond(*id));
            }
        },
        Delta::Constraint(ConstraintDelta::Add(c) | ConstraintDelta::Remove(c)) => {
            collect_constraint_references(c, out);
        }
    }
}

proptest! {
    /// Normalize is idempotent: normalizing a normalized `Deltas` is a fixpoint.
    /// This is the confluence check — the normal form is unique, independent of the
    /// order the deltas arrived in.
    #[test]
    fn test_deltas_normalize_idempotent(deltas in deltas_strategy()) {
        if let Ok(once) = deltas.normalize() {
            prop_assert_eq!(once.clone().normalize().unwrap(), once);
        }
    }

    #[test]
    fn test_delta_inverse(reaction in comprehensive_reaction_strategy()) {
        for delta in reaction.deltas().iter() {
            prop_assert_eq!(delta.clone().inverse().inverse(), delta.clone());
        }
    }

    /// Identity correspondence preserves every delta exactly.
    #[test]
    fn test_delta_map_identity(delta in any_delta_strategy()) {
        let id = identity_molecule_correspondence(3);
        prop_assert_eq!(delta.clone().try_map(&id), Some(delta.clone()));
        prop_assert_eq!(delta.clone().map(&id), delta);
    }

    /// Identity correspondence preserves every `Deltas` collection (including order and duplicates).
    #[test]
    fn test_deltas_map_identity(deltas in any_deltas_strategy()) {
        let id = identity_molecule_correspondence(3);
        prop_assert_eq!(deltas.clone().try_map(&id), Some(deltas.clone()));
        prop_assert_eq!(deltas.clone().map(&id), deltas);
    }

    /// Sequential correspondence transport agrees with `MoleculeCorrespondence::compose`.
    #[test]
    fn test_delta_map_compose(
        delta in any_delta_strategy(),
        ab in injective_correspondence_strategy(3, 6),
        bc in injective_correspondence_strategy(6, 9),
    ) {
        let composed = ab.compose(&bc).expect("6-element target matches 6-element source");
        let sequential = delta.clone().try_map(&ab).and_then(|d| d.try_map(&bc));
        let direct = delta.clone().try_map(&composed);
        prop_assert!(direct.is_some());
        prop_assert_eq!(&sequential, &direct);
        prop_assert_eq!(delta.clone().map(&ab).map(&bc), delta.map(&composed));
    }

    /// Sequential correspondence transport on `Deltas` agrees with `MoleculeCorrespondence::compose`.
    #[test]
    fn test_deltas_map_compose(
        deltas in any_deltas_strategy(),
        ab in injective_correspondence_strategy(3, 6),
        bc in injective_correspondence_strategy(6, 9),
    ) {
        let composed = ab.compose(&bc).expect("6-element target matches 6-element source");
        let sequential = deltas.clone().try_map(&ab).and_then(|d| d.try_map(&bc));
        let direct = deltas.clone().try_map(&composed);
        prop_assert!(direct.is_some());
        prop_assert_eq!(&sequential, &direct);
        prop_assert_eq!(deltas.clone().map(&ab).map(&bc), deltas.map(&composed));
    }

    /// Correspondence transport commutes with inversion across `Delta` and all nine `*Delta` enums.
    #[test]
    fn test_delta_map_inverse_commutes(
        delta in any_delta_strategy(),
        corr in injective_correspondence_strategy(3, 6),
    ) {
        let mapped_then_inv = delta.clone().try_map(&corr).map(Delta::inverse);
        let inv_then_mapped = delta.clone().inverse().try_map(&corr);
        prop_assert!(mapped_then_inv.is_some());
        prop_assert_eq!(mapped_then_inv, inv_then_mapped);

        match delta {
            Delta::Atom(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::Bond(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::DativeBond(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::AromaticSystem(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::MulticenterBond(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::NoncovalentBond(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::StereoAtom(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::StereoBond(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
            Delta::Constraint(d) => {
                prop_assert_eq!(d.clone().map(&corr).inverse(), d.inverse().map(&corr));
            }
        }
    }

    /// Dropping any single referenced entity makes `try_map` return `None`; dropping all
    /// unreferenced entities leaves the mapped delta unchanged.
    #[test]
    fn test_delta_try_map_missing_reference(
        delta in any_delta_strategy(),
        corr in injective_correspondence_strategy(3, 6),
    ) {
        let mut referenced = BTreeSet::new();
        collect_delta_references(&delta, &mut referenced);

        let exact_cover = filter_correspondence(&corr, |e| referenced.contains(&e));
        prop_assert_eq!(
            delta.clone().try_map(&exact_cover),
            delta.clone().try_map(&corr),
        );

        for missing in referenced {
            let partial = filter_correspondence(&corr, |e| e != missing);
            prop_assert_eq!(delta.clone().try_map(&partial), None);
        }
    }

    /// Dropping any entity referenced by any entry in `Deltas` causes `try_map` to return `None`.
    #[test]
    fn test_deltas_try_map_missing_reference(
        deltas in any_deltas_strategy(),
        corr in injective_correspondence_strategy(3, 6),
    ) {
        let mut referenced = BTreeSet::new();
        for delta in deltas.iter() {
            collect_delta_references(delta, &mut referenced);
        }

        let exact_cover = filter_correspondence(&corr, |e| referenced.contains(&e));
        prop_assert_eq!(
            deltas.clone().try_map(&exact_cover),
            deltas.clone().try_map(&corr),
        );

        for missing in referenced {
            let partial = filter_correspondence(&corr, |e| e != missing);
            prop_assert_eq!(deltas.clone().try_map(&partial), None);
        }
    }

    /// `apply(lhs, diff(lhs, rhs)) == rhs` for atoms — the patch algebra law.
    #[test]
    fn test_atom_delta_diff_apply(lhs in atom_form_strategy(), rhs in atom_form_strategy()) {
        let diff = AtomDelta::diff(AtomId(0), &lhs, &rhs);
        prop_assert_eq!(apply_atom_diff(lhs, diff), rhs);
    }

    /// `diff(x, x)` is empty and applying it is the identity (atoms).
    #[test]
    fn test_atom_delta_diff_identity(atom in atom_form_strategy()) {
        let diff = AtomDelta::diff(AtomId(0), &atom, &atom);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_atom_diff(atom.clone(), diff), atom);
    }

    /// Applying the directed atom update recovers the target up to normalized equivalence.
    #[test]
    fn test_atom_form_difference_to(lhs in atom_form_strategy(), rhs in atom_form_strategy()) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_unpaired_electrons_form_difference_to(
        lhs in unpaired_electrons_strategy(),
        rhs in unpaired_electrons_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert_eq!(lhs.update(&update), rhs);
    }

    /// `apply(lhs, diff(lhs, rhs)) == rhs` for bonds.
    #[test]
    fn test_bond_delta_diff_apply(lhs in bond_form_strategy(), rhs in bond_form_strategy()) {
        let diff = BondDelta::diff(BondId(0), &lhs, &rhs);
        prop_assert_eq!(apply_bond_diff(lhs, diff), rhs);
    }

    /// `diff(x, x)` is empty and applying it is the identity (bonds).
    #[test]
    fn test_bond_delta_diff_identity(bond in bond_form_strategy()) {
        let diff = BondDelta::diff(BondId(0), &bond, &bond);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_bond_diff(bond.clone(), diff), bond);
    }

    /// Applying the directed bond update recovers the target up to normalized equivalence.
    #[test]
    fn test_bond_form_difference_to(lhs in bond_form_strategy(), rhs in bond_form_strategy()) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_dative_bond_delta_diff_apply(
        lhs in dative_bond_strategy(),
        rhs in dative_bond_strategy(),
    ) {
        let diff = DativeBondDelta::diff(DativeBondId(0), &lhs, &rhs);
        prop_assert_eq!(apply_dative_bond_diff(lhs, diff), rhs);
    }

    #[test]
    fn test_dative_bond_delta_diff_identity(bond in dative_bond_strategy()) {
        let diff = DativeBondDelta::diff(DativeBondId(0), &bond, &bond);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_dative_bond_diff(bond.clone(), diff), bond);
    }

    #[test]
    fn test_dative_bond_form_difference_to(
        lhs in dative_bond_strategy(),
        rhs in dative_bond_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_aromatic_system_delta_diff_apply(
        lhs in aromatic_system_patch_form_strategy(),
        rhs in aromatic_system_patch_form_strategy(),
    ) {
        let diff = AromaticSystemDelta::diff(AromaticSystemId(0), &lhs, &rhs);
        prop_assert_eq!(apply_aromatic_system_diff(lhs, diff), rhs);
    }

    #[test]
    fn test_aromatic_system_delta_diff_identity(system in aromatic_system_patch_form_strategy()) {
        let diff = AromaticSystemDelta::diff(AromaticSystemId(0), &system, &system);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_aromatic_system_diff(system.clone(), diff), system);
    }

    #[test]
    fn test_aromatic_system_form_difference_to(
        lhs in aromatic_system_patch_form_strategy(),
        rhs in aromatic_system_patch_form_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_multicenter_bond_delta_diff_apply(
        lhs in multicenter_bond_patch_form_strategy(),
        rhs in multicenter_bond_patch_form_strategy(),
    ) {
        let diff = MulticenterBondDelta::diff(MulticenterBondId(0), &lhs, &rhs);
        prop_assert_eq!(apply_multicenter_bond_diff(lhs, diff), rhs);
    }

    #[test]
    fn test_multicenter_bond_delta_diff_identity(bond in multicenter_bond_patch_form_strategy()) {
        let diff = MulticenterBondDelta::diff(MulticenterBondId(0), &bond, &bond);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_multicenter_bond_diff(bond.clone(), diff), bond);
    }

    #[test]
    fn test_multicenter_bond_form_difference_to(
        lhs in multicenter_bond_patch_form_strategy(),
        rhs in multicenter_bond_patch_form_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_noncovalent_bond_delta_diff_apply(
        lhs in noncovalent_bond_patch_form_strategy(),
        rhs in noncovalent_bond_patch_form_strategy(),
    ) {
        let diff = NoncovalentBondDelta::diff(NoncovalentBondId(0), &lhs, &rhs);
        prop_assert_eq!(apply_noncovalent_bond_diff(lhs, diff), rhs);
    }

    #[test]
    fn test_noncovalent_bond_delta_diff_identity(bond in noncovalent_bond_patch_form_strategy()) {
        let diff = NoncovalentBondDelta::diff(NoncovalentBondId(0), &bond, &bond);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_noncovalent_bond_diff(bond.clone(), diff), bond);
    }

    #[test]
    fn test_noncovalent_bond_form_difference_to(
        lhs in noncovalent_bond_patch_form_strategy(),
        rhs in noncovalent_bond_patch_form_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    #[test]
    fn test_stereo_atom_delta_diff_apply(
        lhs in stereo_atom_form_strategy(),
        rhs in stereo_atom_form_strategy(),
    ) {
        let diff = StereoAtomDelta::diff(StereoAtomId(0), &lhs, &rhs);
        prop_assert!(apply_stereo_atom_diff(lhs, diff).normalized_eq(&rhs));
    }

    #[test]
    fn test_stereo_atom_delta_diff_identity(atom in stereo_atom_form_strategy()) {
        let diff = StereoAtomDelta::diff(StereoAtomId(0), &atom, &atom);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_stereo_atom_diff(atom.clone(), diff), atom);
    }

    #[test]
    fn test_stereo_atom_form_difference_to(
        lhs in stereo_atom_form_strategy(),
        rhs in stereo_atom_form_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    /// The same update law holds on normalizable raw forms, including vacuous payloads.
    #[test]
    fn test_stereo_atom_form_difference_to_raw(
        source in raw_stereo_atom_form_strategy(),
        target in raw_stereo_atom_form_strategy(),
    ) {
        if source.clone().normalize().is_ok() && target.clone().normalize().is_ok() {
            prop_assert!(source.update(&source.difference_to(&target)).normalized_eq(&target));
        }
    }

    #[test]
    fn test_stereo_bond_delta_diff_apply(
        lhs in stereo_bond_form_strategy(),
        rhs in stereo_bond_form_strategy(),
    ) {
        let diff = StereoBondDelta::diff(StereoBondId(0), &lhs, &rhs);
        prop_assert!(apply_stereo_bond_diff(lhs, diff).normalized_eq(&rhs));
    }

    #[test]
    fn test_stereo_bond_delta_diff_identity(bond in stereo_bond_form_strategy()) {
        let diff = StereoBondDelta::diff(StereoBondId(0), &bond, &bond);
        prop_assert!(diff.is_empty());
        prop_assert_eq!(apply_stereo_bond_diff(bond.clone(), diff), bond);
    }

    #[test]
    fn test_stereo_bond_form_difference_to(
        lhs in stereo_bond_form_strategy(),
        rhs in stereo_bond_form_strategy(),
    ) {
        let update = lhs.difference_to(&rhs);
        prop_assert!(lhs.update(&update).normalized_eq(&rhs));
    }

    /// The same update law holds on normalizable raw forms, including vacuous payloads.
    #[test]
    fn test_stereo_bond_form_difference_to_raw(
        source in raw_stereo_bond_form_strategy(),
        target in raw_stereo_bond_form_strategy(),
    ) {
        if source.clone().normalize().is_ok() && target.clone().normalize().is_ok() {
            prop_assert!(source.update(&source.difference_to(&target)).normalized_eq(&target));
        }
    }
}
