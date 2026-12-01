//! Reaction DPO dependency checks:
//! - Structural deletions must be dangling-free: removing an atom or bond must also remove every
//!   dependent bond or overlay (including aromatic internal bonds and stereo site/ligand bonds).
//! - Virtual-ligand count changes (`#h`/`#n`) must remain compatible with retained stereo frames.
//!
//! Operates on the permissive `Reaction` (Stage 1 rule-intrinsic validity) and provides the shared
//! per-molecule dependency checks used by reaction application (Stage 2 host-match gluing).

use std::collections::{BTreeMap, BTreeSet, HashSet};

use thiserror::Error;
use umol_graph_core::NodeId;

use super::super::delta::{
    AromaticSystemDelta, AtomDelta, BondDelta, DativeBondDelta, Delta, Deltas,
    MulticenterBondDelta, NoncovalentBondDelta, StereoAtomDelta, StereoBondDelta,
};
use super::super::edit::AtomFieldChange;
use super::super::entity::Entity;
use super::super::id::{
    AromaticSystemId, AtomId, BondId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    StereoAtomId, StereoBondId,
};
use super::super::ligand::{StereoLigand, StereoLigandKind};
use super::super::molecule::Molecule;
use super::super::num::NumForm;
use super::super::stereo::check_stereo_virtual_ligands;
use super::super::traits::Normalize;

/// Rule-intrinsic DPO dependency contradiction detected on a reaction's `lhs` and `deltas`.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum DpoContradiction {
    /// Explicitly removing `removed` leaves retained `dependent` dangling (including aromatic
    /// internal bonds and stereo site or actual-atom ligand bonds).
    #[error("deleted {removed} leaves dangling {dependent}")]
    Dangling { removed: Entity, dependent: Entity },
    /// Modifying `implicit_hydrogens` or `lone_pairs` on surviving `atom` produces post-delta
    /// counts incompatible with the virtual ligands of retained stereo `dependent`.
    #[error("modified atom {atom} contradicts virtual ligands of {dependent}")]
    VirtualLigand { atom: AtomId, dependent: Entity },
}

/// Entity ids explicitly removed from a molecule during reaction application or rule validation.
#[derive(Default)]
pub(crate) struct RemovedEntities {
    pub(crate) atoms: BTreeSet<AtomId>,
    pub(crate) bonds: BTreeSet<BondId>,
    pub(crate) dative_bonds: HashSet<DativeBondId>,
    pub(crate) aromatic_systems: HashSet<AromaticSystemId>,
    pub(crate) multicenter_bonds: HashSet<MulticenterBondId>,
    pub(crate) noncovalent_bonds: HashSet<NoncovalentBondId>,
    pub(crate) stereo_atoms: HashSet<StereoAtomId>,
    pub(crate) stereo_bonds: HashSet<StereoBondId>,
}

/// Check rule-intrinsic DPO dependencies on `lhs` under `deltas`:
/// every LHS bond or overlay depending on a deleted LHS atom/bond is also removed, and every
/// LHS `#h`/`#n` modification remains compatible with retained LHS stereo virtual ligands.
pub(crate) fn check_reaction_dpo(lhs: &Molecule, deltas: &Deltas) -> Result<(), DpoContradiction> {
    let mut removed = RemovedEntities::default();
    let mut modified_virtual_counts: BTreeMap<AtomId, (Option<&NumForm>, Option<&NumForm>)> =
        BTreeMap::new();

    for delta in deltas.iter() {
        match delta {
            Delta::Atom(AtomDelta::Remove { id, .. }) => {
                removed.atoms.insert(*id);
            }
            Delta::Atom(AtomDelta::ModifyField { id, change }) => match change {
                AtomFieldChange::ImplicitHydrogens { new, .. } => {
                    modified_virtual_counts.entry(*id).or_default().0 = Some(new);
                }
                AtomFieldChange::LonePairs { new, .. } => {
                    modified_virtual_counts.entry(*id).or_default().1 = Some(new);
                }
                _ => {}
            },
            Delta::Bond(BondDelta::Remove { id, .. }) => {
                removed.bonds.insert(*id);
            }
            Delta::DativeBond(DativeBondDelta::Remove { id, .. }) => {
                removed.dative_bonds.insert(*id);
            }
            Delta::AromaticSystem(AromaticSystemDelta::Remove { id, .. }) => {
                removed.aromatic_systems.insert(*id);
            }
            Delta::MulticenterBond(MulticenterBondDelta::Remove { id, .. }) => {
                removed.multicenter_bonds.insert(*id);
            }
            Delta::NoncovalentBond(NoncovalentBondDelta::Remove { id, .. }) => {
                removed.noncovalent_bonds.insert(*id);
            }
            Delta::StereoAtom(StereoAtomDelta::Remove { id, .. }) => {
                removed.stereo_atoms.insert(*id);
            }
            Delta::StereoBond(StereoBondDelta::Remove { id, .. }) => {
                removed.stereo_bonds.insert(*id);
            }
            _ => {}
        }
    }

    check_dangling_dependencies(lhs, &removed)?;
    check_virtual_ligand_dependencies(lhs, &modified_virtual_counts, &removed)?;
    Ok(())
}

/// Check structural DPO dangling dependencies for explicit atom and bond removals on `molecule`.
pub(crate) fn check_dangling_dependencies(
    molecule: &Molecule,
    removed: &RemovedEntities,
) -> Result<(), DpoContradiction> {
    for &atom in &removed.atoms {
        let view = molecule.atom(atom);
        for bond in view.bond_ids() {
            if !removed.bonds.contains(&bond) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::Bond(bond),
                });
            }
        }
        for dative in view.dative_bond_ids() {
            if !removed.dative_bonds.contains(&dative) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::DativeBond(dative),
                });
            }
        }
        if let Some(system) = view.aromatic_system_id() {
            if !removed.aromatic_systems.contains(&system) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::AromaticSystem(system),
                });
            }
        }
        for multicenter in view.multicenter_bond_ids() {
            if !removed.multicenter_bonds.contains(&multicenter) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::MulticenterBond(multicenter),
                });
            }
        }
        for noncovalent in view.noncovalent_bond_ids() {
            if !removed.noncovalent_bonds.contains(&noncovalent) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::NoncovalentBond(noncovalent),
                });
            }
        }
        for stereo_atom in molecule.stereo_atoms().incident_ids(atom) {
            if !removed.stereo_atoms.contains(&stereo_atom) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::StereoAtom(stereo_atom),
                });
            }
        }
        for stereo_bond in molecule.stereo_bonds().incident_to_atom_ids(atom) {
            if !removed.stereo_bonds.contains(&stereo_bond) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Atom(atom),
                    dependent: Entity::StereoBond(stereo_bond),
                });
            }
        }
    }

    for &bond in &removed.bonds {
        let [first, second] = molecule.bond(bond).atom_ids();
        if let Some(system) = molecule.atom(first).aromatic_system_id() {
            if molecule.atom(second).aromatic_system_id() == Some(system)
                && !removed.aromatic_systems.contains(&system)
            {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Bond(bond),
                    dependent: Entity::AromaticSystem(system),
                });
            }
        }
        if let Some(stereo_bond) = molecule.stereo_bonds().at_id(bond) {
            if !removed.stereo_bonds.contains(&stereo_bond) {
                return Err(DpoContradiction::Dangling {
                    removed: Entity::Bond(bond),
                    dependent: Entity::StereoBond(stereo_bond),
                });
            }
        }
        for (site, ligand) in [(first, second), (second, first)] {
            if let Some(view) = molecule.stereo_atoms().at(site) {
                if !removed.stereo_atoms.contains(&view.id())
                    && view
                        .ligand_ids()
                        .contains(&StereoLigand::new(ligand, StereoLigandKind::Atom))
                {
                    return Err(DpoContradiction::Dangling {
                        removed: Entity::Bond(bond),
                        dependent: Entity::StereoAtom(view.id()),
                    });
                }
            }
            for view in molecule.stereo_bonds().incident_as_site(site) {
                if removed.stereo_bonds.contains(&view.id()) {
                    continue;
                }
                let [end_a, end_b] = view.site().atom_ids();
                let ligands = view.ligand_ids();
                let survives = |block: &[StereoLigand], endpoint: AtomId, opposite: AtomId| {
                    block.iter().all(|ligand| match ligand.kind {
                        StereoLigandKind::Atom => {
                            ligand.atom_id != opposite
                                && molecule
                                    .raw_graph()
                                    .find_edge(NodeId::from(endpoint), NodeId::from(ligand.atom_id))
                                    .is_some_and(|id| !removed.bonds.contains(&BondId::from(id)))
                        }
                        StereoLigandKind::ImplicitHydrogen
                        | StereoLigandKind::LonePair
                        | StereoLigandKind::Virtual => ligand.atom_id == endpoint,
                    })
                };
                if !(survives(&ligands[..2], end_a, end_b) && survives(&ligands[2..], end_b, end_a)
                    || survives(&ligands[..2], end_b, end_a)
                        && survives(&ligands[2..], end_a, end_b))
                {
                    return Err(DpoContradiction::Dangling {
                        removed: Entity::Bond(bond),
                        dependent: Entity::StereoBond(view.id()),
                    });
                }
            }
        }
    }

    Ok(())
}

/// Check virtual-ligand `#h`/`#n` dependencies for surviving atoms whose counts actually change.
pub(crate) fn check_virtual_ligand_dependencies(
    molecule: &Molecule,
    modified_counts: &BTreeMap<AtomId, (Option<&NumForm>, Option<&NumForm>)>,
    removed: &RemovedEntities,
) -> Result<(), DpoContradiction> {
    for (&atom, &(new_h, new_n)) in modified_counts {
        if removed.atoms.contains(&atom) {
            continue;
        }
        let view = molecule.atom(atom);
        let h_changed = new_h.is_some_and(|new| !view.implicit_hydrogens().normalized_eq(new));
        let n_changed = new_n.is_some_and(|new| !view.lone_pairs().normalized_eq(new));
        if !h_changed && !n_changed {
            continue;
        }
        let post_h = new_h.unwrap_or_else(|| view.implicit_hydrogens());
        let post_n = new_n.unwrap_or_else(|| view.lone_pairs());

        if let Some(stereo) = molecule.stereo_atoms().at(atom) {
            if !removed.stereo_atoms.contains(&stereo.id())
                && !check_stereo_virtual_ligands(stereo.ligand_ids(), atom, post_h, post_n)
            {
                return Err(DpoContradiction::VirtualLigand {
                    atom,
                    dependent: Entity::StereoAtom(stereo.id()),
                });
            }
        }
        for stereo in molecule.stereo_bonds().incident_as_site(atom) {
            if !removed.stereo_bonds.contains(&stereo.id())
                && !check_stereo_virtual_ligands(stereo.ligand_ids(), atom, post_h, post_n)
            {
                return Err(DpoContradiction::VirtualLigand {
                    atom,
                    dependent: Entity::StereoBond(stereo.id()),
                });
            }
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use umol_chem::element::Element;

    use super::super::super::aromatic::AromaticSystemForm;
    use super::super::super::atom::AtomForm;
    use super::super::super::bond::BondForm;
    use super::super::super::constraint::Constraints;
    use super::super::super::dative::DativeBondForm;
    use super::super::super::edit::StereoAtomFieldChange;
    use super::super::super::molecule::{Molecule, MoleculeEntries};
    use super::super::super::multicenter::MulticenterBondForm;
    use super::super::super::noncovalent::{NoncovalentBondForm, NoncovalentBondKind};
    use super::super::super::reaction::Reaction;
    use super::super::super::stereo::{StereoAtomForm, StereoBondForm, StereoKind};
    use super::*;

    #[rstest]
    #[case::co_deleted(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Deltas::from_iter([
            Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            }),
            Delta::Bond(BondDelta::Remove {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::from_order(1),
            }),
        ]),
    ))]
    #[case::no_deletion(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Deltas::new(),
    ))]
    #[case::isolated_atom(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            bonds: vec![],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
            id: AtomId(0),
            attributes: AtomForm::from_element(Element::C),
        })]),
    ))]
    #[case::co_deleted_aromatic_internal_bond(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![1, 1]),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([
            Delta::Bond(BondDelta::Remove {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::from_order(1),
            }),
            Delta::AromaticSystem(AromaticSystemDelta::Remove {
                id: AromaticSystemId(0),
                atoms: vec![AtomId(0), AtomId(1)],
                attributes: AromaticSystemForm::from_electrons(vec![1, 1]),
            }),
        ]),
    ))]
    #[case::co_deleted_stereo_atom_virtual_h(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                AtomForm::from_element(Element::O),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([
            Delta::StereoAtom(StereoAtomDelta::Remove {
                id: StereoAtomId(0),
                site: AtomId(0),
                ligands: vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                ],
                attributes: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            }),
        ]),
    ))]
    #[case::virtual_h_open_compatible_count(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                AtomForm::from_element(Element::O),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
            id: AtomId(0),
            change: AtomFieldChange::ImplicitHydrogens {
                old: NumForm::Lit(1),
                new: NumForm::lit_set([0, 1]),
            },
        })]),
    ))]
    #[case::virtual_h_noop_delta_skipped(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C).with_implicit_hydrogens(0),
                AtomForm::from_element(Element::O),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
            id: AtomId(0),
            change: AtomFieldChange::ImplicitHydrogens {
                old: NumForm::Lit(0),
                new: NumForm::Lit(0),
            },
        })]),
    ))]
    #[case::virtual_generic_backed_by_open_lp(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N).with_implicit_hydrogens(1),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
            id: AtomId(0),
            change: AtomFieldChange::ImplicitHydrogens {
                old: NumForm::Lit(1),
                new: NumForm::Lit(0),
            },
        })]),
    ))]
    #[case::virtual_generic_shifted_to_lp(Reaction::new(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N)
                    .with_implicit_hydrogens(1)
                    .with_lone_pairs(0),
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::F),
                AtomForm::from_element(Element::Cl),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
                (AtomId(0), AtomId(3), BondForm::from_order(1)),
            ],
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
            )],
            ..Default::default()
        }),
        Deltas::from_iter([
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            }),
            Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::LonePairs {
                    old: NumForm::Lit(0),
                    new: NumForm::Lit(1),
                },
            }),
        ]),
    ))]
    fn test_check_reaction_dpo(#[case] reaction: Reaction) {
        assert_eq!(check_reaction_dpo(&reaction.lhs, &reaction.deltas), Ok(()));
    }

    #[rstest]
    #[case::atom_bond(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::O)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::Bond(BondId(0)),
        }
    )]
    #[case::atom_dative(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::N), AtomForm::from_element(Element::B)],
                dative: vec![(vec![AtomId(0)], AtomId(1), DativeBondForm::from_order(1))],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::N),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::DativeBond(DativeBondId(0)),
        }
    )]
    #[case::atom_aromatic(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
                aromatic: vec![(vec![AtomId(0), AtomId(1)], AromaticSystemForm::from_electrons(vec![1, 2]))],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::C),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::AromaticSystem(AromaticSystemId(0)),
        }
    )]
    #[case::atom_multicenter(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::B),
                    AtomForm::from_element(Element::H),
                    AtomForm::from_element(Element::B),
                ],
                multicenter: vec![(vec![AtomId(0), AtomId(1), AtomId(2)], MulticenterBondForm::from_electrons(vec![3, 5, 7]))],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::B),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::MulticenterBond(MulticenterBondId(0)),
        }
    )]
    #[case::atom_noncovalent(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::O)],
                noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::from_kind(NoncovalentBondKind::HydrogenBond))],
                constraints: Constraints::new(),
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::Remove {
                id: AtomId(0),
                attributes: AtomForm::from_element(Element::O),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(0)),
            dependent: Entity::NoncovalentBond(NoncovalentBondId(0)),
        }
    )]
    #[case::atom_stereo_atom(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                ],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    ],
                    StereoAtomForm::default(),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(1),
                    attributes: AtomForm::from_element(Element::F),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(0),
                    atoms: [AtomId(0), AtomId(1)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(1)),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::atom_stereo_bond(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                ],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::Remove {
                    id: AtomId(2),
                    attributes: AtomForm::from_element(Element::F),
                }),
                Delta::Bond(BondDelta::Remove {
                    id: BondId(1),
                    atoms: [AtomId(0), AtomId(2)],
                    attributes: BondForm::from_order(1),
                }),
            ]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Atom(AtomId(2)),
            dependent: Entity::StereoBond(StereoBondId(0)),
        }
    )]
    #[case::bond_aromatic_internal(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
                aromatic: vec![(
                    vec![AtomId(0), AtomId(1)],
                    AromaticSystemForm::from_electrons(vec![1, 1]),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::Remove {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::from_order(1),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Bond(BondId(0)),
            dependent: Entity::AromaticSystem(AromaticSystemId(0)),
        }
    )]
    #[case::bond_stereo_atom_ligand(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                    AtomForm::from_element(Element::Br),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::Remove {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::from_order(1),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Bond(BondId(0)),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::bond_stereo_bond_site(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::C)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(2))],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                        StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::Remove {
                id: BondId(0),
                atoms: [AtomId(0), AtomId(1)],
                attributes: BondForm::from_order(2),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Bond(BondId(0)),
            dependent: Entity::StereoBond(StereoBondId(0)),
        }
    )]
    #[case::bond_stereo_bond_ligand(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                ],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Bond(BondDelta::Remove {
                id: BondId(1),
                atoms: [AtomId(0), AtomId(2)],
                attributes: BondForm::from_order(1),
            })]),
        ),
        DpoContradiction::Dangling {
            removed: Entity::Bond(BondId(1)),
            dependent: Entity::StereoBond(StereoBondId(0)),
        }
    )]
    #[case::virtual_stereo_atom_h_drop(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            })]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::virtual_stereo_atom_h_raise(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(2),
                },
            })]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::virtual_stereo_atom_lp_drop(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::S).with_lone_pairs(1),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::LonePairs {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            })]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::virtual_stereo_atom_generic_both_incompatible(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C)
                        .with_implicit_hydrogens(1)
                        .with_lone_pairs(0),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(0),
                change: AtomFieldChange::ImplicitHydrogens {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            })]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::virtual_stereo_atom_kind_change_keeps_frame(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::O),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_atoms: vec![(
                    AtomId(0),
                    vec![
                        StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::StereoAtom(StereoAtomDelta::ModifyField {
                    id: StereoAtomId(0),
                    change: StereoAtomFieldChange::Configuration {
                        old: StereoAtomForm::new(StereoKind::Tetrahedral, 0_u32).configuration,
                        new: StereoAtomForm::new(StereoKind::SquarePlanar, 0_u32).configuration,
                    },
                }),
                Delta::Atom(AtomDelta::ModifyField {
                    id: AtomId(0),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: NumForm::Lit(1),
                        new: NumForm::Lit(0),
                    },
                }),
            ]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoAtom(StereoAtomId(0)),
        }
    )]
    #[case::virtual_stereo_bond_h_raise(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(1), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([
                Delta::Atom(AtomDelta::ModifyField {
                    id: AtomId(0),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: NumForm::Lit(1),
                        new: NumForm::Lit(2),
                    },
                }),
                Delta::Atom(AtomDelta::ModifyField {
                    id: AtomId(1),
                    change: AtomFieldChange::ImplicitHydrogens {
                        old: NumForm::Lit(1),
                        new: NumForm::Lit(2),
                    },
                }),
            ]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(0),
            dependent: Entity::StereoBond(StereoBondId(0)),
        }
    )]
    #[case::virtual_stereo_bond_lp_drop(
        Reaction::new(
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C).with_implicit_hydrogens(1),
                    AtomForm::from_element(Element::N).with_lone_pairs(1),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::O),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(1), AtomId(3), BondForm::from_order(1)),
                ],
                stereo_bonds: vec![(
                    BondId(0),
                    vec![
                        StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                        StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                        StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
                    ],
                    StereoBondForm::new(StereoKind::CisTrans, 0_u32),
                )],
                ..Default::default()
            }),
            Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                id: AtomId(1),
                change: AtomFieldChange::LonePairs {
                    old: NumForm::Lit(1),
                    new: NumForm::Lit(0),
                },
            })]),
        ),
        DpoContradiction::VirtualLigand {
            atom: AtomId(1),
            dependent: Entity::StereoBond(StereoBondId(0)),
        }
    )]
    fn test_check_reaction_dpo_error(
        #[case] reaction: Reaction,
        #[case] expected: DpoContradiction,
    ) {
        assert_eq!(
            check_reaction_dpo(&reaction.lhs, &reaction.deltas),
            Err(expected)
        );
    }
}
