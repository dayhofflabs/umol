//! Molecule graph-symmetry data, queries, colors and remapping checks.

use std::collections::BTreeSet;
use std::ops::ControlFlow;

use umol_graph_core::{AutomorphismAlgorithm, AutomorphismGroup, NodeId};
use umol_perm::{DynPermutation, Orientation, Permutation, StabilizerChain};

use super::super::edit::collect_constraint_entities;
use super::super::electrons::ElectronCountsForm;
use super::super::entity::{DescriptionLevel, Entity};
use super::super::error::Contradiction;
use super::super::id::{AtomId, AtomPosition, BondId, StereoAtomId, StereoBondId};
use super::super::incidence::{
    Incidence, IncidenceEdge, IncidenceEdgeId, IncidenceGraph, IncidenceLevel, IncidenceNodeId,
};
use super::super::ligand::{StereoLigand, StereoLigandKind};
use super::super::stereo::integrity::{check_stereo_atom_kind, check_stereo_bond_kind};
use super::super::stereo::{
    coset_apply_permutation, StereoConfigurationForm, StereoCoset, StereoKind, StereogenicSiteKind,
};
use super::super::symmetry::{
    rank_colors, remapping_exists, remapping_preserves_incidences, visit_remapping_candidates,
    AutomorphismAdapter, AutomorphismGenerators, InitialColors, OrderedPartition,
    SUBGROUP_SEARCH_NODE_BUDGET,
};
use super::super::traits::{AsColor, AsLit, FrameTransport, Normalize, Reframe};
use super::super::view::GraphSymmetryView;
use super::canonicalize::remapping_from_images;
use super::Molecule;

/// Auxiliary search data computed for a molecule's graph-symmetry readings.
///
/// The value holds incidence, colors, a partition, constitutional automorphism data and config,
/// without a molecule.
/// Queries read a separately supplied molecule. The data must describe that molecule for
/// meaningful results; after changing the molecule, compute new data. Pairing mismatched
/// data and a molecule does not panic but has no specified semantic result.
///
/// # Semantic properties
///
/// Cloning preserves the computed data and its contextual requirements. Computation and
/// queries preserve the supplied molecule's exact representation without normalization.
#[derive(Clone, Debug)]
pub struct GraphSymmetry {
    incidence: IncidenceGraph,
    adapter: AutomorphismAdapter,
    partition: OrderedPartition,
    cell_indices: Vec<u32>,
    automorphisms: Option<Box<AutomorphismGroup>>,
    config: GraphSymmetryConfig,
}

impl GraphSymmetry {
    pub(crate) fn cell(&self, entity: Entity) -> Option<u32> {
        self.incidence
            .node_of(entity)
            .map(|node| self.cell_indices[node.index()])
    }

    fn has_site(&self, molecule: &Molecule, site: Entity) -> bool {
        match site {
            Entity::Atom(atom) => self.cell(Entity::Atom(atom)).is_some(),
            Entity::Bond(bond) => {
                self.incidence.bond_edge(bond).is_some()
                    && molecule.bonds().get(bond).is_some_and(|view| {
                        view.atom_ids()
                            .iter()
                            .all(|&atom| self.cell(Entity::Atom(atom)).is_some())
                    })
            }
            _ => false,
        }
    }
}

impl Molecule {
    /// Compute graph-symmetry data and return a view borrowing this molecule.
    ///
    /// Forms are read as supplied. Encoding-incompatible attributes receive distinct entity
    /// colors, giving singleton atom orbits. This fallback does not diagnose the attributes.
    pub fn graph_symmetry(&self, config: &GraphSymmetryConfig) -> GraphSymmetryView<'_> {
        let incidence = self.incidence_graph(IncidenceLevel::Constitution);
        let stereo_compatible = self
            .stereo_atoms()
            .ids()
            .all(|id| stereo_atom_compatible(self, id, config.include_constraints))
            && self
                .stereo_bonds()
                .ids()
                .all(|id| stereo_bond_compatible(self, id, config.include_constraints));
        let colors = initial_colors(
            self,
            &incidence,
            DescriptionLevel::Constitution,
            config.include_constraints,
        )
        .and_then(|colors| {
            if stereo_compatible {
                Ok(colors)
            } else {
                Err(Contradiction)
            }
        })
        .unwrap_or_else(|_| InitialColors {
            entities: (0..incidence.node_count() as u32).collect(),
            edges: (incidence.node_count() as u32
                ..(incidence.node_count() + incidence.edge_count()) as u32)
                .collect(),
        });
        let adapter = AutomorphismAdapter::new(&incidence, &colors);
        let partition = OrderedPartition::from_descriptors(adapter.node_colors());
        let atom_colors_distinct = partition.cells.iter().all(|cell| {
            cell.len() == 1
                || !matches!(
                    incidence.entity(IncidenceNodeId::from(cell[0])),
                    Entity::Atom(_)
                )
        });
        let partition = if atom_colors_distinct {
            partition.refine(adapter.graph(), adapter.edge_colors())
        } else {
            partition
        };
        let (partition, automorphisms) = if partition.first_non_singleton_cell().is_none() {
            (partition, None)
        } else {
            let automorphisms = adapter.graph().automorphisms(
                |node| adapter.node_color(node),
                |edge| adapter.edge_color(edge),
                config.automorphism_algorithm,
            );
            let descriptors = adapter
                .graph()
                .node_ids()
                .map(|node| {
                    (
                        adapter.node_color(node),
                        automorphisms.orbit_representative(node),
                    )
                })
                .collect::<Vec<_>>();
            let partition = OrderedPartition::from_descriptors(&descriptors);
            let automorphisms = partition
                .first_non_singleton_cell()
                .map(|_| Box::new(automorphisms));
            (partition, automorphisms)
        };
        let cell_indices = partition.cell_indices(adapter.graph().node_count());
        GraphSymmetryView::new(
            self,
            GraphSymmetry {
                incidence,
                adapter,
                partition,
                cell_indices,
                automorphisms,
                config: *config,
            },
        )
    }

    /// Whether no remapping carries every supplied configuration to its mirror image.
    ///
    /// The auxiliary data must describe this molecule. Mismatched context has no specified
    /// semantic result and does not panic. A molecule without stereo records is achiral.
    pub fn is_chiral(&self, symmetry: &GraphSymmetry) -> bool {
        if self.stereo_atoms().count() == 0 && self.stereo_bonds().count() == 0 {
            return false;
        }
        !remapping_exists_at(
            self,
            symmetry,
            DescriptionLevel::Structure,
            Orientation::Improper,
            &[],
            &[],
        )
    }

    /// Whether a configuration-preserving remapping sends atom `a` to atom `b`.
    ///
    /// The data must describe this molecule. Mismatched context has no specified result
    /// and does not panic. An unavailable atom id returns false.
    pub fn same_proper_orbit(&self, symmetry: &GraphSymmetry, a: AtomId, b: AtomId) -> bool {
        if self.atoms().get(a).is_none() || self.atoms().get(b).is_none() {
            return false;
        }
        if a == b {
            return true;
        }
        remapping_exists_at(
            self,
            symmetry,
            DescriptionLevel::Structure,
            Orientation::Proper,
            &[a],
            &[b],
        )
    }

    /// Whether a preserving or mirror remapping sends atom `a` to atom `b`.
    ///
    /// The data must describe this molecule. Mismatched context has no specified result
    /// and does not panic. An unavailable atom id returns false.
    pub fn same_star_orbit(&self, symmetry: &GraphSymmetry, a: AtomId, b: AtomId) -> bool {
        self.same_proper_orbit(symmetry, a, b)
            || (self.atoms().get(a).is_some()
                && self.atoms().get(b).is_some()
                && remapping_exists_at(
                    self,
                    symmetry,
                    DescriptionLevel::Structure,
                    Orientation::Improper,
                    &[a],
                    &[b],
                ))
    }

    /// All atoms in `a`'s proper orbit, in atom-id order.
    ///
    /// The data must describe this molecule. Mismatched context has no specified result
    /// and does not panic. An unavailable atom id gives an empty orbit.
    pub fn proper_orbit_of(&self, symmetry: &GraphSymmetry, a: AtomId) -> Vec<AtomId> {
        self.atoms()
            .ids()
            .filter(|&b| self.same_proper_orbit(symmetry, a, b))
            .collect()
    }

    /// All atoms in `a`'s proper-or-mirror orbit, in atom-id order.
    ///
    /// The data must describe this molecule. Mismatched context has no specified result
    /// and does not panic. An unavailable atom id gives an empty orbit.
    pub fn star_orbit_of(&self, symmetry: &GraphSymmetry, a: AtomId) -> Vec<AtomId> {
        self.atoms()
            .ids()
            .filter(|&b| self.same_star_orbit(symmetry, a, b))
            .collect()
    }

    /// Generating set for the proper (`Orientation::Proper`) automorphism subgroup preserving the
    /// invariants of `level`, projected onto the `target` incidence-graph domain.
    ///
    /// Entity constraints always participate at every level; [`DescriptionLevel::Full`]
    /// additionally preserves molecule-level constraints via framed equality. Falls back
    /// conservatively to the trivial subgroup when initial coloring rejects malformed attributes,
    /// a stereo record is unnormalizable, a constraint references a missing entity, or molecule
    /// reframing fails.
    ///
    /// The generated subgroup is invariant across [`AutomorphismAlgorithm`] variants and never
    /// includes improper (mirror) symmetries.
    pub(crate) fn proper_generators(
        &self,
        level: DescriptionLevel,
        target: IncidenceLevel,
        algorithm: AutomorphismAlgorithm,
    ) -> AutomorphismGenerators {
        debug_assert!(target <= IncidenceLevel::from(level));

        let atom_count = self.atoms().count();
        let constitution_count = atom_count
            + self.dative_bonds().count()
            + self.aromatic_systems().count()
            + self.multicenter_bonds().count()
            + self.noncovalent_bonds().count();
        let full_count =
            constitution_count + self.stereo_atoms().count() + self.stereo_bonds().count();
        let target_node_count = match target {
            IncidenceLevel::Topology => atom_count,
            IncidenceLevel::Constitution => constitution_count,
            IncidenceLevel::Full => full_count,
        };
        if target_node_count <= 1 {
            return AutomorphismGenerators::trivial(level, target, target_node_count);
        }

        let has_constitutional_overlays = constitution_count > atom_count;
        let has_stereo = full_count > constitution_count;
        let checks_constitution =
            level >= DescriptionLevel::Constitution && has_constitutional_overlays;
        let checks_stereo = level >= DescriptionLevel::Structure && has_stereo;
        let checks_constraints = level == DescriptionLevel::Full && self.has_constraints();

        if !checks_constitution && !checks_stereo && !checks_constraints {
            debug_assert_eq!(target_node_count, atom_count);
            let group = self.raw_graph().automorphisms(
                |node| self.atom(AtomId::from(node)).attributes().as_color(),
                |edge| self.bond(BondId::from(edge)).attributes().as_color(),
                algorithm,
            );
            return if group.orbit_count() == atom_count {
                AutomorphismGenerators::trivial(level, target, target_node_count)
            } else {
                AutomorphismGenerators::from_raw(
                    level,
                    target,
                    target_node_count,
                    group.generators().to_vec(),
                )
            };
        }

        let compute_domain =
            if checks_stereo || checks_constraints || target == IncidenceLevel::Full {
                IncidenceLevel::Full
            } else {
                IncidenceLevel::Constitution
            };
        let incidence = self.incidence_graph(compute_domain);
        let node_count = incidence.node_count();
        let color_level = match compute_domain {
            IncidenceLevel::Topology => DescriptionLevel::Topology,
            IncidenceLevel::Constitution => DescriptionLevel::Constitution,
            IncidenceLevel::Full => {
                if level == DescriptionLevel::Full {
                    DescriptionLevel::Full
                } else {
                    DescriptionLevel::Structure
                }
            }
        };
        let Ok(colors) = initial_colors(self, &incidence, color_level, true) else {
            return AutomorphismGenerators::trivial(level, target, target_node_count);
        };
        let adapter = AutomorphismAdapter::new(&incidence, &colors);
        let group = adapter.graph().automorphisms(
            |node| adapter.node_color(node),
            |edge| adapter.edge_color(edge),
            algorithm,
        );
        let generators = group.generators();
        if generators.is_empty() {
            return AutomorphismGenerators::trivial(level, target, target_node_count);
        }

        if !checks_stereo && !checks_constraints {
            return AutomorphismGenerators::from_raw(
                level,
                compute_domain,
                node_count,
                generators.to_vec(),
            )
            .project_prefix(target, target_node_count);
        }

        if checks_stereo {
            let stereo_normalizable = self
                .stereo_atoms()
                .iter()
                .all(|stereo| stereo.attributes().clone().normalize().is_ok())
                && self
                    .stereo_bonds()
                    .iter()
                    .all(|stereo| stereo.attributes().clone().normalize().is_ok());
            if !stereo_normalizable {
                return AutomorphismGenerators::trivial(level, target, target_node_count);
            }
        }
        if checks_constraints && self.clone().reframe().is_err() {
            return AutomorphismGenerators::trivial(level, target, target_node_count);
        }

        let mut referenced_constraint_nodes = Vec::new();
        if checks_constraints {
            let mut referenced = BTreeSet::new();
            for constraint in self.raw_constraints().iter() {
                collect_constraint_entities(constraint, &mut referenced);
            }
            for entity in referenced {
                match entity {
                    Entity::Bond(bond) => {
                        let Some(bond_view) = self.bonds().get(bond) else {
                            return AutomorphismGenerators::trivial(
                                level,
                                target,
                                target_node_count,
                            );
                        };
                        for atom in bond_view.atom_ids() {
                            let Some(node) = incidence.node_of(Entity::Atom(atom)) else {
                                return AutomorphismGenerators::trivial(
                                    level,
                                    target,
                                    target_node_count,
                                );
                            };
                            referenced_constraint_nodes.push(node);
                        }
                    }
                    other => {
                        let Some(node) = incidence.node_of(other) else {
                            return AutomorphismGenerators::trivial(
                                level,
                                target,
                                target_node_count,
                            );
                        };
                        referenced_constraint_nodes.push(node);
                    }
                }
            }
        }

        let preserves_constraints = |node_images: &[NodeId]| -> bool {
            let remapping = remapping_from_images(self, self, &incidence, node_images);
            self.framed_eq_under(self, &remapping)
        };
        if generators.iter().all(|generator| {
            (!checks_stereo || remapping_preserves_stereo(self, self, &incidence, generator))
                && (!checks_constraints || preserves_constraints(generator))
        }) {
            return AutomorphismGenerators::from_raw(
                level,
                compute_domain,
                node_count,
                generators.to_vec(),
            )
            .project_prefix(target, target_node_count);
        }

        let mut base = Vec::new();
        let mut base_pos = vec![usize::MAX; node_count];
        let mut add_base = |node: IncidenceNodeId| -> usize {
            let idx = node.index();
            if base_pos[idx] == usize::MAX {
                base_pos[idx] = base.len();
                base.push(idx);
            }
            base_pos[idx]
        };

        let mut tagged_records =
            Vec::with_capacity(self.stereo_atoms().count() + self.stereo_bonds().count());
        if checks_stereo {
            for stereo in self.stereo_atoms().iter() {
                let mut max_pos = add_base(
                    incidence
                        .node_of(Entity::StereoAtom(stereo.id()))
                        .expect("stereo atom is in full incidence graph"),
                );
                max_pos = max_pos.max(add_base(
                    incidence
                        .node_of(Entity::Atom(stereo.site_id()))
                        .expect("stereo atom site is in incidence graph"),
                ));
                for ligand in stereo.ligand_ids() {
                    max_pos = max_pos.max(add_base(
                        incidence
                            .node_of(Entity::Atom(ligand.atom_id))
                            .expect("stereo atom ligand is in incidence graph"),
                    ));
                }
                tagged_records.push((max_pos, StereoRecordId::Atom(stereo.id())));
            }
            for stereo in self.stereo_bonds().iter() {
                let mut max_pos = add_base(
                    incidence
                        .node_of(Entity::StereoBond(stereo.id()))
                        .expect("stereo bond is in full incidence graph"),
                );
                let [first, second] = self.bond(stereo.site_id()).atom_ids();
                max_pos = max_pos.max(add_base(
                    incidence
                        .node_of(Entity::Atom(first))
                        .expect("stereo bond endpoint is in incidence graph"),
                ));
                max_pos = max_pos.max(add_base(
                    incidence
                        .node_of(Entity::Atom(second))
                        .expect("stereo bond endpoint is in incidence graph"),
                ));
                for ligand in stereo.ligand_ids() {
                    max_pos = max_pos.max(add_base(
                        incidence
                            .node_of(Entity::Atom(ligand.atom_id))
                            .expect("stereo bond ligand is in incidence graph"),
                    ));
                }
                tagged_records.push((max_pos, StereoRecordId::Bond(stereo.id())));
            }
        }

        for node in referenced_constraint_nodes {
            add_base(node);
        }

        if base.is_empty() {
            return AutomorphismGenerators::trivial(level, target, target_node_count);
        }

        let mut records_at_depth = vec![Vec::new(); base.len()];
        for (depth, record) in tagged_records {
            records_at_depth[depth].push(record);
        }
        let final_depth = base.len() - 1;
        let mut node_buf = if checks_constraints {
            vec![NodeId(0); node_count]
        } else {
            Vec::new()
        };

        let generator_perms: Vec<DynPermutation> = generators
            .iter()
            .map(|generator| {
                let image: Vec<u32> = generator.iter().map(|node| node.0).collect();
                DynPermutation::try_from(image).expect("AutomorphismGroup generator is a bijection")
            })
            .collect();
        let chain = StabilizerChain::build(node_count, &generator_perms, &base);
        let proper: Vec<Vec<NodeId>> = chain
            .subgroup_generators(Some(SUBGROUP_SEARCH_NODE_BUDGET), |depth, perm| {
                let images = perm.image();
                let stereo_ok = records_at_depth[depth].iter().all(|&record| {
                    stereo_record_preserved(self, self, &incidence, |idx| images[idx], record)
                });
                if !stereo_ok {
                    return false;
                }
                if checks_constraints && depth == final_depth {
                    for (slot, &img) in node_buf.iter_mut().zip(images) {
                        *slot = NodeId(img);
                    }
                    preserves_constraints(&node_buf)
                } else {
                    true
                }
            })
            .into_generators()
            .into_iter()
            .map(|perm| perm.image().iter().map(|&v| NodeId(v)).collect())
            .collect();

        debug_assert!(proper.iter().all(|generator| {
            (!checks_stereo || remapping_preserves_stereo(self, self, &incidence, generator))
                && (!checks_constraints || preserves_constraints(generator))
        }));
        AutomorphismGenerators::from_raw(level, compute_domain, node_count, proper)
            .project_prefix(target, target_node_count)
    }

    /// Classify all kinded stereo records together, independently of their stored cosets.
    ///
    /// Entries use stereo-record IDs, with stereo atoms first and stereo bonds second, each
    /// in ascending ID order. Kindless records are omitted; no kinded records gives an empty
    /// vector. The caller owns the results. Recognition of candidate records is separate.
    ///
    /// The calculation reads the supplied molecule without normalization. The auxiliary
    /// data must describe it; mismatched context has no specified result and does not panic.
    /// At the classification-trial limit an unconfirmed candidate is retained.
    ///
    /// # Semantic properties
    ///
    /// Compatible molecule and view calls agree and preserve the molecule exactly. Changing
    /// valid stored coset assignments alone preserves these kinds. The candidate records,
    /// constitution, selected constraints and calculation settings determine the result.
    pub fn stereogenic_site_kinds(
        &self,
        symmetry: &GraphSymmetry,
    ) -> Vec<(Entity, StereogenicSiteKind)> {
        let records = self
            .stereo_atoms()
            .iter()
            .filter_map(|stereo| {
                Some((
                    Entity::StereoAtom(stereo.id()),
                    stereo.attributes().configuration.kind()?,
                    stereo.ligand_ids(),
                    Entity::Atom(stereo.site_id()),
                ))
            })
            .chain(self.stereo_bonds().iter().filter_map(|stereo| {
                Some((
                    Entity::StereoBond(stereo.id()),
                    stereo.attributes().configuration.kind()?,
                    stereo.ligand_ids(),
                    Entity::Bond(stereo.site_id()),
                ))
            }))
            .collect::<Vec<_>>();
        if records.is_empty() {
            return Vec::new();
        }
        if records.iter().any(|(_, _, ligands, site)| {
            !symmetry.has_site(self, *site)
                || ligands
                    .iter()
                    .any(|ligand| symmetry.cell(Entity::Atom(ligand.atom_id)).is_none())
        }) {
            return records
                .iter()
                .map(|(entity, ..)| (*entity, StereogenicSiteKind::Constitutional))
                .collect();
        }
        let preserves_frames = |images: &[NodeId]| {
            records.iter().all(|(entity, kind, ligands, site)| {
                let Some(target_site) = site_image(self, &symmetry.incidence, images, *site) else {
                    return false;
                };
                let Some((target, target_kind, target_ligands, _)) =
                    records.iter().find(|record| record.3 == target_site)
                else {
                    return false;
                };
                if kind != target_kind {
                    return false;
                }
                let Some(frame) =
                    remapping_frame_action(&symmetry.incidence, images, ligands, target_ligands)
                else {
                    return false;
                };
                if frame.degree() != kind.degree() || !kind.class_key().space().allows(frame) {
                    return false;
                }
                if !symmetry.config.include_constraints {
                    return true;
                }
                match (*entity, *target) {
                    (Entity::StereoAtom(source), Entity::StereoAtom(target)) => self
                        .stereo_atom(source)
                        .attributes()
                        .constraints
                        .clone()
                        .reframe_by(&frame)
                        .is_some_and(|constraints| {
                            constraints == self.stereo_atom(target).attributes().constraints
                        }),
                    (Entity::StereoBond(source), Entity::StereoBond(target)) => self
                        .stereo_bond(source)
                        .attributes()
                        .constraints
                        .clone()
                        .reframe_by(&frame)
                        .is_some_and(|constraints| {
                            constraints == self.stereo_bond(target).attributes().constraints
                        }),
                    _ => false,
                }
            })
        };
        let filter_generators = |generators: &mut Vec<Vec<NodeId>>| {
            generators.retain(|images| {
                records.iter().all(|(_, _, ligands, site)| {
                    site_image(self, &symmetry.incidence, images, *site) == Some(*site)
                        && remapping_frame_action(&symmetry.incidence, images, ligands, ligands)
                            .is_some_and(|frame| frame == Permutation::identity(frame.degree()))
                })
            });
        };
        let mut result = records
            .iter()
            .map(|(entity, ..)| (*entity, StereogenicSiteKind::Nonstereogenic))
            .collect::<Vec<_>>();
        let mut pending_ligands = vec![None];
        while let Some(fixed) = pending_ligands.pop() {
            if let Some(atom) = fixed {
                if !records
                    .iter()
                    .enumerate()
                    .any(|(index, (_, _, ligands, _))| {
                        result[index].1 == StereogenicSiteKind::Nonstereogenic
                            && ligands.iter().any(|ligand| {
                                ligand.kind == StereoLigandKind::Atom && ligand.atom_id == atom
                            })
                    })
                {
                    continue;
                }
            }
            let mut partition = symmetry.partition.clone();
            if let Some(atom) = fixed {
                let node = NodeId::from(
                    symmetry
                        .incidence
                        .node_of(Entity::Atom(atom))
                        .expect("ligand atom is in incidence graph"),
                );
                let cell = partition
                    .cells
                    .iter()
                    .position(|cell| cell.contains(&node))
                    .unwrap();
                partition = partition
                    .individualize(cell, node)
                    .refine(symmetry.adapter.graph(), symmetry.adapter.edge_colors());
            }
            let cells = partition.cell_indices(symmetry.adapter.graph().node_count());
            let constitutional = records
                .iter()
                .map(|(entity, _, ligands, _)| {
                    ligands.iter().enumerate().all(|(position, ligand)| {
                        let start = if matches!(entity, Entity::StereoBond(_)) {
                            2 * (position / 2)
                        } else {
                            0
                        };
                        ligand.kind != StereoLigandKind::Atom
                            || ligands[start..position].iter().all(|other| {
                                other.kind != StereoLigandKind::Atom
                                    || cells[symmetry
                                        .incidence
                                        .node_of(Entity::Atom(ligand.atom_id))
                                        .expect("ligand atom is in incidence graph")
                                        .index()]
                                        != cells[symmetry
                                            .incidence
                                            .node_of(Entity::Atom(other.atom_id))
                                            .expect("ligand atom is in incidence graph")
                                            .index()]
                            })
                    })
                })
                .collect::<Vec<_>>();
            let mut kept = vec![true; records.len()];
            let mut trials = vec![0; records.len()];
            loop {
                if kept
                    .iter()
                    .enumerate()
                    .all(|(index, &is_kept)| !is_kept || constitutional[index])
                {
                    break;
                }
                let snapshot = kept.clone();
                let mut reachable = records
                    .iter()
                    .enumerate()
                    .map(|(index, (_, kind, _, _))| {
                        if snapshot[index] && !constitutional[index] {
                            vec![false; kind.class_key().space().count()]
                        } else {
                            Vec::new()
                        }
                    })
                    .collect::<Vec<_>>();
                let mut changes_alone = vec![false; records.len()];
                if reachable.iter().any(|cosets| cosets.len() > 1) {
                    let _: ControlFlow<()> = visit_remapping_candidates(
                        &symmetry.adapter,
                        partition.clone(),
                        &symmetry.adapter,
                        partition.clone(),
                        symmetry.config.automorphism_algorithm,
                        &mut |images| {
                            if !remapping_preserves_incidences(
                                &symmetry.adapter,
                                &symmetry.adapter,
                                images,
                            ) || !preserves_frames(images)
                            {
                                return ControlFlow::Continue(());
                            }
                            let mut all_fixed = true;
                            let mut change = None;
                            for (index, &is_kept) in snapshot.iter().enumerate() {
                                if !is_kept {
                                    continue;
                                }
                                let (_, kind, ligands, site) = records[index];
                                if site_image(self, &symmetry.incidence, images, site) != Some(site)
                                {
                                    all_fixed = false;
                                    continue;
                                }
                                let Some(coset) = remapping_frame_action(
                                    &symmetry.incidence,
                                    images,
                                    ligands,
                                    ligands,
                                )
                                .and_then(|frame| kind.act(0, frame)) else {
                                    return ControlFlow::Continue(());
                                };
                                if coset != 0 {
                                    if change.is_some() {
                                        return ControlFlow::Continue(());
                                    }
                                    change = Some((index, coset));
                                }
                            }
                            if let Some((index, coset)) = change {
                                if !constitutional[index] {
                                    changes_alone[index] = true;
                                    if all_fixed {
                                        reachable[index][coset as usize] = true;
                                    }
                                }
                            }
                            ControlFlow::Continue(())
                        },
                        true,
                        &filter_generators,
                    );
                }
                for (index, cosets) in reachable.iter().enumerate() {
                    if snapshot[index]
                        && !constitutional[index]
                        && cosets[1..].iter().all(|&reached| reached)
                    {
                        kept[index] = false;
                    }
                }
                if kept != snapshot {
                    continue;
                }
                let mut dropped = false;
                for (index, (_, kind, _, site)) in records.iter().enumerate() {
                    if !kept[index] || constitutional[index] || !changes_alone[index] {
                        continue;
                    }
                    let focus_partition = match *site {
                        Entity::Atom(atom) => {
                            let node = NodeId::from(
                                symmetry
                                    .incidence
                                    .node_of(Entity::Atom(atom))
                                    .expect("stereo atom site is in incidence graph"),
                            );
                            let cell = partition
                                .cells
                                .iter()
                                .position(|cell| cell.contains(&node))
                                .unwrap();
                            partition.individualize(cell, node)
                        }
                        Entity::Bond(bond) => {
                            let [first, second] = self.bond(bond).atom_ids();
                            partition.individualize_pair(NodeId::from(first), NodeId::from(second))
                        }
                        _ => unreachable!("stereo sites are atoms or bonds"),
                    }
                    .refine(symmetry.adapter.graph(), symmetry.adapter.edge_colors());
                    let focus_cells =
                        focus_partition.cell_indices(symmetry.adapter.graph().node_count());
                    let moved = records
                        .iter()
                        .enumerate()
                        .filter_map(|(other, (_, _, _, site))| {
                            if !kept[other] || other == index {
                                return None;
                            }
                            let movable = match *site {
                                Entity::Atom(atom) => {
                                    focus_partition.cells[focus_cells[atom.index()] as usize].len()
                                        > 1
                                }
                                Entity::Bond(bond) => {
                                    let [first, second] = self.bond(bond).atom_ids();
                                    focus_partition.cells[focus_cells[first.index()] as usize].len()
                                        > 1
                                        || focus_partition.cells
                                            [focus_cells[second.index()] as usize]
                                            .len()
                                            > 1
                                }
                                _ => false,
                            };
                            movable.then_some(other)
                        })
                        .collect::<Vec<_>>();
                    let mut assignment = vec![0; records.len()];
                    let confirmed = loop {
                        if trials[index] == symmetry.config.max_classification_trials {
                            break true;
                        }
                        trials[index] += 1;
                        let stereogenic =
                            (1..kind.class_key().space().count() as u32).any(|target| {
                                !remapping_exists(
                                    &symmetry.adapter,
                                    focus_partition.clone(),
                                    &symmetry.adapter,
                                    focus_partition.clone(),
                                    symmetry.config.automorphism_algorithm,
                                    &|images| {
                                        remapping_preserves_incidences(
                                            &symmetry.adapter,
                                            &symmetry.adapter,
                                            images,
                                        ) && preserves_frames(images)
                                            && records.iter().enumerate().all(
                                                |(source, (_, kind, ligands, site))| {
                                                    let Some(target_site) = site_image(
                                                        self,
                                                        &symmetry.incidence,
                                                        images,
                                                        *site,
                                                    ) else {
                                                        return false;
                                                    };
                                                    let Some(image) = records
                                                        .iter()
                                                        .position(|record| record.3 == target_site)
                                                    else {
                                                        return false;
                                                    };
                                                    remapping_frame_action(
                                                        &symmetry.incidence,
                                                        images,
                                                        ligands,
                                                        records[image].2,
                                                    )
                                                    .and_then(|frame| {
                                                        kind.act(assignment[source], frame)
                                                    }) == Some(if image == index {
                                                        target
                                                    } else {
                                                        assignment[image]
                                                    })
                                                },
                                            )
                                    },
                                    true,
                                    &filter_generators,
                                )
                            });
                        if stereogenic {
                            break true;
                        }
                        let mut position = 0;
                        while let Some(&other) = moved.get(position) {
                            assignment[other] += 1;
                            if assignment[other]
                                < records[other].1.class_key().space().count() as u32
                            {
                                break;
                            }
                            assignment[other] = 0;
                            position += 1;
                        }
                        if position == moved.len() {
                            break false;
                        }
                    };
                    if !confirmed {
                        kept[index] = false;
                        dropped = true;
                        break;
                    }
                }
                if !dropped {
                    break;
                }
            }
            for (index, (_, _, ligands, _)) in records.iter().enumerate() {
                if let Some(atom) = fixed {
                    if kept[index]
                        && result[index].1 == StereogenicSiteKind::Nonstereogenic
                        && ligands.iter().any(|ligand| {
                            ligand.kind == StereoLigandKind::Atom && ligand.atom_id == atom
                        })
                    {
                        result[index].1 = StereogenicSiteKind::Prostereogenic;
                    }
                } else if constitutional[index] {
                    result[index].1 = StereogenicSiteKind::Constitutional;
                } else if kept[index] {
                    result[index].1 = StereogenicSiteKind::Configurational;
                } else {
                    for ligand in ligands
                        .iter()
                        .filter(|ligand| ligand.kind == StereoLigandKind::Atom)
                    {
                        if !pending_ligands.contains(&Some(ligand.atom_id)) {
                            pending_ligands.push(Some(ligand.atom_id));
                        }
                    }
                }
            }
        }
        result
    }
}

pub(crate) fn remapping_exists_at(
    molecule: &Molecule,
    symmetry: &GraphSymmetry,
    level: DescriptionLevel,
    orientation: Orientation,
    source: &[AtomId],
    target: &[AtomId],
) -> bool {
    molecule_remapping_exists(molecule, symmetry, level, orientation, source, target, None)
}

pub(crate) fn remapping_exists_for(
    molecule: &Molecule,
    symmetry: &GraphSymmetry,
    entity: Entity,
    coset: u32,
    fixed: &[AtomId],
) -> bool {
    molecule_remapping_exists(
        molecule,
        symmetry,
        DescriptionLevel::Structure,
        Orientation::Proper,
        fixed,
        fixed,
        Some((entity, coset)),
    )
}

fn molecule_remapping_exists(
    molecule: &Molecule,
    symmetry: &GraphSymmetry,
    level: DescriptionLevel,
    orientation: Orientation,
    source: &[AtomId],
    target: &[AtomId],
    changed: Option<(Entity, u32)>,
) -> bool {
    if source.len() != target.len() {
        return false;
    }
    for (&a, &b) in source.iter().zip(target) {
        if molecule.atoms().get(a).is_none()
            || molecule.atoms().get(b).is_none()
            || symmetry.cell(Entity::Atom(a)).is_none()
            || symmetry.cell(Entity::Atom(a)) != symmetry.cell(Entity::Atom(b))
        {
            return false;
        }
    }
    let partition = |atoms: &[AtomId]| {
        atoms
            .iter()
            .fold(symmetry.partition.clone(), |partition, &atom| {
                let node = NodeId::from(
                    symmetry
                        .incidence
                        .node_of(Entity::Atom(atom))
                        .expect("atom is in incidence graph"),
                );
                let cell = partition
                    .cells
                    .iter()
                    .position(|cell| cell.contains(&node))
                    .unwrap();
                partition.individualize(cell, node)
            })
    };
    let matches_stereo = |images: &[NodeId],
                          orientation: Orientation,
                          changed: Option<(Entity, u32)>| {
        level == DescriptionLevel::Constitution
            || if orientation == Orientation::Improper && changed.is_none() {
                remapping_mirrors_stereo(
                    molecule,
                    &symmetry.incidence,
                    images,
                    symmetry.config.include_constraints,
                )
            } else if let (Orientation::Proper, Some((entity, coset))) = (orientation, changed) {
                remapping_changes_coset(
                    molecule,
                    &symmetry.incidence,
                    images,
                    entity,
                    coset,
                    symmetry.config.include_constraints,
                )
            } else {
                remapping_matches_stereo(
                    molecule,
                    &symmetry.incidence,
                    images,
                    symmetry.config.include_constraints,
                    orientation,
                    changed,
                )
            }
    };
    let reads_stereo = changed.is_some()
        || (level != DescriptionLevel::Constitution
            && (molecule.stereo_atoms().count() != 0 || molecule.stereo_bonds().count() != 0));
    if source == target && !reads_stereo {
        return true;
    }
    if let Some(automorphisms) = &symmetry.automorphisms {
        for (&a, &b) in source.iter().zip(target) {
            if !automorphisms.same_orbit(NodeId::from(a), NodeId::from(b)) {
                return false;
            }
        }
        if source.len() == 1 && !reads_stereo {
            return true;
        }
        let unique_mapping = automorphisms
            .group_order()
            .exact_value()
            .is_some_and(|order| {
                order == 1
                    || source.iter().any(|&atom| {
                        let node = NodeId::from(atom);
                        let orbit_size = (0..automorphisms.node_count() as u32)
                            .filter(|&other| automorphisms.same_orbit(node, NodeId(other)))
                            .count();
                        order == orbit_size as u128
                    })
            });
        if source == target {
            let images = symmetry.adapter.graph().node_ids().collect::<Vec<_>>();
            let preserved = matches_stereo(&images, orientation, changed);
            if preserved || unique_mapping {
                return preserved;
            }
        }
        for generator in automorphisms.generators() {
            if source
                .iter()
                .zip(target)
                .any(|(&a, &b)| generator[a.index()] != NodeId::from(b))
            {
                continue;
            }
            let preserved = matches_stereo(generator, orientation, changed);
            if preserved || unique_mapping {
                return preserved;
            }
        }
    } else {
        if source != target {
            return false;
        }
        let images = symmetry.adapter.graph().node_ids().collect::<Vec<_>>();
        return matches_stereo(&images, orientation, changed);
    }
    remapping_exists(
        &symmetry.adapter,
        partition(source),
        &symmetry.adapter,
        partition(target),
        symmetry.config.automorphism_algorithm,
        &|images| {
            remapping_preserves_incidences(&symmetry.adapter, &symmetry.adapter, images)
                && matches_stereo(images, orientation, changed)
        },
        true,
        &|generators: &mut Vec<Vec<NodeId>>| {
            if let Some((entity, coset)) = changed {
                let record = match entity {
                    Entity::StereoAtom(id) => molecule.stereo_atoms().get(id).map(|stereo| {
                        (
                            stereo.attributes().configuration.kind(),
                            stereo.ligand_ids(),
                            Entity::Atom(stereo.site_id()),
                        )
                    }),
                    Entity::StereoBond(id) => molecule.stereo_bonds().get(id).map(|stereo| {
                        (
                            stereo.attributes().configuration.kind(),
                            stereo.ligand_ids(),
                            Entity::Bond(stereo.site_id()),
                        )
                    }),
                    _ => None,
                };
                let Some((Some(kind), ligands, site)) = record else {
                    generators.clear();
                    return;
                };
                generators.retain(|images| {
                    if site_image(molecule, &symmetry.incidence, images, site) != Some(site)
                        || !matches_stereo(images, Orientation::Proper, None)
                    {
                        return false;
                    }
                    let Some(frame) =
                        remapping_frame_action(&symmetry.incidence, images, ligands, ligands)
                    else {
                        return false;
                    };
                    coset_apply_permutation(&StereoCoset::Lit(coset), frame, kind)
                        == Some(StereoCoset::Lit(coset))
                });
            } else {
                generators.retain(|images| matches_stereo(images, Orientation::Proper, None));
            }
        },
    )
}

#[derive(Clone, Copy, Debug)]
enum StereoRecordId {
    Atom(StereoAtomId),
    Bond(StereoBondId),
}

fn stereo_atom_compatible(
    molecule: &Molecule,
    id: StereoAtomId,
    include_constraints: bool,
) -> bool {
    let stereo = molecule.stereo_atom(id);
    let attributes = stereo.attributes();
    if attributes
        .configuration
        .kind()
        .is_some_and(|kind| check_stereo_atom_kind(Entity::StereoAtom(id), kind).is_err())
    {
        return false;
    }
    let action = Permutation::identity(stereo.ligand_count());
    if include_constraints {
        attributes.clone().reframe_by(&action).is_some()
    } else {
        attributes
            .configuration
            .clone()
            .reframe_by(&action)
            .is_some()
    }
}

fn stereo_bond_compatible(
    molecule: &Molecule,
    id: StereoBondId,
    include_constraints: bool,
) -> bool {
    let stereo = molecule.stereo_bond(id);
    let attributes = stereo.attributes();
    if attributes
        .configuration
        .kind()
        .is_some_and(|kind| check_stereo_bond_kind(Entity::StereoBond(id), kind).is_err())
    {
        return false;
    }
    let action = Permutation::identity(stereo.ligand_count());
    if include_constraints {
        attributes.clone().reframe_by(&action).is_some()
    } else {
        StereoKind::CisTrans.class_key().space().allows(action)
            && attributes
                .configuration
                .clone()
                .reframe_by(&action)
                .is_some()
    }
}

fn stereo_record_preserved(
    source: &Molecule,
    target: &Molecule,
    incidence_graph: &IncidenceGraph,
    image_of: impl Fn(usize) -> u32,
    record: StereoRecordId,
) -> bool {
    let entity_image = |entity: Entity| {
        let node = incidence_graph
            .node_of(entity)
            .expect("stereo remapping entity is in incidence graph");
        incidence_graph.entity(IncidenceNodeId(image_of(node.index())))
    };
    let frame_action = |ligands: &[StereoLigand], image_ligands: &[StereoLigand]| {
        let mapped = ligands
            .iter()
            .map(|ligand| {
                let Entity::Atom(atom_id) = entity_image(Entity::Atom(ligand.atom_id)) else {
                    return None;
                };
                Some(StereoLigand::new(atom_id, ligand.kind))
            })
            .collect::<Option<Vec<_>>>()?;
        Permutation::between(&mapped, image_ligands)
    };
    fn form_preserved<Form>(source: &Form, target: &Form, action: Permutation) -> bool
    where
        Form: Clone + FrameTransport<Action = Permutation> + Normalize,
    {
        source
            .clone()
            .reframe_by(&action)
            .is_some_and(|mapped| mapped.normalized_eq(target))
    }

    match record {
        StereoRecordId::Atom(id) => {
            let stereo = source.stereo_atom(id);
            let Entity::StereoAtom(image_id) = entity_image(Entity::StereoAtom(id)) else {
                return false;
            };
            let image = target.stereo_atom(image_id);
            if entity_image(Entity::Atom(stereo.site_id())) != Entity::Atom(image.site_id()) {
                return false;
            }
            let Some(action) = frame_action(stereo.ligand_ids(), image.ligand_ids()) else {
                return false;
            };
            form_preserved(stereo.attributes(), image.attributes(), action)
        }
        StereoRecordId::Bond(id) => {
            let stereo = source.stereo_bond(id);
            let Entity::StereoBond(image_id) = entity_image(Entity::StereoBond(id)) else {
                return false;
            };
            let image = target.stereo_bond(image_id);
            let [s0, s1] = source.bond(stereo.site_id()).atom_ids();
            let (Entity::Atom(m0), Entity::Atom(m1)) = (
                entity_image(Entity::Atom(s0)),
                entity_image(Entity::Atom(s1)),
            ) else {
                return false;
            };
            let [t0, t1] = target.bond(image.site_id()).atom_ids();
            if !((m0 == t0 && m1 == t1) || (m0 == t1 && m1 == t0)) {
                return false;
            }
            let Some(action) = frame_action(stereo.ligand_ids(), image.ligand_ids()) else {
                return false;
            };
            form_preserved(stereo.attributes(), image.attributes(), action)
        }
    }
}

fn remapping_frame_action(
    incidence: &IncidenceGraph,
    images: &[NodeId],
    ligands: &[StereoLigand],
    target_ligands: &[StereoLigand],
) -> Option<Permutation> {
    let mapped = ligands
        .iter()
        .map(|ligand| {
            let Entity::Atom(atom) = entity_image(incidence, images, Entity::Atom(ligand.atom_id))?
            else {
                return None;
            };
            Some(StereoLigand::new(atom, ligand.kind))
        })
        .collect::<Option<Vec<_>>>()?;
    Permutation::between(&mapped, target_ligands)
}

fn entity_image(incidence: &IncidenceGraph, images: &[NodeId], entity: Entity) -> Option<Entity> {
    let node = incidence.node_of(entity)?;
    let image = *images.get(node.index())?;
    (image.index() < incidence.node_count()).then(|| incidence.entity(IncidenceNodeId::from(image)))
}

fn bond_image(molecule: &Molecule, images: &[NodeId], bond: BondId) -> Option<BondId> {
    let [first, second] = molecule.bonds().get(bond)?.atom_ids();
    let first_image = *images.get(first.index())?;
    let second_image = *images.get(second.index())?;
    if first_image.index() >= molecule.atoms().count()
        || second_image.index() >= molecule.atoms().count()
    {
        return None;
    }
    molecule
        .raw_graph()
        .find_edge(first_image, second_image)
        .map(BondId::from)
}

fn site_image(
    molecule: &Molecule,
    incidence: &IncidenceGraph,
    images: &[NodeId],
    site: Entity,
) -> Option<Entity> {
    match site {
        Entity::Bond(bond) => bond_image(molecule, images, bond).map(Entity::Bond),
        other => entity_image(incidence, images, other),
    }
}

fn remapping_matches_stereo(
    molecule: &Molecule,
    incidence: &IncidenceGraph,
    images: &[NodeId],
    include_constraints: bool,
    orientation: Orientation,
    changed: Option<(Entity, u32)>,
) -> bool {
    let image = |entity: Entity| {
        if let Some(mapped) = site_image(molecule, incidence, images, entity) {
            return Some(mapped);
        }
        match entity {
            Entity::StereoAtom(id) => {
                let source = molecule.stereo_atoms().get(id)?;
                let Entity::Atom(site) =
                    entity_image(incidence, images, Entity::Atom(source.site_id()))?
                else {
                    return None;
                };
                molecule
                    .stereo_atoms()
                    .iter()
                    .find(|stereo| stereo.site_id() == site)
                    .map(|stereo| Entity::StereoAtom(stereo.id()))
            }
            Entity::StereoBond(id) => {
                let source = molecule.stereo_bonds().get(id)?;
                let site = bond_image(molecule, images, source.site_id())?;
                molecule
                    .stereo_bonds()
                    .iter()
                    .find(|stereo| stereo.site_id() == site)
                    .map(|stereo| Entity::StereoBond(stereo.id()))
            }
            _ => None,
        }
    };
    let record = |entity| match entity {
        Entity::StereoAtom(id) => {
            let stereo = molecule.stereo_atoms().get(id)?;
            Some((
                &stereo.attributes().configuration,
                stereo.ligand_ids(),
                Entity::Atom(stereo.site_id()),
            ))
        }
        Entity::StereoBond(id) => {
            let stereo = molecule.stereo_bonds().get(id)?;
            Some((
                &stereo.attributes().configuration,
                stereo.ligand_ids(),
                Entity::Bond(stereo.site_id()),
            ))
        }
        _ => None,
    };
    for entity in molecule
        .stereo_atoms()
        .ids()
        .map(Entity::StereoAtom)
        .chain(molecule.stereo_bonds().ids().map(Entity::StereoBond))
    {
        let Some(target_entity) = image(entity) else {
            return false;
        };
        if entity.kind() != target_entity.kind() {
            return false;
        }
        let Some((configuration, ligands, site)) = record(entity) else {
            return false;
        };
        let Some((target_configuration, target_ligands, target_site)) = record(target_entity)
        else {
            return false;
        };
        if image(site) != Some(target_site) {
            return false;
        }
        let Some(frame) = remapping_frame_action(incidence, images, ligands, target_ligands) else {
            return false;
        };
        let mut configuration = configuration.clone();
        let mut target_configuration = target_configuration.clone();
        if let Some((focus, coset)) = changed {
            if entity == focus {
                let StereoConfigurationForm::Kinded(kind, own) = &configuration else {
                    return false;
                };
                configuration = StereoConfigurationForm::kinded(*kind, own.as_lit().unwrap_or(0));
            }
            if target_entity == focus {
                let Some(kind) = target_configuration.kind() else {
                    return false;
                };
                target_configuration = StereoConfigurationForm::kinded(kind, coset);
            }
        }
        let transported = match configuration {
            StereoConfigurationForm::Undetermined => Some(StereoConfigurationForm::Undetermined),
            StereoConfigurationForm::Kinded(kind, coset) => {
                if kind.degree() != frame.degree() {
                    return false;
                }
                let action = if orientation == Orientation::Improper {
                    kind.mirror_permutation().compose(frame)
                } else {
                    frame
                };
                coset_apply_permutation(&coset, action, kind)
                    .map(|coset| StereoConfigurationForm::kinded(kind, coset))
            }
        };
        if transported.as_ref() != Some(&target_configuration) {
            return false;
        }
        if include_constraints {
            let preserved = match (entity, target_entity) {
                (Entity::StereoAtom(source), Entity::StereoAtom(target)) => molecule
                    .stereo_atom(source)
                    .attributes()
                    .constraints
                    .clone()
                    .reframe_by(&frame)
                    .is_some_and(|mapped| {
                        mapped == molecule.stereo_atom(target).attributes().constraints
                    }),
                (Entity::StereoBond(source), Entity::StereoBond(target)) => molecule
                    .stereo_bond(source)
                    .attributes()
                    .constraints
                    .clone()
                    .reframe_by(&frame)
                    .is_some_and(|mapped| {
                        mapped == molecule.stereo_bond(target).attributes().constraints
                    }),
                _ => false,
            };
            if !preserved {
                return false;
            }
        }
    }
    true
}

fn remapping_mirrors_stereo(
    molecule: &Molecule,
    incidence: &IncidenceGraph,
    images: &[NodeId],
    include_constraints: bool,
) -> bool {
    remapping_matches_stereo(
        molecule,
        incidence,
        images,
        include_constraints,
        Orientation::Improper,
        None,
    )
}

fn remapping_changes_coset(
    molecule: &Molecule,
    incidence: &IncidenceGraph,
    images: &[NodeId],
    entity: Entity,
    coset: u32,
    include_constraints: bool,
) -> bool {
    remapping_matches_stereo(
        molecule,
        incidence,
        images,
        include_constraints,
        Orientation::Proper,
        Some((entity, coset)),
    )
}

/// Whether the remapping `images` carries every stereo entity of `source` onto a stereo entity of
/// `target` with the same site and the same form.
///
/// `images` holds the image of each node of `incidence_graph`, the incidence graph of `source`,
/// and `target` has the entity counts of `source`. A generator of `source` is such a remapping of
/// `source` onto itself.
pub(crate) fn remapping_preserves_stereo(
    source: &Molecule,
    target: &Molecule,
    incidence_graph: &IncidenceGraph,
    images: &[NodeId],
) -> bool {
    let image_of = |index: usize| images[index].0;
    source.stereo_atoms().ids().all(|id| {
        stereo_record_preserved(
            source,
            target,
            incidence_graph,
            image_of,
            StereoRecordId::Atom(id),
        )
    }) && source.stereo_bonds().ids().all(|id| {
        stereo_record_preserved(
            source,
            target,
            incidence_graph,
            image_of,
            StereoRecordId::Bond(id),
        )
    })
}

pub(crate) fn retain_stereo_preserving_generators(
    molecule: &Molecule,
    incidence_graph: &IncidenceGraph,
    generators: &mut Vec<Vec<NodeId>>,
) {
    if molecule.stereo_atoms().count() == 0 && molecule.stereo_bonds().count() == 0 {
        return;
    }
    generators.retain(|generator| {
        remapping_preserves_stereo(molecule, molecule, incidence_graph, generator)
    });
}

/// The color of the overlay incidence at `edge`: its role and, for an atom of an aromatic system
/// or a multicenter bond, the electron count of that atom.
pub(crate) fn incidence_color(
    molecule: &Molecule,
    incidence_graph: &IncidenceGraph,
    edge: IncidenceEdgeId,
) -> (Incidence, Option<i64>) {
    let IncidenceEdge::Incidence(incidence) = incidence_graph.edge(edge) else {
        unreachable!("incidence_color is called only on overlay incidence edges");
    };
    let electron_count = match incidence {
        Incidence::AromaticAtom | Incidence::MulticenterAtom => {
            let (owner, atom) = incidence_graph
                .incidence_endpoints(edge)
                .expect("overlay incidence connects an overlay to an atom");
            let (atom_position, electrons) = match owner {
                Entity::AromaticSystem(id) => (
                    molecule
                        .aromatic_system(id)
                        .atom_ids()
                        .position(|id| id == atom),
                    &molecule.aromatic_system(id).attributes().electrons,
                ),
                Entity::MulticenterBond(id) => (
                    molecule
                        .multicenter_bond(id)
                        .atom_ids()
                        .position(|id| id == atom),
                    &molecule.multicenter_bond(id).attributes().electrons,
                ),
                _ => unreachable!(
                    "electron contributions belong to aromatic or multicenter entities"
                ),
            };
            let atom_position = atom_position.expect("incidence atom belongs to its overlay");
            electrons.at(AtomPosition::from(atom_position))
        }
        _ => None,
    };
    (incidence, electron_count)
}

/// The integers of the colors of the supplied molecule at `level`: one per incidence node
/// (atoms + included overlays), and one per incidence edge (localized bonds followed by overlay
/// incidences).
///
/// The colors of each entity kind are ranked in kind order, followed by localized bonds and then
/// overlay incidences in disjoint integer ranges. The color of an overlay incidence is its role
/// and, for an atom of an aromatic system or a multicenter bond, the electron count of that atom.
/// `include_constraints` selects the frame-independent entity constraints in the colors and the
/// frame-relative stereo constraints in compatibility checks. Configuration compatibility is
/// checked in both modes. No form is normalized.
#[inline]
pub(crate) fn initial_colors(
    molecule: &Molecule,
    incidence_graph: &IncidenceGraph,
    level: DescriptionLevel,
    include_constraints: bool,
) -> Result<InitialColors, Contradiction> {
    let mut entities = vec![0; incidence_graph.node_count()];
    let mut edges = vec![0; incidence_graph.edge_count()];
    let position = |entity: Entity| {
        incidence_graph
            .node_of(entity)
            .expect("entity belongs to incidence graph at this level")
            .index()
    };

    let atoms = molecule
        .atoms()
        .iter()
        .map(|atom| (atom.attributes(), position(Entity::Atom(atom.id()))));
    let mut next = if include_constraints {
        rank_colors(
            atoms
                .map(|(form, position)| (form.as_color(), position))
                .collect(),
            0,
            &mut entities,
        )
    } else {
        rank_colors(
            atoms
                .map(|(form, position)| (form.as_field_color(), position))
                .collect(),
            0,
            &mut entities,
        )
    };

    if level >= DescriptionLevel::Constitution {
        let dative = molecule
            .dative_bonds()
            .iter()
            .map(|bond| (bond.attributes(), position(Entity::DativeBond(bond.id()))));
        next = if include_constraints {
            rank_colors(
                dative
                    .map(|(form, position)| (form.as_color(), position))
                    .collect(),
                next,
                &mut entities,
            )
        } else {
            rank_colors(
                dative
                    .map(|(form, position)| (form.as_field_color(), position))
                    .collect(),
                next,
                &mut entities,
            )
        };

        let aromatic = molecule.aromatic_systems().iter().map(|system| {
            let attributes = system.attributes();
            if matches!(&attributes.electrons, ElectronCountsForm::Lit(counts)
                    if counts.len() != system.atom_ids().len())
            {
                return Err(Contradiction);
            }
            Ok((attributes, position(Entity::AromaticSystem(system.id()))))
        });
        next = if include_constraints {
            let mut colors = Vec::with_capacity(molecule.aromatic_systems().count());
            for entry in aromatic {
                let (form, position) = entry?;
                colors.push((form.as_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        } else {
            let mut colors = Vec::with_capacity(molecule.aromatic_systems().count());
            for entry in aromatic {
                let (form, position) = entry?;
                colors.push((form.as_field_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        };

        let multicenter = molecule.multicenter_bonds().iter().map(|bond| {
            let attributes = bond.attributes();
            if matches!(&attributes.electrons, ElectronCountsForm::Lit(counts)
                    if counts.len() != bond.atom_ids().len())
            {
                return Err(Contradiction);
            }
            Ok((attributes, position(Entity::MulticenterBond(bond.id()))))
        });
        next = if include_constraints {
            let mut colors = Vec::with_capacity(molecule.multicenter_bonds().count());
            for entry in multicenter {
                let (form, position) = entry?;
                colors.push((form.as_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        } else {
            let mut colors = Vec::with_capacity(molecule.multicenter_bonds().count());
            for entry in multicenter {
                let (form, position) = entry?;
                colors.push((form.as_field_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        };

        let noncovalent = molecule.noncovalent_bonds().iter().map(|bond| {
            (
                bond.attributes(),
                position(Entity::NoncovalentBond(bond.id())),
            )
        });
        next = if include_constraints {
            rank_colors(
                noncovalent
                    .map(|(form, position)| (form.as_color(), position))
                    .collect(),
                next,
                &mut entities,
            )
        } else {
            rank_colors(
                noncovalent
                    .map(|(form, position)| (form.as_field_color(), position))
                    .collect(),
                next,
                &mut entities,
            )
        };
    }

    if level >= DescriptionLevel::Structure {
        let stereo_atoms = molecule.stereo_atoms().iter().map(|stereo| {
            if !stereo_atom_compatible(molecule, stereo.id(), include_constraints) {
                return Err(Contradiction);
            }
            Ok((
                stereo.attributes(),
                position(Entity::StereoAtom(stereo.id())),
            ))
        });
        next = if include_constraints {
            let mut colors = Vec::with_capacity(molecule.stereo_atoms().count());
            for entry in stereo_atoms {
                let (form, position) = entry?;
                colors.push((form.as_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        } else {
            let mut colors = Vec::with_capacity(molecule.stereo_atoms().count());
            for entry in stereo_atoms {
                let (form, position) = entry?;
                colors.push((form.as_field_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        };

        let stereo_bonds = molecule.stereo_bonds().iter().map(|stereo| {
            if !stereo_bond_compatible(molecule, stereo.id(), include_constraints) {
                return Err(Contradiction);
            }
            Ok((
                stereo.attributes(),
                position(Entity::StereoBond(stereo.id())),
            ))
        });
        next = if include_constraints {
            let mut colors = Vec::with_capacity(molecule.stereo_bonds().count());
            for entry in stereo_bonds {
                let (form, position) = entry?;
                colors.push((form.as_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        } else {
            let mut colors = Vec::with_capacity(molecule.stereo_bonds().count());
            for entry in stereo_bonds {
                let (form, position) = entry?;
                colors.push((form.as_field_color(), position));
            }
            rank_colors(colors, next, &mut entities)
        };
    }

    let bonds = molecule.bonds().iter().map(|bond| {
        (
            bond.attributes(),
            incidence_graph
                .bond_edge(bond.id())
                .expect("bond belongs to incidence graph")
                .index(),
        )
    });
    next = if include_constraints {
        rank_colors(
            bonds
                .map(|(form, position)| (form.as_color(), position))
                .collect(),
            next,
            &mut edges,
        )
    } else {
        rank_colors(
            bonds
                .map(|(form, position)| (form.as_field_color(), position))
                .collect(),
            next,
            &mut edges,
        )
    };

    if incidence_graph.incidence_count() > 0 {
        let incidence_colors = incidence_graph
            .incidences()
            .map(|(edge, _)| {
                (
                    incidence_color(molecule, incidence_graph, edge),
                    edge.index(),
                )
            })
            .collect();
        rank_colors(incidence_colors, next, &mut edges);
    }

    Ok(InitialColors { entities, edges })
}

/// Configuration for molecule graph symmetry and derived stereo readings.
///
/// Entity constraints are excluded by default. Molecule-level constraints are always excluded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphSymmetryConfig {
    pub automorphism_algorithm: AutomorphismAlgorithm,
    pub max_classification_trials: u32,
    pub include_constraints: bool,
}

impl Default for GraphSymmetryConfig {
    fn default() -> Self {
        Self {
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            max_classification_trials: 4096,
            include_constraints: false,
        }
    }
}

#[cfg(test)]
mod tests;
