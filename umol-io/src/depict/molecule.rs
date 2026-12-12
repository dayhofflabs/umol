//! Depiction construction from graph-IR molecules and supplied layouts.

use std::any::Any;
use std::cmp::Ordering;
use std::collections::{HashSet, VecDeque};
use std::f64::consts::{PI, TAU};
use std::fmt::Write;

use thiserror::Error;
use umol_chem::element::Element;
use umol_geometric_core::{
    complementary_direction, complementary_direction_2d, orientation_2d, polygon,
    same_side_of_axis, signed_volume, Bounds2D, Point2D, Point3D, Segment2D, Vector2D,
    AXIS_SIDE_TOLERANCE,
};
use umol_graph_ir::ir::{
    AromaticSystemView, AsLit, AtomId, BondId, CisTransConfiguration, Entity, GraphSymmetry,
    IsotopeMass, Molecule, RingConfig, RingModel, RingRelation, RingSet, StereoAtomId, StereoCoset,
    StereoKind, StereoLigand, StereoLigandKind, Stereogenicity,
};
use umol_utils::error::UmolError;

use super::{
    AtomItem, AtomLabel, BondItem, DashedContourItem, Depiction, DepictionItem, DepictionReference,
    DoubleBondAlignment, DoubleBondSide, LabelAlignment, TextItem, WedgeItem, WedgeKind,
};
#[cfg(feature = "coordgen")]
use super::{Depict, DepictConfig};
use crate::layout::stereo::{cis_trans_site, graph_symmetry, CisTransSite};
#[cfg(feature = "coordgen")]
use crate::layout::{layout_molecule, LayoutError};
use crate::layout::{MoleculeLayout, MoleculeLayoutError};

const AROMATIC_CONTOUR_OFFSET: f64 = 0.18;
const AROMATIC_ANNOTATION_CLEARANCE: f64 = 0.28;
const AROMATIC_ANNOTATION_STEP: f64 = 0.35;
const AROMATIC_ANNOTATION_EXTERIOR_OFFSET: f64 = 0.35;
const GEOMETRY_EPSILON: f64 = 1.0e-9;
const COLLINEAR_BOND_ANGLE_MIN: f64 = 170.0 * PI / 180.0;
const LABEL_VERTICAL_EPSILON: f64 = 0.05;
const MAX_CONTOUR_MITER: f64 = 4.0;

/// Verifies `layout` against `molecule` and lowers it in one pass.
///
/// Checks frame agreement, stereogenic definite cis/trans agreement, and stereogenic tetrahedral
/// wedge selection, in order, before lowering. Localized bonds and selected stereogenic
/// tetrahedral wedges are followed by visible atom labels, then one trustworthy outer contour and
/// any literal system annotation for each explicit aromatic system; each group is ordered by
/// graph-IR id. Carbon labels are omitted at skeleton vertices unless the carbon is isolated,
/// belongs to a two-atom component, carries an isotope, charge, or radical decoration, or has
/// degree 2 with two equal-order literal bonds that are double bonds or collinear within 10
/// degrees. Definite stereogenic
/// cis/trans stereo is carried by the supplied coordinates. Prostereogenic and nonstereogenic
/// stereo entities are omitted; stereogenicity is determined with `AutomorphismAlgorithm::TrailIr`.
/// Nonliteral projected fields and unsupported overlays, stereo kinds, local aromatic assertions,
/// or constraints are omitted. The projection does not represent dative, multicenter, or
/// noncovalent bonds, unprojected inherent fields, or unsupported constraints. Crossed,
/// degenerate, self-intersecting, and cage-like aromatic projections receive no contour or system
/// annotation.
///
/// # Errors
///
/// Returns [`MoleculeDepictionError::LayoutFrame`] if `layout` does not match `molecule`'s atom
/// frame, [`MoleculeDepictionError::CisTransMismatch`] or
/// [`MoleculeDepictionError::CisTransDegenerate`] if a stereogenic definite cis/trans bond
/// disagrees with or degenerates in `layout`, or [`MoleculeDepictionError::TetrahedralGeometry`] if
/// a stereogenic definite tetrahedral stereo atom cannot be represented by a distinct,
/// geometrically valid display wedge.
///
/// # Semantic properties
///
/// Every emitted tetrahedral wedge replaces its selected localized single bond. Reading the wedge
/// with the TableIR winding convention in the selected ligand frame reproduces the stored coset.
pub(crate) fn depict(
    molecule: &Molecule,
    layout: &MoleculeLayout,
) -> Result<Depiction, MoleculeDepictionError> {
    let has_tetrahedral = has_literal_tetrahedral(molecule);
    let symmetry = check_frame_and_cis_trans(molecule, layout, has_tetrahedral)?;
    let rings = (has_literal_double_bond(molecule) || has_tetrahedral).then(|| {
        molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set()
    });
    let wedges = if has_tetrahedral {
        let symmetry = symmetry
            .as_ref()
            .expect("graph symmetry is computed when a literal tetrahedral stereo atom exists");
        let rings = rings
            .as_ref()
            .expect("ring set is computed when a literal tetrahedral stereo atom exists");
        let candidates = build_tetrahedral_candidates(molecule, layout, symmetry, rings);
        let mut bond_owners = vec![None; molecule.bonds().count()];
        assign_mandatory_tetrahedral_bonds(&candidates, &mut bond_owners)?;
        upgrade_preferred_wedge_pairs(&candidates, &mut bond_owners);
        selected_wedges(&candidates, &bond_owners)
    } else {
        vec![None; molecule.bonds().count()]
    };
    let atom_labels = molecule
        .atoms()
        .ids()
        .map(|atom_id| atom_label(molecule, layout, atom_id))
        .collect::<Vec<_>>();
    let mut items = Vec::new();

    for bond in molecule.bonds().iter() {
        let Some(line_count) = bond
            .order()
            .as_lit()
            .and_then(|order| order.try_into().ok())
        else {
            continue;
        };
        let [first, second] = bond.atom_ids();
        let bond_reference = DepictionReference::Molecule(Entity::Bond(bond.id()));
        if let Some(wedge) = wedges[bond.id().index()] {
            let mut neighbors = molecule.neighbors(wedge.base);
            let continuation = if atom_labels[wedge.base.index()].is_none() && neighbors.len() == 2
            {
                neighbors
                    .find(|neighbor| {
                        wedges[neighbor.bond_id().index()].is_none()
                            && neighbor.bond().order().as_lit() == Some(1)
                    })
                    .map(|neighbor| position(layout, neighbor.atom_id()))
            } else {
                None
            };
            items.push(DepictionItem::Wedge(WedgeItem {
                tip: position(layout, wedge.tip),
                base: position(layout, wedge.base),
                continuation,
                kind: wedge.kind,
                references: vec![
                    bond_reference,
                    DepictionReference::Molecule(Entity::StereoAtom(wedge.stereo_atom)),
                ],
            }));
        } else {
            let double_alignment = if line_count == 2 {
                double_bond_alignment(
                    molecule,
                    layout,
                    rings
                        .as_ref()
                        .expect("ring set is computed when a literal double bond exists"),
                    &atom_labels,
                    bond.id(),
                    first,
                    second,
                )
            } else {
                DoubleBondAlignment::default()
            };
            items.push(DepictionItem::Bond(BondItem {
                start: position(layout, first),
                end: position(layout, second),
                line_count,
                double_alignment,
                references: vec![bond_reference],
            }));
        }
    }

    for (atom, label) in molecule.atoms().iter().zip(atom_labels) {
        let Some(label) = label else {
            continue;
        };
        let alignment = atom_label_alignment(molecule, layout, atom.id(), &label);
        items.push(DepictionItem::Atom(AtomItem {
            position: position(layout, atom.id()),
            label,
            alignment,
            references: vec![DepictionReference::Molecule(Entity::Atom(atom.id()))],
        }));
    }

    for system in molecule.aromatic_systems().iter() {
        let Some(contour) = aromatic_contour(molecule, layout, system) else {
            continue;
        };
        let annotation = aromatic_annotation(molecule, layout, system, &contour.points);
        items.push(DepictionItem::DashedContour(contour));
        if let Some(annotation) = annotation {
            items.push(DepictionItem::Text(annotation));
        }
    }

    Ok(Depiction::from_items(items))
}

#[cfg(feature = "coordgen")]
impl Depict for Molecule {
    type Layout = MoleculeLayout;
    type Error = MoleculeDepictionError;

    fn layout_with(&self, config: &DepictConfig) -> Result<Self::Layout, Self::Error> {
        layout_molecule(self, config.layout_algorithm).map_err(MoleculeDepictionError::Layout)
    }

    fn verify_layout(&self, layout: &Self::Layout) -> Result<(), Self::Error> {
        verify_layout(self, layout)
    }

    fn depict_layout(&self, layout: &Self::Layout) -> Result<Depiction, Self::Error> {
        depict(self, layout)
    }
}

fn verify_layout(
    molecule: &Molecule,
    layout: &MoleculeLayout,
) -> Result<(), MoleculeDepictionError> {
    let has_tetrahedral = has_literal_tetrahedral(molecule);
    let symmetry = check_frame_and_cis_trans(molecule, layout, has_tetrahedral)?;
    if has_tetrahedral {
        let symmetry = symmetry
            .as_ref()
            .expect("graph symmetry is computed when a literal tetrahedral stereo atom exists");
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        let candidates = build_tetrahedral_candidates(molecule, layout, symmetry, &rings);
        let mut bond_owners = vec![None; molecule.bonds().count()];
        assign_mandatory_tetrahedral_bonds(&candidates, &mut bond_owners)?;
    }
    Ok(())
}

fn check_frame_and_cis_trans(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    need_symmetry: bool,
) -> Result<Option<GraphSymmetry>, MoleculeDepictionError> {
    layout.check_frame(molecule)?;
    let has_cis_trans = molecule
        .stereo_bonds()
        .iter()
        .any(|stereo| stereo.attributes().configuration.kind() == Some(StereoKind::CisTrans));
    if !has_cis_trans && !need_symmetry {
        return Ok(None);
    }
    let symmetry = graph_symmetry(molecule);
    if has_cis_trans {
        for stereo_id in molecule.stereo_bonds().ids() {
            if let Some(site) = cis_trans_site(molecule, stereo_id, &symmetry) {
                check_cis_trans(layout, site)?;
            }
        }
    }
    Ok(need_symmetry.then_some(symmetry))
}

fn check_cis_trans(
    layout: &MoleculeLayout,
    site: CisTransSite,
) -> Result<(), MoleculeDepictionError> {
    let [site_0, site_1] = site.site.map(|atom| position(layout, atom).with_z(0.0));
    let ligands = site.ligands.map(|atom| position(layout, atom).with_z(0.0));
    let found = match same_side_of_axis(site_0, site_1, ligands[0], ligands[1]) {
        Some(true) => CisTransConfiguration::Z,
        Some(false) => CisTransConfiguration::E,
        None => {
            return Err(MoleculeDepictionError::CisTransDegenerate {
                bond: site.bond,
                ligand: degenerate_ligand(site_0, site_1, site.ligands, ligands),
            })
        }
    };
    if found != site.configuration {
        return Err(MoleculeDepictionError::CisTransMismatch {
            bond: site.bond,
            expected: site.configuration,
            found,
        });
    }
    Ok(())
}

fn degenerate_ligand(
    site_0: Point3D,
    site_1: Point3D,
    ligands: [AtomId; 2],
    points: [Point3D; 2],
) -> AtomId {
    ligands
        .into_iter()
        .zip(points)
        .find(|&(_, point)| same_side_of_axis(site_0, site_1, point, point).is_none())
        .map_or(ligands[0], |(ligand, _)| ligand)
}

/// Failures while laying out, verifying, or depicting a graph-IR [`Molecule`].
#[derive(Clone, Debug, Error, PartialEq)]
pub enum MoleculeDepictionError {
    /// The configured layout backend could not produce coordinates.
    #[cfg(feature = "coordgen")]
    #[error("layout: {0}")]
    Layout(#[from] LayoutError),
    /// The supplied layout does not share the molecule's dense atom frame.
    #[error("layout frame: {0}")]
    LayoutFrame(#[from] MoleculeLayoutError),
    /// The supplied coordinates draw a definite cis/trans bond in the opposite configuration.
    #[error("bond {bond} is stored as {expected:?} but its supplied coordinates draw {found:?}")]
    CisTransMismatch {
        bond: BondId,
        expected: CisTransConfiguration,
        found: CisTransConfiguration,
    },
    /// A selected ligand of a definite cis/trans bond lies on the site axis, so no side is drawn.
    #[error("bond {bond}: ligand atom {ligand} lies on the cis/trans site axis")]
    CisTransDegenerate { bond: BondId, ligand: AtomId },
    /// A definite tetrahedral stereo atom could not be represented by a display wedge.
    #[error("tetrahedral geometry cannot establish a display wedge for stereo atom {stereo_atom}")]
    TetrahedralGeometry { stereo_atom: StereoAtomId },
}

impl UmolError for MoleculeDepictionError {
    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[derive(Clone, Copy)]
struct SelectedWedge {
    stereo_atom: StereoAtomId,
    tip: AtomId,
    base: AtomId,
    kind: WedgeKind,
}

#[derive(Clone, Copy)]
struct WedgeCandidate {
    bond: BondId,
    base: AtomId,
    kind: WedgeKind,
    priority: WedgePriority,
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct WedgePriority {
    collinear_plain: bool,
    stereo_neighbor: bool,
    reentrant_wedge: bool,
    stereo_neighbor_hashed: bool,
    topological_role: u8,
    branch_size: usize,
    base_degree: usize,
    base_atomic_number: u16,
    bisector_deviation: u32,
    direction_rank: (i32, i32),
    bond_index: usize,
}

struct WedgeContext<'a> {
    molecule: &'a Molecule,
    layout: &'a MoleculeLayout,
    rings: &'a RingSet,
    tetrahedral_sites: &'a [bool],
    shortest_bridge_bonds: &'a HashSet<(AtomId, BondId)>,
}

struct TetrahedralCandidates {
    stereo_atom: StereoAtomId,
    site: AtomId,
    wedges: Vec<WedgeCandidate>,
    preferred_pairs: Vec<[BondId; 2]>,
}

#[derive(Clone, Copy)]
struct WedgePairCandidate {
    first: WedgeCandidate,
    second: WedgeCandidate,
    wedge_arc: f64,
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct WedgePairPriority {
    reflex_wedge_arc: bool,
    stereo_neighbor_count: u8,
    max_role: u8,
    min_role: u8,
    branch_size_sum: usize,
    wedge_arc_quantized: u32,
    degree_sum: usize,
    atomic_numbers: (u16, u16),
    directions: ((i32, i32), (i32, i32)),
    bond_indices: (usize, usize),
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct SpiroPairPriority {
    stereo_neighbor_count: u8,
    is_fused_ring: bool,
    ring_size: usize,
    wedge_arc_quantized: u32,
    directions: ((i32, i32), (i32, i32)),
    bond_indices: (usize, usize),
}

fn has_literal_tetrahedral(molecule: &Molecule) -> bool {
    molecule.stereo_atoms().iter().any(|stereo| {
        stereo
            .attributes()
            .configuration
            .as_lit()
            .is_some_and(|configuration| configuration.kind == StereoKind::Tetrahedral)
    })
}

fn build_tetrahedral_candidates(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    symmetry: &GraphSymmetry,
    rings: &RingSet,
) -> Vec<TetrahedralCandidates> {
    let stereo_ids = molecule
        .stereo_atoms()
        .iter()
        .filter(|stereo| {
            stereo
                .attributes()
                .configuration
                .as_lit()
                .is_some_and(|configuration| configuration.kind == StereoKind::Tetrahedral)
                && stereo.with_symmetry(symmetry).stereogenicity() == Stereogenicity::Stereogenic
        })
        .map(|stereo| stereo.id())
        .collect::<Vec<_>>();
    let mut tetrahedral_sites = vec![false; molecule.atoms().count()];
    for &stereo_id in &stereo_ids {
        tetrahedral_sites[molecule.stereo_atom(stereo_id).site_id().index()] = true;
    }
    let shortest_bridge_bonds = shortest_bridgehead_bonds(molecule, rings);
    let context = WedgeContext {
        molecule,
        layout,
        rings,
        tetrahedral_sites: &tetrahedral_sites,
        shortest_bridge_bonds: &shortest_bridge_bonds,
    };

    stereo_ids
        .into_iter()
        .map(|stereo_id| tetrahedral_candidates(&context, stereo_id))
        .collect()
}

fn assign_mandatory_tetrahedral_bonds(
    candidates: &[TetrahedralCandidates],
    bond_owners: &mut [Option<usize>],
) -> Result<(), MoleculeDepictionError> {
    for stereo_index in 0..candidates.len() {
        let mut visited_bonds = vec![false; bond_owners.len()];
        if !assign_distinct_wedge(stereo_index, candidates, bond_owners, &mut visited_bonds) {
            return Err(MoleculeDepictionError::TetrahedralGeometry {
                stereo_atom: candidates[stereo_index].stereo_atom,
            });
        }
    }
    Ok(())
}

fn upgrade_preferred_wedge_pairs(
    candidates: &[TetrahedralCandidates],
    bond_owners: &mut [Option<usize>],
) {
    let mut locked_bonds = vec![false; bond_owners.len()];
    for (stereo_index, stereo) in candidates.iter().enumerate() {
        if stereo.preferred_pairs.is_empty() {
            continue;
        }
        for &[first_bond, second_bond] in &stereo.preferred_pairs {
            if locked_bonds[first_bond.index()] || locked_bonds[second_bond.index()] {
                continue;
            }
            if try_assign_wedge_pair(
                stereo_index,
                first_bond,
                second_bond,
                candidates,
                bond_owners,
                &locked_bonds,
            ) {
                locked_bonds[first_bond.index()] = true;
                locked_bonds[second_bond.index()] = true;
                break;
            }
        }
    }
}

fn try_assign_wedge_pair(
    stereo_index: usize,
    first_bond: BondId,
    second_bond: BondId,
    candidates: &[TetrahedralCandidates],
    bond_owners: &mut [Option<usize>],
    locked_bonds: &[bool],
) -> bool {
    let first_idx = first_bond.index();
    let second_idx = second_bond.index();
    let mut trial_owners = bond_owners.to_vec();

    for owner in &mut trial_owners {
        if *owner == Some(stereo_index) {
            *owner = None;
        }
    }

    let displaced = [trial_owners[first_idx], trial_owners[second_idx]];
    trial_owners[first_idx] = Some(stereo_index);
    trial_owners[second_idx] = Some(stereo_index);

    for other in displaced.into_iter().flatten() {
        debug_assert_ne!(other, stereo_index);
        let mut visited_bonds = locked_bonds.to_vec();
        visited_bonds[first_idx] = true;
        visited_bonds[second_idx] = true;
        if !assign_distinct_wedge(other, candidates, &mut trial_owners, &mut visited_bonds) {
            return false;
        }
    }

    bond_owners.copy_from_slice(&trial_owners);
    true
}

fn selected_wedges(
    candidates: &[TetrahedralCandidates],
    bond_owners: &[Option<usize>],
) -> Vec<Option<SelectedWedge>> {
    bond_owners
        .iter()
        .enumerate()
        .map(|(bond_index, owner)| {
            let stereo_index = (*owner)?;
            let stereo = &candidates[stereo_index];
            let wedge = stereo
                .wedges
                .iter()
                .find(|wedge| wedge.bond.index() == bond_index)
                .expect("wedge assignment retains one candidate for its owning stereo atom");
            Some(SelectedWedge {
                stereo_atom: stereo.stereo_atom,
                tip: stereo.site,
                base: wedge.base,
                kind: wedge.kind,
            })
        })
        .collect()
}

fn tetrahedral_candidates(
    context: &WedgeContext<'_>,
    stereo_id: StereoAtomId,
) -> TetrahedralCandidates {
    let stereo = context.molecule.stereo_atom(stereo_id);
    let site = stereo.site_id();
    let mut ligands = stereo
        .ligands()
        .map(|ligand| StereoLigand::new(ligand.atom_id(), ligand.kind()))
        .collect::<Vec<_>>();
    ligands.sort_by_key(|ligand| {
        (
            ligand.kind != StereoLigandKind::Atom,
            ligand.atom_id,
            ligand.kind,
        )
    });
    let StereoCoset::Lit(coset) = stereo
        .coset_for(ligands.iter().copied())
        .expect("a closed stereo atom can be reframed over its stored distinct ligands")
    else {
        unreachable!("literal stereo configuration remains literal after reframing")
    };
    let explicit_atoms = ligands
        .iter()
        .filter(|ligand| ligand.kind == StereoLigandKind::Atom)
        .map(|ligand| ligand.atom_id)
        .collect::<Vec<_>>();

    let mut wedges = ligands
        .iter()
        .filter(|ligand| ligand.kind == StereoLigandKind::Atom)
        .filter_map(|ligand| {
            let bond = context.molecule.bonds().of(site, ligand.atom_id)?;
            if bond.order().as_lit() != Some(1) {
                return None;
            }
            let kind = wedge_kind(context.layout, site, &ligands, *ligand, coset)?;
            let priority = wedge_priority(
                context,
                site,
                bond.id(),
                ligand.atom_id,
                kind,
                &explicit_atoms,
            );
            Some(WedgeCandidate {
                bond: bond.id(),
                base: ligand.atom_id,
                kind,
                priority,
            })
        })
        .collect::<Vec<_>>();
    wedges.sort_by_key(|wedge| wedge.priority);
    let preferred_pairs = preferred_wedge_pairs(context, site, &explicit_atoms, &wedges);

    TetrahedralCandidates {
        stereo_atom: stereo.id(),
        site,
        wedges,
        preferred_pairs,
    }
}

fn preferred_wedge_pairs(
    context: &WedgeContext<'_>,
    site: AtomId,
    explicit_atoms: &[AtomId],
    wedges: &[WedgeCandidate],
) -> Vec<[BondId; 2]> {
    if explicit_atoms.len() != 4 || wedges.len() < 2 {
        return Vec::new();
    }
    if wedges.iter().any(|wedge| {
        !wedge.priority.collinear_plain
            && !wedge.priority.stereo_neighbor
            && wedge.priority.topological_role == 0
    }) {
        return Vec::new();
    }

    let adjacent_pairs = adjacent_wedge_pairs(context.layout, site, explicit_atoms, wedges);
    if adjacent_pairs.is_empty() {
        return Vec::new();
    }

    let has_non_collinear_single = wedges.iter().any(|wedge| !wedge.priority.collinear_plain);

    let ring_bond_count = explicit_atoms
        .iter()
        .filter(|&&neighbor| {
            context
                .molecule
                .bonds()
                .of(site, neighbor)
                .is_some_and(|bond| context.rings.contains_bond(bond.id()))
        })
        .count();
    if ring_bond_count == 2 {
        if let Some(exocyclic_pair) = adjacent_pairs.iter().find(|pair| {
            is_simple_exocyclic_substituent(context, site, pair.first)
                && is_simple_exocyclic_substituent(context, site, pair.second)
        }) {
            let mut result = vec![[exocyclic_pair.first.bond, exocyclic_pair.second.bond]];
            if !has_non_collinear_single {
                for pair in ranked_general_pairs(&adjacent_pairs) {
                    if pair != result[0] {
                        result.push(pair);
                    }
                }
            }
            return result;
        }
    }

    if ring_bond_count == 4 {
        let spiro_pairs = spiro_preferred_pairs(context, site, &adjacent_pairs);
        if !spiro_pairs.is_empty() {
            let has_clean_spiro = spiro_pairs
                .iter()
                .any(|(priority, _)| priority.stereo_neighbor_count == 0);
            let has_clean_single = wedges
                .iter()
                .any(|wedge| !wedge.priority.collinear_plain && !wedge.priority.stereo_neighbor);
            if has_clean_spiro || !has_clean_single {
                let mut result = spiro_pairs
                    .into_iter()
                    .map(|(_, pair)| pair)
                    .collect::<Vec<_>>();
                if !has_non_collinear_single {
                    for pair in ranked_general_pairs(&adjacent_pairs) {
                        if !result.contains(&pair) {
                            result.push(pair);
                        }
                    }
                }
                return result;
            }
            return Vec::new();
        }
    }

    if !has_non_collinear_single {
        return ranked_general_pairs(&adjacent_pairs);
    }

    Vec::new()
}

fn adjacent_wedge_pairs(
    layout: &MoleculeLayout,
    site: AtomId,
    explicit_atoms: &[AtomId],
    wedges: &[WedgeCandidate],
) -> Vec<WedgePairCandidate> {
    let origin = position(layout, site);
    let mut angled = Vec::with_capacity(explicit_atoms.len());
    for &atom in explicit_atoms {
        let Some(unit) = (position(layout, atom) - origin).normalize() else {
            return Vec::new();
        };
        let raw = unit.angle();
        let angle = if raw < 0.0 { raw + TAU } else { raw };
        angled.push((angle, atom));
    }
    angled.sort_by(|(first, _), (second, _)| first.total_cmp(second));

    let mut gaps = [0.0_f64; 4];
    for index in 0..4 {
        let start = angled[index].0;
        let end = if index + 1 == 4 {
            angled[0].0 + TAU
        } else {
            angled[index + 1].0
        };
        gaps[index] = end - start;
    }

    let mut pairs = Vec::new();
    for index in 0..4 {
        let first_atom = angled[index].1;
        let second_atom = angled[(index + 1) % 4].1;
        let (Some(&first), Some(&second)) = (
            wedges.iter().find(|wedge| wedge.base == first_atom),
            wedges.iter().find(|wedge| wedge.base == second_atom),
        ) else {
            continue;
        };
        if first.kind == second.kind {
            continue;
        }
        let plain_arc = gaps[(index + 2) % 4];
        if plain_arc >= COLLINEAR_BOND_ANGLE_MIN - GEOMETRY_EPSILON {
            continue;
        }
        pairs.push(WedgePairCandidate {
            first,
            second,
            wedge_arc: gaps[index],
        });
    }
    pairs
}

fn is_simple_exocyclic_substituent(
    context: &WedgeContext<'_>,
    site: AtomId,
    candidate: WedgeCandidate,
) -> bool {
    if context.rings.contains_bond(candidate.bond)
        || context.tetrahedral_sites[candidate.base.index()]
        || context.rings.contains_atom(candidate.base)
    {
        return false;
    }
    if context.molecule.atom(candidate.base).element().as_lit() == Some(Element::H) {
        return false;
    }
    context.molecule.neighbors(candidate.base).len() == 1
        || acyclic_branch_size(context.molecule, site, candidate.bond, candidate.base) <= 3
}

fn spiro_preferred_pairs(
    context: &WedgeContext<'_>,
    site: AtomId,
    adjacent_pairs: &[WedgePairCandidate],
) -> Vec<(SpiroPairPriority, [BondId; 2])> {
    let site_rings = context
        .rings
        .iter()
        .filter(|ring| ring.atoms().contains(&site))
        .map(|ring| ring.id)
        .collect::<Vec<_>>();
    let mut spiro_ring_ids = Vec::new();
    for (index, &first_ring) in site_rings.iter().enumerate() {
        for &second_ring in &site_rings[(index + 1)..] {
            if context.rings.relation(first_ring, second_ring) == RingRelation::Spiro {
                if !spiro_ring_ids.contains(&first_ring) {
                    spiro_ring_ids.push(first_ring);
                }
                if !spiro_ring_ids.contains(&second_ring) {
                    spiro_ring_ids.push(second_ring);
                }
            }
        }
    }
    if spiro_ring_ids.is_empty() {
        return Vec::new();
    }

    let mut ranked = Vec::new();
    for ring_id in spiro_ring_ids {
        let Some(ring) = context.rings.get(ring_id) else {
            continue;
        };
        let ring_bonds_at_site = ring
            .bonds()
            .iter()
            .copied()
            .filter(|&bond_id| context.molecule.bond(bond_id).atom_ids().contains(&site))
            .collect::<Vec<_>>();
        let [bond_a, bond_b] = ring_bonds_at_site.as_slice() else {
            continue;
        };
        let Some(pair) = adjacent_pairs.iter().find(|pair| {
            (pair.first.bond == *bond_a && pair.second.bond == *bond_b)
                || (pair.first.bond == *bond_b && pair.second.bond == *bond_a)
        }) else {
            continue;
        };
        let stereo_neighbor_count = u8::from(pair.first.priority.stereo_neighbor)
            + u8::from(pair.second.priority.stereo_neighbor);
        let is_fused_ring = !context.rings.fused_neighbors(ring_id).is_empty();
        let directions = ordered_pair(
            pair.first.priority.direction_rank,
            pair.second.priority.direction_rank,
        );
        let bond_indices = ordered_pair(pair.first.bond.index(), pair.second.bond.index());
        let priority = SpiroPairPriority {
            stereo_neighbor_count,
            is_fused_ring,
            ring_size: ring.len(),
            wedge_arc_quantized: (pair.wedge_arc * 100.0).round() as u32,
            directions,
            bond_indices,
        };
        ranked.push((priority, [pair.first.bond, pair.second.bond]));
    }
    ranked.sort_by_key(|(priority, _)| *priority);
    ranked
}

fn ranked_general_pairs(adjacent_pairs: &[WedgePairCandidate]) -> Vec<[BondId; 2]> {
    let mut ranked = adjacent_pairs
        .iter()
        .map(|pair| {
            let first = pair.first.priority;
            let second = pair.second.priority;
            let priority = WedgePairPriority {
                reflex_wedge_arc: pair.wedge_arc >= COLLINEAR_BOND_ANGLE_MIN - GEOMETRY_EPSILON,
                stereo_neighbor_count: u8::from(first.stereo_neighbor)
                    + u8::from(second.stereo_neighbor),
                max_role: first.topological_role.max(second.topological_role),
                min_role: first.topological_role.min(second.topological_role),
                branch_size_sum: first.branch_size + second.branch_size,
                wedge_arc_quantized: (pair.wedge_arc * 100.0).round() as u32,
                degree_sum: first.base_degree + second.base_degree,
                atomic_numbers: ordered_pair(first.base_atomic_number, second.base_atomic_number),
                directions: ordered_pair(first.direction_rank, second.direction_rank),
                bond_indices: ordered_pair(first.bond_index, second.bond_index),
            };
            (priority, [pair.first.bond, pair.second.bond])
        })
        .collect::<Vec<_>>();
    ranked.sort_by_key(|(priority, _)| *priority);
    ranked.into_iter().map(|(_, pair)| pair).collect()
}

fn ordered_pair<T: Ord>(first: T, second: T) -> (T, T) {
    if first <= second {
        (first, second)
    } else {
        (second, first)
    }
}

fn wedge_priority(
    context: &WedgeContext<'_>,
    site: AtomId,
    bond_id: BondId,
    base: AtomId,
    kind: WedgeKind,
    explicit_atoms: &[AtomId],
) -> WedgePriority {
    let is_shortest_bridge = context.shortest_bridge_bonds.contains(&(site, bond_id));
    let (collinear_plain, reentrant_wedge, bisector_deviation) = single_wedge_geometry(
        context.layout,
        site,
        base,
        explicit_atoms,
        is_shortest_bridge,
    );
    let stereo_neighbor = context.tetrahedral_sites[base.index()];
    let stereo_neighbor_hashed = stereo_neighbor && kind == WedgeKind::Hashed;
    let base_degree = context.molecule.neighbors(base).len();
    let base_element = context.molecule.atom(base).element().as_lit();
    let topological_role = wedge_topological_role(
        context.rings,
        bond_id,
        is_shortest_bridge,
        base_degree,
        base_element,
    );
    let branch_size = if topological_role == 4 {
        acyclic_branch_size(context.molecule, site, bond_id, base)
    } else {
        0
    };
    let base_atomic_number =
        base_element.map_or(u16::MAX, |element| u16::from(element.atomic_number()));
    let direction_rank = (position(context.layout, base) - position(context.layout, site))
        .normalize()
        .map_or((i32::MAX, i32::MAX), |unit| {
            (
                (unit.x * 10_000.0).round() as i32,
                (-unit.y * 10_000.0).round() as i32,
            )
        });

    WedgePriority {
        collinear_plain,
        stereo_neighbor,
        reentrant_wedge,
        stereo_neighbor_hashed,
        topological_role,
        branch_size,
        base_degree,
        base_atomic_number,
        bisector_deviation,
        direction_rank,
        bond_index: bond_id.index(),
    }
}

fn single_wedge_geometry(
    layout: &MoleculeLayout,
    site: AtomId,
    base: AtomId,
    explicit_atoms: &[AtomId],
    is_shortest_bridge: bool,
) -> (bool, bool, u32) {
    let origin = position(layout, site);
    let candidate_vec = position(layout, base) - origin;
    let other_vecs = explicit_atoms
        .iter()
        .copied()
        .filter(|&atom| atom != base)
        .map(|atom| position(layout, atom) - origin)
        .collect::<Vec<_>>();

    let mut collinear_plain = false;
    if !is_shortest_bridge {
        for first_index in 0..other_vecs.len() {
            for second_index in (first_index + 1)..other_vecs.len() {
                if other_vecs[first_index]
                    .angle_between(other_vecs[second_index])
                    .is_some_and(|angle| angle >= COLLINEAR_BOND_ANGLE_MIN - GEOMETRY_EPSILON)
                {
                    collinear_plain = true;
                }
            }
        }
    }

    let [first_vec, second_vec] = other_vecs.as_slice() else {
        return (collinear_plain, false, 0);
    };

    let reentrant_wedge = if collinear_plain || is_shortest_bridge {
        false
    } else {
        match (
            first_vec.normalize(),
            second_vec.normalize(),
            candidate_vec.normalize(),
        ) {
            (Some(u_a), Some(u_b), Some(u_c)) => {
                let ab = u_a.cross(u_b);
                let ac = u_a.cross(u_c);
                let cb = u_c.cross(u_b);
                (ab > GEOMETRY_EPSILON && ac > GEOMETRY_EPSILON && cb > GEOMETRY_EPSILON)
                    || (ab < -GEOMETRY_EPSILON && ac < -GEOMETRY_EPSILON && cb < -GEOMETRY_EPSILON)
            }
            _ => false,
        }
    };

    let bisector_deviation = match (
        candidate_vec.angle_between(*first_vec),
        candidate_vec.angle_between(*second_vec),
    ) {
        (Some(first_angle), Some(second_angle)) => {
            ((first_angle - second_angle).abs() * 100.0).round() as u32
        }
        _ => u32::MAX,
    };

    (collinear_plain, reentrant_wedge, bisector_deviation)
}

fn wedge_topological_role(
    rings: &RingSet,
    bond_id: BondId,
    is_shortest_bridge: bool,
    base_degree: usize,
    base_element: Option<Element>,
) -> u8 {
    if is_shortest_bridge {
        return 0;
    }
    if !rings.contains_bond(bond_id) {
        return if base_degree == 1 {
            match base_element {
                Some(Element::H) => 1,
                Some(Element::C) => 3,
                _ => 2,
            }
        } else {
            4
        };
    }
    let bond_ring_count = rings
        .iter()
        .filter(|ring| ring.bonds().contains(&bond_id))
        .count();
    if bond_ring_count >= 2 {
        6
    } else {
        5
    }
}

fn acyclic_branch_size(
    molecule: &Molecule,
    site: AtomId,
    blocked_bond: BondId,
    start: AtomId,
) -> usize {
    let mut visited = vec![false; molecule.atoms().count()];
    visited[site.index()] = true;
    visited[start.index()] = true;
    let mut queue = VecDeque::from([start]);
    let mut count = 0usize;

    while let Some(atom_id) = queue.pop_front() {
        count += 1;
        for neighbor in molecule.neighbors(atom_id) {
            if neighbor.bond_id() == blocked_bond {
                continue;
            }
            let next = neighbor.atom_id();
            if !visited[next.index()] {
                visited[next.index()] = true;
                queue.push_back(next);
            }
        }
    }

    count
}

fn shortest_bridgehead_bonds(molecule: &Molecule, rings: &RingSet) -> HashSet<(AtomId, BondId)> {
    let mut result = HashSet::new();
    for edge in rings.graph().edges() {
        if edge.relation != RingRelation::Bridged {
            continue;
        }
        let (Some(first_ring), Some(second_ring)) = (rings.get(edge.first), rings.get(edge.second))
        else {
            continue;
        };
        let shared = rings.shared_bonds(edge.first, edge.second);
        let shared_len = shared.len();
        if shared_len < 2 {
            continue;
        }
        let first_other = first_ring.len().saturating_sub(shared_len);
        let second_other = second_ring.len().saturating_sub(shared_len);
        if shared_len > first_other
            || shared_len > second_other
            || (shared_len == first_other && shared_len == second_other)
        {
            continue;
        }
        for &bond_id in &shared {
            for atom_id in molecule.bond(bond_id).atom_ids() {
                let incident_shared = shared
                    .iter()
                    .filter(|&&other| molecule.bond(other).atom_ids().contains(&atom_id))
                    .count();
                if incident_shared == 1 {
                    result.insert((atom_id, bond_id));
                }
            }
        }
    }
    result
}

fn assign_distinct_wedge(
    stereo_index: usize,
    candidates: &[TetrahedralCandidates],
    bond_owners: &mut [Option<usize>],
    visited_bonds: &mut [bool],
) -> bool {
    for wedge in &candidates[stereo_index].wedges {
        let bond_index = wedge.bond.index();
        if visited_bonds[bond_index] {
            continue;
        }
        visited_bonds[bond_index] = true;
        let displaced = bond_owners[bond_index];
        if displaced.is_none_or(|owner| {
            assign_distinct_wedge(owner, candidates, bond_owners, visited_bonds)
        }) {
            bond_owners[bond_index] = Some(stereo_index);
            return true;
        }
    }
    false
}

fn wedge_kind(
    layout: &MoleculeLayout,
    site: AtomId,
    ligands: &[StereoLigand],
    wedged: StereoLigand,
    coset: u32,
) -> Option<WedgeKind> {
    [WedgeKind::Solid, WedgeKind::Hashed]
        .into_iter()
        .find(|&kind| wedge_coset(layout, site, ligands, wedged, kind) == Some(coset))
}

fn wedge_coset(
    layout: &MoleculeLayout,
    site: AtomId,
    ligands: &[StereoLigand],
    wedged: StereoLigand,
    kind: WedgeKind,
) -> Option<u32> {
    let center = position(layout, site).with_z(0.0);
    let actual_positions = ligands
        .iter()
        .filter(|ligand| ligand.kind == StereoLigandKind::Atom)
        .map(|ligand| position(layout, ligand.atom_id).with_z(0.0))
        .collect::<Vec<_>>();
    let virtual_position = complementary_direction(center, &actual_positions);
    let wedge_z = match kind {
        WedgeKind::Solid => 1.0,
        WedgeKind::Hashed => -1.0,
    };
    let points = ligands
        .iter()
        .map(|ligand| match ligand.kind {
            StereoLigandKind::Atom if *ligand == wedged => {
                position(layout, ligand.atom_id).with_z(wedge_z)
            }
            StereoLigandKind::Atom => position(layout, ligand.atom_id).with_z(0.0),
            StereoLigandKind::ImplicitHydrogen
            | StereoLigandKind::LonePair
            | StereoLigandKind::Virtual => virtual_position,
        })
        .collect::<Vec<_>>();
    let [first, second, third, fourth] = points.as_slice() else {
        return None;
    };
    let volume = signed_volume(*first, *second, *third, *fourth);
    if !volume.is_finite() || volume == 0.0 {
        return None;
    }
    Some(u32::from(volume >= 0.0))
}

fn atom_label(molecule: &Molecule, layout: &MoleculeLayout, atom_id: AtomId) -> Option<AtomLabel> {
    let atom = molecule.atom(atom_id);
    let element = atom.element().as_lit()?;
    let isotope = match atom.isotope_mass().as_lit() {
        Some(IsotopeMass::MassNumber(mass)) => Some(mass),
        _ => None,
    };
    let charge = atom.charge().as_lit().filter(|&charge| charge != 0);
    let unpaired_electrons = atom
        .unpaired_electrons()
        .count
        .as_lit()
        .filter(|&count| count > 0);
    let isolated_carbon = element == Element::C && atom.neighbors().len() == 0;
    let two_atom_carbon = element == Element::C
        && atom.neighbors().len() == 1
        && atom
            .neighbors()
            .next()
            .is_some_and(|neighbor| molecule.neighbors(neighbor.atom_id()).len() == 1);
    let decorated = isotope.is_some() || charge.is_some() || unpaired_electrons.is_some();
    if element == Element::C
        && !isolated_carbon
        && !two_atom_carbon
        && !decorated
        && !is_labeled_degree_two_carbon(molecule, layout, atom_id)
    {
        return None;
    }

    let hydrogen_count = atom
        .implicit_hydrogens()
        .as_lit()
        .filter(|&count| count > 0)
        .and_then(|count| u64::try_from(count).ok())
        .unwrap_or(0);

    let mut charge_and_unpaired = String::new();
    append_charge_and_unpaired(&mut charge_and_unpaired, charge, unpaired_electrons);

    Some(AtomLabel {
        element: element.symbol().to_owned(),
        isotope: isotope.map(|mass| mass.to_string()),
        hydrogen_count,
        charge_and_unpaired: (!charge_and_unpaired.is_empty()).then_some(charge_and_unpaired),
    })
}

fn is_labeled_degree_two_carbon(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    atom_id: AtomId,
) -> bool {
    let mut neighbors = molecule.neighbors(atom_id);
    let (Some(first), Some(second), None) = (neighbors.next(), neighbors.next(), neighbors.next())
    else {
        return false;
    };
    let (Some(first_order), Some(second_order)) = (
        first.bond().order().as_lit(),
        second.bond().order().as_lit(),
    ) else {
        return false;
    };
    if first_order != second_order || first_order == 0 {
        return false;
    }
    if first_order == 2 {
        return true;
    }
    let origin = position(layout, atom_id);
    let first_vec = position(layout, first.atom_id()) - origin;
    let second_vec = position(layout, second.atom_id()) - origin;
    first_vec
        .angle_between(second_vec)
        .is_some_and(|angle| angle >= COLLINEAR_BOND_ANGLE_MIN - GEOMETRY_EPSILON)
}

fn atom_label_alignment(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    atom_id: AtomId,
    label: &AtomLabel,
) -> LabelAlignment {
    let origin = position(layout, atom_id);
    let neighbor_directions = molecule
        .neighbors(atom_id)
        .map(|neighbor| position(layout, neighbor.atom_id()) - origin)
        .collect::<Vec<_>>();
    let degree = neighbor_directions.len();
    if degree == 0 {
        return if is_isolated_chalcogen_or_halogen_hydride(molecule, atom_id, label) {
            LabelAlignment::Right
        } else {
            LabelAlignment::Left
        };
    }

    let open = complementary_direction_2d(&neighbor_directions);
    if open.length() <= LABEL_VERTICAL_EPSILON {
        return LabelAlignment::Left;
    }
    let Some(open) = open.normalize() else {
        return LabelAlignment::Left;
    };

    if open.x < -LABEL_VERTICAL_EPSILON {
        LabelAlignment::Right
    } else if degree == 2 && open.x.abs() <= LABEL_VERTICAL_EPSILON && label.hydrogen_count > 0 {
        if open.y > LABEL_VERTICAL_EPSILON {
            LabelAlignment::Above
        } else if open.y < -LABEL_VERTICAL_EPSILON {
            LabelAlignment::Below
        } else {
            LabelAlignment::Left
        }
    } else {
        LabelAlignment::Left
    }
}

fn is_isolated_chalcogen_or_halogen_hydride(
    molecule: &Molecule,
    atom_id: AtomId,
    label: &AtomLabel,
) -> bool {
    if label.hydrogen_count == 0 || label.isotope.is_some() || label.charge_and_unpaired.is_some() {
        return false;
    }
    matches!(
        molecule.atom(atom_id).element().as_lit(),
        Some(
            Element::O
                | Element::S
                | Element::Se
                | Element::Te
                | Element::F
                | Element::Cl
                | Element::Br
                | Element::I
        )
    )
}

fn has_literal_double_bond(molecule: &Molecule) -> bool {
    molecule
        .bonds()
        .iter()
        .any(|bond| bond.order().as_lit() == Some(2))
}

struct DoubleBondRingCandidate {
    side: DoubleBondSide,
    other_double_bonds: usize,
    is_six_ring: bool,
    ring_size: usize,
    abs_area: f64,
    centroid: Option<Point2D>,
}

fn double_bond_alignment(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    rings: &RingSet,
    atom_labels: &[Option<AtomLabel>],
    bond_id: BondId,
    first: AtomId,
    second: AtomId,
) -> DoubleBondAlignment {
    let first_degree = molecule.neighbors(first).len();
    let second_degree = molecule.neighbors(second).len();
    let symmetric_terminal =
        (first_degree <= 1 && second_degree != 2) || (second_degree <= 1 && first_degree != 2);
    if symmetric_terminal || is_cumulene_double_bond(molecule, bond_id, first, second) {
        return centered_double_bond_alignment(
            molecule,
            layout,
            atom_labels,
            bond_id,
            first,
            second,
        );
    }

    let side = ring_double_bond_side(molecule, layout, rings, bond_id, first, second)
        .or_else(|| acyclic_double_bond_side(molecule, layout, bond_id, first, second));
    let Some(side) = side else {
        return centered_double_bond_alignment(
            molecule,
            layout,
            atom_labels,
            bond_id,
            first,
            second,
        );
    };

    let segment = Segment2D::new(position(layout, first), position(layout, second));
    let trim_start =
        double_bond_endpoint_trim(molecule, layout, bond_id, first, second, segment, side);
    let trim_end =
        double_bond_endpoint_trim(molecule, layout, bond_id, second, first, segment, side);

    DoubleBondAlignment::Offset {
        side,
        trim_start,
        trim_end,
    }
}

fn centered_double_bond_alignment(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    atom_labels: &[Option<AtomLabel>],
    bond_id: BondId,
    first: AtomId,
    second: AtomId,
) -> DoubleBondAlignment {
    let segment = Segment2D::new(position(layout, first), position(layout, second));
    let (left_start, right_start) = if atom_labels[first.index()].is_some() {
        (0.0, 0.0)
    } else {
        (
            centered_double_bond_endpoint_trim(
                molecule,
                layout,
                bond_id,
                first,
                second,
                segment,
                DoubleBondSide::Left,
            ),
            centered_double_bond_endpoint_trim(
                molecule,
                layout,
                bond_id,
                first,
                second,
                segment,
                DoubleBondSide::Right,
            ),
        )
    };
    let (left_end, right_end) = if atom_labels[second.index()].is_some() {
        (0.0, 0.0)
    } else {
        (
            centered_double_bond_endpoint_trim(
                molecule,
                layout,
                bond_id,
                second,
                first,
                segment,
                DoubleBondSide::Left,
            ),
            centered_double_bond_endpoint_trim(
                molecule,
                layout,
                bond_id,
                second,
                first,
                segment,
                DoubleBondSide::Right,
            ),
        )
    };
    DoubleBondAlignment::Centered {
        left_start,
        left_end,
        right_start,
        right_end,
    }
}

fn is_cumulene_double_bond(
    molecule: &Molecule,
    bond_id: BondId,
    first: AtomId,
    second: AtomId,
) -> bool {
    [first, second].into_iter().any(|endpoint| {
        molecule.neighbors(endpoint).any(|neighbor| {
            neighbor.bond_id() != bond_id && neighbor.bond().order().as_lit() == Some(2)
        })
    })
}

fn ring_double_bond_side(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    rings: &RingSet,
    bond_id: BondId,
    first: AtomId,
    second: AtomId,
) -> Option<DoubleBondSide> {
    if !rings.contains_bond(bond_id) {
        return None;
    }

    let mut best: Option<DoubleBondRingCandidate> = None;
    for ring in rings.iter() {
        let Some(edge_index) = ring.bonds().iter().position(|&id| id == bond_id) else {
            continue;
        };
        let vertices = ring
            .atoms()
            .iter()
            .map(|&atom| position(layout, atom))
            .collect::<Vec<_>>();
        let area = polygon::signed_area(&vertices);
        if !area.is_finite()
            || area.abs() <= GEOMETRY_EPSILON
            || polygon::self_intersects(&vertices, GEOMETRY_EPSILON)
        {
            continue;
        }
        let aligned_with_ring = ring.atoms()[edge_index] == first;
        debug_assert!(aligned_with_ring || ring.atoms()[edge_index] == second);
        let side = if (area > 0.0) == aligned_with_ring {
            DoubleBondSide::Left
        } else {
            DoubleBondSide::Right
        };
        let other_double_bonds = ring
            .bonds()
            .iter()
            .filter(|&&other| other != bond_id && molecule.bond(other).order().as_lit() == Some(2))
            .count();
        let candidate = DoubleBondRingCandidate {
            side,
            other_double_bonds,
            is_six_ring: ring.len() == 6,
            ring_size: ring.len(),
            abs_area: area.abs(),
            centroid: polygon::centroid(&vertices),
        };
        if best.as_ref().is_none_or(|current| {
            compare_double_bond_ring_candidate(&candidate, current) == Ordering::Less
        }) {
            best = Some(candidate);
        }
    }

    best.map(|candidate| candidate.side)
}

fn compare_double_bond_ring_candidate(
    first: &DoubleBondRingCandidate,
    second: &DoubleBondRingCandidate,
) -> Ordering {
    second
        .other_double_bonds
        .cmp(&first.other_double_bonds)
        .then_with(|| second.is_six_ring.cmp(&first.is_six_ring))
        .then_with(|| first.ring_size.cmp(&second.ring_size))
        .then_with(|| {
            if (first.abs_area - second.abs_area).abs() > GEOMETRY_EPSILON {
                first.abs_area.total_cmp(&second.abs_area)
            } else {
                Ordering::Equal
            }
        })
        .then_with(|| match (first.centroid, second.centroid) {
            (Some(a), Some(b)) => {
                if (a.x - b.x).abs() > GEOMETRY_EPSILON {
                    a.x.total_cmp(&b.x)
                } else if (a.y - b.y).abs() > GEOMETRY_EPSILON {
                    b.y.total_cmp(&a.y)
                } else {
                    Ordering::Equal
                }
            }
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => Ordering::Equal,
        })
}

fn acyclic_double_bond_side(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    bond_id: BondId,
    first: AtomId,
    second: AtomId,
) -> Option<DoubleBondSide> {
    let segment = Segment2D::new(position(layout, first), position(layout, second));
    let mut left_count = 0usize;
    let mut right_count = 0usize;

    for (endpoint, origin) in [(first, segment.start), (second, segment.end)] {
        for neighbor in molecule.neighbors(endpoint) {
            if neighbor.bond_id() == bond_id {
                continue;
            }
            let neighbor_point = position(layout, neighbor.atom_id());
            match point_side_of_bond(segment, origin, neighbor_point) {
                Some(DoubleBondSide::Left) => left_count += 1,
                Some(DoubleBondSide::Right) => right_count += 1,
                None => {}
            }
        }
    }

    match left_count.cmp(&right_count) {
        Ordering::Greater => Some(DoubleBondSide::Left),
        Ordering::Less => Some(DoubleBondSide::Right),
        Ordering::Equal if left_count > 0 => segment.unit_left_normal().map(|normal| {
            if normal.y > GEOMETRY_EPSILON || (normal.y.abs() <= GEOMETRY_EPSILON && normal.x > 0.0)
            {
                DoubleBondSide::Left
            } else {
                DoubleBondSide::Right
            }
        }),
        Ordering::Equal => None,
    }
}

fn point_side_of_bond(
    bond_segment: Segment2D,
    endpoint: Point2D,
    neighbor: Point2D,
) -> Option<DoubleBondSide> {
    let axis_length = bond_segment.length();
    let neighbor_length = (neighbor - endpoint).length();
    let scale = axis_length * neighbor_length;
    if !scale.is_finite() || scale <= GEOMETRY_EPSILON {
        return None;
    }
    let sin_angle = orientation_2d(bond_segment.start, bond_segment.end, neighbor) / scale;
    if sin_angle > AXIS_SIDE_TOLERANCE {
        Some(DoubleBondSide::Left)
    } else if sin_angle < -AXIS_SIDE_TOLERANCE {
        Some(DoubleBondSide::Right)
    } else {
        None
    }
}

fn double_bond_endpoint_trim(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    bond_id: BondId,
    endpoint: AtomId,
    other_endpoint: AtomId,
    bond_segment: Segment2D,
    side: DoubleBondSide,
) -> f64 {
    tightest_bond_side_angle(
        molecule,
        layout,
        bond_id,
        endpoint,
        other_endpoint,
        bond_segment,
        side,
    )
    .map_or(0.0, |theta| 1.0 / (theta / 2.0).tan())
}

fn centered_double_bond_endpoint_trim(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    bond_id: BondId,
    endpoint: AtomId,
    other_endpoint: AtomId,
    bond_segment: Segment2D,
    side: DoubleBondSide,
) -> f64 {
    tightest_bond_side_angle(
        molecule,
        layout,
        bond_id,
        endpoint,
        other_endpoint,
        bond_segment,
        side,
    )
    .map_or(0.0, |theta| {
        let cos = theta.cos();
        if cos.abs() <= GEOMETRY_EPSILON {
            0.0
        } else {
            cos / theta.sin()
        }
    })
}

fn tightest_bond_side_angle(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    bond_id: BondId,
    endpoint: AtomId,
    other_endpoint: AtomId,
    bond_segment: Segment2D,
    side: DoubleBondSide,
) -> Option<f64> {
    let origin = position(layout, endpoint);
    let along = position(layout, other_endpoint) - origin;
    let mut tightest_angle: Option<f64> = None;

    for neighbor in molecule.neighbors(endpoint) {
        if neighbor.bond_id() == bond_id {
            continue;
        }
        let neighbor_point = position(layout, neighbor.atom_id());
        if point_side_of_bond(bond_segment, origin, neighbor_point) != Some(side) {
            continue;
        }
        let Some(angle) = along.angle_between(neighbor_point - origin) else {
            continue;
        };
        tightest_angle = Some(match tightest_angle {
            Some(best) => best.min(angle),
            None => angle,
        });
    }

    tightest_angle
}

fn position(layout: &MoleculeLayout, atom: AtomId) -> Point2D {
    *layout
        .position(atom)
        .expect("frame agreement establishes every graph-IR atom position")
}

fn aromatic_contour(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    system: AromaticSystemView<'_>,
) -> Option<DashedContourItem> {
    let atoms = system.atom_ids().collect::<Vec<_>>();
    if atoms.len() < 3 {
        return None;
    }

    let mut member_indices = vec![None; molecule.atoms().count()];
    for (member_index, atom) in atoms.iter().copied().enumerate() {
        member_indices[atom.index()] = Some(member_index);
    }

    let mut edges = Vec::new();
    let mut adjacency = vec![Vec::new(); atoms.len()];
    for bond in system.bonds() {
        let [first, second] = bond.atom_ids();
        let first = member_indices[first.index()]?;
        let second = member_indices[second.index()]?;
        if first == second {
            return None;
        }
        edges.push((first, second));
        adjacency[first].push(second);
        adjacency[second].push(first);
    }

    if adjacency.iter().any(|neighbors| neighbors.len() < 2)
        || adjacency.iter().all(|neighbors| neighbors.len() != 2)
        || !is_connected(&adjacency)
    {
        return None;
    }

    let positions = atoms
        .iter()
        .map(|&atom| position(layout, atom))
        .collect::<Vec<_>>();
    if edges_cross(&edges, &positions) {
        return None;
    }
    for (site, neighbors) in adjacency.iter_mut().enumerate() {
        neighbors.sort_by(|&first, &second| {
            (positions[first] - positions[site])
                .angle()
                .total_cmp(&(positions[second] - positions[site]).angle())
        });
        if degenerate_rotation(site, neighbors, &positions) {
            return None;
        }
    }

    let faces = walk_faces(&adjacency)?;
    let outer = faces
        .into_iter()
        .map(|face| {
            let area = signed_area_indices(&face, &positions);
            (area, face)
        })
        .filter(|(area, _)| *area < -GEOMETRY_EPSILON)
        .min_by(|(first, _), (second, _)| first.total_cmp(second))?
        .1;
    let outer = simplify_boundary(outer, &positions)?;
    let boundary = outer
        .iter()
        .map(|&member| positions[member])
        .collect::<Vec<_>>();
    let points = polygon::offset_inward(
        &boundary,
        AROMATIC_CONTOUR_OFFSET,
        MAX_CONTOUR_MITER,
        GEOMETRY_EPSILON,
    )?;

    Some(DashedContourItem {
        points,
        closed: true,
        references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
            system.id(),
        ))],
    })
}

fn aromatic_annotation(
    molecule: &Molecule,
    layout: &MoleculeLayout,
    system: AromaticSystemView<'_>,
    contour: &[Point2D],
) -> Option<TextItem> {
    let charge = system.charge().as_lit().filter(|&charge| charge != 0);
    let unpaired_electrons = system
        .unpaired_electrons()
        .count
        .as_lit()
        .filter(|&count| count > 0);
    if charge.is_none() && unpaired_electrons.is_none() {
        return None;
    }

    let member_positions = system
        .atom_ids()
        .map(|atom| position(layout, atom))
        .collect::<Vec<_>>();
    let sum = member_positions
        .iter()
        .fold(Vector2D::zero(), |sum, &point| {
            sum + (point - Point2D::zero())
        });
    let centroid = Point2D::zero() + sum / member_positions.len() as f64;
    let position = annotation_candidates(centroid)
        .into_iter()
        .find(|&candidate| {
            polygon::contains_point(contour, candidate, GEOMETRY_EPSILON)
                && annotation_position_is_clear(candidate, molecule, layout, contour)
        })
        .unwrap_or_else(|| {
            let max = Bounds2D::from_points(contour.iter().copied())
                .expect("trusted aromatic contour has finite vertices")
                .max();
            max + Vector2D::new(
                AROMATIC_ANNOTATION_EXTERIOR_OFFSET,
                AROMATIC_ANNOTATION_EXTERIOR_OFFSET,
            )
        });

    let mut text = String::new();
    append_charge_and_unpaired(&mut text, charge, unpaired_electrons);
    Some(TextItem {
        position,
        text,
        references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
            system.id(),
        ))],
    })
}

fn append_charge_and_unpaired(
    output: &mut String,
    charge: Option<i64>,
    unpaired_electrons: Option<i64>,
) {
    if let Some(count) = unpaired_electrons {
        if count == 1 {
            output.push('•');
        } else if charge.is_some() {
            write!(output, "({count}•)").expect("writing to a String cannot fail");
        } else {
            write!(output, "{count}•").expect("writing to a String cannot fail");
        }
    }
    if let Some(charge) = charge {
        let magnitude = charge.unsigned_abs();
        if magnitude != 1 {
            write!(output, "{magnitude}").expect("writing to a String cannot fail");
        }
        output.push(if charge > 0 { '+' } else { '−' });
    }
}

fn annotation_candidates(centroid: Point2D) -> Vec<Point2D> {
    const OFFSETS: [(i8, i8); 17] = [
        (0, 0),
        (0, 1),
        (1, 0),
        (0, -1),
        (-1, 0),
        (1, 1),
        (1, -1),
        (-1, -1),
        (-1, 1),
        (0, 2),
        (2, 0),
        (0, -2),
        (-2, 0),
        (2, 2),
        (2, -2),
        (-2, -2),
        (-2, 2),
    ];
    OFFSETS
        .into_iter()
        .map(|(x, y)| {
            Point2D::new(
                centroid.x + f64::from(x) * AROMATIC_ANNOTATION_STEP,
                centroid.y + f64::from(y) * AROMATIC_ANNOTATION_STEP,
            )
        })
        .collect()
}

fn annotation_position_is_clear(
    candidate: Point2D,
    molecule: &Molecule,
    layout: &MoleculeLayout,
    contour: &[Point2D],
) -> bool {
    let clearance_squared = AROMATIC_ANNOTATION_CLEARANCE.powi(2);
    if molecule
        .atoms()
        .iter()
        .any(|atom| candidate.distance_squared(position(layout, atom.id())) < clearance_squared)
    {
        return false;
    }
    if molecule.bonds().iter().any(|bond| {
        let [first, second] = bond.atom_ids();
        Segment2D::new(position(layout, first), position(layout, second))
            .distance_squared_to_point(candidate)
            < clearance_squared
    }) {
        return false;
    }
    !(0..contour.len()).any(|index| {
        Segment2D::new(contour[index], contour[(index + 1) % contour.len()])
            .distance_squared_to_point(candidate)
            < clearance_squared
    })
}

fn is_connected(adjacency: &[Vec<usize>]) -> bool {
    let mut visited = vec![false; adjacency.len()];
    let mut pending = vec![0];
    visited[0] = true;
    while let Some(site) = pending.pop() {
        for &neighbor in &adjacency[site] {
            if !visited[neighbor] {
                visited[neighbor] = true;
                pending.push(neighbor);
            }
        }
    }
    visited.into_iter().all(|is_visited| is_visited)
}

fn degenerate_rotation(site: usize, neighbors: &[usize], positions: &[Point2D]) -> bool {
    neighbors.iter().enumerate().any(|(index, &first)| {
        let second = neighbors[(index + 1) % neighbors.len()];
        same_direction(positions[site], positions[first], positions[second])
    })
}

fn same_direction(origin: Point2D, first: Point2D, second: Point2D) -> bool {
    let first = first - origin;
    let second = second - origin;
    let first_length_squared = first.length_squared();
    let second_length_squared = second.length_squared();
    if first_length_squared <= GEOMETRY_EPSILON || second_length_squared <= GEOMETRY_EPSILON {
        return true;
    }
    first.cross(second).abs()
        <= GEOMETRY_EPSILON * first_length_squared.sqrt() * second_length_squared.sqrt()
        && first.dot(second) > 0.0
}

fn edges_cross(edges: &[(usize, usize)], positions: &[Point2D]) -> bool {
    edges.iter().enumerate().any(|(index, &(a, b))| {
        let first = Segment2D::new(positions[a], positions[b]);
        edges[index + 1..].iter().any(|&(c, d)| {
            a != c
                && a != d
                && b != c
                && b != d
                && first.intersects(Segment2D::new(positions[c], positions[d]), GEOMETRY_EPSILON)
        })
    })
}

fn walk_faces(adjacency: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
    let mut visited = adjacency
        .iter()
        .map(|neighbors| vec![false; neighbors.len()])
        .collect::<Vec<_>>();
    let directed_edge_count = adjacency.iter().map(Vec::len).sum::<usize>();
    let mut faces = Vec::new();

    for first in 0..adjacency.len() {
        for (second_position, &second) in adjacency[first].iter().enumerate() {
            if visited[first][second_position] {
                continue;
            }
            let start = (first, second);
            let mut edge = start;
            let mut face = Vec::new();
            loop {
                let outgoing = adjacency[edge.0]
                    .iter()
                    .position(|&neighbor| neighbor == edge.1)?;
                if visited[edge.0][outgoing] {
                    return None;
                }
                visited[edge.0][outgoing] = true;
                face.push(edge.0);
                let incoming = adjacency[edge.1]
                    .iter()
                    .position(|&neighbor| neighbor == edge.0)?;
                let next = adjacency[edge.1]
                    [(incoming + adjacency[edge.1].len() - 1) % adjacency[edge.1].len()];
                edge = (edge.1, next);
                if edge == start {
                    break;
                }
                if face.len() > directed_edge_count {
                    return None;
                }
            }
            let mut distinct = face.clone();
            distinct.sort_unstable();
            distinct.dedup();
            if face.len() < 3 || distinct.len() != face.len() {
                return None;
            }
            faces.push(face);
        }
    }
    Some(faces)
}

fn signed_area_indices(indices: &[usize], positions: &[Point2D]) -> f64 {
    let points = indices
        .iter()
        .map(|&index| positions[index])
        .collect::<Vec<_>>();
    polygon::signed_area(&points)
}

fn simplify_boundary(mut boundary: Vec<usize>, positions: &[Point2D]) -> Option<Vec<usize>> {
    loop {
        if boundary.len() < 3 {
            return None;
        }
        let removable = (0..boundary.len()).find(|&index| {
            let previous = positions[boundary[(index + boundary.len() - 1) % boundary.len()]];
            let current = positions[boundary[index]];
            let next = positions[boundary[(index + 1) % boundary.len()]];
            let incoming = current - previous;
            let outgoing = next - current;
            incoming.cross(outgoing).abs() <= GEOMETRY_EPSILON && incoming.dot(outgoing) > 0.0
        });
        let Some(index) = removable else {
            break;
        };
        boundary.remove(index);
    }

    if signed_area_indices(&boundary, positions) >= -GEOMETRY_EPSILON {
        return None;
    }
    let first = boundary
        .iter()
        .enumerate()
        .min_by_key(|(_, member)| **member)
        .map(|(index, _)| index)?;
    boundary.rotate_left(first);
    Some(boundary)
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_graph_ir::ir::{
        AromaticSystemForm, AromaticSystemId, AtomForm, AtomId, BondForm, BondId,
        ElectronCountsForm, FrameTransport, MoleculeEntries, StereoAtomForm, StereoAtomId,
        TryIntoIr,
    };
    use umol_graph_ir::mol_dsl;
    use umol_perm::Permutation;

    use super::*;
    use crate::ctfile::parser::parse_mol_to_table_ir;
    #[cfg(feature = "coordgen")]
    use crate::depict::{Depict, DepictConfig};
    #[cfg(feature = "coordgen")]
    use crate::layout::MoleculeLayoutAlgorithm;
    use crate::table_ir::{
        Atom as TableAtom, Bond as TableBond, BondOrder as TableBondOrder, BondOrientation,
        BondTaper, BondWedge, Molecule as TableMolecule,
    };

    fn layout(positions: &[[f64; 2]]) -> MoleculeLayout {
        MoleculeLayout::try_new(positions.iter().map(|&[x, y]| Point2D::new(x, y)).collect())
            .unwrap()
    }

    #[rstest]
    fn test_depict_literal_atom_and_bond_projection() {
        let molecule = mol_dsl!(r#"{:atoms ["C#i13#c+#h2#u2" "O#c-"] :bonds [[0 1 "2"]]}"#);
        let layout = layout(&[[0.0, 1.0], [2.0, -1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(
            depiction.items(),
            [
                DepictionItem::Bond(BondItem {
                    start: Point2D::new(0.0, 1.0),
                    end: Point2D::new(2.0, -1.0),
                    line_count: 2,
                    double_alignment: DoubleBondAlignment::default(),
                    references: vec![DepictionReference::Molecule(Entity::Bond(BondId(0)))],
                }),
                DepictionItem::Atom(AtomItem {
                    position: Point2D::new(0.0, 1.0),
                    label: AtomLabel {
                        element: "C".to_owned(),
                        isotope: Some("13".to_owned()),
                        hydrogen_count: 2,
                        charge_and_unpaired: Some("(2•)+".to_owned()),
                    },
                    alignment: LabelAlignment::Right,
                    references: vec![DepictionReference::Molecule(Entity::Atom(AtomId(0)))],
                }),
                DepictionItem::Atom(AtomItem {
                    position: Point2D::new(2.0, -1.0),
                    label: AtomLabel {
                        element: "O".to_owned(),
                        isotope: None,
                        hydrogen_count: 0,
                        charge_and_unpaired: Some("−".to_owned()),
                    },
                    alignment: LabelAlignment::Left,
                    references: vec![DepictionReference::Molecule(Entity::Atom(AtomId(1)))],
                }),
            ]
        );
        assert_eq!(
            depiction.bounds(),
            Bounds2D::new(Point2D::new(0.0, -1.0), Point2D::new(2.0, 1.0))
        );
    }

    #[rstest]
    #[case::heteroatom(
        r#"{:atoms ["N#h2"] :bonds []}"#,
        Some(AtomLabel {
            element: "N".to_owned(),
            isotope: None,
            hydrogen_count: 2,
            charge_and_unpaired: None,
        })
    )]
    #[case::isolated_methane(
        r#"{:atoms ["C#h4"] :bonds []}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 4,
            charge_and_unpaired: None,
        })
    )]
    #[case::isolated_bare_carbon(
        r#"{:atoms ["C#h0"] :bonds []}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: None,
        })
    )]
    #[case::isolated_charged_carbon(
        r#"{:atoms ["C#c+#h4"] :bonds []}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 4,
            charge_and_unpaired: Some("+".to_owned()),
        })
    )]
    #[case::skeleton_carbon(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#, None)]
    #[case::skeleton_carbon_with_implicit_hydrogens(
        r#"{:atoms ["C#h3" "C#h2" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        None
    )]
    #[case::isotopic_carbon(
        r#"{:atoms ["C#i13#h2" "C"] :bonds [[0 1 "1"]]}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: Some("13".to_owned()),
            hydrogen_count: 2,
            charge_and_unpaired: None,
        })
    )]
    #[case::charged_carbon(
        r#"{:atoms ["C#c+" "C"] :bonds [[0 1 "1"]]}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: Some("+".to_owned()),
        })
    )]
    #[case::radical_carbon(
        r#"{:atoms ["C#u2" "C"] :bonds [[0 1 "1"]]}"#,
        Some(AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: Some("2•".to_owned()),
        })
    )]
    #[case::multi_digit_fields(
        r#"{:atoms ["N#i15#c-12#h12#u2"] :bonds []}"#,
        Some(AtomLabel {
            element: "N".to_owned(),
            isotope: Some("15".to_owned()),
            hydrogen_count: 12,
            charge_and_unpaired: Some("(2•)12−".to_owned()),
        })
    )]
    #[case::independently_nonliteral_fields(
        r#"{:atoms ["N#i*#c*#h*#u*#s3"] :bonds []}"#,
        Some(AtomLabel {
            element: "N".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: None,
        })
    )]
    fn test_atom_label(#[case] input: &str, #[case] expected: Option<AtomLabel>) {
        let molecule = mol_dsl!(input);
        let positions = (0..molecule.atoms().count())
            .map(|index| [index as f64, 0.0])
            .collect::<Vec<_>>();
        let layout = layout(&positions);

        assert_eq!(atom_label(&molecule, &layout, AtomId(0)), expected);
    }

    #[rstest]
    #[case::terminal_allene(
        r#"{:atoms ["C#h2" "C" "C#h2"] :bonds [[0 1 "2"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, Some(("C", 0)), None]
    )]
    #[case::bent_allene(
        r#"{:atoms ["C#h2" "C" "C#h2"] :bonds [[0 1 "2"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [0.5, 0.8660254037844386]],
        &[None, Some(("C", 0)), None]
    )]
    #[case::internal_allene(
        r#"{:atoms ["C#h3" "C#h" "C" "C#h" "C#h3"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "2"] [3 4 "1"]]}"#,
        &[[-2.0, -0.5], [-1.0, 0.0], [0.0, 0.0], [1.0, 0.0], [2.0, 0.5]],
        &[None, None, Some(("C", 0)), None, None]
    )]
    #[case::butatriene(
        r#"{:atoms ["C#h2" "C" "C" "C#h2"] :bonds [[0 1 "2"] [1 2 "2"] [2 3 "2"]]}"#,
        &[[-1.5, 0.0], [-0.5, 0.0], [0.5, 0.0], [1.5, 0.0]],
        &[None, Some(("C", 0)), Some(("C", 0)), None]
    )]
    #[case::ketene(
        r#"{:atoms ["C#h2" "C" "O"] :bonds [[0 1 "2"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, Some(("C", 0)), Some(("O", 0))]
    )]
    #[case::isocyanate(
        r#"{:atoms ["C#h3" "N" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "2"]]}"#,
        &[[-1.5, -0.8], [-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, Some(("N", 0)), Some(("C", 0)), Some(("O", 0))]
    )]
    #[case::carbodiimide(
        r#"{:atoms ["C#h3" "N" "C" "N" "C#h3"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "2"] [3 4 "1"]]}"#,
        &[[-1.5, -0.8], [-1.0, 0.0], [0.0, 0.0], [1.0, 0.0], [1.5, 0.8]],
        &[None, Some(("N", 0)), Some(("C", 0)), Some(("N", 0)), None]
    )]
    #[case::carbon_dioxide(
        r#"{:atoms ["O" "C" "O"] :bonds [[0 1 "2"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[Some(("O", 0)), Some(("C", 0)), Some(("O", 0))]
    )]
    #[case::internal_alkyne(
        r#"{:atoms ["C#h3" "C" "C" "C#h3"] :bonds [[0 1 "1"] [1 2 "3"] [2 3 "1"]]}"#,
        &[[-1.5, 0.0], [-0.5, 0.0], [0.5, 0.0], [1.5, 0.0]],
        &[None, None, None, None]
    )]
    #[case::terminal_alkyne(
        r#"{:atoms ["C#h3" "C" "C#h"] :bonds [[0 1 "1"] [1 2 "3"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, None, None]
    )]
    #[case::collinear_single_bond_carbon_180(
        r#"{:atoms ["C#h3" "C#h2" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, Some(("C", 2)), None]
    )]
    #[case::collinear_single_bond_carbon_170(
        r#"{:atoms ["C#h3" "C#h2" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[1.0, 0.0], [0.0, 0.0], [170.0_f64.to_radians().cos(), 170.0_f64.to_radians().sin()]],
        &[None, Some(("C", 2)), None]
    )]
    #[case::bent_single_bond_carbon_169(
        r#"{:atoms ["C#h3" "C#h2" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[1.0, 0.0], [0.0, 0.0], [169.0_f64.to_radians().cos(), 169.0_f64.to_radians().sin()]],
        &[None, None, None]
    )]
    #[case::bent_single_bond_carbon_120(
        r#"{:atoms ["C#h3" "C#h2" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[1.0, 0.0], [0.0, 0.0], [-0.5, 0.8660254037844386]],
        &[None, None, None]
    )]
    #[case::collinear_unequal_single_double_carbon(
        r#"{:atoms ["C#h3" "C#h" "C#h2"] :bonds [[0 1 "1"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, None, None]
    )]
    #[case::collinear_nonliteral_bond_order_carbon(
        r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "*"] [1 2 "*"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        &[None, None, None]
    )]
    #[case::degree_three_carbon_with_collinear_pair(
        r#"{:atoms ["C#h3" "C#h" "C#h3" "C#h3"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "1"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
        &[None, None, None, None]
    )]
    fn test_atom_label_collinear_carbon(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected: &[Option<(&str, u64)>],
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let actual = molecule
            .atoms()
            .ids()
            .map(|id| {
                atom_label(&molecule, &layout, id)
                    .map(|label| (label.element, label.hydrogen_count))
            })
            .collect::<Vec<_>>();
        let expected = expected
            .iter()
            .map(|entry| entry.map(|(element, hydrogens)| (element.to_owned(), hydrogens)))
            .collect::<Vec<_>>();

        assert_eq!(actual, expected);
    }

    #[rstest]
    #[case::ethane(
        r#"{:atoms ["C#h3" "C#h3"] :bonds [[0 1 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 3, LabelAlignment::Right)), Some(("C", 3, LabelAlignment::Left))]
    )]
    #[case::ethene(
        r#"{:atoms ["C#h2" "C#h2"] :bonds [[0 1 "2"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 2, LabelAlignment::Right)), Some(("C", 2, LabelAlignment::Left))]
    )]
    #[case::ethyne(
        r#"{:atoms ["C#h" "C#h"] :bonds [[0 1 "3"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 1, LabelAlignment::Right)), Some(("C", 1, LabelAlignment::Left))]
    )]
    #[case::bare_dicarbon(
        r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 0, LabelAlignment::Right)), Some(("C", 0, LabelAlignment::Left))]
    )]
    #[case::methanol(
        r#"{:atoms ["C#h3" "O#h"] :bonds [[0 1 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 3, LabelAlignment::Right)), Some(("O", 1, LabelAlignment::Left))]
    )]
    #[case::formaldehyde(
        r#"{:atoms ["C#h2" "O"] :bonds [[0 1 "2"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 2, LabelAlignment::Right)), Some(("O", 0, LabelAlignment::Left))]
    )]
    #[case::hydrogen_cyanide(
        r#"{:atoms ["C#h" "N"] :bonds [[0 1 "3"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 1, LabelAlignment::Right)), Some(("N", 0, LabelAlignment::Left))]
    )]
    #[case::bare_carbon_oxygen(
        r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0]],
        &[Some(("C", 0, LabelAlignment::Right)), Some(("O", 0, LabelAlignment::Left))]
    )]
    #[case::ethane_and_ethanol(
        r#"{:atoms ["C#h3" "C#h3" "C#h3" "C#h2" "O#h"] :bonds [[0 1 "1"] [2 3 "1"] [3 4 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [3.866, 0.5], [4.732, 0.0]],
        &[
            Some(("C", 3, LabelAlignment::Right)),
            Some(("C", 3, LabelAlignment::Left)),
            None,
            None,
            Some(("O", 1, LabelAlignment::Left)),
        ]
    )]
    fn test_atom_label_two_atom_components(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected: &[Option<(&str, u64, LabelAlignment)>],
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let actual = molecule
            .atoms()
            .ids()
            .map(|id| {
                atom_label(&molecule, &layout, id).map(|label| {
                    let alignment = atom_label_alignment(&molecule, &layout, id, &label);
                    (label.element, label.hydrogen_count, alignment)
                })
            })
            .collect::<Vec<_>>();
        let expected = expected
            .iter()
            .map(|entry| {
                entry.map(|(element, hydrogens, alignment)| {
                    (element.to_owned(), hydrogens, alignment)
                })
            })
            .collect::<Vec<_>>();

        assert_eq!(actual, expected);
    }

    #[rstest]
    #[case::deg_0(0.0, LabelAlignment::Right)]
    #[case::deg_60(60.0, LabelAlignment::Right)]
    #[case::deg_85(85.0, LabelAlignment::Right)]
    #[case::deg_89(89.0, LabelAlignment::Left)]
    #[case::deg_90(90.0, LabelAlignment::Left)]
    #[case::deg_91(91.0, LabelAlignment::Left)]
    #[case::deg_120(120.0, LabelAlignment::Left)]
    #[case::deg_180(180.0, LabelAlignment::Left)]
    #[case::deg_240(240.0, LabelAlignment::Left)]
    #[case::deg_269(269.0, LabelAlignment::Left)]
    #[case::deg_270(270.0, LabelAlignment::Left)]
    #[case::deg_271(271.0, LabelAlignment::Left)]
    #[case::deg_275(275.0, LabelAlignment::Right)]
    #[case::deg_300(300.0, LabelAlignment::Right)]
    fn test_atom_label_alignment_degree_one(
        #[case] bond_angle_degrees: f64,
        #[case] expected: LabelAlignment,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["O#h" "C#h3"] :bonds [[0 1 "1"]]}"#);
        let radians = bond_angle_degrees.to_radians();
        let layout = layout(&[[0.0, 0.0], [radians.cos(), radians.sin()]]);
        let label = atom_label(&molecule, &layout, AtomId(0)).unwrap();

        assert_eq!(
            atom_label_alignment(&molecule, &layout, AtomId(0), &label),
            expected
        );
    }

    #[rstest]
    #[case::open_0("N#h", 0.0, 120.0, LabelAlignment::Left)]
    #[case::open_30("N#h", 30.0, 120.0, LabelAlignment::Left)]
    #[case::open_60("N#h", 60.0, 120.0, LabelAlignment::Left)]
    #[case::open_85("N#h", 85.0, 120.0, LabelAlignment::Left)]
    #[case::open_88("N#h", 88.0, 120.0, LabelAlignment::Above)]
    #[case::open_90("N#h", 90.0, 120.0, LabelAlignment::Above)]
    #[case::open_92("N#h", 92.0, 120.0, LabelAlignment::Above)]
    #[case::open_95("N#h", 95.0, 120.0, LabelAlignment::Right)]
    #[case::open_120("N#h", 120.0, 120.0, LabelAlignment::Right)]
    #[case::open_150("N#h", 150.0, 120.0, LabelAlignment::Right)]
    #[case::open_180("N#h", 180.0, 120.0, LabelAlignment::Right)]
    #[case::open_210("N#h", 210.0, 120.0, LabelAlignment::Right)]
    #[case::open_240("N#h", 240.0, 120.0, LabelAlignment::Right)]
    #[case::open_270("N#h", 270.0, 120.0, LabelAlignment::Below)]
    #[case::open_300("N#h", 300.0, 120.0, LabelAlignment::Left)]
    #[case::open_330("N#h", 330.0, 120.0, LabelAlignment::Left)]
    #[case::open_90_tight_ring_tilted("N#h", 92.0, 60.0, LabelAlignment::Above)]
    #[case::open_90_no_hydrogens("O", 90.0, 120.0, LabelAlignment::Left)]
    #[case::collinear_180("N#h", 90.0, 180.0, LabelAlignment::Left)]
    fn test_atom_label_alignment_degree_two(
        #[case] center_atom: &str,
        #[case] open_angle_degrees: f64,
        #[case] bond_span_degrees: f64,
        #[case] expected: LabelAlignment,
    ) {
        let input =
            format!(r#"{{:atoms ["{center_atom}" "C#h3" "C#h3"] :bonds [[0 1 "1"] [0 2 "1"]]}}"#);
        let molecule = mol_dsl!(&input);
        let opposite = open_angle_degrees + 180.0;
        let first = (opposite - bond_span_degrees / 2.0).to_radians();
        let second = (opposite + bond_span_degrees / 2.0).to_radians();
        let layout = layout(&[
            [0.0, 0.0],
            [first.cos(), first.sin()],
            [second.cos(), second.sin()],
        ]);
        let label = atom_label(&molecule, &layout, AtomId(0)).unwrap();

        assert_eq!(
            atom_label_alignment(&molecule, &layout, AtomId(0), &label),
            expected
        );
    }

    #[rstest]
    #[case::tshape_open_0(0.0, [90.0, 180.0, 270.0], LabelAlignment::Left)]
    #[case::tshape_open_60(60.0, [90.0, 180.0, 270.0], LabelAlignment::Left)]
    #[case::tshape_open_90(90.0, [90.0, 180.0, 270.0], LabelAlignment::Left)]
    #[case::tshape_open_120(120.0, [90.0, 180.0, 270.0], LabelAlignment::Right)]
    #[case::tshape_open_180(180.0, [90.0, 180.0, 270.0], LabelAlignment::Right)]
    #[case::tshape_open_240(240.0, [90.0, 180.0, 270.0], LabelAlignment::Right)]
    #[case::tshape_open_270(270.0, [90.0, 180.0, 270.0], LabelAlignment::Left)]
    #[case::tshape_open_300(300.0, [90.0, 180.0, 270.0], LabelAlignment::Left)]
    #[case::sym120_rot_0(0.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    #[case::sym120_rot_30(30.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    #[case::sym120_rot_60(60.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    #[case::sym120_rot_120(120.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    #[case::sym120_rot_180(180.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    #[case::sym120_rot_240(240.0, [0.0, 120.0, 240.0], LabelAlignment::Left)]
    fn test_atom_label_alignment_degree_three(
        #[case] base_degrees: f64,
        #[case] offsets: [f64; 3],
        #[case] expected: LabelAlignment,
    ) {
        let molecule = mol_dsl!(
            r#"{:atoms ["N#c+#h" "C#h3" "C#h3" "C#h3"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#
        );
        let mut positions = vec![[0.0, 0.0]];
        for offset in offsets {
            let angle = (base_degrees + offset).to_radians();
            positions.push([angle.cos(), angle.sin()]);
        }
        let layout = layout(&positions);
        let label = atom_label(&molecule, &layout, AtomId(0)).unwrap();

        assert_eq!(
            atom_label_alignment(&molecule, &layout, AtomId(0), &label),
            expected
        );
    }

    #[rstest]
    fn test_atom_label_alignment_degree_three_rounded_symmetric() {
        let molecule = mol_dsl!(
            r#"{:atoms ["N#c+#h" "C#h3" "C#h3" "C#h3"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]}"#
        );
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [-0.5, 0.866], [-0.5, -0.866]]);
        let label = atom_label(&molecule, &layout, AtomId(0)).unwrap();

        assert_eq!(
            atom_label_alignment(&molecule, &layout, AtomId(0), &label),
            LabelAlignment::Left
        );
    }

    #[rstest]
    #[case::water(r#"{:atoms ["O#h2"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_sulfide(r#"{:atoms ["S#h2"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_selenide(r#"{:atoms ["Se#h2"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_telluride(r#"{:atoms ["Te#h2"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_fluoride(r#"{:atoms ["F#h"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_chloride(r#"{:atoms ["Cl#h"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_bromide(r#"{:atoms ["Br#h"] :bonds []}"#, LabelAlignment::Right)]
    #[case::hydrogen_iodide(r#"{:atoms ["I#h"] :bonds []}"#, LabelAlignment::Right)]
    #[case::ammonia(r#"{:atoms ["N#h3"] :bonds []}"#, LabelAlignment::Left)]
    #[case::ammonium(r#"{:atoms ["N#c+#h4"] :bonds []}"#, LabelAlignment::Left)]
    #[case::methane(r#"{:atoms ["C#h4"] :bonds []}"#, LabelAlignment::Left)]
    #[case::isotopic_methane(r#"{:atoms ["C#i13#h4"] :bonds []}"#, LabelAlignment::Left)]
    #[case::hydroxide(r#"{:atoms ["O#c-#h"] :bonds []}"#, LabelAlignment::Left)]
    #[case::hydronium(r#"{:atoms ["O#c+#h3"] :bonds []}"#, LabelAlignment::Left)]
    #[case::isotopic_water(r#"{:atoms ["O#i18#h2"] :bonds []}"#, LabelAlignment::Left)]
    #[case::hydroxyl_radical(r#"{:atoms ["O#h#u1"] :bonds []}"#, LabelAlignment::Left)]
    #[case::oxygen_atom(r#"{:atoms ["O"] :bonds []}"#, LabelAlignment::Left)]
    #[case::phosphine(r#"{:atoms ["P#h3"] :bonds []}"#, LabelAlignment::Left)]
    fn test_atom_label_alignment_isolated(#[case] input: &str, #[case] expected: LabelAlignment) {
        let molecule = mol_dsl!(input);
        let layout = layout(&[[0.0, 0.0]]);
        let label = atom_label(&molecule, &layout, AtomId(0)).unwrap();

        assert_eq!(
            atom_label_alignment(&molecule, &layout, AtomId(0), &label),
            expected
        );
    }

    fn regular_polygon_positions(
        sides: usize,
        radius: f64,
        start_angle_degrees: f64,
    ) -> Vec<[f64; 2]> {
        (0..sides)
            .map(|index| {
                let angle =
                    (start_angle_degrees + 360.0 * index as f64 / sides as f64).to_radians();
                [radius * angle.cos(), radius * angle.sin()]
            })
            .collect()
    }

    fn double_bond_alignments(depiction: &Depiction) -> Vec<(BondId, DoubleBondAlignment)> {
        depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::Bond(bond) if bond.line_count == 2 => {
                    let bond_id = bond
                        .references
                        .iter()
                        .find_map(|reference| match reference {
                            DepictionReference::Molecule(Entity::Bond(id)) => Some(*id),
                            _ => None,
                        })?;
                    Some((bond_id, bond.double_alignment))
                }
                _ => None,
            })
            .collect()
    }

    fn assert_double_bond_alignment(actual: DoubleBondAlignment, expected: DoubleBondAlignment) {
        match (actual, expected) {
            (
                DoubleBondAlignment::Centered {
                    left_start: actual_left_start,
                    left_end: actual_left_end,
                    right_start: actual_right_start,
                    right_end: actual_right_end,
                },
                DoubleBondAlignment::Centered {
                    left_start: expected_left_start,
                    left_end: expected_left_end,
                    right_start: expected_right_start,
                    right_end: expected_right_end,
                },
            ) => {
                assert!((actual_left_start - expected_left_start).abs() < 1.0e-11);
                assert!((actual_left_end - expected_left_end).abs() < 1.0e-11);
                assert!((actual_right_start - expected_right_start).abs() < 1.0e-11);
                assert!((actual_right_end - expected_right_end).abs() < 1.0e-11);
            }
            (
                DoubleBondAlignment::Offset {
                    side: actual_side,
                    trim_start: actual_start,
                    trim_end: actual_end,
                },
                DoubleBondAlignment::Offset {
                    side: expected_side,
                    trim_start: expected_start,
                    trim_end: expected_end,
                },
            ) => {
                assert_eq!(actual_side, expected_side);
                assert!((actual_start - expected_start).abs() < 1.0e-11);
                assert!((actual_end - expected_end).abs() < 1.0e-11);
            }
            _ => panic!("alignment mismatch: actual {actual:?}, expected {expected:?}"),
        }
    }

    #[rstest]
    fn test_double_bond_alignment_cyclohexene() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#
        );
        let positions = regular_polygon_positions(6, 1.0, 0.0);
        let layout = layout(&positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let expected_trim = 1.0 / 60.0_f64.to_radians().tan();

        let alignments = double_bond_alignments(&depiction);
        assert_eq!(alignments.len(), 1);
        assert_eq!(alignments[0].0, BondId(0));
        assert_double_bond_alignment(
            alignments[0].1,
            DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start: expected_trim,
                trim_end: expected_trim,
            },
        );
    }

    #[rstest]
    fn test_double_bond_alignment_cyclopentadiene() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C"]
                :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 0 "1"]]}"#
        );
        let positions = regular_polygon_positions(5, 1.0, 0.0);
        let layout = layout(&positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let expected_trim = 1.0 / 54.0_f64.to_radians().tan();

        let alignments = double_bond_alignments(&depiction);
        assert_eq!(alignments.len(), 2);
        for &(_, alignment) in &alignments {
            assert_double_bond_alignment(
                alignment,
                DoubleBondAlignment::Offset {
                    side: DoubleBondSide::Left,
                    trim_start: expected_trim,
                    trim_end: expected_trim,
                },
            );
        }
    }

    #[rstest]
    fn test_double_bond_alignment_quinone() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "O" "O"]
                :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "1"] [4 5 "2"] [5 0 "1"] [0 6 "2"] [3 7 "2"]]}"#
        );
        let mut positions = regular_polygon_positions(6, 1.0, 0.0);
        positions.push([2.0, 0.0]);
        positions.push([-2.0, 0.0]);
        let layout = layout(&positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let expected_trim = 1.0 / 60.0_f64.to_radians().tan();

        let alignments = double_bond_alignments(&depiction);
        assert_eq!(alignments.len(), 4);
        assert_double_bond_alignment(
            alignments[0].1,
            DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start: expected_trim,
                trim_end: expected_trim,
            },
        );
        assert_double_bond_alignment(
            alignments[1].1,
            DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start: expected_trim,
                trim_end: expected_trim,
            },
        );
        let carbonyl_join = 120.0_f64.to_radians().cos() / 120.0_f64.to_radians().sin();
        assert_double_bond_alignment(
            alignments[2].1,
            DoubleBondAlignment::Centered {
                left_start: carbonyl_join,
                left_end: 0.0,
                right_start: carbonyl_join,
                right_end: 0.0,
            },
        );
        assert_double_bond_alignment(
            alignments[3].1,
            DoubleBondAlignment::Centered {
                left_start: carbonyl_join,
                left_end: 0.0,
                right_start: carbonyl_join,
                right_end: 0.0,
            },
        );
    }

    #[rstest]
    fn test_double_bond_alignment_exocyclic_methylene() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "C#h2"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]}"#
        );
        let mut positions = regular_polygon_positions(6, 1.0, 0.0);
        positions.push([2.0, 0.0]);
        let layout = layout(&positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let exocyclic_join = 120.0_f64.to_radians().cos() / 120.0_f64.to_radians().sin();

        let alignments = double_bond_alignments(&depiction);
        assert_eq!(alignments.len(), 1);
        assert_eq!(alignments[0].0, BondId(6));
        assert_double_bond_alignment(
            alignments[0].1,
            DoubleBondAlignment::Centered {
                left_start: exocyclic_join,
                left_end: 0.0,
                right_start: exocyclic_join,
                right_end: 0.0,
            },
        );
    }

    #[rstest]
    #[case::six_ring_beats_seven_ring(
        r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 0 "1"]]}"#,
        &[
            [0.0, 0.0], [0.0, 1.0], [-0.866, 1.5], [-1.732, 1.0], [-1.732, 0.0], [-0.866, -0.5],
            [0.9, 1.4], [1.8, 1.2], [2.2, 0.5], [1.8, -0.2], [0.9, -0.4],
        ],
        DoubleBondSide::Left
    )]
    #[case::other_double_bonds_beat_six_ring(
        r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "2"] [7 8 "1"] [8 0 "1"]]}"#,
        &[
            [0.0, 0.0], [0.0, 1.0], [-0.866, 1.5], [-1.732, 1.0], [-1.732, 0.0], [-0.866, -0.5],
            [0.95, 1.3], [1.5, 0.5], [0.95, -0.3],
        ],
        DoubleBondSide::Right
    )]
    #[case::five_ring_beats_seven_ring(
        r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [1 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]}"#,
        &[
            [0.0, 0.0], [0.0, 1.0], [-0.95, 1.3], [-1.5, 0.5], [-0.95, -0.3],
            [0.9, 1.4], [1.8, 1.2], [2.2, 0.5], [1.8, -0.2], [0.9, -0.4],
        ],
        DoubleBondSide::Left
    )]
    fn test_double_bond_alignment_fused_ring_ranking(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected_side: DoubleBondSide,
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let depiction = depict(&molecule, &layout).unwrap();

        let alignment = double_bond_alignments(&depiction)
            .into_iter()
            .find(|(id, _)| *id == BondId(0))
            .unwrap()
            .1;
        match alignment {
            DoubleBondAlignment::Offset {
                side,
                trim_start,
                trim_end,
            } => {
                assert_eq!(side, expected_side);
                assert!(trim_start > 0.0);
                assert!(trim_end > 0.0);
            }
            DoubleBondAlignment::Centered { .. } => {
                panic!("fused ring double bond must be offset")
            }
        }
    }

    #[rstest]
    #[case::allene(
        r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "2"] [1 2 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
        BondId(0),
        DoubleBondAlignment::default()
    )]
    #[case::butatriene_central(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "2"] [1 2 "2"] [2 3 "2"]]}"#,
        &[[-1.5, 0.0], [-0.5, 0.0], [0.5, 0.0], [1.5, 0.0]],
        BondId(1),
        DoubleBondAlignment::default()
    )]
    #[case::ketone(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-0.8660254037844386, -0.5], [0.0, 0.0], [0.8660254037844386, -0.5], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::Centered {
            left_start: 120.0_f64.to_radians().cos() / 120.0_f64.to_radians().sin(),
            left_end: 0.0,
            right_start: 120.0_f64.to_radians().cos() / 120.0_f64.to_radians().sin(),
            right_end: 0.0,
        }
    )]
    #[case::five_ring_ketone_135(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-1.0, -1.0], [0.0, 0.0], [1.0, -1.0], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::Centered {
            left_start: -1.0,
            left_end: 0.0,
            right_start: -1.0,
            right_end: 0.0,
        }
    )]
    #[case::cyclopropanone_150(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-0.5, -0.8660254037844386], [0.0, 0.0], [0.5, -0.8660254037844386], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::Centered {
            left_start: -3.0_f64.sqrt(),
            left_end: 0.0,
            right_start: -3.0_f64.sqrt(),
            right_end: 0.0,
        }
    )]
    #[case::acute_centered_60(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-0.8660254037844386, 0.5], [0.0, 0.0], [0.8660254037844386, 0.5], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::Centered {
            left_start: 1.0 / 3.0_f64.sqrt(),
            left_end: 0.0,
            right_start: 1.0 / 3.0_f64.sqrt(),
            right_end: 0.0,
        }
    )]
    #[case::right_angle_centered_90(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::default()
    )]
    #[case::labeled_ketone_carbon(
        r#"{:atoms ["C" "C#i13" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-0.8660254037844386, -0.5], [0.0, 0.0], [0.8660254037844386, -0.5], [0.0, 1.0]],
        BondId(2),
        DoubleBondAlignment::default()
    )]
    #[case::monosubstituted_terminal_alkene(
        r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#,
        &[[-0.5, 0.8660254037844386], [0.0, 0.0], [1.0, 0.0]],
        BondId(1),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0 / 60.0_f64.to_radians().tan(),
            trim_end: 0.0,
        }
    )]
    #[case::cis_disubstituted(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        &[[-0.5, 0.8660254037844386], [0.0, 0.0], [1.0, 0.0], [1.5, 0.8660254037844386]],
        BondId(1),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0 / 60.0_f64.to_radians().tan(),
            trim_end: 1.0 / 60.0_f64.to_radians().tan(),
        }
    )]
    #[case::trans_disubstituted(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        &[[-0.5, 0.8660254037844386], [0.0, 0.0], [1.0, 0.0], [1.5, -0.8660254037844386]],
        BondId(1),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0 / 60.0_f64.to_radians().tan(),
            trim_end: 0.0,
        }
    )]
    #[case::vertical_trans_disubstituted(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        &[[-0.8660254037844386, -0.5], [0.0, 0.0], [0.0, 1.0], [0.8660254037844386, 1.5]],
        BondId(1),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Right,
            trim_start: 0.0,
            trim_end: 1.0 / 60.0_f64.to_radians().tan(),
        }
    )]
    #[case::trisubstituted(
        r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [2 1 "1"] [1 3 "2"] [3 4 "1"]]}"#,
        &[
            [-0.5, 0.8660254037844386],
            [0.0, 0.0],
            [-0.5, -0.8660254037844386],
            [1.0, 0.0],
            [1.5, 0.8660254037844386],
        ],
        BondId(2),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0 / 60.0_f64.to_radians().tan(),
            trim_end: 1.0 / 60.0_f64.to_radians().tan(),
        }
    )]
    #[case::tetrasubstituted(
        r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [2 1 "1"] [1 3 "2"] [3 4 "1"] [3 5 "1"]]}"#,
        &[
            [-0.5, 0.8660254037844386],
            [0.0, 0.0],
            [-0.5, -0.8660254037844386],
            [1.0, 0.0],
            [1.5, 0.8660254037844386],
            [1.5, -0.8660254037844386],
        ],
        BondId(2),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0 / 60.0_f64.to_radians().tan(),
            trim_end: 1.0 / 60.0_f64.to_radians().tan(),
        }
    )]
    #[case::trans_only_endpoint_unshortened(
        r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [2 1 "1"] [1 3 "2"] [3 4 "1"]]}"#,
        &[
            [0.0, 1.0],
            [0.0, 0.0],
            [-0.5, 0.8660254037844386],
            [1.0, 0.0],
            [1.5, -0.8660254037844386],
        ],
        BondId(2),
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0,
            trim_end: 0.0,
        }
    )]
    fn test_double_bond_alignment_acyclic(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] target_bond: BondId,
        #[case] expected: DoubleBondAlignment,
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let depiction = depict(&molecule, &layout).unwrap();

        let alignment = double_bond_alignments(&depiction)
            .into_iter()
            .find(|(id, _)| *id == target_bond)
            .unwrap()
            .1;
        assert_double_bond_alignment(alignment, expected);
    }

    #[rstest]
    #[case::cyclohexene(
        r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#,
        &[
            [1.0, 0.0], [0.5, 0.8660254037844386], [-0.5, 0.8660254037844386],
            [-1.0, 0.0], [-0.5, -0.8660254037844386], [0.5, -0.8660254037844386],
        ],
        BondId(0)
    )]
    #[case::fused_six_seven(
        r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 0 "1"]]}"#,
        &[
            [0.0, 0.0], [0.0, 1.0], [-0.866, 1.5], [-1.732, 1.0], [-1.732, 0.0], [-0.866, -0.5],
            [0.9, 1.4], [1.8, 1.2], [2.2, 0.5], [1.8, -0.2], [0.9, -0.4],
        ],
        BondId(0)
    )]
    #[case::cis_alkene(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        &[[-0.5, 0.8660254037844386], [0.0, 0.0], [1.0, 0.0], [1.5, 0.8660254037844386]],
        BondId(1)
    )]
    #[case::trisubstituted(
        r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [2 1 "1"] [1 3 "2"] [3 4 "1"]]}"#,
        &[
            [-0.5, 0.8660254037844386],
            [0.0, 0.0],
            [-0.5, -0.8660254037844386],
            [1.0, 0.0],
            [1.5, 0.8660254037844386],
        ],
        BondId(2)
    )]
    #[case::asymmetric_ketone(
        r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [1 3 "2"]]}"#,
        &[[-0.866, -0.5], [0.0, 0.0], [0.707, -0.707], [0.0, 1.0]],
        BondId(2)
    )]
    fn test_double_bond_alignment_rigid_invariance(
        #[case] input: &str,
        #[case] base_positions: &[[f64; 2]],
        #[case] target_bond: BondId,
    ) {
        let molecule = mol_dsl!(input);
        let base_layout = layout(base_positions);
        let base_depiction = depict(&molecule, &base_layout).unwrap();
        let base_alignment = double_bond_alignments(&base_depiction)
            .into_iter()
            .find(|(id, _)| *id == target_bond)
            .unwrap()
            .1;

        for angle_degrees in [0.0_f64, 37.0, 90.0, 180.0, 243.0] {
            let radians = angle_degrees.to_radians();
            let (sin, cos) = radians.sin_cos();
            for reflected in [false, true] {
                let transformed = base_positions
                    .iter()
                    .map(|&[x, y]| {
                        let rx = if reflected { -x } else { x };
                        [rx * cos - y * sin + 3.0, rx * sin + y * cos - 2.0]
                    })
                    .collect::<Vec<_>>();
                let transformed_layout = layout(&transformed);
                let depiction = depict(&molecule, &transformed_layout).unwrap();
                let actual = double_bond_alignments(&depiction)
                    .into_iter()
                    .find(|(id, _)| *id == target_bond)
                    .unwrap()
                    .1;
                let expected = match base_alignment {
                    DoubleBondAlignment::Centered {
                        left_start,
                        left_end,
                        right_start,
                        right_end,
                    } => {
                        if reflected {
                            DoubleBondAlignment::Centered {
                                left_start: right_start,
                                left_end: right_end,
                                right_start: left_start,
                                right_end: left_end,
                            }
                        } else {
                            DoubleBondAlignment::Centered {
                                left_start,
                                left_end,
                                right_start,
                                right_end,
                            }
                        }
                    }
                    DoubleBondAlignment::Offset {
                        side,
                        trim_start,
                        trim_end,
                    } => DoubleBondAlignment::Offset {
                        side: if reflected {
                            match side {
                                DoubleBondSide::Left => DoubleBondSide::Right,
                                DoubleBondSide::Right => DoubleBondSide::Left,
                            }
                        } else {
                            side
                        },
                        trim_start,
                        trim_end,
                    },
                };
                assert_double_bond_alignment(actual, expected);
            }
        }
    }

    #[rstest]
    #[case::trans_horizontal(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[3 2 "1"] [2 1 "2"] [1 0 "1"]]}"#,
        &[[-0.5, 0.866], [0.0, 0.0], [1.0, 0.0], [1.5, -0.866]],
        BondId(1)
    )]
    #[case::trans_vertical(
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#,
        r#"{:atoms ["C" "C" "C" "C"] :bonds [[3 2 "1"] [2 1 "2"] [1 0 "1"]]}"#,
        &[[-0.866, -0.5], [0.0, 0.0], [0.0, 1.0], [0.866, 1.5]],
        BondId(1)
    )]
    #[case::tetrasubstituted(
        r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [2 1 "1"] [1 3 "2"] [3 4 "1"] [3 5 "1"]]}"#,
        r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[5 4 "1"] [3 4 "1"] [4 2 "2"] [2 1 "1"] [2 0 "1"]]}"#,
        &[[-0.5, 0.866], [0.0, 0.0], [-0.5, -0.866], [1.0, 0.0], [1.5, 0.866], [1.5, -0.866]],
        BondId(2)
    )]
    fn test_double_bond_alignment_balanced_acyclic_relabeling_invariance(
        #[case] forward_input: &str,
        #[case] reversed_input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] target_bond: BondId,
    ) {
        let forward = mol_dsl!(forward_input);
        let reversed = mol_dsl!(reversed_input);
        let reversed_positions = positions.iter().copied().rev().collect::<Vec<_>>();

        let forward_depiction = depict(&forward, &layout(positions)).unwrap();
        let reversed_depiction = depict(&reversed, &layout(&reversed_positions)).unwrap();

        let offset_vector_and_trims = |depiction: &Depiction| {
            depiction
                .items()
                .iter()
                .find_map(|item| match item {
                    DepictionItem::Bond(bond)
                        if bond.references
                            == [DepictionReference::Molecule(Entity::Bond(target_bond))] =>
                    {
                        let segment = Segment2D::new(bond.start, bond.end);
                        let left = segment.unit_left_normal().unwrap();
                        match bond.double_alignment {
                            DoubleBondAlignment::Offset {
                                side,
                                trim_start,
                                trim_end,
                            } => {
                                let normal = match side {
                                    DoubleBondSide::Left => left,
                                    DoubleBondSide::Right => -left,
                                };
                                Some((normal, trim_start, trim_end))
                            }
                            DoubleBondAlignment::Centered { .. } => None,
                        }
                    }
                    _ => None,
                })
                .unwrap()
        };

        let (forward_normal, forward_start, forward_end) =
            offset_vector_and_trims(&forward_depiction);
        let (reversed_normal, reversed_start, reversed_end) =
            offset_vector_and_trims(&reversed_depiction);

        assert!((forward_normal.x - reversed_normal.x).abs() < 1.0e-12);
        assert!((forward_normal.y - reversed_normal.y).abs() < 1.0e-12);
        assert!((forward_start - reversed_end).abs() < 1.0e-11);
        assert!((forward_end - reversed_start).abs() < 1.0e-11);
    }

    #[rstest]
    fn test_double_bond_alignment_naphthalene_relabeling_invariance() {
        let half_height = 0.5_f64;
        let dx = 3.0_f64.sqrt() / 2.0;
        let base_positions = [
            [0.0, -half_height],
            [0.0, half_height],
            [-dx, 1.0],
            [-2.0 * dx, half_height],
            [-2.0 * dx, -half_height],
            [-dx, -1.0],
            [dx, 1.0],
            [2.0 * dx, half_height],
            [2.0 * dx, -half_height],
            [dx, -1.0],
        ];
        let forward = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]
                        [1 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"]]}"#
        );
        let reversed_positions = base_positions.iter().copied().rev().collect::<Vec<_>>();
        let reversed = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
                :bonds [[8 9 "2"] [8 7 "1"] [7 6 "2"] [6 5 "1"] [5 4 "2"] [4 9 "1"]
                        [8 3 "1"] [3 2 "2"] [2 1 "1"] [1 0 "2"] [0 9 "1"]]}"#
        );

        let forward_depiction = depict(&forward, &layout(&base_positions)).unwrap();
        let reversed_depiction = depict(&reversed, &layout(&reversed_positions)).unwrap();

        let normal_of = |depiction: &Depiction, bond_id: BondId| {
            depiction
                .items()
                .iter()
                .find_map(|item| match item {
                    DepictionItem::Bond(bond)
                        if bond.references
                            == [DepictionReference::Molecule(Entity::Bond(bond_id))] =>
                    {
                        let segment = Segment2D::new(bond.start, bond.end);
                        let left = segment.unit_left_normal().unwrap();
                        match bond.double_alignment {
                            DoubleBondAlignment::Offset {
                                side: DoubleBondSide::Left,
                                ..
                            } => Some(left),
                            DoubleBondAlignment::Offset {
                                side: DoubleBondSide::Right,
                                ..
                            } => Some(-left),
                            DoubleBondAlignment::Centered { .. } => None,
                        }
                    }
                    _ => None,
                })
                .unwrap()
        };

        let forward_normal = normal_of(&forward_depiction, BondId(0));
        let reversed_normal = normal_of(&reversed_depiction, BondId(0));

        assert!((forward_normal.x - (-1.0)).abs() < 1.0e-12);
        assert!(forward_normal.y.abs() < 1.0e-12);
        assert!((forward_normal.x - reversed_normal.x).abs() < 1.0e-12);
        assert!((forward_normal.y - reversed_normal.y).abs() < 1.0e-12);
    }

    #[test]
    fn test_depict_projected_bond_order_changes_output() {
        let single = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let double = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "2"]]}"#);
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0]]);

        assert_eq!(bond_line_counts(&depict(&single, &layout).unwrap()), [1]);
        assert_eq!(bond_line_counts(&depict(&double, &layout).unwrap()), [2]);
    }

    #[rstest]
    #[case::coset_zero("Th0", WedgeKind::Solid, WedgeKind::Hashed)]
    #[case::coset_one("Th1", WedgeKind::Hashed, WedgeKind::Solid)]
    fn test_depict_tetrahedral_wedge(
        #[case] attributes: &str,
        #[case] first_kind: WedgeKind,
        #[case] second_kind: WedgeKind,
    ) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "F" "Cl" "Br" "I"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
                :stereo-atoms [{{:site 0 :ligands [1 2 3 4] :attrs "{attributes}"}}]}}"#
        ));
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();
        let wedges = depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::Wedge(wedge) => Some(wedge.clone()),
                _ => None,
            })
            .collect::<Vec<_>>();

        assert_eq!(
            wedges,
            [
                WedgeItem {
                    tip: Point2D::new(0.0, 0.0),
                    base: Point2D::new(1.0, 0.0),
                    continuation: None,
                    kind: first_kind,
                    references: vec![
                        DepictionReference::Molecule(Entity::Bond(BondId(0))),
                        DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                    ],
                },
                WedgeItem {
                    tip: Point2D::new(0.0, 0.0),
                    base: Point2D::new(0.0, 1.0),
                    continuation: None,
                    kind: second_kind,
                    references: vec![
                        DepictionReference::Molecule(Entity::Bond(BondId(1))),
                        DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                    ],
                },
            ]
        );
        assert_eq!(bond_line_counts(&depiction), [1, 1]);
    }

    #[rstest]
    #[case::coset_zero(0)]
    #[case::coset_one(1)]
    fn test_depict_tetrahedral_reframing(#[case] coset: u32) {
        let display_ligands = (1..=4)
            .map(|atom| StereoLigand::new(AtomId(atom), StereoLigandKind::Atom))
            .collect::<Vec<_>>();
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]);
        let baseline = Molecule::from_entries(MoleculeEntries {
            atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                .into_iter()
                .map(AtomForm::from_element)
                .collect(),
            bonds: (1..=4)
                .map(|atom| (AtomId(0), AtomId(atom), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                display_ligands.clone(),
                StereoAtomForm::new(StereoKind::Tetrahedral, coset),
            )],
            ..Default::default()
        });
        let expected = depict(&baseline, &layout).unwrap();

        for permutation_rank in 0..24 {
            let stored_ligands = Permutation::unrank(4, permutation_rank).act(&display_ligands);
            let action = Permutation::between(&display_ligands, &stored_ligands).unwrap();
            let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, coset)
                .reframe_by(&action)
                .unwrap();
            let reframed = Molecule::from_entries(MoleculeEntries {
                atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                    .into_iter()
                    .map(AtomForm::from_element)
                    .collect(),
                bonds: (1..=4)
                    .map(|atom| (AtomId(0), AtomId(atom), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(AtomId(0), stored_ligands, attributes)],
                ..Default::default()
            });

            assert_eq!(
                reframed
                    .stereo_atoms()
                    .iter()
                    .next()
                    .unwrap()
                    .coset_for(display_ligands.iter().copied()),
                Some(StereoCoset::Lit(coset)),
            );
            assert_eq!(
                depict(&reframed, &layout).unwrap().items(),
                expected.items()
            );
        }
    }

    #[rstest]
    #[case::coset_zero(0)]
    #[case::coset_one(1)]
    fn test_depict_tetrahedral_geometry(#[case] coset: u32) {
        let display_ligands = (1..=4)
            .map(|atom| StereoLigand::new(AtomId(atom), StereoLigandKind::Atom))
            .collect::<Vec<_>>();
        let base_positions = [
            Point2D::new(0.0, 0.0),
            Point2D::new(1.0, 0.0),
            Point2D::new(0.0, 1.0),
            Point2D::new(-1.0, 0.0),
            Point2D::new(0.0, -1.0),
        ];

        for permutation_rank in 0..24 {
            let stored_ligands = Permutation::unrank(4, permutation_rank).act(&display_ligands);
            let action = Permutation::between(&display_ligands, &stored_ligands).unwrap();
            let attributes = StereoAtomForm::new(StereoKind::Tetrahedral, coset)
                .reframe_by(&action)
                .unwrap();
            let molecule = Molecule::from_entries(MoleculeEntries {
                atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
                    .into_iter()
                    .map(AtomForm::from_element)
                    .collect(),
                bonds: (1..=4)
                    .map(|atom| (AtomId(0), AtomId(atom), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(AtomId(0), stored_ligands, attributes)],
                ..Default::default()
            });

            for quarter_turns in 0..4 {
                for reflected in [false, true] {
                    let positions = base_positions
                        .iter()
                        .copied()
                        .map(|point| {
                            let mut x = if reflected { -point.x } else { point.x };
                            let mut y = point.y;
                            for _ in 0..quarter_turns {
                                (x, y) = (-y, x);
                            }
                            Point2D::new(x * 3.0 + 4.0, y * 3.0 - 5.0)
                        })
                        .collect();
                    let layout = MoleculeLayout::try_new(positions).unwrap();
                    let depiction = depict(&molecule, &layout).unwrap();
                    let emitted_wedges = wedges(&depiction);
                    let [first_wedge, second_wedge] = emitted_wedges.as_slice() else {
                        panic!("cross tetrahedral fixture must emit two opposing wedges");
                    };
                    assert_ne!(first_wedge.kind, second_wedge.kind);
                    for wedge in [first_wedge, second_wedge] {
                        let wedged_atom = wedge
                            .references
                            .iter()
                            .find_map(|reference| match reference {
                                DepictionReference::Molecule(Entity::Bond(bond)) => molecule
                                    .bond(*bond)
                                    .atom_ids()
                                    .into_iter()
                                    .find(|&atom| atom != AtomId(0)),
                                _ => None,
                            })
                            .unwrap();
                        let points = (1..=4)
                            .map(|atom| {
                                let atom = AtomId(atom);
                                let point = *layout.position(atom).unwrap();
                                let z = if atom == wedged_atom {
                                    match wedge.kind {
                                        WedgeKind::Solid => 1.0,
                                        WedgeKind::Hashed => -1.0,
                                    }
                                } else {
                                    0.0
                                };
                                point.with_z(z)
                            })
                            .collect::<Vec<_>>();
                        let [first, second, third, fourth] = points.as_slice() else {
                            unreachable!("tetrahedral fixture has four ligands")
                        };
                        let volume = signed_volume(*first, *second, *third, *fourth);

                        assert!(volume.is_finite() && volume != 0.0);
                        assert_eq!(u32::from(volume >= 0.0), coset);
                    }
                }
            }
        }
    }

    #[rstest]
    #[case::implicit_hydrogen("[:h 0]")]
    #[case::lone_pair("[:lp 0]")]
    #[case::generic_virtual("[:virt 0]")]
    fn test_depict_tetrahedral_virtual_ligand(#[case] virtual_ligand: &str) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "F" "Cl" "Br"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]]
                :stereo-atoms [{{:site 0 :ligands [1 2 3 {virtual_ligand}] :attrs "Th0"}}]}}"#
        ));
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(
            wedges(&depiction),
            [WedgeItem {
                tip: Point2D::new(0.0, 0.0),
                base: Point2D::new(1.0, 0.0),
                continuation: None,
                kind: WedgeKind::Solid,
                references: vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(0))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
            }]
        );
        assert_eq!(bond_line_counts(&depiction), [1, 1]);
    }

    #[rstest]
    fn test_depict_tetrahedral_ring_site() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "N" "F" "Cl"]
                :bonds [[0 3 "1"] [0 1 "1"] [1 2 "1"] [2 0 "1"] [0 4 "1"]]
                :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#
        );
        let layout = layout(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [0.5, 0.866],
            [-1.0, 0.0],
            [0.0, -1.0],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();
        let emitted = wedges(&depiction);

        assert_eq!(emitted.len(), 2);
        assert_ne!(emitted[0].kind, emitted[1].kind);
        assert_eq!(
            emitted
                .iter()
                .map(|wedge| wedge.references.clone())
                .collect::<Vec<_>>(),
            [
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(0))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(4))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
            ]
        );
        assert_eq!(bond_line_counts(&depiction), [1, 1, 1]);
    }

    #[rstest]
    fn test_depict_adjacent_tetrahedral_sites_use_distinct_bonds() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "F" "Cl" "Br" "F" "Cl" "Br"]
                :bonds [[0 1 "1"]
                        [0 2 "1"] [0 3 "1"] [0 4 "1"]
                        [1 5 "1"] [1 6 "1"] [1 7 "1"]]
                :stereo-atoms [
                    {:site 0 :ligands [1 2 3 4] :attrs "Th0"}
                    {:site 1 :ligands [0 5 6 7] :attrs "Th0"}]}"#
        );
        let layout = layout(&[
            [-0.5, 0.0],
            [0.5, 0.0],
            [-1.5, 0.0],
            [-0.5, 1.0],
            [-0.5, -1.0],
            [1.5, 0.0],
            [0.5, 1.0],
            [0.5, -1.0],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();
        let wedge_references = wedges(&depiction)
            .into_iter()
            .map(|wedge| wedge.references)
            .collect::<Vec<_>>();

        assert_eq!(
            wedge_references,
            [
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(1))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(2))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(4))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(1))),
                ],
                vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(5))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(1))),
                ],
            ]
        );
        assert_eq!(bond_line_counts(&depiction), [1, 1, 1]);
    }

    fn wedged_bond_ids(depiction: &Depiction) -> Vec<BondId> {
        wedges(depiction)
            .into_iter()
            .filter_map(|wedge| {
                wedge
                    .references
                    .iter()
                    .find_map(|reference| match reference {
                        DepictionReference::Molecule(Entity::Bond(id)) => Some(*id),
                        _ => None,
                    })
            })
            .collect()
    }

    #[rstest]
    #[case::hashed("Th0", WedgeKind::Hashed)]
    #[case::solid("Th1", WedgeKind::Solid)]
    fn test_depict_acyclic_smaller_branch(#[case] attributes: &str, #[case] kind: WedgeKind) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C#h3" "C#h2" "C#h2" "C#h2" "C#h" "C#h2" "C#h3" "C#h2" "C#h2" "C#h3"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                        [4 7 "1"] [7 8 "1"] [8 9 "1"] [4 5 "1"] [5 6 "1"]]
                :stereo-atoms [{{:site 4 :ligands [3 5 7 [:h 4]] :attrs "{attributes}"}}]}}"#
        ));
        let layout = layout(&[
            [-3.464, 0.0],
            [-2.598, -0.5],
            [-1.732, 0.0],
            [-0.866, -0.5],
            [0.0, 0.0],
            [0.0, 1.0],
            [0.866, 1.5],
            [0.866, -0.5],
            [1.732, 0.0],
            [2.598, -0.5],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(
            wedges(&depiction),
            [WedgeItem {
                tip: Point2D::new(0.0, 0.0),
                base: Point2D::new(0.0, 1.0),
                continuation: Some(Point2D::new(0.866, 1.5)),
                kind,
                references: vec![
                    DepictionReference::Molecule(Entity::Bond(BondId(7))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(0))),
                ],
            }]
        );
        assert_eq!(
            depiction.items()[8],
            DepictionItem::Bond(BondItem {
                start: Point2D::new(0.0, 1.0),
                end: Point2D::new(0.866, 1.5),
                line_count: 1,
                double_alignment: DoubleBondAlignment::default(),
                references: vec![DepictionReference::Molecule(Entity::Bond(BondId(8)))],
            })
        );
    }

    #[rstest]
    #[case::reversed_bonds(
        r#"{:atoms ["F" "C#h2" "C#h" "C#h2" "O"]
            :bonds [[0 1 "1"] [2 3 "1"] [3 4 "1"] [1 2 "1"] [4 2 "1"]]
            :stereo-atoms [{:site 2 :ligands [3 4 1 [:h 2]] :attrs "Th0"}]}"#,
        &[[0.866, 1.5], [0.0, 1.0], [0.0, 0.0], [-0.5, -0.866], [0.5, -0.866]],
        Some(Point2D::new(0.866, 1.5))
    )]
    #[case::terminal_at_unrelated_bond(
        r#"{:atoms ["C#h" "C#h2" "O" "C#h3" "C#h3" "C#h2" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [4 5 "1"] [5 6 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [0.0, 1.0],
            [0.0, 1.0], [0.866, 1.5], [1.732, 1.0],
        ],
        None
    )]
    #[case::labeled_carbon(
        r#"{:atoms ["C#h" "C#h2" "O" "C#h2" "F"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [0.0, 1.0], [0.0, 2.0]],
        None
    )]
    #[case::branched(
        r#"{:atoms ["C#h" "C#h2" "O" "C" "O#h" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "1"] [3 5 "2"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [0.0, 1.0], [0.866, 1.5], [-0.866, 1.5]],
        None
    )]
    #[case::double_bond(
        r#"{:atoms ["C#h" "C#h2" "O" "C#h" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "2"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [0.0, 1.0], [0.866, 1.5]],
        None
    )]
    #[case::nonliteral_order(
        r#"{:atoms ["C#h" "C#h2" "O" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "*"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [0.0, 1.0], [0.866, 1.5]],
        None
    )]
    fn test_depict_wedge_continuation(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected: Option<Point2D>,
    ) {
        let molecule = mol_dsl!(input);
        let depiction = depict(&molecule, &layout(positions)).unwrap();

        assert_eq!(wedged_bond_ids(&depiction), [BondId(3)]);
        assert_eq!(wedges(&depiction)[0].continuation, expected);
    }

    #[rstest]
    #[case::acyclic_two_butanol(
        r#"{:atoms ["C#h3" "C#h" "O#h" "C#h2" "C#h3"]
            :bonds [[0 1 "1"] [1 3 "1"] [3 4 "1"] [1 2 "1"]]
            :stereo-atoms [{:site 1 :ligands [0 2 3 [:h 1]] :attrs "Th0"}]}"#,
        &[[-0.866, -0.5], [0.0, 0.0], [0.0, 1.0], [0.866, -0.5], [1.732, 0.0]],
        &[BondId(3)]
    )]
    #[case::simple_ring_chloro_methyl(
        r#"{:atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "Cl" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "1"] [1 7 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th0"}
                {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th0"}]}"#,
        &[
            [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866], [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866],
            [2.0, 0.0], [1.0, 1.732],
        ],
        &[BondId(6), BondId(7)]
    )]
    #[case::adjacent_dichlorobutane(
        r#"{:atoms ["C#h3" "C#h" "Cl" "C#h" "Cl" "C#h3"]
            :bonds [[0 1 "1"] [1 3 "1"] [3 5 "1"] [1 2 "1"] [3 4 "1"]]
            :stereo-atoms [
                {:site 1 :ligands [0 2 3 [:h 1]] :attrs "Th0"}
                {:site 3 :ligands [1 4 5 [:h 3]] :attrs "Th0"}]}"#,
        &[[-1.366, -0.5], [-0.5, 0.0], [-0.5, 1.0], [0.5, 0.0], [0.5, -1.0], [1.366, 0.5]],
        &[BondId(3), BondId(4)]
    )]
    #[case::pyranose(
        r#"{:atoms ["O" "C#h" "C#h" "C#h" "C#h" "C#h" "O#h" "O#h" "O#h" "O#h" "C#h2" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [2 7 "1"] [3 8 "1"] [4 9 "1"] [5 10 "1"] [10 11 "1"]]
            :stereo-atoms [
                {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th0"}
                {:site 2 :ligands [1 3 7 [:h 2]] :attrs "Th1"}
                {:site 3 :ligands [2 4 8 [:h 3]] :attrs "Th0"}
                {:site 4 :ligands [3 5 9 [:h 4]] :attrs "Th1"}
                {:site 5 :ligands [0 4 10 [:h 5]] :attrs "Th0"}]}"#,
        &[
            [0.5, 0.866], [1.0, 0.0], [0.5, -0.866], [-0.5, -0.866], [-1.0, 0.0], [-0.5, 0.866],
            [2.0, 0.0], [1.0, -1.732], [-1.0, -1.732], [-2.0, 0.0], [-1.0, 1.732], [-2.0, 1.732],
        ],
        &[BondId(6), BondId(7), BondId(8), BondId(9), BondId(10)]
    )]
    #[case::ascorbic_acid(
        r#"{:atoms ["C" "O" "C#h" "C" "C" "O" "O#h" "O#h" "C#h" "O#h" "C#h2" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "2"] [4 0 "1"]
                    [0 5 "2"] [3 6 "1"] [4 7 "1"] [2 8 "1"] [8 9 "1"] [8 10 "1"] [10 11 "1"]]
            :stereo-atoms [
                {:site 2 :ligands [1 3 8 [:h 2]] :attrs "Th0"}
                {:site 8 :ligands [2 9 10 [:h 8]] :attrs "Th1"}]}"#,
        &[
            [0.0, 1.0], [0.951, 0.309], [0.588, -0.809], [-0.588, -0.809], [-0.951, 0.309],
            [0.0, 2.0], [-1.176, -1.618], [-1.902, 0.618],
            [1.3, -1.5], [0.9, -2.4], [2.3, -1.5], [2.8, -2.3],
        ],
        &[BondId(1), BondId(9)]
    )]
    #[case::fused_junction_explicit_hydrogen(
        r#"{:atoms ["C" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "H"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [0 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 9 10] :attrs "Th0"}
                {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th0"}]}"#,
        &[
            [0.0, -0.5], [0.0, 0.5], [-0.866, 1.0], [-1.732, 0.5], [-1.732, -0.5], [-0.866, -1.0],
            [0.866, 1.0], [1.732, 0.5], [1.732, -0.5], [0.866, -1.0], [0.0, -1.4],
        ],
        &[BondId(1), BondId(11)]
    )]
    #[case::fused_junction_implicit_hydrogen(
        r#"{:atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 9 [:h 0]] :attrs "Th0"}
                {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th0"}]}"#,
        &[
            [0.0, -0.5], [0.0, 0.5], [-0.866, 1.0], [-1.732, 0.5], [-1.732, -0.5], [-0.866, -1.0],
            [0.866, 1.0], [1.732, 0.5], [1.732, -0.5], [0.866, -1.0],
        ],
        &[BondId(1), BondId(5)]
    )]
    #[case::norbornanol_bridgeheads(
        r#"{:atoms ["C#h" "C#h" "C#h2" "C#h" "C#h2" "C#h2" "C#h2" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th0"}
                {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[
            [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866],
            [0.0, 0.25], [-1.0, -1.732],
        ],
        &[BondId(6), BondId(7), BondId(8)]
    )]
    #[case::camphor_bridgeheads(
        r#"{:atoms ["C" "C" "C#h2" "C#h" "C#h2" "C#h2" "C" "O" "C#h3" "C#h3" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "2"] [0 8 "1"] [6 9 "1"] [6 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 8] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[
            [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866],
            [0.0, 0.25], [-1.0, -1.732], [-2.0, 0.0], [-0.4, 0.8], [0.4, 0.8],
        ],
        &[BondId(6), BondId(7)]
    )]
    #[case::camphor_flattened_bridgeheads(
        r#"{:atoms ["C" "C" "C#h2" "C#h" "C#h2" "C#h2" "C" "O" "C#h3" "C#h3" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "2"] [0 8 "1"] [6 9 "1"] [6 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 8] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[
            [0.0, 0.5], [-1.0, 0.43], [-1.0, -0.43], [0.0, -0.5], [1.0, -0.43], [1.0, 0.43],
            [0.2, 0.0], [-1.7, 1.1], [-0.08, 1.5], [0.7, 0.12], [0.7, -0.12],
        ],
        &[BondId(6), BondId(7)]
    )]
    #[case::reentrant_exocyclic(
        r#"{:atoms ["C#h" "C#h2" "O" "Cl"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [-0.866, 0.5], [0.866, 0.5], [0.0, 1.0]],
        &[BondId(0)]
    )]
    fn test_depict_tetrahedral_wedge_priority(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected_bonds: &[BondId],
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(wedged_bond_ids(&depiction), expected_bonds);
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::camphor(
        r#"{:atoms ["C" "C" "C#h2" "C#h" "C#h2" "C#h2" "C" "O" "C#h3" "C#h3" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "2"] [0 8 "1"] [6 9 "1"] [6 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 8] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[BondId(6), BondId(7)]
    )]
    #[case::norbornanol(
        r#"{:atoms ["C#h" "C#h" "C#h2" "C#h" "C#h2" "C#h2" "C#h2" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 [:h 0]] :attrs "Th0"}
                {:site 1 :ligands [0 2 7 [:h 1]] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[BondId(6), BondId(7), BondId(8)]
    )]
    fn test_depict_bridged_ring_coordgen(#[case] input: &str, #[case] expected_bonds: &[BondId]) {
        let molecule = mol_dsl!(input);
        let layout = molecule.layout().unwrap();
        let depiction = molecule.depict_layout(&layout).unwrap();

        assert_eq!(wedged_bond_ids(&depiction), expected_bonds);
        for wedge in wedges(&depiction) {
            assert_eq!(wedge.continuation, None);
        }
        let raised = raise_depicted_tetrahedral(&molecule, &layout, &depiction);
        assert_eq!(
            raised.stereo_atoms().count(),
            molecule.stereo_atoms().count()
        );
        for original in molecule.stereo_atoms().iter() {
            let raised_stereo = raised
                .stereo_atoms()
                .iter()
                .find(|stereo| stereo.site_id() == original.site_id())
                .unwrap();
            let frame = original
                .ligands()
                .map(|ligand| match ligand.kind() {
                    StereoLigandKind::Atom => {
                        StereoLigand::new(ligand.atom_id(), StereoLigandKind::Atom)
                    }
                    _ => StereoLigand::new(original.site_id(), StereoLigandKind::Virtual),
                })
                .collect::<Vec<_>>();
            let original_coset = original.attributes().configuration.as_lit().unwrap().coset;
            assert_eq!(
                raised_stereo.coset_for(frame),
                Some(StereoCoset::Lit(original_coset))
            );
        }
    }

    #[rstest]
    #[case::coset_zero("Th0")]
    #[case::coset_one("Th1")]
    fn test_depict_tetrahedral_stereo_neighbor_kind(#[case] center_attrs: &str) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "C#h" "C#h" "C#h" "C#h" "F" "Cl" "F" "Br" "Cl" "Br" "F" "I"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                        [1 5 "1"] [1 6 "1"]
                        [2 7 "1"] [2 8 "1"]
                        [3 9 "1"] [3 10 "1"]
                        [4 11 "1"] [4 12 "1"]]
                :stereo-atoms [
                    {{:site 0 :ligands [1 2 3 4] :attrs "{center_attrs}"}}
                    {{:site 1 :ligands [0 5 6 [:h 1]] :attrs "Th0"}}
                    {{:site 2 :ligands [0 7 8 [:h 2]] :attrs "Th0"}}
                    {{:site 3 :ligands [0 9 10 [:h 3]] :attrs "Th0"}}
                    {{:site 4 :ligands [0 11 12 [:h 4]] :attrs "Th0"}}]}}"#
        ));
        let layout = layout(&[
            [0.0, 0.0],
            [0.0, 1.0],
            [-0.866, -0.5],
            [0.866, -0.5],
            [285.0_f64.to_radians().cos(), 285.0_f64.to_radians().sin()],
            [-0.5, 1.8],
            [0.5, 1.8],
            [-1.7, -0.2],
            [-1.3, -1.3],
            [1.7, -0.2],
            [1.3, -1.3],
            [-0.2, -1.8],
            [0.8, -1.7],
        ]);
        let depiction = depict(&molecule, &layout).unwrap();
        let center_wedges = wedges(&depiction)
            .into_iter()
            .filter(|wedge| {
                wedge
                    .references
                    .contains(&DepictionReference::Molecule(Entity::StereoAtom(
                        StereoAtomId(0),
                    )))
            })
            .collect::<Vec<_>>();

        assert_eq!(center_wedges.len(), 1);
        assert_eq!(center_wedges[0].kind, WedgeKind::Solid);
    }

    #[rstest]
    #[case::angular_methyl_fused_ring(
        r#"{:atoms ["C" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [0 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 9 10] :attrs "Th0"}
                {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th0"}]}"#,
        &[
            [0.0, -0.5], [0.0, 0.5], [-0.866, 1.0], [-1.732, 0.5], [-1.732, -0.5], [-0.866, -1.0],
            [0.866, 1.0], [1.732, 0.5], [1.732, -0.5], [0.866, -1.0], [0.0, -1.4],
        ],
        StereoAtomId(0),
        &[BondId(11)]
    )]
    #[case::phosphonium_y_junction(
        r#"{:atoms ["P#c+" "C#h3" "C#h2" "C#h3" "C#h2" "C#h2" "C#h3" "O#h"]
            :bonds [[0 1 "1"] [0 2 "1"] [2 3 "1"] [0 4 "1"] [4 5 "1"] [5 6 "1"] [0 7 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 4 7] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0], [0.0, 1.0], [-0.866, -0.5], [-1.732, 0.0],
            [0.866, -0.5], [1.732, 0.0], [2.598, -0.5], [0.3, -0.95],
        ],
        StereoAtomId(0),
        &[BondId(6)]
    )]
    #[case::ring_vertex_explicit_hydrogen(
        r#"{:atoms ["C" "C#h2" "C#h2" "C#h2" "C#h2" "O" "H" "Cl"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "1"] [0 7 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 5 6 7] :attrs "Th0"}]}"#,
        &[
            [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866], [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866],
            [1.866, 0.5], [1.866, -0.5],
        ],
        StereoAtomId(0),
        &[BondId(6)]
    )]
    #[case::ring_vertex_complex_substituent(
        r#"{:atoms ["C" "C#h2" "C#h2" "C#h2" "C#h2" "O" "C#h3"
                    "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "1"] [0 7 "1"]
                    [7 8 "2"] [8 9 "1"] [9 10 "2"] [10 11 "1"] [11 12 "2"] [12 7 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 5 6 7] :attrs "Th0"}]}"#,
        &[
            [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866], [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866],
            [1.866, 0.5], [1.866, -0.5], [2.7, -0.1], [3.5, -0.6], [3.5, -1.5], [2.7, -2.0], [1.9, -1.5],
        ],
        StereoAtomId(0),
        &[BondId(6)]
    )]
    #[case::geminal_ring_two_simple_substituents(
        r#"{:atoms ["C" "C#h2" "C#h2" "C#h2" "C#h2" "O" "C#h3" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "1"] [0 7 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 5 6 7] :attrs "Th0"}]}"#,
        &[
            [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866], [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866],
            [1.866, 0.5], [1.866, -0.5],
        ],
        StereoAtomId(0),
        &[BondId(6), BondId(7)]
    )]
    #[case::spiro_five_and_six_rings(
        r#"{:atoms ["C" "O" "C#h2" "C#h2" "C#h2" "N#h" "C#h2" "C#h2" "C#h2" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [0 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 4 5 9] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0],
            [-0.588, 0.809], [-1.539, 0.5], [-1.539, -0.5], [-0.588, -0.809],
            [0.5, 0.866], [1.5, 0.866], [2.0, 0.0], [1.5, -0.866], [0.5, -0.866],
        ],
        StereoAtomId(0),
        &[BondId(0), BondId(4)]
    )]
    #[case::spiro_fused_and_unfused_rings(
        r#"{:atoms ["C" "O" "C#h" "C#h" "C#h2" "N#h" "C#h2" "C#h2" "C#h2" "C#h2"
                    "C#h2" "C#h2" "C#h2" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [0 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]
                    [2 10 "1"] [10 11 "1"] [11 12 "1"] [12 13 "1"] [13 3 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 4 5 9] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0],
            [-0.588, 0.809], [-1.539, 0.5], [-1.539, -0.5], [-0.588, -0.809],
            [0.5, 0.866], [1.5, 0.866], [2.0, 0.0], [1.5, -0.866], [0.5, -0.866],
            [-2.4, 1.0], [-3.2, 0.5], [-3.2, -0.5], [-2.4, -1.0],
        ],
        StereoAtomId(0),
        &[BondId(5), BondId(10)]
    )]
    #[case::spiro_adjacent_stereocenter(
        r#"{:atoms ["C" "O" "C#h2" "C#h2" "C#h" "N#h" "C#h2" "C#h2" "C#h2" "C#h2" "Cl"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [0 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"] [4 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 4 5 9] :attrs "Th0"}
                {:site 4 :ligands [0 3 10 [:h 4]] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0],
            [-0.588, 0.809], [-1.539, 0.5], [-1.539, -0.5], [-0.588, -0.809],
            [0.5, 0.866], [1.5, 0.866], [2.0, 0.0], [1.5, -0.866], [0.5, -0.866],
            [-0.6, -1.8],
        ],
        StereoAtomId(0),
        &[BondId(5), BondId(10)]
    )]
    #[case::spiro_both_rings_adjacent_stereocenters(
        r#"{:atoms ["C" "O" "C#h2" "C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "Cl" "F"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]
                    [0 4 "1"] [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 0 "1"]
                    [3 9 "1"] [4 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 3 4 8] :attrs "Th0"}
                {:site 3 :ligands [0 2 9 [:h 3]] :attrs "Th0"}
                {:site 4 :ligands [0 5 10 [:h 4]] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0],
            [-0.707, 0.707], [-1.414, 0.0], [-0.707, -0.707],
            [0.5, 0.866], [1.5, 0.866], [2.0, 0.0], [1.5, -0.866], [0.5, -0.866],
            [-0.7, -1.7], [0.5, 1.8],
        ],
        StereoAtomId(0),
        &[BondId(9)]
    )]
    fn test_depict_tetrahedral_four_ligand_modes(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] target_stereo: StereoAtomId,
        #[case] expected_bonds: &[BondId],
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let target_wedges = wedges(&depiction)
            .into_iter()
            .filter(|wedge| {
                wedge
                    .references
                    .contains(&DepictionReference::Molecule(Entity::StereoAtom(
                        target_stereo,
                    )))
            })
            .collect::<Vec<_>>();
        let actual_bonds = target_wedges
            .iter()
            .filter_map(|wedge| {
                wedge
                    .references
                    .iter()
                    .find_map(|reference| match reference {
                        DepictionReference::Molecule(Entity::Bond(id)) => Some(*id),
                        _ => None,
                    })
            })
            .collect::<Vec<_>>();

        assert_eq!(actual_bonds, expected_bonds);
        if target_wedges.len() == 2 {
            assert_ne!(target_wedges[0].kind, target_wedges[1].kind);
        }
    }

    #[rstest]
    fn test_depict_tetrahedral_pair_contention_fallback() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "F" "C" "Cl" "O" "S" "Se" "O" "S" "Te"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]
                        [1 5 "2"] [1 6 "2"] [1 7 "2"]
                        [3 8 "2"] [3 9 "2"] [3 10 "2"]]
                :stereo-atoms [
                    {:site 0 :ligands [1 2 3 4] :attrs "Th0"}
                    {:site 1 :ligands [0 5 6 7] :attrs "Th0"}
                    {:site 3 :ligands [0 8 9 10] :attrs "Th0"}]}"#
        );
        let layout = layout(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, -1.0],
            [2.0, 0.5],
            [2.0, -0.5],
            [1.5, 1.0],
            [-2.0, 0.5],
            [-2.0, -0.5],
            [-1.5, 1.0],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();
        let bonds_for = |target: StereoAtomId| {
            wedges(&depiction)
                .into_iter()
                .filter(|wedge| {
                    wedge
                        .references
                        .contains(&DepictionReference::Molecule(Entity::StereoAtom(target)))
                })
                .filter_map(|wedge| {
                    wedge
                        .references
                        .iter()
                        .find_map(|reference| match reference {
                            DepictionReference::Molecule(Entity::Bond(id)) => Some(*id),
                            _ => None,
                        })
                })
                .collect::<Vec<_>>()
        };

        assert_eq!(bonds_for(StereoAtomId(0)), [BondId(1)]);
        assert_eq!(bonds_for(StereoAtomId(1)), [BondId(0)]);
        assert_eq!(bonds_for(StereoAtomId(2)), [BondId(2)]);
    }

    fn raise_depicted_tetrahedral(
        molecule: &Molecule,
        layout: &MoleculeLayout,
        depiction: &Depiction,
    ) -> Molecule {
        let mut table = TableMolecule::empty();
        for atom in molecule.atoms().iter() {
            let mut entry = TableAtom::from_element(atom.element().as_lit().unwrap());
            entry.charge = atom.charge().as_lit().map(|c| c as i8);
            entry.implicit_hydrogens = atom.implicit_hydrogens().as_lit().map(|h| h as u8);
            table.atoms.push(entry);
        }
        table.positions = Some(
            molecule
                .atoms()
                .ids()
                .map(|id| position(layout, id).with_z(0.0))
                .collect(),
        );
        let mut bond_wedges: Vec<Option<(Point2D, WedgeKind)>> =
            vec![None; molecule.bonds().count()];
        for wedge in wedges(depiction) {
            let bond_id = wedge
                .references
                .iter()
                .find_map(|reference| match reference {
                    DepictionReference::Molecule(Entity::Bond(id)) => Some(*id),
                    _ => None,
                })
                .unwrap();
            bond_wedges[bond_id.index()] = Some((wedge.tip, wedge.kind));
        }
        for bond in molecule.bonds().iter() {
            let [first, second] = bond.atom_ids();
            let order = TableBondOrder::from_value(bond.order().as_lit().unwrap() as u8).unwrap();
            let mut entry = TableBond::new(first.index() as u32, second.index() as u32, order);
            if let Some((tip_pos, kind)) = bond_wedges[bond.id().index()] {
                let first_pos = position(layout, AtomId(entry.start_atom()));
                let taper = if first_pos.distance_squared(tip_pos) < 1.0e-12 {
                    BondTaper::Widening
                } else {
                    BondTaper::Narrowing
                };
                let orientation = match kind {
                    WedgeKind::Solid => BondOrientation::Up,
                    WedgeKind::Hashed => BondOrientation::Down,
                };
                entry.wedge = Some(BondWedge { orientation, taper });
            }
            table.bonds.push(entry);
        }
        (&table).try_into_ir(&()).unwrap()
    }

    #[rstest]
    #[case::cross_coset_zero(
        r#"{:atoms ["C" "F" "Cl" "Br" "I"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
    )]
    #[case::cross_coset_one(
        r#"{:atoms ["C" "F" "Cl" "Br" "I"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]}"#,
        &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
    )]
    #[case::geminal_ring(
        r#"{:atoms ["C" "C#h2" "C#h2" "C#h2" "C#h2" "O" "C#h3" "O#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "1"] [0 7 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 5 6 7] :attrs "Th0"}]}"#,
        &[
            [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866], [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866],
            [1.866, 0.5], [1.866, -0.5],
        ]
    )]
    #[case::spiro_bicycle(
        r#"{:atoms ["C" "O" "C#h2" "C#h2" "C#h2" "N#h" "C#h2" "C#h2" "C#h2" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                    [0 5 "1"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 4 5 9] :attrs "Th0"}]}"#,
        &[
            [0.0, 0.0],
            [-0.588, 0.809], [-1.539, 0.5], [-1.539, -0.5], [-0.588, -0.809],
            [0.5, 0.866], [1.5, 0.866], [2.0, 0.0], [1.5, -0.866], [0.5, -0.866],
        ]
    )]
    #[case::camphor(
        r#"{:atoms ["C" "C" "C#h2" "C#h" "C#h2" "C#h2" "C" "O" "C#h3" "C#h3" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "1"] [3 6 "1"] [1 7 "2"] [0 8 "1"] [6 9 "1"] [6 10 "1"]]
            :stereo-atoms [
                {:site 0 :ligands [1 5 6 8] :attrs "Th0"}
                {:site 3 :ligands [2 4 6 [:h 3]] :attrs "Th1"}]}"#,
        &[
            [-1.0, 0.0], [-0.5, -0.866], [0.5, -0.866], [1.0, 0.0], [0.5, 0.866], [-0.5, 0.866],
            [0.0, 0.25], [-1.0, -1.732], [-2.0, 0.0], [-0.4, 0.8], [0.4, 0.8],
        ]
    )]
    #[case::dichlorobutane(
        r#"{:atoms ["C#h3" "C#h" "Cl" "C#h" "Cl" "C#h3"]
            :bonds [[0 1 "1"] [1 3 "1"] [3 5 "1"] [1 2 "1"] [3 4 "1"]]
            :stereo-atoms [
                {:site 1 :ligands [0 2 3 [:h 1]] :attrs "Th0"}
                {:site 3 :ligands [1 4 5 [:h 3]] :attrs "Th1"}]}"#,
        &[[-1.366, -0.5], [-0.5, 0.0], [-0.5, 1.0], [0.5, 0.0], [0.5, -1.0], [1.366, 0.5]]
    )]
    fn test_depict_tetrahedral_table_ir_round_trip(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(positions);
        let depiction = depict(&molecule, &layout).unwrap();
        let raised = raise_depicted_tetrahedral(&molecule, &layout, &depiction);

        assert_eq!(
            raised.stereo_atoms().count(),
            molecule.stereo_atoms().count()
        );
        for original in molecule.stereo_atoms().iter() {
            let raised_stereo = raised
                .stereo_atoms()
                .iter()
                .find(|stereo| stereo.site_id() == original.site_id())
                .unwrap();
            let frame = original
                .ligands()
                .map(|ligand| match ligand.kind() {
                    StereoLigandKind::Atom => {
                        StereoLigand::new(ligand.atom_id(), StereoLigandKind::Atom)
                    }
                    _ => StereoLigand::new(original.site_id(), StereoLigandKind::Virtual),
                })
                .collect::<Vec<_>>();
            let original_coset = original.attributes().configuration.as_lit().unwrap().coset;
            assert_eq!(
                raised_stereo.coset_for(frame),
                Some(StereoCoset::Lit(original_coset))
            );
        }
    }

    #[rstest]
    fn test_depict_tetrahedral_wedge_relabeling_invariance() {
        let base_positions = [
            [0.0, -0.5],
            [0.0, 0.5],
            [-0.866, 1.0],
            [-1.732, 0.5],
            [-1.732, -0.5],
            [-0.866, -1.0],
            [0.866, 1.0],
            [1.732, 0.5],
            [1.732, -0.5],
            [0.866, -1.0],
        ];
        let forward = mol_dsl!(
            r#"{:atoms ["C#h" "C#h" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                        [1 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 0 "1"]]
                :stereo-atoms [
                    {:site 0 :ligands [1 5 9 [:h 0]] :attrs "Th0"}
                    {:site 1 :ligands [0 2 6 [:h 1]] :attrs "Th0"}]}"#
        );
        let reversed_positions = base_positions.iter().copied().rev().collect::<Vec<_>>();
        let reversed = mol_dsl!(
            r#"{:atoms ["C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h" "C#h"]
                :bonds [[0 9 "1"] [1 0 "1"] [2 1 "1"] [3 2 "1"] [8 3 "1"]
                        [4 9 "1"] [5 4 "1"] [6 5 "1"] [7 6 "1"] [8 7 "1"] [9 8 "1"]]
                :stereo-atoms [
                    {:site 8 :ligands [9 7 3 [:h 8]] :attrs "Th0"}
                    {:site 9 :ligands [8 4 0 [:h 9]] :attrs "Th0"}]}"#
        );

        let geometry_signature = |molecule: &Molecule, positions: &[[f64; 2]]| {
            let depiction = depict(molecule, &layout(positions)).unwrap();
            let mut segments = wedges(&depiction)
                .into_iter()
                .map(|wedge| {
                    (
                        (wedge.tip.x * 1000.0).round() as i64,
                        (wedge.tip.y * 1000.0).round() as i64,
                        (wedge.base.x * 1000.0).round() as i64,
                        (wedge.base.y * 1000.0).round() as i64,
                        wedge.kind,
                    )
                })
                .collect::<Vec<_>>();
            segments
                .sort_by_key(|&(tx, ty, bx, by, kind)| (tx, ty, bx, by, kind == WedgeKind::Hashed));
            segments
        };

        assert_eq!(
            geometry_signature(&forward, &base_positions),
            geometry_signature(&reversed, &reversed_positions),
        );
    }

    #[rstest]
    fn test_depict_omits_nonliteral_projection_states() {
        let molecule = mol_dsl!(r#"{:atoms ["*#i13#c+#h2" "N#i*#c*#h*"] :bonds [[0 1 "*"]]}"#);
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(
            depiction.items(),
            [DepictionItem::Atom(AtomItem {
                position: Point2D::new(1.0, 0.0),
                label: AtomLabel {
                    element: "N".to_owned(),
                    isotope: None,
                    hydrogen_count: 0,
                    charge_and_unpaired: None,
                },
                alignment: LabelAlignment::Left,
                references: vec![DepictionReference::Molecule(Entity::Atom(AtomId(1)))],
            })]
        );
    }

    #[rstest]
    fn test_depict_single_aromatic_system_contour() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3] :attrs "*"}]}"#
        );
        let layout = layout(&[[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        let contours = contours(&depiction);
        let [contour] = contours.as_slice() else {
            panic!("expected exactly one aromatic-system contour");
        };
        assert_points_close(
            &contour.points,
            &[
                Point2D::new(-0.82, -0.82),
                Point2D::new(-0.82, 0.82),
                Point2D::new(0.82, 0.82),
                Point2D::new(0.82, -0.82),
            ],
        );
        assert!(contour.closed);
        assert_eq!(
            contour.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))]
        );
    }

    #[rstest]
    fn test_depict_multiple_aromatic_system_contours() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]
                        [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 4 "1"]]
                :aromatic-systems [
                    {:atoms [0 1 2 3] :attrs "*"}
                    {:atoms [4 5 6 7] :attrs "*"}]}"#
        );
        let layout = layout(&[
            [-3.0, -1.0],
            [-1.0, -1.0],
            [-1.0, 1.0],
            [-3.0, 1.0],
            [1.0, -1.0],
            [3.0, -1.0],
            [3.0, 1.0],
            [1.0, 1.0],
        ]);

        let contours = contours(&depict(&molecule, &layout).unwrap());
        let [first, second] = contours.as_slice() else {
            panic!("expected one contour for each aromatic system");
        };

        assert_points_close(
            &first.points,
            &[
                Point2D::new(-2.82, -0.82),
                Point2D::new(-2.82, 0.82),
                Point2D::new(-1.18, 0.82),
                Point2D::new(-1.18, -0.82),
            ],
        );
        assert_points_close(
            &second.points,
            &[
                Point2D::new(1.18, -0.82),
                Point2D::new(1.18, 0.82),
                Point2D::new(2.82, 0.82),
                Point2D::new(2.82, -0.82),
            ],
        );
        assert_eq!([first.closed, second.closed], [true, true]);
        assert_eq!(
            first.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))]
        );
        assert_eq!(
            second.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(1),
            ))]
        );
    }

    #[rstest]
    fn test_depict_concave_aromatic_system_contour() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "*"}]}"#
        );
        let layout = layout(&[
            [-2.0, -1.0],
            [2.0, -1.0],
            [2.0, 1.0],
            [0.0, 0.0],
            [-2.0, 1.0],
        ]);

        let contours = contours(&depict(&molecule, &layout).unwrap());
        let [contour] = contours.as_slice() else {
            panic!("expected exactly one concave aromatic-system contour");
        };

        assert_points_close(
            &contour.points,
            &[
                Point2D::new(-1.82, -0.82),
                Point2D::new(-1.82, 0.7087538820250189),
                Point2D::new(0.0, -0.20124611797498107),
                Point2D::new(1.82, 0.7087538820250189),
                Point2D::new(1.82, -0.82),
            ],
        );
        assert!(contour.closed);
        assert_eq!(
            contour.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))]
        );
    }

    #[rstest]
    #[case::crossed([[-1.0, -1.0], [1.0, 1.0], [-1.0, 1.0], [1.0, -1.0]])]
    #[case::degenerate([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]])]
    fn test_depict_omits_untrustworthy_aromatic_contour(#[case] positions: [[f64; 2]; 4]) {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3] :attrs "*"}]}"#
        );

        let depiction = depict(&molecule, &layout(&positions)).unwrap();

        assert_eq!(contours(&depiction), []);
    }

    #[rstest]
    fn test_depict_omits_aromatic_system_without_degree_two_member() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]
                        [1 2 "1"] [1 3 "1"] [2 3 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3] :attrs "*"}]}"#
        );
        let layout = layout(&[[0.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [0.0, 0.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(contours(&depiction), []);
    }

    #[rstest]
    fn test_depict_omits_c60_conformance_cage_contour() {
        let source = include_str!("../../tests/mol_parsing/data/molecule/scifinder/99685-96-8.mol");
        let table = parse_mol_to_table_ir(source).unwrap();
        let positions = table
            .positions
            .as_ref()
            .expect("the C60 conformance molecule carries coordinates")
            .iter()
            .map(|point| Point2D::new(point.x, point.y))
            .collect();
        let layout = MoleculeLayout::try_new(positions).unwrap();
        let molecule: Molecule = (&table).try_into_ir(&()).unwrap();
        let mut editor = molecule.edit();
        editor.add_aromatic_system(
            &(0..60).map(AtomId).collect::<Vec<_>>(),
            AromaticSystemForm {
                electrons: ElectronCountsForm::Lit(vec![1; 60]),
                ..Default::default()
            },
        );
        let molecule = editor.finish().unwrap();

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(molecule.atoms().count(), 60);
        assert_eq!(
            molecule.aromatic_system(AromaticSystemId(0)).bond_count(),
            90
        );
        assert_eq!(contours(&depiction), []);
        assert_eq!(texts(&depiction), []);
    }

    #[rstest]
    #[case::neutral_closed_shell(None, None, "")]
    #[case::monocation(Some(1), None, "+")]
    #[case::monoanion(Some(-1), None, "−")]
    #[case::dication(Some(2), None, "2+")]
    #[case::dianion(Some(-2), None, "2−")]
    #[case::single_radical(None, Some(1), "•")]
    #[case::diradical(None, Some(2), "2•")]
    #[case::triradical(None, Some(3), "3•")]
    #[case::radical_cation(Some(1), Some(1), "•+")]
    #[case::radical_anion(Some(-1), Some(1), "•−")]
    #[case::radical_dication(Some(2), Some(1), "•2+")]
    #[case::radical_dianion(Some(-2), Some(1), "•2−")]
    #[case::diradical_cation(Some(1), Some(2), "(2•)+")]
    #[case::diradical_anion(Some(-1), Some(2), "(2•)−")]
    #[case::diradical_dication(Some(2), Some(2), "(2•)2+")]
    #[case::diradical_multi_anion(Some(-12), Some(2), "(2•)12−")]
    #[case::triradical_dianion(Some(-2), Some(3), "(3•)2−")]
    fn test_append_charge_and_unpaired(
        #[case] charge: Option<i64>,
        #[case] unpaired_electrons: Option<i64>,
        #[case] expected: &str,
    ) {
        let mut output = String::new();
        append_charge_and_unpaired(&mut output, charge, unpaired_electrons);

        assert_eq!(output, expected);
    }

    #[rstest]
    #[case::charge_and_radicals("*#c-#u2#s3", Some("(2•)−"))]
    #[case::radical_cation("*#c+#u1#s2", Some("•+"))]
    #[case::literal_charge_nonliteral_radicals("*#c2#u*#s3", Some("2+"))]
    #[case::nonliteral_charge_literal_radicals("*#c*#u2#s*", Some("2•"))]
    #[case::neutral_closed_shell("*#c0#u0#s1", None)]
    #[case::both_nonliteral("*#c*#u*#s*", None)]
    fn test_depict_aromatic_system_annotation_fields(
        #[case] attributes: &str,
        #[case] expected: Option<&str>,
    ) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]
                :aromatic-systems [{{:atoms [0 1 2 3] :attrs "{attributes}"}}]}}"#
        ));
        let layout = layout(&[[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();
        let expected = expected.map(|text| TextItem {
            position: Point2D::new(0.0, 0.0),
            text: text.to_owned(),
            references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))],
        });

        assert_eq!(texts(&depiction), expected.into_iter().collect::<Vec<_>>());
    }

    #[rstest]
    fn test_depict_moves_aromatic_annotation_off_internal_fusion_bond() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"]
                        [5 0 "1"] [2 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"]
                        [9 3 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "*#c+"}]}"#
        );
        let layout = layout(&[
            [-1.732, 0.5],
            [-0.866, 1.0],
            [0.0, 0.5],
            [0.0, -0.5],
            [-0.866, -1.0],
            [-1.732, -0.5],
            [0.866, 1.0],
            [1.732, 0.5],
            [1.732, -0.5],
            [0.866, -1.0],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();
        let contours = contours(&depiction);
        let [contour] = contours.as_slice() else {
            panic!("expected exactly one fused aromatic-system contour");
        };

        assert_points_close(
            &contour.points,
            &[
                Point2D::new(-1.552, 0.3960784758008787),
                Point2D::new(-0.866, 0.7921523788031881),
                Point2D::new(0.0, 0.2921523788031882),
                Point2D::new(0.866, 0.7921523788031881),
                Point2D::new(1.552, 0.3960784758008787),
                Point2D::new(1.552, -0.3960784758008787),
                Point2D::new(0.866, -0.7921523788031881),
                Point2D::new(0.0, -0.2921523788031882),
                Point2D::new(-0.866, -0.7921523788031881),
                Point2D::new(-1.552, -0.3960784758008787),
            ],
        );
        assert!(contour.closed);
        assert_eq!(
            contour.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))]
        );

        assert_eq!(
            texts(&depiction),
            [TextItem {
                position: Point2D::new(0.35, 0.0),
                text: "+".to_owned(),
                references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
                    AromaticSystemId(0),
                ))],
            }]
        );
    }

    #[rstest]
    fn test_depict_uses_exterior_aromatic_annotation_fallback() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]
                :aromatic-systems [{:atoms [0 1 2 3] :attrs "*#c-"}]}"#
        );
        let layout = layout(&[[-0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]]);

        let depiction = depict(&molecule, &layout).unwrap();
        let texts = texts(&depiction);
        let [annotation] = texts.as_slice() else {
            panic!("expected exactly one aromatic-system annotation");
        };

        assert_point_close(annotation.position, Point2D::new(0.37, 0.37));
        assert_eq!(annotation.text, "−");
        assert_eq!(
            annotation.references,
            [DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(0),
            ))]
        );
    }

    #[rstest]
    fn test_depict_local_aromatic_assertions_are_omitted() {
        let baseline = mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#);
        let asserted = mol_dsl!(r#"{:atoms ["C#a+" "C#a+"] :bonds [[0 1 "1#a"]]}"#);
        let layout = layout(&[[0.0, 0.0], [2.0, 0.0]]);

        assert_ne!(baseline, asserted);
        assert_eq!(
            depict(&baseline, &layout).unwrap().items,
            depict(&asserted, &layout).unwrap().items
        );
    }

    #[rstest]
    #[case::undetermined("Th*")]
    #[case::set("Th{0,1}")]
    #[case::term("Th?configuration")]
    #[case::unsupported("Sp0")]
    fn test_depict_stereo_atom_omission(#[case] attributes: &str) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "F" "Cl" "Br" "I"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
                :stereo-atoms [{{:site 0 :ligands [1 2 3 4] :attrs "{attributes}"}}]}}"#
        ));
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert!(depiction
            .items()
            .iter()
            .all(|item| !matches!(item, DepictionItem::Wedge(_))));
        assert_eq!(bond_line_counts(&depiction), [1, 1, 1, 1]);
    }

    #[rstest]
    #[case::hydrogen("h")]
    #[case::virtual_ligand("virt")]
    fn test_depict_cis_trans_stereo(#[case] kind: &str) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "C" "C" "C"]
                :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]
                :stereo-bonds [{{:site 1 :ligands [0 [:{kind} 1] 3 [:{kind} 2]] :attrs "Ct1"}}]}}"#
        ));
        let layout = layout(&[[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, -1.0]]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(bond_line_counts(&depiction), [1, 2, 1]);
    }

    #[rstest]
    #[case::lone_pairs(
        r#"{:atoms ["C"] :bonds []}"#,
        r#"{:atoms ["C#n1"] :bonds []}"#,
        vec![[0.0, 0.0]]
    )]
    #[case::dative(
        r#"{:atoms ["C" "N"] :bonds []}"#,
        r#"{:atoms ["C" "N"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs :single}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0]]
    )]
    #[case::multicenter(
        r#"{:atoms ["C" "C" "C"] :bonds []}"#,
        r#"{:atoms ["C" "C" "C"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "*"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [0.5, 1.0]]
    )]
    #[case::noncovalent(
        r#"{:atoms ["N" "H"] :bonds []}"#,
        r#"{:atoms ["N" "H"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0]]
    )]
    #[case::constraint(
        r#"{:atoms ["C" "C"] :bonds []}"#,
        r#"{:atoms ["C" "C"] :bonds [] :constraints [{:intramolecular [0 1]}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0]]
    )]
    fn test_depict_out_of_projection_difference_is_omitted(
        #[case] baseline: &str,
        #[case] changed: &str,
        #[case] positions: Vec<[f64; 2]>,
    ) {
        let baseline = mol_dsl!(baseline);
        let changed = mol_dsl!(changed);
        let layout = layout(&positions);

        assert_ne!(baseline, changed);
        assert_eq!(
            depict(&baseline, &layout).unwrap().items,
            depict(&changed, &layout).unwrap().items
        );
    }

    #[rstest]
    fn test_depict_tetrahedral_geometry_error() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "F" "Cl" "Br" "I"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
                :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#
        );
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]]);

        assert_eq!(
            depict(&molecule, &layout).err(),
            Some(MoleculeDepictionError::TetrahedralGeometry {
                stereo_atom: StereoAtomId(0),
            })
        );
    }

    #[rstest]
    #[case::prostereogenic_gem_dimethyl(
        r#"{:atoms ["C" "C#h3" "C#h3" "F" "Cl"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
    )]
    #[case::prostereogenic_collinear(
        r#"{:atoms ["C" "C#h3" "C#h3" "F" "Cl"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]]
    )]
    #[case::prostereogenic_symmetric_ring(
        r#"{:atoms ["C" "C" "C" "F" "Cl"]
            :bonds [[0 3 "1"] [0 1 "1"] [1 2 "1"] [2 0 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [0.5, 0.866], [-1.0, 0.0], [0.0, -1.0]]
    )]
    #[case::nonstereogenic_three_equal_ligands(
        r#"{:atoms ["C" "F" "F" "F" "Cl"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
    )]
    fn test_depict_omits_nonstereogenic_tetrahedral_sites(
        #[case] input: &str,
        #[case] positions: Vec<[f64; 2]>,
    ) {
        let molecule = mol_dsl!(input);
        let layout = layout(&positions);

        let depiction = depict(&molecule, &layout).unwrap();

        assert!(wedges(&depiction).is_empty());
        assert_eq!(bond_line_counts(&depiction).len(), molecule.bonds().count());
    }

    #[rstest]
    fn test_depict_retains_pseudoasymmetric_stereogenic_site() {
        // Meso 2,3,4-trichloropentane: C1 and C3 are enantiomorphic, so C2 is pseudoasymmetric
        // (Stereogenic) and must retain its display wedge alongside C1 and C3.
        let molecule = mol_dsl!(
            r#"{:atoms ["C#h3" "C#h1" "C#h1" "C#h1" "C#h3" "Cl" "Cl" "Cl"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                        [1 5 "1"] [2 6 "1"] [3 7 "1"]]
                :stereo-atoms [
                    {:site 1 :ligands [0 2 5 [:h 1]] :attrs "Th0"}
                    {:site 2 :ligands [1 3 6 [:h 2]] :attrs "Th0"}
                    {:site 3 :ligands [4 2 7 [:h 3]] :attrs "Th1"}]}"#
        );
        let layout = layout(&[
            [-2.0, 0.0],
            [-1.0, 0.5],
            [0.0, 0.0],
            [1.0, 0.5],
            [2.0, 0.0],
            [-1.0, 1.5],
            [0.0, -1.0],
            [1.0, 1.5],
        ]);

        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(wedges(&depiction).len(), 3);
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_depict_layout_equals_depict() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "C" "O#h1"]
                :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "1"]]
                :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct1"}]}"#
        );
        let layout = molecule.layout().unwrap();
        let supplied = molecule.depict_layout(&layout).unwrap();
        let generated = molecule.depict().unwrap();

        assert_eq!(supplied.items, generated.items);
        assert_eq!(supplied.render_svg(), generated.render_svg());
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_depict_layout_error() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "2"]]}"#);
        let layout = layout(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]);

        assert_eq!(
            molecule.depict_layout(&layout).err(),
            Some(MoleculeDepictionError::LayoutFrame(
                MoleculeLayoutError::FrameSizeMismatch {
                    molecule_atom_count: 2,
                    layout_atom_count: 3,
                }
            ))
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_molecule_depict() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "2"]]}"#);

        assert_eq!(
            molecule.depict().unwrap().render_svg(),
            molecule
                .depict_with(&DepictConfig::default())
                .unwrap()
                .render_svg()
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::coordgen(MoleculeLayoutAlgorithm::CoordGen)]
    fn test_molecule_depict_with(#[case] algorithm: MoleculeLayoutAlgorithm) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "2"]]}"#);
        let config = DepictConfig {
            layout_algorithm: algorithm,
        };
        let layout = molecule.layout_with(&config).unwrap();
        let expected = depict(&molecule, &layout).unwrap();

        assert_eq!(molecule.depict_with(&config).unwrap().items, expected.items);
    }

    fn bond_line_counts(depiction: &Depiction) -> Vec<u8> {
        depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::Bond(bond) => Some(bond.line_count),
                _ => None,
            })
            .collect()
    }

    fn wedges(depiction: &Depiction) -> Vec<WedgeItem> {
        depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::Wedge(wedge) => Some(wedge.clone()),
                _ => None,
            })
            .collect()
    }

    fn contours(depiction: &Depiction) -> Vec<DashedContourItem> {
        depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::DashedContour(contour) => Some(contour.clone()),
                _ => None,
            })
            .collect()
    }

    fn texts(depiction: &Depiction) -> Vec<TextItem> {
        depiction
            .items()
            .iter()
            .filter_map(|item| match item {
                DepictionItem::Text(text) => Some(text.clone()),
                _ => None,
            })
            .collect()
    }

    fn assert_points_close(actual: &[Point2D], expected: &[Point2D]) {
        assert_eq!(actual.len(), expected.len());
        for (&actual, &expected) in actual.iter().zip(expected) {
            assert!((actual.x - expected.x).abs() < 1.0e-12);
            assert!((actual.y - expected.y).abs() < 1.0e-12);
        }
    }

    fn assert_point_close(actual: Point2D, expected: Point2D) {
        assert!((actual.x - expected.x).abs() < 1.0e-12);
        assert!((actual.y - expected.y).abs() < 1.0e-12);
    }

    const TRANS_BUTENE: &str = r#"{:atoms ["C" "C" "C" "C"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]
        :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct1"}]}"#;
    const CIS_BUTENE: &str = r#"{:atoms ["C" "C" "C" "C"]
        :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]
        :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct0"}]}"#;

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::trans(TRANS_BUTENE)]
    #[case::cis(CIS_BUTENE)]
    fn test_verify_generated_layout(#[case] input: &str) {
        let molecule = mol_dsl!(input);
        let generated = molecule.layout().unwrap();

        assert_eq!(molecule.verify_layout(&generated), Ok(()));
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::trans_drawn_as_cis(
        TRANS_BUTENE,
        [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, 1.0]],
        CisTransConfiguration::E,
        CisTransConfiguration::Z
    )]
    #[case::cis_drawn_as_trans(
        CIS_BUTENE,
        [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, -1.0]],
        CisTransConfiguration::Z,
        CisTransConfiguration::E
    )]
    fn test_verify_cis_trans_mismatch(
        #[case] input: &str,
        #[case] positions: [[f64; 2]; 4],
        #[case] expected: CisTransConfiguration,
        #[case] found: CisTransConfiguration,
    ) {
        let molecule = mol_dsl!(input);

        assert_eq!(
            molecule.verify_layout(&layout(&positions)),
            Err(MoleculeDepictionError::CisTransMismatch {
                bond: BondId(1),
                expected,
                found,
            })
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::trans_matches(TRANS_BUTENE, [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, -1.0]])]
    #[case::cis_matches(CIS_BUTENE, [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, 1.0]])]
    fn test_verify_cis_trans_agreement(#[case] input: &str, #[case] positions: [[f64; 2]; 4]) {
        let molecule = mol_dsl!(input);

        assert_eq!(molecule.verify_layout(&layout(&positions)), Ok(()));
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::first_ligand_on_axis([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 1.0]], AtomId(0))]
    #[case::second_ligand_on_axis([[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]], AtomId(3))]
    #[case::zero_length_site_bond([[0.0, 1.0], [1.0, 0.0], [1.0, 0.0], [3.0, -1.0]], AtomId(0))]
    fn test_verify_cis_trans_degenerate(#[case] positions: [[f64; 2]; 4], #[case] ligand: AtomId) {
        let molecule = mol_dsl!(TRANS_BUTENE);

        assert_eq!(
            molecule.verify_layout(&layout(&positions)),
            Err(MoleculeDepictionError::CisTransDegenerate {
                bond: BondId(1),
                ligand,
            })
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_verify_layout_frame() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "2"]]}"#);

        assert_eq!(
            molecule.verify_layout(&layout(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])),
            Err(MoleculeDepictionError::LayoutFrame(
                MoleculeLayoutError::FrameSizeMismatch {
                    molecule_atom_count: 2,
                    layout_atom_count: 3,
                }
            ))
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_verify_tetrahedral_geometry() {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "F" "Cl" "Br" "I"]
                :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
                :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#
        );
        let collinear = layout(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]]);

        assert_eq!(
            molecule.verify_layout(&collinear),
            Err(MoleculeDepictionError::TetrahedralGeometry {
                stereo_atom: StereoAtomId(0),
            })
        );
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::prostereogenic_cis_trans(
        r#"{:atoms ["C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [2 4 "1"]]
            :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 4] :attrs "Ct0"}]}"#,
        vec![[0.0, 1.0], [1.0, 0.0], [2.0, 0.0], [3.0, -1.0], [3.0, 1.0]]
    )]
    #[case::prostereogenic_tetrahedral(
        r#"{:atoms ["C" "C#h3" "C#h3" "F" "Cl"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#,
        vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]]
    )]
    fn test_verify_ignores_nonstereogenic_stereo(
        #[case] input: &str,
        #[case] positions: Vec<[f64; 2]>,
    ) {
        let molecule = mol_dsl!(input);

        assert_eq!(molecule.verify_layout(&layout(&positions)), Ok(()));
    }
}
