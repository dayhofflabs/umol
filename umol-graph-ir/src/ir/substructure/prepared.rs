//! Prepared pattern and host carriers for repeated substructure matching.
//!
//! [`PreparedSubstructureHost`] snapshots a host [`Molecule`] alongside its core target bitsets,
//! element/bond/overlay summary masks, and transparent lazy caches for incidence graphs, relevant
//! rings, and proper host symmetry. [`PreparedSubstructurePattern`] snapshots a pattern
//! [`Molecule`], precompiles the query plan, deduplicates atom/bond predicate classes, and builds
//! proper pattern symmetry constraints when configured.

use std::cell::RefCell;
use std::collections::HashMap;
use std::ops::ControlFlow;
use std::sync::{Arc, OnceLock};

use umol_chem::element::MAX_ATOMIC_NUMBER;
use umol_graph_core::{
    AutomorphismAlgorithm, ConnectedComponentsAlgorithm, Correspondence, EdgeId, NodeId,
    PreparedSubgraphQuery, PreparedSubgraphTarget, RelevantCycleEnumerationAlgorithm,
    SubgraphIsomorphismPredicate, SubgraphIsomorphismScratch, TargetSymmetry,
};

use super::super::atom::{AtomForm, ElementForm};
use super::super::bond::BondForm;
use super::super::boolean::BooleanValue;
use super::super::components::ConnectedComponents;
use super::super::constraint::{Constraint, MoleculeConstraint};
use super::super::correspondence::MoleculeCorrespondence;
use super::super::electrons::ElectronCountsForm;
use super::super::entity::{DescriptionLevel, Entity, EntityKind};
use super::super::id::{AtomId, BondId};
use super::super::incidence::{
    Incidence, IncidenceEdge, IncidenceEdgeId, IncidenceGraph, IncidenceLevel, IncidenceNodeId,
};
use super::super::molecule::Molecule;
use super::super::num::NumForm;
use super::super::ring::{RingConfig, RingModel, RingSet, RingSetKind};
use super::super::symmetry::AutomorphismGenerators;
use super::super::traits::Lattice;
use super::{atom_fields_match, HostSymmetry, SubstructureMatchAlgorithm, SubstructureMatchConfig};

const OVERLAY_DATIVE: u8 = 1 << 0;
const OVERLAY_AROMATIC: u8 = 1 << 1;
const OVERLAY_MULTICENTER: u8 = 1 << 2;
const OVERLAY_NONCOVALENT: u8 = 1 << 3;
const OVERLAY_STEREO_ATOM: u8 = 1 << 4;
const OVERLAY_STEREO_BOND: u8 = 1 << 5;

/// Bitmask covering atomic numbers `1..=MAX_ATOMIC_NUMBER`.
const ALL_ELEMENT_BITS: u128 = ((1u128 << (MAX_ATOMIC_NUMBER as u32 + 1)) - 1) ^ 1u128;

/// Maximum literal bond order accelerated by compact 8-bit order masks (`0..=7`).
const MAX_FAST_BOND_ORDER: i64 = 7;

struct SubstructureScratch {
    subiso: SubgraphIsomorphismScratch,
    atoms: Vec<AtomId>,
}

impl SubstructureScratch {
    fn new() -> Self {
        Self {
            subiso: SubgraphIsomorphismScratch::new(),
            atoms: Vec::new(),
        }
    }
}

thread_local! {
    static SUBSTRUCTURE_SCRATCH: RefCell<SubstructureScratch> =
        RefCell::new(SubstructureScratch::new());
}

fn with_substructure_scratch<R>(f: impl FnOnce(&mut SubstructureScratch) -> R) -> R {
    SUBSTRUCTURE_SCRATCH.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            f(&mut guard)
        } else {
            let mut fallback = SubstructureScratch::new();
            f(&mut fallback)
        }
    })
}

#[inline]
fn bit_rank_u128(mask: u128, bit: u8) -> Option<usize> {
    let bit_mask = 1u128 << bit;
    if (mask & bit_mask) == 0 {
        return None;
    }
    Some((mask & (bit_mask - 1)).count_ones() as usize)
}

#[inline]
fn bit_rank_u8(mask: u8, bit: u8) -> Option<usize> {
    let bit_mask = 1u8 << bit;
    if (mask & bit_mask) == 0 {
        return None;
    }
    Some((mask & (bit_mask - 1)).count_ones() as usize)
}

#[inline]
fn range_mask_u64(start: usize, end: usize) -> u64 {
    let len = end.saturating_sub(start);
    if len == 0 || start >= 64 {
        return 0;
    }
    let clamped = len.min(64 - start);
    let bits = if clamped == 64 {
        u64::MAX
    } else {
        (1u64 << clamped) - 1
    };
    bits << start
}

#[inline]
fn range_mask_u128(start: usize, end: usize) -> u128 {
    let len = end.saturating_sub(start);
    if len == 0 || start >= 128 {
        return 0;
    }
    let clamped = len.min(128 - start);
    let bits = if clamped == 128 {
        u128::MAX
    } else {
        (1u128 << clamped) - 1
    };
    bits << start
}

#[inline]
fn range_mask_word(start: usize, end: usize, word_idx: usize) -> u64 {
    let word_start = word_idx * 64;
    let word_end = word_start + 64;
    let lo = start.max(word_start);
    let hi = end.min(word_end);
    if lo >= hi {
        return 0;
    }
    range_mask_u64(lo - word_start, hi - word_start)
}

fn overlay_summary(molecule: &Molecule) -> (u8, [u32; 6]) {
    let counts = [
        molecule.dative_bonds().count() as u32,
        molecule.aromatic_systems().count() as u32,
        molecule.multicenter_bonds().count() as u32,
        molecule.noncovalent_bonds().count() as u32,
        molecule.stereo_atoms().count() as u32,
        molecule.stereo_bonds().count() as u32,
    ];
    let mut present = 0u8;
    if counts[0] > 0 {
        present |= OVERLAY_DATIVE;
    }
    if counts[1] > 0 {
        present |= OVERLAY_AROMATIC;
    }
    if counts[2] > 0 {
        present |= OVERLAY_MULTICENTER;
    }
    if counts[3] > 0 {
        present |= OVERLAY_NONCOVALENT;
    }
    if counts[4] > 0 {
        present |= OVERLAY_STEREO_ATOM;
    }
    if counts[5] > 0 {
        present |= OVERLAY_STEREO_BOND;
    }
    (present, counts)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum IncidenceElectron {
    NotApplicable,
    Undetermined,
    Lit(i64),
    Malformed,
}

fn precompute_incidence_electrons(
    molecule: &Molecule,
    incidence: &IncidenceGraph,
) -> Vec<IncidenceElectron> {
    incidence
        .incidences()
        .map(|(edge, role)| {
            if !matches!(role, Incidence::AromaticAtom | Incidence::MulticenterAtom) {
                return IncidenceElectron::NotApplicable;
            }
            let (owner, atom) = incidence
                .incidence_endpoints(edge)
                .expect("overlay incidence connects an overlay to an atom");
            match owner {
                Entity::AromaticSystem(id) => {
                    let system = molecule.aromatic_system(id);
                    match system.electrons() {
                        ElectronCountsForm::Undetermined => IncidenceElectron::Undetermined,
                        ElectronCountsForm::Lit(counts)
                            if counts.len() == system.atom_ids().len() =>
                        {
                            system
                                .atom_ids()
                                .position(|member| member == atom)
                                .map_or(IncidenceElectron::Malformed, |position| {
                                    IncidenceElectron::Lit(counts[position])
                                })
                        }
                        ElectronCountsForm::Lit(_) => IncidenceElectron::Malformed,
                    }
                }
                Entity::MulticenterBond(id) => {
                    let bond = molecule.multicenter_bond(id);
                    match bond.electrons() {
                        ElectronCountsForm::Undetermined => IncidenceElectron::Undetermined,
                        ElectronCountsForm::Lit(counts)
                            if counts.len() == bond.atom_ids().len() =>
                        {
                            bond.atom_ids()
                                .position(|member| member == atom)
                                .map_or(IncidenceElectron::Malformed, |position| {
                                    IncidenceElectron::Lit(counts[position])
                                })
                        }
                        ElectronCountsForm::Lit(_) => IncidenceElectron::Malformed,
                    }
                }
                _ => {
                    unreachable!(
                        "electron contributions belong to aromatic or multicenter entities"
                    )
                }
            }
        })
        .collect()
}

#[inline]
fn incidence_electrons_match(pattern: IncidenceElectron, host: IncidenceElectron) -> bool {
    match (pattern, host) {
        (IncidenceElectron::NotApplicable, IncidenceElectron::NotApplicable) => true,
        (
            IncidenceElectron::Undetermined,
            IncidenceElectron::Undetermined | IncidenceElectron::Lit(_),
        ) => true,
        (IncidenceElectron::Lit(p), IncidenceElectron::Lit(h)) => p == h,
        _ => false,
    }
}

#[derive(Clone, Debug)]
enum HostElementBitsets {
    U64 {
        by_element: Vec<u64>,
        non_lit: u64,
    },
    U128 {
        by_element: Vec<u128>,
        non_lit: u128,
    },
    Wide {
        words: usize,
        by_element: Vec<u64>,
        non_lit: Vec<u64>,
    },
}

#[derive(Clone, Debug)]
enum HostBondOrderBitsets {
    None,
    U64 { order_count: usize, adj: Vec<u64> },
    U128 { order_count: usize, adj: Vec<u128> },
}

#[derive(Debug)]
struct PreparedIncidenceHost {
    incidence: IncidenceGraph,
    target: PreparedSubgraphTarget,
    /// Electron contributions indexed by `incidence.overlay_incidence_index(edge)`.
    incidence_electrons: Vec<IncidenceElectron>,
}

impl PreparedIncidenceHost {
    fn new(molecule: &Molecule) -> Self {
        let incidence = molecule.incidence_graph(IncidenceLevel::Constitution);
        let target = PreparedSubgraphTarget::new(incidence.raw_graph());
        let incidence_electrons = precompute_incidence_electrons(molecule, &incidence);
        Self {
            incidence,
            target,
            incidence_electrons,
        }
    }

    #[inline]
    fn kind_range(&self, kind: EntityKind) -> (usize, usize) {
        self.incidence.node_range(kind)
    }
}

#[derive(Debug, Default)]
struct HostCaches {
    incidence: OnceLock<PreparedIncidenceHost>,
    rings_vismara: OnceLock<RingSet>,
    components: OnceLock<ConnectedComponents>,
    symmetry: OnceLock<HostSymmetry>,
}

#[derive(Debug)]
struct PreparedSubstructureHostInner {
    molecule: Molecule,
    target: PreparedSubgraphTarget,
    present_elements: u128,
    all_atoms_lit_element: bool,
    all_atoms_fields_satisfiable: bool,
    element_masks: HostElementBitsets,
    present_bond_orders: u8,
    all_bonds_fast_lit_order: bool,
    all_bonds_fields_satisfiable: bool,
    bond_orders: Vec<u8>,
    bond_order_adj: HostBondOrderBitsets,
    present_overlays: u8,
    overlay_counts: [u32; 6],
    caches: HostCaches,
}

/// Immutable prepared host molecule for repeated substructure matching.
///
/// Holds an `Arc`-shared snapshot of the host [`Molecule`] alongside its core target bitsets,
/// element/bond/overlay summary masks, and transparent thread-safe lazy caches for its
/// constitution incidence graph, relevant rings (through size 22), localized-bond connected
/// components ([`ConnectedComponentsAlgorithm::Bfs`]), and proper stereo-preserving host symmetry
/// shared across automorphism algorithms and matching strategies.
///
/// Pattern path constraints evaluate against this host via
/// [`MoleculeConstraintsView`](super::super::view::MoleculeConstraintsView),
/// using [`ConnectedComponentsAlgorithm::Bfs`] for cached component lookups,
/// [`umol_graph_core::ShortestPathAlgorithm::Bfs`] for unconstrained distance checks, and
/// [`umol_graph_core::PathEnumerationAlgorithm::Dfs`] for general simple-path search.
///
/// # Semantic properties
///
/// - Matching any [`PreparedSubstructurePattern`] against `PreparedSubstructureHost::new(host)`
///   produces the exact same match set, existence, and count as matching directly against `host`.
/// - Cloning shares the immutable snapshot and lazy caches in `O(1)`; mutating the source
///   [`Molecule`] after construction does not affect the prepared host.
/// - Attaching a stabilized or mapped [`HostSymmetry`] via [`Self::with_symmetry`] shares the
///   underlying snapshot and lazy caches in `O(1)` without mutating clones.
/// - Lazy caches are observably pure and safe to share concurrently across threads.
#[derive(Clone, Debug)]
pub struct PreparedSubstructureHost {
    inner: Arc<PreparedSubstructureHostInner>,
    symmetry_override: Option<HostSymmetry>,
}

impl PreparedSubstructureHost {
    /// Prepare `host` for repeated substructure matching.
    pub fn new(host: &Molecule) -> Self {
        let molecule = host.clone();
        let target = PreparedSubgraphTarget::new(molecule.raw_graph());
        let atom_count = molecule.atoms().count();
        let bond_count = molecule.bonds().count();

        let default_atom = AtomForm::default();
        let mut present_elements = 0u128;
        let mut all_atoms_lit_element = true;
        let mut all_atoms_fields_satisfiable = true;
        for atom in molecule.atoms().iter() {
            let form = atom.attributes();
            if let ElementForm::Lit(element) = form.element {
                present_elements |= 1u128 << element.atomic_number();
            } else {
                all_atoms_lit_element = false;
            }
            if all_atoms_fields_satisfiable && !atom_fields_match(&default_atom, form) {
                all_atoms_fields_satisfiable = false;
            }
        }

        let elem_count = present_elements.count_ones() as usize;
        let element_masks = if atom_count <= 64 {
            let mut by_element = vec![0u64; elem_count];
            let mut non_lit = 0u64;
            for atom in molecule.atoms().iter() {
                let idx = atom.id().index();
                if let ElementForm::Lit(element) = atom.attributes().element {
                    let rank = bit_rank_u128(present_elements, element.atomic_number())
                        .expect("present element bit is set");
                    by_element[rank] |= 1u64 << idx;
                } else {
                    non_lit |= 1u64 << idx;
                }
            }
            HostElementBitsets::U64 {
                by_element,
                non_lit,
            }
        } else if atom_count <= 128 {
            let mut by_element = vec![0u128; elem_count];
            let mut non_lit = 0u128;
            for atom in molecule.atoms().iter() {
                let idx = atom.id().index();
                if let ElementForm::Lit(element) = atom.attributes().element {
                    let rank = bit_rank_u128(present_elements, element.atomic_number())
                        .expect("present element bit is set");
                    by_element[rank] |= 1u128 << idx;
                } else {
                    non_lit |= 1u128 << idx;
                }
            }
            HostElementBitsets::U128 {
                by_element,
                non_lit,
            }
        } else {
            let words = atom_count.div_ceil(64);
            let mut by_element = vec![0u64; elem_count * words];
            let mut non_lit = if all_atoms_lit_element {
                Vec::new()
            } else {
                vec![0u64; words]
            };
            for atom in molecule.atoms().iter() {
                let idx = atom.id().index();
                let word = idx / 64;
                let bit = 1u64 << (idx % 64);
                if let ElementForm::Lit(element) = atom.attributes().element {
                    let rank = bit_rank_u128(present_elements, element.atomic_number())
                        .expect("present element bit is set");
                    by_element[rank * words + word] |= bit;
                } else {
                    non_lit[word] |= bit;
                }
            }
            HostElementBitsets::Wide {
                words,
                by_element,
                non_lit,
            }
        };

        let default_bond = BondForm::default();
        let mut present_bond_orders = 0u8;
        let mut all_bonds_fast_lit_order = true;
        let mut all_bonds_fields_satisfiable = true;
        for bond in molecule.bonds().iter() {
            let form = bond.attributes();
            match form.order {
                NumForm::Lit(order) if (0..=MAX_FAST_BOND_ORDER).contains(&order) => {
                    present_bond_orders |= 1u8 << (order as u8);
                }
                _ => {
                    all_bonds_fast_lit_order = false;
                }
            }
            if all_bonds_fields_satisfiable && !default_bond.inherent_matches(form) {
                all_bonds_fields_satisfiable = false;
            }
        }

        let bond_orders = if all_bonds_fast_lit_order && bond_count > 0 {
            molecule
                .bonds()
                .iter()
                .map(|bond| match bond.attributes().order {
                    NumForm::Lit(order) => order as u8,
                    _ => unreachable!("validated all bonds have fast literal orders"),
                })
                .collect()
        } else {
            Vec::new()
        };

        let order_count = present_bond_orders.count_ones() as usize;
        let bond_order_adj = if all_bonds_fast_lit_order
            && all_bonds_fields_satisfiable
            && order_count > 0
            && atom_count <= 64
        {
            let mut adj = vec![0u64; atom_count * order_count];
            for bond in molecule.bonds().iter() {
                let [first, second] = bond.atom_ids();
                let order = bond_orders[bond.id().index()];
                let rank =
                    bit_rank_u8(present_bond_orders, order).expect("present bond order bit is set");
                adj[first.index() * order_count + rank] |= 1u64 << second.index();
                adj[second.index() * order_count + rank] |= 1u64 << first.index();
            }
            HostBondOrderBitsets::U64 { order_count, adj }
        } else if all_bonds_fast_lit_order
            && all_bonds_fields_satisfiable
            && order_count > 0
            && atom_count <= 128
        {
            let mut adj = vec![0u128; atom_count * order_count];
            for bond in molecule.bonds().iter() {
                let [first, second] = bond.atom_ids();
                let order = bond_orders[bond.id().index()];
                let rank =
                    bit_rank_u8(present_bond_orders, order).expect("present bond order bit is set");
                adj[first.index() * order_count + rank] |= 1u128 << second.index();
                adj[second.index() * order_count + rank] |= 1u128 << first.index();
            }
            HostBondOrderBitsets::U128 { order_count, adj }
        } else {
            HostBondOrderBitsets::None
        };

        let (present_overlays, overlay_counts) = overlay_summary(&molecule);

        Self {
            inner: Arc::new(PreparedSubstructureHostInner {
                molecule,
                target,
                present_elements,
                all_atoms_lit_element,
                all_atoms_fields_satisfiable,
                element_masks,
                present_bond_orders,
                all_bonds_fast_lit_order,
                all_bonds_fields_satisfiable,
                bond_orders,
                bond_order_adj,
                present_overlays,
                overlay_counts,
                caches: HostCaches::default(),
            }),
            symmetry_override: None,
        }
    }

    /// Snapshotted host [`Molecule`].
    pub fn molecule(&self) -> &Molecule {
        &self.inner.molecule
    }

    /// Proper (`DescriptionLevel::Structure`) constitutional host symmetry subgroup for this
    /// prepared host.
    ///
    /// An attached symmetry from [`Self::with_symmetry`] takes precedence and bypasses the cache.
    /// Otherwise, the first call or match requiring host symmetry selects the algorithm that
    /// computes it. All clones reuse the result even if a later call requests another algorithm.
    /// This method leaves the incidence cache unchanged.
    ///
    /// # Semantic properties
    ///
    /// - The returned [`HostSymmetry`] is invariant across [`AutomorphismAlgorithm`] variants and
    ///   can be shared across both [`SubstructureMatchAlgorithm::GraphAndOverlays`] and
    ///   [`SubstructureMatchAlgorithm::Incidence`].
    /// - Cloning the returned [`HostSymmetry`] is `O(1)`.
    pub fn symmetry(&self, automorphism_algorithm: AutomorphismAlgorithm) -> HostSymmetry {
        if let Some(override_sym) = &self.symmetry_override {
            return override_sym.clone();
        }
        self.cached_symmetry(automorphism_algorithm).clone()
    }

    /// Trivial (`{1}`) constitutional host symmetry for this prepared host's entity counts.
    ///
    /// Does not populate any lazy cache and ignores any symmetry attached via
    /// [`Self::with_symmetry`].
    pub fn trivial_symmetry(&self) -> HostSymmetry {
        HostSymmetry::trivial(self.constitution_counts())
    }

    /// Attach `symmetry` as the effective host symmetry for matching with
    /// [`SubstructureMatchConfig::reduce_host_symmetry`] enabled, replacing any previously
    /// attached symmetry.
    ///
    /// Shares this prepared host's immutable snapshot and lazy caches in `O(1)` without
    /// populating any cache. When a pattern's config sets `reduce_host_symmetry: false`, host
    /// symmetry reduction remains disabled regardless of any attached symmetry.
    ///
    /// `symmetry` must describe [`Self::molecule`] (or a valid subgroup of its proper symmetries)
    /// for meaningful orbit reduction. Pairing a mismatched or non-automorphism `symmetry` with
    /// this host never panics and has no specified semantic result.
    pub fn with_symmetry(mut self, symmetry: HostSymmetry) -> Self {
        self.symmetry_override = Some(symmetry);
        self
    }

    fn constitution_counts(&self) -> [usize; 5] {
        [
            self.inner.molecule.atoms().count(),
            self.inner.overlay_counts[0] as usize,
            self.inner.overlay_counts[1] as usize,
            self.inner.overlay_counts[2] as usize,
            self.inner.overlay_counts[3] as usize,
        ]
    }

    fn incidence(&self) -> &PreparedIncidenceHost {
        self.inner
            .caches
            .incidence
            .get_or_init(|| PreparedIncidenceHost::new(&self.inner.molecule))
    }

    fn rings(&self, algorithm: RelevantCycleEnumerationAlgorithm) -> &RingSet {
        match algorithm {
            RelevantCycleEnumerationAlgorithm::Vismara => {
                self.inner.caches.rings_vismara.get_or_init(|| {
                    self.inner
                        .molecule
                        .rings(
                            RingModel {
                                kind: RingSetKind::Relevant,
                                max_ring_size: 22,
                            },
                            RingConfig {
                                relevant_cycle_algorithm: algorithm,
                                ..RingConfig::default()
                            },
                        )
                        .into_ring_set()
                })
            }
        }
    }

    fn components(&self) -> &ConnectedComponents {
        self.inner.caches.components.get_or_init(|| {
            self.inner
                .molecule
                .graph()
                .connected_components(ConnectedComponentsAlgorithm::Bfs)
        })
    }

    fn compute_symmetry(&self, algorithm: AutomorphismAlgorithm) -> HostSymmetry {
        let counts = self.constitution_counts();
        let gens = self.inner.molecule.proper_generators(
            DescriptionLevel::Structure,
            IncidenceLevel::Constitution,
            algorithm,
        );
        let constitution = if gens.is_trivial() {
            TargetSymmetry::trivial(counts.iter().sum())
        } else if counts[1..].iter().all(|&count| count == 0) {
            gens.to_target_symmetry(self.inner.molecule.raw_graph())
        } else if let Some(inc_host) = self.inner.caches.incidence.get() {
            gens.to_target_symmetry(inc_host.incidence.raw_graph())
        } else {
            let incidence = self
                .inner
                .molecule
                .incidence_graph(IncidenceLevel::Constitution);
            gens.to_target_symmetry(incidence.raw_graph())
        };
        HostSymmetry::from_constitution(counts, constitution)
    }

    fn cached_symmetry(&self, algorithm: AutomorphismAlgorithm) -> &HostSymmetry {
        self.inner
            .caches
            .symmetry
            .get_or_init(|| self.compute_symmetry(algorithm))
    }

    fn effective_symmetry(&self, algorithm: AutomorphismAlgorithm) -> Option<&HostSymmetry> {
        if let Some(sym) = &self.symmetry_override {
            (sym.counts() == self.constitution_counts()).then_some(sym)
        } else {
            Some(self.cached_symmetry(algorithm))
        }
    }

    fn atom_symmetry(&self, algorithm: AutomorphismAlgorithm) -> Option<&TargetSymmetry> {
        self.effective_symmetry(algorithm)
            .and_then(HostSymmetry::atom_target_symmetry)
    }

    fn incidence_symmetry(&self, algorithm: AutomorphismAlgorithm) -> Option<&TargetSymmetry> {
        self.effective_symmetry(algorithm)
            .and_then(HostSymmetry::incidence_target_symmetry)
    }

    #[cfg(test)]
    pub(crate) fn has_cached_incidence(&self) -> bool {
        self.inner.caches.incidence.get().is_some()
    }

    #[cfg(test)]
    pub(crate) fn has_cached_rings(&self, algorithm: RelevantCycleEnumerationAlgorithm) -> bool {
        match algorithm {
            RelevantCycleEnumerationAlgorithm::Vismara => {
                self.inner.caches.rings_vismara.get().is_some()
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn has_cached_components(&self) -> bool {
        self.inner.caches.components.get().is_some()
    }

    #[cfg(test)]
    pub(crate) fn has_cached_symmetry(&self) -> bool {
        self.inner.caches.symmetry.get().is_some()
    }
}

impl PreparedSubstructureHostInner {
    #[inline]
    fn element_mask_u64(&self, atomic_number: u8) -> u64 {
        let Some(rank) = bit_rank_u128(self.present_elements, atomic_number) else {
            return 0;
        };
        match &self.element_masks {
            HostElementBitsets::U64 { by_element, .. } => by_element[rank],
            HostElementBitsets::U128 { .. } | HostElementBitsets::Wide { .. } => {
                unreachable!("u64 mask queried only when atom_count <= 64")
            }
        }
    }

    #[inline]
    fn element_mask_u128(&self, atomic_number: u8) -> u128 {
        let Some(rank) = bit_rank_u128(self.present_elements, atomic_number) else {
            return 0;
        };
        match &self.element_masks {
            HostElementBitsets::U64 { by_element, .. } => u128::from(by_element[rank]),
            HostElementBitsets::U128 { by_element, .. } => by_element[rank],
            HostElementBitsets::Wide { .. } => {
                unreachable!("u128 mask queried only when atom_count <= 128")
            }
        }
    }

    #[inline]
    fn element_set_mask_u64(&self, allowed: u128) -> u64 {
        let mut active = allowed & self.present_elements;
        let mut mask = 0u64;
        while active != 0 {
            let z = active.trailing_zeros() as u8;
            active &= active - 1;
            mask |= self.element_mask_u64(z);
        }
        mask
    }

    #[inline]
    fn element_set_mask_u128(&self, allowed: u128) -> u128 {
        let mut active = allowed & self.present_elements;
        let mut mask = 0u128;
        while active != 0 {
            let z = active.trailing_zeros() as u8;
            active &= active - 1;
            mask |= self.element_mask_u128(z);
        }
        mask
    }

    #[inline]
    fn non_lit_u64(&self) -> u64 {
        match &self.element_masks {
            HostElementBitsets::U64 { non_lit, .. } => *non_lit,
            HostElementBitsets::U128 { .. } | HostElementBitsets::Wide { .. } => {
                unreachable!("u64 non_lit queried only when atom_count <= 64")
            }
        }
    }

    #[inline]
    fn non_lit_u128(&self) -> u128 {
        match &self.element_masks {
            HostElementBitsets::U64 { non_lit, .. } => u128::from(*non_lit),
            HostElementBitsets::U128 { non_lit, .. } => *non_lit,
            HostElementBitsets::Wide { .. } => {
                unreachable!("u128 non_lit queried only when atom_count <= 128")
            }
        }
    }

    #[inline]
    fn element_word(&self, atomic_number: u8, word_idx: usize) -> u64 {
        let Some(rank) = bit_rank_u128(self.present_elements, atomic_number) else {
            return 0;
        };
        match &self.element_masks {
            HostElementBitsets::U64 { by_element, .. } => {
                if word_idx == 0 {
                    by_element[rank]
                } else {
                    0
                }
            }
            HostElementBitsets::U128 { by_element, .. } => match word_idx {
                0 => by_element[rank] as u64,
                1 => (by_element[rank] >> 64) as u64,
                _ => 0,
            },
            HostElementBitsets::Wide {
                words, by_element, ..
            } => {
                if word_idx < *words {
                    by_element[rank * *words + word_idx]
                } else {
                    0
                }
            }
        }
    }

    #[inline]
    fn element_set_word(&self, allowed: u128, word_idx: usize) -> u64 {
        let mut active = allowed & self.present_elements;
        let mut mask = 0u64;
        while active != 0 {
            let z = active.trailing_zeros() as u8;
            active &= active - 1;
            mask |= self.element_word(z, word_idx);
        }
        mask
    }

    #[inline]
    fn non_lit_word(&self, word_idx: usize) -> u64 {
        match &self.element_masks {
            HostElementBitsets::U64 { non_lit, .. } => {
                if word_idx == 0 {
                    *non_lit
                } else {
                    0
                }
            }
            HostElementBitsets::U128 { non_lit, .. } => match word_idx {
                0 => *non_lit as u64,
                1 => (*non_lit >> 64) as u64,
                _ => 0,
            },
            HostElementBitsets::Wide { non_lit, .. } => {
                if word_idx < non_lit.len() {
                    non_lit[word_idx]
                } else {
                    0
                }
            }
        }
    }

    #[inline]
    fn bond_order_neighbors_u64(&self, orders_mask: u8, target_node: NodeId) -> Option<u64> {
        if target_node.index() >= self.molecule.atoms().count() {
            return None;
        }
        let HostBondOrderBitsets::U64 { order_count, adj } = &self.bond_order_adj else {
            return None;
        };
        let mut active = orders_mask & self.present_bond_orders;
        if active == 0 {
            return Some(0);
        }
        let base = target_node.index() * *order_count;
        let mut mask = 0u64;
        while active != 0 {
            let order = active.trailing_zeros() as u8;
            active &= active - 1;
            let rank = bit_rank_u8(self.present_bond_orders, order)
                .expect("present bond order bit is set");
            mask |= adj[base + rank];
        }
        Some(mask)
    }

    #[inline]
    fn bond_order_neighbors_u128(&self, orders_mask: u8, target_node: NodeId) -> Option<u128> {
        if target_node.index() >= self.molecule.atoms().count() {
            return None;
        }
        match &self.bond_order_adj {
            HostBondOrderBitsets::None => None,
            HostBondOrderBitsets::U64 { order_count, adj } => {
                let mut active = orders_mask & self.present_bond_orders;
                if active == 0 {
                    return Some(0);
                }
                let base = target_node.index() * *order_count;
                let mut mask = 0u128;
                while active != 0 {
                    let order = active.trailing_zeros() as u8;
                    active &= active - 1;
                    let rank = bit_rank_u8(self.present_bond_orders, order)
                        .expect("present bond order bit is set");
                    mask |= u128::from(adj[base + rank]);
                }
                Some(mask)
            }
            HostBondOrderBitsets::U128 { order_count, adj } => {
                let mut active = orders_mask & self.present_bond_orders;
                if active == 0 {
                    return Some(0);
                }
                let base = target_node.index() * *order_count;
                let mut mask = 0u128;
                while active != 0 {
                    let order = active.trailing_zeros() as u8;
                    active &= active - 1;
                    let rank = bit_rank_u8(self.present_bond_orders, order)
                        .expect("present bond order bit is set");
                    mask |= adj[base + rank];
                }
                Some(mask)
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum AtomClassFastKind {
    Any,
    LitElementOnly(u8),
    ElementSetOnly(u128),
    Filtered { element_mask: Option<u128> },
}

#[derive(Clone, Debug)]
struct PatternAtomClass {
    representative: AtomId,
    fast_kind: AtomClassFastKind,
    constraint_slot: Option<usize>,
}

#[derive(Clone, Copy, Debug)]
enum BondFastKind {
    Undetermined,
    OrderMask(u8),
    General,
}

#[derive(Clone, Debug)]
struct PatternBondClass {
    representative: BondId,
    fast_kind: BondFastKind,
    constraint_slot: Option<usize>,
}

#[derive(Clone, Debug)]
enum PreparedPatternEngine {
    GraphAndOverlays {
        query: PreparedSubgraphQuery,
    },
    Incidence {
        incidence: IncidenceGraph,
        query: PreparedSubgraphQuery,
        incidence_electrons: Vec<IncidenceElectron>,
        node_classes: Vec<u32>,
        node_class_count: usize,
    },
}

/// Immutable prepared pattern molecule for repeated substructure matching.
///
/// Validates molecule-scope constraints once at construction time, snapshots the pattern
/// [`Molecule`], deduplicates atom and bond predicate classes, precomputes element/bond/overlay
/// screening masks, compiles the selected strategy's [`PreparedSubgraphQuery`], and computes
/// proper stereo-, overlay-, and constraint-preserving [`umol_graph_core::QuerySymmetryConstraints`]
/// when `config.reduce_pattern_symmetry` is enabled.
///
/// # Semantic properties
///
/// - Matching `PreparedSubstructurePattern::new(pattern, config)` against `host` (or
///   `PreparedSubstructureHost::new(host)`) produces the exact same match set, existence, and
///   count as matching `pattern` directly with `config`.
/// - Cloning preserves the prepared snapshot and configuration; mutating the source [`Molecule`]
///   after construction does not affect the prepared pattern.
#[derive(Clone, Debug)]
pub struct PreparedSubstructurePattern {
    pattern: Molecule,
    config: SubstructureMatchConfig,
    needs_rings: bool,
    needs_components: bool,
    has_molecule_constraints: bool,
    required_elements: u128,
    required_bond_orders: u8,
    present_overlays: u8,
    overlay_counts: [u32; 6],
    atom_classes: Vec<PatternAtomClass>,
    atom_class_of: Vec<u32>,
    constrained_atom_class_count: usize,
    bond_classes: Vec<PatternBondClass>,
    bond_class_of: Vec<u32>,
    constrained_bond_class_count: usize,
    all_bonds_undetermined: bool,
    engine: PreparedPatternEngine,
}

impl PreparedSubstructurePattern {
    /// Prepare `pattern` for substructure matching under `config`.
    ///
    /// Admits [`MoleculeConstraint::Path`] leaves under `And`, `Or`, and `Not`.
    ///
    /// # Panics
    ///
    /// Panics if `pattern` carries a non-admitted molecule-scope constraint (such as `Connected`,
    /// `ChargeSum`, `BondOrderSum`, `UnpairedElectronCoupling`, `Relational`, or a lifted entity
    /// leaf) or an out-of-range `Path` endpoint.
    pub fn new(pattern: &Molecule, config: SubstructureMatchConfig) -> Self {
        Self::with_pattern_symmetry(pattern, config, |pattern, incidence| {
            let target = match incidence {
                None => IncidenceLevel::Topology,
                Some(_) => IncidenceLevel::Constitution,
            };
            pattern.proper_generators(
                DescriptionLevel::Full,
                target,
                config.automorphism_algorithm,
            )
        })
    }

    /// Prepare `pattern` for substructure matching under `config`, supplying custom proper
    /// pattern-symmetry generators when `config.reduce_pattern_symmetry` is enabled.
    ///
    /// `pattern_symmetry` is invoked only when `config.reduce_pattern_symmetry` is `true`,
    /// receiving `None` for `GraphAndOverlays` (`IncidenceLevel::Topology`) or `Some(&incidence)`
    /// for `Incidence` (`IncidenceLevel::Constitution`).
    ///
    /// # Panics
    ///
    /// Panics under the same molecule-constraint admission rules as [`Self::new`].
    pub(crate) fn with_pattern_symmetry(
        pattern: &Molecule,
        config: SubstructureMatchConfig,
        pattern_symmetry: impl FnOnce(&Molecule, Option<&IncidenceGraph>) -> AutomorphismGenerators,
    ) -> Self {
        pattern.assert_matchable_pattern();
        let pattern = pattern.clone();
        let needs_rings = pattern_needs_rings(&pattern);
        let needs_components = pattern.constraints().any_leaf(|leaf| {
            matches!(
                leaf,
                Constraint::Molecule(MoleculeConstraint::Path { expr, .. }) if expr.has_repeat()
            )
        });
        let has_molecule_constraints = !pattern.raw_constraints().is_empty();
        let (present_overlays, overlay_counts) = overlay_summary(&pattern);

        // Deduplicate atom predicates into exact equivalence classes.
        let mut atom_class_map: HashMap<&AtomForm, u32> = HashMap::new();
        let mut atom_classes = Vec::new();
        let mut atom_class_of = Vec::with_capacity(pattern.atoms().count());
        let mut constrained_atom_class_count = 0usize;
        let mut required_elements = 0u128;

        for atom in pattern.atoms().iter() {
            let form = atom.attributes();
            if let ElementForm::Lit(element) = form.element {
                required_elements |= 1u128 << element.atomic_number();
            }
            let class_id = if let Some(&existing) = atom_class_map.get(form) {
                existing
            } else {
                let id = atom_classes.len() as u32;
                let constraint_slot = (!form.constraints.is_empty()).then(|| {
                    let slot = constrained_atom_class_count;
                    constrained_atom_class_count += 1;
                    slot
                });
                let fast_kind = classify_atom_form(form);
                atom_classes.push(PatternAtomClass {
                    representative: atom.id(),
                    fast_kind,
                    constraint_slot,
                });
                atom_class_map.insert(form, id);
                id
            };
            atom_class_of.push(class_id);
        }

        // Deduplicate bond predicates into exact equivalence classes.
        let mut bond_class_map: HashMap<&BondForm, u32> = HashMap::new();
        let mut bond_classes = Vec::new();
        let mut bond_class_of = Vec::with_capacity(pattern.bonds().count());
        let mut constrained_bond_class_count = 0usize;
        let mut required_bond_orders = 0u8;
        let mut all_bonds_undetermined = true;

        for bond in pattern.bonds().iter() {
            let form = bond.attributes();
            if let NumForm::Lit(order) = form.order {
                if (0..=MAX_FAST_BOND_ORDER).contains(&order) {
                    required_bond_orders |= 1u8 << (order as u8);
                }
            }
            let class_id = if let Some(&existing) = bond_class_map.get(form) {
                existing
            } else {
                let id = bond_classes.len() as u32;
                let constraint_slot = (!form.constraints.is_empty()).then(|| {
                    let slot = constrained_bond_class_count;
                    constrained_bond_class_count += 1;
                    slot
                });
                let fast_kind = classify_bond_form(form);
                bond_classes.push(PatternBondClass {
                    representative: bond.id(),
                    fast_kind,
                    constraint_slot,
                });
                bond_class_map.insert(form, id);
                id
            };
            if !matches!(
                bond_classes[class_id as usize].fast_kind,
                BondFastKind::Undetermined
            ) {
                all_bonds_undetermined = false;
            }
            bond_class_of.push(class_id);
        }

        let engine = match config.match_algorithm {
            SubstructureMatchAlgorithm::GraphAndOverlays => {
                let mut query = PreparedSubgraphQuery::new(
                    pattern.raw_graph(),
                    config.subgraph_isomorphism_algorithm,
                );
                if config.reduce_pattern_symmetry {
                    if let Some(symmetry) =
                        pattern_symmetry(&pattern, None).to_query_symmetry(pattern.raw_graph())
                    {
                        query = query.with_symmetry(symmetry);
                    }
                }
                PreparedPatternEngine::GraphAndOverlays { query }
            }
            SubstructureMatchAlgorithm::Incidence => {
                let incidence = pattern.incidence_graph(IncidenceLevel::Constitution);
                let incidence_electrons = precompute_incidence_electrons(&pattern, &incidence);
                let mut query = PreparedSubgraphQuery::new(
                    incidence.raw_graph(),
                    config.subgraph_isomorphism_algorithm,
                );
                if config.reduce_pattern_symmetry {
                    if let Some(symmetry) = pattern_symmetry(&pattern, Some(&incidence))
                        .to_query_symmetry(incidence.raw_graph())
                    {
                        query = query.with_symmetry(symmetry);
                    }
                }
                let (node_classes, node_class_count) =
                    build_incidence_node_classes(&incidence, &atom_class_of, atom_classes.len());
                PreparedPatternEngine::Incidence {
                    incidence,
                    query,
                    incidence_electrons,
                    node_classes,
                    node_class_count,
                }
            }
        };

        Self {
            pattern,
            config,
            needs_rings,
            needs_components,
            has_molecule_constraints,
            required_elements,
            required_bond_orders,
            present_overlays,
            overlay_counts,
            atom_classes,
            atom_class_of,
            constrained_atom_class_count,
            bond_classes,
            bond_class_of,
            constrained_bond_class_count,
            all_bonds_undetermined,
            engine,
        }
    }

    /// Snapshotted pattern [`Molecule`].
    pub fn pattern(&self) -> &Molecule {
        &self.pattern
    }

    /// Matching configuration bound to this prepared pattern.
    pub fn config(&self) -> SubstructureMatchConfig {
        self.config
    }

    /// Visit each occurrence of `self` within `host` as an injective pattern→host
    /// [`MoleculeCorrespondence`] until traversal completes or `visitor` returns
    /// [`ControlFlow::Break`].
    pub fn visit_matches<B, F>(&self, host: &Molecule, visitor: F) -> ControlFlow<B>
    where
        F: FnMut(MoleculeCorrespondence) -> ControlFlow<B>,
    {
        if !self.passes_molecule_prescreen(host) {
            return ControlFlow::Continue(());
        }
        let prepared_host = PreparedSubstructureHost::new(host);
        self.visit_matches_in_host(&prepared_host, visitor)
    }

    /// Visit each occurrence of `self` within `host` as a borrowed slice of matched host
    /// [`AtomId`]s indexed by pattern [`AtomId`], without materializing a
    /// [`MoleculeCorrespondence`], until traversal completes or `visitor` returns
    /// [`ControlFlow::Break`].
    pub fn visit_embeddings<B, F>(&self, host: &Molecule, visitor: F) -> ControlFlow<B>
    where
        F: FnMut(&[AtomId]) -> ControlFlow<B>,
    {
        if !self.passes_molecule_prescreen(host) {
            return ControlFlow::Continue(());
        }
        let prepared_host = PreparedSubstructureHost::new(host);
        self.visit_embeddings_in_host(&prepared_host, visitor)
    }

    /// Collect all occurrences of `self` within `host`.
    pub fn matches(&self, host: &Molecule) -> Vec<MoleculeCorrespondence> {
        let mut occurrences = Vec::new();
        let _: ControlFlow<()> = self.visit_matches(host, |correspondence| {
            occurrences.push(correspondence);
            ControlFlow::Continue(())
        });
        occurrences
    }

    /// Return whether `self` has at least one occurrence within `host`.
    pub fn has_match(&self, host: &Molecule) -> bool {
        if !self.passes_molecule_prescreen(host) {
            return false;
        }
        let prepared_host = PreparedSubstructureHost::new(host);
        self.has_match_in_host(&prepared_host)
    }

    /// Return the first occurrence of `self` within `host`, or `None` if no match exists.
    pub fn first_match(&self, host: &Molecule) -> Option<MoleculeCorrespondence> {
        match self.visit_matches(host, ControlFlow::Break) {
            ControlFlow::Break(correspondence) => Some(correspondence),
            ControlFlow::Continue(()) => None,
        }
    }

    /// Count all occurrences of `self` within `host` without materializing correspondences.
    pub fn count_matches(&self, host: &Molecule) -> u64 {
        if !self.passes_molecule_prescreen(host) {
            return 0;
        }
        let prepared_host = PreparedSubstructureHost::new(host);
        self.count_matches_in_host(&prepared_host)
    }

    /// Visit each occurrence of `self` within a [`PreparedSubstructureHost`] as an injective
    /// pattern→host [`MoleculeCorrespondence`] until traversal completes or `visitor` returns
    /// [`ControlFlow::Break`].
    pub fn visit_matches_in_host<B, F>(
        &self,
        host: &PreparedSubstructureHost,
        mut visitor: F,
    ) -> ControlFlow<B>
    where
        F: FnMut(MoleculeCorrespondence) -> ControlFlow<B>,
    {
        if !self.passes_host_prescreen(host) {
            return ControlFlow::Continue(());
        }
        let pattern_atom_count = self.pattern.atoms().count();
        let host_atom_count = host.inner.molecule.atoms().count();
        let rings = (self.has_molecule_constraints && self.needs_rings)
            .then(|| host.rings(self.config.relevant_cycle_algorithm));
        let components =
            (self.has_molecule_constraints && self.needs_components).then(|| host.components());
        with_substructure_scratch(|scratch| {
            let SubstructureScratch { subiso, atoms } = scratch;
            self.run_visit_raw(host, subiso, |embedding| {
                fill_atom_embedding(atoms, embedding, pattern_atom_count);
                let atom_corr = Correspondence::from_images(atoms, host_atom_count);
                let Some(correspondence) = self
                    .pattern
                    .verify_overlays(&host.inner.molecule, atom_corr)
                else {
                    return ControlFlow::Continue(());
                };
                if self.has_molecule_constraints
                    && !self.satisfies_molecule_constraints(
                        &host.inner.molecule,
                        rings,
                        components,
                        atoms,
                    )
                {
                    return ControlFlow::Continue(());
                }
                visitor(correspondence)
            })
        })
    }

    /// Visit each occurrence of `self` within a [`PreparedSubstructureHost`] as a borrowed slice
    /// of matched host [`AtomId`]s indexed by pattern [`AtomId`], without materializing a
    /// [`MoleculeCorrespondence`], until traversal completes or `visitor` returns
    /// [`ControlFlow::Break`].
    pub fn visit_embeddings_in_host<B, F>(
        &self,
        host: &PreparedSubstructureHost,
        mut visitor: F,
    ) -> ControlFlow<B>
    where
        F: FnMut(&[AtomId]) -> ControlFlow<B>,
    {
        if !self.passes_host_prescreen(host) {
            return ControlFlow::Continue(());
        }
        let pattern_atom_count = self.pattern.atoms().count();
        let host_atom_count = host.inner.molecule.atoms().count();
        let has_overlays = self.present_overlays != 0;
        let rings = (self.has_molecule_constraints && self.needs_rings)
            .then(|| host.rings(self.config.relevant_cycle_algorithm));
        let components =
            (self.has_molecule_constraints && self.needs_components).then(|| host.components());
        with_substructure_scratch(|scratch| {
            let SubstructureScratch { subiso, atoms } = scratch;
            self.run_visit_raw(host, subiso, |embedding| {
                fill_atom_embedding(atoms, embedding, pattern_atom_count);
                if has_overlays {
                    let atom_corr = Correspondence::from_images(atoms, host_atom_count);
                    if self
                        .pattern
                        .verify_overlays(&host.inner.molecule, atom_corr)
                        .is_none()
                    {
                        return ControlFlow::Continue(());
                    }
                }
                if self.has_molecule_constraints
                    && !self.satisfies_molecule_constraints(
                        &host.inner.molecule,
                        rings,
                        components,
                        atoms,
                    )
                {
                    return ControlFlow::Continue(());
                }
                visitor(atoms)
            })
        })
    }

    /// Collect all occurrences of `self` within a [`PreparedSubstructureHost`].
    pub fn matches_in_host(&self, host: &PreparedSubstructureHost) -> Vec<MoleculeCorrespondence> {
        let mut occurrences = Vec::new();
        let _: ControlFlow<()> = self.visit_matches_in_host(host, |correspondence| {
            occurrences.push(correspondence);
            ControlFlow::Continue(())
        });
        occurrences
    }

    /// Return whether `self` has at least one occurrence within a [`PreparedSubstructureHost`].
    pub fn has_match_in_host(&self, host: &PreparedSubstructureHost) -> bool {
        if !self.passes_host_prescreen(host) {
            return false;
        }
        if self.present_overlays != 0 || self.has_molecule_constraints {
            return self
                .visit_embeddings_in_host(host, |_| ControlFlow::Break(()))
                .is_break();
        }
        with_substructure_scratch(|scratch| self.run_has_raw(host, &mut scratch.subiso))
    }

    /// Return the first occurrence of `self` within a [`PreparedSubstructureHost`], or `None` if
    /// no match exists.
    pub fn first_match_in_host(
        &self,
        host: &PreparedSubstructureHost,
    ) -> Option<MoleculeCorrespondence> {
        match self.visit_matches_in_host(host, ControlFlow::Break) {
            ControlFlow::Break(correspondence) => Some(correspondence),
            ControlFlow::Continue(()) => None,
        }
    }

    /// Count all occurrences of `self` within a [`PreparedSubstructureHost`] without materializing
    /// correspondences.
    pub fn count_matches_in_host(&self, host: &PreparedSubstructureHost) -> u64 {
        if !self.passes_host_prescreen(host) {
            return 0;
        }
        if self.present_overlays != 0 || self.has_molecule_constraints {
            let mut count = 0u64;
            let _: ControlFlow<()> = self.visit_embeddings_in_host(host, |_| {
                count += 1;
                ControlFlow::Continue(())
            });
            return count;
        }
        with_substructure_scratch(|scratch| self.run_count_raw(host, &mut scratch.subiso))
    }

    fn satisfies_molecule_constraints(
        &self,
        host: &Molecule,
        rings: Option<&RingSet>,
        components: Option<&ConnectedComponents>,
        atoms: &[AtomId],
    ) -> bool {
        self.pattern.raw_constraints().evaluate(|leaf| match leaf {
            Constraint::Molecule(MoleculeConstraint::Path { start, end, expr }) => {
                let mut view = host.constraints();
                if let Some(rings) = rings {
                    view = view.with_rings(rings);
                }
                if let Some(components) = components {
                    view = view.with_components(components);
                }
                view.derived_complete(&MoleculeConstraint::Path {
                    start: atoms[start.index()],
                    end: atoms[end.index()],
                    expr: expr.clone(),
                })
            }
            other => {
                unreachable!("unsupported constraint should be rejected by admission: {other:?}")
            }
        }) == BooleanValue::True
    }

    fn passes_molecule_prescreen(&self, host: &Molecule) -> bool {
        if self.pattern.atoms().count() > host.atoms().count()
            || self.pattern.bonds().count() > host.bonds().count()
            || self.pattern.raw_graph().max_degree() > host.raw_graph().max_degree()
        {
            return false;
        }
        if self.present_overlays != 0 {
            let host_counts = [
                host.dative_bonds().count() as u32,
                host.aromatic_systems().count() as u32,
                host.multicenter_bonds().count() as u32,
                host.noncovalent_bonds().count() as u32,
                host.stereo_atoms().count() as u32,
                host.stereo_bonds().count() as u32,
            ];
            for (pat_count, host_count) in self.overlay_counts.iter().zip(host_counts) {
                if *pat_count > host_count {
                    return false;
                }
            }
        }
        true
    }

    fn passes_host_prescreen(&self, host: &PreparedSubstructureHost) -> bool {
        let host = &host.inner;
        if self.pattern.atoms().count() > host.molecule.atoms().count()
            || self.pattern.bonds().count() > host.molecule.bonds().count()
            || self.pattern.raw_graph().max_degree() > host.molecule.raw_graph().max_degree()
            || (self.present_overlays & !host.present_overlays) != 0
        {
            return false;
        }
        if self.present_overlays != 0 {
            for (&pat_count, &host_count) in
                self.overlay_counts.iter().zip(host.overlay_counts.iter())
            {
                if pat_count > host_count {
                    return false;
                }
            }
        }
        if host.all_atoms_lit_element && (self.required_elements & !host.present_elements) != 0 {
            return false;
        }
        if host.all_bonds_fast_lit_order
            && (self.required_bond_orders & !host.present_bond_orders) != 0
        {
            return false;
        }
        true
    }

    fn run_visit_raw<B, F>(
        &self,
        host: &PreparedSubstructureHost,
        scratch: &mut SubgraphIsomorphismScratch,
        visitor: F,
    ) -> ControlFlow<B>
    where
        F: FnMut(&[NodeId]) -> ControlFlow<B>,
    {
        let host_rings = self
            .needs_rings
            .then(|| host.rings(self.config.relevant_cycle_algorithm));
        match &self.engine {
            PreparedPatternEngine::GraphAndOverlays { query } => {
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.atom_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = GraphSubstructurePredicate::new(self, &host.inner, host_rings);
                query.visit_matches(
                    &host.inner.target,
                    host_sym,
                    &mut predicate,
                    scratch,
                    visitor,
                )
            }
            PreparedPatternEngine::Incidence {
                incidence,
                query,
                incidence_electrons,
                node_classes,
                node_class_count,
            } => {
                let inc_host = host.incidence();
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.incidence_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = IncidenceSubstructurePredicate::new(
                    self,
                    incidence,
                    incidence_electrons,
                    node_classes,
                    *node_class_count,
                    &host.inner,
                    inc_host,
                    host_rings,
                );
                query.visit_matches(&inc_host.target, host_sym, &mut predicate, scratch, visitor)
            }
        }
    }

    fn run_has_raw(
        &self,
        host: &PreparedSubstructureHost,
        scratch: &mut SubgraphIsomorphismScratch,
    ) -> bool {
        let host_rings = self
            .needs_rings
            .then(|| host.rings(self.config.relevant_cycle_algorithm));
        match &self.engine {
            PreparedPatternEngine::GraphAndOverlays { query } => {
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.atom_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = GraphSubstructurePredicate::new(self, &host.inner, host_rings);
                query.has_match(&host.inner.target, host_sym, &mut predicate, scratch)
            }
            PreparedPatternEngine::Incidence {
                incidence,
                query,
                incidence_electrons,
                node_classes,
                node_class_count,
            } => {
                let inc_host = host.incidence();
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.incidence_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = IncidenceSubstructurePredicate::new(
                    self,
                    incidence,
                    incidence_electrons,
                    node_classes,
                    *node_class_count,
                    &host.inner,
                    inc_host,
                    host_rings,
                );
                query.has_match(&inc_host.target, host_sym, &mut predicate, scratch)
            }
        }
    }

    fn run_count_raw(
        &self,
        host: &PreparedSubstructureHost,
        scratch: &mut SubgraphIsomorphismScratch,
    ) -> u64 {
        let host_rings = self
            .needs_rings
            .then(|| host.rings(self.config.relevant_cycle_algorithm));
        match &self.engine {
            PreparedPatternEngine::GraphAndOverlays { query } => {
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.atom_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = GraphSubstructurePredicate::new(self, &host.inner, host_rings);
                query.count_matches(&host.inner.target, host_sym, &mut predicate, scratch)
            }
            PreparedPatternEngine::Incidence {
                incidence,
                query,
                incidence_electrons,
                node_classes,
                node_class_count,
            } => {
                let inc_host = host.incidence();
                let host_sym = self
                    .config
                    .reduce_host_symmetry
                    .then(|| host.incidence_symmetry(self.config.automorphism_algorithm))
                    .flatten();
                let mut predicate = IncidenceSubstructurePredicate::new(
                    self,
                    incidence,
                    incidence_electrons,
                    node_classes,
                    *node_class_count,
                    &host.inner,
                    inc_host,
                    host_rings,
                );
                query.count_matches(&inc_host.target, host_sym, &mut predicate, scratch)
            }
        }
    }
}

#[inline]
fn fill_atom_embedding(out: &mut Vec<AtomId>, embedding: &[NodeId], atom_count: usize) {
    out.clear();
    out.extend(embedding[..atom_count].iter().copied().map(AtomId::from));
}

fn pattern_needs_rings(pattern: &Molecule) -> bool {
    pattern
        .atoms()
        .iter()
        .any(|atom| atom.constraints().has_ring_constraints())
        || pattern
            .bonds()
            .iter()
            .any(|bond| bond.constraints().has_ring_constraints())
        || pattern.constraints().has_ring_constraints()
}

fn classify_atom_form(form: &AtomForm) -> AtomClassFastKind {
    let AtomForm {
        element,
        isotope_mass,
        charge,
        implicit_hydrogens,
        lone_pairs,
        unpaired_electrons,
        constraints,
    } = form;
    let only_element_and_empty_constraints = isotope_mass.is_undetermined()
        && charge.is_undetermined()
        && implicit_hydrogens.is_undetermined()
        && lone_pairs.is_undetermined()
        && unpaired_electrons.count.is_undetermined()
        && unpaired_electrons.multiplicity.is_undetermined()
        && constraints.is_empty();

    match element {
        ElementForm::Undetermined => {
            if only_element_and_empty_constraints {
                AtomClassFastKind::Any
            } else {
                AtomClassFastKind::Filtered { element_mask: None }
            }
        }
        ElementForm::Lit(el) => {
            let z = el.atomic_number();
            if only_element_and_empty_constraints {
                AtomClassFastKind::LitElementOnly(z)
            } else {
                AtomClassFastKind::Filtered {
                    element_mask: Some(1u128 << z),
                }
            }
        }
        ElementForm::LitSet(elements) => {
            let mut mask = 0u128;
            for el in elements.iter() {
                mask |= 1u128 << el.atomic_number();
            }
            if only_element_and_empty_constraints && !elements.is_empty() {
                AtomClassFastKind::ElementSetOnly(mask)
            } else {
                AtomClassFastKind::Filtered {
                    element_mask: Some(mask),
                }
            }
        }
        ElementForm::NotSet(excluded) => {
            let mut mask = ALL_ELEMENT_BITS;
            for el in excluded.iter() {
                mask &= !(1u128 << el.atomic_number());
            }
            if only_element_and_empty_constraints && excluded.len() < MAX_ATOMIC_NUMBER as usize {
                AtomClassFastKind::ElementSetOnly(mask)
            } else {
                AtomClassFastKind::Filtered {
                    element_mask: Some(mask),
                }
            }
        }
        ElementForm::Var(_) => AtomClassFastKind::Filtered { element_mask: None },
    }
}

fn classify_bond_form(form: &BondForm) -> BondFastKind {
    let BondForm {
        order,
        charge,
        unpaired_electrons,
        constraints,
    } = form;
    if !charge.is_undetermined()
        || !unpaired_electrons.count.is_undetermined()
        || !unpaired_electrons.multiplicity.is_undetermined()
        || !constraints.is_empty()
    {
        return BondFastKind::General;
    }
    match order {
        NumForm::Undetermined => BondFastKind::Undetermined,
        NumForm::Lit(value) if (0..=MAX_FAST_BOND_ORDER).contains(value) => {
            BondFastKind::OrderMask(1u8 << (*value as u8))
        }
        NumForm::LitSet(values)
            if !values.is_empty()
                && values
                    .iter()
                    .all(|value| (0..=MAX_FAST_BOND_ORDER).contains(value)) =>
        {
            let mut mask = 0u8;
            for &value in values.iter() {
                mask |= 1u8 << (value as u8);
            }
            BondFastKind::OrderMask(mask)
        }
        _ => BondFastKind::General,
    }
}

fn build_incidence_node_classes(
    incidence: &IncidenceGraph,
    atom_class_of: &[u32],
    atom_class_count: usize,
) -> (Vec<u32>, usize) {
    let node_count = incidence.node_count();
    let mut node_classes = Vec::with_capacity(node_count);
    node_classes.extend_from_slice(atom_class_of);
    let mut next_class = atom_class_count;

    let overlay_kinds = [
        EntityKind::DativeBond,
        EntityKind::AromaticSystem,
        EntityKind::MulticenterBond,
        EntityKind::NoncovalentBond,
    ];
    for kind in overlay_kinds {
        let count = incidence.node_count_of(kind);
        if count > 0 {
            let class_id = next_class as u32;
            next_class += 1;
            node_classes.resize(node_classes.len() + count, class_id);
        }
    }
    debug_assert_eq!(node_classes.len(), node_count);
    (node_classes, next_class)
}

/// Shared lazy constraint-satisfaction caches and atom/bond matching helpers used by both
/// `GraphAndOverlays` and `Incidence` predicates.
struct EntityMatcher<'a> {
    pattern: &'a PreparedSubstructurePattern,
    host: &'a PreparedSubstructureHostInner,
    host_rings: Option<&'a RingSet>,
    /// `0 = uncached`, `1 = false`, `2 = true`.
    atom_constraint_cache: Vec<u8>,
    bond_constraint_cache: Vec<u8>,
}

impl<'a> EntityMatcher<'a> {
    fn new(
        pattern: &'a PreparedSubstructurePattern,
        host: &'a PreparedSubstructureHostInner,
        host_rings: Option<&'a RingSet>,
    ) -> Self {
        Self {
            pattern,
            host,
            host_rings,
            atom_constraint_cache: Vec::new(),
            bond_constraint_cache: Vec::new(),
        }
    }

    #[inline]
    fn match_atom_class(&mut self, class_id: usize, host_atom: AtomId) -> bool {
        let cls = &self.pattern.atom_classes[class_id];
        let pat_form = self.pattern.pattern.atom(cls.representative).attributes();
        let host_form = self.host.molecule.atom(host_atom).attributes();
        if !atom_fields_match(pat_form, host_form) {
            return false;
        }
        let Some(slot) = cls.constraint_slot else {
            return true;
        };
        let host_atom_count = self.host.molecule.atoms().count();
        if self.atom_constraint_cache.is_empty() {
            self.atom_constraint_cache =
                vec![0u8; self.pattern.constrained_atom_class_count * host_atom_count];
        }
        let idx = slot * host_atom_count + host_atom.index();
        match self.atom_constraint_cache[idx] {
            1 => false,
            2 => true,
            _ => {
                let mut reading = self.host.molecule.atom(host_atom).constraints();
                if let Some(rings) = self.host_rings {
                    reading = reading.with_rings(rings);
                }
                let ok = reading.satisfies(&pat_form.constraints);
                self.atom_constraint_cache[idx] = if ok { 2 } else { 1 };
                ok
            }
        }
    }

    #[inline]
    fn match_bond_class(&mut self, class_id: usize, host_bond: BondId) -> bool {
        let cls = &self.pattern.bond_classes[class_id];
        if self.host.all_bonds_fields_satisfiable {
            match cls.fast_kind {
                BondFastKind::Undetermined => return true,
                BondFastKind::OrderMask(mask) if self.host.all_bonds_fast_lit_order => {
                    return (mask & (1u8 << self.host.bond_orders[host_bond.index()])) != 0;
                }
                _ => {}
            }
        }
        let pat_form = self.pattern.pattern.bond(cls.representative).attributes();
        let host_form = self.host.molecule.bond(host_bond).attributes();
        if !pat_form.inherent_matches(host_form) {
            return false;
        }
        let Some(slot) = cls.constraint_slot else {
            return true;
        };
        let host_bond_count = self.host.molecule.bonds().count();
        if self.bond_constraint_cache.is_empty() {
            self.bond_constraint_cache =
                vec![0u8; self.pattern.constrained_bond_class_count * host_bond_count];
        }
        let idx = slot * host_bond_count + host_bond.index();
        match self.bond_constraint_cache[idx] {
            1 => false,
            2 => true,
            _ => {
                let mut reading = self.host.molecule.bond(host_bond).constraints();
                if let Some(rings) = self.host_rings {
                    reading = reading.with_rings(rings);
                }
                let ok = reading.satisfies(&pat_form.constraints);
                self.bond_constraint_cache[idx] = if ok { 2 } else { 1 };
                ok
            }
        }
    }

    #[inline]
    fn atom_candidates_u64(&mut self, class_id: usize, eligible: u64) -> u64 {
        if eligible == 0 {
            return 0;
        }
        let fast_kind = self.pattern.atom_classes[class_id].fast_kind;
        match fast_kind {
            AtomClassFastKind::Any => {
                if self.host.all_atoms_fields_satisfiable {
                    return eligible;
                }
                self.probe_atom_u64(class_id, eligible)
            }
            AtomClassFastKind::LitElementOnly(z) => {
                let lit_mask = self.host.element_mask_u64(z);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched | self.probe_atom_u64(class_id, eligible & self.host.non_lit_u64())
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_u64());
                    self.probe_atom_u64(class_id, narrowed)
                }
            }
            AtomClassFastKind::ElementSetOnly(allowed) => {
                let lit_mask = self.host.element_set_mask_u64(allowed);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched | self.probe_atom_u64(class_id, eligible & self.host.non_lit_u64())
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_u64());
                    self.probe_atom_u64(class_id, narrowed)
                }
            }
            AtomClassFastKind::Filtered { element_mask } => {
                let narrowed = match element_mask {
                    Some(allowed) => {
                        eligible
                            & (self.host.element_set_mask_u64(allowed) | self.host.non_lit_u64())
                    }
                    None => eligible,
                };
                self.probe_atom_u64(class_id, narrowed)
            }
        }
    }

    #[inline]
    fn atom_candidates_u128(&mut self, class_id: usize, eligible: u128) -> u128 {
        if eligible == 0 {
            return 0;
        }
        let fast_kind = self.pattern.atom_classes[class_id].fast_kind;
        match fast_kind {
            AtomClassFastKind::Any => {
                if self.host.all_atoms_fields_satisfiable {
                    return eligible;
                }
                self.probe_atom_u128(class_id, eligible)
            }
            AtomClassFastKind::LitElementOnly(z) => {
                let lit_mask = self.host.element_mask_u128(z);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched
                            | self.probe_atom_u128(class_id, eligible & self.host.non_lit_u128())
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_u128());
                    self.probe_atom_u128(class_id, narrowed)
                }
            }
            AtomClassFastKind::ElementSetOnly(allowed) => {
                let lit_mask = self.host.element_set_mask_u128(allowed);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched
                            | self.probe_atom_u128(class_id, eligible & self.host.non_lit_u128())
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_u128());
                    self.probe_atom_u128(class_id, narrowed)
                }
            }
            AtomClassFastKind::Filtered { element_mask } => {
                let narrowed = match element_mask {
                    Some(allowed) => {
                        eligible
                            & (self.host.element_set_mask_u128(allowed) | self.host.non_lit_u128())
                    }
                    None => eligible,
                };
                self.probe_atom_u128(class_id, narrowed)
            }
        }
    }

    #[inline]
    fn atom_candidates_word(&mut self, class_id: usize, word_idx: usize, eligible: u64) -> u64 {
        if eligible == 0 {
            return 0;
        }
        let fast_kind = self.pattern.atom_classes[class_id].fast_kind;
        match fast_kind {
            AtomClassFastKind::Any => {
                if self.host.all_atoms_fields_satisfiable {
                    return eligible;
                }
                self.probe_atom_word(class_id, word_idx, eligible)
            }
            AtomClassFastKind::LitElementOnly(z) => {
                let lit_mask = self.host.element_word(z, word_idx);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched
                            | self.probe_atom_word(
                                class_id,
                                word_idx,
                                eligible & self.host.non_lit_word(word_idx),
                            )
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_word(word_idx));
                    self.probe_atom_word(class_id, word_idx, narrowed)
                }
            }
            AtomClassFastKind::ElementSetOnly(allowed) => {
                let lit_mask = self.host.element_set_word(allowed, word_idx);
                if self.host.all_atoms_fields_satisfiable {
                    let matched = eligible & lit_mask;
                    if self.host.all_atoms_lit_element {
                        matched
                    } else {
                        matched
                            | self.probe_atom_word(
                                class_id,
                                word_idx,
                                eligible & self.host.non_lit_word(word_idx),
                            )
                    }
                } else {
                    let narrowed = eligible & (lit_mask | self.host.non_lit_word(word_idx));
                    self.probe_atom_word(class_id, word_idx, narrowed)
                }
            }
            AtomClassFastKind::Filtered { element_mask } => {
                let narrowed = match element_mask {
                    Some(allowed) => {
                        eligible
                            & (self.host.element_set_word(allowed, word_idx)
                                | self.host.non_lit_word(word_idx))
                    }
                    None => eligible,
                };
                self.probe_atom_word(class_id, word_idx, narrowed)
            }
        }
    }

    #[inline]
    fn probe_atom_u64(&mut self, class_id: usize, mut remaining: u64) -> u64 {
        let mut mask = 0u64;
        while remaining != 0 {
            let target = remaining.trailing_zeros();
            remaining &= remaining - 1;
            if self.match_atom_class(class_id, AtomId(target)) {
                mask |= 1u64 << target;
            }
        }
        mask
    }

    #[inline]
    fn probe_atom_u128(&mut self, class_id: usize, mut remaining: u128) -> u128 {
        let mut mask = 0u128;
        while remaining != 0 {
            let target = remaining.trailing_zeros();
            remaining &= remaining - 1;
            if self.match_atom_class(class_id, AtomId(target)) {
                mask |= 1u128 << target;
            }
        }
        mask
    }

    #[inline]
    fn probe_atom_word(&mut self, class_id: usize, word_idx: usize, mut remaining: u64) -> u64 {
        let mut mask = 0u64;
        let base = (word_idx * 64) as u32;
        while remaining != 0 {
            let bit = remaining.trailing_zeros();
            remaining &= remaining - 1;
            if self.match_atom_class(class_id, AtomId(base + bit)) {
                mask |= 1u64 << bit;
            }
        }
        mask
    }
}

struct GraphSubstructurePredicate<'a> {
    matcher: EntityMatcher<'a>,
}

impl<'a> GraphSubstructurePredicate<'a> {
    fn new(
        pattern: &'a PreparedSubstructurePattern,
        host: &'a PreparedSubstructureHostInner,
        host_rings: Option<&'a RingSet>,
    ) -> Self {
        Self {
            matcher: EntityMatcher::new(pattern, host, host_rings),
        }
    }
}

impl SubgraphIsomorphismPredicate for GraphSubstructurePredicate<'_> {
    #[inline]
    fn match_node(&mut self, query_node: NodeId, target_node: NodeId) -> bool {
        let class_id = self.matcher.pattern.atom_class_of[query_node.index()] as usize;
        self.matcher
            .match_atom_class(class_id, AtomId::from(target_node))
    }

    #[inline]
    fn match_edge(&mut self, query_edge: EdgeId, target_edge: EdgeId) -> bool {
        let class_id = self.matcher.pattern.bond_class_of[query_edge.index()] as usize;
        self.matcher
            .match_bond_class(class_id, BondId::from(target_edge))
    }

    #[inline]
    fn all_edges_undetermined(&self) -> bool {
        self.matcher.pattern.all_bonds_undetermined
            && self.matcher.host.all_bonds_fields_satisfiable
    }

    #[inline]
    fn edge_is_undetermined(&self, query_edge: EdgeId) -> bool {
        let class_id = self.matcher.pattern.bond_class_of[query_edge.index()] as usize;
        self.matcher.host.all_bonds_fields_satisfiable
            && matches!(
                self.matcher.pattern.bond_classes[class_id].fast_kind,
                BondFastKind::Undetermined
            )
    }

    #[inline]
    fn query_node_class_count(&self) -> Option<usize> {
        Some(self.matcher.pattern.atom_classes.len())
    }

    #[inline]
    fn query_node_class(&self, query_node: NodeId) -> usize {
        self.matcher.pattern.atom_class_of[query_node.index()] as usize
    }

    #[inline]
    fn node_candidates_u64(&mut self, query_node: NodeId, eligible: u64) -> u64 {
        let class_id = self.matcher.pattern.atom_class_of[query_node.index()] as usize;
        self.matcher.atom_candidates_u64(class_id, eligible)
    }

    #[inline]
    fn node_candidates_u128(&mut self, query_node: NodeId, eligible: u128) -> u128 {
        let class_id = self.matcher.pattern.atom_class_of[query_node.index()] as usize;
        self.matcher.atom_candidates_u128(class_id, eligible)
    }

    fn fill_node_candidates_words(
        &mut self,
        query_node: NodeId,
        eligible: &[u64],
        out: &mut [u64],
    ) {
        let class_id = self.matcher.pattern.atom_class_of[query_node.index()] as usize;
        let len = eligible.len().min(out.len());
        for word_idx in 0..len {
            out[word_idx] =
                self.matcher
                    .atom_candidates_word(class_id, word_idx, eligible[word_idx]);
        }
        out[len..].fill(0);
    }

    #[inline]
    fn edge_neighbors_u64(&mut self, query_edge: EdgeId, target_node: NodeId) -> Option<u64> {
        let class_id = self.matcher.pattern.bond_class_of[query_edge.index()] as usize;
        match self.matcher.pattern.bond_classes[class_id].fast_kind {
            BondFastKind::OrderMask(orders_mask) => self
                .matcher
                .host
                .bond_order_neighbors_u64(orders_mask, target_node),
            BondFastKind::Undetermined | BondFastKind::General => None,
        }
    }

    #[inline]
    fn edge_neighbors_u128(&mut self, query_edge: EdgeId, target_node: NodeId) -> Option<u128> {
        let class_id = self.matcher.pattern.bond_class_of[query_edge.index()] as usize;
        match self.matcher.pattern.bond_classes[class_id].fast_kind {
            BondFastKind::OrderMask(orders_mask) => self
                .matcher
                .host
                .bond_order_neighbors_u128(orders_mask, target_node),
            BondFastKind::Undetermined | BondFastKind::General => None,
        }
    }
}

struct IncidenceSubstructurePredicate<'a> {
    matcher: EntityMatcher<'a>,
    pattern_incidence: &'a IncidenceGraph,
    pattern_incidence_electrons: &'a [IncidenceElectron],
    node_classes: &'a [u32],
    node_class_count: usize,
    host_incidence: &'a PreparedIncidenceHost,
}

impl<'a> IncidenceSubstructurePredicate<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        pattern: &'a PreparedSubstructurePattern,
        pattern_incidence: &'a IncidenceGraph,
        pattern_incidence_electrons: &'a [IncidenceElectron],
        node_classes: &'a [u32],
        node_class_count: usize,
        host: &'a PreparedSubstructureHostInner,
        host_incidence: &'a PreparedIncidenceHost,
        host_rings: Option<&'a RingSet>,
    ) -> Self {
        Self {
            matcher: EntityMatcher::new(pattern, host, host_rings),
            pattern_incidence,
            pattern_incidence_electrons,
            node_classes,
            node_class_count,
            host_incidence,
        }
    }
}

impl SubgraphIsomorphismPredicate for IncidenceSubstructurePredicate<'_> {
    #[inline]
    fn match_node(&mut self, query_node: NodeId, target_node: NodeId) -> bool {
        match (
            self.pattern_incidence
                .entity(IncidenceNodeId::from(query_node)),
            self.host_incidence
                .incidence
                .entity(IncidenceNodeId::from(target_node)),
        ) {
            (Entity::Atom(pa), Entity::Atom(ha)) => {
                let class_id = self.matcher.pattern.atom_class_of[pa.index()] as usize;
                self.matcher.match_atom_class(class_id, ha)
            }
            (pe, he) => pe.kind() == he.kind(),
        }
    }

    #[inline]
    fn match_edge(&mut self, query_edge: EdgeId, target_edge: EdgeId) -> bool {
        let q_edge = IncidenceEdgeId::from(query_edge);
        let t_edge = IncidenceEdgeId::from(target_edge);
        match (
            self.pattern_incidence.edge(q_edge),
            self.host_incidence.incidence.edge(t_edge),
        ) {
            (IncidenceEdge::Bond(pb), IncidenceEdge::Bond(hb)) => {
                let class_id = self.matcher.pattern.bond_class_of[pb.index()] as usize;
                self.matcher.match_bond_class(class_id, hb)
            }
            (IncidenceEdge::Incidence(pi), IncidenceEdge::Incidence(hi)) => {
                if pi != hi {
                    return false;
                }
                let q_idx = self
                    .pattern_incidence
                    .overlay_incidence_index(q_edge)
                    .expect("overlay edge has incidence index");
                let t_idx = self
                    .host_incidence
                    .incidence
                    .overlay_incidence_index(t_edge)
                    .expect("overlay edge has incidence index");
                incidence_electrons_match(
                    self.pattern_incidence_electrons[q_idx],
                    self.host_incidence.incidence_electrons[t_idx],
                )
            }
            _ => false,
        }
    }

    #[inline]
    fn all_edges_undetermined(&self) -> bool {
        self.pattern_incidence.incidence_count() == 0
            && self.matcher.pattern.all_bonds_undetermined
            && self.matcher.host.all_bonds_fields_satisfiable
    }

    #[inline]
    fn edge_is_undetermined(&self, query_edge: EdgeId) -> bool {
        match self
            .pattern_incidence
            .edge(IncidenceEdgeId::from(query_edge))
        {
            IncidenceEdge::Bond(pb) => {
                let class_id = self.matcher.pattern.bond_class_of[pb.index()] as usize;
                self.matcher.host.all_bonds_fields_satisfiable
                    && matches!(
                        self.matcher.pattern.bond_classes[class_id].fast_kind,
                        BondFastKind::Undetermined
                    )
            }
            IncidenceEdge::Incidence(_) => false,
        }
    }

    #[inline]
    fn query_node_class_count(&self) -> Option<usize> {
        Some(self.node_class_count)
    }

    #[inline]
    fn query_node_class(&self, query_node: NodeId) -> usize {
        self.node_classes[query_node.index()] as usize
    }

    fn node_candidates_u64(&mut self, query_node: NodeId, eligible: u64) -> u64 {
        match self
            .pattern_incidence
            .entity(IncidenceNodeId::from(query_node))
        {
            Entity::Atom(pa) => {
                let (start, end) = self.host_incidence.kind_range(EntityKind::Atom);
                let atom_eligible = eligible & range_mask_u64(start, end);
                let class_id = self.matcher.pattern.atom_class_of[pa.index()] as usize;
                self.matcher.atom_candidates_u64(class_id, atom_eligible)
            }
            entity => {
                let (start, end) = self.host_incidence.kind_range(entity.kind());
                eligible & range_mask_u64(start, end)
            }
        }
    }

    fn node_candidates_u128(&mut self, query_node: NodeId, eligible: u128) -> u128 {
        match self
            .pattern_incidence
            .entity(IncidenceNodeId::from(query_node))
        {
            Entity::Atom(pa) => {
                let (start, end) = self.host_incidence.kind_range(EntityKind::Atom);
                let atom_eligible = eligible & range_mask_u128(start, end);
                let class_id = self.matcher.pattern.atom_class_of[pa.index()] as usize;
                self.matcher.atom_candidates_u128(class_id, atom_eligible)
            }
            entity => {
                let (start, end) = self.host_incidence.kind_range(entity.kind());
                eligible & range_mask_u128(start, end)
            }
        }
    }

    fn fill_node_candidates_words(
        &mut self,
        query_node: NodeId,
        eligible: &[u64],
        out: &mut [u64],
    ) {
        let len = eligible.len().min(out.len());
        match self
            .pattern_incidence
            .entity(IncidenceNodeId::from(query_node))
        {
            Entity::Atom(pa) => {
                let (start, end) = self.host_incidence.kind_range(EntityKind::Atom);
                let class_id = self.matcher.pattern.atom_class_of[pa.index()] as usize;
                for word_idx in 0..len {
                    let atom_eligible = eligible[word_idx] & range_mask_word(start, end, word_idx);
                    out[word_idx] =
                        self.matcher
                            .atom_candidates_word(class_id, word_idx, atom_eligible);
                }
            }
            entity => {
                let (start, end) = self.host_incidence.kind_range(entity.kind());
                for word_idx in 0..len {
                    out[word_idx] = eligible[word_idx] & range_mask_word(start, end, word_idx);
                }
            }
        }
        out[len..].fill(0);
    }

    #[inline]
    fn edge_neighbors_u64(&mut self, query_edge: EdgeId, target_node: NodeId) -> Option<u64> {
        let IncidenceEdge::Bond(pb) = self
            .pattern_incidence
            .edge(IncidenceEdgeId::from(query_edge))
        else {
            return None;
        };
        let class_id = self.matcher.pattern.bond_class_of[pb.index()] as usize;
        match self.matcher.pattern.bond_classes[class_id].fast_kind {
            BondFastKind::OrderMask(orders_mask) => self
                .matcher
                .host
                .bond_order_neighbors_u64(orders_mask, target_node),
            BondFastKind::Undetermined | BondFastKind::General => None,
        }
    }

    #[inline]
    fn edge_neighbors_u128(&mut self, query_edge: EdgeId, target_node: NodeId) -> Option<u128> {
        let IncidenceEdge::Bond(pb) = self
            .pattern_incidence
            .edge(IncidenceEdgeId::from(query_edge))
        else {
            return None;
        };
        let class_id = self.matcher.pattern.bond_class_of[pb.index()] as usize;
        match self.matcher.pattern.bond_classes[class_id].fast_kind {
            BondFastKind::OrderMask(orders_mask) => self
                .matcher
                .host
                .bond_order_neighbors_u128(orders_mask, target_node),
            BondFastKind::Undetermined | BondFastKind::General => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeSet, VecDeque};
    use std::ops::ControlFlow;
    use std::panic::{catch_unwind, AssertUnwindSafe};
    use std::ptr;
    use std::sync::Arc;

    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use strum::VariantArray;
    use umol_chem::element::Element;
    use umol_graph_core::SubgraphIsomorphismAlgorithm::{BitsetRi, Glasgow, RayKirsch, Vf2Rdkit};
    use umol_graph_core::{
        AutomorphismAlgorithm, NodeId, RelevantCycleEnumerationAlgorithm,
        SubgraphIsomorphismAlgorithm,
    };

    use super::{
        DescriptionLevel, IncidenceLevel, PreparedSubstructureHost, PreparedSubstructurePattern,
    };
    use crate::ir::substructure::SubstructureMatchAlgorithm::{GraphAndOverlays, Incidence};
    use crate::ir::substructure::{SubstructureMatchAlgorithm, SubstructureMatchConfig};
    use crate::ir::{
        ArithExpr, AromaticSystemConstraintForm, AromaticSystemForm, AromaticSystemId,
        AtomConstraintForm, AtomDelta, AtomFieldChange, AtomForm, AtomId, BondConstraintForm,
        BondDelta, BondForm, BondId, BooleanForm, Constraint, DativeBondConstraintForm,
        DativeBondId, Delta, Deltas, ElectronCountsForm, ElementForm, Molecule, MoleculeConstraint,
        MoleculeCorrespondence, MoleculeEntries, MulticenterBondConstraintForm, MulticenterBondId,
        NoncovalentBondConstraintForm, NoncovalentBondId, NumForm, PathExpr, PredExpr,
        PreparedReaction, Reaction, RelOp, RelationalConstraint, RingScope,
        StereoAtomConstraintForm, StereoAtomId, StereoBondConstraintForm, StereoBondId, StereoKind,
        Stereogenicity, StereogenicityForm, UnpairedElectronsForm,
    };
    use crate::mol_dsl;

    const SUBISO_ALGS: [SubgraphIsomorphismAlgorithm; 4] = [Vf2Rdkit, RayKirsch, BitsetRi, Glasgow];
    const STRATEGIES: [SubstructureMatchAlgorithm; 2] = [GraphAndOverlays, Incidence];

    fn group_closure(node_count: usize, generators: &[Vec<NodeId>]) -> Vec<Vec<usize>> {
        let identity: Vec<usize> = (0..node_count).collect();
        let mut seen = BTreeSet::new();
        let mut queue = VecDeque::new();
        seen.insert(identity.clone());
        queue.push_back(identity);
        while let Some(cur) = queue.pop_front() {
            for generator in generators {
                let next: Vec<usize> = cur.iter().map(|&v| generator[v].index()).collect();
                if seen.insert(next.clone()) {
                    queue.push_back(next);
                }
            }
        }
        seen.into_iter().collect()
    }

    fn orbit_set(
        all_embeddings: &[Vec<AtomId>],
        q_group: &[Vec<usize>],
        h_group: &[Vec<usize>],
    ) -> BTreeSet<Vec<Vec<AtomId>>> {
        let mut orbits = BTreeSet::new();
        for embedding in all_embeddings {
            let mut orbit = BTreeSet::new();
            for q_perm in q_group {
                for h_perm in h_group {
                    let mapped: Vec<AtomId> = q_perm
                        .iter()
                        .map(|&q| AtomId(h_perm[embedding[q].index()] as u32))
                        .collect();
                    orbit.insert(mapped);
                }
            }
            orbits.insert(orbit.into_iter().collect());
        }
        orbits
    }

    fn embedding_vectors(matches: &[MoleculeCorrespondence]) -> Vec<Vec<AtomId>> {
        let mut out: Vec<Vec<AtomId>> = matches
            .iter()
            .map(|c| {
                c.atoms()
                    .matched_pairs()
                    .iter()
                    .map(|&(_, host)| host)
                    .collect()
            })
            .collect();
        out.sort();
        out
    }

    #[rstest]
    fn test_prepared_substructure_host_new() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<PreparedSubstructureHost>();

        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let mut source = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#);
            let prepared = PreparedSubstructureHost::new(&source);
            let cloned = prepared.clone();

            // Mutating the source molecule must not affect the prepared host snapshot.
            source.atom_mut(AtomId(2)).attributes_mut().element = ElementForm::Lit(Element::N);
            assert_eq!(prepared.molecule().atoms().count(), 3);
            assert_eq!(
                prepared.molecule().atom(AtomId(2)).attributes().element,
                ElementForm::Lit(Element::O)
            );
            assert_eq!(cloned.molecule(), prepared.molecule());

            // Lazy caches start empty until explicitly needed.
            assert!(!prepared.has_cached_incidence());
            assert!(!prepared.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));
            assert!(!prepared.has_cached_components());
            assert!(!prepared.has_cached_symmetry());

            // Plain GraphAndOverlays matching populates none of the lazy caches.
            let pat = PreparedSubstructurePattern::new(
                &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
                SubstructureMatchConfig {
                    match_algorithm: GraphAndOverlays,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                },
            );
            assert_eq!(pat.count_matches_in_host(&prepared), 1);
            assert!(!prepared.has_cached_incidence());
            assert!(!prepared.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));
            assert!(!prepared.has_cached_components());
            assert!(!prepared.has_cached_symmetry());

            // Single-bond path constraint does not populate the component cache.
            let bond_path_pat = PreparedSubstructurePattern::new(
                &mol_dsl!(
                    r#"{:atoms ["C" "O"] :bonds [] :constraints [{:path {:start 0 :end 1 :expr {:bond "*"}}}]}"#
                ),
                SubstructureMatchConfig {
                    match_algorithm: GraphAndOverlays,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                },
            );
            assert_eq!(bond_path_pat.count_matches_in_host(&prepared), 1);
            assert!(!prepared.has_cached_components());
            assert!(!prepared.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));

            // Repeat path constraint populates only the component cache (and shares it with clones).
            let repeat_path_pat = PreparedSubstructurePattern::new(
                &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [] :constraints [{:intramolecular [0 1]}]}"#),
                SubstructureMatchConfig {
                    match_algorithm: GraphAndOverlays,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                },
            );
            assert_eq!(repeat_path_pat.count_matches_in_host(&prepared), 2);
            assert!(prepared.has_cached_components());
            assert!(cloned.has_cached_components());
            assert!(!prepared.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));
            assert!(!prepared.has_cached_incidence());
            assert!(!prepared.has_cached_symmetry());

            // Ring constraint populates only the ring cache (and shares it with clones).
            let ring_pat = PreparedSubstructurePattern::new(
                &mol_dsl!(r#"{:atoms ["C#R0"] :bonds []}"#),
                SubstructureMatchConfig {
                    match_algorithm: GraphAndOverlays,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                },
            );
            assert_eq!(ring_pat.count_matches_in_host(&prepared), 2);
            assert!(prepared.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));
            assert!(cloned.has_cached_rings(RelevantCycleEnumerationAlgorithm::Vismara));
            assert!(!prepared.has_cached_incidence());
            assert!(!prepared.has_cached_symmetry());

            let sym_pat = PreparedSubstructurePattern::new(
                &mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
                SubstructureMatchConfig {
                    match_algorithm: GraphAndOverlays,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: true,
                },
            );
            assert_eq!(sym_pat.count_matches_in_host(&prepared), 2);
            assert!(prepared.has_cached_symmetry());
            assert!(cloned.has_cached_symmetry());
            assert!(!prepared.has_cached_incidence());

            // Incidence matching populates the incidence cache.
            let inc_pat = PreparedSubstructurePattern::new(
                &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
                SubstructureMatchConfig {
                    match_algorithm: Incidence,
                    subgraph_isomorphism_algorithm: BitsetRi,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                },
            );
            assert_eq!(inc_pat.count_matches_in_host(&prepared), 1);
            assert!(prepared.has_cached_incidence());
        }
    }

    #[rstest]
    fn test_prepared_substructure_host_symmetry_cache() {
        let ring = mol_dsl!(
            r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#
        );
        let two_rings = Molecule::combine_all([&ring, &ring]);
        for &first in AutomorphismAlgorithm::VARIANTS {
            let host = PreparedSubstructureHost::new(&two_rings);
            let cloned = host.clone();
            assert!(Arc::ptr_eq(&host.inner, &cloned.inner));

            let trivial = host.trivial_symmetry();
            assert!(trivial.is_trivial());
            assert_eq!(trivial.atom_count(), 6);
            assert!(!host.has_cached_incidence());
            assert!(!host.has_cached_symmetry());

            let with_trivial = host.clone().with_symmetry(trivial);
            assert!(Arc::ptr_eq(&host.inner, &with_trivial.inner));
            assert!(with_trivial.symmetry(first).is_trivial());
            assert!(with_trivial.trivial_symmetry().is_trivial());

            let config = SubstructureMatchConfig {
                match_algorithm: GraphAndOverlays,
                subgraph_isomorphism_algorithm: BitsetRi,
                relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                automorphism_algorithm: first,
                reduce_pattern_symmetry: false,
                reduce_host_symmetry: true,
            };
            let pattern = PreparedSubstructurePattern::new(&ring, config);
            assert_eq!(pattern.count_matches_in_host(&with_trivial), 12);
            assert!(!host.has_cached_symmetry());
            assert!(!host.has_cached_incidence());

            let symmetry = host.symmetry(first);
            assert!(!symmetry.is_trivial());
            assert_eq!(symmetry.atom_count(), 6);
            assert!(host.has_cached_symmetry());
            assert!(cloned.has_cached_symmetry());
            assert!(with_trivial.has_cached_symmetry());
            assert!(!host.has_cached_incidence());

            let target = symmetry.incidence_target_symmetry().unwrap();
            for match_algorithm in STRATEGIES {
                for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
                    let pattern = PreparedSubstructurePattern::new(
                        &ring,
                        SubstructureMatchConfig {
                            match_algorithm,
                            automorphism_algorithm,
                            ..config
                        },
                    );
                    assert_eq!(pattern.count_matches_in_host(&cloned), 1);
                    assert_eq!(pattern.count_matches_in_host(&with_trivial), 12);
                    assert!(with_trivial.symmetry(automorphism_algorithm).is_trivial());
                    let reused = cloned.symmetry(automorphism_algorithm);
                    assert!(ptr::eq(target, reused.incidence_target_symmetry().unwrap()));
                }
                assert_eq!(host.has_cached_incidence(), match_algorithm == Incidence);
                assert_eq!(cloned.has_cached_incidence(), match_algorithm == Incidence);
            }

            let replaced = with_trivial.with_symmetry(symmetry);
            assert!(!replaced.symmetry(first).is_trivial());
            assert!(!host.symmetry(first).is_trivial());
        }
    }

    #[rstest]
    #[case::three_copies_plain(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        vec![AtomId(0)],
        (2, 2)
    )]
    #[case::three_ethanes_symmetric_pattern(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        vec![AtomId(0), AtomId(1)],
        (3, 2)
    )]
    #[case::dative_bond_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        vec![AtomId(0)],
        (2, 2)
    )]
    #[case::aromatic_system_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#),
        vec![AtomId(0), AtomId(1)],
        (7, 2)
    )]
    #[case::multicenter_bond_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
        vec![AtomId(0)],
        (3, 2)
    )]
    #[case::noncovalent_bond_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        vec![AtomId(0)],
        (2, 2)
    )]
    #[case::stereo_atom_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
            &mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
            &mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "F" "Cl"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
        vec![AtomId(0)],
        (2, 2)
    )]
    #[case::stereo_bond_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C #h1" "C #h1" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct0"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C #h1" "C #h1" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct0"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C #h1" "C #h1" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct0"}]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "C #h1" "C #h1" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]] :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 [:h 2]] :attrs "Ct0"}]}"#),
        vec![AtomId(0)],
        (3, 2)
    )]
    #[case::molecule_level_path_constraint(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        ]),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:intramolecular [0 1]}]}"#),
        vec![AtomId(0)],
        (3, 2)
    )]
    fn test_prepared_substructure_host_with_symmetry_parity(
        #[case] host: Molecule,
        #[case] pattern: Molecule,
        #[case] fixed: Vec<AtomId>,
        #[case] expected_stabilized_counts: (u64, u64),
    ) {
        let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];
        let trivial_h = vec![(0..host.atoms().count()).collect::<Vec<_>>()];

        let all_embeddings = embedding_vectors(&pattern.substructure_matches(
            &host,
            SubstructureMatchConfig {
                match_algorithm: GraphAndOverlays,
                subgraph_isomorphism_algorithm: BitsetRi,
                relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                reduce_pattern_symmetry: false,
                reduce_host_symmetry: false,
            },
        ));

        let modes = [
            (false, expected_stabilized_counts.0),
            (true, expected_stabilized_counts.1),
        ];
        let mut baselines = modes.map(|_| STRATEGIES.map(|_| None));
        for &auto_alg in AutomorphismAlgorithm::VARIANTS {
            let base_host = PreparedSubstructureHost::new(&host);
            let q_gens = pattern.proper_generators(
                DescriptionLevel::Full,
                IncidenceLevel::Topology,
                auto_alg,
            );
            let h_gens = host.proper_generators(
                DescriptionLevel::Structure,
                IncidenceLevel::Topology,
                auto_alg,
            );
            let q_group = group_closure(pattern.atoms().count(), q_gens.as_raw());
            let h_group = group_closure(host.atoms().count(), h_gens.as_raw());
            let h_stab_group: Vec<Vec<usize>> = h_group
                .iter()
                .filter(|perm| fixed.iter().all(|atom| perm[atom.index()] == atom.index()))
                .cloned()
                .collect();
            let stabilized_sym = base_host
                .symmetry(auto_alg)
                .stabilize(&fixed)
                .expect("fixed atoms are in range");
            let host_with_stab = base_host.clone().with_symmetry(stabilized_sym);
            let host_with_trivial = base_host
                .clone()
                .with_symmetry(base_host.trivial_symmetry());

            for ((red_q, expected_count), by_strategy) in modes.into_iter().zip(&mut baselines) {
                let active_q = if red_q { &q_group } else { &trivial_q };
                let expected_orbits = orbit_set(&all_embeddings, active_q, &h_stab_group);
                assert_eq!(expected_orbits.len() as u64, expected_count);
                let unreduced_host_orbits = orbit_set(&all_embeddings, active_q, &trivial_h);
                for (strategy, baseline_reps) in STRATEGIES.into_iter().zip(by_strategy) {
                    for subiso in SUBISO_ALGS {
                        let config_red_h = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: true,
                        };
                        let pat_red_h = PreparedSubstructurePattern::new(&pattern, config_red_h);

                        let matches = pat_red_h.matches_in_host(&host_with_stab);
                        let reps = embedding_vectors(&matches);
                        let count = pat_red_h.count_matches_in_host(&host_with_stab);
                        let has = pat_red_h.has_match_in_host(&host_with_stab);
                        let first = pat_red_h.first_match_in_host(&host_with_stab);

                        let mut visited_matches = Vec::new();
                        let flow_m: ControlFlow<()> =
                            pat_red_h.visit_matches_in_host(&host_with_stab, |corr| {
                                visited_matches.push(corr);
                                ControlFlow::Continue(())
                            });
                        assert_eq!(flow_m, ControlFlow::Continue(()));
                        assert_eq!(visited_matches, matches);

                        let mut visited_embs = Vec::new();
                        let flow_e: ControlFlow<()> =
                            pat_red_h.visit_embeddings_in_host(&host_with_stab, |emb| {
                                visited_embs.push(emb.to_vec());
                                ControlFlow::Continue(())
                            });
                        assert_eq!(flow_e, ControlFlow::Continue(()));
                        visited_embs.sort();
                        assert_eq!(visited_embs, reps);

                        assert_eq!(
                            count, expected_count,
                            "{strategy:?}/{auto_alg:?}/{subiso:?} red_q={red_q}"
                        );
                        assert_eq!(reps.len() as u64, expected_count);
                        assert_eq!(has, expected_count > 0);
                        assert_eq!(first, matches.first().cloned());
                        assert_eq!(
                            orbit_set(&reps, active_q, &h_stab_group),
                            expected_orbits,
                            "{strategy:?}/{auto_alg:?}/{subiso:?} red_q={red_q}"
                        );

                        if let Some(expected_reps) = baseline_reps.as_ref() {
                            assert_eq!(
                                &reps, expected_reps,
                                "{strategy:?}/{auto_alg:?}/{subiso:?} red_q={red_q}"
                            );
                        } else {
                            *baseline_reps = Some(reps);
                        }

                        // `with_symmetry(trivial_symmetry())` reproduces `reduce_host_symmetry:
                        // false`, and `reduce_host_symmetry: false` ignores attached symmetry.
                        let config_no_h = SubstructureMatchConfig {
                            reduce_host_symmetry: false,
                            ..config_red_h
                        };
                        let pat_no_h = PreparedSubstructurePattern::new(&pattern, config_no_h);

                        let unreduced_reps =
                            embedding_vectors(&pat_no_h.matches_in_host(&base_host));
                        let trivial_reps =
                            embedding_vectors(&pat_red_h.matches_in_host(&host_with_trivial));
                        let ignored_override_reps =
                            embedding_vectors(&pat_no_h.matches_in_host(&host_with_stab));

                        assert_eq!(trivial_reps, unreduced_reps);
                        assert_eq!(
                            pat_red_h.count_matches_in_host(&host_with_trivial),
                            unreduced_host_orbits.len() as u64
                        );
                        assert_eq!(ignored_override_reps, unreduced_reps);
                    }
                }
            }
        }
    }

    #[rstest]
    #[case::graph_and_overlays(GraphAndOverlays)]
    #[case::incidence(Incidence)]
    fn test_prepared_substructure_host_with_symmetry_reaction_workflows(
        #[case] strategy: SubstructureMatchAlgorithm,
    ) {
        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let config = SubstructureMatchConfig {
                match_algorithm: strategy,
                subgraph_isomorphism_algorithm: BitsetRi,
                relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                automorphism_algorithm,
                reduce_pattern_symmetry: false,
                reduce_host_symmetry: true,
            };

            // 1. Multi-copy cofactors: 6 copies of C-O + 6 copies of N-S; each step selects 1 orbit
            //    representative, stabilizes touched atoms, and maps symmetry across `tracked_apply_to_host`.
            let co = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
            let ns = mol_dsl!(r#"{:atoms ["N" "S"] :bonds [[0 1 "1"]]}"#);
            let host0_mol =
                Molecule::combine_all([&co, &co, &co, &co, &co, &co, &ns, &ns, &ns, &ns, &ns, &ns]);
            let host0 = PreparedSubstructureHost::new(&host0_mol);
            let g0 = host0.symmetry(automorphism_algorithm);

            let rxn_co = PreparedReaction::new(
                &Reaction::new(
                    co.clone(),
                    Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                        id: AtomId(1),
                        change: AtomFieldChange::Element {
                            old: ElementForm::Lit(Element::O),
                            new: ElementForm::Lit(Element::F),
                        },
                    })]),
                ),
                config,
            )
            .unwrap();
            let rxn_ns = PreparedReaction::new(
                &Reaction::new(
                    ns.clone(),
                    Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                        id: AtomId(1),
                        change: AtomFieldChange::Element {
                            old: ElementForm::Lit(Element::S),
                            new: ElementForm::Lit(Element::Cl),
                        },
                    })]),
                ),
                config,
            )
            .unwrap();

            let step1: Vec<_> = rxn_co
                .tracked_apply_to_host(&host0.clone().with_symmetry(g0.clone()))
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(step1.len(), 1);
            let (m1, corr1) = step1.into_iter().next().unwrap();
            let f1_m1 = m1
                .atoms()
                .iter()
                .find(|a| a.attributes().element == ElementForm::Lit(Element::F))
                .unwrap()
                .id();
            let touched1_o = corr1.atoms().left_of(f1_m1).unwrap();
            let touched1_c = host0_mol
                .atom(touched1_o)
                .neighbors()
                .next()
                .unwrap()
                .atom_id();
            let g1 = g0
                .stabilize(&[touched1_c, touched1_o])
                .unwrap()
                .map(&corr1)
                .unwrap();
            assert!(!g1.is_trivial());

            let host1 = PreparedSubstructureHost::new(&m1).with_symmetry(g1.clone());
            let step2: Vec<_> = rxn_ns
                .tracked_apply_to_host(&host1)
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(step2.len(), 1);
            let (m2, corr2) = step2.into_iter().next().unwrap();
            let cl_m2 = m2
                .atoms()
                .iter()
                .find(|a| a.attributes().element == ElementForm::Lit(Element::Cl))
                .unwrap()
                .id();
            let touched2_s = corr2.atoms().left_of(cl_m2).unwrap();
            let touched2_n = m1.atom(touched2_s).neighbors().next().unwrap().atom_id();
            let g2 = g1
                .stabilize(&[touched2_n, touched2_s])
                .unwrap()
                .map(&corr2)
                .unwrap();
            assert!(!g2.is_trivial());

            let host2 = PreparedSubstructureHost::new(&m2).with_symmetry(g2);
            let step3: Vec<_> = rxn_co
                .tracked_apply_to_host(&host2)
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(step3.len(), 1);
            let (m3, _) = step3.into_iter().next().unwrap();
            assert_eq!(
                m3.atoms()
                    .iter()
                    .filter(|a| a.attributes().element == ElementForm::Lit(Element::F))
                    .count(),
                2
            );
            assert_eq!(
                m3.atoms()
                    .iter()
                    .filter(|a| a.attributes().element == ElementForm::Lit(Element::Cl))
                    .count(),
                1
            );

            // 2. Convergent distinct reactants (`C#h2-F + C#h2-Cl -> 2 C#h2 -> C#h1 + C#h2`):
            //    transporting initial trivial symmetry preserves both distinct provenance spans even
            //    though the intermediate `2 C#h2` molecule has non-trivial full symmetry.
            let conv0_mol =
                mol_dsl!(r#"{:atoms ["C #h2" "F" "C #h2" "Cl"] :bonds [[0 1 "1"] [2 3 "1"]]}"#);
            let conv0 = PreparedSubstructureHost::new(&conv0_mol);
            let conv_g0 = conv0.symmetry(automorphism_algorithm);
            assert!(conv_g0.is_trivial());

            let rxn_rm_f = PreparedReaction::new(
                &Reaction::new(
                    mol_dsl!(r#"{:atoms ["C #h2" "F"] :bonds [[0 1 "1"]]}"#),
                    Deltas::from_iter([
                        Delta::Bond(BondDelta::Remove {
                            id: BondId(0),
                            atoms: [AtomId(0), AtomId(1)],
                            attributes: BondForm::from_order(1),
                        }),
                        Delta::Atom(AtomDelta::Remove {
                            id: AtomId(1),
                            attributes: AtomForm::from_element(Element::F),
                        }),
                    ]),
                ),
                config,
            )
            .unwrap();
            let rxn_rm_cl = PreparedReaction::new(
                &Reaction::new(
                    mol_dsl!(r#"{:atoms ["C #h2" "Cl"] :bonds [[0 1 "1"]]}"#),
                    Deltas::from_iter([
                        Delta::Bond(BondDelta::Remove {
                            id: BondId(0),
                            atoms: [AtomId(0), AtomId(1)],
                            attributes: BondForm::from_order(1),
                        }),
                        Delta::Atom(AtomDelta::Remove {
                            id: AtomId(1),
                            attributes: AtomForm::from_element(Element::Cl),
                        }),
                    ]),
                ),
                config,
            )
            .unwrap();
            let rxn_dehydro = PreparedReaction::new(
                &Reaction::new(
                    mol_dsl!(r#"{:atoms ["C #h2"]}"#),
                    Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                        id: AtomId(0),
                        change: AtomFieldChange::ImplicitHydrogens {
                            old: NumForm::Lit(2),
                            new: NumForm::Lit(1),
                        },
                    })]),
                ),
                config,
            )
            .unwrap();

            let (conv1_mol, conv_c1) = rxn_rm_f
                .tracked_apply_to_host(&conv0.clone().with_symmetry(conv_g0.clone()))
                .next()
                .unwrap()
                .unwrap();
            let conv_g1 = conv_g0.map(&conv_c1).unwrap();
            let (conv2_mol, conv_c2) = rxn_rm_cl
                .tracked_apply_to_host(
                    &PreparedSubstructureHost::new(&conv1_mol).with_symmetry(conv_g1.clone()),
                )
                .next()
                .unwrap()
                .unwrap();
            let conv_g2 = conv_g1.map(&conv_c2).unwrap();
            assert!(conv_g2.is_trivial());

            let conv2_bare = PreparedSubstructureHost::new(&conv2_mol);
            assert!(!conv2_bare.symmetry(automorphism_algorithm).is_trivial());
            let collapsed: Vec<_> = rxn_dehydro
                .tracked_apply_to_host(&conv2_bare)
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(collapsed.len(), 1);

            let preserved: Vec<_> = rxn_dehydro
                .tracked_apply_to_host(&conv2_bare.clone().with_symmetry(conv_g2))
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(preserved.len(), 2);
            let conv_c12 = conv_c1.compose(&conv_c2).unwrap();
            let origins: BTreeSet<AtomId> = preserved
                .iter()
                .map(|(prod, c3)| {
                    let c_h1 = prod
                        .atoms()
                        .iter()
                        .find(|a| a.attributes().implicit_hydrogens == NumForm::Lit(1))
                        .unwrap()
                        .id();
                    let at_conv2 = c3.atoms().left_of(c_h1).unwrap();
                    conv_c12.atoms().left_of(at_conv2).unwrap()
                })
                .collect();
            assert_eq!(origins, BTreeSet::from([AtomId(0), AtomId(2)]));

            // 3. Intra-component symmetric substrate (`HO-CH2-CH2-OH` modified twice): step 1 collapses
            //    both ends to 1 orbit; stabilizing the touched end breaks symmetry for step 2.
            let diol_mol = mol_dsl!(
                r#"{:atoms ["O #h1" "C #h2" "C #h2" "O #h1"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#
            );
            let diol_host = PreparedSubstructureHost::new(&diol_mol);
            let diol_g0 = diol_host.symmetry(automorphism_algorithm);
            assert!(!diol_g0.is_trivial());

            let rxn_deprot = PreparedReaction::new(
                &Reaction::new(
                    mol_dsl!(r#"{:atoms ["O #h1"]}"#),
                    Deltas::from_iter([Delta::Atom(AtomDelta::ModifyField {
                        id: AtomId(0),
                        change: AtomFieldChange::ImplicitHydrogens {
                            old: NumForm::Lit(1),
                            new: NumForm::Lit(0),
                        },
                    })]),
                ),
                config,
            )
            .unwrap();

            let diol_step1: Vec<_> = rxn_deprot
                .tracked_apply_to_host(&diol_host.clone().with_symmetry(diol_g0.clone()))
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(diol_step1.len(), 1);
            let (diol1_mol, diol_c1) = diol_step1.into_iter().next().unwrap();
            let deprot1_m1 = diol1_mol
                .atoms()
                .iter()
                .find(|a| a.attributes().implicit_hydrogens == NumForm::Lit(0))
                .unwrap()
                .id();
            let touched_o = diol_c1.atoms().left_of(deprot1_m1).unwrap();
            let diol_g1 = diol_g0
                .stabilize(&[touched_o])
                .unwrap()
                .map(&diol_c1)
                .unwrap();
            assert!(diol_g1.is_trivial());

            let diol_step2: Vec<_> = rxn_deprot
                .tracked_apply_to_host(
                    &PreparedSubstructureHost::new(&diol1_mol).with_symmetry(diol_g1),
                )
                .collect::<Result<_, _>>()
                .unwrap();
            assert_eq!(diol_step2.len(), 1);
            let (diol2_mol, _) = diol_step2.into_iter().next().unwrap();
            assert_eq!(
                diol2_mol
                    .atoms()
                    .iter()
                    .filter(|a| a.attributes().implicit_hydrogens == NumForm::Lit(0))
                    .count(),
                2
            );
        }
    }

    #[rstest]
    #[case::smaller_atom_count(
        mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["O" "C"] :bonds [[0 1 "1"]]}"#),
        Some(2)
    )]
    #[case::larger_atom_count(
        mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["O" "C"] :bonds [[0 1 "1"]]}"#),
        Some(2)
    )]
    #[case::same_atom_count_mismatched_overlays(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        Some(6)
    )]
    #[case::same_counts_non_automorphism(
        mol_dsl!(r#"{:atoms ["C" "N" "O" "F"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "N"] :bonds [[0 1 "1"]]}"#),
        None
    )]
    fn test_prepared_substructure_host_with_symmetry_mismatched_provenance(
        #[case] target_mol: Molecule,
        #[case] foreign_mol: Molecule,
        #[case] pattern: Molecule,
        #[case] expected_degraded_count: Option<u64>,
    ) {
        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let foreign_sym =
                PreparedSubstructureHost::new(&foreign_mol).symmetry(automorphism_algorithm);
            assert!(!foreign_sym.is_trivial());
            let host = PreparedSubstructureHost::new(&target_mol).with_symmetry(foreign_sym);

            for strategy in STRATEGIES {
                for subiso in SUBISO_ALGS {
                    let pat = PreparedSubstructurePattern::new(
                        &pattern,
                        SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm,
                            reduce_pattern_symmetry: false,
                            reduce_host_symmetry: true,
                        },
                    );
                    let count = pat.count_matches_in_host(&host);
                    let matches = pat.matches_in_host(&host);
                    let has = pat.has_match_in_host(&host);
                    let first = pat.first_match_in_host(&host);
                    let mut emb_count = 0u64;
                    let _: ControlFlow<()> = pat.visit_embeddings_in_host(&host, |_| {
                        emb_count += 1;
                        ControlFlow::Continue(())
                    });
                    let mut match_count = 0u64;
                    let _: ControlFlow<()> = pat.visit_matches_in_host(&host, |_| {
                        match_count += 1;
                        ControlFlow::Continue(())
                    });
                    assert_eq!(matches.len() as u64, count);
                    assert_eq!(emb_count, count);
                    assert_eq!(match_count, count);
                    assert_eq!(has, count > 0);
                    assert_eq!(first.is_some(), has);
                    if let Some(expected) = expected_degraded_count {
                        assert_eq!(count, expected, "{strategy:?}/{subiso:?}");
                    }
                }
            }
        }
    }

    #[rstest]
    fn test_prepared_substructure_pattern_new() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<PreparedSubstructurePattern>();

        let mut pattern = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let config = SubstructureMatchConfig {
            match_algorithm: GraphAndOverlays,
            subgraph_isomorphism_algorithm: BitsetRi,
            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        };
        let prepared = PreparedSubstructurePattern::new(&pattern, config);
        let cloned = prepared.clone();
        pattern.atom_mut(AtomId(1)).attributes_mut().element = ElementForm::Lit(Element::N);

        let host = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        assert_eq!(prepared.config(), config);
        assert_eq!(cloned.config(), config);
        assert_eq!(
            prepared.pattern().atom(AtomId(1)).attributes().element,
            ElementForm::Lit(Element::O)
        );
        assert!(prepared.has_match(&host));
        assert!(cloned.has_match(&host));
    }

    #[rstest]
    #[case::connected(
        Constraint::Molecule(MoleculeConstraint::Connected),
        "substructure matching does not evaluate Connected molecule constraint"
    )]
    #[case::charge_sum(
        Constraint::Molecule(MoleculeConstraint::ChargeSum {
            atoms: None,
            sum: NumForm::Lit(0),
        }),
        "substructure matching does not evaluate ChargeSum molecule constraint",
    )]
    #[case::bond_order_sum(
        Constraint::Molecule(MoleculeConstraint::BondOrderSum {
            bonds: None,
            sum: NumForm::Lit(2),
        }),
        "substructure matching does not evaluate BondOrderSum molecule constraint",
    )]
    #[case::unpaired_electron_coupling(
        Constraint::Molecule(MoleculeConstraint::UnpairedElectronCoupling {
            atoms: None,
            unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)),
        }),
        "substructure matching does not evaluate UnpairedElectronCoupling molecule constraint",
    )]
    #[case::relational(
        Constraint::Relational(RelationalConstraint::DativeBondDonor {
            bond: DativeBondId(0),
            atom: AtomId(0),
        }),
        "substructure matching does not evaluate Relational constraint",
    )]
    #[case::lifted_atom(
        Constraint::Atom(AtomId(0), AtomConstraintForm::valence(4)),
        "substructure matching does not evaluate lifted Atom constraint"
    )]
    #[case::lifted_bond(
        Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        "substructure matching does not evaluate lifted Bond constraint"
    )]
    #[case::lifted_dative_bond(
        Constraint::DativeBond(
            DativeBondId(0),
            DativeBondConstraintForm::Aromatic(BooleanForm::Lit(true)),
        ),
        "substructure matching does not evaluate lifted DativeBond constraint"
    )]
    #[case::lifted_aromatic_system(
        Constraint::AromaticSystem(
            AromaticSystemId(0),
            AromaticSystemConstraintForm::electron_count(6),
        ),
        "substructure matching does not evaluate lifted AromaticSystem constraint"
    )]
    #[case::lifted_multicenter_bond(
        Constraint::MulticenterBond(
            MulticenterBondId(0),
            MulticenterBondConstraintForm::electron_count(2),
        ),
        "substructure matching does not evaluate lifted MulticenterBond constraint"
    )]
    #[case::lifted_noncovalent_bond(
        Constraint::NoncovalentBond(
            NoncovalentBondId(0),
            NoncovalentBondConstraintForm::intramolecular(BooleanForm::Lit(true)),
        ),
        "substructure matching does not evaluate lifted NoncovalentBond constraint"
    )]
    #[case::lifted_stereo_atom(
        Constraint::StereoAtom(
            StereoAtomId(0),
            StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            )),
        ),
        "substructure matching does not evaluate lifted StereoAtom constraint"
    )]
    #[case::lifted_stereo_bond(
        Constraint::StereoBond(
            StereoBondId(0),
            StereoKind::CisTrans,
            StereoBondConstraintForm::Stereogenicity(StereogenicityForm::Lit(
                Stereogenicity::Stereogenic,
            )),
        ),
        "substructure matching does not evaluate lifted StereoBond constraint"
    )]
    #[case::invalid_path_start(
        Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(2),
            end: AtomId(0),
            expr: PathExpr::bond(BondForm::default()),
        }),
        "pattern MoleculeConstraint::Path references unavailable atom 2",
    )]
    #[case::invalid_path_end(
        Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(2),
            expr: PathExpr::bond(BondForm::default()),
        }),
        "pattern MoleculeConstraint::Path references unavailable atom 2",
    )]
    fn test_prepared_substructure_pattern_new_error(
        #[case] constraint: Constraint,
        #[case] expected_message: &str,
        #[values(GraphAndOverlays, Incidence)] strategy: SubstructureMatchAlgorithm,
    ) {
        let mut pattern = mol_dsl!(r#"{:atoms ["C" "C"] :bonds []}"#);
        pattern.push_constraint(constraint);
        let config = SubstructureMatchConfig {
            match_algorithm: strategy,
            subgraph_isomorphism_algorithm: BitsetRi,
            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        };
        let result = catch_unwind(AssertUnwindSafe(|| {
            let _ = PreparedSubstructurePattern::new(&pattern, config);
        }));
        let payload = result.expect_err("expected PreparedSubstructurePattern::new to panic");
        let message = payload
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| payload.downcast_ref::<&str>().copied())
            .expect("panic payload should be a string");
        assert!(
            message.contains(expected_message),
            "expected panic message containing {expected_message:?}, got {message:?}",
        );
    }

    #[rstest]
    #[case::empty_pattern_in_empty_host(
        Molecule::new(),
        Molecule::new(),
        vec![vec![]]
    )]
    #[case::empty_pattern_in_nonempty_host(
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        Molecule::new(),
        vec![vec![]]
    )]
    #[case::concrete_topology(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        vec![vec![AtomId(0), AtomId(1)], vec![AtomId(1), AtomId(0)]]
    )]
    #[case::element_set_and_not_set(
        mol_dsl!(r#"{:atoms ["C" "N" "O" "S"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::new(ElementForm::lit_set([Element::N, Element::O])),
                AtomForm::new(ElementForm::not(Element::C)),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::new(NumForm::lit_set([1, 2])))],
            ..Default::default()
        }),
        vec![
            vec![AtomId(1), AtomId(2)],
            vec![AtomId(2), AtomId(1)],
            vec![AtomId(2), AtomId(3)],
        ]
    )]
    #[case::undetermined_pattern_and_bonds(
        mol_dsl!(r#"{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        mol_dsl!(r#"{:atoms ["*" "*"] :bonds [[0 1 "*"]]}"#),
        vec![
            vec![AtomId(0), AtomId(1)],
            vec![AtomId(1), AtomId(0)],
            vec![AtomId(1), AtomId(2)],
            vec![AtomId(2), AtomId(1)],
        ]
    )]
    #[case::prescreen_absent_element(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "S"] :bonds [[0 1 "1"]]}"#),
        vec![]
    )]
    #[case::prescreen_absent_bond_order(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "3"]]}"#),
        vec![]
    )]
    #[case::singleton_litset_host_element_matches_lit_pattern(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::new(ElementForm::lit_set([Element::C])),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::new(NumForm::lit_set([1])))],
            ..Default::default()
        }),
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        vec![vec![AtomId(0), AtomId(1)]]
    )]
    #[case::unsatisfiable_host_atom_rejected_by_wildcard_pattern(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::new(ElementForm::lit_set(Vec::<Element>::new())),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        mol_dsl!(r#"{:atoms ["*"] :bonds []}"#),
        vec![vec![AtomId(1)]]
    )]
    #[case::unsatisfiable_host_bond_rejected_by_undetermined_pattern_bond(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(
                AtomId(0),
                AtomId(1),
                BondForm::new(NumForm::lit_set(Vec::<i64>::new())),
            )],
            ..Default::default()
        }),
        mol_dsl!(r#"{:atoms ["*" "*"] :bonds [[0 1 "*"]]}"#),
        vec![]
    )]
    #[case::ring_and_atom_constraints(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C#R1" "C#R0"] :bonds [[0 1 "1#R0"]]}"#),
        vec![vec![AtomId(2), AtomId(3)]]
    )]
    #[case::aromatic_and_noncovalent_overlays(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "N"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}] :noncovalent-bonds [{:atoms [0 3] :attrs "Hbd"}]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        vec![
            vec![AtomId(0), AtomId(1), AtomId(2)],
            vec![AtomId(0), AtomId(2), AtomId(1)],
        ]
    )]
    #[case::stereo_atom_overlay(
        mol_dsl!(r#"{:atoms ["C #h1" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th1"}]}"#),
        mol_dsl!(r#"{:atoms ["C #h1" "Br" "Cl" "F"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
        vec![vec![AtomId(0), AtomId(3), AtomId(2), AtomId(1)]]
    )]
    fn test_prepared_substructure_pattern_matches(
        #[case] host: Molecule,
        #[case] pattern: Molecule,
        #[case] expected: Vec<Vec<AtomId>>,
    ) {
        let prepared_host = PreparedSubstructureHost::new(&host);
        for strategy in STRATEGIES {
            for subiso in SUBISO_ALGS {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let prepared = PreparedSubstructurePattern::new(&pattern, config);

                let direct = pattern.substructure_matches(&host, config);
                let via_mol = prepared.matches(&host);
                let via_host = prepared.matches_in_host(&prepared_host);

                assert_eq!(
                    embedding_vectors(&direct),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(
                    embedding_vectors(&via_mol),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(
                    embedding_vectors(&via_host),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(prepared.has_match(&host), !expected.is_empty());
                assert_eq!(
                    prepared.has_match_in_host(&prepared_host),
                    !expected.is_empty()
                );
                assert_eq!(prepared.count_matches(&host), expected.len() as u64);
                assert_eq!(
                    prepared.count_matches_in_host(&prepared_host),
                    expected.len() as u64
                );

                let first_mol = prepared.first_match(&host);
                let first_host = prepared.first_match_in_host(&prepared_host);
                assert_eq!(first_mol.is_some(), !expected.is_empty());
                assert_eq!(first_host, first_mol);
                if let Some(first) = first_host {
                    let atoms: Vec<AtomId> = first
                        .atoms()
                        .matched_pairs()
                        .iter()
                        .map(|&(_, h)| h)
                        .collect();
                    assert!(expected.contains(&atoms));
                }

                let mut visited_embeddings = Vec::new();
                let flow: ControlFlow<()> =
                    prepared.visit_embeddings_in_host(&prepared_host, |emb| {
                        visited_embeddings.push(emb.to_vec());
                        ControlFlow::Continue(())
                    });
                assert_eq!(flow, ControlFlow::Continue(()));
                visited_embeddings.sort();
                assert_eq!(visited_embeddings, expected);

                if !expected.is_empty() {
                    let early =
                        prepared.visit_embeddings(&host, |emb| ControlFlow::Break(emb.to_vec()));
                    let ControlFlow::Break(first_emb) = early else {
                        panic!("expected Break on first embedding");
                    };
                    assert!(expected.contains(&first_emb));
                }
            }
        }
    }

    #[rstest]
    #[case::intermolecular_disjoint(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:intramolecular [0 1]}}]}"#),
        vec![
            vec![AtomId(0), AtomId(2)],
            vec![AtomId(0), AtomId(3)],
            vec![AtomId(1), AtomId(2)],
            vec![AtomId(1), AtomId(3)],
            vec![AtomId(2), AtomId(0)],
            vec![AtomId(2), AtomId(1)],
            vec![AtomId(3), AtomId(0)],
            vec![AtomId(3), AtomId(1)],
        ]
    )]
    #[case::intramolecular_sugar(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:intramolecular [0 1]}]}"#),
        vec![
            vec![AtomId(0), AtomId(1)],
            vec![AtomId(1), AtomId(0)],
            vec![AtomId(2), AtomId(3)],
            vec![AtomId(3), AtomId(2)],
        ]
    )]
    #[case::non_adjacent(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:path {:start 0 :end 1 :expr {:bond "*"}}}}]}"#),
        vec![vec![AtomId(0), AtomId(2)], vec![AtomId(2), AtomId(0)]]
    )]
    #[case::exact_tether_length(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:path {:start 0 :end 1 :expr {:repeat {:expr {:bond "*"} :count 3}}}}]}"#),
        vec![vec![AtomId(0), AtomId(3)], vec![AtomId(3), AtomId(0)]]
    )]
    #[case::ranged_tether_length(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(
                    PathExpr::bond(BondForm::default()),
                    NumForm::lit_set([2, 4]),
                ),
            })
            .into(),
            ..Default::default()
        }),
        vec![
            vec![AtomId(0), AtomId(2)],
            vec![AtomId(0), AtomId(4)],
            vec![AtomId(1), AtomId(3)],
            vec![AtomId(2), AtomId(0)],
            vec![AtomId(2), AtomId(4)],
            vec![AtomId(3), AtomId(1)],
            vec![AtomId(4), AtomId(0)],
            vec![AtomId(4), AtomId(2)],
        ]
    )]
    #[case::nested_repeat(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(
                    PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(2)),
                    NumForm::Lit(2),
                ),
            })
            .into(),
            ..Default::default()
        }),
        vec![vec![AtomId(0), AtomId(4)], vec![AtomId(4), AtomId(0)]]
    )]
    #[case::bond_order_filtered(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:path {:start 0 :end 1 :expr {:bond "2"}}}]}"#),
        vec![vec![AtomId(1), AtomId(2)], vec![AtomId(2), AtomId(1)]]
    )]
    #[case::bond_ring_filtered(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(
                    PathExpr::bond(BondForm::from_order(1).with_constraint(
                        BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
                    )),
                    NumForm::RangeFrom(1),
                ),
            })
            .into(),
            ..Default::default()
        }),
        vec![
            vec![AtomId(0), AtomId(1)],
            vec![AtomId(0), AtomId(2)],
            vec![AtomId(1), AtomId(0)],
            vec![AtomId(1), AtomId(2)],
            vec![AtomId(2), AtomId(0)],
            vec![AtomId(2), AtomId(1)],
        ]
    )]
    #[case::same_endpoint_bond_false(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C"] :bonds [] :constraints [{:path {:start 0 :end 0 :expr {:bond "*"}}}]}"#),
        vec![]
    )]
    #[case::same_endpoint_repeat_zero_true(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C"] :bonds [] :constraints [{:path {:start 0 :end 0 :expr {:repeat {:expr {:bond "*"} :count 0}}}}]}"#),
        vec![vec![AtomId(0)], vec![AtomId(1)]]
    )]
    #[case::vacuous_and_empty(
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraint::And(vec![]).into(),
            ..Default::default()
        }),
        vec![vec![AtomId(0)]]
    )]
    #[case::vacuous_or_empty(
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraint::Or(vec![]).into(),
            ..Default::default()
        }),
        vec![vec![AtomId(0)]]
    )]
    #[case::negated_vacuous_and_empty(
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraint::Not(Box::new(Constraint::And(vec![]))).into(),
            ..Default::default()
        }),
        vec![]
    )]
    #[case::negated_vacuous_or_empty(
        mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C)],
            constraints: Constraint::Not(Box::new(Constraint::Or(vec![]))).into(),
            ..Default::default()
        }),
        vec![]
    )]
    #[case::disjunction_across_pairs(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [] :constraints [{:or [{:path {:start 0 :end 1 :expr {:bond "*"}}} {:path {:start 1 :end 2 :expr {:bond "*"}}}]}]}"#),
        vec![
            vec![AtomId(0), AtomId(1), AtomId(2)],
            vec![AtomId(1), AtomId(0), AtomId(2)],
            vec![AtomId(2), AtomId(0), AtomId(1)],
            vec![AtomId(2), AtomId(1), AtomId(0)],
        ]
    )]
    #[case::overlay_and_path_combined(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C" "*"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}] :constraints [{:path {:start 2 :end 3 :expr {:bond "*"}}}]}"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3)]]
    )]
    #[case::partial_host_positive_path_rejected(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:path {:start 0 :end 1 :expr {:bond "2"}}}]}"#),
        vec![]
    )]
    #[case::partial_host_negated_path_rejected(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:path {:start 0 :end 1 :expr {:bond "2"}}}}]}"#),
        vec![]
    )]
    #[case::concrete_host_negated_bond_order(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:path {:start 0 :end 1 :expr {:bond "2"}}}}]}"#),
        vec![vec![AtomId(0), AtomId(1)], vec![AtomId(1), AtomId(0)]]
    )]
    #[case::double_negated_path_concrete_host(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "2"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:not {:path {:start 0 :end 1 :expr {:bond "2"}}}}}]} "#),
        vec![vec![AtomId(0), AtomId(1)], vec![AtomId(1), AtomId(0)]]
    )]
    #[case::double_negated_path_partial_host_rejected(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:not {:not {:path {:start 0 :end 1 :expr {:bond "2"}}}}}]} "#),
        vec![]
    )]
    #[case::constant_arith_count_folds(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(
                    PathExpr::bond(BondForm::default()),
                    NumForm::arith_expr(ArithExpr::Lit(2)),
                ),
            })
            .into(),
            ..Default::default()
        }),
        vec![vec![AtomId(0), AtomId(2)], vec![AtomId(2), AtomId(0)]]
    )]
    #[case::expr_var_repeat_count_unknown_rejected(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::var("k")),
            })
            .into(),
            ..Default::default()
        }),
        vec![]
    )]
    #[case::expr_pred_repeat_count_under_not_unknown_rejected(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            constraints: Constraint::Not(Box::new(Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::repeat(
                    PathExpr::bond(BondForm::default()),
                    NumForm::pred_expr(PredExpr::Rel(
                        ArithExpr::Var("k".into()),
                        RelOp::Ge,
                        ArithExpr::Lit(1),
                    )),
                ),
            })))
            .into(),
            ..Default::default()
        }),
        vec![]
    )]
    fn test_prepared_substructure_pattern_matches_path(
        #[case] host: Molecule,
        #[case] pattern: Molecule,
        #[case] expected: Vec<Vec<AtomId>>,
    ) {
        let prepared_host = PreparedSubstructureHost::new(&host);
        for strategy in STRATEGIES {
            for subiso in SUBISO_ALGS {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let prepared = PreparedSubstructurePattern::new(&pattern, config);

                let direct = pattern.substructure_matches(&host, config);
                let via_mol = prepared.matches(&host);
                let via_host = prepared.matches_in_host(&prepared_host);

                assert_eq!(
                    embedding_vectors(&direct),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(
                    embedding_vectors(&via_mol),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(
                    embedding_vectors(&via_host),
                    expected,
                    "{strategy:?}/{subiso:?}"
                );
                assert_eq!(prepared.has_match(&host), !expected.is_empty());
                assert_eq!(
                    prepared.has_match_in_host(&prepared_host),
                    !expected.is_empty()
                );
                assert_eq!(prepared.count_matches(&host), expected.len() as u64);
                assert_eq!(
                    prepared.count_matches_in_host(&prepared_host),
                    expected.len() as u64
                );

                let first_mol = prepared.first_match(&host);
                let first_host = prepared.first_match_in_host(&prepared_host);
                assert_eq!(first_mol.is_some(), !expected.is_empty());
                assert_eq!(first_host, first_mol);

                let mut visited = Vec::new();
                let flow: ControlFlow<()> =
                    prepared.visit_embeddings_in_host(&prepared_host, |emb| {
                        visited.push(emb.to_vec());
                        ControlFlow::Continue(())
                    });
                assert_eq!(flow, ControlFlow::Continue(()));
                visited.sort();
                assert_eq!(visited, expected);

                if !expected.is_empty() {
                    let early =
                        prepared.visit_embeddings(&host, |emb| ControlFlow::Break(emb.to_vec()));
                    let ControlFlow::Break(first_emb) = early else {
                        panic!("expected Break on first embedding");
                    };
                    assert!(expected.contains(&first_emb));
                }
            }
        }
    }

    #[rstest]
    #[case::cyclohexane_c3_chain(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        (12, 6, 1, 1)
    )]
    #[case::tetrahedral_methane_th0_self(
        mol_dsl!(r#"{:atoms ["C" "H" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#),
        mol_dsl!(r#"{:atoms ["C" "H" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#),
        (12, 1, 1, 1)
    )]
    #[case::rr_tartaric_half_pattern(
        mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "C #h0" "C #h1" "O #h1" "C #h0"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [3 4 "1"] [3 5 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"} {:site 3 :ligands [4 5 0 [:h 3]] :attrs "Th0"}]}"#),
        mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "C #h0"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        (2, 2, 1, 1)
    )]
    #[case::meso_tartaric_half_pattern(
        mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "C #h0" "C #h1" "O #h1" "C #h0"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [3 4 "1"] [3 5 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"} {:site 3 :ligands [4 5 0 [:h 3]] :attrs "Th1"}]}"#),
        mol_dsl!(r#"{:atoms ["C #h1" "O #h1" "C #h0"] :bonds [[0 1 "1"] [0 2 "1"]]}"#),
        (2, 2, 2, 2)
    )]
    #[case::aromatic_nonuniform_triangle_self(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        (2, 1, 1, 1)
    )]
    #[case::two_disjoint_ethanes_in_three_ethanes(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [2 3 "1"] [4 5 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        (24, 3, 1, 1)
    )]
    #[case::malformed_aromatic_electron_length_trivial_fallback(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::new(ElectronCountsForm::Lit(vec![1, 1])),
            )],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 3],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2)],
                AromaticSystemForm::new(ElectronCountsForm::Lit(vec![1, 1])),
            )],
            ..Default::default()
        }),
        (0, 0, 0, 0)
    )]
    #[case::symmetric_intramolecular_path(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [] :constraints [{:intramolecular [0 1]}]}"#),
        (4, 2, 1, 1)
    )]
    #[case::asymmetric_path_on_symmetric_host(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [0 3 "2"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"]] :constraints [{:path {:start 1 :end 2 :expr {:bond "2"}}}]}"#),
        (2, 2, 1, 1)
    )]
    #[case::asymmetric_path_on_asymmetric_host(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"] [0 3 "2"] [3 4 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"]] :constraints [{:path {:start 1 :end 2 :expr {:bond "2"}}}]}"#),
        (2, 2, 2, 2)
    )]
    #[case::partial_symmetry_path(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"]]}"#),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [] :constraints [{:path {:start 0 :end 1 :expr {:bond "*"}}}]}"#),
        (2, 1, 1, 1)
    )]
    fn test_prepared_substructure_pattern_matches_symmetry(
        #[case] host: Molecule,
        #[case] pattern: Molecule,
        #[case] expected_counts: (u64, u64, u64, u64),
    ) {
        let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];
        let trivial_h = vec![(0..host.atoms().count()).collect::<Vec<_>>()];

        let all_embeddings = embedding_vectors(&pattern.substructure_matches(
            &host,
            SubstructureMatchConfig {
                match_algorithm: GraphAndOverlays,
                subgraph_isomorphism_algorithm: BitsetRi,
                relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                reduce_pattern_symmetry: false,
                reduce_host_symmetry: false,
            },
        ));

        let modes = [
            (false, false, expected_counts.0),
            (true, false, expected_counts.1),
            (false, true, expected_counts.2),
            (true, true, expected_counts.3),
        ];
        let mut baselines = modes.map(|_| STRATEGIES.map(|_| None));
        for &auto_alg in AutomorphismAlgorithm::VARIANTS {
            let q_gens = pattern.proper_generators(
                DescriptionLevel::Full,
                IncidenceLevel::Topology,
                auto_alg,
            );
            let h_gens = host.proper_generators(
                DescriptionLevel::Structure,
                IncidenceLevel::Topology,
                auto_alg,
            );
            let q_group = group_closure(pattern.atoms().count(), q_gens.as_raw());
            let h_group = group_closure(host.atoms().count(), h_gens.as_raw());
            let prepared_host = PreparedSubstructureHost::new(&host);
            for ((red_q, red_h, expected_count), by_strategy) in
                modes.into_iter().zip(&mut baselines)
            {
                let active_q = if red_q { &q_group } else { &trivial_q };
                let active_h = if red_h { &h_group } else { &trivial_h };
                let expected_orbits = orbit_set(&all_embeddings, active_q, active_h);
                assert_eq!(expected_orbits.len() as u64, expected_count);
                for (strategy, baseline_reps) in STRATEGIES.into_iter().zip(by_strategy) {
                    for subiso in SUBISO_ALGS {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: red_h,
                        };
                        let prepared = PreparedSubstructurePattern::new(&pattern, config);
                        let reps = embedding_vectors(&prepared.matches_in_host(&prepared_host));
                        let count = prepared.count_matches_in_host(&prepared_host);

                        assert_eq!(
                            count, expected_count,
                            "{strategy:?}/{auto_alg:?}/{subiso:?} ({red_q},{red_h})"
                        );
                        assert_eq!(
                            reps.len() as u64,
                            expected_count,
                            "{strategy:?}/{auto_alg:?}/{subiso:?} ({red_q},{red_h})"
                        );
                        assert_eq!(
                            prepared.has_match_in_host(&prepared_host),
                            expected_count > 0
                        );

                        // Every emitted representative must land in a distinct expected orbit,
                        // covering all expected orbits exactly once.
                        let covered = orbit_set(&reps, active_q, active_h);
                        assert_eq!(
                            covered, expected_orbits,
                            "{strategy:?}/{auto_alg:?}/{subiso:?} ({red_q},{red_h})"
                        );

                        // Within each strategy, the canonical representative set must be identical
                        // across all compiled subgraph and automorphism algorithms.
                        if let Some(expected_reps) = baseline_reps.as_ref() {
                            assert_eq!(
                                &reps, expected_reps,
                                "{strategy:?}/{auto_alg:?}/{subiso:?} ({red_q},{red_h})"
                            );
                        } else {
                            *baseline_reps = Some(reps);
                        }
                    }
                }
            }
        }
    }

    #[rstest]
    #[case::u128_chain_70(70)]
    #[case::wide_chain_140(140)]
    fn test_prepared_substructure_pattern_matches_wide(#[case] atom_count: usize) {
        let mut atoms = vec![AtomForm::from_element(Element::C); atom_count];
        atoms[atom_count / 2] = AtomForm::from_element(Element::N);
        let bonds: Vec<(AtomId, AtomId, BondForm)> = (0..atom_count - 1)
            .map(|i| {
                let order = if i % 2 == 0 { 1 } else { 2 };
                (
                    AtomId(i as u32),
                    AtomId((i + 1) as u32),
                    BondForm::from_order(order),
                )
            })
            .collect();
        let host = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        });
        let pattern = mol_dsl!(r#"{:atoms ["C" "N" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#);
        let prepared_host = PreparedSubstructureHost::new(&host);

        for strategy in STRATEGIES {
            for subiso in SUBISO_ALGS {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let prepared = PreparedSubstructurePattern::new(&pattern, config);
                assert_eq!(prepared.count_matches_in_host(&prepared_host), 1);
                let matches = prepared.matches_in_host(&prepared_host);
                assert_eq!(matches.len(), 1);
                let center = AtomId((atom_count / 2) as u32);
                assert_eq!(matches[0].atoms().right_of(AtomId(1)), Some(center));
            }
        }
    }

    #[rstest]
    fn test_prepared_substructure_pattern_visit_embeddings_reentrant() {
        let host = PreparedSubstructureHost::new(&mol_dsl!(
            r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#
        ));
        let config = SubstructureMatchConfig {
            match_algorithm: GraphAndOverlays,
            subgraph_isomorphism_algorithm: BitsetRi,
            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        };
        let outer = PreparedSubstructurePattern::new(
            &mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
            config,
        );
        let inner = PreparedSubstructurePattern::new(
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            config,
        );

        let mut nested_counts = Vec::new();
        let _: ControlFlow<()> = outer.visit_embeddings_in_host(&host, |_| {
            nested_counts.push(inner.count_matches_in_host(&host));
            ControlFlow::Continue(())
        });
        assert_eq!(nested_counts, vec![1, 1]);
    }

    #[rstest]
    fn test_prepared_substructure_pattern_incidence_u64_atoms_u128_nodes() {
        let mut atoms = vec![AtomForm::from_element(Element::C); 63];
        atoms[0] = AtomForm::from_element(Element::N);
        let bonds: Vec<(AtomId, AtomId, BondForm)> = (0..62)
            .map(|i| {
                (
                    AtomId(i as u32),
                    AtomId((i + 1) as u32),
                    BondForm::from_order(if i == 0 { 2 } else { 1 }),
                )
            })
            .collect();
        let aromatic = vec![
            (
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![2, 1]),
            ),
            (
                vec![AtomId(10), AtomId(11)],
                AromaticSystemForm::from_electrons(vec![1, 1]),
            ),
            (
                vec![AtomId(20), AtomId(21)],
                AromaticSystemForm::from_electrons(vec![1, 1]),
            ),
        ];
        let host = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            aromatic,
            ..Default::default()
        });
        let pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::C),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(2))],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![2, 1]),
            )],
            ..Default::default()
        });
        let prepared_host = PreparedSubstructureHost::new(&host);

        for strategy in STRATEGIES {
            for subiso in SUBISO_ALGS {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let prepared = PreparedSubstructurePattern::new(&pattern, config);
                assert_eq!(prepared.count_matches_in_host(&prepared_host), 1);
                let matches = prepared.matches_in_host(&prepared_host);
                assert_eq!(matches.len(), 1);
                assert_eq!(matches[0].atoms().right_of(AtomId(0)), Some(AtomId(0)));
                assert_eq!(matches[0].atoms().right_of(AtomId(1)), Some(AtomId(1)));
            }
        }
    }
}
