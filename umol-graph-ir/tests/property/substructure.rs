//! Substructure matching properties across strategies, subgraph-isomorphism algorithms,
//! automorphism algorithms, prepared carriers, and symmetry-reduction modes.
//!
//! # Validated properties and operational domains
//!
//! 1. **Exact stereo reframing (`test_molecule_substructure_matches_stereo`,
//!    `test_molecule_substructure_matches_virtual_ligand`):** tetrahedral parity, cis/trans
//!    endpoint swaps, and virtual-ligand kinds checked against independently computed coset
//!    actions across both strategies and all four `SubgraphIsomorphismAlgorithm` variants.
//! 2. **Stereo-preserving symmetry fixtures (`test_substructure_stereo_symmetry`):** named
//!    achiral, chiral, tetrahedral `A4`, `(R,R)` vs. `meso`, and cis/trans molecules across all
//!    four `(reduce_pattern_symmetry, reduce_host_symmetry)` modes, both strategies, all four
//!    `SubgraphIsomorphismAlgorithm` variants, and all compiled `AutomorphismAlgorithm` variants.
//! 3. **Cross-validation on generated molecules (`test_substructure_cross_validation`,
//!    `test_substructure_cross_validation_planted`):** arbitrary and induced-subgraph molecules
//!    from `molecule_strategy()` validating `GraphAndOverlays` == `Incidence`, all four
//!    algorithms, mode splits (`visit_substructure_embeddings`, `has_substructure_match`,
//!    `first_substructure_match`, `count_substructure_matches`), and direct vs.
//!    `PreparedSubstructurePattern`/`PreparedSubstructureHost` parity.
//! 4. **Symmetry-reduced cross-validation (`test_substructure_symmetry_modes_planted`):**
//!    planted pairs from `molecule_strategy()` across all four symmetry modes verifying
//!    canonical-representative invariance across compiled algorithms within each
//!    strategy, `GraphAndOverlays` == `Incidence` count/existence parity, and direct vs. prepared
//!    parity.
//! 5. **Independent definition-level orbit validation (`test_substructure_symmetry_exact_orbits`):**
//!    small symmetric molecules (`n <= 5`) with elements, bond orders, aromatic overlays, and
//!    stereo atoms/bonds checked against an independent exhaustive atom-permutation enumeration
//!    of proper automorphisms and exact `(G_Q x G_H)`-orbit partitions.
//! 6. **Concrete path-constraint laws & direct simple-path enumeration
//!    (`test_substructure_path_laws_concrete`):** small concrete molecules (`n = 3..=6`) with
//!    single-bond, bounded, ranged, set-valued, nested-repeat, and ring-filtered `PathExpr`
//!    predicates checked against direct `Graph::enumerate_simple_paths_between` evaluation for
//!    the constrained subset law, `Not(Path)` exact complement, endpoint symmetry, and
//!    cross-strategy / cross-algorithm / prepared parity.
//! 7. **Partial-host strong Kleene soundness (`test_substructure_path_partial_host_soundness`):**
//!    small molecules mixing literal and undetermined bond orders verifying `Path` / `Not(Path)`
//!    disjointness, subset inclusion, solution-set inclusion across concrete bond realizations,
//!    and cross-strategy / cross-algorithm / prepared parity.
//! 8. **Single-bond adjacency equivalence (`test_substructure_path_adjacency_equivalence`):**
//!    small concrete molecules (`n = 2..=6`) verifying `Path(0, 1, Bond(b))` equals a bonded
//!    2-atom pattern with edge `b` (wildcard, order-filtered, and ring-filtered), and
//!    `Not(Path(0, 1, Bond(*)))` equals non-adjacent pairs.
//! 9. **Edge-perturbation monotonicity (`test_substructure_path_monotonicity`):** small concrete
//!    molecules (`n = 3..=6`) verifying bond-addition monotonicity for ring-free reachability and
//!    bounded paths, bond-removal monotonicity for bounded ring-free paths, and dual `Not(Path)`
//!    antitonicity.
//! 10. **Path-constrained combinator symmetry & exact orbits
//!     (`test_substructure_path_symmetry_and_combinators`):** small symmetric molecules (`n = 3..=5`)
//!     paired with induced patterns carrying `Path` combinator trees (`Path`, `Not`, `And`, `Or`),
//!     checked against direct `Graph::enumerate_simple_paths_between` evaluation and independent
//!     exhaustive `(G_Q x G_H)`-orbit partitions across all four symmetry modes, all compiled
//!     `AutomorphismAlgorithm`s, both strategies, all four `SubgraphIsomorphismAlgorithm`s, and
//!     prepared carriers.
//! 11. **Stabilized host symmetry exact orbits (`test_host_symmetry_stabilize_exact_orbits`):**
//!     small symmetric molecules (`n = 3..=5`, with optional aromatic and tetrahedral overlays)
//!     paired with induced patterns and random fixed-atom subsets, checking `HostSymmetry::stabilize`
//!     against both independent exhaustive pointwise stabilizers and atom-distinguished hosts across
//!     both strategies, all four `SubgraphIsomorphismAlgorithm` variants, all compiled
//!     `AutomorphismAlgorithm` variants, and both `reduce_pattern_symmetry` modes.
//! 12. **Multi-copy stabilize + map parity (`test_host_symmetry_multi_copy_stabilize_map_parity`):**
//!     multi-copy hosts of connected units carrying optional dative, aromatic, multicenter, or
//!     noncovalent overlays, stabilized on copy 0 and mapped across compaction or in-place editing,
//!     fresh-component extension (optionally overlay-bearing), and random atom relabeling, checking
//!     exact `(G_Q x G_H)`-orbit parity with a separately transported `HostSymmetry` for each backend,
//!     both strategies, all four `SubgraphIsomorphismAlgorithm`s,
//!     both `reduce_pattern_symmetry` modes, and all six `*_in_host` methods.
//! 13. **Mismatched host-symmetry provenance (`test_host_symmetry_mismatched_provenance_panic_free`):**
//!     arbitrary target and foreign hosts from `molecule_strategy()` and
//!     `small_symmetric_molecule_strategy()` verifying panic-free execution across both strategies,
//!     all four `SubgraphIsomorphismAlgorithm`s, and all six `*_in_host` methods, plus safe
//!     degradation to unreduced matching whenever constitutional entity counts disagree.

use std::collections::BTreeSet;
use std::ops::ControlFlow;

use proptest::prelude::*;
use rstest::rstest;
use strum::VariantArray;
use umol_chem::element::Element;
use umol_graph_core::SubgraphIsomorphismAlgorithm::{BitsetRi, Glasgow, RayKirsch, Vf2Rdkit};
use umol_graph_core::{
    AutomorphismAlgorithm, Correspondence, NodeId, PathEnumerationAlgorithm,
    RelevantCycleEnumerationAlgorithm, SubgraphIsomorphismAlgorithm,
};
use umol_graph_ir::ir::SubstructureMatchAlgorithm::{GraphAndOverlays, Incidence};
use umol_graph_ir::ir::{
    AromaticSystemForm, AtomForm, AtomId, BondConstraintForm, BondForm, BondId, Constraint,
    DativeBondForm, ElectronCountsForm, ElementForm, FrameTransport, IsotopeMassForm, Lattice,
    Molecule, MoleculeConstraint, MoleculeCorrespondence, MoleculeEntries, MulticenterBondForm,
    NoncovalentBondForm, NoncovalentBondKind, NoncovalentBondKindForm, Normalize, NumForm,
    PathExpr, PreparedSubstructureHost, PreparedSubstructurePattern, RingConfig, RingModel,
    RingScope, RingViews, StereoAtomForm, StereoBondForm, StereoKind, StereoLigand,
    StereoLigandKind, SubstructureMatchAlgorithm, SubstructureMatchConfig,
};
use umol_graph_ir::mol_dsl;
use umol_perm::Permutation;

use crate::strategies::molecule_strategy;

const SUBISO: [SubgraphIsomorphismAlgorithm; 4] = [Vf2Rdkit, RayKirsch, BitsetRi, Glasgow];
const STRATEGIES: [SubstructureMatchAlgorithm; 2] = [GraphAndOverlays, Incidence];
const SYMMETRY_MODES: [(bool, bool); 4] =
    [(false, false), (true, false), (false, true), (true, true)];

fn sorted_atom_embeddings(matches: &[MoleculeCorrespondence]) -> Vec<Vec<AtomId>> {
    let mut occurrences: Vec<Vec<AtomId>> = matches
        .iter()
        .map(|c| {
            c.atoms()
                .matched_pairs()
                .iter()
                .map(|&(_, host)| host)
                .collect()
        })
        .collect();
    occurrences.sort();
    occurrences
}

fn sorted_matches(
    pattern: &Molecule,
    host: &Molecule,
    strategy: SubstructureMatchAlgorithm,
    subiso: SubgraphIsomorphismAlgorithm,
) -> Vec<Vec<AtomId>> {
    let matches = pattern.substructure_matches(
        host,
        SubstructureMatchConfig {
            match_algorithm: strategy,
            subgraph_isomorphism_algorithm: subiso,
            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        },
    );
    sorted_atom_embeddings(&matches)
}

/// Independent definition-level enumeration of every proper (`Orientation::Proper`)
/// atom automorphism of a small normalized molecule (`n <= 6`) by testing all `n!`
/// bijections directly against topology, atom/bond forms, aromatic overlays, and
/// stereo records.
fn exhaustive_proper_automorphisms(molecule: &Molecule) -> Vec<Vec<usize>> {
    let n = molecule.atoms().count();
    let mut perm: Vec<usize> = (0..n).collect();
    let mut result = Vec::new();
    let mut stack = vec![0usize; n];
    if is_proper_atom_automorphism(molecule, &perm) {
        result.push(perm.clone());
    }
    let mut i = 0usize;
    while i < n {
        if stack[i] < i {
            if i.is_multiple_of(2) {
                perm.swap(0, i);
            } else {
                perm.swap(stack[i], i);
            }
            if is_proper_atom_automorphism(molecule, &perm) {
                result.push(perm.clone());
            }
            stack[i] += 1;
            i = 0;
        } else {
            stack[i] = 0;
            i += 1;
        }
    }
    result
}

fn is_proper_atom_automorphism(molecule: &Molecule, perm: &[usize]) -> bool {
    for atom in molecule.atoms().iter() {
        let image = AtomId(perm[atom.id().index()] as u32);
        if atom.attributes() != molecule.atom(image).attributes() {
            return false;
        }
    }

    for bond in molecule.bonds().iter() {
        let [a, b] = bond.atom_ids();
        let ma = AtomId(perm[a.index()] as u32);
        let mb = AtomId(perm[b.index()] as u32);
        let Some(mapped_bond) = molecule.bonds().iter().find(|other| {
            let [x, y] = other.atom_ids();
            (x == ma && y == mb) || (x == mb && y == ma)
        }) else {
            return false;
        };
        if bond.attributes() != mapped_bond.attributes() {
            return false;
        }
    }

    for dative in molecule.dative_bonds().iter() {
        let mapped_acceptor = AtomId(perm[dative.acceptor_id().index()] as u32);
        let mut mapped_donors: Vec<AtomId> = dative
            .donor_ids()
            .map(|a| AtomId(perm[a.index()] as u32))
            .collect();
        mapped_donors.sort();
        let Some(target) = molecule.dative_bonds().iter().find(|other| {
            if other.acceptor_id() != mapped_acceptor {
                return false;
            }
            let mut other_donors: Vec<AtomId> = other.donor_ids().collect();
            other_donors.sort();
            other_donors == mapped_donors
        }) else {
            return false;
        };
        if dative.attributes() != target.attributes() {
            return false;
        }
    }

    for system in molecule.aromatic_systems().iter() {
        let mut mapped_set: Vec<AtomId> = system
            .atom_ids()
            .map(|a| AtomId(perm[a.index()] as u32))
            .collect();
        mapped_set.sort();
        let Some(target) = molecule.aromatic_systems().iter().find(|other| {
            let mut other_set: Vec<AtomId> = other.atom_ids().collect();
            other_set.sort();
            other_set == mapped_set
        }) else {
            return false;
        };
        if system.attributes().charge != target.attributes().charge
            || system.attributes().unpaired_electrons != target.attributes().unpaired_electrons
            || system.attributes().constraints != target.attributes().constraints
        {
            return false;
        }
        match (system.electrons(), target.electrons()) {
            (ElectronCountsForm::Undetermined, ElectronCountsForm::Undetermined) => {}
            (ElectronCountsForm::Lit(src), ElectronCountsForm::Lit(dst))
                if src.len() == system.atom_ids().len() && dst.len() == target.atom_ids().len() =>
            {
                let dst_atoms: Vec<AtomId> = target.atom_ids().collect();
                for (pos, atom) in system.atom_ids().enumerate() {
                    let mapped_atom = AtomId(perm[atom.index()] as u32);
                    let Some(dst_pos) = dst_atoms.iter().position(|&a| a == mapped_atom) else {
                        return false;
                    };
                    if src[pos] != dst[dst_pos] {
                        return false;
                    }
                }
            }
            _ => return false,
        }
    }

    for mc in molecule.multicenter_bonds().iter() {
        let mut mapped_set: Vec<AtomId> = mc
            .atom_ids()
            .map(|a| AtomId(perm[a.index()] as u32))
            .collect();
        mapped_set.sort();
        let Some(target) = molecule.multicenter_bonds().iter().find(|other| {
            let mut other_set: Vec<AtomId> = other.atom_ids().collect();
            other_set.sort();
            other_set == mapped_set
        }) else {
            return false;
        };
        if mc.attributes().charge != target.attributes().charge
            || mc.attributes().unpaired_electrons != target.attributes().unpaired_electrons
            || mc.attributes().constraints != target.attributes().constraints
        {
            return false;
        }
        match (mc.electrons(), target.electrons()) {
            (ElectronCountsForm::Undetermined, ElectronCountsForm::Undetermined) => {}
            (ElectronCountsForm::Lit(src), ElectronCountsForm::Lit(dst))
                if src.len() == mc.atom_ids().len() && dst.len() == target.atom_ids().len() =>
            {
                let dst_atoms: Vec<AtomId> = target.atom_ids().collect();
                for (pos, atom) in mc.atom_ids().enumerate() {
                    let mapped_atom = AtomId(perm[atom.index()] as u32);
                    let Some(dst_pos) = dst_atoms.iter().position(|&a| a == mapped_atom) else {
                        return false;
                    };
                    if src[pos] != dst[dst_pos] {
                        return false;
                    }
                }
            }
            _ => return false,
        }
    }

    for nc in molecule.noncovalent_bonds().iter() {
        let [a, b] = nc.atom_ids();
        let ma = AtomId(perm[a.index()] as u32);
        let mb = AtomId(perm[b.index()] as u32);
        let Some(target) = molecule.noncovalent_bonds().iter().find(|other| {
            let [x, y] = other.atom_ids();
            (x == ma && y == mb) || (x == mb && y == ma)
        }) else {
            return false;
        };
        if nc.attributes() != target.attributes() {
            return false;
        }
    }

    for stereo in molecule.stereo_atoms().iter() {
        let mapped_site = AtomId(perm[stereo.site_id().index()] as u32);
        let Some(target) = molecule.atom(mapped_site).stereo_atom() else {
            return false;
        };
        let mapped_ligands: Vec<StereoLigand> = stereo
            .ligand_ids()
            .iter()
            .map(|lig| StereoLigand::new(AtomId(perm[lig.atom_id.index()] as u32), lig.kind))
            .collect();
        let Some(action) = Permutation::between(&mapped_ligands, target.ligand_ids()) else {
            return false;
        };
        if stereo.attributes().clone().reframe_by(&action).as_ref() != Some(target.attributes()) {
            return false;
        }
    }

    for stereo in molecule.stereo_bonds().iter() {
        let [a, b] = molecule.bond(stereo.site_id()).atom_ids();
        let ma = AtomId(perm[a.index()] as u32);
        let mb = AtomId(perm[b.index()] as u32);
        let Some(mapped_bond) = molecule.bonds().iter().find(|other| {
            let [x, y] = other.atom_ids();
            (x == ma && y == mb) || (x == mb && y == ma)
        }) else {
            return false;
        };
        let Some(target) = mapped_bond.stereo_bond() else {
            return false;
        };
        let mapped_ligands: Vec<StereoLigand> = stereo
            .ligand_ids()
            .iter()
            .map(|lig| StereoLigand::new(AtomId(perm[lig.atom_id.index()] as u32), lig.kind))
            .collect();
        let Some(action) = Permutation::between(&mapped_ligands, target.ligand_ids()) else {
            return false;
        };
        if stereo.attributes().clone().reframe_by(&action).as_ref() != Some(target.attributes()) {
            return false;
        }
    }

    if !molecule.raw_constraints().is_empty() {
        let orig = Constraint::And(molecule.raw_constraints().as_slice().to_vec())
            .normalize()
            .ok();
        let mapped = Constraint::And(
            molecule
                .raw_constraints()
                .iter()
                .map(|constraint| permute_path_constraint_tree(constraint, perm))
                .collect(),
        )
        .normalize()
        .ok();
        if orig.is_none() || orig != mapped {
            return false;
        }
    }

    true
}

fn permute_path_constraint_tree(constraint: &Constraint, perm: &[usize]) -> Constraint {
    match constraint {
        Constraint::Molecule(MoleculeConstraint::Path { start, end, expr }) => {
            Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(perm[start.index()] as u32),
                end: AtomId(perm[end.index()] as u32),
                expr: expr.clone(),
            })
        }
        Constraint::And(children) => Constraint::And(
            children
                .iter()
                .map(|child| permute_path_constraint_tree(child, perm))
                .collect(),
        ),
        Constraint::Or(children) => Constraint::Or(
            children
                .iter()
                .map(|child| permute_path_constraint_tree(child, perm))
                .collect(),
        ),
        Constraint::Not(inner) => {
            Constraint::Not(Box::new(permute_path_constraint_tree(inner, perm)))
        }
        other => panic!("unexpected non-path constraint in orbit check: {other:?}"),
    }
}

/// Independent regular-language length set (in `0..atom_count`) for a concrete/ranged `PathExpr`,
/// computed by direct k-fold Minkowski sum without using `PathLengthSet` or production path logic.
fn enumerated_allowed_lengths(expr: &PathExpr, atom_count: usize) -> (&BondForm, BTreeSet<usize>) {
    match expr {
        PathExpr::Bond(step) => {
            let mut lengths = BTreeSet::new();
            if atom_count >= 2 {
                lengths.insert(1);
            }
            (step, lengths)
        }
        PathExpr::Repeat { expr: inner, count } => {
            let (step, inner_lengths) = enumerated_allowed_lengths(inner, atom_count);
            let max_len = atom_count.saturating_sub(1);
            let mut result = BTreeSet::new();
            let admits = |k: usize| count.matches(&NumForm::Lit(k as i64));
            if admits(0) {
                result.insert(0);
            }
            if inner_lengths.is_empty() {
                return (step, result);
            }
            let mut current = BTreeSet::from([0usize]);
            let inner_has_zero = inner_lengths.contains(&0);
            for k in 1..=atom_count {
                let mut next = BTreeSet::new();
                for &a in &current {
                    for &b in &inner_lengths {
                        if a + b <= max_len {
                            next.insert(a + b);
                        }
                    }
                }
                if next.is_empty() {
                    break;
                }
                current = next;
                if admits(k) {
                    result.extend(&current);
                }
            }
            if inner_has_zero && admits(atom_count + 1) {
                result.extend(&current);
            }
            (step, result)
        }
    }
}

/// Independent concrete-host bond predicate check used as the edge filter for
/// `Graph::enumerate_simple_paths_between`.
fn enumerated_bond_matches(
    host: &Molecule,
    bond_id: BondId,
    step: &BondForm,
    rings: Option<&RingViews<'_>>,
) -> bool {
    let actual = host.bond(bond_id).attributes();
    if !step.order.matches(&actual.order) {
        return false;
    }
    for entry in step.constraints.iter() {
        match entry {
            BondConstraintForm::RingMembership(membership) => {
                let derived = rings
                    .expect("rings required for ring-filtered path")
                    .bond(bond_id)
                    .ring_membership(membership.scope);
                if !membership.count.matches(&derived) {
                    return false;
                }
            }
            other => panic!("unexpected bond constraint in path test: {other:?}"),
        }
    }
    true
}

/// Independent definition-level evaluation of a single concrete/ranged `Path` predicate via
/// `Graph::enumerate_simple_paths_between`.
fn enumerated_simple_path_holds(
    host: &Molecule,
    start: AtomId,
    end: AtomId,
    expr: &PathExpr,
    rings: Option<&RingViews<'_>>,
) -> bool {
    let atom_count = host.atoms().count();
    let (step, lengths) = enumerated_allowed_lengths(expr, atom_count);
    if start == end {
        return lengths.contains(&0);
    }
    let Some(&max_len) = lengths.iter().max() else {
        return false;
    };
    if max_len == 0 {
        return false;
    }
    let paths = host.raw_graph().enumerate_simple_paths_between(
        NodeId::from(start),
        NodeId::from(end),
        max_len,
        |edge| enumerated_bond_matches(host, BondId::from(edge), step, rings),
        PathEnumerationAlgorithm::Dfs,
    );
    paths.iter().any(|path| lengths.contains(&path.len()))
}

/// Independent boolean evaluation of a `Path` combinator tree on a concrete host under an
/// atom embedding.
fn enumerated_constraint_tree_holds(
    host: &Molecule,
    embedding: &[AtomId],
    constraint: &Constraint,
    rings: Option<&RingViews<'_>>,
) -> bool {
    match constraint {
        Constraint::Molecule(MoleculeConstraint::Path { start, end, expr }) => {
            enumerated_simple_path_holds(
                host,
                embedding[start.index()],
                embedding[end.index()],
                expr,
                rings,
            )
        }
        Constraint::And(children) => children
            .iter()
            .all(|child| enumerated_constraint_tree_holds(host, embedding, child, rings)),
        Constraint::Or(children) => {
            children.is_empty()
                || children
                    .iter()
                    .any(|child| enumerated_constraint_tree_holds(host, embedding, child, rings))
        }
        Constraint::Not(inner) => !enumerated_constraint_tree_holds(host, embedding, inner, rings),
        other => panic!("unexpected non-path constraint in path evaluation: {other:?}"),
    }
}

/// Small concrete molecule (`n = 3..=6`, elements `C`/`N`/`O`, literal bond orders `1`/`2`).
fn concrete_small_molecule_strategy(min_atoms: usize, max_atoms: usize) -> BoxedStrategy<Molecule> {
    (min_atoms..=max_atoms)
        .prop_flat_map(|n| {
            let elems = prop::collection::vec(
                prop_oneof![Just(Element::C), Just(Element::N), Just(Element::O)],
                n,
            );
            let pair_count = n * (n - 1) / 2;
            let orders = prop::collection::vec(
                prop_oneof![
                    3 => Just(0u8),
                    2 => Just(1u8),
                    1 => Just(2u8),
                ],
                pair_count,
            );
            (elems, orders).prop_map(move |(elems, orders)| {
                let atoms = elems.into_iter().map(AtomForm::from_element).collect();
                let mut bonds = Vec::new();
                let mut idx = 0;
                for u in 0..n {
                    for v in (u + 1)..n {
                        let order = orders[idx];
                        idx += 1;
                        if order > 0 {
                            bonds.push((
                                AtomId(u as u32),
                                AtomId(v as u32),
                                BondForm::from_order(order),
                            ));
                        }
                    }
                }
                Molecule::from_entries(MoleculeEntries {
                    atoms,
                    bonds,
                    ..Default::default()
                })
            })
        })
        .boxed()
}

#[derive(Clone, Debug)]
struct PartialBondMolecule {
    atoms: Vec<AtomForm>,
    // 1 = literal 1, 2 = literal 2, 3 = undetermined ("*")
    bonds: Vec<(AtomId, AtomId, u8)>,
}

/// Small molecule mixing concrete (`1`/`2`) and undetermined (`*`) bond orders, returned with
/// its bond-order vector so concrete realizations can be constructed deterministically.
fn partial_bond_molecule_strategy() -> BoxedStrategy<PartialBondMolecule> {
    (3usize..=6usize)
        .prop_flat_map(|n| {
            let elems = prop::collection::vec(prop_oneof![Just(Element::C), Just(Element::N)], n);
            let pair_count = n * (n - 1) / 2;
            // 0 = absent, 1 = literal 1, 2 = literal 2, 3 = undetermined ("*")
            let codes = prop::collection::vec(
                prop_oneof![
                    3 => Just(0u8),
                    2 => Just(1u8),
                    1 => Just(2u8),
                    2 => Just(3u8),
                ],
                pair_count,
            );
            (elems, codes).prop_map(move |(elems, codes)| {
                let atoms = elems.into_iter().map(AtomForm::from_element).collect();
                let mut bonds = Vec::new();
                let mut idx = 0;
                for u in 0..n {
                    for v in (u + 1)..n {
                        let code = codes[idx];
                        idx += 1;
                        if code > 0 {
                            bonds.push((AtomId(u as u32), AtomId(v as u32), code));
                        }
                    }
                }
                PartialBondMolecule { atoms, bonds }
            })
        })
        .boxed()
}

/// Concrete/ranged `PathExpr` strategy covering single-bond, reachability, bounded, ranged,
/// set-valued, zero-length, nested-repeat, and ring-filtered predicates.
fn concrete_path_expr_strategy(allow_rings: bool) -> BoxedStrategy<PathExpr> {
    let bond_step = if allow_rings {
        prop_oneof![
            Just(BondForm::default()),
            Just(BondForm::from_order(1)),
            Just(BondForm::from_order(2)),
            Just(BondForm::new(NumForm::lit_set([1, 2]))),
            Just(
                BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(
                    RingScope::All,
                    NumForm::RangeFrom(1)
                )),
            ),
            Just(
                BondForm::default().with_constraint(BondConstraintForm::ring_membership(
                    RingScope::All,
                    NumForm::Lit(0)
                )),
            ),
            Just(
                BondForm::default().with_constraint(BondConstraintForm::ring_membership(
                    RingScope::Size(3),
                    NumForm::RangeFrom(1)
                )),
            ),
            Just(
                BondForm::default().with_constraint(BondConstraintForm::ring_membership(
                    RingScope::Size(4),
                    NumForm::RangeFrom(1)
                )),
            ),
        ]
        .boxed()
    } else {
        prop_oneof![
            Just(BondForm::default()),
            Just(BondForm::from_order(1)),
            Just(BondForm::from_order(2)),
            Just(BondForm::new(NumForm::lit_set([1, 2]))),
        ]
        .boxed()
    };

    let single_count = prop_oneof![
        Just(NumForm::RangeFrom(1)),
        Just(NumForm::RangeFrom(2)),
        Just(NumForm::RangeTo(3)),
        Just(NumForm::RangeTo(4)),
        Just(NumForm::Lit(0)),
        Just(NumForm::Lit(1)),
        Just(NumForm::Lit(2)),
        Just(NumForm::Lit(3)),
        Just(NumForm::lit_set([1, 3])),
        Just(NumForm::lit_set([2, 3])),
        Just(NumForm::Undetermined),
    ];

    prop_oneof![
        2 => bond_step.clone().prop_map(PathExpr::bond),
        4 => (bond_step.clone(), single_count).prop_map(|(b, c)| PathExpr::repeat(PathExpr::bond(b), c)),
        1 => (
            bond_step,
            prop_oneof![Just(NumForm::lit_set([1, 2])), Just(NumForm::Lit(2)), Just(NumForm::lit_set([0, 2]))],
            prop_oneof![Just(NumForm::Lit(2)), Just(NumForm::RangeFrom(1))],
        )
            .prop_map(|(b, inner, outer)| PathExpr::repeat(PathExpr::repeat(PathExpr::bond(b), inner), outer)),
    ]
    .boxed()
}

/// Add a single molecule-level constraint to a clone of `base`.
fn with_molecule_constraint(base: &Molecule, constraint: Constraint) -> Molecule {
    let mut editor = base.clone().edit();
    editor.constraints_mut().push(constraint);
    editor
        .finish()
        .expect("path constraint references valid atoms")
}

/// Small `Path` combinator tree over pattern atom count `n >= 2`.
fn path_combinator_tree_strategy(n: usize) -> BoxedStrategy<Constraint> {
    let leaf = (0..n as u32, 0..n as u32, concrete_path_expr_strategy(true))
        .prop_map(|(start, end, expr)| {
            Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(start),
                end: AtomId(end),
                expr,
            })
        })
        .boxed();
    prop_oneof![
        2 => leaf.clone(),
        2 => leaf.clone().prop_map(|c| Constraint::Not(Box::new(c))),
        2 => prop::collection::vec(
            prop_oneof![
                leaf.clone(),
                leaf.clone().prop_map(|c| Constraint::Not(Box::new(c))),
            ],
            2..=3,
        )
        .prop_map(Constraint::And),
        2 => prop::collection::vec(
            prop_oneof![
                leaf.clone(),
                leaf.prop_map(|c| Constraint::Not(Box::new(c))),
            ],
            2..=3,
        )
        .prop_map(Constraint::Or),
    ]
    .boxed()
}

fn exact_orbit_partition(
    embeddings: &[Vec<AtomId>],
    q_group: &[Vec<usize>],
    h_group: &[Vec<usize>],
) -> BTreeSet<Vec<Vec<AtomId>>> {
    let mut orbits = BTreeSet::new();
    for embedding in embeddings {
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

/// Strategy emitting small (`n = 3..=5`) normalized molecules with repeated elements, optional
/// aromatic rings, and optional tetrahedral/cis-trans stereo so symmetric scaffolds occur
/// frequently enough for exhaustive `(G_Q x G_H)`-orbit verification.
fn small_symmetric_molecule_strategy() -> impl Strategy<Value = Molecule> {
    (3usize..=5usize).prop_flat_map(|n| {
        let elems = prop::collection::vec(prop_oneof![Just(Element::C), Just(Element::N)], n);
        let pair_count = n * (n - 1) / 2;
        let edge_orders =
            prop::collection::vec(prop_oneof![Just(0u8), Just(1u8), Just(2u8)], pair_count);
        let add_aromatic = any::<bool>();
        let aromatic_uniform = any::<bool>();
        let add_tetra = any::<bool>();
        let tetra_coset = 0u32..=1u32;
        (
            elems,
            edge_orders,
            add_aromatic,
            aromatic_uniform,
            add_tetra,
            tetra_coset,
        )
            .prop_map(
                move |(
                    elems,
                    edge_orders,
                    add_aromatic,
                    aromatic_uniform,
                    add_tetra,
                    tetra_coset,
                )| {
                    let atoms: Vec<AtomForm> =
                        elems.into_iter().map(AtomForm::from_element).collect();
                    let mut bonds = Vec::new();
                    let mut deg = vec![0usize; n];
                    let mut adj = vec![Vec::new(); n];
                    let mut idx = 0usize;
                    for u in 0..n {
                        for v in (u + 1)..n {
                            let order = edge_orders[idx];
                            idx += 1;
                            if order > 0 {
                                bonds.push((
                                    AtomId(u as u32),
                                    AtomId(v as u32),
                                    BondForm::from_order(order),
                                ));
                                deg[u] += 1;
                                deg[v] += 1;
                                adj[u].push(AtomId(v as u32));
                                adj[v].push(AtomId(u as u32));
                            }
                        }
                    }

                    let mut aromatic = Vec::new();
                    if add_aromatic {
                        let electrons = if aromatic_uniform {
                            ElectronCountsForm::Lit(vec![1; 3])
                        } else {
                            ElectronCountsForm::Lit(vec![2, 1, 1])
                        };
                        aromatic.push((
                            vec![AtomId(0), AtomId(1), AtomId(2)],
                            AromaticSystemForm::new(electrons),
                        ));
                    }

                    let mut stereo_atoms = Vec::new();
                    if add_tetra {
                        if let Some(center) = (0..n).find(|&v| deg[v] == 4) {
                            let ligands = adj[center]
                                .iter()
                                .map(|&nb| StereoLigand::new(nb, StereoLigandKind::Atom))
                                .collect();
                            stereo_atoms.push((
                                AtomId(center as u32),
                                ligands,
                                StereoAtomForm::new(StereoKind::Tetrahedral, tetra_coset),
                            ));
                        }
                    }

                    Molecule::from_entries(MoleculeEntries {
                        atoms,
                        bonds,
                        aromatic,
                        stereo_atoms,
                        ..Default::default()
                    })
                },
            )
    })
}

fn constitution_counts(molecule: &Molecule) -> [usize; 5] {
    [
        molecule.atoms().count(),
        molecule.dative_bonds().count(),
        molecule.aromatic_systems().count(),
        molecule.multicenter_bonds().count(),
        molecule.noncovalent_bonds().count(),
    ]
}

/// Connected 2- or 3-atom unit with optional constitutional overlays (plain, dative, aromatic,
/// multicenter, or noncovalent) so multi-copy hosts decompose cleanly into copy components.
fn connected_overlay_unit_strategy() -> BoxedStrategy<Molecule> {
    let elem = || prop_oneof![Just(Element::C), Just(Element::N), Just(Element::O)];
    prop_oneof![
        // Plain connected 2-atom bond
        (elem(), elem(), 1u8..=2u8).prop_map(|(e0, e1, order)| {
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(e0), AtomForm::from_element(e1)],
                bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(order))],
                ..Default::default()
            })
        }),
        // Plain connected 3-atom path or triangle
        (elem(), elem(), elem(), 1u8..=2u8, 1u8..=2u8, 0u8..=2u8).prop_map(
            |(e0, e1, e2, o01, o12, o02)| {
                let mut bonds = vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(o01)),
                    (AtomId(1), AtomId(2), BondForm::from_order(o12)),
                ];
                if o02 > 0 {
                    bonds.push((AtomId(0), AtomId(2), BondForm::from_order(o02)));
                }
                Molecule::from_entries(MoleculeEntries {
                    atoms: vec![
                        AtomForm::from_element(e0),
                        AtomForm::from_element(e1),
                        AtomForm::from_element(e2),
                    ],
                    bonds,
                    ..Default::default()
                })
            }
        ),
        // Dative bond (2 atoms)
        (elem(), elem(), 1u8..=2u8).prop_map(|(e0, e1, order)| {
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(e0), AtomForm::from_element(e1)],
                dative: vec![(
                    vec![AtomId(0)],
                    AtomId(1),
                    DativeBondForm::new(NumForm::Lit(i64::from(order))),
                )],
                ..Default::default()
            })
        }),
        // Aromatic triangle (3 atoms, uniform or asymmetric electrons)
        (elem(), elem(), elem(), any::<bool>()).prop_map(|(e0, e1, e2, uniform)| {
            let electrons = if uniform {
                ElectronCountsForm::Lit(vec![1, 1, 1])
            } else {
                ElectronCountsForm::Lit(vec![2, 1, 1])
            };
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(e0),
                    AtomForm::from_element(e1),
                    AtomForm::from_element(e2),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(1)),
                    (AtomId(1), AtomId(2), BondForm::from_order(1)),
                    (AtomId(2), AtomId(0), BondForm::from_order(1)),
                ],
                aromatic: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(2)],
                    AromaticSystemForm::new(electrons),
                )],
                ..Default::default()
            })
        }),
        // Multicenter 3-center bond (symmetric or asymmetric electrons)
        (elem(), elem(), elem(), any::<bool>()).prop_map(|(e0, e1, e2, symmetric)| {
            let electrons = if symmetric {
                ElectronCountsForm::Lit(vec![1, 0, 1])
            } else {
                ElectronCountsForm::Lit(vec![2, 0, 0])
            };
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(e0),
                    AtomForm::from_element(e1),
                    AtomForm::from_element(e2),
                ],
                multicenter: vec![(
                    vec![AtomId(0), AtomId(1), AtomId(2)],
                    MulticenterBondForm::new(electrons),
                )],
                ..Default::default()
            })
        }),
        // Noncovalent pair (2 atoms)
        (elem(), elem()).prop_map(|(e0, e1)| {
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![AtomForm::from_element(e0), AtomForm::from_element(e1)],
                noncovalent: vec![(
                    [AtomId(0), AtomId(1)],
                    NoncovalentBondForm::new(NoncovalentBondKindForm::Lit(
                        NoncovalentBondKind::HydrogenBond,
                    )),
                )],
                ..Default::default()
            })
        }),
    ]
    .boxed()
}

/// Relabel all atoms and constitutional overlays of `molecule` by `old_to_new` (a bijection on
/// `0..atom_count`).
fn permute_molecule_atoms(molecule: &Molecule, old_to_new: &[usize]) -> Molecule {
    let n = molecule.atoms().count();
    let mut atoms = vec![AtomForm::default(); n];
    for atom in molecule.atoms().iter() {
        atoms[old_to_new[atom.id().index()]] = atom.attributes().clone();
    }
    let map_atom = |a: AtomId| AtomId(old_to_new[a.index()] as u32);
    let bonds = molecule
        .bonds()
        .iter()
        .map(|b| {
            let [u, v] = b.atom_ids();
            (map_atom(u), map_atom(v), b.attributes().clone())
        })
        .collect();
    let dative = molecule
        .dative_bonds()
        .iter()
        .map(|d| {
            (
                d.donor_ids().map(map_atom).collect(),
                map_atom(d.acceptor_id()),
                d.attributes().clone(),
            )
        })
        .collect();
    let aromatic = molecule
        .aromatic_systems()
        .iter()
        .map(|a| (a.atom_ids().map(map_atom).collect(), a.attributes().clone()))
        .collect();
    let multicenter = molecule
        .multicenter_bonds()
        .iter()
        .map(|m| (m.atom_ids().map(map_atom).collect(), m.attributes().clone()))
        .collect();
    let noncovalent = molecule
        .noncovalent_bonds()
        .iter()
        .map(|nc| {
            let [u, v] = nc.atom_ids();
            ([map_atom(u), map_atom(v)], nc.attributes().clone())
        })
        .collect();
    Molecule::from_entries(MoleculeEntries {
        atoms,
        bonds,
        dative,
        aromatic,
        multicenter,
        noncovalent,
        ..Default::default()
    })
}

#[rstest]
#[case::tetrahedral_same_frame(StereoKind::Tetrahedral, [0, 1, 2, 3], 0)]
#[case::tetrahedral_odd_frame(StereoKind::Tetrahedral, [1, 0, 2, 3], 1)]
#[case::tetrahedral_even_frame(StereoKind::Tetrahedral, [1, 2, 0, 3], 0)]
#[case::cis_trans_same_frame(StereoKind::CisTrans, [0, 1, 2, 3], 0)]
#[case::cis_trans_one_end(StereoKind::CisTrans, [1, 0, 2, 3], 1)]
#[case::cis_trans_both_ends(StereoKind::CisTrans, [1, 0, 3, 2], 0)]
#[case::cis_trans_exchanged_ends(StereoKind::CisTrans, [2, 3, 0, 1], 0)]
fn test_molecule_substructure_matches_stereo(
    #[case] kind: StereoKind,
    #[case] ligand_order: [usize; 4],
    #[case] transported_coset: u32,
    #[values(false, true)] opposite: bool,
    #[values(false, true)] relabel: bool,
) {
    let offset = if kind == StereoKind::Tetrahedral {
        1
    } else {
        2
    };
    let mut entries = MoleculeEntries {
        atoms: vec![AtomForm::from_element(Element::C); offset],
        ..Default::default()
    };
    entries.atoms.extend(
        [Element::F, Element::Cl, Element::Br, Element::I]
            .into_iter()
            .map(AtomForm::from_element),
    );
    if kind == StereoKind::CisTrans {
        entries
            .bonds
            .push((AtomId(0), AtomId(1), BondForm::from_order(2)));
    }
    for position in 0..4 {
        entries.bonds.push((
            AtomId::from(if kind == StereoKind::Tetrahedral {
                0
            } else {
                position / 2
            }),
            AtomId::from(offset + position),
            BondForm::from_order(1),
        ));
    }
    let ligands = (offset..offset + 4)
        .map(|atom| StereoLigand::new(AtomId::from(atom), StereoLigandKind::Atom))
        .collect();
    if kind == StereoKind::Tetrahedral {
        entries
            .stereo_atoms
            .push((AtomId(0), ligands, StereoAtomForm::new(kind, 0u32)));
    } else {
        entries
            .stereo_bonds
            .push((BondId(0), ligands, StereoBondForm::new(kind, 0u32)));
    }
    let pattern = Molecule::from_entries(entries.clone());
    if relabel {
        entries.atoms.swap(offset, offset + 1);
    }
    let ligands = ligand_order
        .into_iter()
        .map(|position| {
            let position = match (relabel, position) {
                (true, 0) => 1,
                (true, 1) => 0,
                _ => position,
            };
            StereoLigand::new(AtomId::from(offset + position), StereoLigandKind::Atom)
        })
        .collect();
    let coset = transported_coset ^ u32::from(opposite);
    if kind == StereoKind::Tetrahedral {
        entries.stereo_atoms[0] = (AtomId(0), ligands, StereoAtomForm::new(kind, coset));
    } else {
        entries.stereo_bonds[0] = (BondId(0), ligands, StereoBondForm::new(kind, coset));
    }
    let host = Molecule::from_entries(entries);
    let mut mapping: Vec<_> = (0..offset + 4).map(AtomId::from).collect();
    if relabel {
        mapping.swap(offset, offset + 1);
    }
    let expected = if opposite { Vec::new() } else { vec![mapping] };

    for strategy in STRATEGIES {
        for subiso in SUBISO {
            assert_eq!(
                sorted_matches(&pattern, &host, strategy, subiso),
                expected,
                "{strategy:?}/{subiso:?}"
            );
            assert_eq!(
                sorted_matches(&host, &pattern, strategy, subiso),
                expected,
                "{strategy:?}/{subiso:?}"
            );
        }
    }
}

#[rstest]
#[case::atom(StereoLigand::new(AtomId(4), StereoLigandKind::Atom), false)]
#[case::hydrogen(
    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
    false
)]
#[case::lone_pair(StereoLigand::new(AtomId(0), StereoLigandKind::LonePair), false)]
#[case::virtual_ligand(StereoLigand::new(AtomId(0), StereoLigandKind::Virtual), true)]
fn test_molecule_substructure_matches_virtual_ligand(
    #[case] ligand: StereoLigand,
    #[case] matches: bool,
) {
    let mut entries = MoleculeEntries {
        atoms: [Element::C, Element::F, Element::Cl, Element::Br, Element::I]
            .into_iter()
            .map(AtomForm::from_element)
            .collect(),
        bonds: (1..=4)
            .map(|atom| (AtomId(0), AtomId(atom), BondForm::from_order(1)))
            .collect(),
        stereo_atoms: vec![(
            AtomId(0),
            vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::Virtual),
            ],
            StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
        )],
        ..Default::default()
    };
    let pattern = Molecule::from_entries(entries.clone());
    entries.stereo_atoms[0].1[3] = ligand;
    let host = Molecule::from_entries(entries);
    let expected = if matches {
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4)]]
    } else {
        vec![]
    };
    for strategy in STRATEGIES {
        for subiso in SUBISO {
            assert_eq!(
                sorted_matches(&pattern, &host, strategy, subiso),
                expected,
                "{strategy:?}/{subiso:?}"
            );
            assert_eq!(
                sorted_matches(&host, &pattern, strategy, subiso),
                expected,
                "{strategy:?}/{subiso:?}"
            );
        }
    }
}

#[rstest]
#[case::tetrahedral_methane_a4(
    mol_dsl!(r#"{:atoms ["C" "H" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#),
    mol_dsl!(r#"{:atoms ["C" "H" "H" "H" "H"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th0"}]}"#),
    (12, 1, 1, 1)
)]
#[case::chiral_tetrahedral_reframed(
    mol_dsl!(r#"{:atoms ["C #h1" "F" "Cl" "Br"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th1"}]}"#),
    mol_dsl!(r#"{:atoms ["C #h1" "Br" "Cl" "F"] :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"]] :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#),
    (1, 1, 1, 1)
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
#[case::cis_trans_symmetric_alkene_self(
    mol_dsl!(r#"{:atoms ["C" "C" "F" "Cl" "F" "Cl"] :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] :stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]}"#),
    mol_dsl!(r#"{:atoms ["C" "C" "F" "Cl" "F" "Cl"] :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] :stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]}"#),
    (2, 1, 1, 1)
)]
#[case::cis_trans_single_end_swap_excluded(
    mol_dsl!(r#"{:atoms ["C" "C" "F" "F" "Cl" "Br"] :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]] :stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]}"#),
    mol_dsl!(r#"{:atoms ["C" "F"] :bonds [[0 1 "1"]]}"#),
    (2, 2, 2, 2)
)]
fn test_substructure_stereo_symmetry(
    #[case] host: Molecule,
    #[case] pattern: Molecule,
    #[case] expected_counts: (u64, u64, u64, u64),
) {
    let q_group = exhaustive_proper_automorphisms(&pattern);
    let h_group = exhaustive_proper_automorphisms(&host);
    let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];
    let trivial_h = vec![(0..host.atoms().count()).collect::<Vec<_>>()];
    let full = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);

    let cases = [
        (false, false, expected_counts.0, &trivial_q, &trivial_h),
        (true, false, expected_counts.1, &q_group, &trivial_h),
        (false, true, expected_counts.2, &trivial_q, &h_group),
        (true, true, expected_counts.3, &q_group, &h_group),
    ];

    for (red_q, red_h, expected, active_q, active_h) in cases {
        let expected_orbits = exact_orbit_partition(&full, active_q, active_h);
        assert_eq!(expected_orbits.len() as u64, expected);
        for strategy in STRATEGIES {
            let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
            for &auto_alg in AutomorphismAlgorithm::VARIANTS {
                let prepared_host = PreparedSubstructureHost::new(&host);
                for subiso in SUBISO {
                    let config = SubstructureMatchConfig {
                        match_algorithm: strategy,
                        subgraph_isomorphism_algorithm: subiso,
                        relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                        automorphism_algorithm: auto_alg,
                        reduce_pattern_symmetry: red_q,
                        reduce_host_symmetry: red_h,
                    };
                    let direct =
                        sorted_atom_embeddings(&pattern.substructure_matches(&host, config));
                    let prepared = PreparedSubstructurePattern::new(&pattern, config);
                    let via_host =
                        sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));

                    assert_eq!(direct, via_host);
                    assert_eq!(direct.len() as u64, expected);
                    assert_eq!(pattern.count_substructure_matches(&host, config), expected);
                    assert_eq!(prepared.count_matches_in_host(&prepared_host), expected);
                    assert_eq!(pattern.has_substructure_match(&host, config), expected > 0);
                    assert_eq!(
                        exact_orbit_partition(&direct, active_q, active_h),
                        expected_orbits
                    );
                    if let Some(expected_reps) = &baseline_reps {
                        assert_eq!(&direct, expected_reps);
                    } else {
                        baseline_reps = Some(direct);
                    }
                }
            }
        }
    }
}

proptest! {
    #[test]
    fn test_substructure_cross_validation(
        host in molecule_strategy(),
        pattern in molecule_strategy(),
    ) {
        let prepared_host = PreparedSubstructureHost::new(&host);
        let baseline = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);
        for strategy in STRATEGIES {
            for subiso in SUBISO {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let direct = sorted_atom_embeddings(&pattern.substructure_matches(&host, config));
                let prepared = PreparedSubstructurePattern::new(&pattern, config);
                let via_host = sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));
                let mut embedded = Vec::new();
                let _: ControlFlow<()> =
                    pattern.visit_substructure_embeddings(&host, config, |emb| {
                        embedded.push(emb.to_vec());
                        ControlFlow::Continue(())
                    });
                embedded.sort();

                prop_assert_eq!(&direct, &baseline, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(&via_host, &baseline, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(&embedded, &baseline, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(
                    pattern.has_substructure_match(&host, config),
                    !baseline.is_empty()
                );
                prop_assert_eq!(
                    prepared.has_match_in_host(&prepared_host),
                    !baseline.is_empty()
                );
                prop_assert_eq!(
                    pattern.count_substructure_matches(&host, config),
                    baseline.len() as u64
                );
                prop_assert_eq!(
                    prepared.count_matches_in_host(&prepared_host),
                    baseline.len() as u64
                );
                let first = pattern.first_substructure_match(&host, config);
                prop_assert_eq!(first.is_some(), !baseline.is_empty());
                if let Some(first_corr) = first {
                    let atoms: Vec<AtomId> = first_corr
                        .atoms()
                        .matched_pairs()
                        .iter()
                        .map(|&(_, h)| h)
                        .collect();
                    prop_assert!(baseline.contains(&atoms));
                }
            }
        }
    }

    #[test]
    fn test_substructure_cross_validation_planted(
        (host, subset) in molecule_strategy()
            .prop_filter("non-empty", |m| m.atoms().count() > 0)
            .prop_flat_map(|m| {
                let n = m.atoms().count();
                let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
                (Just(m), prop::sample::subsequence(ids, 1..=n))
            }),
    ) {
        // A pattern induced from `host` shares its structure, so it exercises the
        // match path far more than independent random pairs. (No `!is_empty` check:
        // the generator may emit constraints inconsistent with the topology — e.g. a
        // stored valence differing from the derived one — so a self-match is not
        // guaranteed; only cross-strategy / cross-algorithm agreement is.)
        let pattern = host.extract(&host.induced_subgraph(&subset));
        let prepared_host = PreparedSubstructureHost::new(&host);
        let baseline = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);
        for strategy in STRATEGIES {
            for subiso in SUBISO {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let direct = sorted_atom_embeddings(&pattern.substructure_matches(&host, config));
                let prepared = PreparedSubstructurePattern::new(&pattern, config);
                let via_host = sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));
                prop_assert_eq!(&direct, &baseline, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(&via_host, &baseline, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(
                    pattern.count_substructure_matches(&host, config),
                    baseline.len() as u64
                );
                prop_assert_eq!(
                    prepared.count_matches_in_host(&prepared_host),
                    baseline.len() as u64
                );
                prop_assert_eq!(
                    pattern.has_substructure_match(&host, config),
                    !baseline.is_empty()
                );
            }
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn test_substructure_symmetry_modes_planted(
        (host, subset) in molecule_strategy()
            .prop_filter("non-empty", |m| m.atoms().count() > 0)
            .prop_flat_map(|m| {
                let n = m.atoms().count();
                let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
                (Just(m), prop::sample::subsequence(ids, 1..=n))
            }),
    ) {
        let pattern = host.extract(&host.induced_subgraph(&subset));
        let full_set: BTreeSet<Vec<AtomId>> =
            sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();

        for (red_q, red_h) in SYMMETRY_MODES {
            let mut strategy_count: Option<u64> = None;
            for strategy in STRATEGIES {
                let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
                for &auto_alg in AutomorphismAlgorithm::VARIANTS {
                    let prepared_host = PreparedSubstructureHost::new(&host);
                    for subiso in SUBISO {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: red_h,
                        };
                        let prepared = PreparedSubstructurePattern::new(&pattern, config);
                        let reps = sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));
                        let count = prepared.count_matches_in_host(&prepared_host);
                        let direct_count = pattern.count_substructure_matches(&host, config);
                        let has = prepared.has_match_in_host(&prepared_host);

                        prop_assert_eq!(count, reps.len() as u64);
                        prop_assert_eq!(direct_count, count);
                        prop_assert_eq!(has, !full_set.is_empty());
                        for rep in &reps {
                            prop_assert!(full_set.contains(rep));
                        }
                        if let Some(expected_reps) = &baseline_reps {
                            prop_assert_eq!(
                                &reps,
                                expected_reps,
                                "{:?}/{:?}/{:?} ({},{})",
                                strategy,
                                auto_alg,
                                subiso,
                                red_q,
                                red_h
                            );
                        } else {
                            baseline_reps = Some(reps);
                        }
                        if let Some(expected_count) = strategy_count {
                            prop_assert_eq!(
                                count,
                                expected_count,
                                "{:?}/{:?}/{:?} ({},{})",
                                strategy,
                                auto_alg,
                                subiso,
                                red_q,
                                red_h
                            );
                        } else {
                            strategy_count = Some(count);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn test_substructure_symmetry_exact_orbits(
        (host, subset) in small_symmetric_molecule_strategy().prop_flat_map(|m| {
            let n = m.atoms().count();
            let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
            (Just(m), prop::sample::subsequence(ids, 1..=n))
        }),
    ) {
        let pattern = host.extract(&host.induced_subgraph(&subset));
        let full = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);
        let q_group = exhaustive_proper_automorphisms(&pattern);
        let h_group = exhaustive_proper_automorphisms(&host);
        let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];
        let trivial_h = vec![(0..host.atoms().count()).collect::<Vec<_>>()];

        let modes = [
            (false, false, &trivial_q, &trivial_h),
            (true, false, &q_group, &trivial_h),
            (false, true, &trivial_q, &h_group),
            (true, true, &q_group, &h_group),
        ];

        for (red_q, red_h, active_q, active_h) in modes {
            let expected_orbits = exact_orbit_partition(&full, active_q, active_h);
            let expected_count = expected_orbits.len() as u64;

            for strategy in STRATEGIES {
                let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
                for &auto_alg in AutomorphismAlgorithm::VARIANTS {
                    let prepared_host = PreparedSubstructureHost::new(&host);
                    for subiso in SUBISO {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: red_h,
                        };
                        let prepared = PreparedSubstructurePattern::new(&pattern, config);
                        let reps = sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));
                        let count = prepared.count_matches_in_host(&prepared_host);

                        prop_assert_eq!(
                            count,
                            expected_count,
                            "{:?}/{:?}/{:?} ({},{})",
                            strategy,
                            auto_alg,
                            subiso,
                            red_q,
                            red_h
                        );
                        prop_assert_eq!(reps.len() as u64, expected_count);
                        prop_assert_eq!(
                            &exact_orbit_partition(&reps, active_q, active_h),
                            &expected_orbits,
                            "{:?}/{:?}/{:?} ({},{})",
                            strategy,
                            auto_alg,
                            subiso,
                            red_q,
                            red_h
                        );
                        if let Some(expected_reps) = &baseline_reps {
                            prop_assert_eq!(&reps, expected_reps);
                        } else {
                            baseline_reps = Some(reps);
                        }
                    }
                }
            }
        }
    }

    /// Concrete path-constraint laws:
    /// - direct agreement with `Graph::enumerate_simple_paths_between`;
    /// - constrained subset law (`matches(P + Path) ⊆ matches(P)` and `matches(P + Not(Path)) ⊆ matches(P)`);
    /// - `Not(Path)` exact complement on concrete hosts;
    /// - endpoint symmetry (`Path(u, v, e)` == `Path(v, u, e)`);
    /// - cross-strategy, cross-algorithm, and prepared parity.
    #[test]
    fn test_substructure_path_laws_concrete(
        host in concrete_small_molecule_strategy(3, 6),
        start_elem in prop_oneof![Just(None), Just(Some(Element::C)), Just(Some(Element::N))],
        end_elem in prop_oneof![Just(None), Just(Some(Element::C)), Just(Some(Element::O))],
        same_endpoint in any::<bool>(),
        expr in concrete_path_expr_strategy(true),
    ) {
        let base_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                start_elem.map_or_else(AtomForm::default, AtomForm::from_element),
                end_elem.map_or_else(AtomForm::default, AtomForm::from_element),
            ],
            ..Default::default()
        });
        let end_id = if same_endpoint { AtomId(0) } else { AtomId(1) };
        let path_constraint = Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: end_id,
            expr: expr.clone(),
        });
        let reversed_constraint = Constraint::Molecule(MoleculeConstraint::Path {
            start: end_id,
            end: AtomId(0),
            expr: expr.clone(),
        });
        let negated_constraint = Constraint::Not(Box::new(path_constraint.clone()));

        let pat_pos = with_molecule_constraint(&base_pattern, path_constraint.clone());
        let pat_rev = with_molecule_constraint(&base_pattern, reversed_constraint);
        let pat_neg = with_molecule_constraint(&base_pattern, negated_constraint);

        let rings = expr
            .has_ring_constraints()
            .then(|| host.rings(RingModel::default(), RingConfig::default()));
        let unconstrained = sorted_matches(&base_pattern, &host, GraphAndOverlays, BitsetRi);
        let expected_pos: Vec<Vec<AtomId>> = unconstrained
            .iter()
            .filter(|emb| {
                enumerated_simple_path_holds(
                    &host,
                    emb[0],
                    emb[end_id.index()],
                    &expr,
                    rings.as_ref(),
                )
            })
            .cloned()
            .collect();
        let expected_neg: Vec<Vec<AtomId>> = unconstrained
            .iter()
            .filter(|emb| {
                !enumerated_simple_path_holds(
                    &host,
                    emb[0],
                    emb[end_id.index()],
                    &expr,
                    rings.as_ref(),
                )
            })
            .cloned()
            .collect();

        let prepared_host = PreparedSubstructureHost::new(&host);
        for strategy in STRATEGIES {
            for subiso in SUBISO {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                let direct_pos =
                    sorted_atom_embeddings(&pat_pos.substructure_matches(&host, config));
                let direct_rev =
                    sorted_atom_embeddings(&pat_rev.substructure_matches(&host, config));
                let direct_neg =
                    sorted_atom_embeddings(&pat_neg.substructure_matches(&host, config));

                prop_assert_eq!(&direct_pos, &expected_pos, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(&direct_rev, &expected_pos, "{:?}/{:?}", strategy, subiso);
                prop_assert_eq!(&direct_neg, &expected_neg, "{:?}/{:?}", strategy, subiso);

                // Constrained subset + exact complement on concrete host.
                let pos_set: BTreeSet<&Vec<AtomId>> = direct_pos.iter().collect();
                let neg_set: BTreeSet<&Vec<AtomId>> = direct_neg.iter().collect();
                let base_set: BTreeSet<&Vec<AtomId>> = unconstrained.iter().collect();
                prop_assert!(pos_set.is_disjoint(&neg_set));
                let union: BTreeSet<&Vec<AtomId>> = pos_set.union(&neg_set).copied().collect();
                prop_assert_eq!(union, base_set);

                // Prepared pattern/host parity and all match modes.
                let prep_pos = PreparedSubstructurePattern::new(&pat_pos, config);
                prop_assert_eq!(
                    &sorted_atom_embeddings(&prep_pos.matches_in_host(&prepared_host)),
                    &expected_pos
                );
                prop_assert_eq!(
                    prep_pos.count_matches_in_host(&prepared_host),
                    expected_pos.len() as u64
                );
                prop_assert_eq!(
                    prep_pos.has_match_in_host(&prepared_host),
                    !expected_pos.is_empty()
                );
                let first = prep_pos.first_match_in_host(&prepared_host);
                prop_assert_eq!(first.is_some(), !expected_pos.is_empty());
                if let Some(corr) = first {
                    let emb: Vec<AtomId> = corr
                        .atoms()
                        .matched_pairs()
                        .iter()
                        .map(|&(_, h)| h)
                        .collect();
                    prop_assert!(expected_pos.contains(&emb));
                }
                let mut visited = Vec::new();
                let _: ControlFlow<()> = prep_pos.visit_embeddings_in_host(&prepared_host, |emb| {
                    visited.push(emb.to_vec());
                    ControlFlow::Continue(())
                });
                visited.sort();
                prop_assert_eq!(&visited, &expected_pos);
            }
        }
    }

    /// Partial-host strong Kleene (`K₃`) soundness: on a host with undetermined bond orders,
    /// `Path` and `Not(Path)` are disjoint subsets of unconstrained matches, and every match
    /// accepted on the partial host remains accepted in every concrete realization of that host.
    #[test]
    fn test_substructure_path_partial_host_soundness(
        spec in partial_bond_molecule_strategy(),
        expr in concrete_path_expr_strategy(false),
    ) {
        let PartialBondMolecule { atoms, bonds: bond_codes } = spec;
        let build_host = |undetermined_fill: Option<u8>| {
            let bonds = bond_codes
                .iter()
                .map(|&(u, v, code)| {
                    let form = match code {
                        1 => BondForm::from_order(1),
                        2 => BondForm::from_order(2),
                        _ => undetermined_fill.map_or_else(BondForm::default, BondForm::from_order),
                    };
                    (u, v, form)
                })
                .collect();
            Molecule::from_entries(MoleculeEntries {
                atoms: atoms.clone(),
                bonds,
                ..Default::default()
            })
        };

        let partial_host = build_host(None);
        let real_order1 = build_host(Some(1));
        let real_order2 = build_host(Some(2));

        let base_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            ..Default::default()
        });
        let path_constraint = Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr,
        });
        let pat_pos = with_molecule_constraint(&base_pattern, path_constraint.clone());
        let pat_neg = with_molecule_constraint(&base_pattern, Constraint::Not(Box::new(path_constraint)));

        let base_set: BTreeSet<Vec<AtomId>> =
            sorted_matches(&base_pattern, &partial_host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();
        let pos_partial: BTreeSet<Vec<AtomId>> =
            sorted_matches(&pat_pos, &partial_host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();
        let neg_partial: BTreeSet<Vec<AtomId>> =
            sorted_matches(&pat_neg, &partial_host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();

        prop_assert!(pos_partial.is_disjoint(&neg_partial));
        prop_assert!(pos_partial.is_subset(&base_set));
        prop_assert!(neg_partial.is_subset(&base_set));

        for realization in [&real_order1, &real_order2] {
            let pos_real: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_pos, realization, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            let neg_real: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_neg, realization, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            prop_assert!(pos_partial.is_subset(&pos_real));
            prop_assert!(neg_partial.is_subset(&neg_real));
        }

        let prepared_host = PreparedSubstructureHost::new(&partial_host);
        let expected_pos: Vec<Vec<AtomId>> = pos_partial.into_iter().collect();
        let expected_neg: Vec<Vec<AtomId>> = neg_partial.into_iter().collect();
        for strategy in STRATEGIES {
            for subiso in SUBISO {
                let config = SubstructureMatchConfig {
                    match_algorithm: strategy,
                    subgraph_isomorphism_algorithm: subiso,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                    automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
                    reduce_pattern_symmetry: false,
                    reduce_host_symmetry: false,
                };
                prop_assert_eq!(
                    &sorted_atom_embeddings(
                        &PreparedSubstructurePattern::new(&pat_pos, config)
                            .matches_in_host(&prepared_host)
                    ),
                    &expected_pos
                );
                prop_assert_eq!(
                    &sorted_atom_embeddings(
                        &PreparedSubstructurePattern::new(&pat_neg, config)
                            .matches_in_host(&prepared_host)
                    ),
                    &expected_neg
                );
            }
        }
    }

    /// Adjacency equivalence: an edgeless 2-atom pattern carrying `Path(0, 1, Bond(b))` matches
    /// the exact same embeddings as the 2-atom pattern bonded by `b`; `Not(Path(0, 1, Bond(*)))`
    /// matches exactly non-adjacent distinct pairs.
    #[test]
    fn test_substructure_path_adjacency_equivalence(
        host in concrete_small_molecule_strategy(2, 6),
        bond_step in prop_oneof![
            Just(BondForm::default()),
            Just(BondForm::from_order(1)),
            Just(BondForm::from_order(2)),
            Just(
                BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(
                    RingScope::All,
                    NumForm::RangeFrom(1),
                ))
            ),
            Just(
                BondForm::default().with_constraint(BondConstraintForm::ring_membership(
                    RingScope::All,
                    NumForm::Lit(0),
                ))
            ),
        ],
    ) {
        let bonded_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            bonds: vec![(AtomId(0), AtomId(1), bond_step.clone())],
            ..Default::default()
        });
        let path_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            constraints: Constraint::Molecule(MoleculeConstraint::Path {
                start: AtomId(0),
                end: AtomId(1),
                expr: PathExpr::bond(bond_step),
            })
            .into(),
            ..Default::default()
        });
        let non_adjacent_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            constraints: Constraint::Not(Box::new(Constraint::Molecule(
                MoleculeConstraint::Path {
                    start: AtomId(0),
                    end: AtomId(1),
                    expr: PathExpr::bond(BondForm::default()),
                },
            )))
            .into(),
            ..Default::default()
        });

        let expected_non_adjacent: Vec<Vec<AtomId>> = {
            let n = host.atoms().count();
            let mut pairs = Vec::new();
            for u in 0..n {
                for v in 0..n {
                    if u != v
                        && host
                            .raw_graph()
                            .find_edge(NodeId(u as u32), NodeId(v as u32))
                            .is_none()
                    {
                        pairs.push(vec![AtomId(u as u32), AtomId(v as u32)]);
                    }
                }
            }
            pairs.sort();
            pairs
        };

        for strategy in STRATEGIES {
            for subiso in SUBISO {
                prop_assert_eq!(
                    sorted_matches(&path_pattern, &host, strategy, subiso),
                    sorted_matches(&bonded_pattern, &host, strategy, subiso),
                    "{:?}/{:?}",
                    strategy,
                    subiso
                );
                prop_assert_eq!(
                    &sorted_matches(&non_adjacent_pattern, &host, strategy, subiso),
                    &expected_non_adjacent,
                    "{:?}/{:?}",
                    strategy,
                    subiso
                );
            }
        }
    }

    /// Edge-perturbation monotonicity on ring-free path expressions:
    /// - adding a localized bond never removes matches of `Path` (and never adds matches of `Not(Path)`);
    /// - removing a localized bond never adds matches of `Path` (and never removes matches of `Not(Path)`).
    #[test]
    fn test_substructure_path_monotonicity(
        host in concrete_small_molecule_strategy(3, 6),
        added_order in 1u8..=2u8,
        pick in 0usize..32usize,
        expr in concrete_path_expr_strategy(false),
    ) {
        let base_pattern = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(), AtomForm::default()],
            ..Default::default()
        });
        let path_constraint = Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr,
        });
        let pat_pos = with_molecule_constraint(&base_pattern, path_constraint.clone());
        let pat_neg = with_molecule_constraint(
            &base_pattern,
            Constraint::Not(Box::new(path_constraint)),
        );

        let pos_base: BTreeSet<Vec<AtomId>> =
            sorted_matches(&pat_pos, &host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();
        let neg_base: BTreeSet<Vec<AtomId>> =
            sorted_matches(&pat_neg, &host, GraphAndOverlays, BitsetRi)
                .into_iter()
                .collect();

        // Bond-addition monotonicity (covers reachability `Repeat(Bond(*), 1..)` and bounded counts).
        let n = host.atoms().count();
        let mut non_edges = Vec::new();
        for u in 0..n {
            for v in (u + 1)..n {
                if host
                    .raw_graph()
                    .find_edge(NodeId(u as u32), NodeId(v as u32))
                    .is_none()
                {
                    non_edges.push((AtomId(u as u32), AtomId(v as u32)));
                }
            }
        }
        if !non_edges.is_empty() {
            let (u, v) = non_edges[pick % non_edges.len()];
            let mut bonds: Vec<(AtomId, AtomId, BondForm)> = host
                .bonds()
                .iter()
                .map(|b| {
                    let [a, c] = b.atom_ids();
                    (a, c, b.attributes().clone())
                })
                .collect();
            bonds.push((u, v, BondForm::from_order(added_order)));
            let host_plus = Molecule::from_entries(MoleculeEntries {
                atoms: host.atoms().iter().map(|a| a.attributes().clone()).collect(),
                bonds,
                ..Default::default()
            });
            let pos_plus: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_pos, &host_plus, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            let neg_plus: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_neg, &host_plus, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            prop_assert!(pos_base.is_subset(&pos_plus));
            prop_assert!(neg_plus.is_subset(&neg_base));
        }

        // Bond-removal monotonicity (covers bounded/ranged/set-valued/nested counts).
        let bond_count = host.bonds().count();
        if bond_count > 0 {
            let drop_idx = pick % bond_count;
            let bonds: Vec<(AtomId, AtomId, BondForm)> = host
                .bonds()
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != drop_idx)
                .map(|(_, b)| {
                    let [a, c] = b.atom_ids();
                    (a, c, b.attributes().clone())
                })
                .collect();
            let host_minus = Molecule::from_entries(MoleculeEntries {
                atoms: host.atoms().iter().map(|a| a.attributes().clone()).collect(),
                bonds,
                ..Default::default()
            });
            let pos_minus: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_pos, &host_minus, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            let neg_minus: BTreeSet<Vec<AtomId>> =
                sorted_matches(&pat_neg, &host_minus, GraphAndOverlays, BitsetRi)
                    .into_iter()
                    .collect();
            prop_assert!(pos_minus.is_subset(&pos_base));
            prop_assert!(neg_base.is_subset(&neg_minus));
        }
    }

    /// Path-constrained combinator trees (`Path`, `Not`, `And`, `Or`) on symmetric scaffolds:
    /// validates agreement with direct `Graph::enumerate_simple_paths_between` evaluation AND exact
    /// `(G_Q x G_H)`-orbit partitions across all four symmetry modes, all compiled automorphism algorithms,
    /// both strategies, all four `SubgraphIsomorphismAlgorithm`s, and prepared carriers.
    #[test]
    fn test_substructure_path_symmetry_and_combinators(
        (host, subset, constraint) in small_symmetric_molecule_strategy().prop_flat_map(|m| {
            let n = m.atoms().count();
            let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
            prop::sample::subsequence(ids, 2..=n).prop_flat_map(move |sub| {
                let k = sub.len();
                (Just(m.clone()), Just(sub), path_combinator_tree_strategy(k))
            })
        }),
    ) {
        let base_pattern = host.extract(&host.induced_subgraph(&subset));
        let pattern = with_molecule_constraint(&base_pattern, constraint.clone());

        let rings = constraint
            .has_ring_constraints()
            .then(|| host.rings(RingModel::default(), RingConfig::default()));
        let unconstrained = sorted_matches(&base_pattern, &host, GraphAndOverlays, BitsetRi);
        let expected_full: Vec<Vec<AtomId>> = unconstrained
            .into_iter()
            .filter(|emb| {
                enumerated_constraint_tree_holds(&host, emb, &constraint, rings.as_ref())
            })
            .collect();

        let full = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);
        prop_assert_eq!(&full, &expected_full);

        let q_group = exhaustive_proper_automorphisms(&pattern);
        let h_group = exhaustive_proper_automorphisms(&host);
        let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];
        let trivial_h = vec![(0..host.atoms().count()).collect::<Vec<_>>()];

        let modes = [
            (false, false, &trivial_q, &trivial_h),
            (true, false, &q_group, &trivial_h),
            (false, true, &trivial_q, &h_group),
            (true, true, &q_group, &h_group),
        ];

        for (red_q, red_h, active_q, active_h) in modes {
            let expected_orbits = exact_orbit_partition(&full, active_q, active_h);
            let expected_count = expected_orbits.len() as u64;

            for strategy in STRATEGIES {
                let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
                for &auto_alg in AutomorphismAlgorithm::VARIANTS {
                    let prepared_host = PreparedSubstructureHost::new(&host);
                    for subiso in SUBISO {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: red_h,
                        };
                        let prepared = PreparedSubstructurePattern::new(&pattern, config);
                        let reps = sorted_atom_embeddings(&prepared.matches_in_host(&prepared_host));
                        let direct_reps =
                            sorted_atom_embeddings(&pattern.substructure_matches(&host, config));
                        let count = prepared.count_matches_in_host(&prepared_host);

                        prop_assert_eq!(&reps, &direct_reps);
                        prop_assert_eq!(
                            count,
                            expected_count,
                            "{:?}/{:?}/{:?} ({},{})",
                            strategy,
                            auto_alg,
                            subiso,
                            red_q,
                            red_h
                        );
                        prop_assert_eq!(reps.len() as u64, expected_count);
                        prop_assert_eq!(
                            &exact_orbit_partition(&reps, active_q, active_h),
                            &expected_orbits,
                            "{:?}/{:?}/{:?} ({},{})",
                            strategy,
                            auto_alg,
                            subiso,
                            red_q,
                            red_h
                        );
                        if let Some(expected_reps) = &baseline_reps {
                            prop_assert_eq!(&reps, expected_reps);
                        } else {
                            baseline_reps = Some(reps);
                        }
                    }
                }
            }
        }
    }

    /// Stabilized host symmetry exact-orbit equivalence: `HostSymmetry::stabilize(&fixed)` agrees
    /// identically with both the independent exhaustive pointwise stabilizer and matching on an
    /// isotope-distinguished host across both strategies, all four solvers, all compiled automorphism
    /// algorithms, and both `reduce_pattern_symmetry` settings.
    #[test]
    fn test_host_symmetry_stabilize_exact_orbits(
        (host, subset, fixed) in small_symmetric_molecule_strategy().prop_flat_map(|m| {
            let n = m.atoms().count();
            let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
            (
                Just(m),
                prop::sample::subsequence(ids.clone(), 1..=n),
                prop::sample::subsequence(ids, 0..=n),
            )
        }),
    ) {
        let pattern = host.extract(&host.induced_subgraph(&subset));

        // Distinguish every atom in `fixed` with a unique literal isotope mass so `Aut(distinguished)`
        // equals the exact pointwise stabilizer while still matching `pattern`'s undetermined masses.
        let mut distinguished_mol = host.clone();
        for (idx, &atom) in fixed.iter().enumerate() {
            distinguished_mol.atom_mut(atom).attributes_mut().isotope_mass =
                IsotopeMassForm::Lit(200 + idx as u32);
        }

        let full = sorted_matches(&pattern, &host, GraphAndOverlays, BitsetRi);
        let q_group = exhaustive_proper_automorphisms(&pattern);
        let h_group = exhaustive_proper_automorphisms(&host);
        let h_stab_group: Vec<Vec<usize>> = h_group
            .iter()
            .filter(|perm| fixed.iter().all(|a| perm[a.index()] == a.index()))
            .cloned()
            .collect();
        prop_assert_eq!(
            exhaustive_proper_automorphisms(&distinguished_mol),
            h_stab_group.clone()
        );
        let trivial_q = vec![(0..pattern.atoms().count()).collect::<Vec<_>>()];

        let mut hosts = Vec::new();
        for &auto_alg in AutomorphismAlgorithm::VARIANTS {
            let base_host = PreparedSubstructureHost::new(&host);
            let stabilized = base_host.symmetry(auto_alg)
                .stabilize(&fixed)
                .expect("all fixed atoms are in range");
            hosts.push((auto_alg, base_host.with_symmetry(stabilized)));
        }

        for (red_q, active_q) in [(false, &trivial_q), (true, &q_group)] {
            let expected_orbits = exact_orbit_partition(&full, active_q, &h_stab_group);
            let expected_count = expected_orbits.len() as u64;

            for strategy in STRATEGIES {
                let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
                for &(auto_alg, ref host_with_stab) in &hosts {
                    let distinguished_host = PreparedSubstructureHost::new(&distinguished_mol);
                    for subiso in SUBISO {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: true,
                        };
                        let prepared = PreparedSubstructurePattern::new(&pattern, config);
                        let reps = sorted_atom_embeddings(&prepared.matches_in_host(host_with_stab));
                        let dist_reps =
                            sorted_atom_embeddings(&prepared.matches_in_host(&distinguished_host));
                        let count = prepared.count_matches_in_host(host_with_stab);

                        prop_assert_eq!(count, expected_count);
                        prop_assert_eq!(reps.len() as u64, expected_count);
                        prop_assert_eq!(
                            prepared.count_matches_in_host(&distinguished_host),
                            expected_count
                        );
                        prop_assert_eq!(
                            &exact_orbit_partition(&reps, active_q, &h_stab_group),
                            &expected_orbits
                        );
                        prop_assert_eq!(
                            &exact_orbit_partition(&dist_reps, active_q, &h_stab_group),
                            &expected_orbits
                        );
                        if let Some(expected_reps) = &baseline_reps {
                            prop_assert_eq!(&reps, expected_reps);
                        } else {
                            baseline_reps = Some(reps);
                        }
                    }
                }
            }
        }
    }

    /// Multi-copy stabilize + map across compaction, in-place edits, fresh overlay-bearing
    /// extensions, and random atom relabeling: verifies exact `(G_Q x G_H)`-orbit parity using
    /// each backend’s transported `HostSymmetry` across both strategies, all four solvers,
    /// both `reduce_pattern_symmetry` modes, and all six `*_in_host` methods.
    #[test]
    fn test_host_symmetry_multi_copy_stabilize_map_parity(
        unit in connected_overlay_unit_strategy(),
        copy_count in 2usize..=3usize,
        compact_copy0 in any::<bool>(),
        extra_kind in 0u8..=2u8,
        shuffle_seed in prop::collection::vec(0usize..1000usize, 12),
    ) {
        let u = unit.atoms().count();
        let copies: Vec<&Molecule> = vec![&unit; copy_count];
        let base_mol = Molecule::combine_all(copies);
        // Build the unpermuted destination molecule and track which base atoms survive.
        let mut parts: Vec<Molecule> = Vec::new();
        let mut base_to_unpermuted: Vec<(AtomId, AtomId)> = Vec::new();
        let mut next_dest_atom = 0usize;

        if !compact_copy0 {
            let mut modified = unit.clone();
            modified.atom_mut(AtomId(0)).attributes_mut().element = ElementForm::Lit(Element::F);
            for local in 0..u {
                base_to_unpermuted.push((AtomId(local as u32), AtomId((next_dest_atom + local) as u32)));
            }
            next_dest_atom += u;
            parts.push(modified);
        }

        let surviving_copies = copy_count - 1;
        let mut surviving_unpermuted_starts = Vec::with_capacity(surviving_copies);
        for c in 1..copy_count {
            surviving_unpermuted_starts.push(next_dest_atom);
            for local in 0..u {
                base_to_unpermuted.push((
                    AtomId((c * u + local) as u32),
                    AtomId((next_dest_atom + local) as u32),
                ));
            }
            next_dest_atom += u;
            parts.push(unit.clone());
        }

        if extra_kind == 1 {
            parts.push(mol_dsl!(r#"{:atoms ["Br" "I"] :bonds [[0 1 "1"]]}"#));
        } else if extra_kind == 2 {
            parts.push(mol_dsl!(
                r#"{:atoms ["P" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#
            ));
        }

        let part_refs: Vec<&Molecule> = parts.iter().collect();
        let unpermuted_dest = Molecule::combine_all(part_refs);
        let dest_n = unpermuted_dest.atoms().count();

        // Random atom relabeling (Fisher-Yates using `shuffle_seed`).
        let mut old_to_new: Vec<usize> = (0..dest_n).collect();
        for i in (1..dest_n).rev() {
            let j = shuffle_seed[i % shuffle_seed.len()] % (i + 1);
            old_to_new.swap(i, j);
        }
        let dest_mol = permute_molecule_atoms(&unpermuted_dest, &old_to_new);

        let atom_pairs: Vec<(AtomId, AtomId)> = base_to_unpermuted
            .iter()
            .map(|&(b, unp)| (b, AtomId(old_to_new[unp.index()] as u32)))
            .collect();
        let atom_corr = Correspondence::new(atom_pairs, base_mol.atoms().count(), dest_n)
            .expect("surviving atoms form a valid partial bijection");
        let mol_corr = MoleculeCorrespondence::induce(&base_mol, &dest_mol, atom_corr)
            .expect("constitutional overlays induce a valid MoleculeCorrespondence");

        let touched_copy0: Vec<AtomId> = (0..u as u32).map(AtomId).collect();
        let mut hosts = Vec::new();
        for &auto_alg in AutomorphismAlgorithm::VARIANTS {
            let g_dest = PreparedSubstructureHost::new(&base_mol)
                .symmetry(auto_alg)
                .stabilize(&touched_copy0)
                .expect("copy 0 atoms are in range")
                .map(&mol_corr)
                .expect("stabilized copy 0 leaves all moved entities matched");
            hosts.push((auto_alg, PreparedSubstructureHost::new(&dest_mol).with_symmetry(g_dest)));
        }

        // Independently construct the exact transported subgroup `H_dest = S_s wr Aut(unit)` on
        // the surviving copies of `dest_mol` (fixing modified/fresh atoms pointwise).
        let unit_aut = exhaustive_proper_automorphisms(&unit);
        let copy_perms: Vec<Vec<usize>> = if surviving_copies == 1 {
            vec![vec![0]]
        } else {
            vec![vec![0, 1], vec![1, 0]]
        };
        let mut h_dest_group: Vec<Vec<usize>> = Vec::new();
        for cp in &copy_perms {
            let mut inner_tuples: Vec<Vec<&Vec<usize>>> = vec![vec![]];
            for _ in 0..surviving_copies {
                let mut next = Vec::new();
                for tuple in &inner_tuples {
                    for aut in &unit_aut {
                        let mut extended = tuple.clone();
                        extended.push(aut);
                        next.push(extended);
                    }
                }
                inner_tuples = next;
            }
            for tuple in inner_tuples {
                let mut perm: Vec<usize> = (0..dest_n).collect();
                for (src_copy, &dst_copy) in cp.iter().enumerate() {
                    let src_start = surviving_unpermuted_starts[src_copy];
                    let dst_start = surviving_unpermuted_starts[dst_copy];
                    for local in 0..u {
                        let src_dest = old_to_new[src_start + local];
                        let dst_dest = old_to_new[dst_start + tuple[src_copy][local]];
                        perm[src_dest] = dst_dest;
                    }
                }
                h_dest_group.push(perm);
            }
        }

        let pattern = &unit;
        let all_dest = sorted_matches(pattern, &dest_mol, GraphAndOverlays, BitsetRi);
        let trivial_q = vec![(0..u).collect::<Vec<_>>()];

        for (red_q, active_q) in [(false, &trivial_q), (true, &unit_aut)] {
            let expected_orbits = exact_orbit_partition(&all_dest, active_q, &h_dest_group);
            let expected_count = expected_orbits.len() as u64;

            for strategy in STRATEGIES {
                let mut baseline_reps: Option<Vec<Vec<AtomId>>> = None;
                for &(auto_alg, ref dest_host) in &hosts {
                    for subiso in SUBISO {
                        let config = SubstructureMatchConfig {
                            match_algorithm: strategy,
                            subgraph_isomorphism_algorithm: subiso,
                            relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                            automorphism_algorithm: auto_alg,
                            reduce_pattern_symmetry: red_q,
                            reduce_host_symmetry: true,
                        };
                        let prepared = PreparedSubstructurePattern::new(pattern, config);
                        let matches = prepared.matches_in_host(dest_host);
                        let reps = sorted_atom_embeddings(&matches);
                        let count = prepared.count_matches_in_host(dest_host);
                        let has = prepared.has_match_in_host(dest_host);
                        let first = prepared.first_match_in_host(dest_host);
                        let mut visited_embs = Vec::new();
                        let _: ControlFlow<()> =
                            prepared.visit_embeddings_in_host(dest_host, |emb| {
                                visited_embs.push(emb.to_vec());
                                ControlFlow::Continue(())
                            });
                        visited_embs.sort();

                        prop_assert_eq!(count, expected_count);
                        prop_assert_eq!(reps.len() as u64, expected_count);
                        prop_assert_eq!(&visited_embs, &reps);
                        prop_assert_eq!(has, expected_count > 0);
                        prop_assert_eq!(first, matches.first().cloned());
                        prop_assert_eq!(
                            &exact_orbit_partition(&reps, active_q, &h_dest_group),
                            &expected_orbits
                        );
                        if let Some(expected_reps) = &baseline_reps {
                            prop_assert_eq!(&reps, expected_reps);
                        } else {
                            baseline_reps = Some(reps);
                        }
                    }
                }
            }
        }
    }

    /// Mismatched `HostSymmetry` provenance: attaching a `HostSymmetry` computed on an arbitrary
    /// foreign host never panics across both strategies, all four solvers, and all six `*_in_host`
    /// methods, and degrades to exact unreduced matching whenever constitutional counts disagree.
    #[test]
    fn test_host_symmetry_mismatched_provenance_panic_free(
        (target_mol, subset) in molecule_strategy().prop_flat_map(|m| {
            let n = m.atoms().count();
            let ids: Vec<AtomId> = (0..n as u32).map(AtomId).collect();
            let range = if n == 0 { 0..=0 } else { 1..=n };
            (Just(m), prop::sample::subsequence(ids, range))
        }),
        foreign_mol in prop_oneof![molecule_strategy(), small_symmetric_molecule_strategy()],
    ) {
        let pattern = target_mol.extract(&target_mol.induced_subgraph(&subset));
        let counts_differ = constitution_counts(&target_mol) != constitution_counts(&foreign_mol);
        for &automorphism_algorithm in AutomorphismAlgorithm::VARIANTS {
            let foreign_sym =
                PreparedSubstructureHost::new(&foreign_mol).symmetry(automorphism_algorithm);
            let base_host = PreparedSubstructureHost::new(&target_mol);
            let mismatched_host = base_host.clone().with_symmetry(foreign_sym);

            for strategy in STRATEGIES {
                for subiso in SUBISO {
                    let config_red_h = SubstructureMatchConfig {
                        match_algorithm: strategy,
                        subgraph_isomorphism_algorithm: subiso,
                        relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                        automorphism_algorithm,
                        reduce_pattern_symmetry: false,
                        reduce_host_symmetry: true,
                    };
                    let pat = PreparedSubstructurePattern::new(&pattern, config_red_h);
                    let matches = pat.matches_in_host(&mismatched_host);
                    let count = pat.count_matches_in_host(&mismatched_host);
                    let has = pat.has_match_in_host(&mismatched_host);
                    let first = pat.first_match_in_host(&mismatched_host);
                    let mut emb_count = 0u64;
                    let _: ControlFlow<()> = pat.visit_embeddings_in_host(&mismatched_host, |_| {
                        emb_count += 1;
                        ControlFlow::Continue(())
                    });
                    let mut match_count = 0u64;
                    let _: ControlFlow<()> = pat.visit_matches_in_host(&mismatched_host, |_| {
                        match_count += 1;
                        ControlFlow::Continue(())
                    });

                    prop_assert_eq!(matches.len() as u64, count);
                    prop_assert_eq!(emb_count, count);
                    prop_assert_eq!(match_count, count);
                    prop_assert_eq!(has, count > 0);
                    prop_assert_eq!(first, matches.first().cloned());

                    if counts_differ {
                        let pat_unred = PreparedSubstructurePattern::new(
                            &pattern,
                            SubstructureMatchConfig {
                                reduce_host_symmetry: false,
                                ..config_red_h
                            },
                        );
                        prop_assert_eq!(count, pat_unred.count_matches_in_host(&base_host));
                        prop_assert_eq!(
                            sorted_atom_embeddings(&matches),
                            sorted_atom_embeddings(&pat_unred.matches_in_host(&base_host))
                        );
                    }
                }
            }
        }
    }
}
