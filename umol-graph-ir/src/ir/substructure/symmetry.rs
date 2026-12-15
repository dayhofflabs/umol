//! Strategy-independent constitutional host symmetry for prepared substructure matching.

use std::sync::{Arc, OnceLock};

use thiserror::Error;
use umol_graph_core::{Correspondence, NodeId, TargetSymmetry, TargetSymmetryMapError};

use super::super::correspondence::MoleculeCorrespondence;
use super::super::entity::{Entity, EntityKind};
use super::super::id::AtomId;

/// Entity-kind order of node blocks in `IncidenceGraph(IncidenceLevel::Constitution)`.
const CONSTITUTION_KINDS: [EntityKind; 5] = [
    EntityKind::Atom,
    EntityKind::DativeBond,
    EntityKind::AromaticSystem,
    EntityKind::MulticenterBond,
    EntityKind::NoncovalentBond,
];

/// Error returned when mapping a [`HostSymmetry`] across a [`MoleculeCorrespondence`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
pub enum HostSymmetryMapError {
    /// The correspondence's left count for `kind` does not equal the symmetry's count.
    #[error(
        "correspondence left {kind} count {actual} does not match host symmetry count {expected}"
    )]
    DomainMismatch {
        kind: EntityKind,
        expected: usize,
        actual: usize,
    },
    /// An entity moved by the symmetry group has no right image in the correspondence.
    #[error("moved host symmetry entity {entity} is unmatched in correspondence")]
    UnmatchedMovedEntity { entity: Entity },
}

#[derive(Debug)]
struct HostSymmetryInner {
    counts: [usize; 5],
    constitution: TargetSymmetry,
    atom: OnceLock<TargetSymmetry>,
}

/// Strategy-independent proper (`DescriptionLevel::Structure`) constitutional host symmetry
/// subgroup for [`PreparedSubstructureHost`](super::PreparedSubstructureHost).
///
/// Issued by [`PreparedSubstructureHost::symmetry`](super::PreparedSubstructureHost::symmetry) and
/// [`PreparedSubstructureHost::trivial_symmetry`](super::PreparedSubstructureHost::trivial_symmetry),
/// and derived via [`Self::stabilize`] and [`Self::map`]. Cloning is `O(1)` via `Arc`.
///
/// # Semantic properties
///
/// - Invariant across [`AutomorphismAlgorithm`](umol_graph_core::AutomorphismAlgorithm) variants
///   and shared uniformly across
///   [`SubstructureMatchAlgorithm::GraphAndOverlays`](super::SubstructureMatchAlgorithm::GraphAndOverlays)
///   and [`SubstructureMatchAlgorithm::Incidence`](super::SubstructureMatchAlgorithm::Incidence).
/// - Deliberately omits `PartialEq` so equality never conflates generating bases.
#[derive(Clone, Debug)]
pub struct HostSymmetry(Arc<HostSymmetryInner>);

impl HostSymmetry {
    pub(super) fn from_constitution(counts: [usize; 5], constitution: TargetSymmetry) -> Self {
        debug_assert_eq!(constitution.node_count(), counts.iter().sum::<usize>());
        Self(Arc::new(HostSymmetryInner {
            counts,
            constitution,
            atom: OnceLock::new(),
        }))
    }

    pub(super) fn trivial(counts: [usize; 5]) -> Self {
        let total = counts.iter().sum();
        Self::from_constitution(counts, TargetSymmetry::trivial(total))
    }

    /// Number of atoms in the host domain (`0..atom_count()`).
    pub fn atom_count(&self) -> usize {
        self.0.counts[0]
    }

    /// Whether the represented constitutional symmetry subgroup is trivial (`{1}`).
    pub fn is_trivial(&self) -> bool {
        self.0.constitution.is_trivial()
    }

    /// Compute the exact pointwise stabilizer subgroup fixing every atom in `fixed`.
    ///
    /// Returns `None` if any [`AtomId`] in `fixed` is outside `0..self.atom_count()`, including
    /// when `self` is trivial or when an index falls in the overlay-pseudonode range of the
    /// constitutional incidence graph.
    ///
    /// # Semantic properties
    ///
    /// - Order-independent, duplicate-tolerant, idempotent, and composable in `fixed`.
    /// - Fixing all incident atoms of any non-empty constitutional overlay automatically fixes that
    ///   overlay under molecule tier-1 uniqueness invariants.
    pub fn stabilize(&self, fixed: &[AtomId]) -> Option<Self> {
        let atom_count = self.atom_count();
        let mut nodes = Vec::with_capacity(fixed.len());
        for &atom in fixed {
            if atom.index() >= atom_count {
                return None;
            }
            nodes.push(NodeId::from(atom));
        }
        if self.is_trivial() {
            return Some(self.clone());
        }
        let constitution = self
            .0
            .constitution
            .stabilize(&nodes)
            .expect("validated AtomIds lie in 0..atom_count <= constitution.node_count()");
        Some(Self::from_constitution(self.0.counts, constitution))
    }

    /// Map this host symmetry faithfully across `correspondence`, conjugating every generator onto
    /// the right molecule's constitutional entity domains and extending by identity on unmatched
    /// right entities.
    ///
    /// Enforces structural domain compatibility across all five constitutional entity kinds
    /// (`Atom`, `DativeBond`, `AromaticSystem`, `MulticenterBond`, `NoncovalentBond`) and verifies
    /// that every moved entity has a right image, without re-verifying edge or attribute
    /// preservation against a destination molecule. Preserving automorphism validity after host
    /// edits remains the caller's obligation.
    ///
    /// # Errors
    ///
    /// - [`HostSymmetryMapError::DomainMismatch`] for the first constitutional entity kind whose
    ///   left count disagrees with `self` (checked even when `self` is trivial).
    /// - [`HostSymmetryMapError::UnmatchedMovedEntity`] for the smallest moved entity in
    ///   constitutional incidence order that has no right image in `correspondence`.
    ///
    /// # Semantic properties
    ///
    /// - Preserves orbits and subgroup under identity correspondences and composes with
    ///   [`MoleculeCorrespondence::compose`] whenever intermediate moved entities are matched.
    pub fn map(
        &self,
        correspondence: &MoleculeCorrespondence,
    ) -> Result<Self, HostSymmetryMapError> {
        let left_counts = [
            correspondence.atoms().left_count(),
            correspondence.dative_bonds().left_count(),
            correspondence.aromatic_systems().left_count(),
            correspondence.multicenter_bonds().left_count(),
            correspondence.noncovalent_bonds().left_count(),
        ];
        for ((kind, &expected), actual) in CONSTITUTION_KINDS
            .into_iter()
            .zip(&self.0.counts)
            .zip(left_counts)
        {
            if actual != expected {
                return Err(HostSymmetryMapError::DomainMismatch {
                    kind,
                    expected,
                    actual,
                });
            }
        }

        let right_counts = [
            correspondence.atoms().right_count(),
            correspondence.dative_bonds().right_count(),
            correspondence.aromatic_systems().right_count(),
            correspondence.multicenter_bonds().right_count(),
            correspondence.noncovalent_bonds().right_count(),
        ];
        if self.is_trivial() {
            return Ok(Self::trivial(right_counts));
        }

        let left_total: usize = left_counts.iter().sum();
        let right_total: usize = right_counts.iter().sum();
        let mut pairs = Vec::with_capacity(
            correspondence.atoms().matched_pairs().len()
                + correspondence.dative_bonds().matched_pairs().len()
                + correspondence.aromatic_systems().matched_pairs().len()
                + correspondence.multicenter_bonds().matched_pairs().len()
                + correspondence.noncovalent_bonds().matched_pairs().len(),
        );
        let mut left_offset = 0u32;
        let mut right_offset = 0u32;
        append_block_pairs(
            correspondence.atoms().matched_pairs(),
            left_offset,
            right_offset,
            |id| id.0,
            &mut pairs,
        );
        left_offset += left_counts[0] as u32;
        right_offset += right_counts[0] as u32;
        append_block_pairs(
            correspondence.dative_bonds().matched_pairs(),
            left_offset,
            right_offset,
            |id| id.0,
            &mut pairs,
        );
        left_offset += left_counts[1] as u32;
        right_offset += right_counts[1] as u32;
        append_block_pairs(
            correspondence.aromatic_systems().matched_pairs(),
            left_offset,
            right_offset,
            |id| id.0,
            &mut pairs,
        );
        left_offset += left_counts[2] as u32;
        right_offset += right_counts[2] as u32;
        append_block_pairs(
            correspondence.multicenter_bonds().matched_pairs(),
            left_offset,
            right_offset,
            |id| id.0,
            &mut pairs,
        );
        left_offset += left_counts[3] as u32;
        right_offset += right_counts[3] as u32;
        append_block_pairs(
            correspondence.noncovalent_bonds().matched_pairs(),
            left_offset,
            right_offset,
            |id| id.0,
            &mut pairs,
        );

        let combined = Correspondence::new(pairs, left_total, right_total)
            .expect("disjoint entity-kind correspondence blocks form a valid partial bijection");
        match self.0.constitution.map(&combined) {
            Ok(mapped) => Ok(Self::from_constitution(right_counts, mapped)),
            Err(TargetSymmetryMapError::DomainMismatch { .. }) => {
                unreachable!("combined left_total matches constitution.node_count()")
            }
            Err(TargetSymmetryMapError::UnmatchedMovedNode { node }) => {
                Err(HostSymmetryMapError::UnmatchedMovedEntity {
                    entity: decode_constitution_entity(self.0.counts, node),
                })
            }
        }
    }

    pub(super) fn counts(&self) -> [usize; 5] {
        self.0.counts
    }

    pub(super) fn atom_target_symmetry(&self) -> Option<&TargetSymmetry> {
        if self.0.constitution.is_trivial() {
            return None;
        }
        let atom_count = self.0.counts[0];
        if self.0.constitution.node_count() == atom_count {
            return Some(&self.0.constitution);
        }
        let atom = self.0.atom.get_or_init(|| {
            let pairs: Vec<(NodeId, NodeId)> = (0..atom_count as u32)
                .map(|v| (NodeId(v), NodeId(v)))
                .collect();
            let corr = Correspondence::new(pairs, self.0.constitution.node_count(), atom_count)
                .expect("atom prefix correspondence is a valid partial bijection");
            self.0
                .constitution
                .restrict(&corr)
                .expect("atom block is invariant under constitutional automorphisms")
        });
        (!atom.is_trivial()).then_some(atom)
    }

    pub(super) fn incidence_target_symmetry(&self) -> Option<&TargetSymmetry> {
        (!self.0.constitution.is_trivial()).then_some(&self.0.constitution)
    }
}

fn append_block_pairs<Id: Copy>(
    matched_pairs: &[(Id, Id)],
    left_offset: u32,
    right_offset: u32,
    raw: impl Fn(Id) -> u32,
    out: &mut Vec<(NodeId, NodeId)>,
) {
    for &(left, right) in matched_pairs {
        out.push((
            NodeId(left_offset + raw(left)),
            NodeId(right_offset + raw(right)),
        ));
    }
}

fn decode_constitution_entity(counts: [usize; 5], node: NodeId) -> Entity {
    let mut offset = node.index();
    for (kind, count) in CONSTITUTION_KINDS.into_iter().zip(counts) {
        if offset < count {
            return kind.with_id(offset as u32);
        }
        offset -= count;
    }
    unreachable!("constitution node index {node:?} out of bounds for counts {counts:?}")
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use strum::VariantArray;
    use umol_chem::element::Element;
    use umol_graph_core::{AutomorphismAlgorithm, Correspondence, NodeId, TargetSymmetry};

    use super::{HostSymmetry, HostSymmetryMapError};
    use crate::ir::edit::{AtomHandle, Edit, Edits};
    use crate::ir::entity::{DescriptionLevel, Entity, EntityKind};
    use crate::ir::id::{
        AromaticSystemId, AtomId, DativeBondId, MulticenterBondId, NoncovalentBondId,
    };
    use crate::ir::incidence::IncidenceLevel;
    use crate::ir::{
        AromaticSystemForm, ElementForm, Molecule, MoleculeCorrespondence, ReactionSpan,
    };
    use crate::mol_dsl;

    fn constitution_counts(molecule: &Molecule) -> [usize; 5] {
        [
            molecule.atoms().count(),
            molecule.dative_bonds().count(),
            molecule.aromatic_systems().count(),
            molecule.multicenter_bonds().count(),
            molecule.noncovalent_bonds().count(),
        ]
    }

    fn molecule_host_symmetry(
        molecule: &Molecule,
        algorithm: AutomorphismAlgorithm,
    ) -> HostSymmetry {
        let counts = constitution_counts(molecule);
        let gens = molecule.proper_generators(
            DescriptionLevel::Structure,
            IncidenceLevel::Constitution,
            algorithm,
        );
        let constitution = if gens.is_trivial() {
            TargetSymmetry::trivial(counts.iter().sum())
        } else if counts[1..].iter().all(|&c| c == 0) {
            gens.to_target_symmetry(molecule.raw_graph())
        } else {
            let incidence = molecule.incidence_graph(IncidenceLevel::Constitution);
            gens.to_target_symmetry(incidence.raw_graph())
        };
        HostSymmetry::from_constitution(counts, constitution)
    }

    fn identity_correspondence(molecule: &Molecule) -> MoleculeCorrespondence {
        MoleculeCorrespondence::new(
            Correspondence::identity(molecule.atoms().count()),
            Correspondence::identity(molecule.bonds().count()),
            Correspondence::identity(molecule.dative_bonds().count()),
            Correspondence::identity(molecule.aromatic_systems().count()),
            Correspondence::identity(molecule.multicenter_bonds().count()),
            Correspondence::identity(molecule.noncovalent_bonds().count()),
            Correspondence::identity(molecule.stereo_atoms().count()),
            Correspondence::identity(molecule.stereo_bonds().count()),
        )
    }

    fn orbit_vector(sym: &TargetSymmetry) -> Vec<NodeId> {
        (0..sym.node_count() as u32)
            .map(|v| sym.orbit_of(NodeId(v)))
            .collect()
    }

    #[rstest]
    fn test_host_symmetry_atom_target_symmetry() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<HostSymmetry>();

        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            // 1. Symmetric molecule without constitutional overlays: shares `constitution` directly.
            let diol =
                mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#);
            let diol_sym = molecule_host_symmetry(&diol, algorithm);
            assert_eq!(diol_sym.atom_count(), 4);
            assert!(!diol_sym.is_trivial());
            let diol_atom_sym = diol_sym.atom_target_symmetry().unwrap();
            assert!(diol_sym.0.atom.get().is_none());
            assert_eq!(
                orbit_vector(diol_atom_sym),
                vec![NodeId(0), NodeId(1), NodeId(1), NodeId(0)]
            );

            // 2. Two identical aromatic rings: lazy restriction onto 0..atom_count matches Topology.
            let ring = mol_dsl!(
                r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#
            );
            let two_rings = Molecule::combine_all([&ring, &ring]);
            let rings_sym = molecule_host_symmetry(&two_rings, algorithm);
            assert_eq!(rings_sym.atom_count(), 6);
            assert_eq!(rings_sym.counts(), [6, 0, 2, 0, 0]);
            assert!(!rings_sym.is_trivial());
            assert!(rings_sym.0.atom.get().is_none());

            let expected_topology = two_rings
                .proper_generators(
                    DescriptionLevel::Structure,
                    IncidenceLevel::Topology,
                    algorithm,
                )
                .to_target_symmetry(two_rings.raw_graph());
            let restricted = rings_sym.atom_target_symmetry().unwrap();
            assert!(rings_sym.0.atom.get().is_some());
            assert_eq!(orbit_vector(restricted), orbit_vector(&expected_topology));
            assert_eq!(restricted.orbit_count(), expected_topology.orbit_count());

            let inc_sym = rings_sym.incidence_target_symmetry().unwrap();
            assert_eq!(inc_sym.node_count(), 8);
            assert_eq!(inc_sym.orbit_of(NodeId(6)), NodeId(6));
            assert_eq!(inc_sym.orbit_of(NodeId(7)), NodeId(6));

            // 3. Asymmetric atoms with two identical empty aromatic systems: constitutional symmetry
            // swaps the empty overlays, while atom projection collapses to trivial (`None`).
            let mut two_empty_ar = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
            let mut editor = two_empty_ar.edit();
            let _ = editor.add_aromatic_system(&[], AromaticSystemForm::default());
            let _ = editor.add_aromatic_system(&[], AromaticSystemForm::default());
            two_empty_ar = editor.finish().unwrap();
            let empty_ar_sym = molecule_host_symmetry(&two_empty_ar, algorithm);
            assert!(!empty_ar_sym.is_trivial());
            assert!(empty_ar_sym.incidence_target_symmetry().is_some());
            assert!(empty_ar_sym.atom_target_symmetry().is_none());

            // 4. Asymmetric molecule: trivial on both domains.
            let asym = mol_dsl!(r#"{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#);
            let asym_sym = molecule_host_symmetry(&asym, algorithm);
            assert!(asym_sym.is_trivial());
            assert!(asym_sym.atom_target_symmetry().is_none());
            assert!(asym_sym.incidence_target_symmetry().is_none());
        }
    }

    #[rstest]
    #[case::diol_one_site(
        mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        vec![AtomId(0)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3)],
        true,
    )]
    #[case::three_copies_one_touched(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        ]),
        vec![AtomId(0)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(2), NodeId(3)],
        false,
    )]
    #[case::three_copies_reordered_duplicates(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
            &mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#),
        ]),
        vec![AtomId(1), AtomId(0), AtomId(1)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(2), NodeId(3)],
        false,
    )]
    #[case::two_aromatic_rings_stabilize_ring_zero(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        ]),
        vec![AtomId(0), AtomId(1)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4), NodeId(4), NodeId(6), NodeId(7)],
        false,
    )]
    #[case::two_dative_complexes_stabilize_one(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        ]),
        vec![AtomId(0)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4), NodeId(5)],
        true,
    )]
    #[case::two_multicenter_complexes_stabilize_one(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,0,1]"}]}"#),
        ]),
        vec![AtomId(0)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4), NodeId(3), NodeId(6), NodeId(7)],
        false,
    )]
    #[case::two_noncovalent_pairs_stabilize_one(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        ]),
        vec![AtomId(0)],
        vec![NodeId(0), NodeId(1), NodeId(2), NodeId(3), NodeId(4), NodeId(5)],
        true,
    )]
    fn test_host_symmetry_stabilize(
        #[case] molecule: Molecule,
        #[case] fixed: Vec<AtomId>,
        #[case] expected_incidence_orbits: Vec<NodeId>,
        #[case] expected_trivial: bool,
    ) {
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let sym = molecule_host_symmetry(&molecule, algorithm);
            let stabilized = sym.stabilize(&fixed).expect("fixed atoms are in range");
            assert_eq!(stabilized.atom_count(), molecule.atoms().count());
            assert_eq!(stabilized.is_trivial(), expected_trivial);
            assert_eq!(
                orbit_vector(&stabilized.0.constitution),
                expected_incidence_orbits
            );
            let expected_atom_orbits = &expected_incidence_orbits[..molecule.atoms().count()];
            match stabilized.atom_target_symmetry() {
                Some(atom_sym) => assert_eq!(orbit_vector(atom_sym), expected_atom_orbits),
                None => {
                    let identity: Vec<NodeId> =
                        (0..molecule.atoms().count() as u32).map(NodeId).collect();
                    assert_eq!(expected_atom_orbits, identity.as_slice());
                }
            }
            let idempotent = stabilized
                .stabilize(&fixed)
                .expect("stabilizing again with the same fixed atoms succeeds");
            assert_eq!(
                orbit_vector(&idempotent.0.constitution),
                expected_incidence_orbits
            );
        }
    }

    #[rstest]
    #[case::empty_molecule(Molecule::new(), vec![])]
    #[case::trivial_molecule(
        mol_dsl!(r#"{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        vec![AtomId(0), AtomId(2)],
    )]
    #[case::non_trivial_empty_fixed(
        mol_dsl!(r#"{:atoms ["C" "O" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        vec![],
    )]
    #[case::already_fixed_center_atom(
        mol_dsl!(r#"{:atoms ["C" "O" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        vec![AtomId(1)],
    )]
    fn test_host_symmetry_stabilize_identity(
        #[case] molecule: Molecule,
        #[case] fixed: Vec<AtomId>,
    ) {
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let sym = molecule_host_symmetry(&molecule, algorithm);
            let stabilized = sym.stabilize(&fixed).expect("fixed atoms are in range");
            assert_eq!(stabilized.atom_count(), sym.atom_count());
            assert_eq!(stabilized.is_trivial(), sym.is_trivial());
            assert_eq!(
                orbit_vector(&stabilized.0.constitution),
                orbit_vector(&sym.0.constitution)
            );
        }
    }

    #[rstest]
    #[case::empty_molecule_oob(Molecule::new(), vec![AtomId(0)])]
    #[case::trivial_molecule_oob(
        mol_dsl!(r#"{:atoms ["C" "N"] :bonds [[0 1 "1"]]}"#),
        vec![AtomId(2)],
    )]
    #[case::non_trivial_molecule_oob(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        vec![AtomId(2)],
    )]
    #[case::overlay_pseudonode_rejected_non_trivial(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        vec![AtomId(3)],
    )]
    #[case::overlay_pseudonode_rejected_trivial(
        mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        vec![AtomId(2)],
    )]
    #[case::mixed_valid_and_overlay_pseudonode(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        vec![AtomId(0), AtomId(3)],
    )]
    fn test_host_symmetry_stabilize_error(#[case] molecule: Molecule, #[case] fixed: Vec<AtomId>) {
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let sym = molecule_host_symmetry(&molecule, algorithm);
            assert!(sym.stabilize(&fixed).is_none());
        }
    }

    #[rstest]
    fn test_host_symmetry_map() {
        // 1. Tracked edit (`Molecule::tracked_apply`): 3 identical C-O copies; edit copy 0 atom 0
        // to N while deleting nothing, then map stabilized symmetry across the returned witness.
        let copy = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let three_copies = Molecule::combine_all([&copy, &copy, &copy]);
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let g0 = molecule_host_symmetry(&three_copies, algorithm);
            let g1 = g0.stabilize(&[AtomId(0), AtomId(1)]).unwrap();

            let (m1, corr_apply) = three_copies
                .clone()
                .tracked_apply(Edits::from_iter([Edit::ModifyAtomElements {
                    changes: vec![(
                        AtomHandle::Id(AtomId(0)),
                        ElementForm::Lit(Element::C),
                        ElementForm::Lit(Element::N),
                    )],
                }]))
                .unwrap();
            let mapped_apply = g1.map(&corr_apply).unwrap();
            assert_eq!(mapped_apply.atom_count(), m1.atoms().count());
            assert!(!mapped_apply.is_trivial());
            assert_eq!(
                orbit_vector(mapped_apply.atom_target_symmetry().unwrap()),
                vec![
                    NodeId(0),
                    NodeId(1),
                    NodeId(2),
                    NodeId(3),
                    NodeId(2),
                    NodeId(3)
                ]
            );

            // 2. ReactionSpan::correspondence(): compact out touched copy 0 (atoms 0, 1) and add a new
            // aromatic ring overlay on fresh atoms; verifies compaction + extension + adding overlays.
            let ring = mol_dsl!(
                r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#
            );
            let rhs = Molecule::combine_all([&ring, &copy, &copy]);
            let atom_corr = Correspondence::new(
                vec![
                    (AtomId(2), AtomId(3)),
                    (AtomId(3), AtomId(4)),
                    (AtomId(4), AtomId(5)),
                    (AtomId(5), AtomId(6)),
                ],
                three_copies.atoms().count(),
                rhs.atoms().count(),
            )
            .unwrap();
            let mol_corr = MoleculeCorrespondence::induce(&three_copies, &rhs, atom_corr).unwrap();
            let span = ReactionSpan::superimpose(&three_copies, &rhs, &mol_corr).unwrap();
            let span_corr = span.correspondence();

            let mapped_span = g1.map(&span_corr).unwrap();
            assert_eq!(mapped_span.atom_count(), 7);
            assert_eq!(mapped_span.counts(), [7, 0, 1, 0, 0]);
            assert!(!mapped_span.is_trivial());
            // `ReactionSpan::superimpose` places preserved atoms first (0..4, swapping copies 0-1 and
            // 2-3) and newly created ring atoms after (4..7, plus overlay node 7), all fixed.
            assert_eq!(
                orbit_vector(mapped_span.incidence_target_symmetry().unwrap()),
                vec![
                    NodeId(0),
                    NodeId(1),
                    NodeId(0),
                    NodeId(1),
                    NodeId(4),
                    NodeId(5),
                    NodeId(6),
                    NodeId(7),
                ]
            );
            assert_eq!(
                orbit_vector(mapped_span.atom_target_symmetry().unwrap()),
                vec![
                    NodeId(0),
                    NodeId(1),
                    NodeId(0),
                    NodeId(1),
                    NodeId(4),
                    NodeId(5),
                    NodeId(6),
                ]
            );

            // 3. Removing an overlay on a stabilized ring while keeping another symmetric aromatic ring.
            let two_rings = Molecule::combine_all([&ring, &ring]);
            let two_rings_sym = molecule_host_symmetry(&two_rings, algorithm)
                .stabilize(&[AtomId(0), AtomId(1), AtomId(2)])
                .unwrap();
            let stripped_and_ring = Molecule::combine_all([
                &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
                &ring,
            ]);
            let strip_corr = MoleculeCorrespondence::induce(
                &two_rings,
                &stripped_and_ring,
                Correspondence::identity(6),
            )
            .unwrap();
            let mapped_strip = two_rings_sym.map(&strip_corr).unwrap();
            assert_eq!(mapped_strip.counts(), [6, 0, 1, 0, 0]);
            assert!(!mapped_strip.is_trivial());
            assert_eq!(
                orbit_vector(mapped_strip.incidence_target_symmetry().unwrap()),
                vec![
                    NodeId(0),
                    NodeId(1),
                    NodeId(2),
                    NodeId(3),
                    NodeId(4),
                    NodeId(4),
                    NodeId(6),
                ]
            );
            assert_eq!(
                orbit_vector(mapped_strip.atom_target_symmetry().unwrap()),
                vec![
                    NodeId(0),
                    NodeId(1),
                    NodeId(2),
                    NodeId(3),
                    NodeId(4),
                    NodeId(4),
                ]
            );

            // 4. Composition law: mapping sequentially equals mapping along the composed witness.
            let composed_corr = corr_apply.compose(&span_corr).unwrap();
            let mapped_seq = mapped_apply.map(&span_corr).unwrap();
            let mapped_composed = g1.map(&composed_corr).unwrap();
            assert_eq!(mapped_seq.counts(), mapped_composed.counts());
            assert_eq!(
                orbit_vector(&mapped_seq.0.constitution),
                orbit_vector(&mapped_composed.0.constitution)
            );

            // 5. Trivial symmetry updates counts when mapped across a domain-changing correspondence.
            let trivial_mapped = HostSymmetry::trivial(constitution_counts(&three_copies))
                .map(&span_corr)
                .unwrap();
            assert!(trivial_mapped.is_trivial());
            assert_eq!(trivial_mapped.atom_count(), 7);
            assert_eq!(trivial_mapped.counts(), [7, 0, 1, 0, 0]);
        }
    }

    #[rstest]
    #[case::no_overlays(mol_dsl!(r#"{:atoms ["O" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#))]
    #[case::with_overlays(Molecule::combine_all([
        &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
    ]))]
    #[case::trivial(mol_dsl!(r#"{:atoms ["C" "N" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#))]
    fn test_host_symmetry_map_identity(#[case] molecule: Molecule) {
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let sym = molecule_host_symmetry(&molecule, algorithm);
            let id_corr = identity_correspondence(&molecule);
            let mapped = sym.map(&id_corr).unwrap();
            assert_eq!(mapped.atom_count(), sym.atom_count());
            assert_eq!(mapped.counts(), sym.counts());
            assert_eq!(mapped.is_trivial(), sym.is_trivial());
            assert_eq!(
                orbit_vector(&mapped.0.constitution),
                orbit_vector(&sym.0.constitution)
            );
        }
    }

    #[rstest]
    #[case::domain_mismatch_atom_trivial(
        HostSymmetry::trivial([2, 0, 0, 0, 0]),
        MoleculeCorrespondence::new(
            Correspondence::new(vec![], 3, 3).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        HostSymmetryMapError::DomainMismatch {
            kind: EntityKind::Atom,
            expected: 2,
            actual: 3,
        },
    )]
    #[case::domain_mismatch_dative_bond(
        HostSymmetry::trivial([2, 1, 0, 0, 0]),
        MoleculeCorrespondence::new(
            Correspondence::identity(2),
            Correspondence::empty(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        HostSymmetryMapError::DomainMismatch {
            kind: EntityKind::DativeBond,
            expected: 1,
            actual: 0,
        },
    )]
    #[case::domain_mismatch_aromatic_system(
        HostSymmetry::trivial([3, 0, 1, 0, 0]),
        MoleculeCorrespondence::new(
            Correspondence::identity(3),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 2, 2).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        HostSymmetryMapError::DomainMismatch {
            kind: EntityKind::AromaticSystem,
            expected: 1,
            actual: 2,
        },
    )]
    #[case::domain_mismatch_multicenter_bond(
        HostSymmetry::trivial([3, 0, 0, 1, 0]),
        MoleculeCorrespondence::new(
            Correspondence::identity(3),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 0, 0).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        HostSymmetryMapError::DomainMismatch {
            kind: EntityKind::MulticenterBond,
            expected: 1,
            actual: 0,
        },
    )]
    #[case::domain_mismatch_noncovalent_bond(
        HostSymmetry::trivial([2, 0, 0, 0, 1]),
        MoleculeCorrespondence::new(
            Correspondence::identity(2),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![], 2, 2).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        HostSymmetryMapError::DomainMismatch {
            kind: EntityKind::NoncovalentBond,
            expected: 1,
            actual: 2,
        },
    )]
    fn test_host_symmetry_map_domain_mismatch(
        #[case] sym: HostSymmetry,
        #[case] correspondence: MoleculeCorrespondence,
        #[case] expected: HostSymmetryMapError,
    ) {
        assert_eq!(sym.map(&correspondence).unwrap_err(), expected);
    }

    #[rstest]
    #[case::unmatched_moved_atom(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        MoleculeCorrespondence::new(
            Correspondence::new(vec![(AtomId(0), AtomId(0))], 2, 1).unwrap(),
            Correspondence::new(vec![], 1, 0).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::Atom(AtomId(1)),
    )]
    #[case::unmatched_moved_dative_bond(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        ]),
        MoleculeCorrespondence::new(
            Correspondence::identity(4),
            Correspondence::empty(),
            Correspondence::new(vec![(DativeBondId(1), DativeBondId(0))], 2, 1).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::DativeBond(DativeBondId(0)),
    )]
    #[case::unmatched_moved_aromatic_system(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]] :aromatic-systems [{:atoms [0 1 2] :attrs "[2,1,1]"}]}"#),
        ]),
        MoleculeCorrespondence::new(
            Correspondence::identity(6),
            Correspondence::identity(6),
            Correspondence::empty(),
            Correspondence::new(vec![(AromaticSystemId(0), AromaticSystemId(0))], 2, 1).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::AromaticSystem(AromaticSystemId(1)),
    )]
    #[case::unmatched_moved_multicenter_bond(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[2,0,0]"}]}"#),
            &mol_dsl!(r#"{:atoms ["B" "H" "B"] :bonds [] :multicenter-bonds [{:atoms [0 1 2] :attrs "[2,0,0]"}]}"#),
        ]),
        MoleculeCorrespondence::new(
            Correspondence::identity(6),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![(MulticenterBondId(0), MulticenterBondId(0))], 2, 1).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::MulticenterBond(MulticenterBondId(1)),
    )]
    #[case::unmatched_moved_noncovalent_bond(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
            &mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        ]),
        MoleculeCorrespondence::new(
            Correspondence::identity(4),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::new(vec![(NoncovalentBondId(1), NoncovalentBondId(0))], 2, 1).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::NoncovalentBond(NoncovalentBondId(0)),
    )]
    #[case::unmatched_moved_atom_precedes_overlay(
        Molecule::combine_all([
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
            &mol_dsl!(r#"{:atoms ["N" "B"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]}"#),
        ]),
        MoleculeCorrespondence::new(
            Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))], 4, 2).unwrap(),
            Correspondence::empty(),
            Correspondence::new(vec![(DativeBondId(0), DativeBondId(0))], 2, 1).unwrap(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
            Correspondence::empty(),
        ),
        Entity::Atom(AtomId(2)),
    )]
    fn test_host_symmetry_map_unmatched_moved_entity(
        #[case] molecule: Molecule,
        #[case] correspondence: MoleculeCorrespondence,
        #[case] expected_entity: Entity,
    ) {
        for &algorithm in AutomorphismAlgorithm::VARIANTS {
            let sym = molecule_host_symmetry(&molecule, algorithm);
            assert_eq!(
                sym.map(&correspondence).unwrap_err(),
                HostSymmetryMapError::UnmatchedMovedEntity {
                    entity: expected_entity,
                }
            );
        }
    }
}
