//! The attributed pushout of two molecules: glue `self` and `other` on a shared subgraph, meeting
//! atom / bond / overlay data and combining molecule constraints where they coincide — the umol-graph-ir
//! attribute layer over graph-core's structural `pushout`. A child of `molecule` so it reaches the
//! private overlay relation-sets directly, without exposing raw accessors.

use std::sync::Arc;

use umol_graph_core::{Correspondence, EdgeId, GraphCorrespondence, NodeId};
use umol_perm::{DynPermutation, Permutation};

use super::super::atom::AtomForm;
use super::super::bond::BondForm;
use super::super::constraint::Constraints;
use super::super::correspondence::MoleculeCorrespondence;
use super::super::entity::EntityKind;
use super::super::id::{AtomId, BondId};
use super::super::ligand::StereoLigand;
use super::super::traits::Lattice;
use super::{ConstraintFrameActionMap, Molecule, MoleculeEntries};

/// The two input-to-result correspondences of a molecule pushout.
///
/// Operation-produced components cover their respective inputs and have equal target counts
/// for all eight entity kinds. Public fields may be assembled independently; agreement with
/// a particular result molecule is contextual.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MoleculePushoutCorrespondence {
    /// Maps the left input into the result, retaining its entity ids.
    pub left: MoleculeCorrespondence,
    /// Maps the right input into the result, identifying coincident entities and appending others.
    pub right: MoleculeCorrespondence,
}

impl Molecule {
    /// Glue `self` (left) and `other` (right) over `overlap` (a common subgraph — its edges the
    /// coincident bonds), meeting atom / bond / overlay data at coincident entities and combining the
    /// two molecule-constraint sets; `None` when any coincident `meet` is `⊥` (the overlap is
    /// inadmissible). Coincident overlays keep `self`'s participant frame and align `other`'s
    /// complete inline assertion to it before the meet; right-only overlays preserve their
    /// remapped right frame. Frame-relative right constraints are transported by the same unique
    /// alignment before their entity ids are remapped into the pushout.
    /// Returns `None` also when overlays or their frame alignment cannot form an integral result.
    /// The overlap must describe the supplied atom-bond graphs.
    /// Use [`Self::tracked_meet_pushout`] to obtain the input mappings.
    pub fn meet_pushout(
        &self,
        other: &Molecule,
        overlap: &GraphCorrespondence,
    ) -> Option<Molecule> {
        self.tracked_meet_pushout(other, overlap)
            .map(|(object, _)| object)
    }

    /// Glue two molecules and return the result with both input-to-result correspondences.
    ///
    /// Produces the same molecule and has the same absence conditions as [`Self::meet_pushout`].
    /// Both mappings use the result's full entity counts, independently of the other mapping.
    pub fn tracked_meet_pushout(
        &self,
        other: &Molecule,
        overlap: &GraphCorrespondence,
    ) -> Option<(Molecule, MoleculePushoutCorrespondence)> {
        let (graph, po) = self.raw_graph().tracked_pushout(other.raw_graph(), overlap);

        let mut atoms: Vec<AtomForm> = Vec::with_capacity(graph.node_count());
        for node in 0..graph.node_count() as u32 {
            let object = NodeId(node);
            let atom = match (
                po.left.nodes().left_of(object),
                po.right.nodes().left_of(object),
            ) {
                (Some(l), Some(r)) => self
                    .atom(AtomId::from(l))
                    .attributes()
                    .meet(other.atom(AtomId::from(r)).attributes())?,
                (Some(l), None) => self.atom(AtomId::from(l)).attributes().clone(),
                (None, Some(r)) => other.atom(AtomId::from(r)).attributes().clone(),
                (None, None) => unreachable!("a glued node originates from a side"),
            };
            atoms.push(atom);
        }

        let mut bonds: Vec<(AtomId, AtomId, BondForm)> = Vec::with_capacity(graph.edge_count());
        for edge in 0..graph.edge_count() as u32 {
            let object = EdgeId(edge);
            let [u, v] = graph.edge_endpoints(object);
            let bond = match (
                po.left.edges().left_of(object),
                po.right.edges().left_of(object),
            ) {
                (Some(l), Some(r)) => self
                    .bond(BondId::from(l))
                    .attributes()
                    .meet(other.bond(BondId::from(r)).attributes())?,
                (Some(l), None) => self.bond(BondId::from(l)).attributes().clone(),
                (None, Some(r)) => other.bond(BondId::from(r)).attributes().clone(),
                (None, None) => unreachable!("a glued edge originates from a side"),
            };
            bonds.push((AtomId::from(u), AtomId::from(v), bond));
        }

        // Overlays glue over the same pushout: relabel `other`'s participants into the glue space
        // (`self` already keeps its ids), then merge coinciding overlays by `meet`; non-coinciding
        // ones are appended (context). `⊥` on any coincident meet makes the whole glue inadmissible.

        let aromatic = self
            .aromatic_systems
            .glue(&other.aromatic_systems, &po.right)?
            .into_entries();
        let multicenter = self
            .multicenter_bonds
            .glue(&other.multicenter_bonds, &po.right)?
            .into_entries();

        let dative = self
            .dative_bonds
            .glue(&other.dative_bonds, &po.right)?
            .into_entries();

        let noncovalent = self
            .noncovalent_bonds
            .glue(&other.noncovalent_bonds, &po.right)?
            .into_entries();

        // Stereo overlays differ: ligand order is meaningful (the coset is frame-relative), but a
        // pure id-remap preserves the sequence and leaves the coset untouched. So the glue keeps
        // `self`'s ligand frame as-is; where a relabelled `other` overlay coincides with a `self`
        // site (same site + ligand multiset), its coset is reframed onto `self`'s frame before the
        // two meet. A same-site/different-ligand collision leaves two overlays on one site, which
        // checked molecule publication rejects.
        let stereo_atoms = self
            .stereo_atoms
            .glue(&other.stereo_atoms, &po.right)?
            .into_entries();
        let stereo_bonds = self
            .stereo_bonds
            .glue(&other.stereo_bonds, &po.right)?
            .into_entries();

        let mut object = Molecule::try_from_entries(MoleculeEntries {
            atoms,
            bonds,
            dative,
            aromatic,
            multicenter,
            noncovalent,
            stereo_atoms,
            stereo_bonds,
            constraints: Constraints::new(),
        })
        .ok()?;

        let atom_correspondence = |nodes: &Correspondence<NodeId>| {
            Correspondence::new(
                nodes
                    .matched_pairs()
                    .iter()
                    .map(|&(left, right)| (AtomId::from(left), AtomId::from(right)))
                    .collect(),
                nodes.left_count(),
                nodes.right_count(),
            )
            .expect("graph pushout preserves atom correspondence invariants")
        };
        let left =
            MoleculeCorrespondence::induce(self, &object, atom_correspondence(po.left.nodes()))?;
        let right =
            MoleculeCorrespondence::induce(other, &object, atom_correspondence(po.right.nodes()))?;

        // The right embedding relabels ids but preserves each source participant sequence.
        // Collect only actions requested by right-side frame-relative constraints; the common
        // frame-invariant case allocates no action map.
        let action_domain = other.constraints.frame_action_domain();
        let right_constraints = if [
            EntityKind::DativeBond,
            EntityKind::AromaticSystem,
            EntityKind::MulticenterBond,
            EntityKind::NoncovalentBond,
            EntityKind::StereoAtom,
            EntityKind::StereoBond,
        ]
        .into_iter()
        .all(|entity_kind| action_domain.count(entity_kind) == 0)
        {
            other.raw_constraints().clone()
        } else {
            let mut actions = ConstraintFrameActionMap::default();

            for id in other
                .dative_bonds
                .ids()
                .filter(|&id| action_domain.contains_dative_bond(id))
            {
                let target_id = right.dative_bonds().right_of(id)?;
                let mapped = other
                    .dative_bonds
                    .donors(id)
                    .map(|atom| right.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?;
                let target = object.dative_bonds.donors(target_id).collect::<Vec<_>>();
                actions.insert_dative_bond(id, DynPermutation::between(&mapped, &target)?);
            }
            for id in other
                .aromatic_systems
                .ids()
                .filter(|&id| action_domain.contains_aromatic_system(id))
            {
                let target_id = right.aromatic_systems().right_of(id)?;
                let mapped = other
                    .aromatic_systems
                    .atoms(id)
                    .map(|atom| right.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?;
                let target = object.aromatic_systems.atoms(target_id).collect::<Vec<_>>();
                actions.insert_aromatic_system(id, DynPermutation::between(&mapped, &target)?);
            }
            for id in other
                .multicenter_bonds
                .ids()
                .filter(|&id| action_domain.contains_multicenter_bond(id))
            {
                let target_id = right.multicenter_bonds().right_of(id)?;
                let mapped = other
                    .multicenter_bonds
                    .atoms(id)
                    .map(|atom| right.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?;
                let target = object
                    .multicenter_bonds
                    .atoms(target_id)
                    .collect::<Vec<_>>();
                actions.insert_multicenter_bond(id, DynPermutation::between(&mapped, &target)?);
            }
            for id in other
                .noncovalent_bonds
                .ids()
                .filter(|&id| action_domain.contains_noncovalent_bond(id))
            {
                let target_id = right.noncovalent_bonds().right_of(id)?;
                let mapped = other
                    .noncovalent_bonds
                    .atoms(id)
                    .into_iter()
                    .map(|atom| right.atoms().right_of(atom))
                    .collect::<Option<Vec<_>>>()?;
                actions.insert_noncovalent_bond(
                    id,
                    DynPermutation::between(&mapped, &object.noncovalent_bonds.atoms(target_id))?,
                );
            }
            for id in other
                .stereo_atoms
                .ids()
                .filter(|&id| action_domain.contains_stereo_atom(id))
            {
                let target_id = right.stereo_atoms().right_of(id)?;
                let mapped = other
                    .stereo_atoms
                    .ligands(id)
                    .iter()
                    .map(|ligand| {
                        right
                            .atoms()
                            .right_of(ligand.atom_id)
                            .map(|atom| StereoLigand::new(atom, ligand.kind))
                    })
                    .collect::<Option<Vec<_>>>()?;
                actions.insert_stereo_atom(
                    id,
                    Permutation::between(&mapped, object.stereo_atoms.ligands(target_id))?,
                );
            }
            for id in other
                .stereo_bonds
                .ids()
                .filter(|&id| action_domain.contains_stereo_bond(id))
            {
                let target_id = right.stereo_bonds().right_of(id)?;
                let mapped = other
                    .stereo_bonds
                    .ligands(id)
                    .iter()
                    .map(|ligand| {
                        right
                            .atoms()
                            .right_of(ligand.atom_id)
                            .map(|atom| StereoLigand::new(atom, ligand.kind))
                    })
                    .collect::<Option<Vec<_>>>()?;
                actions.insert_stereo_bond(
                    id,
                    Permutation::between(&mapped, object.stereo_bonds.ligands(target_id))?,
                );
            }

            other
                .raw_constraints()
                .clone()
                .reframe_by_actions(&actions)
                .ok()?
        };

        // Molecule-level constraints: `self`'s hold in the glue as-is (it keeps `self`'s ids and
        // frames); `other`'s are first transported into the retained object frames, then
        // re-anchored through the `right` embedding. Conjunction, deduplicated.
        let mut constraints = self.raw_constraints().clone();
        for constraint in right_constraints {
            let remapped = constraint.map(&right);
            if !constraints.iter().any(|existing| existing == &remapped) {
                constraints.push(remapped);
            }
        }
        object.constraints = Arc::new(constraints);

        Some((object, MoleculePushoutCorrespondence { left, right }))
    }
}

#[cfg(test)]
mod tests {
    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_core::Correspondence;

    use super::super::super::aromatic::AromaticSystemForm;
    use super::super::super::constraint::{
        AtomConstraintForm, Constraint, RelationalConstraint, StereoAtomConstraintForm,
        StereoBondConstraintForm, StereoLigandPair, TopicityForm, TopicityRelationForm,
    };
    use super::super::super::entity::EntityKind;
    use super::super::super::id::{
        NoncovalentBondId, StereoAtomId, StereoBondId, StereoLigandPosition,
    };
    use super::super::super::ligand::{StereoLigand, StereoLigandKind};
    use super::super::super::multicenter::MulticenterBondForm;
    use super::super::super::noncovalent::NoncovalentBondForm;
    use super::super::super::stereo::{StereoAtomForm, StereoBondForm, StereoKind};
    use super::super::super::Topicity;
    use super::*;

    // A single shared atom (node 0 ↔ node 0), no shared bond; each side has one unmatched atom.
    #[fixture]
    fn overlap() -> GraphCorrespondence {
        GraphCorrespondence::new(
            Correspondence::new(vec![(NodeId(0), NodeId(0))], 2, 2)
                .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new(vec![], 1, 1)
                .expect("correspondence producer preserves partial-bijection invariants"),
        )
    }

    #[rstest]
    fn test_molecule_tracked_meet_pushout_empty() {
        let molecule = Molecule::new();
        let overlap = GraphCorrespondence::new(Correspondence::empty(), Correspondence::empty());
        let expected = MoleculePushoutCorrespondence {
            left: MoleculeCorrespondence::empty(),
            right: MoleculeCorrespondence::empty(),
        };

        assert_eq!(
            molecule.meet_pushout(&molecule, &overlap),
            Some(Molecule::new())
        );
        assert_eq!(
            molecule.tracked_meet_pushout(&molecule, &overlap),
            Some((Molecule::new(), expected)),
        );
    }

    // meet_pushout glues over the shared atom: `object` keeps left's ids, appends right's unmatched
    // atom, and the shared atom carries the two sides' meet (either order → the more specific).
    #[rstest]
    #[case::top_meets_element(AtomForm::default(), AtomForm::from_element(Element::C), Element::C)]
    #[case::element_meets_top(AtomForm::from_element(Element::C), AtomForm::default(), Element::C)]
    fn test_molecule_meet_pushout(
        overlap: GraphCorrespondence,
        #[case] left_shared: AtomForm,
        #[case] right_shared: AtomForm,
        #[case] shared_element: Element,
    ) {
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![left_shared, AtomForm::from_element(Element::N)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![right_shared, AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(shared_element),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
            ],
            ..Default::default()
        });
        let (object, result) = left.tracked_meet_pushout(&right, &overlap).unwrap();
        assert_eq!(object, expected);
        assert_eq!(left.meet_pushout(&right, &overlap), Some(expected));
        assert_eq!(
            result.left,
            MoleculeCorrespondence::new(
                Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(1))], 2, 3)
                    .unwrap(),
                Correspondence::new(vec![(BondId(0), BondId(0))], 1, 2).unwrap(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
            )
        );
        assert_eq!(
            result.right,
            MoleculeCorrespondence::new(
                Correspondence::new(vec![(AtomId(0), AtomId(0)), (AtomId(1), AtomId(2))], 2, 3)
                    .unwrap(),
                Correspondence::new(vec![(BondId(0), BondId(1))], 1, 2).unwrap(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
                Correspondence::empty(),
            )
        );
    }

    // The glue is inadmissible (`None`) when it would be malformed: a coincident-atom meet is `⊥`
    // (`carbon_nitrogen` / `oxygen_nitrogen`), or publication integrity fails — here two aromatic
    // systems that share glue atom 0 (`[0,1]` from left, `[0,2]` from right's unmatched atom), which
    // checked molecule publication rejects.
    #[rstest]
    #[case::carbon_nitrogen(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C), AtomForm::from_element(Element::N)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::N), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
    )]
    #[case::oxygen_nitrogen(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::O), AtomForm::from_element(Element::N)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::N), AtomForm::from_element(Element::O)],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            ..Default::default()
        }),
    )]
    #[case::aromatic_overlap(
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            aromatic: vec![(vec![AtomId(0), AtomId(1)], AromaticSystemForm::default())],
            constraints: Constraints::new(),
            ..Default::default()
        }),
        Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 2],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            aromatic: vec![(vec![AtomId(0), AtomId(1)], AromaticSystemForm::default())],
            constraints: Constraints::new(),
            ..Default::default()
        }),
    )]
    fn test_molecule_meet_pushout_inadmissible(
        overlap: GraphCorrespondence,
        #[case] left: Molecule,
        #[case] right: Molecule,
    ) {
        assert_eq!(left.meet_pushout(&right, &overlap), None);
        assert_eq!(left.tracked_meet_pushout(&right, &overlap), None);
    }

    // The crossing node correspondence reverses each right-side participant pair. Coincident
    // overlays meet in the retained left frame; disjoint right overlays preserve their remapped
    // right frame, with electron counts still attached to the corresponding atoms.
    #[rstest]
    fn test_molecule_meet_pushout_overlays() {
        let full_overlap = GraphCorrespondence::new(
            Correspondence::new(
                vec![
                    (NodeId(0), NodeId(1)),
                    (NodeId(1), NodeId(0)),
                    (NodeId(2), NodeId(3)),
                    (NodeId(3), NodeId(2)),
                ],
                4,
                4,
            )
            .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new(vec![], 0, 0)
                .expect("correspondence producer preserves partial-bijection invariants"),
        );
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            aromatic: vec![(
                vec![AtomId(0), AtomId(1)],
                AromaticSystemForm::from_electrons(vec![1, 2]),
            )],
            multicenter: vec![(
                vec![AtomId(0), AtomId(1)],
                MulticenterBondForm::from_electrons(vec![7, 11]),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            aromatic: vec![
                (
                    vec![AtomId(0), AtomId(1)],
                    AromaticSystemForm::from_electrons(vec![2, 1]),
                ),
                (
                    vec![AtomId(2), AtomId(3)],
                    AromaticSystemForm::from_electrons(vec![5, 3]),
                ),
            ],
            multicenter: vec![
                (
                    vec![AtomId(0), AtomId(1)],
                    MulticenterBondForm::from_electrons(vec![11, 7]),
                ),
                (
                    vec![AtomId(2), AtomId(3)],
                    MulticenterBondForm::from_electrons(vec![17, 13]),
                ),
            ],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::from_element(Element::C); 4],
            aromatic: vec![
                (
                    vec![AtomId(0), AtomId(1)],
                    AromaticSystemForm::from_electrons(vec![1, 2]),
                ),
                (
                    vec![AtomId(3), AtomId(2)],
                    AromaticSystemForm::from_electrons(vec![5, 3]),
                ),
            ],
            multicenter: vec![
                (
                    vec![AtomId(0), AtomId(1)],
                    MulticenterBondForm::from_electrons(vec![7, 11]),
                ),
                (
                    vec![AtomId(3), AtomId(2)],
                    MulticenterBondForm::from_electrons(vec![17, 13]),
                ),
            ],
            constraints: Constraints::new(),
            ..Default::default()
        });
        assert_eq!(
            left.meet_pushout(&right, &full_overlap),
            Some(expected.clone())
        );
        assert_eq!(
            left.tracked_meet_pushout(&right, &full_overlap)
                .map(|(object, _)| object),
            Some(expected),
        );
    }

    // Molecule-level constraints are carried and re-anchored: `self`'s stay put; `other`'s are remapped
    // through the embedding — `other`'s atom 1 becomes glue atom 2.
    #[rstest]
    #[case::atom_valences(4, 2)]
    fn test_molecule_meet_pushout_constraints(
        overlap: GraphCorrespondence,
        #[case] left_valence: i64,
        #[case] right_valence: i64,
    ) {
        let left = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            constraints: Constraints::from(vec![Constraint::Atom(
                AtomId(0),
                AtomConstraintForm::valence(left_valence),
            )]),
            ..Default::default()
        });
        let right = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![(AtomId(0), AtomId(1), BondForm::from_order(1))],
            constraints: Constraints::from(vec![Constraint::Atom(
                AtomId(1),
                AtomConstraintForm::valence(right_valence),
            )]),
            ..Default::default()
        });
        let expected = Molecule::from_entries(MoleculeEntries {
            atoms: vec![
                AtomForm::from_element(Element::C),
                AtomForm::from_element(Element::N),
                AtomForm::from_element(Element::O),
            ],
            bonds: vec![
                (AtomId(0), AtomId(1), BondForm::from_order(1)),
                (AtomId(0), AtomId(2), BondForm::from_order(1)),
            ],
            constraints: Constraints::from(vec![
                Constraint::Atom(AtomId(0), AtomConstraintForm::valence(left_valence)),
                Constraint::Atom(AtomId(2), AtomConstraintForm::valence(right_valence)),
            ]),
            ..Default::default()
        });
        assert_eq!(left.meet_pushout(&right, &overlap), Some(expected.clone()));
        assert_eq!(
            left.tracked_meet_pushout(&right, &overlap)
                .map(|(object, _)| object),
            Some(expected),
        );
    }

    #[rstest]
    #[case::noncovalent_bond(EntityKind::NoncovalentBond)]
    #[case::stereo_atom(EntityKind::StereoAtom)]
    #[case::stereo_bond(EntityKind::StereoBond)]
    fn test_molecule_meet_pushout_constraint_frame(#[case] entity_kind: EntityKind) {
        let topicity = |first: usize, second: usize| TopicityForm {
            pair: StereoLigandPair::new(
                StereoLigandPosition::from(first),
                StereoLigandPosition::from(second),
            ),
            relation: TopicityRelationForm::Lit(Topicity::Homotopic),
        };
        let (left_entries, right_entries, expected_constraint) = match entity_kind {
            EntityKind::NoncovalentBond => (
                MoleculeEntries {
                    atoms: vec![AtomForm::from_element(Element::C); 2],
                    noncovalent: vec![([AtomId(1), AtomId(0)], NoncovalentBondForm::default())],
                    ..Default::default()
                },
                MoleculeEntries {
                    atoms: vec![AtomForm::from_element(Element::C); 2],
                    noncovalent: vec![([AtomId(0), AtomId(1)], NoncovalentBondForm::default())],
                    constraints: Constraint::Relational(
                        RelationalConstraint::NoncovalentBondEndsSatisfy {
                            bond: NoncovalentBondId(0),
                            predicates: [
                                Box::new(AtomConstraintForm::valence(1)),
                                Box::new(AtomConstraintForm::valence(2)),
                            ],
                        },
                    )
                    .into(),
                    ..Default::default()
                },
                Constraint::Relational(RelationalConstraint::NoncovalentBondEndsSatisfy {
                    bond: NoncovalentBondId(0),
                    predicates: [
                        Box::new(AtomConstraintForm::valence(2)),
                        Box::new(AtomConstraintForm::valence(1)),
                    ],
                }),
            ),
            EntityKind::StereoAtom => {
                let atoms = vec![AtomForm::from_element(Element::C); 5];
                let bonds = (1..=4)
                    .map(|atom| (AtomId(0), AtomId(atom), BondForm::from_order(1)))
                    .collect::<Vec<_>>();
                let ligand = |atom| StereoLigand::new(AtomId(atom), StereoLigandKind::Atom);
                (
                    MoleculeEntries {
                        atoms: atoms.clone(),
                        bonds: bonds.clone(),
                        stereo_atoms: vec![(
                            AtomId(0),
                            vec![ligand(2), ligand(1), ligand(3), ligand(4)],
                            StereoAtomForm::default(),
                        )],
                        ..Default::default()
                    },
                    MoleculeEntries {
                        atoms,
                        bonds,
                        stereo_atoms: vec![(
                            AtomId(0),
                            vec![ligand(1), ligand(2), ligand(3), ligand(4)],
                            StereoAtomForm::default(),
                        )],
                        constraints: Constraint::StereoAtom(
                            StereoAtomId(0),
                            StereoKind::Tetrahedral,
                            StereoAtomConstraintForm::Topicity(topicity(0, 2)),
                        )
                        .into(),
                        ..Default::default()
                    },
                    Constraint::StereoAtom(
                        StereoAtomId(0),
                        StereoKind::Tetrahedral,
                        StereoAtomConstraintForm::Topicity(topicity(1, 2)),
                    ),
                )
            }
            EntityKind::StereoBond => {
                let atoms = vec![AtomForm::from_element(Element::C); 4];
                let bonds = vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(1), AtomId(3), BondForm::from_order(1)),
                ];
                let atom = |id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom);
                let lone_pair = |id| StereoLigand::new(AtomId(id), StereoLigandKind::LonePair);
                (
                    MoleculeEntries {
                        atoms: atoms.clone(),
                        bonds: bonds.clone(),
                        stereo_bonds: vec![(
                            BondId(0),
                            vec![atom(2), lone_pair(0), atom(3), lone_pair(1)],
                            StereoBondForm::default(),
                        )],
                        ..Default::default()
                    },
                    MoleculeEntries {
                        atoms,
                        bonds,
                        stereo_bonds: vec![(
                            BondId(0),
                            vec![lone_pair(0), atom(2), lone_pair(1), atom(3)],
                            StereoBondForm::default(),
                        )],
                        constraints: Constraint::StereoBond(
                            StereoBondId(0),
                            StereoKind::CisTrans,
                            StereoBondConstraintForm::Topicity(topicity(0, 2)),
                        )
                        .into(),
                        ..Default::default()
                    },
                    Constraint::StereoBond(
                        StereoBondId(0),
                        StereoKind::CisTrans,
                        StereoBondConstraintForm::Topicity(topicity(1, 3)),
                    ),
                )
            }
            _ => unreachable!("test cases contain only frame-relative constraint entity kinds"),
        };
        let left = Molecule::from_entries(left_entries.clone());
        let right = Molecule::from_entries(right_entries);
        let overlap = GraphCorrespondence::new(
            Correspondence::from_images(
                &(0..left.atoms().count())
                    .map(NodeId::from)
                    .collect::<Vec<_>>(),
                left.atoms().count(),
            ),
            Correspondence::from_images(
                &(0..left.bonds().count())
                    .map(EdgeId::from)
                    .collect::<Vec<_>>(),
                left.bonds().count(),
            ),
        );
        let mut expected_entries = left_entries;
        expected_entries.constraints = expected_constraint.into();

        let expected = Molecule::from_entries(expected_entries);
        assert_eq!(left.meet_pushout(&right, &overlap), Some(expected.clone()));
        assert_eq!(
            left.tracked_meet_pushout(&right, &overlap)
                .map(|(object, _)| object),
            Some(expected),
        );
    }

    // One tetrahedral center on atom 0 (ligands {1,2,3,4}) shared by both molecules, but `other`'s
    // ligand frame swaps 1 and 2 — a transposition, which flips the coset. `meet_pushout` canonicalizes
    // both frames before the meet, so `agree` (opposite coset in the swapped frame
    // = same physical configuration) folds to `self`, while `contradict` (same coset = opposite
    // configuration) is `⊥`.
    #[rstest]
    #[case::agree([2, 1, 3, 4], 1, true)]
    #[case::contradict([2, 1, 3, 4], 0, false)]
    #[case::ligand_set([2, 1, 3, 5], 1, false)]
    fn test_molecule_meet_pushout_stereo_atom(
        #[case] other_ligands: [u32; 4],
        #[case] other_coset: u32,
        #[case] admissible: bool,
    ) {
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
            AtomForm::from_element(Element::Br),
            AtomForm::from_element(Element::I),
            AtomForm::from_element(Element::N),
        ];
        let self_mol = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: (1..=5)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                vec![
                    StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                ],
                StereoAtomForm::new(StereoKind::Tetrahedral, 0u32),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let other_mol = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds: (1..=5)
                .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                .collect(),
            stereo_atoms: vec![(
                AtomId(0),
                other_ligands
                    .into_iter()
                    .map(|id| StereoLigand::new(AtomId(id), StereoLigandKind::Atom))
                    .collect(),
                StereoAtomForm::new(StereoKind::Tetrahedral, other_coset),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let overlap = GraphCorrespondence::new(
            Correspondence::new((0..6u32).map(|i| (NodeId(i), NodeId(i))).collect(), 6, 6)
                .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new((0..5u32).map(|i| (EdgeId(i), EdgeId(i))).collect(), 5, 5)
                .expect("correspondence producer preserves partial-bijection invariants"),
        );
        let expected = admissible.then(|| self_mol.clone());
        assert_eq!(self_mol.meet_pushout(&other_mol, &overlap), expected);
        assert_eq!(
            self_mol
                .tracked_meet_pushout(&other_mol, &overlap)
                .map(|(object, _)| object),
            expected,
        );
    }

    #[rstest]
    #[case::agree(
        [
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ],
        1,
        true,
    )]
    #[case::contradict(
        [
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ],
        0,
        false,
    )]
    #[case::ligand_set(
        [
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::LonePair),
        ],
        1,
        false,
    )]
    fn test_molecule_meet_pushout_stereo_bond(
        #[case] other_ligands: [StereoLigand; 4],
        #[case] other_coset: u32,
        #[case] admissible: bool,
    ) {
        let atoms = vec![
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::C),
            AtomForm::from_element(Element::F),
            AtomForm::from_element(Element::Cl),
        ];
        let bonds = vec![
            (AtomId(0), AtomId(1), BondForm::from_order(2)),
            (AtomId(0), AtomId(2), BondForm::from_order(1)),
            (AtomId(1), AtomId(3), BondForm::from_order(1)),
        ];
        let self_mol = Molecule::from_entries(MoleculeEntries {
            atoms: atoms.clone(),
            bonds: bonds.clone(),
            stereo_bonds: vec![(
                BondId(0),
                vec![
                    StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                    StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                    StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
                ],
                StereoBondForm::new(StereoKind::CisTrans, 0u32),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let other_mol = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            stereo_bonds: vec![(
                BondId(0),
                other_ligands.to_vec(),
                StereoBondForm::new(StereoKind::CisTrans, other_coset),
            )],
            constraints: Constraints::new(),
            ..Default::default()
        });
        let overlap = GraphCorrespondence::new(
            Correspondence::new((0..4u32).map(|i| (NodeId(i), NodeId(i))).collect(), 4, 4)
                .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new((0..3u32).map(|i| (EdgeId(i), EdgeId(i))).collect(), 3, 3)
                .expect("correspondence producer preserves partial-bijection invariants"),
        );
        let expected = admissible.then(|| self_mol.clone());
        assert_eq!(self_mol.meet_pushout(&other_mol, &overlap), expected);
        assert_eq!(
            self_mol
                .tracked_meet_pushout(&other_mol, &overlap)
                .map(|(object, _)| object),
            expected,
        );
    }

    // A site mixing explicit and virtual ligands, none of them repeated: one implicit hydrogen and
    // one lone pair are distinct values, so the frame change stays unique. `other` transposes the two
    // explicit ligands, which flips the coset.
    #[rstest]
    #[case::agree(
        [
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        ],
        1,
        true,
    )]
    #[case::contradict(
        [
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
        ],
        0,
        false,
    )]
    #[case::ligand_set(
        [
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
        ],
        1,
        false,
    )]
    fn test_molecule_meet_pushout_stereo_atom_virtual_ligands(
        #[case] other_ligands: [StereoLigand; 4],
        #[case] other_coset: u32,
        #[case] admissible: bool,
    ) {
        let molecule = |ligands: Vec<StereoLigand>, coset: u32| {
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                    AtomForm::from_element(Element::Br),
                ],
                bonds: (1..=3)
                    .map(|id| (AtomId(0), AtomId(id), BondForm::from_order(1)))
                    .collect(),
                stereo_atoms: vec![(
                    AtomId(0),
                    ligands,
                    StereoAtomForm::new(StereoKind::Tetrahedral, coset),
                )],
                constraints: Constraints::new(),
                ..Default::default()
            })
        };
        let self_mol = molecule(
            vec![
                StereoLigand::new(AtomId(1), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(0), StereoLigandKind::ImplicitHydrogen),
                StereoLigand::new(AtomId(0), StereoLigandKind::LonePair),
            ],
            0,
        );
        let overlap = GraphCorrespondence::new(
            Correspondence::new((0..4u32).map(|i| (NodeId(i), NodeId(i))).collect(), 4, 4)
                .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new((0..3u32).map(|i| (EdgeId(i), EdgeId(i))).collect(), 3, 3)
                .expect("correspondence producer preserves partial-bijection invariants"),
        );
        let expected = admissible.then(|| self_mol.clone());
        assert_eq!(
            self_mol.meet_pushout(&molecule(other_ligands.to_vec(), other_coset), &overlap),
            expected
        );
        assert_eq!(
            self_mol
                .tracked_meet_pushout(&molecule(other_ligands.to_vec(), other_coset), &overlap)
                .map(|(object, _)| object),
            expected,
        );
    }

    // A stereo bond whose frame is entirely explicit ligands, two per endpoint. `other` transposes
    // the two borne by the first endpoint, which is a within-endpoint swap and flips the coset.
    #[rstest]
    #[case::agree(
        [
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
        ],
        1,
        true,
    )]
    #[case::contradict(
        [
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
        ],
        0,
        false,
    )]
    #[case::ligand_set(
        [
            StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
            StereoLigand::new(AtomId(1), StereoLigandKind::ImplicitHydrogen),
        ],
        1,
        false,
    )]
    fn test_molecule_meet_pushout_stereo_bond_explicit_ligands(
        #[case] other_ligands: [StereoLigand; 4],
        #[case] other_coset: u32,
        #[case] admissible: bool,
    ) {
        let molecule = |ligands: Vec<StereoLigand>, coset: u32| {
            Molecule::from_entries(MoleculeEntries {
                atoms: vec![
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::C),
                    AtomForm::from_element(Element::F),
                    AtomForm::from_element(Element::Cl),
                    AtomForm::from_element(Element::Br),
                    AtomForm::from_element(Element::I),
                ],
                bonds: vec![
                    (AtomId(0), AtomId(1), BondForm::from_order(2)),
                    (AtomId(0), AtomId(2), BondForm::from_order(1)),
                    (AtomId(0), AtomId(3), BondForm::from_order(1)),
                    (AtomId(1), AtomId(4), BondForm::from_order(1)),
                    (AtomId(1), AtomId(5), BondForm::from_order(1)),
                ],
                stereo_bonds: vec![(
                    BondId(0),
                    ligands,
                    StereoBondForm::new(StereoKind::CisTrans, coset),
                )],
                constraints: Constraints::new(),
                ..Default::default()
            })
        };
        let self_mol = molecule(
            vec![
                StereoLigand::new(AtomId(2), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(3), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(4), StereoLigandKind::Atom),
                StereoLigand::new(AtomId(5), StereoLigandKind::Atom),
            ],
            0,
        );
        let overlap = GraphCorrespondence::new(
            Correspondence::new((0..6u32).map(|i| (NodeId(i), NodeId(i))).collect(), 6, 6)
                .expect("correspondence producer preserves partial-bijection invariants"),
            Correspondence::new((0..5u32).map(|i| (EdgeId(i), EdgeId(i))).collect(), 5, 5)
                .expect("correspondence producer preserves partial-bijection invariants"),
        );
        let expected = admissible.then(|| self_mol.clone());
        assert_eq!(
            self_mol.meet_pushout(&molecule(other_ligands.to_vec(), other_coset), &overlap),
            expected
        );
        assert_eq!(
            self_mol
                .tracked_meet_pushout(&molecule(other_ligands.to_vec(), other_coset), &overlap)
                .map(|(object, _)| object),
            expected,
        );
    }
}
