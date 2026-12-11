//! Clar aromaticity model (π-sextet optimization).
//!
//! Maximizes the number of disjoint aromatic π-sextets across a fused-ring
//! system using branch-and-bound on a sextet-conflict graph. Applies only to
//! benzenoid hydrocarbons (all-carbon, all 6-membered rings); rejects
//! non-benzenoid or heterocyclic input.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use thiserror::Error;
use umol_chem::element::Element;
use umol_graph_core::{Graph, MaximumIndependentSetAlgorithm, UnionFind};
use umol_graph_ir::ir::{
    AromaticSystemForm, AromaticValence, AtomId, ElementForm, Molecule, RingId, RingSet,
    UnpairedElectronsForm,
};

use super::{bond_exclusions, ring_components};

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ClarError {
    #[error("clar: non-benzenoid input: {0}")]
    NonBenzenoid(String),
}

#[derive(Clone, Debug)]
pub struct ClarAromaticity;

impl ClarAromaticity {
    pub(super) fn candidate_components(
        &self,
        _molecule: &Molecule,
        rings: &RingSet,
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<BTreeSet<AtomId>> {
        ring_components(rings, can_contribute)
    }

    pub(super) fn candidate_aromatic_systems(
        &self,
        _molecule: &Molecule,
        rings: &RingSet,
        atom: AtomId,
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<BTreeSet<AtomId>> {
        let mut candidates: Vec<BTreeSet<AtomId>> = rings
            .iter()
            .filter(|ring| {
                ring.atoms().contains(&atom)
                    && ring.atoms().iter().all(|&atom| can_contribute(atom))
            })
            .map(|ring| ring.atoms().iter().copied().collect())
            .collect();
        candidates.sort();
        candidates.dedup();
        candidates
    }

    /// The Clar rule supplies no usable contribution bound: no candidate is
    /// settled early.
    pub(super) fn accepts_contributions(&self, _members: &[&[AromaticValence]]) -> bool {
        true
    }

    /// Perceive systems from the supplied rings and candidate-scoped aromatic contributions.
    /// Each sextet requires six carbon atoms contributing `Aromatic(1)` within that ring.
    /// Non-carbon atoms for which `can_contribute` holds are rejected as non-benzenoid.
    /// Non-aromatic bonds exclude sextets and separate selected regions.
    /// A region still containing both endpoints is rejected without another selection.
    ///
    /// # Assumes
    ///
    /// The ring set is contextually valid for the molecule: its atom and bond ids
    /// and ring incidence agree with the molecule.
    pub(crate) fn recognize_from_rings<C, E>(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm,
        can_contribute: &C,
        electrons_in: &E,
    ) -> Result<Vec<(Vec<AtomId>, AromaticSystemForm)>, ClarError>
    where
        C: Fn(AtomId) -> bool,
        E: Fn(AtomId, &[AtomId]) -> AromaticValence,
    {
        let excluded_bonds = bond_exclusions(molecule);
        let has_non_benzenoid = molecule.atoms().iter().any(|view| {
            !matches!(view.attributes().element, ElementForm::Lit(Element::C))
                && can_contribute(view.id())
        });
        if has_non_benzenoid {
            return Err(ClarError::NonBenzenoid(
                "Clar model requires benzenoid input but non-carbon aromatic atoms are present"
                    .to_string(),
            ));
        }

        let sextet_indices: Vec<RingId> = rings
            .ids()
            .filter(|&i| {
                let Some(cycle) = rings.get(i) else {
                    return false;
                };
                let atoms = cycle.atoms();
                cycle.len() == 6
                    && !excluded_bonds
                        .iter()
                        .any(|[a, b]| atoms.contains(a) && atoms.contains(b))
                    && atoms.iter().all(|&id| {
                        let a = molecule.atom(id);
                        matches!(a.attributes().element, ElementForm::Lit(Element::C))
                            && electrons_in(a.id(), atoms) == AromaticValence::Aromatic(1)
                    })
            })
            .collect();

        if sextet_indices.is_empty() {
            return Ok(Vec::new());
        }

        let best_sextet_indices =
            select_disjoint_sextets(rings, &sextet_indices, maximum_independent_set_algorithm);
        if best_sextet_indices.is_empty() {
            return Ok(Vec::new());
        }

        let selected_atoms: HashSet<AtomId> = best_sextet_indices
            .iter()
            .filter_map(|&i| rings.get(i))
            .flat_map(|r| r.atoms().iter().copied())
            .collect();

        let mut regions = Vec::new();
        if excluded_bonds
            .iter()
            .any(|[a, b]| selected_atoms.contains(a) && selected_atoms.contains(b))
        {
            let mut components = UnionFind::new(molecule.atoms().count());
            for bond in molecule.bonds().iter() {
                let [a, b] = bond.atom_ids();
                if selected_atoms.contains(&a)
                    && selected_atoms.contains(&b)
                    && !excluded_bonds
                        .iter()
                        .any(|&pair| pair == [a, b] || pair == [b, a])
                {
                    components.union(a.index(), b.index());
                }
            }
            let mut groups: BTreeMap<usize, Vec<AtomId>> = BTreeMap::new();
            for atom in selected_atoms {
                groups
                    .entry(components.find(atom.index()))
                    .or_default()
                    .push(atom);
            }
            regions.extend(groups.into_values());
        } else {
            regions.push(selected_atoms.into_iter().collect());
        }

        let mut aromatic_systems = Vec::new();
        for mut atoms in regions {
            if excluded_bonds
                .iter()
                .any(|[a, b]| atoms.contains(a) && atoms.contains(b))
            {
                continue;
            }
            atoms.sort_unstable();
            let electrons: Vec<i64> = atoms
                .iter()
                .map(|&id| electrons_in(id, &atoms).valence_count())
                .collect();
            aromatic_systems.push((
                atoms,
                AromaticSystemForm::from_electrons(electrons)
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            ));
        }
        aromatic_systems.sort_by(|a, b| a.0.cmp(&b.0));
        Ok(aromatic_systems)
    }
}

fn select_disjoint_sextets(
    rings: &RingSet,
    candidates: &[RingId],
    maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm,
) -> Vec<RingId> {
    if candidates.is_empty() {
        return Vec::new();
    }

    let candidate_atoms: Vec<HashSet<AtomId>> = candidates
        .iter()
        .map(|&ring_idx| {
            rings
                .get(ring_idx)
                .map(|ring| ring.atoms().iter().copied().collect())
                .unwrap_or_default()
        })
        .collect();

    let n = candidates.len();
    let mut edges: Vec<[u32; 2]> = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            if !candidate_atoms[i].is_disjoint(&candidate_atoms[j]) {
                edges.push([i as u32, j as u32]);
            }
        }
    }

    let conflict_graph = Graph::new(n, &edges);
    let selected = conflict_graph.maximum_independent_set(maximum_independent_set_algorithm);
    selected
        .into_iter()
        .map(|node_id| candidates[node_id.index()])
        .collect()
}

#[cfg(test)]
mod tests {
    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_ir::ir::{
        AromaticValenceForm, AtomConstraintForm, AtomForm, AtomId, BondForm, ElementForm, Molecule,
        MoleculeEntries, NumForm, RingConfig, RingId, RingModel, RingSetKind,
    };

    use super::*;

    fn aromatic(element: Element, pi: i64) -> (AtomForm, Option<i64>) {
        (AtomForm::from_element(element), Some(pi))
    }

    fn plain(element: Element) -> (AtomForm, Option<i64>) {
        (AtomForm::from_element(element), None)
    }

    fn apply_pi(specs: Vec<(AtomForm, Option<i64>)>) -> Vec<AtomForm> {
        specs
            .into_iter()
            .map(|(mut atom, pi)| {
                if let Some(n) = pi {
                    atom.constraints.set(AtomConstraintForm::AromaticValence(
                        AromaticValenceForm::Aromatic(NumForm::Lit(n)),
                    ));
                }
                atom
            })
            .collect()
    }

    fn make_ring(specs: Vec<(AtomForm, Option<i64>)>) -> Molecule {
        let n = specs.len();
        let atoms = apply_pi(specs);
        let bonds: Vec<_> = (0..n)
            .map(|i| {
                (
                    AtomId(i as u32),
                    AtomId(((i + 1) % n) as u32),
                    BondForm::from_order(1),
                )
            })
            .collect();
        Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        })
    }

    fn make_fused(specs: Vec<(AtomForm, Option<i64>)>, edges: &[(usize, usize)]) -> Molecule {
        let atoms = apply_pi(specs);
        let bonds: Vec<_> = edges
            .iter()
            .map(|&(a, b)| (AtomId(a as u32), AtomId(b as u32), BondForm::from_order(1)))
            .collect();
        Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        })
    }

    fn hex_ring_indices(molecule: &Molecule, ring_info: &RingSet) -> Vec<RingId> {
        ring_info
            .ids()
            .filter(|&i| {
                ring_info.get(i).is_some_and(|cycle| {
                    cycle.len() == 6
                        && cycle.atoms().iter().all(|&atom| {
                            matches!(
                                molecule.atom(atom).attributes().element,
                                ElementForm::Lit(Element::C)
                            )
                        })
                })
            })
            .collect()
    }

    #[rustfmt::skip]
    #[fixture]
    fn naphthalene() -> Molecule {
        make_fused(
            vec![aromatic(Element::C, 1); 10],
            &[
                (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
                (3, 6), (6, 7), (7, 8), (8, 9), (9, 4),
            ],
        )
    }

    #[rustfmt::skip]
    #[fixture]
    fn phenanthrene() -> Molecule {
        make_fused(
            vec![aromatic(Element::C, 1); 14],
            &[
                (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
                (3, 6), (6, 7), (7, 8), (8, 9), (9, 4),
                (8, 10), (10, 11), (11, 12), (12, 13), (13, 9),
            ],
        )
    }

    #[rstest]
    #[case::no_bound(vec![vec![AromaticValence::Aromatic(1)]; 5])]
    #[case::non_aromatic(vec![vec![AromaticValence::NotAromatic]])]
    #[case::empty_member(vec![vec![]])]
    #[case::empty(vec![])]
    fn test_clar_aromaticity_accepts_contributions(#[case] members: Vec<Vec<AromaticValence>>) {
        let members: Vec<&[AromaticValence]> = members.iter().map(Vec::as_slice).collect();
        assert!(ClarAromaticity.accepts_contributions(&members));
    }

    #[rstest]
    #[case::benzene(make_ring(vec![aromatic(Element::C, 1); 6]), 1)]
    #[case::naphthalene(naphthalene(), 1)]
    #[case::phenanthrene(phenanthrene(), 2)]
    fn test_clar_aromaticity_sextet_count(
        #[case] molecule: Molecule,
        #[case] expected_sextets: usize,
    ) {
        let ring_info = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: 6,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let candidates = hex_ring_indices(&molecule, &ring_info);
        let sextets = select_disjoint_sextets(
            &ring_info,
            &candidates,
            MaximumIndependentSetAlgorithm::BranchAndBound,
        );
        assert_eq!(sextets.len(), expected_sextets);
    }

    #[rstest]
    #[case::benzene(make_ring(vec![aromatic(Element::C, 1); 6]), 1, Some(6))]
    #[case::naphthalene(naphthalene(), 1, Some(6))]
    #[case::phenanthrene(phenanthrene(), 1, Some(12))]
    #[case::cyclohexane(make_ring(vec![plain(Element::C); 6]), 0, None)]
    #[case::zero_electron_carbon(
        make_ring(vec![
            aromatic(Element::C, 0),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ]),
        0,
        None,
    )]
    fn test_clar_aromaticity_recognize_from_rings(
        #[case] molecule: Molecule,
        #[case] expected_aromatic_systems: usize,
        #[case] expected_atoms: Option<usize>,
    ) {
        let rings = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: 6,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let model = ClarAromaticity;
        let electrons_at =
            |v: AtomId| match molecule.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        let aromatic_systems = model
            .recognize_from_rings(
                &molecule,
                &rings,
                MaximumIndependentSetAlgorithm::BranchAndBound,
                &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
                &|v, _| electrons_at(v),
            )
            .unwrap();
        assert_eq!(aromatic_systems.len(), expected_aromatic_systems);
        assert_eq!(aromatic_systems.first().map(|s| s.0.len()), expected_atoms);
        if let Some((aromatic_system_atoms_vec, _)) = aromatic_systems.first() {
            let aromatic_system_atoms: HashSet<AtomId> =
                aromatic_system_atoms_vec.iter().copied().collect();
            let expected_atoms: HashSet<AtomId> = select_disjoint_sextets(
                &rings,
                &hex_ring_indices(&molecule, &rings),
                MaximumIndependentSetAlgorithm::BranchAndBound,
            )
            .into_iter()
            .filter_map(|id| rings.get(id))
            .flat_map(|r| r.atoms().iter().copied())
            .collect();
            assert_eq!(aromatic_system_atoms, expected_atoms);
        }
    }

    #[rstest]
    #[case::pyrrole(make_ring(vec![
        aromatic(Element::N, 2),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
    ]))]
    #[case::pyridine(make_ring(vec![
        aromatic(Element::N, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
    ]))]
    #[case::furan(make_ring(vec![
        aromatic(Element::O, 2),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
        aromatic(Element::C, 1),
    ]))]
    fn test_clar_aromaticity_recognize_from_rings_error(#[case] molecule: Molecule) {
        let rings = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: 6,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let model = ClarAromaticity;
        let electrons_at =
            |v: AtomId| match molecule.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        assert!(model
            .recognize_from_rings(
                &molecule,
                &rings,
                MaximumIndependentSetAlgorithm::BranchAndBound,
                &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
                &|v, _| electrons_at(v),
            )
            .is_err());
    }

    #[rstest]
    fn test_clar_aromaticity_solver(phenanthrene: Molecule) {
        let ring_info = phenanthrene
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: 6,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let candidates = hex_ring_indices(&phenanthrene, &ring_info);
        let sextet_ids = select_disjoint_sextets(
            &ring_info,
            &candidates,
            MaximumIndependentSetAlgorithm::BranchAndBound,
        );
        assert_eq!(sextet_ids.len(), 2);
        for &sextet_id in &sextet_ids {
            let ring = ring_info.get(sextet_id).unwrap();
            assert_eq!(ring.len(), 6);
        }
    }
}
