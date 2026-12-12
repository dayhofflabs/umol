//! Hückel-rule (4n+2 electron counting) aromaticity perception.
//!
//! Filters candidate atoms by element scope and supplied aromatic valences,
//! enumerates rings within configured bounds, checks the Hueckel
//! 4n+2 rule on individual and fused ring combinations, and produces aromatic
//! system tuples `(Vec<AtomId>, AromaticSystemForm)` ready for `Molecule::edit`.

use std::collections::{BTreeSet, HashSet};

use umol_graph_core::UnionFind;
use umol_graph_ir::ir::{
    AromaticSystemForm, AromaticValence, AtomId, ElementForm, Molecule, RingId, RingSet,
    UnpairedElectronsForm,
};

use super::{bond_exclusions, exocyclic_double_bonds_in_scope, ring_components};
use crate::ops::model::{ElementScope, RingLimits};

#[derive(Clone, Debug)]
pub struct HueckelAromaticity {
    pub element_scope: ElementScope,
    pub exocyclic_scope: ElementScope,
    pub ring_limits: RingLimits,
}

impl HueckelAromaticity {
    pub fn new(
        element_scope: ElementScope,
        exocyclic_scope: ElementScope,
        ring_limits: RingLimits,
    ) -> Self {
        Self {
            element_scope,
            exocyclic_scope,
            ring_limits,
        }
    }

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
        let eligible: Vec<RingId> = rings
            .ids()
            .filter(|&id| {
                rings
                    .get(id)
                    .expect("ring id from this set")
                    .atoms()
                    .iter()
                    .all(|&atom| can_contribute(atom))
            })
            .collect();
        let mut candidates: Vec<BTreeSet<AtomId>> = eligible
            .iter()
            .filter_map(|&id| rings.get(id))
            .filter(|ring| ring.atoms().contains(&atom))
            .map(|ring| ring.atoms().iter().copied().collect())
            .collect();
        if self.ring_limits.include_unions {
            candidates.extend(
                self.enumerate_unions(rings, &eligible)
                    .into_iter()
                    .filter(|members| members.contains(&atom))
                    .map(|members| members.into_iter().collect()),
            );
        }
        candidates.sort();
        candidates.dedup();
        candidates
    }

    /// Some choice of one aromatic contribution per member totals 4n+2, with n >= 0.
    /// For each residue, only the greatest reachable total is needed.
    pub(super) fn accepts_contributions(&self, members: &[&[AromaticValence]]) -> bool {
        let mut totals = [Some(0), None, None, None];
        for member in members {
            let mut next = [None; 4];
            for &value in *member {
                let AromaticValence::Aromatic(value) = value else {
                    continue;
                };
                for total in totals.into_iter().flatten() {
                    let sum = total + value;
                    let best = &mut next[sum.rem_euclid(4) as usize];
                    *best = Some(best.map_or(sum, |previous: i64| previous.max(sum)));
                }
            }
            totals = next;
        }
        totals[2].is_some_and(|total| total >= 2)
    }

    /// Perceive systems from the supplied rings and candidate-scoped aromatic contributions.
    /// `can_contribute` filters atoms eligible to participate in rings and unions;
    /// `electrons_in` supplies each atom's contribution within a candidate member set.
    /// `Aromatic(0)` contributions must satisfy `exocyclic_scope` (no cyclic or out-of-scope
    /// exocyclic double-bond partner).
    /// Non-aromatic bonds exclude rings and unions containing both endpoints.
    /// Ring unions are evaluated in ascending atom-count order and accepted only when
    /// `4n+2` holds and the electron total strictly exceeds every accepted proper subset.
    /// A conflicting merged candidate is rejected without searching for another partition.
    ///
    /// # Assumes
    ///
    /// The ring set is contextually valid for the molecule: its atom and bond ids
    /// and ring incidence agree with the molecule.
    pub(crate) fn recognize_from_rings<C, E>(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        can_contribute: &C,
        electrons_in: &E,
    ) -> Vec<(Vec<AtomId>, AromaticSystemForm)>
    where
        C: Fn(AtomId) -> bool,
        E: Fn(AtomId, &[AtomId]) -> AromaticValence,
    {
        let excluded_bonds = bond_exclusions(molecule);
        let eligible = self.eligible_rings(molecule, rings, &excluded_bonds, can_contribute);
        let mut accepted: Vec<(HashSet<AtomId>, u32)> = Vec::new();
        for &ring_id in &eligible {
            let atoms = rings.get(ring_id).expect("ring id from this set").atoms();
            if let Some(count) =
                ring_electron_count(molecule, rings, &self.exocyclic_scope, atoms, electrons_in)
            {
                if check_4n_plus_2(count) {
                    accepted.push((atoms.iter().copied().collect(), count));
                }
            }
        }
        if self.ring_limits.include_unions {
            let mut unions: Vec<HashSet<AtomId>> = self
                .enumerate_unions(rings, &eligible)
                .into_iter()
                .filter(|members| {
                    !excluded_bonds
                        .iter()
                        .any(|[a, b]| members.contains(a) && members.contains(b))
                })
                .collect();
            unions.sort_by_key(HashSet::len);
            for members in unions {
                let atoms: Vec<AtomId> = members.iter().copied().collect();
                let Some(count) = ring_electron_count(
                    molecule,
                    rings,
                    &self.exocyclic_scope,
                    &atoms,
                    electrons_in,
                ) else {
                    continue;
                };
                if !check_4n_plus_2(count) {
                    continue;
                }
                let strictly_increases_subsets =
                    accepted.iter().all(|(subset, subset_electrons)| {
                        subset.len() >= members.len()
                            || !subset.is_subset(&members)
                            || count > *subset_electrons
                    });
                if strictly_increases_subsets {
                    accepted.push((members, count));
                }
            }
        }

        let aromatic_atom_sets: Vec<HashSet<AtomId>> =
            accepted.into_iter().map(|(atoms, _)| atoms).collect();
        let merged = merge_overlapping_aromatic_systems(aromatic_atom_sets);

        let mut candidates = Vec::new();
        for atom_set in merged {
            if excluded_bonds
                .iter()
                .any(|[a, b]| atom_set.contains(a) && atom_set.contains(b))
            {
                continue;
            }
            let mut atoms: Vec<AtomId> = atom_set.into_iter().collect();
            atoms.sort_unstable();

            let mut electrons: Vec<i64> = Vec::with_capacity(atoms.len());
            let mut valid = true;
            for &atom in &atoms {
                if let AromaticValence::Aromatic(e) = electrons_in(atom, &atoms) {
                    if e == 0
                        && !exocyclic_double_bonds_in_scope(
                            molecule,
                            rings,
                            &self.exocyclic_scope,
                            atom,
                        )
                    {
                        valid = false;
                        break;
                    }
                    electrons.push(e);
                } else {
                    valid = false;
                    break;
                }
            }
            if !valid {
                continue;
            }

            candidates.push((
                atoms,
                AromaticSystemForm::from_electrons(electrons)
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            ));
        }

        candidates
    }

    /// Eligible rings and unions whose electron total needs a missing contribution.
    pub(in crate::ops) fn systems_missing_contributions(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        missing: &BTreeSet<AtomId>,
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<Vec<AtomId>> {
        let mut incomplete = Vec::new();
        if !missing.iter().any(|&atom| rings.contains_atom(atom)) {
            return incomplete;
        }
        let excluded_bonds = bond_exclusions(molecule);
        let eligible = self.eligible_rings(molecule, rings, &excluded_bonds, |atom| {
            missing.contains(&atom) || can_contribute(atom)
        });
        for &ring_id in &eligible {
            let atoms = rings.get(ring_id).expect("ring id from this set").atoms();
            if atoms.iter().any(|atom| missing.contains(atom)) {
                incomplete.push(atoms.to_vec());
            }
        }
        if self.ring_limits.include_unions {
            for members in self.enumerate_unions(rings, &eligible) {
                if !excluded_bonds
                    .iter()
                    .any(|[a, b]| members.contains(a) && members.contains(b))
                    && members.iter().any(|atom| missing.contains(atom))
                {
                    incomplete.push(members.into_iter().collect());
                }
            }
        }
        incomplete
    }

    /// Rings allowed by size bounds, element scope, eligibility, and bond assertions.
    fn eligible_rings(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        excluded_bonds: &[[AtomId; 2]],
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<RingId> {
        let mut eligible = Vec::new();
        for ring in rings.iter() {
            let atoms = ring.atoms();
            if !(self.ring_limits.min_ring_size..=self.ring_limits.max_ring_size)
                .contains(&ring.len())
                || !atoms.iter().all(|&atom| {
                    let in_scope = match &self.element_scope {
                        ElementScope::Any => true,
                        ElementScope::AllowList(elements) => matches!(
                            molecule.atom(atom).element(),
                            ElementForm::Lit(element) if elements.contains(element)
                        ),
                    };
                    in_scope && can_contribute(atom)
                })
                || excluded_bonds
                    .iter()
                    .any(|[a, b]| atoms.contains(a) && atoms.contains(b))
            {
                continue;
            }
            eligible.push(ring.id);
        }
        eligible
    }

    /// Connected ring unions for acceptance, walking rings that share at
    /// least one contiguous run of bonds — the `Fused` and `Bridged`
    /// relations. `Spiro` sharing breaks conjugation at the shared atom and
    /// `Noncontiguous` sharing is excluded until a need arises.
    pub(crate) fn enumerate_unions(
        &self,
        rings: &RingSet,
        eligible: &[RingId],
    ) -> Vec<HashSet<AtomId>> {
        let max_ring_count = self.ring_limits.max_ring_count;
        if max_ring_count < 2 {
            return Vec::new();
        }

        let eligible_set: HashSet<RingId> = eligible.iter().copied().collect();
        let mut results: Vec<HashSet<AtomId>> = Vec::new();
        let mut seen_unions: HashSet<Vec<RingId>> = HashSet::new();

        'outer: for &start in eligible {
            let mut stack: Vec<(Vec<RingId>, HashSet<AtomId>)> = Vec::new();
            let Some(start_ring) = rings.get(start) else {
                continue;
            };
            let start_atoms: HashSet<AtomId> = start_ring.atoms().iter().copied().collect();
            stack.push((vec![start], start_atoms));

            while let Some((union_rings, atoms)) = stack.pop() {
                if union_rings.len() >= 2 {
                    let mut key = union_rings.clone();
                    key.sort_unstable();
                    if seen_unions.insert(key) {
                        results.push(atoms.clone());
                        if results.len() >= self.ring_limits.max_unions {
                            break 'outer;
                        }
                    }
                }

                if union_rings.len() >= max_ring_count {
                    continue;
                }

                let last = *union_rings.last().unwrap();
                let mut neighbors = rings.fused_neighbors(last);
                neighbors.extend(rings.bridged_neighbors(last));
                neighbors.sort_unstable();
                for neighbor_idx in neighbors {
                    if !eligible_set.contains(&neighbor_idx) || union_rings.contains(&neighbor_idx)
                    {
                        continue;
                    }
                    if neighbor_idx <= union_rings[0] {
                        continue;
                    }
                    let mut extended_rings = union_rings.clone();
                    extended_rings.push(neighbor_idx);
                    let mut new_atoms = atoms.clone();
                    if let Some(nr) = rings.get(neighbor_idx) {
                        new_atoms.extend(nr.atoms().iter().copied());
                    }
                    stack.push((extended_rings, new_atoms));
                }
            }
        }

        results
    }
}

fn check_4n_plus_2(electron_count: u32) -> bool {
    if electron_count < 2 {
        return false;
    }
    (electron_count - 2).is_multiple_of(4)
}

fn ring_electron_count<E>(
    molecule: &Molecule,
    rings: &RingSet,
    exocyclic_scope: &ElementScope,
    ids: &[AtomId],
    electrons_in: &E,
) -> Option<u32>
where
    E: Fn(AtomId, &[AtomId]) -> AromaticValence,
{
    let mut total: u32 = 0;
    for &id in ids {
        let AromaticValence::Aromatic(electrons) = electrons_in(id, ids) else {
            return None;
        };
        if electrons == 0 && !exocyclic_double_bonds_in_scope(molecule, rings, exocyclic_scope, id)
        {
            return None;
        }
        total += electrons as u32;
    }
    Some(total)
}

fn merge_overlapping_aromatic_systems(
    aromatic_systems: Vec<HashSet<AtomId>>,
) -> Vec<HashSet<AtomId>> {
    if aromatic_systems.len() < 2 {
        return aromatic_systems;
    }

    let n = aromatic_systems.len();
    let mut components = UnionFind::new(n);
    let atom_capacity = aromatic_systems
        .iter()
        .flat_map(|aromatic_system| aromatic_system.iter())
        .map(|atom| atom.index() + 1)
        .max()
        .unwrap_or(0);
    let mut owner = vec![None; atom_capacity];

    for (aromatic_system_index, aromatic_system) in aromatic_systems.iter().enumerate() {
        for atom in aromatic_system {
            match owner[atom.index()] {
                Some(previous) => components.union(aromatic_system_index, previous),
                None => owner[atom.index()] = Some(aromatic_system_index),
            }
        }
    }

    let mut result: Vec<HashSet<AtomId>> = Vec::new();
    let mut output_for_root: Vec<Option<usize>> = vec![None; n];
    for (aromatic_system_index, aromatic_system) in aromatic_systems.into_iter().enumerate() {
        let root = components.find(aromatic_system_index);
        match output_for_root[root] {
            Some(output) => result[output].extend(aromatic_system),
            None => {
                output_for_root[root] = Some(result.len());
                result.push(aromatic_system);
            }
        }
    }

    result
}

#[cfg(test)]
mod tests {
    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_ir::ir::AromaticValence::{Aromatic, NotAromatic};
    use umol_graph_ir::ir::{
        AromaticValenceForm, AtomConstraintForm, AtomForm, AtomId, BondForm, ElectronCountsForm,
        ElementForm, Molecule, MoleculeEntries, NumForm, RingConfig, RingModel, RingSetKind,
    };
    use umol_graph_ir::mol_dsl;

    use super::*;

    fn aromatic(element: Element, pi: i64) -> (AtomForm, Option<i64>) {
        (AtomForm::from_element(element), Some(pi))
    }

    fn aromatic_charged(element: Element, charge: i64, pi: i64) -> (AtomForm, Option<i64>) {
        (
            AtomForm {
                element: ElementForm::Lit(element),
                charge: NumForm::Lit(charge),
                ..Default::default()
            },
            Some(pi),
        )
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
        let bonds: Vec<_> = (0..n)
            .map(|i| {
                (
                    AtomId(i as u32),
                    AtomId(((i + 1) % n) as u32),
                    BondForm::from_order(1),
                )
            })
            .collect();
        let atoms = apply_pi(specs);
        Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        })
    }

    fn make_fused(specs: Vec<(AtomForm, Option<i64>)>, edges: &[(usize, usize)]) -> Molecule {
        let bonds: Vec<_> = edges
            .iter()
            .map(|&(a, b)| (AtomId(a as u32), AtomId(b as u32), BondForm::from_order(1)))
            .collect();
        let atoms = apply_pi(specs);
        Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        })
    }

    fn daylight_hueckel() -> HueckelAromaticity {
        HueckelAromaticity::new(
            ElementScope::AllowList(vec![
                Element::C,
                Element::N,
                Element::O,
                Element::S,
                Element::Se,
                Element::As,
            ]),
            ElementScope::AllowList(vec![Element::O, Element::N, Element::S, Element::Se]),
            RingLimits::default(),
        )
    }

    fn mdl_hueckel() -> HueckelAromaticity {
        HueckelAromaticity::new(
            ElementScope::AllowList(vec![Element::C, Element::N]),
            ElementScope::AllowList(vec![]),
            RingLimits {
                min_ring_size: 6,
                ..RingLimits::default()
            },
        )
    }

    fn permissive_hueckel() -> HueckelAromaticity {
        HueckelAromaticity::new(ElementScope::Any, ElementScope::Any, RingLimits::default())
    }

    #[fixture]
    fn benzene() -> Molecule {
        make_ring(vec![aromatic(Element::C, 1); 6])
    }

    #[fixture]
    fn pyridine() -> Molecule {
        make_ring(vec![
            aromatic(Element::N, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ])
    }

    #[fixture]
    fn pyrrole() -> Molecule {
        make_ring(vec![
            aromatic(Element::N, 2),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ])
    }

    #[fixture]
    fn furan() -> Molecule {
        make_ring(vec![
            aromatic(Element::O, 2),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ])
    }

    #[fixture]
    fn thiophene() -> Molecule {
        make_ring(vec![
            aromatic(Element::S, 2),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ])
    }

    #[fixture]
    fn imidazole() -> Molecule {
        make_ring(vec![
            aromatic(Element::N, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::N, 2),
            aromatic(Element::C, 1),
        ])
    }

    #[fixture]
    fn tropylium() -> Molecule {
        make_ring(vec![
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic_charged(Element::C, 1, 0),
        ])
    }

    #[fixture]
    fn cyclopentadienyl_anion() -> Molecule {
        make_ring(vec![
            aromatic_charged(Element::C, -1, 2),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ])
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
    fn azulene() -> Molecule {
        make_fused(
            vec![aromatic(Element::C, 1); 10],
            &[
                (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                (0, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 4),
            ],
        )
    }

    #[rustfmt::skip]
    fn phenanthrene() -> Molecule {
        make_fused(
            vec![aromatic(Element::C, 1); 14],
            &[
                (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (3, 6), (6, 7),
                (7, 8), (8, 9), (9, 4), (8, 10), (10, 11), (11, 12), (12, 13), (13, 9),
            ],
        )
    }

    #[fixture]
    fn cyclobutadiene() -> Molecule {
        make_ring(vec![aromatic(Element::C, 1); 4])
    }

    #[fixture]
    fn cyclohexane() -> Molecule {
        make_ring(vec![plain(Element::C); 6])
    }

    #[rustfmt::skip]
    #[fixture]
    fn cubane() -> Molecule {
        make_fused(
            vec![plain(Element::C); 8],
            &[
                (0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6),
                (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7),
            ],
        )
    }

    #[fixture]
    fn borazine() -> Molecule {
        make_ring(vec![
            aromatic(Element::B, 0),
            aromatic(Element::N, 2),
            aromatic(Element::B, 0),
            aromatic(Element::N, 2),
            aromatic(Element::B, 0),
            aromatic(Element::N, 2),
        ])
    }

    fn electron_total(aromatic_system: &(Vec<AtomId>, AromaticSystemForm)) -> i64 {
        match &aromatic_system.1.electrons {
            ElectronCountsForm::Lit(counts) => counts.iter().sum(),
            ElectronCountsForm::Undetermined => 0,
        }
    }

    #[rstest]
    #[case::six_electrons(vec![vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)]], true)]
    #[case::five_electrons(vec![vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)], vec![Aromatic(1)]], false)]
    #[case::alternatives(vec![vec![Aromatic(0), Aromatic(2)], vec![Aromatic(4)]], true)]
    #[case::unreachable_residue(vec![vec![Aromatic(0), Aromatic(4)]], false)]
    #[case::aromatic_zero(vec![vec![Aromatic(0)], vec![Aromatic(2)]], true)]
    #[case::non_aromatic_member(vec![vec![NotAromatic], vec![Aromatic(2)]], false)]
    #[case::mixed_membership(vec![vec![NotAromatic, Aromatic(2)]], true)]
    #[case::two_electrons(vec![vec![Aromatic(2)]], true)]
    #[case::below_two(vec![vec![Aromatic(0), Aromatic(1)]], false)]
    #[case::empty_member(vec![vec![]], false)]
    #[case::empty(vec![], false)]
    fn test_hueckel_aromaticity_accepts_contributions(
        #[case] members: Vec<Vec<AromaticValence>>,
        #[case] expected: bool,
    ) {
        let members: Vec<&[AromaticValence]> = members.iter().map(Vec::as_slice).collect();
        assert_eq!(daylight_hueckel().accepts_contributions(&members), expected);
    }

    #[rstest]
    #[case(0)]
    #[case(1)]
    #[case(2)]
    #[case(3)]
    fn test_hueckel_aromaticity_accepts_contributions_combinations(#[case] count: u32) {
        let choices = [
            NotAromatic,
            Aromatic(0),
            Aromatic(1),
            Aromatic(2),
            Aromatic(4),
        ];
        let hueckel = daylight_hueckel();
        for encoding in 0..32usize.pow(count) {
            let members: Vec<Vec<AromaticValence>> = (0..count)
                .map(|position| {
                    let mask = (encoding >> (5 * position)) & 31;
                    choices
                        .iter()
                        .enumerate()
                        .filter(|(index, _)| mask & (1 << index) != 0)
                        .map(|(_, &value)| value)
                        .collect()
                })
                .collect();
            let mut totals = vec![0];
            for member in &members {
                totals = totals
                    .iter()
                    .flat_map(|total| {
                        member.iter().filter_map(move |value| match value {
                            Aromatic(value) => Some(total + value),
                            NotAromatic => None,
                        })
                    })
                    .collect();
            }
            let expected = totals.iter().any(|&total| total >= 2 && total % 4 == 2);
            let slices: Vec<&[AromaticValence]> = members.iter().map(Vec::as_slice).collect();
            assert_eq!(
                hueckel.accepts_contributions(&slices),
                expected,
                "{members:?}"
            );
        }
    }

    #[rstest]
    #[case::benzene(benzene(), 6, 6)]
    #[case::pyridine(pyridine(), 6, 6)]
    #[case::pyrrole(pyrrole(), 5, 6)]
    #[case::furan(furan(), 5, 6)]
    #[case::thiophene(thiophene(), 5, 6)]
    #[case::imidazole(imidazole(), 5, 6)]
    #[case::naphthalene(naphthalene(), 10, 10)]
    #[case::azulene(azulene(), 10, 10)]
    #[case::phenanthrene(phenanthrene(), 14, 14)]
    #[case::tropylium(tropylium(), 7, 6)]
    #[case::cyclopentadienyl_anion(cyclopentadienyl_anion(), 5, 6)]
    fn test_hueckel_aromaticity_recognize_from_rings_aromatic(
        #[case] molecule: Molecule,
        #[case] expected_atoms: usize,
        #[case] expected_electrons: i64,
    ) {
        let rings = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: RingLimits::default().max_ring_size,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let hueckel = daylight_hueckel();
        let electrons_at =
            |v: AtomId| match molecule.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        let aromatic_systems = hueckel.recognize_from_rings(
            &molecule,
            &rings,
            &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
            &|v, _| electrons_at(v),
        );
        assert_eq!(aromatic_systems.len(), 1);
        assert_eq!(aromatic_systems[0].0.len(), expected_atoms);
        assert_eq!(electron_total(&aromatic_systems[0]), expected_electrons);
    }

    #[rstest]
    #[case::cyclobutadiene(cyclobutadiene(), daylight_hueckel())]
    #[case::cyclohexane(cyclohexane(), daylight_hueckel())]
    #[case::cubane(cubane(), daylight_hueckel())]
    #[case::borazine_daylight(borazine(), daylight_hueckel())]
    #[case::pyrrole_mdl(pyrrole(), mdl_hueckel())]
    fn test_hueckel_aromaticity_recognize_from_rings_non_aromatic(
        #[case] molecule: Molecule,
        #[case] hueckel: HueckelAromaticity,
    ) {
        let rings = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: RingLimits::default().max_ring_size,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let electrons_at =
            |v: AtomId| match molecule.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        let aromatic_systems = hueckel.recognize_from_rings(
            &molecule,
            &rings,
            &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
            &|v, _| electrons_at(v),
        );
        assert!(aromatic_systems.is_empty());
    }

    #[rstest]
    fn test_hueckel_aromaticity_recognize_from_rings_bridged() {
        // Two five-rings sharing the two-bond run 3-4-0: the `Bridged`
        // relation, not `Fused`. Neither ring passes alone (sum 4); their
        // union does (sum 6), so the combination walk must cross bridged
        // sharing.
        let molecule = mol_dsl!(
            r#"{:atoms ["C#a" "C#a" "C#a" "C#a" "C#a0" "C#a" "C#a"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]
                        [0 5 "1"] [5 6 "1"] [6 3 "1"]]}"#
        );
        let rings = molecule
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: RingLimits::default().max_ring_size,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let electrons_at =
            |v: AtomId| match molecule.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        let aromatic_systems = daylight_hueckel().recognize_from_rings(
            &molecule,
            &rings,
            &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
            &|v, _| electrons_at(v),
        );

        assert_eq!(
            aromatic_systems,
            vec![(
                (0..7).map(AtomId).collect::<Vec<_>>(),
                AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 0, 1, 1])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )]
        );
    }

    #[rstest]
    fn test_hueckel_aromaticity_recognize_from_rings_borazine_permissive(borazine: Molecule) {
        let rings = borazine
            .rings(
                RingModel {
                    kind: RingSetKind::Relevant,
                    max_ring_size: RingLimits::default().max_ring_size,
                },
                RingConfig::default(),
            )
            .into_ring_set();
        let electrons_at =
            |v: AtomId| match borazine.atom(v).attributes().constraints.aromatic_valence() {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            };
        let aromatic_systems = permissive_hueckel().recognize_from_rings(
            &borazine,
            &rings,
            &|v| matches!(electrons_at(v), AromaticValence::Aromatic(_)),
            &|v, _| electrons_at(v),
        );
        assert_eq!(aromatic_systems.len(), 1);
        assert_eq!(aromatic_systems[0].0.len(), 6);
        assert_eq!(electron_total(&aromatic_systems[0]), 6);
    }

    #[rstest]
    #[case::empty(vec![], vec![])]
    #[case::single(
        vec![HashSet::from([AtomId(0), AtomId(1)])],
        vec![vec![AtomId(0), AtomId(1)]]
    )]
    #[case::disjoint(
        vec![
            HashSet::from([AtomId(0), AtomId(1)]),
            HashSet::from([AtomId(3), AtomId(4)]),
        ],
        vec![
            vec![AtomId(0), AtomId(1)],
            vec![AtomId(3), AtomId(4)],
        ]
    )]
    #[case::overlapping(
        vec![
            HashSet::from([AtomId(0), AtomId(1)]),
            HashSet::from([AtomId(1), AtomId(2)]),
        ],
        vec![vec![AtomId(0), AtomId(1), AtomId(2)]]
    )]
    #[case::transitive(
        vec![
            HashSet::from([AtomId(0), AtomId(1)]),
            HashSet::from([AtomId(3), AtomId(4)]),
            HashSet::from([AtomId(1), AtomId(3)]),
        ],
        vec![vec![
            AtomId(0),
            AtomId(1),
            AtomId(3),
            AtomId(4),
        ]]
    )]
    #[case::two_components(
        vec![
            HashSet::from([AtomId(0), AtomId(1)]),
            HashSet::from([AtomId(1), AtomId(2)]),
            HashSet::from([AtomId(5), AtomId(6)]),
            HashSet::from([AtomId(6), AtomId(7)]),
        ],
        vec![
            vec![AtomId(0), AtomId(1), AtomId(2)],
            vec![AtomId(5), AtomId(6), AtomId(7)],
        ]
    )]
    fn test_merge_overlapping_aromatic_systems(
        #[case] aromatic_systems: Vec<HashSet<AtomId>>,
        #[case] expected: Vec<Vec<AtomId>>,
    ) {
        let mut merged: Vec<Vec<AtomId>> = merge_overlapping_aromatic_systems(aromatic_systems)
            .into_iter()
            .map(|aromatic_system| {
                let mut atoms: Vec<AtomId> = aromatic_system.into_iter().collect();
                atoms.sort_unstable();
                atoms
            })
            .collect();
        merged.sort_unstable();

        assert_eq!(merged, expected);
    }
}
