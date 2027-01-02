//! Sims's filter and BFS Schreier trees for exact point-stabilizer computation.

use std::mem;

use crate::{DynPermutation, PermutationGroupError};

const UNVISITED: u32 = u32::MAX;
const ROOT_GEN: u32 = u32::MAX;

/// Compact support bitset (`v` set iff `perm(v) != v`) for exact disjoint-support pruning.
#[derive(Clone, Debug)]
pub(crate) enum Support {
    U64(u64),
    U128(u128),
    Wide(Vec<u64>),
}

impl Support {
    pub(crate) fn from_permutation(perm: &DynPermutation) -> Self {
        let image = perm.image();
        let n = image.len();
        if n <= 64 {
            let mut mask = 0u64;
            for (i, &img) in image.iter().enumerate() {
                if img as usize != i {
                    mask |= 1u64 << i;
                }
            }
            Self::U64(mask)
        } else if n <= 128 {
            let mut mask = 0u128;
            for (i, &img) in image.iter().enumerate() {
                if img as usize != i {
                    mask |= 1u128 << i;
                }
            }
            Self::U128(mask)
        } else {
            let mut words = vec![0u64; n.div_ceil(64)];
            for (i, &img) in image.iter().enumerate() {
                if img as usize != i {
                    words[i / 64] |= 1u64 << (i % 64);
                }
            }
            Self::Wide(words)
        }
    }

    #[inline]
    pub(crate) fn is_disjoint(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::U64(a), Self::U64(b)) => (a & b) == 0,
            (Self::U128(a), Self::U128(b)) => (a & b) == 0,
            (Self::Wide(a), Self::Wide(b)) => a.iter().zip(b).all(|(&x, &y)| (x & y) == 0),
            _ => unreachable!("supports in the same degree have matching width"),
        }
    }
}

/// Sims's filter: compresses an arbitrary stream of permutations into a compact generating set
/// (`<= degree * (degree - 1) / 2` non-identity elements) generating the exact same subgroup.
///
/// Supports O(inserted) buffer reuse across calls via [`Self::reset`] and
/// [`Self::take_generators`].
///
/// # Semantic properties
///
/// - For any sequence of degree-compatible permutations, [`Self::generators`] contains only
///   non-identity permutations, has length at most `degree * (degree.saturating_sub(1)) / 2`, and
///   generates the same subgroup of `S_degree` as the inserted sequence.
/// - [`Self::try_insert`] returns `None` and leaves stored generators unchanged when
///   `perm.degree() != self.degree()`.
/// - [`Self::reset`] (including across changing degrees) and [`Self::take_generators`] leave the
///   filter empty and equivalent to a freshly constructed filter of the target degree.
#[derive(Clone, Debug, Default)]
pub struct SimsFilter {
    degree: usize,
    /// For each `i`, entries `(j, gen_idx)` where generator `gen_idx` fixes `0..i` and maps `i -> j`.
    buckets: Vec<Vec<(u32, usize)>>,
    dirty_buckets: Vec<usize>,
    generators: Vec<DynPermutation>,
    inv_generators: Vec<DynPermutation>,
}

impl SimsFilter {
    /// Create an empty filter over `0..degree`.
    pub fn new(degree: usize) -> Self {
        Self {
            degree,
            buckets: vec![Vec::new(); degree],
            dirty_buckets: Vec::new(),
            generators: Vec::new(),
            inv_generators: Vec::new(),
        }
    }

    /// Domain degree accepted by this filter.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Clear all stored generators and configure this filter for `0..degree`, reusing allocations.
    pub fn reset(&mut self, degree: usize) {
        if self.buckets.len() < degree {
            self.buckets.resize_with(degree, Vec::new);
        }
        for &idx in &self.dirty_buckets {
            self.buckets[idx].clear();
        }
        self.dirty_buckets.clear();
        self.generators.clear();
        self.inv_generators.clear();
        self.degree = degree;
    }

    /// Insert `perm`, returning `None` if `perm.degree() != self.degree()`, `Some(true)` if a
    /// new generator was retained, or `Some(false)` if `perm` reduced to the identity.
    pub fn try_insert(&mut self, mut perm: DynPermutation) -> Option<bool> {
        if perm.degree() != self.degree {
            return None;
        }
        while let Some(i) = perm.first_moved() {
            let j = perm.image()[i];
            if let Some(&(_, gen_idx)) = self.buckets[i].iter().find(|&&(img, _)| img == j) {
                perm.compose_left_with(&self.inv_generators[gen_idx]);
            } else {
                let gen_idx = self.generators.len();
                let inv = perm.inverse();
                if self.buckets[i].is_empty() {
                    self.dirty_buckets.push(i);
                }
                self.buckets[i].push((j, gen_idx));
                self.generators.push(perm);
                self.inv_generators.push(inv);
                return Some(true);
            }
        }
        Some(false)
    }

    /// Insert `perm`, returning whether a new generator was retained.
    ///
    /// # Panics
    ///
    /// Panics if `perm.degree() != self.degree()`.
    pub fn insert(&mut self, perm: DynPermutation) -> bool {
        self.try_insert(perm)
            .expect("permutation degree must equal SimsFilter degree")
    }

    /// Whether no non-identity generators have been retained.
    pub fn is_empty(&self) -> bool {
        self.generators.is_empty()
    }

    /// Retained non-identity generators.
    pub fn generators(&self) -> &[DynPermutation] {
        &self.generators
    }

    /// Take the retained generators and reset this filter to empty at the same degree,
    /// preserving bucket allocations.
    pub fn take_generators(&mut self) -> Vec<DynPermutation> {
        for &idx in &self.dirty_buckets {
            self.buckets[idx].clear();
        }
        self.dirty_buckets.clear();
        self.inv_generators.clear();
        mem::take(&mut self.generators)
    }

    /// Consume the filter and return the retained generators.
    pub fn into_generators(self) -> Vec<DynPermutation> {
        self.generators
    }
}

/// BFS Schreier tree rooted at a single base point in `0..degree`.
///
/// Stores the exact orbit `base^⟨generators⟩` (with `orbit()[0] == base` and `orbit()[1..]`
/// sorted ascending), spanning-tree coset representatives `u_x` satisfying `u_x(base) = x`,
/// one-level sifting into `Stab(base)`, and exact Schreier generator extraction for `Stab(base)`.
///
/// # Semantic properties
///
/// - [`Self::orbit`] equals `{ g(base) : g ∈ ⟨generators⟩ }` with `orbit()[0] == base` and
///   `orbit()[1..]` strictly increasing, independent of generator order or generating basis.
/// - For every `target` in [`Self::orbit`], `u = self.coset_representative(target).unwrap()`
///   lies in `⟨generators⟩`, satisfies `u(base) == target`, agrees with
///   [`Self::coset_representative_into`], and [`Self::compose_coset_representative_into`] writes
///   `perm.compose(&u)`.
/// - [`Self::coset_representative_into`], [`Self::compose_coset_representative_into`], and
///   [`Self::sift`] return `None` and leave output/mutated buffers unchanged on degree mismatch
///   or non-orbit target.
/// - For every `g ∈ ⟨generators⟩`, [`Self::sift`] replaces `g` with `u_{g(base)}^{-1} ∘ g`,
///   which fixes `base` and lies in `Stab_{⟨generators⟩}(base)`.
/// - [`Self::stabilizer_generators`] and [`Self::stabilizer_generators_into`] generate the exact
///   point stabilizer `Stab_{⟨generators⟩}(base)`.
#[derive(Clone, Debug)]
pub struct SchreierTree {
    degree: usize,
    base: u32,
    orbit: Vec<u32>,
    parent_pt: Vec<u32>,
    parent_gen: Vec<u32>,
    generators: Vec<DynPermutation>,
    inv_generators: Vec<DynPermutation>,
}

impl SchreierTree {
    /// Build the exact BFS Schreier tree of `base` in `0..degree` under `generators`.
    ///
    /// # Panics
    ///
    /// Panics if `base >= degree` or any generator's degree differs from `degree`.
    pub fn build(degree: usize, base: usize, generators: &[DynPermutation]) -> Self {
        Self::try_build(degree, base, generators).expect("valid SchreierTree inputs")
    }

    /// Checked construction of the exact BFS Schreier tree of `base` in `0..degree`.
    ///
    /// # Errors
    ///
    /// - [`PermutationGroupError::PointOutOfRange`] if `base >= degree`.
    /// - [`PermutationGroupError::DegreeMismatch`] if any generator's degree differs from `degree`.
    pub fn try_build(
        degree: usize,
        base: usize,
        generators: &[DynPermutation],
    ) -> Result<Self, PermutationGroupError> {
        if base >= degree {
            return Err(PermutationGroupError::PointOutOfRange {
                point: base,
                degree,
            });
        }
        let mut active_gens = Vec::with_capacity(generators.len());
        for (generator_index, gen) in generators.iter().enumerate() {
            if gen.degree() != degree {
                return Err(PermutationGroupError::DegreeMismatch {
                    generator_index,
                    expected: degree,
                    actual: gen.degree(),
                });
            }
            if !gen.is_identity() {
                active_gens.push(gen.clone());
            }
        }

        let mut parent_pt = vec![UNVISITED; degree];
        let mut parent_gen = vec![ROOT_GEN; degree];
        let mut orbit = Vec::new();
        parent_pt[base] = base as u32;
        orbit.push(base as u32);

        let mut head = 0;
        while head < orbit.len() {
            let x = orbit[head] as usize;
            head += 1;
            for (gen_idx, gen) in active_gens.iter().enumerate() {
                let y = gen.apply(x);
                if parent_pt[y] == UNVISITED {
                    parent_pt[y] = x as u32;
                    parent_gen[y] = gen_idx as u32;
                    orbit.push(y as u32);
                }
            }
        }
        orbit[1..].sort_unstable();

        let inv_generators = active_gens.iter().map(DynPermutation::inverse).collect();
        Ok(Self {
            degree,
            base: base as u32,
            orbit,
            parent_pt,
            parent_gen,
            generators: active_gens,
            inv_generators,
        })
    }

    /// Domain degree of this Schreier tree.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Root base point of this Schreier tree.
    pub fn base(&self) -> usize {
        self.base as usize
    }

    /// Exact orbit of [`Self::base`], with `orbit()[0] == base` and `orbit()[1..]` sorted
    /// ascending.
    pub fn orbit(&self) -> &[u32] {
        &self.orbit
    }

    /// Whether `point` belongs to [`Self::orbit`]. Points outside `0..degree` return `false`.
    pub fn contains(&self, point: usize) -> bool {
        point < self.degree && self.parent_pt[point] != UNVISITED
    }

    /// Non-identity generators used to construct this tree.
    pub fn generators(&self) -> &[DynPermutation] {
        &self.generators
    }

    /// Reconstruct the left coset representative `u_target` mapping `base -> target`, or `None`
    /// if `target` is not in [`Self::orbit`].
    pub fn coset_representative(&self, target: usize) -> Option<DynPermutation> {
        if !self.contains(target) {
            return None;
        }
        let mut out = DynPermutation::identity(self.degree);
        let mut scratch = DynPermutation::identity(self.degree);
        self.coset_representative_into(target, &mut out, &mut scratch)?;
        Some(out)
    }

    /// Reconstruct `u_target` (mapping `base -> target`) into `out`, reusing `out` and `scratch`.
    ///
    /// Returns `None` and leaves `out` unchanged if `target` is not in [`Self::orbit`].
    pub fn coset_representative_into(
        &self,
        target: usize,
        out: &mut DynPermutation,
        scratch: &mut DynPermutation,
    ) -> Option<()> {
        if !self.contains(target) {
            return None;
        }
        out.set_identity(self.degree);
        self.compose_tree_path_into(target, out, scratch);
        Some(())
    }

    /// Write `perm ∘ u_target` into `out`, reusing `out` and `scratch`.
    ///
    /// Returns `None` and leaves `out` unchanged if `perm.degree() != self.degree()` or `target`
    /// is not in [`Self::orbit`].
    pub fn compose_coset_representative_into(
        &self,
        perm: &DynPermutation,
        target: usize,
        out: &mut DynPermutation,
        scratch: &mut DynPermutation,
    ) -> Option<()> {
        if perm.degree() != self.degree || !self.contains(target) {
            return None;
        }
        out.clone_from(perm);
        self.compose_tree_path_into(target, out, scratch);
        Some(())
    }

    /// One-level sifting: replace `perm` in place with `u_{perm(base)}^{-1} ∘ perm`, which fixes
    /// [`Self::base`].
    ///
    /// Returns `None` and leaves `perm` unchanged if `perm.degree() != self.degree()` or
    /// `perm(base)` is not in [`Self::orbit`].
    pub fn sift(&self, perm: &mut DynPermutation) -> Option<()> {
        if perm.degree() != self.degree {
            return None;
        }
        let mut cur = perm.apply(self.base as usize);
        if !self.contains(cur) {
            return None;
        }
        while cur != self.base as usize {
            let inv_gen = &self.inv_generators[self.parent_gen[cur] as usize];
            perm.compose_left_with(inv_gen);
            cur = self.parent_pt[cur] as usize;
        }
        Some(())
    }

    /// Compute an exact Sims-filtered generating set for `Stab_{⟨generators⟩}(self.base)`.
    pub fn stabilizer_generators(&self) -> Vec<DynPermutation> {
        let mut filter = SimsFilter::new(self.degree);
        self.stabilizer_generators_into(&mut filter);
        filter.into_generators()
    }

    /// Populate `filter` (resetting it to [`Self::degree`]) with an exact Sims-filtered
    /// generating set for `Stab_{⟨generators⟩}(self.base)`.
    pub fn stabilizer_generators_into(&self, filter: &mut SimsFilter) {
        filter.reset(self.degree);
        if self.generators.is_empty() {
            return;
        }
        let base = self.base as usize;
        if self.orbit.len() <= 1 {
            for gen in &self.generators {
                filter.insert(gen.clone());
            }
            return;
        }

        let gen_supports: Vec<Support> = self
            .generators
            .iter()
            .map(Support::from_permutation)
            .collect();

        for gen in &self.generators {
            if gen.apply(base) == base {
                filter.insert(gen.clone());
            }
        }

        let mut u_x = DynPermutation::identity(self.degree);
        let mut scratch = DynPermutation::identity(self.degree);
        let mut candidate = DynPermutation::identity(self.degree);

        for &x_u32 in &self.orbit {
            let x = x_u32 as usize;
            self.coset_representative_into(x, &mut u_x, &mut scratch);
            let u_x_supp = (x != base).then(|| Support::from_permutation(&u_x));

            for (gen_idx, gen) in self.generators.iter().enumerate() {
                let y = gen.apply(x);
                if x == base && y == base {
                    continue;
                }
                if self.parent_pt[y] as usize == x && self.parent_gen[y] as usize == gen_idx {
                    continue;
                }
                if u_x_supp
                    .as_ref()
                    .is_some_and(|u_supp| gen_supports[gen_idx].is_disjoint(u_supp))
                {
                    continue;
                }

                gen.compose_into(&u_x, &mut candidate);
                self.sift(&mut candidate);
                if !candidate.is_identity() {
                    filter.insert(candidate.clone());
                }
            }
        }
    }

    fn compose_tree_path_into(
        &self,
        target: usize,
        out: &mut DynPermutation,
        scratch: &mut DynPermutation,
    ) {
        let mut cur = target;
        while cur != self.base as usize {
            let gen = &self.generators[self.parent_gen[cur] as usize];
            out.compose_into(gen, scratch);
            mem::swap(out, scratch);
            cur = self.parent_pt[cur] as usize;
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    fn generated_closure(degree: usize, generators: &[DynPermutation]) -> BTreeSet<DynPermutation> {
        let identity = DynPermutation::identity(degree);
        let mut seen = BTreeSet::from([identity.clone()]);
        let mut frontier = vec![identity];
        while let Some(current) = frontier.pop() {
            for gen in generators {
                let next = gen.compose(&current).expect("matching degrees");
                if seen.insert(next.clone()) {
                    frontier.push(next);
                }
            }
        }
        seen
    }

    #[rstest]
    #[case::empty_degree_0(0, vec![], 1)]
    #[case::identities_only(4, vec![vec![0, 1, 2, 3], vec![0, 1, 2, 3]], 1)]
    #[case::redundant_s3(
        3,
        vec![
            vec![1, 0, 2],
            vec![0, 2, 1],
            vec![2, 1, 0],
            vec![1, 2, 0],
            vec![2, 0, 1],
        ],
        6,
    )]
    #[case::d4(4, vec![vec![1, 2, 3, 0], vec![0, 3, 2, 1]], 8)]
    fn test_sims_filter_insert(
        #[case] degree: usize,
        #[case] images: Vec<Vec<u32>>,
        #[case] expected_order: usize,
    ) {
        let mut filter = SimsFilter::new(degree);
        assert_eq!(filter.degree(), degree);
        assert!(filter.is_empty());

        let perms: Vec<DynPermutation> = images
            .into_iter()
            .map(|img| DynPermutation::try_from(img).expect("case is a permutation"))
            .collect();
        for perm in &perms {
            let _ = filter.insert(perm.clone());
        }
        assert!(filter.generators().iter().all(|g| !g.is_identity()));
        assert_eq!(
            generated_closure(degree, filter.generators()).len(),
            expected_order
        );
        assert_eq!(
            generated_closure(degree, filter.generators()),
            generated_closure(degree, &perms),
        );
    }

    #[rstest]
    fn test_sims_filter_try_insert_mismatch() {
        let mut filter = SimsFilter::new(3);
        assert_eq!(filter.try_insert(DynPermutation::from_image(&[1, 0])), None);
        assert_eq!(
            filter.try_insert(DynPermutation::from_image(&[0, 1, 2])),
            Some(false)
        );
        assert_eq!(
            filter.try_insert(DynPermutation::from_image(&[1, 0, 2])),
            Some(true)
        );
        assert_eq!(
            filter.try_insert(DynPermutation::from_image(&[1, 0, 2])),
            Some(false)
        );
    }

    #[rstest]
    #[should_panic(expected = "permutation degree must equal SimsFilter degree")]
    fn test_sims_filter_insert_error() {
        let mut filter = SimsFilter::new(3);
        filter.insert(DynPermutation::identity(4));
    }

    #[rstest]
    fn test_sims_filter_take_and_reset_reuse() {
        let mut filter = SimsFilter::default();
        assert_eq!(filter.degree(), 0);

        filter.reset(4);
        assert_eq!(filter.degree(), 4);
        assert!(filter.insert(DynPermutation::from_image(&[1, 0, 2, 3])));
        let first = filter.take_generators();
        assert_eq!(first, vec![DynPermutation::from_image(&[1, 0, 2, 3])]);
        assert!(filter.is_empty());

        // Reusing after `take_generators` without `reset` must work cleanly at the same degree.
        assert!(filter.insert(DynPermutation::from_image(&[1, 0, 2, 3])));
        assert_eq!(filter.generators().len(), 1);

        // Resetting to a smaller degree updates `degree()` and clears prior state.
        filter.reset(2);
        assert_eq!(filter.degree(), 2);
        assert!(filter.is_empty());
        assert_eq!(filter.try_insert(DynPermutation::identity(4)), None);
        assert!(filter.insert(DynPermutation::from_image(&[1, 0])));
        assert_eq!(
            filter.into_generators(),
            vec![DynPermutation::from_image(&[1, 0])]
        );
    }

    #[rstest]
    #[case::empty_generators(4, 2, vec![], vec![2], 1)]
    #[case::cycle_4(4, 1, vec![vec![1, 2, 3, 0]], vec![1, 0, 2, 3], 1)]
    #[case::d4_base_0(4, 0, vec![vec![1, 2, 3, 0], vec![0, 3, 2, 1]], vec![0, 1, 2, 3], 2)]
    #[case::two_disjoint_transpositions(
        4,
        2,
        vec![vec![1, 0, 2, 3], vec![0, 1, 3, 2]],
        vec![2, 3],
        2,
    )]
    #[case::s4_base_0(
        4,
        0,
        vec![vec![1, 0, 2, 3], vec![1, 2, 3, 0]],
        vec![0, 1, 2, 3],
        6,
    )]
    fn test_schreier_tree_build_and_stabilizer(
        #[case] degree: usize,
        #[case] base: usize,
        #[case] images: Vec<Vec<u32>>,
        #[case] expected_orbit: Vec<u32>,
        #[case] expected_stab_order: usize,
    ) {
        let gens: Vec<DynPermutation> = images
            .into_iter()
            .map(|img| DynPermutation::try_from(img).expect("case is a permutation"))
            .collect();
        let tree = SchreierTree::build(degree, base, &gens);
        assert_eq!(tree.degree(), degree);
        assert_eq!(tree.base(), base);
        assert_eq!(tree.orbit(), expected_orbit.as_slice());

        let full_group = generated_closure(degree, &gens);
        for point in 0..=degree {
            let in_orbit = expected_orbit.contains(&(point as u32));
            assert_eq!(tree.contains(point), in_orbit);
            if in_orbit {
                let rep = tree
                    .coset_representative(point)
                    .expect("orbit point has representative");
                assert_eq!(rep.apply(base), point);
                assert!(full_group.contains(&rep));
            } else {
                assert_eq!(tree.coset_representative(point), None);
            }
        }

        let stab_gens = tree.stabilizer_generators();
        let stab_group = generated_closure(degree, &stab_gens);
        let expected_stab: BTreeSet<DynPermutation> = full_group
            .into_iter()
            .filter(|perm| perm.apply(base) == base)
            .collect();
        assert_eq!(stab_group.len(), expected_stab_order);
        assert_eq!(stab_group, expected_stab);
    }

    #[rstest]
    #[case::zero_degree(
        0,
        0,
        vec![],
        PermutationGroupError::PointOutOfRange { point: 0, degree: 0 },
    )]
    #[case::base_out_of_range(
        3,
        3,
        vec![],
        PermutationGroupError::PointOutOfRange { point: 3, degree: 3 },
    )]
    #[case::generator_mismatch(
        3,
        0,
        vec![vec![0, 1, 2], vec![1, 0]],
        PermutationGroupError::DegreeMismatch {
            generator_index: 1,
            expected: 3,
            actual: 2,
        },
    )]
    fn test_schreier_tree_try_build_error(
        #[case] degree: usize,
        #[case] base: usize,
        #[case] images: Vec<Vec<u32>>,
        #[case] expected: PermutationGroupError,
    ) {
        let gens: Vec<DynPermutation> = images
            .into_iter()
            .map(|img| DynPermutation::try_from(img).expect("case is a permutation"))
            .collect();
        assert_eq!(
            SchreierTree::try_build(degree, base, &gens).unwrap_err(),
            expected
        );
    }

    #[rstest]
    fn test_schreier_tree_compose_and_sift() {
        let gens = [
            DynPermutation::from_image(&[1, 2, 3, 0]),
            DynPermutation::from_image(&[0, 3, 2, 1]),
        ];
        let tree = SchreierTree::build(4, 0, &gens);

        let prefix = DynPermutation::from_image(&[2, 3, 0, 1]);
        let mut out = DynPermutation::identity(1);
        let mut scratch = DynPermutation::identity(1);
        assert_eq!(
            tree.compose_coset_representative_into(&prefix, 3, &mut out, &mut scratch),
            Some(()),
        );
        let rep = tree.coset_representative(3).expect("3 is in orbit");
        assert_eq!(out, prefix.compose(&rep).expect("matching degrees"));

        // Wrong degree or outside orbit leaves `out` unchanged.
        let snapshot = out.clone();
        assert_eq!(
            tree.compose_coset_representative_into(
                &DynPermutation::identity(2),
                3,
                &mut out,
                &mut scratch,
            ),
            None,
        );
        assert_eq!(out, snapshot);
        assert_eq!(
            tree.compose_coset_representative_into(&prefix, 4, &mut out, &mut scratch),
            None,
        );
        assert_eq!(out, snapshot);

        // Sifting a group element fixes base and stays in D4.
        let mut elem = DynPermutation::from_image(&[3, 0, 1, 2]);
        assert_eq!(tree.sift(&mut elem), Some(()));
        assert_eq!(elem.apply(0), 0);

        // Sifting on a disconnected orbit rejects elements moving base outside the orbit.
        let small = SchreierTree::build(4, 0, &[DynPermutation::from_image(&[1, 0, 2, 3])]);
        let mut outside = DynPermutation::from_image(&[2, 3, 0, 1]);
        let outside_snapshot = outside.clone();
        assert_eq!(small.sift(&mut outside), None);
        assert_eq!(outside, outside_snapshot);
        assert_eq!(small.sift(&mut DynPermutation::identity(2)), None);
    }

    #[rstest]
    fn test_schreier_tree_wide_disjoint_support_stabilizer() {
        // Degree 130 exercises `Support::Wide` (3 u64 words) with disjoint commuting cycles.
        let degree = 130;
        let mut swap_01: Vec<u32> = (0..degree as u32).collect();
        swap_01.swap(0, 1);
        let mut cycle_tail: Vec<u32> = (0..degree as u32).collect();
        cycle_tail[127] = 128;
        cycle_tail[128] = 129;
        cycle_tail[129] = 127;

        let gens = [
            DynPermutation::from_image(&swap_01),
            DynPermutation::from_image(&cycle_tail),
        ];
        let tree = SchreierTree::build(degree, 0, &gens);
        assert_eq!(tree.orbit(), &[0, 1]);

        let mut filter = SimsFilter::default();
        tree.stabilizer_generators_into(&mut filter);
        assert_eq!(
            filter.generators(),
            &[DynPermutation::from_image(&cycle_tail)]
        );
    }
}
