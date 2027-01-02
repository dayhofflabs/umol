//! Arbitrary-degree permutations.

use std::cmp::Ordering;

use crate::PermutationError;

/// A permutation with runtime degree, in one-line notation backed by compact `u32` storage.
///
/// Unlike [`Permutation`](crate::Permutation), this action has no fixed maximum degree and is not
/// `Copy`. Its direction is `new[i] = old[action[i]]`, and composition is `(f ∘ g)(x) = f(g(x))`.
/// The ordering compares degree first, then the image lexicographically.
///
/// # Semantic properties
///
/// - [`Self::compose`] is associative with [`Self::identity`] as two-sided identity and
///   [`Self::inverse`] as two-sided inverse; `inverse` is an involution and
///   `self.apply(self.inverse().apply(x)) == x`.
/// - [`Self::act`] satisfies `(f ∘ g).act(xs) == g.act(&f.act(xs))` and roundtrips with
///   [`Self::between`] on slices of distinct values (`between(xs, &p.act(xs)) == Some(p)`).
/// - [`Self::first_moved`] returns `None` iff [`Self::is_identity`] holds, and `Some(i)` iff
///   `apply(i) != i` and `apply(j) == j` for all `j < i`.
/// - [`Self::compose_into`] and [`Self::compose_left_with`] agree with [`Self::compose`] on
///   matching degrees and return `None` without modifying the destination buffer on degree
///   mismatch; [`Self::set_identity`] sets `self` to `DynPermutation::identity(degree)`.
/// - `TryFrom<&[u32]>` and `TryFrom<Vec<u32>>` accept bijections of `0..len` and reject
///   out-of-range or duplicate entries with the corresponding [`PermutationError`] variant.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DynPermutation {
    image: Vec<u32>,
}

impl DynPermutation {
    /// The identity action of `degree`.
    pub fn identity(degree: usize) -> Self {
        Self {
            image: (0..degree as u32).collect(),
        }
    }

    /// Build from a one-line image.
    ///
    /// # Panics
    ///
    /// Panics unless `image` is a bijection of `0..image.len()`.
    pub fn from_image(image: &[u32]) -> Self {
        Self::try_from(image).expect("invalid permutation image")
    }

    /// The number of positions the action is defined on.
    pub fn degree(&self) -> usize {
        self.image.len()
    }

    /// The compact one-line image of this action.
    pub fn image(&self) -> &[u32] {
        &self.image
    }

    /// Image of `position` under this permutation: `σ(position)`.
    ///
    /// # Panics
    ///
    /// Panics if `position >= self.degree()`.
    pub fn apply(&self, position: usize) -> usize {
        assert!(position < self.degree(), "apply index out of range");
        self.image[position] as usize
    }

    /// Whether every position in `0..self.degree()` is fixed.
    pub fn is_identity(&self) -> bool {
        self.first_moved().is_none()
    }

    /// The smallest position `i` with `σ(i) != i`, or `None` if this is the identity.
    pub fn first_moved(&self) -> Option<usize> {
        self.image
            .iter()
            .enumerate()
            .find_map(|(position, &value)| (value as usize != position).then_some(position))
    }

    /// Reorder `items` by this action, returning `None` when their length differs from its degree.
    pub fn act<T: Clone>(&self, items: &[T]) -> Option<Vec<T>> {
        (items.len() == self.degree()).then(|| {
            self.image
                .iter()
                .map(|&position| items[position as usize].clone())
                .collect()
        })
    }

    /// Function composition `self ∘ other`: `(self ∘ other)(x) = self(other(x))`.
    ///
    /// Returns `None` when the actions have different degrees.
    pub fn compose(&self, other: &Self) -> Option<Self> {
        (self.degree() == other.degree()).then(|| Self {
            image: other
                .image
                .iter()
                .map(|&position| self.image[position as usize])
                .collect(),
        })
    }

    /// Replace `self` in place with the identity action of `degree`, reusing backing storage.
    pub fn set_identity(&mut self, degree: usize) {
        self.image.clear();
        self.image.extend(0..degree as u32);
    }

    /// Write `self ∘ other` into `out`, reusing its backing storage.
    ///
    /// Returns `None` and leaves `out` unchanged when `self` and `other` have different degrees.
    pub fn compose_into(&self, other: &Self, out: &mut Self) -> Option<()> {
        if self.degree() != other.degree() {
            return None;
        }
        out.image.clear();
        out.image.extend(
            other
                .image
                .iter()
                .map(|&position| self.image[position as usize]),
        );
        Some(())
    }

    /// Replace `self` in place with `left ∘ self`.
    ///
    /// Returns `None` and leaves `self` unchanged when `left` and `self` have different degrees.
    pub fn compose_left_with(&mut self, left: &Self) -> Option<()> {
        if left.degree() != self.degree() {
            return None;
        }
        for slot in &mut self.image {
            *slot = left.image[*slot as usize];
        }
        Some(())
    }

    /// The inverse action.
    pub fn inverse(&self) -> Self {
        let mut image = vec![0u32; self.degree()];
        for (position, &source) in self.image.iter().enumerate() {
            image[source as usize] = position as u32;
        }
        Self { image }
    }

    /// The unique action carrying `from` to `to`, such that `action.act(from) == Some(to)`.
    ///
    /// Returns `None` when the slices have different lengths, are not reorderings of the same
    /// values, or repeated equal values make the action non-unique.
    pub fn between<T: Eq>(from: &[T], to: &[T]) -> Option<Self> {
        if from.len() != to.len() {
            return None;
        }
        let mut image = Vec::with_capacity(from.len());
        let mut used = vec![false; from.len()];
        for target in to {
            let source = from.iter().position(|value| value == target)?;
            if used[source] {
                return None;
            }
            used[source] = true;
            image.push(source as u32);
        }
        Some(Self { image })
    }
}

impl PartialOrd for DynPermutation {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for DynPermutation {
    fn cmp(&self, other: &Self) -> Ordering {
        self.degree()
            .cmp(&other.degree())
            .then_with(|| self.image.cmp(&other.image))
    }
}

fn validate_image(image: &[u32]) -> Result<(), PermutationError> {
    let degree = image.len();
    let mut seen = vec![false; degree];
    for (position, &value) in image.iter().enumerate() {
        let target = value as usize;
        if target >= degree {
            return Err(PermutationError::ImageValueOutOfRange {
                position,
                value: target,
                degree,
            });
        }
        if seen[target] {
            return Err(PermutationError::DuplicateImageValue { value: target });
        }
        seen[target] = true;
    }
    Ok(())
}

/// Checked construction from a one-line image.
///
/// # Errors
///
/// Returns an error when the image contains a value outside `0..image.len()`
/// or repeats a value.
impl TryFrom<&[u32]> for DynPermutation {
    type Error = PermutationError;

    fn try_from(image: &[u32]) -> Result<Self, Self::Error> {
        validate_image(image)?;
        Ok(Self {
            image: image.to_vec(),
        })
    }
}

/// Checked construction from an owned one-line image.
///
/// # Errors
///
/// Returns an error when the image contains a value outside `0..image.len()`
/// or repeats a value.
impl TryFrom<Vec<u32>> for DynPermutation {
    type Error = PermutationError;

    fn try_from(image: Vec<u32>) -> Result<Self, Self::Error> {
        validate_image(&image)?;
        Ok(Self { image })
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::empty(vec![], vec![])]
    #[case::nonidentity(vec![2, 0, 1], vec![2, 0, 1])]
    #[case::above_stereo_limit(
        vec![6, 5, 4, 3, 2, 1, 0],
        vec![6, 5, 4, 3, 2, 1, 0],
    )]
    fn test_dyn_permutation_try_from(#[case] image: Vec<u32>, #[case] expected: Vec<u32>) {
        assert_eq!(
            DynPermutation::try_from(image.as_slice())
                .expect("case is a permutation")
                .image(),
            expected,
        );
        assert_eq!(
            DynPermutation::try_from(image)
                .expect("case is a permutation")
                .image(),
            expected,
        );
    }

    #[rstest]
    #[case::out_of_range(
        vec![0, 3, 1],
        PermutationError::ImageValueOutOfRange {
            position: 1,
            value: 3,
            degree: 3,
        },
    )]
    #[case::duplicate(
        vec![0, 1, 1],
        PermutationError::DuplicateImageValue { value: 1 },
    )]
    fn test_dyn_permutation_try_from_error(
        #[case] image: Vec<u32>,
        #[case] expected: PermutationError,
    ) {
        assert_eq!(DynPermutation::try_from(image), Err(expected));
    }

    #[rstest]
    #[case::empty(0, Vec::<u8>::new())]
    #[case::populated(8, (0_u8..8).collect())]
    fn test_dyn_permutation_identity(#[case] degree: usize, #[case] values: Vec<u8>) {
        let identity = DynPermutation::identity(degree);
        assert_eq!(identity.degree(), degree);
        assert!(identity.is_identity());
        assert_eq!(identity.first_moved(), None);
        assert_eq!(identity.act(&values), Some(values));
    }

    #[rstest]
    #[case::empty(&[])]
    #[case::cycle(&[2, 0, 1])]
    fn test_dyn_permutation_from_image(#[case] image: &[u32]) {
        assert_eq!(DynPermutation::from_image(image).image(), image);
    }

    #[rstest]
    #[case::duplicate(&[0, 1, 1])]
    #[case::out_of_range(&[0, 1, 3])]
    #[should_panic(expected = "invalid permutation image")]
    fn test_dyn_permutation_from_image_error(#[case] image: &[u32]) {
        DynPermutation::from_image(image);
    }

    #[rstest]
    #[case::position_0(&[2, 0, 3, 1], 0, 2)]
    #[case::position_3(&[2, 0, 3, 1], 3, 1)]
    fn test_dyn_permutation_apply(
        #[case] image: &[u32],
        #[case] position: usize,
        #[case] expected: usize,
    ) {
        assert_eq!(DynPermutation::from_image(image).apply(position), expected);
    }

    #[rstest]
    #[case::empty(&[], 0)]
    #[case::at_degree(&[1, 0], 2)]
    #[should_panic(expected = "apply index out of range")]
    fn test_dyn_permutation_apply_error(#[case] image: &[u32], #[case] position: usize) {
        let _ = DynPermutation::from_image(image).apply(position);
    }

    #[rstest]
    #[case::empty(&[], true, None)]
    #[case::identity(&[0, 1, 2], true, None)]
    #[case::first_position(&[1, 0, 2], false, Some(0))]
    #[case::later_position(&[0, 1, 3, 2], false, Some(2))]
    fn test_dyn_permutation_first_moved(
        #[case] image: &[u32],
        #[case] expected_identity: bool,
        #[case] expected_first: Option<usize>,
    ) {
        let perm = DynPermutation::from_image(image);
        assert_eq!(perm.is_identity(), expected_identity);
        assert_eq!(perm.first_moved(), expected_first);
    }

    #[rstest]
    #[case::compatible(
        vec![2, 0, 3, 1],
        vec![10, 11, 12, 13],
        Some(vec![12, 10, 13, 11]),
    )]
    #[case::short(vec![1, 0, 2], vec![10, 11], None)]
    fn test_dyn_permutation_act(
        #[case] image: Vec<u32>,
        #[case] values: Vec<u8>,
        #[case] expected: Option<Vec<u8>>,
    ) {
        let action = DynPermutation::try_from(image).expect("case is a permutation");
        assert_eq!(action.act(&values), expected);
    }

    #[rstest]
    #[case::compatible(
        vec![1, 2, 0],
        vec![2, 1, 0],
        Some(vec![0, 2, 1]),
    )]
    #[case::degree(vec![1, 0], vec![1, 2, 0], None)]
    fn test_dyn_permutation_compose(
        #[case] left: Vec<u32>,
        #[case] right: Vec<u32>,
        #[case] expected: Option<Vec<u32>>,
    ) {
        let left = DynPermutation::try_from(left).expect("case left is a permutation");
        let right = DynPermutation::try_from(right).expect("case right is a permutation");
        assert_eq!(
            left.compose(&right)
                .map(|permutation| permutation.image().to_vec()),
            expected,
        );
    }

    #[rstest]
    #[case::grow(&[1, 0], 4)]
    #[case::shrink(&[2, 0, 1], 1)]
    #[case::zero(&[1, 0], 0)]
    fn test_dyn_permutation_set_identity(#[case] initial: &[u32], #[case] degree: usize) {
        let mut perm = DynPermutation::from_image(initial);
        perm.set_identity(degree);
        assert_eq!(perm, DynPermutation::identity(degree));
    }

    #[rstest]
    #[case::compatible(&[1, 2, 0], &[2, 1, 0], &[1, 0], Some(&[0, 2, 1][..]))]
    #[case::degree_mismatch(&[1, 0], &[1, 2, 0], &[2, 0, 1], None)]
    fn test_dyn_permutation_compose_into(
        #[case] left: &[u32],
        #[case] right: &[u32],
        #[case] initial_out: &[u32],
        #[case] expected: Option<&[u32]>,
    ) {
        let left = DynPermutation::from_image(left);
        let right = DynPermutation::from_image(right);
        let mut out = DynPermutation::from_image(initial_out);
        let status = left.compose_into(&right, &mut out);
        assert_eq!(status.is_some(), expected.is_some());
        match expected {
            Some(expected_image) => assert_eq!(out.image(), expected_image),
            None => assert_eq!(out.image(), initial_out),
        }
    }

    #[rstest]
    #[case::compatible(&[2, 1, 0], &[1, 2, 0], Some(&[0, 2, 1][..]))]
    #[case::degree_mismatch(&[1, 2, 0], &[1, 0], None)]
    fn test_dyn_permutation_compose_left_with(
        #[case] initial: &[u32],
        #[case] left: &[u32],
        #[case] expected: Option<&[u32]>,
    ) {
        let mut perm = DynPermutation::from_image(initial);
        let left = DynPermutation::from_image(left);
        let status = perm.compose_left_with(&left);
        assert_eq!(status.is_some(), expected.is_some());
        match expected {
            Some(expected_image) => assert_eq!(perm.image(), expected_image),
            None => assert_eq!(perm.image(), initial),
        }
    }

    #[rstest]
    #[case::cycle(vec![1, 2, 0], vec![2, 0, 1])]
    #[case::transpositions(vec![1, 0, 3, 2], vec![1, 0, 3, 2])]
    fn test_dyn_permutation_inverse(#[case] image: Vec<u32>, #[case] expected: Vec<u32>) {
        let action = DynPermutation::try_from(image).expect("case is a permutation");
        assert_eq!(action.inverse().image(), expected);
        assert_eq!(
            action.compose(&action.inverse()),
            Some(DynPermutation::identity(action.degree())),
        );
    }

    #[rstest]
    #[case::nonidentity(
        &['a', 'b', 'c'],
        &['c', 'a', 'b'],
        Some(vec![2, 0, 1]),
    )]
    #[case::identity(&['a', 'b'], &['a', 'b'], Some(vec![0, 1]))]
    #[case::length(&['a', 'b'], &['a'], None)]
    #[case::membership(&['a', 'b'], &['a', 'c'], None)]
    #[case::repetition(&['a', 'a'], &['a', 'a'], None)]
    fn test_dyn_permutation_between(
        #[case] from: &[char],
        #[case] to: &[char],
        #[case] expected: Option<Vec<u32>>,
    ) {
        assert_eq!(
            DynPermutation::between(from, to).map(|permutation| permutation.image().to_vec()),
            expected,
        );
    }

    #[rstest]
    #[case::equal(vec![1, 0], vec![1, 0], Ordering::Equal)]
    #[case::same_degree(vec![0, 1, 2], vec![1, 0, 2], Ordering::Less)]
    #[case::degree_first(vec![2, 0, 1], vec![0, 1, 2, 3], Ordering::Less)]
    fn test_dyn_permutation_cmp(
        #[case] left: Vec<u32>,
        #[case] right: Vec<u32>,
        #[case] expected: Ordering,
    ) {
        let left = DynPermutation::try_from(left).expect("case left is a permutation");
        let right = DynPermutation::try_from(right).expect("case right is a permutation");
        assert_eq!(left.cmp(&right), expected);
    }
}
