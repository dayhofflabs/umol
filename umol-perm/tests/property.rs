//! Property tests for the permutation / coset algebra: structural round-trips
//! and group / coset-space laws.

use std::ptr;

use proptest::prelude::*;
use umol_perm::{
    ClassKey, Coset, DynPermutation, Orientation, OrientedPermutation, OrientedPermutationGroup,
    Permutation, PermutationGroup, MAX_DEGREE,
};

fn factorial(n: usize) -> usize {
    (1..=n).product::<usize>().max(1)
}

/// A uniform random permutation of `degree` positions, via its Lehmer rank.
fn permutation_of(degree: usize) -> impl Strategy<Value = Permutation> {
    (0..factorial(degree)).prop_map(move |rank| Permutation::unrank(degree, rank))
}

fn permutation() -> impl Strategy<Value = Permutation> {
    (2usize..=MAX_DEGREE).prop_flat_map(permutation_of)
}

fn permutation_image() -> impl Strategy<Value = Vec<usize>> {
    (0usize..=MAX_DEGREE)
        .prop_flat_map(|degree| Just((0..degree).collect::<Vec<_>>()).prop_shuffle())
}

fn dyn_permutation(degree: usize) -> impl Strategy<Value = DynPermutation> {
    prop::collection::vec(any::<u64>(), degree).prop_map(move |keys| {
        let mut image: Vec<u32> = (0..degree as u32).collect();
        image.sort_by_key(|&position| (keys[position as usize], position));
        DynPermutation::try_from(image).expect("sorted positions form a permutation")
    })
}

fn permutation_pair() -> impl Strategy<Value = (Permutation, Permutation)> {
    (2usize..=MAX_DEGREE).prop_flat_map(|d| (permutation_of(d), permutation_of(d)))
}

fn permutation_triple() -> impl Strategy<Value = (Permutation, Permutation, Permutation)> {
    (2usize..=MAX_DEGREE)
        .prop_flat_map(|d| (permutation_of(d), permutation_of(d), permutation_of(d)))
}

fn permutation_pair_with_items() -> impl Strategy<Value = (Permutation, Permutation, Vec<u16>)> {
    (2usize..=MAX_DEGREE).prop_flat_map(|degree| {
        (
            permutation_of(degree),
            permutation_of(degree),
            prop::collection::vec(any::<u16>(), degree),
        )
    })
}

/// A generated group, paired with its degree and generators. Degree is held low
/// so the closure check stays cheap.
fn permutation_group() -> impl Strategy<Value = (usize, Vec<Permutation>, PermutationGroup)> {
    (2usize..=4).prop_flat_map(|degree| {
        prop::collection::vec(permutation_of(degree), 0..=3).prop_map(move |generators| {
            let group = PermutationGroup::generate(degree, &generators);
            (degree, generators, group)
        })
    })
}

fn oriented_of(degree: usize) -> impl Strategy<Value = OrientedPermutation> {
    (
        permutation_of(degree),
        prop_oneof![Just(Orientation::Proper), Just(Orientation::Improper)],
    )
        .prop_map(|(permutation, orientation)| OrientedPermutation::new(permutation, orientation))
}

/// A generated oriented group, paired with its degree. Degree is held low so the
/// closure check (over all element pairs) stays cheap.
fn oriented_group(
) -> impl Strategy<Value = (usize, Vec<OrientedPermutation>, OrientedPermutationGroup)> {
    (2usize..=4).prop_flat_map(|degree| {
        prop::collection::vec(oriented_of(degree), 0..=3).prop_map(move |generators| {
            let group = OrientedPermutationGroup::generate(degree, &generators);
            (degree, generators, group)
        })
    })
}

fn geometry_class_key() -> impl Strategy<Value = ClassKey> {
    prop_oneof![
        Just(ClassKey::Tetrahedral),
        Just(ClassKey::CisTrans),
        Just(ClassKey::Axial),
        Just(ClassKey::SquarePlanar),
        Just(ClassKey::TrigonalBipyramidal),
        Just(ClassKey::Octahedral),
    ]
}

/// A class key paired with a valid coset index in its space.
fn coset_index() -> impl Strategy<Value = (ClassKey, u32)> {
    geometry_class_key().prop_flat_map(|key| (Just(key), 0..key.space().count() as u32))
}

fn coset_indices() -> impl Strategy<Value = (ClassKey, u32, u32)> {
    geometry_class_key().prop_flat_map(|key| {
        let count = key.space().count() as u32;
        (Just(key), 0..count, 0..count)
    })
}

fn coset_generators() -> impl Strategy<Value = (ClassKey, Vec<Permutation>)> {
    geometry_class_key().prop_flat_map(|key| {
        let space = key.space();
        let group_order = space.group().order();
        let parent_order = space.count() * group_order;
        prop::collection::vec(0..parent_order, 0..=4).prop_map(move |indices| {
            let generators = indices
                .into_iter()
                .map(|index| {
                    let group_element = space.group().elements()[index % group_order];
                    let coset = space
                        .unindex((index / group_order) as u32)
                        .expect("generated coset index is in range");
                    group_element.compose(coset)
                })
                .collect();
            (key, generators)
        })
    })
}

/// A class key with two parent-group relabelings and a valid coset index.
fn coset_relabelings() -> impl Strategy<Value = (ClassKey, Permutation, Permutation, u32)> {
    geometry_class_key().prop_flat_map(|key| {
        let space = key.space();
        let group_order = space.group().order();
        let parent_order = space.count() * group_order;
        (
            Just(key),
            0..parent_order,
            0..parent_order,
            0..space.count() as u32,
        )
            .prop_map(move |(key, first, second, index)| {
                let parent_element = |i: usize| {
                    let group_element = space.group().elements()[i % group_order];
                    let representative = space
                        .unindex((i / group_order) as u32)
                        .expect("generated coset index is in range");
                    group_element.compose(representative)
                };
                (key, parent_element(first), parent_element(second), index)
            })
    })
}

proptest! {
    #[test]
    fn test_dyn_permutation_laws(
        (left, middle, right) in (0usize..64).prop_flat_map(|degree| (
            dyn_permutation(degree),
            dyn_permutation(degree),
            dyn_permutation(degree),
        )),
    ) {
        let identity = DynPermutation::identity(left.degree());
        let values: Vec<usize> = (0..left.degree()).collect();

        prop_assert_eq!(left.compose(&identity), Some(left.clone()));
        prop_assert_eq!(identity.compose(&left), Some(left.clone()));
        prop_assert_eq!(left.compose(&left.inverse()), Some(identity.clone()));
        prop_assert_eq!(left.inverse().compose(&left), Some(identity));
        prop_assert_eq!(
            left.compose(&middle).and_then(|action| action.compose(&right)),
            middle
                .compose(&right)
                .and_then(|action| left.compose(&action)),
        );

        let sequential = left
            .act(&values)
            .and_then(|first| middle.act(&first));
        let composed = left
            .compose(&middle)
            .and_then(|action| action.act(&values));
        prop_assert_eq!(sequential, composed);

        let expected_compose = left.compose(&middle).expect("matching degrees");
        let mut into_buf = DynPermutation::identity(0);
        prop_assert_eq!(left.compose_into(&middle, &mut into_buf), Some(()));
        prop_assert_eq!(&into_buf, &expected_compose);

        let mut in_place = middle.clone();
        prop_assert_eq!(in_place.compose_left_with(&left), Some(()));
        prop_assert_eq!(&in_place, &expected_compose);

        for point in 0..left.degree() {
            prop_assert_eq!(left.apply(point), left.image()[point] as usize);
        }
        prop_assert_eq!(left.is_identity(), left == DynPermutation::identity(left.degree()));
    }

    #[test]
    fn test_dyn_permutation_between_roundtrip(
        action in (0usize..64).prop_flat_map(dyn_permutation),
    ) {
        let from: Vec<usize> = (0..action.degree()).collect();
        let to = action.act(&from).expect("generated action has the frame degree");
        let recovered = DynPermutation::between(&from, &to);

        prop_assert_eq!(recovered, Some(action));
    }

    #[test]
    fn test_permutation_cycle_round_trip(p in permutation()) {
        prop_assert_eq!(Permutation::from_cycles(p.degree(), &p.cycles()), Ok(p));
    }

    #[test]
    fn test_permutation_rank_round_trip(p in permutation()) {
        prop_assert_eq!(Permutation::unrank(p.degree(), p.rank()), p);
    }

    #[test]
    fn test_permutation_image_round_trip(image in permutation_image()) {
        let permutation = Permutation::try_from(image.as_slice()).unwrap();
        let recovered = (0..permutation.degree())
            .map(|point| permutation.apply(point))
            .collect::<Vec<_>>();
        prop_assert_eq!(permutation.degree(), image.len());
        prop_assert_eq!(recovered, image);
    }

    #[test]
    fn test_permutation_inverse_involution(p in permutation()) {
        prop_assert_eq!(p.inverse().inverse(), p);
    }

    #[test]
    fn test_permutation_compose_inverse_identity(p in permutation()) {
        let identity = Permutation::identity(p.degree());
        prop_assert_eq!(p.compose(p.inverse()), identity);
        prop_assert_eq!(p.inverse().compose(p), identity);
    }

    #[test]
    fn test_permutation_compose_associative((a, b, c) in permutation_triple()) {
        prop_assert_eq!(a.compose(b).compose(c), a.compose(b.compose(c)));
    }

    #[test]
    fn test_permutation_sign_homomorphism((a, b) in permutation_pair()) {
        prop_assert_eq!(a.compose(b).sign(), a.sign() * b.sign());
    }

    #[test]
    fn test_permutation_sign_inverse(p in permutation()) {
        prop_assert_eq!(p.inverse().sign(), p.sign());
    }

    #[test]
    fn test_permutation_identity_sign(degree in 2usize..=MAX_DEGREE) {
        prop_assert_eq!(Permutation::identity(degree).sign(), 1);
    }

    #[test]
    fn test_permutation_between(p in permutation()) {
        let source = (0..p.degree()).collect::<Vec<_>>();
        let target = p.act(&source);
        prop_assert_eq!(Permutation::between(&source, &target), Some(p));
        prop_assert_eq!(Permutation::between(&target, &source), Some(p.inverse()));
    }

    #[test]
    fn test_permutation_act_composition((a, b, items) in permutation_pair_with_items()) {
        prop_assert_eq!(a.compose(b).act(&items), b.act(&a.act(&items)));
    }

    #[test]
    fn test_permutation_group_generate((degree, generators, group) in permutation_group()) {
        prop_assert!(group.contains(&Permutation::identity(degree)));
        for generator in generators {
            prop_assert!(group.contains(&generator));
        }
        for &a in group.elements() {
            prop_assert!(group.contains(&a.inverse()));
            for &b in group.elements() {
                prop_assert!(group.contains(&a.compose(b)));
            }
        }
    }

    #[test]
    fn test_oriented_permutation_group_generate((degree, generators, group) in oriented_group()) {
        prop_assert!(group.contains(OrientedPermutation::identity(degree)));
        for generator in generators {
            prop_assert!(group.contains(generator));
        }
    }

    #[test]
    fn test_oriented_permutation_group_closed((_degree, _generators, group) in oriented_group()) {
        let elements = group.elements();
        prop_assert_eq!(group.order(), elements.len());
        for &a in &elements {
            prop_assert!(group.contains(a.inverse()));
            for &b in &elements {
                prop_assert!(group.contains(a.compose(b)));
            }
        }
    }

    #[test]
    fn test_coset_space_index_round_trip((key, i) in coset_index()) {
        let s = key.space();
        prop_assert_eq!(s.index(s.unindex(i).unwrap()), Some(i));
    }

    #[test]
    fn test_coset_space_enantiomer_involution((key, i) in coset_index()) {
        let s = key.space();
        prop_assert_eq!(s.enantiomer(s.enantiomer(i).unwrap()), Some(i));
    }

    #[test]
    fn test_coset_space_reindex_identity((key, i) in coset_index()) {
        let s = key.space();
        prop_assert_eq!(s.reindex(i, Permutation::identity(s.degree())), Some(i));
    }

    #[test]
    fn test_coset_space_observable_coset((key, index, generator_index) in coset_indices()) {
        let s = key.space();
        let generator = s.unindex(generator_index).unwrap();
        let expected = s.orbit_representatives(&[generator]).unwrap()[index as usize];
        prop_assert_eq!(s.observable_coset(index, &[generator]), Some(expected));
    }

    #[test]
    fn test_coset_space_observable_coset_index(key in geometry_class_key()) {
        let s = key.space();
        prop_assert_eq!(s.observable_coset(s.count() as u32, &[]), None);
    }

    #[test]
    fn test_coset_space_observable_coset_generator((key, index) in coset_index()) {
        let s = key.space();
        let generator = Permutation::identity(s.degree() - 1);
        prop_assert_eq!(s.observable_coset(index, &[generator]), None);
    }

    #[test]
    fn test_coset_space_orbit_representatives_identity(key in geometry_class_key()) {
        let s = key.space();
        let expected = (0..s.count() as u32).collect::<Vec<u32>>();
        prop_assert_eq!(s.orbit_representatives(&[]), Some(expected.clone()));
        prop_assert_eq!(
            s.orbit_representatives(&[Permutation::identity(s.degree())]),
            Some(expected),
        );
    }

    #[test]
    fn test_coset_space_orbit_representatives((key, generators) in coset_generators()) {
        let space = key.space();
        // Definition-level reference: BFS closure over the generators' right
        // action on coset indices, independent of orbit_representatives' implementation.
        let mut expected = Vec::with_capacity(space.count());
        for start in 0..space.count() as u32 {
            let mut reached = vec![start];
            let mut frontier = vec![start];
            while let Some(index) = frontier.pop() {
                for &generator in &generators {
                    let moved = space.reindex(index, generator).unwrap();
                    if !reached.contains(&moved) {
                        reached.push(moved);
                        frontier.push(moved);
                    }
                }
            }
            expected.push(*reached.iter().min().unwrap());
        }
        prop_assert_eq!(space.orbit_representatives(&generators), Some(expected));
    }

    #[test]
    fn test_coset_space_reindex_composition((key, g, h, index) in coset_relabelings()) {
        let space = key.space();
        prop_assert_eq!(
            space.reindex(index, g.compose(h)),
            space.reindex(index, g).and_then(|i| space.reindex(i, h)),
        );
    }

    #[test]
    fn test_class_key_space_interning(key in geometry_class_key()) {
        prop_assert!(ptr::eq(key.space(), key.space()));
    }

    #[test]
    fn test_coset_space_interning((key, index) in coset_index()) {
        let coset = Coset::new(key, index);
        prop_assert!(ptr::eq(coset.space(), key.space()));
    }
}
