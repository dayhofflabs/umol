//! Property tests for the permutation / coset algebra: structural round-trips
//! and group / coset-space laws.

use std::collections::BTreeSet;
use std::ops::ControlFlow;
use std::ptr;

use proptest::prelude::*;
use umol_perm::{
    ClassKey, Coset, DynPermutation, DynPermutationGroup, GroupOrder, Orientation,
    OrientedPermutation, OrientedPermutationGroup, Permutation, PermutationGroup, SchreierTree,
    SimsFilter, StabilizerChain, SubgroupGenerators, MAX_DEGREE,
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

    #[test]
    fn test_sims_filter_preserves_subgroup((degree, generators, group) in permutation_group()) {
        let dyn_gens: Vec<DynPermutation> = generators
            .iter()
            .map(|p| {
                let image: Vec<u32> = (0..degree).map(|i| p.apply(i) as u32).collect();
                DynPermutation::try_from(image).expect("Permutation is a valid DynPermutation")
            })
            .collect();

        let mut filter = SimsFilter::new(degree);
        filter.insert(DynPermutation::identity(degree));
        for perm in &dyn_gens {
            filter.insert(perm.clone());
            filter.insert(perm.clone());
        }
        prop_assert!(filter.generators().iter().all(|g| !g.is_identity()));

        let filtered_small: Vec<Permutation> = filter
            .generators()
            .iter()
            .map(|g| {
                let image: Vec<usize> = g.image().iter().map(|&v| v as usize).collect();
                Permutation::from_image(&image)
            })
            .collect();
        prop_assert_eq!(PermutationGroup::generate(degree, &filtered_small), group);

        // `take_generators` resets cleanly for reuse without stale bucket indices.
        let taken = filter.take_generators();
        prop_assert!(filter.is_empty());
        for perm in &taken {
            prop_assert!(filter.insert(perm.clone()));
        }
        prop_assert_eq!(filter.generators(), taken.as_slice());
    }

    #[test]
    fn test_schreier_tree_laws(
        ((degree, generators, group), base_seed) in (permutation_group(), any::<usize>()),
    ) {
        let base = base_seed % degree;
        let dyn_gens: Vec<DynPermutation> = generators
            .iter()
            .map(|p| {
                let image: Vec<u32> = (0..degree).map(|i| p.apply(i) as u32).collect();
                DynPermutation::try_from(image).expect("Permutation is a valid DynPermutation")
            })
            .collect();
        let tree = SchreierTree::build(degree, base, &dyn_gens);

        let mut expected_orbit: Vec<u32> = group
            .elements()
            .iter()
            .map(|p| p.apply(base) as u32)
            .collect();
        expected_orbit.sort_unstable();
        expected_orbit.dedup();
        if let Some(pos) = expected_orbit.iter().position(|&v| v == base as u32) {
            expected_orbit.remove(pos);
            expected_orbit.insert(0, base as u32);
        }
        prop_assert_eq!(tree.orbit(), expected_orbit.as_slice());

        let mut buf = DynPermutation::identity(0);
        let mut scratch = DynPermutation::identity(0);
        for point in 0..degree {
            let in_orbit = expected_orbit.contains(&(point as u32));
            prop_assert_eq!(tree.contains(point), in_orbit);
            if in_orbit {
                let rep = tree
                    .coset_representative(point)
                    .expect("orbit point has a representative");
                prop_assert_eq!(rep.apply(base), point);
                let small_rep = Permutation::from_image(
                    &rep.image().iter().map(|&v| v as usize).collect::<Vec<_>>(),
                );
                prop_assert!(group.contains(&small_rep));
                prop_assert_eq!(tree.coset_representative_into(point, &mut buf, &mut scratch), Some(()));
                prop_assert_eq!(&buf, &rep);
            } else {
                prop_assert_eq!(tree.coset_representative(point), None);
            }
        }

        for &elem in group.elements() {
            let mut dyn_elem = DynPermutation::try_from(
                (0..degree).map(|i| elem.apply(i) as u32).collect::<Vec<_>>(),
            )
            .expect("group element is valid");
            prop_assert_eq!(tree.sift(&mut dyn_elem), Some(()));
            prop_assert_eq!(dyn_elem.apply(base), base);
            let small_sifted = Permutation::from_image(
                &dyn_elem.image().iter().map(|&v| v as usize).collect::<Vec<_>>(),
            );
            prop_assert!(group.contains(&small_sifted));
        }

        let stab_gens = tree.stabilizer_generators();
        let stab_small: Vec<Permutation> = stab_gens
            .iter()
            .map(|g| {
                Permutation::from_image(&g.image().iter().map(|&v| v as usize).collect::<Vec<_>>())
            })
            .collect();
        let expected_stab_elements: Vec<Permutation> = group
            .elements()
            .iter()
            .copied()
            .filter(|p| p.apply(base) == base)
            .collect();
        let stab_group = PermutationGroup::generate(degree, &stab_small);
        prop_assert_eq!(stab_group.elements(), expected_stab_elements.as_slice());
    }

    #[test]
    fn test_stabilizer_chain_and_subgroup_laws(
        (degree, generators, group, base, colors) in permutation_group().prop_flat_map(
            |(degree, generators, group)| {
                (
                    Just(degree),
                    Just(generators),
                    Just(group),
                    prop::collection::vec(0..degree, 0..=degree + 1),
                    prop::collection::vec(0u8..3, degree),
                )
            },
        ),
    ) {
        let to_dyn = |p: &Permutation| {
            DynPermutation::try_from((0..degree).map(|i| p.apply(i) as u32).collect::<Vec<_>>())
                .expect("Permutation is a valid DynPermutation")
        };
        let to_small = |p: &DynPermutation| {
            Permutation::from_image(&p.image().iter().map(|&v| v as usize).collect::<Vec<_>>())
        };

        let dyn_gens: Vec<DynPermutation> = generators.iter().map(to_dyn).collect();
        let chain = StabilizerChain::build(degree, &dyn_gens, &base);

        let residual_small: Vec<Permutation> = chain.residual_generators().iter().map(to_small).collect();
        let residual_group = PermutationGroup::generate(degree, &residual_small);
        let expected_residual: Vec<Permutation> = group
            .elements()
            .iter()
            .copied()
            .filter(|p| base.iter().all(|&b| p.apply(b) == b))
            .collect();
        prop_assert_eq!(residual_group.elements(), expected_residual.as_slice());
        prop_assert_eq!(chain.is_complete(), expected_residual.len() == 1);

        let index_product: usize = chain
            .levels()
            .iter()
            .filter_map(|level| level.as_ref().map(|tree| tree.orbit().len()))
            .product();
        prop_assert_eq!(index_product * residual_group.order(), group.order());

        // Assign colors in `0..3` on points in `base` and sentinel `u8::MAX` outside `base`.
        // Because `base` is then a union of color classes, `{g ∈ G : ∀b ∈ base, c[g(b)] == c[b]}`
        // is guaranteed to be a true subgroup of `G` containing `Stab_G(base)`.
        let mut effective_colors = vec![u8::MAX; degree];
        for &b in &base {
            effective_colors[b] = colors[b];
        }

        // Exact subgroup preserving `effective_colors[b]` for every `b` in `base`.
        let exact = chain.subgroup_generators(None, |depth, perm| {
            let b = base[depth];
            effective_colors[perm.apply(b)] == effective_colors[b]
        });
        prop_assert!(exact.is_exact());
        let exact_small: Vec<Permutation> = exact.generators().iter().map(to_small).collect();
        let exact_group = PermutationGroup::generate(degree, &exact_small);
        let expected_subgroup: Vec<Permutation> = group
            .elements()
            .iter()
            .copied()
            .filter(|p| {
                base.iter()
                    .all(|&b| effective_colors[p.apply(b)] == effective_colors[b])
            })
            .collect();
        prop_assert_eq!(exact_group.elements(), expected_subgroup.as_slice());

        // Reversed generating order produces the exact same subgroup (and exact same
        // StabilizerOnly fallback under a tight budget).
        let mut reversed_gens = dyn_gens;
        reversed_gens.reverse();
        let rev_chain = StabilizerChain::build(degree, &reversed_gens, &base);
        for budget in [None, Some(0), Some(2)] {
            let left = chain.subgroup_generators(budget, |depth, perm| {
                let b = base[depth];
                effective_colors[perm.apply(b)] == effective_colors[b]
            });
            let right = rev_chain.subgroup_generators(budget, |depth, perm| {
                let b = base[depth];
                effective_colors[perm.apply(b)] == effective_colors[b]
            });
            prop_assert_eq!(left.is_exact(), right.is_exact());
            let left_group = PermutationGroup::generate(
                degree,
                &left.generators().iter().map(to_small).collect::<Vec<_>>(),
            );
            let right_group = PermutationGroup::generate(
                degree,
                &right.generators().iter().map(to_small).collect::<Vec<_>>(),
            );
            prop_assert_eq!(&left_group, &right_group);
            if matches!(left, SubgroupGenerators::StabilizerOnly(_)) {
                prop_assert_eq!(left_group.elements(), expected_residual.as_slice());
            } else {
                prop_assert_eq!(left_group.elements(), expected_subgroup.as_slice());
            }
        }
    }

    #[test]
    fn test_dyn_permutation_group_agrees_with_enumerated(
        (degree, generators, group, fixed) in permutation_group().prop_flat_map(
            |(degree, generators, group)| {
                (
                    Just(degree),
                    Just(generators),
                    Just(group),
                    prop::collection::vec(0..degree, 0..=degree + 1),
                )
            },
        ),
    ) {
        let to_dyn = |p: &Permutation| {
            DynPermutation::try_from((0..degree).map(|i| p.apply(i) as u32).collect::<Vec<_>>())
                .expect("Permutation is a valid DynPermutation")
        };

        let dyn_gens: Vec<DynPermutation> = generators.iter().map(to_dyn).collect();
        let dyn_group = DynPermutationGroup::generate(degree, &dyn_gens);

        prop_assert_eq!(dyn_group.degree(), degree);
        prop_assert_eq!(dyn_group.is_trivial(), group.order() == 1);
        prop_assert_eq!(dyn_group.order(), GroupOrder::Exact(group.order() as u128));

        // Membership must agree with enumerated `PermutationGroup` on EVERY element of S_degree.
        let full_order = factorial(degree);
        for rank in 0..full_order {
            let perm = Permutation::unrank(degree, rank);
            prop_assert_eq!(dyn_group.contains(&to_dyn(&perm)), group.contains(&perm));
        }

        // Orbit queries must match definition-level orbits from `group.elements()`.
        for point in 0..degree {
            let mut expected_orbit: Vec<usize> =
                group.elements().iter().map(|p| p.apply(point)).collect();
            expected_orbit.sort_unstable();
            expected_orbit.dedup();
            prop_assert_eq!(dyn_group.orbit_of(point), expected_orbit.clone());
            prop_assert_eq!(dyn_group.orbit_representative(point), expected_orbit[0]);
            prop_assert_eq!(dyn_group.is_orbit_representative(point), expected_orbit[0] == point);
            for other in 0..degree {
                prop_assert_eq!(
                    dyn_group.same_orbit(point, other),
                    expected_orbit.contains(&other),
                );
            }
        }
        let flattened: Vec<usize> = dyn_group.orbits().into_iter().flatten().collect();
        let mut sorted_flat = flattened;
        sorted_flat.sort_unstable();
        prop_assert_eq!(sorted_flat, (0..degree).collect::<Vec<_>>());
        prop_assert_eq!(dyn_group.orbits().len(), dyn_group.orbit_count());

        // Equality is independent of generator order / duplication.
        let mut scrambled = dyn_gens;
        scrambled.reverse();
        scrambled.push(DynPermutation::identity(degree));
        let other = DynPermutationGroup::generate(degree, &scrambled);
        prop_assert_eq!(&dyn_group, &other);

        // Pointwise stabilizer matches definition-level filtering of `group.elements()`.
        let stabilized = dyn_group.stabilize(&fixed).expect("fixed points are in range");
        let expected_stab: Vec<Permutation> = group
            .elements()
            .iter()
            .copied()
            .filter(|p| fixed.iter().all(|&f| p.apply(f) == f))
            .collect();
        prop_assert_eq!(
            stabilized.order(),
            GroupOrder::Exact(expected_stab.len() as u128),
        );
        prop_assert!(stabilized.is_subgroup_of(&dyn_group));
        for rank in 0..full_order {
            let perm = Permutation::unrank(degree, rank);
            prop_assert_eq!(
                stabilized.contains(&to_dyn(&perm)),
                expected_stab.contains(&perm),
            );
        }
    }

    #[test]
    fn test_dyn_permutation_group_traversal_agrees_with_enumerated(
        (degree, generators, group, stop_index) in permutation_group().prop_flat_map(
            |(degree, generators, group)| {
                let order = group.order();
                (
                    Just(degree),
                    Just(generators),
                    Just(group),
                    0..order,
                )
            },
        ),
    ) {
        let to_dyn = |p: &Permutation| {
            DynPermutation::try_from((0..degree).map(|i| p.apply(i) as u32).collect::<Vec<_>>())
                .expect("Permutation is a valid DynPermutation")
        };
        let to_small = |p: &DynPermutation| {
            Permutation::from_image(&p.image().iter().map(|&v| v as usize).collect::<Vec<_>>())
        };

        let dyn_gens: Vec<DynPermutation> = generators.iter().map(to_dyn).collect();
        let dyn_group = DynPermutationGroup::generate(degree, &dyn_gens);
        let expected_order = group.order();

        let mut iter = dyn_group.iter_elements();
        let mut iterated = Vec::with_capacity(expected_order);
        for remaining in (1..=expected_order).rev() {
            prop_assert_eq!(iter.size_hint(), (remaining, Some(remaining)));
            let elem = iter.next().expect("iterator has remaining element");
            iterated.push(elem);
        }
        prop_assert_eq!(iter.size_hint(), (0, Some(0)));
        prop_assert_eq!(iter.next(), None);
        prop_assert_eq!(iter.next(), None);

        // Zero duplicates and exact element-set agreement with enumerated `PermutationGroup`.
        let unique: BTreeSet<&DynPermutation> = iterated.iter().collect();
        prop_assert_eq!(unique.len(), expected_order);
        let mut small_iterated: Vec<Permutation> = iterated.iter().map(to_small).collect();
        small_iterated.sort_unstable();
        prop_assert_eq!(small_iterated, group.elements());

        // Exact sequence parity between `iter_elements` and `visit_elements`.
        let mut visited = Vec::with_capacity(expected_order);
        let outcome: ControlFlow<()> = dyn_group.visit_elements(|elem| {
            visited.push(elem.clone());
            ControlFlow::Continue(())
        });
        prop_assert_eq!(outcome, ControlFlow::Continue(()));
        prop_assert_eq!(&visited, &iterated);

        // Early `ControlFlow::Break` stops at the exact requested index and value.
        let mut count = 0usize;
        let stopped = dyn_group.visit_elements(|elem| {
            let current = count;
            count += 1;
            if current == stop_index {
                ControlFlow::Break(elem.clone())
            } else {
                ControlFlow::Continue(())
            }
        });
        prop_assert_eq!(count, stop_index + 1);
        prop_assert_eq!(stopped, ControlFlow::Break(iterated[stop_index].clone()));
    }
}
