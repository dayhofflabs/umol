//! Property tests for the permutation, BSGS, and coset algebra.
//!
//! Operational domains and validation methods:
//! - Bounded stereo algebra (`degree <= MAX_DEGREE`): roundtrips, group closure, and
//!   definition-level coset-action checks for `Permutation`, `PermutationGroup`,
//!   `OrientedPermutationGroup`, and `CosetSpace`.
//! - `GroupOrder`: exact `u128` arithmetic, `<= 2^53` scientific promotion, and overflow
//!   normalization checked against `u128::checked_mul` and logarithmic magnitude.
//! - `DynPermutation`: group laws, in-place mutator agreement and mismatch preservation, and
//!   checked `TryFrom` rejection over `degree ∈ 0..64`.
//! - Bounded Schreier--Sims cross-check (`degree ∈ 2..=4`): exact agreement of `SimsFilter`,
//!   `SchreierTree`, `StabilizerChain`, `DynPermutationGroup`, and traversal against
//!   enumerated `PermutationGroup`.
//! - Arbitrary-degree (`degree ∈ 0..=16`), wide-support (`degree ∈ 65..=140`, covering
//!   `Support::U128` and `Support::Wide`), and large-order (`degree ∈ 21..=36`) domains:
//!   conjugation/relabeling equivariance, Orbit--Stabilizer index laws, stabilizer composition,
//!   budget monotonicity, subgroup partial order, failure preservation, and traversal/size-hint
//!   invariants independent of `PermutationGroup`.

use std::collections::BTreeSet;
use std::ops::ControlFlow;
use std::ptr;

use proptest::prelude::*;
use umol_perm::{
    ClassKey, Coset, DynPermutation, DynPermutationGroup, GroupOrder, Orientation,
    OrientedPermutation, OrientedPermutationGroup, Permutation, PermutationError, PermutationGroup,
    PermutationGroupError, SchreierTree, SimsFilter, StabilizerChain, SubgroupGenerators,
    MAX_DEGREE,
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

/// Build a permutation of `degree` from `1..=max_cycles` disjoint cycles of length `2..=5`
/// placed at arbitrary indices in `0..degree`.
fn sparse_cycle_dyn_permutation(
    degree: usize,
    max_cycles: usize,
) -> impl Strategy<Value = DynPermutation> {
    prop::collection::vec(prop::collection::vec(0..degree, 2..=5), 0..=max_cycles).prop_map(
        move |raw_cycles| {
            let mut image: Vec<u32> = (0..degree as u32).collect();
            let mut used = vec![false; degree];
            for cycle in raw_cycles {
                let mut distinct = Vec::with_capacity(cycle.len());
                for pt in cycle {
                    if !used[pt] {
                        used[pt] = true;
                        distinct.push(pt);
                    }
                }
                if distinct.len() >= 2 {
                    for idx in 0..distinct.len() {
                        let from = distinct[idx];
                        let to = distinct[(idx + 1) % distinct.len()];
                        image[from] = to as u32;
                    }
                }
            }
            DynPermutation::try_from(image).expect("disjoint cycles form a permutation")
        },
    )
}

/// Arbitrary-degree `(degree, generators)` spanning trivial/singleton (`0..=1`), dense small
/// (`2..=7`), and sparse-cycle medium (`8..=16`) operational domains.
fn arbitrary_dyn_group_inputs() -> impl Strategy<Value = (usize, Vec<DynPermutation>)> {
    prop_oneof![
        1 => (0usize..=1).prop_flat_map(|degree| {
            prop::collection::vec(Just(DynPermutation::identity(degree)), 0..=2)
                .prop_map(move |gens| (degree, gens))
        }),
        4 => (2usize..=7).prop_flat_map(|degree| {
            prop::collection::vec(dyn_permutation(degree), 0..=3)
                .prop_map(move |gens| (degree, gens))
        }),
        5 => (8usize..=16).prop_flat_map(|degree| {
            prop::collection::vec(sparse_cycle_dyn_permutation(degree, 2), 0..=4)
                .prop_map(move |gens| (degree, gens))
        }),
    ]
}

/// Wide-support `(degree, generators)` covering `Support::U128` (`65..=128`) and
/// `Support::Wide` (`129..=140`) with sparse cycles placed across 64-bit word boundaries.
fn wide_dyn_group_inputs() -> impl Strategy<Value = (usize, Vec<DynPermutation>)> {
    prop_oneof![65usize..=128, 129usize..=140].prop_flat_map(|degree| {
        prop::collection::vec(sparse_cycle_dyn_permutation(degree, 2), 1..=4)
            .prop_map(move |gens| (degree, gens))
    })
}

/// Arbitrary-degree `(degree, generators)` over `degree ∈ 0..=12` whose group order is bounded
/// by `5! = 120` by restricting non-trivial action to at most 5 active positions.
fn bounded_order_dyn_group_inputs() -> impl Strategy<Value = (usize, Vec<DynPermutation>)> {
    (0usize..=12).prop_flat_map(|degree| {
        let active_cap = degree.min(5);
        (0..=active_cap).prop_flat_map(move |active_len| {
            let positions_strat = if degree == 0 {
                Just(Vec::new()).boxed()
            } else {
                prop::collection::vec(0..degree, active_len).boxed()
            };
            positions_strat.prop_flat_map(move |raw_positions| {
                let mut active = raw_positions;
                active.sort_unstable();
                active.dedup();
                let k = active.len();
                prop::collection::vec(dyn_permutation(k), 0..=3).prop_map(move |local_gens| {
                    let gens = local_gens
                        .into_iter()
                        .map(|local| {
                            let mut image: Vec<u32> = (0..degree as u32).collect();
                            for (i, &pos) in active.iter().enumerate() {
                                image[pos] = active[local.apply(i)] as u32;
                            }
                            DynPermutation::try_from(image).expect("embedded permutation is valid")
                        })
                        .collect();
                    (degree, gens)
                })
            })
        })
    })
}

fn conjugate_permutation(conj: &DynPermutation, perm: &DynPermutation) -> DynPermutation {
    conj.compose(perm)
        .and_then(|left| left.compose(&conj.inverse()))
        .expect("conjugation degrees match")
}

fn group_orders_agree(left: GroupOrder, right: GroupOrder) -> bool {
    match (left, right) {
        (GroupOrder::Exact(a), GroupOrder::Exact(b)) => a == b,
        (
            GroupOrder::Scientific {
                mantissa: m1,
                exponent: e1,
            },
            GroupOrder::Scientific {
                mantissa: m2,
                exponent: e2,
            },
        ) => {
            let log1 = m1.log10() + f64::from(e1);
            let log2 = m2.log10() + f64::from(e2);
            (log1 - log2).abs() < 1e-12
        }
        _ => false,
    }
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

        // Inverse involution and pointwise cancellation.
        let inv = left.inverse();
        prop_assert_eq!(inv.inverse(), left.clone());
        for point in 0..left.degree() {
            prop_assert_eq!(left.apply(point), left.image()[point] as usize);
            prop_assert_eq!(left.apply(inv.apply(point)), point);
            prop_assert_eq!(inv.apply(left.apply(point)), point);
        }

        // `first_moved` minimality and equivalence with `!is_identity()`.
        prop_assert_eq!(left.is_identity(), left == DynPermutation::identity(left.degree()));
        match left.first_moved() {
            None => prop_assert!(left.is_identity()),
            Some(first) => {
                prop_assert!(!left.is_identity());
                prop_assert_ne!(left.apply(first), first);
                for prior in 0..first {
                    prop_assert_eq!(left.apply(prior), prior);
                }
            }
        }

        // `set_identity` across shrinking and growing degrees.
        let mut resized = left.clone();
        let smaller = left.degree() / 2;
        resized.set_identity(smaller);
        prop_assert_eq!(&resized, &DynPermutation::identity(smaller));
        let larger = left.degree() + 5;
        resized.set_identity(larger);
        prop_assert_eq!(&resized, &DynPermutation::identity(larger));

        // Degree-mismatch failure leaves destination buffers untouched.
        let mismatched = DynPermutation::identity(left.degree() + 1);
        let original_into = into_buf.clone();
        prop_assert_eq!(left.compose_into(&mismatched, &mut into_buf), None);
        prop_assert_eq!(&into_buf, &original_into);
        let original_left = in_place.clone();
        prop_assert_eq!(in_place.compose_left_with(&mismatched), None);
        prop_assert_eq!(&in_place, &original_left);
    }

    #[test]
    fn test_dyn_permutation_try_from_error_boundaries(
        (degree, position, extra_offset) in (1usize..=32)
            .prop_flat_map(|degree| (Just(degree), 0..degree, 0usize..16)),
        (dup_degree, first_pos, delta) in (2usize..=32).prop_flat_map(|degree| {
            (Just(degree), 0..degree, 1..degree)
        }),
    ) {
        // Out-of-range value at `position`.
        let mut oob_image: Vec<u32> = (0..degree as u32).collect();
        let bad_val = degree + extra_offset;
        oob_image[position] = bad_val as u32;
        let expected_oob = Err(PermutationError::ImageValueOutOfRange {
            position,
            value: bad_val,
            degree,
        });
        prop_assert_eq!(DynPermutation::try_from(oob_image.as_slice()), expected_oob.clone());
        prop_assert_eq!(DynPermutation::try_from(oob_image), expected_oob);

        // Duplicate value at two distinct positions.
        let second_pos = (first_pos + delta) % dup_degree;
        let mut dup_image: Vec<u32> = (0..dup_degree as u32).collect();
        let dup_val = dup_image[first_pos];
        dup_image[second_pos] = dup_val;
        let expected_dup = Err(PermutationError::DuplicateImageValue {
            value: dup_val as usize,
        });
        prop_assert_eq!(DynPermutation::try_from(dup_image.as_slice()), expected_dup.clone());
        prop_assert_eq!(DynPermutation::try_from(dup_image), expected_dup);
    }

    #[test]
    fn test_group_order_exact_and_scientific(
        exact_u128 in any::<u128>(),
        exact_f64_int in 0u64..=(1u64 << 53),
    ) {
        prop_assert_eq!(GroupOrder::Exact(exact_u128).exact_value(), Some(exact_u128));
        prop_assert_eq!(
            GroupOrder::from_scientific(exact_f64_int as f64, 0),
            GroupOrder::Exact(u128::from(exact_f64_int)),
        );
    }

    #[test]
    fn test_group_order_multiply_laws(
        (a, b, c) in prop_oneof![
            // Exact products (including triples fitting in `u128`).
            1 => (any::<u32>(), any::<u32>(), any::<u32>())
                .prop_map(|(x, y, z)| (u128::from(x), u128::from(y), u128::from(z))),
            1 => (any::<u64>(), any::<u64>(), 0u128..=1_000_000)
                .prop_map(|(x, y, z)| (u128::from(x), u128::from(y), z)),
            // Overflowing products transitioning to normalized `Scientific`.
            2 => (any::<u128>(), any::<u128>(), 0u128..=1_000_000),
        ],
        mantissa in 1.0f64..10.0,
        exponent in 0i32..=500,
    ) {
        let exact_a = GroupOrder::Exact(a);
        prop_assert_eq!(exact_a.multiply(1), exact_a);
        prop_assert_eq!(exact_a.multiply(0), GroupOrder::Exact(0));

        let sci = GroupOrder::Scientific { mantissa, exponent };
        prop_assert_eq!(sci.multiply(1), sci);
        prop_assert_eq!(sci.multiply(0), GroupOrder::Exact(0));

        let product = exact_a.multiply(b);
        match a.checked_mul(b) {
            Some(exact) => {
                prop_assert_eq!(product, GroupOrder::Exact(exact));
                prop_assert_eq!(GroupOrder::Exact(b).multiply(a), product);
                if let Some(triple) = exact.checked_mul(c) {
                    prop_assert_eq!(product.multiply(c), GroupOrder::Exact(triple));
                    prop_assert_eq!(
                        exact_a.multiply(b.checked_mul(c).unwrap()),
                        GroupOrder::Exact(triple),
                    );
                }
            }
            None => match product {
                GroupOrder::Scientific {
                    mantissa: prod_m,
                    exponent: prod_e,
                } => {
                    prop_assert!(prod_m.is_finite());
                    prop_assert!((1.0..10.0).contains(&prod_m));
                    let expected_log10 = (a as f64).log10() + (b as f64).log10();
                    let actual_log10 = prod_m.log10() + f64::from(prod_e);
                    prop_assert!((actual_log10 - expected_log10).abs() < 1e-12);
                    prop_assert!(group_orders_agree(product, GroupOrder::Exact(b).multiply(a)));
                }
                GroupOrder::Exact(_) => {
                    prop_assert!(false, "u128 overflow must produce GroupOrder::Scientific");
                }
            },
        }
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
        let probe = DynPermutation::try_from((0..degree as u32).rev().collect::<Vec<_>>())
            .expect("reversed slice is a permutation");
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

                prop_assert_eq!(
                    tree.compose_coset_representative_into(&probe, point, &mut buf, &mut scratch),
                    Some(()),
                );
                prop_assert_eq!(Some(buf.clone()), probe.compose(&rep));
            } else {
                prop_assert_eq!(tree.coset_representative(point), None);
                let sentinel = buf.clone();
                prop_assert_eq!(tree.coset_representative_into(point, &mut buf, &mut scratch), None);
                prop_assert_eq!(&buf, &sentinel);
                prop_assert_eq!(
                    tree.compose_coset_representative_into(&probe, point, &mut buf, &mut scratch),
                    None,
                );
                prop_assert_eq!(&buf, &sentinel);
            }
        }

        // Degree-mismatch failure leaves `buf` and `sift` input unchanged.
        let wrong_deg = DynPermutation::identity(degree + 1);
        let sentinel = buf.clone();
        prop_assert_eq!(
            tree.compose_coset_representative_into(&wrong_deg, base, &mut buf, &mut scratch),
            None,
        );
        prop_assert_eq!(&buf, &sentinel);
        let mut wrong_sift = wrong_deg.clone();
        prop_assert_eq!(tree.sift(&mut wrong_sift), None);
        prop_assert_eq!(&wrong_sift, &wrong_deg);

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

    #[test]
    fn test_sims_filter_arbitrary_and_wide_laws(
        (degree, generators) in prop_oneof![
            3 => arbitrary_dyn_group_inputs(),
            1 => wide_dyn_group_inputs(),
        ],
        (other_degree, other_gens) in arbitrary_dyn_group_inputs(),
    ) {
        let mut filter = SimsFilter::new(degree);
        for gen in &generators {
            filter.insert(gen.clone());
            filter.insert(gen.clone());
        }
        filter.insert(DynPermutation::identity(degree));

        let max_len = degree * degree.saturating_sub(1) / 2;
        prop_assert!(filter.generators().len() <= max_len);
        prop_assert!(filter.generators().iter().all(|g| !g.is_identity()));
        prop_assert_eq!(filter.is_empty(), filter.generators().is_empty());

        // Mismatched-degree `try_insert` returns `None` and leaves stored generators unchanged.
        let before = filter.generators().to_vec();
        prop_assert_eq!(filter.try_insert(DynPermutation::identity(degree + 1)), None);
        prop_assert_eq!(filter.generators(), before.as_slice());

        // Subgroup preservation at arbitrary and wide degrees.
        let original_group = DynPermutationGroup::generate(degree, &generators);
        let filtered_group = DynPermutationGroup::generate(degree, filter.generators());
        prop_assert_eq!(filtered_group, original_group);

        // `reset` across changing degrees (shrinking and growing) matches a fresh filter.
        filter.reset(other_degree);
        prop_assert_eq!(filter.degree(), other_degree);
        prop_assert!(filter.is_empty());
        let mut fresh = SimsFilter::new(other_degree);
        for gen in &other_gens {
            prop_assert_eq!(filter.insert(gen.clone()), fresh.insert(gen.clone()));
        }
        prop_assert_eq!(filter.generators(), fresh.generators());
    }

    #[test]
    fn test_schreier_tree_arbitrary_and_wide_laws(
        ((degree, generators), base_seed) in (
            prop_oneof![
                3 => arbitrary_dyn_group_inputs(),
                1 => wide_dyn_group_inputs(),
            ],
            any::<usize>(),
        ),
    ) {
        if degree == 0 {
            prop_assert_eq!(
                SchreierTree::try_build(0, 0, &generators).unwrap_err(),
                PermutationGroupError::PointOutOfRange { point: 0, degree: 0 },
            );
            return Ok(());
        }
        let base = base_seed % degree;
        let tree = SchreierTree::build(degree, base, &generators);
        let group = DynPermutationGroup::generate(degree, &generators);

        // Orbit invariants: `orbit[0] == base`, tail strictly increasing, equals `group.orbit_of(base)`.
        prop_assert_eq!(tree.orbit()[0] as usize, base);
        prop_assert!(tree.orbit()[1..].windows(2).all(|w| w[0] < w[1]));
        let mut sorted_orbit: Vec<usize> = tree.orbit().iter().map(|&v| v as usize).collect();
        sorted_orbit.sort_unstable();
        prop_assert_eq!(&sorted_orbit, &group.orbit_of(base));

        // Generator-order invariance of the orbit.
        let mut reversed = generators.clone();
        reversed.reverse();
        reversed.push(DynPermutation::identity(degree));
        let rev_tree = SchreierTree::build(degree, base, &reversed);
        prop_assert_eq!(tree.orbit(), rev_tree.orbit());

        // Representative, composition, and sifting checks.
        let mut out = DynPermutation::identity(degree);
        let mut scratch = DynPermutation::identity(degree);
        let probe = generators
            .first()
            .cloned()
            .unwrap_or_else(|| DynPermutation::identity(degree));
        for &target_u32 in tree.orbit() {
            let target = target_u32 as usize;
            let rep = tree.coset_representative(target).expect("in orbit");
            prop_assert_eq!(rep.apply(base), target);
            prop_assert!(group.contains(&rep));
            prop_assert_eq!(
                tree.compose_coset_representative_into(&probe, target, &mut out, &mut scratch),
                Some(()),
            );
            prop_assert_eq!(Some(out.clone()), probe.compose(&rep));
        }

        // Exact stabilizer generation (exercising `Support::U64`, `U128`, and `Wide`).
        let stab_gens = tree.stabilizer_generators();
        let mut filter = SimsFilter::new(degree);
        tree.stabilizer_generators_into(&mut filter);
        prop_assert_eq!(stab_gens.as_slice(), filter.generators());
        for gen in &stab_gens {
            prop_assert_eq!(gen.apply(base), base);
            prop_assert!(group.contains(gen));
        }
        let stab_from_tree = DynPermutationGroup::generate(degree, &stab_gens);
        let stab_from_group = group.stabilize(&[base]).expect("base in range");
        prop_assert_eq!(stab_from_tree, stab_from_group);
    }

    #[test]
    fn test_stabilizer_chain_arbitrary_degree_and_budget_laws(
        (degree, generators, base, colors) in arbitrary_dyn_group_inputs().prop_flat_map(
            |(degree, generators)| {
                let base_strat = if degree == 0 {
                    Just(Vec::new()).boxed()
                } else {
                    prop::collection::vec(0..degree, 0..=degree.min(6)).boxed()
                };
                let colors_strat = prop::collection::vec(0u8..3, degree);
                (Just(degree), Just(generators), base_strat, colors_strat)
            },
        ),
    ) {
        let group = DynPermutationGroup::generate(degree, &generators);
        let chain = StabilizerChain::build(degree, &generators, &base);

        // Residual stabilizer equals `group.stabilize(&base)` and Orbit--Stabilizer index law holds.
        let expected_stab = group.stabilize(&base).expect("base points in range");
        let residual_group = DynPermutationGroup::generate(degree, chain.residual_generators());
        prop_assert_eq!(&residual_group, &expected_stab);
        prop_assert_eq!(chain.is_complete(), expected_stab.is_trivial());

        let mut indexed_order = residual_group.order();
        for (depth, level) in chain.levels().iter().enumerate() {
            prop_assert_eq!(chain.level(depth).is_some(), level.is_some());
            if let Some(tree) = level {
                indexed_order = indexed_order.multiply(tree.orbit().len() as u128);
            }
        }
        prop_assert!(chain.level(base.len()).is_none());
        prop_assert!(group_orders_agree(indexed_order, group.order()));

        // Subgroup predicate preserving colors on `base` (disjoint sentinel `u8::MAX` outside).
        let mut effective_colors = vec![u8::MAX; degree];
        for &b in &base {
            effective_colors[b] = colors[b];
        }
        let pred = |depth: usize, perm: &DynPermutation| {
            let b = base[depth];
            effective_colors[perm.apply(b)] == effective_colors[b]
        };

        let exact_res = chain.subgroup_generators(None, pred);
        prop_assert!(exact_res.is_exact());
        let exact_gens = exact_res.generators().to_vec();
        prop_assert_eq!(exact_res.clone().into_generators(), exact_gens.clone());
        prop_assert_eq!(exact_res.exact(), Some(exact_gens.clone()));

        let h_exact = DynPermutationGroup::generate(degree, &exact_gens);
        prop_assert!(h_exact.is_subgroup_of(&group));
        prop_assert!(expected_stab.is_subgroup_of(&h_exact));
        for gen in &exact_gens {
            for depth in 0..base.len() {
                prop_assert!(pred(depth, gen));
            }
        }

        // Basis invariance of `subgroup_generators(None, pred)`.
        let mut reversed_gens = generators;
        reversed_gens.reverse();
        let rev_chain = StabilizerChain::build(degree, &reversed_gens, &base);
        let rev_exact = rev_chain.subgroup_generators(None, pred);
        prop_assert!(rev_exact.is_exact());
        prop_assert_eq!(
            &DynPermutationGroup::generate(degree, rev_exact.generators()),
            &h_exact,
        );

        // Budget monotonicity: once `Exact` at `b1`, every `b2 >= b1` is `Exact` generating `h_exact`;
        // every `StabilizerOnly` generates `expected_stab` with `exact() == None`.
        let mut seen_exact = false;
        for budget in [0usize, 1, 2, 4, 16, 64] {
            let res = chain.subgroup_generators(Some(budget), pred);
            if seen_exact {
                prop_assert!(res.is_exact());
            }
            if res.is_exact() {
                seen_exact = true;
                let gens = res.generators().to_vec();
                prop_assert_eq!(res.clone().exact(), Some(gens.clone()));
                prop_assert_eq!(&DynPermutationGroup::generate(degree, &gens), &h_exact);
            } else {
                prop_assert_eq!(res.clone().exact(), None);
                prop_assert_eq!(
                    &DynPermutationGroup::generate(degree, res.generators()),
                    &expected_stab,
                );
            }
        }
    }

    #[test]
    fn test_stabilizer_chain_try_build_error_boundaries(
        degree in 0usize..=16,
        bad_offset in 0usize..8,
    ) {
        let oob_point = degree + bad_offset;
        prop_assert_eq!(
            StabilizerChain::try_build(degree, &[], &[oob_point]).unwrap_err(),
            PermutationGroupError::PointOutOfRange {
                point: oob_point,
                degree,
            },
        );
        let mismatched = DynPermutation::identity(degree + 1);
        prop_assert_eq!(
            StabilizerChain::try_build(degree, &[mismatched], &[]).unwrap_err(),
            PermutationGroupError::DegreeMismatch {
                generator_index: 0,
                expected: degree,
                actual: degree + 1,
            },
        );
    }

    #[test]
    fn test_dyn_permutation_group_algebraic_and_conjugation_laws(
        (degree, generators, conjugator, fixed_a, fixed_b) in arbitrary_dyn_group_inputs()
            .prop_flat_map(|(degree, generators)| {
                let fixed_strat = if degree == 0 {
                    (Just(Vec::new()), Just(Vec::new())).boxed()
                } else {
                    (
                        prop::collection::vec(0..degree, 0..=3),
                        prop::collection::vec(0..degree, 0..=3),
                    )
                        .boxed()
                };
                (
                    Just(degree),
                    Just(generators),
                    dyn_permutation(degree),
                    fixed_strat,
                )
                    .prop_map(|(d, g, c, (a, b))| (d, g, c, a, b))
            }),
    ) {
        let group = DynPermutationGroup::generate(degree, &generators);

        // Group axioms and generating-set invariance.
        prop_assert!(group.contains(&DynPermutation::identity(degree)));
        prop_assert!(group.is_subgroup_of(&group));
        for gen in &generators {
            prop_assert!(group.contains(gen));
            prop_assert!(group.contains(&gen.inverse()));
        }
        let mut derived = generators.clone();
        derived.reverse();
        for pair in generators.windows(2) {
            derived.push(pair[0].compose(&pair[1]).expect("same degree"));
        }
        derived.push(DynPermutation::identity(degree));
        let regenerated = DynPermutationGroup::generate(degree, &derived);
        prop_assert_eq!(&group, &regenerated);
        prop_assert_eq!(group.order(), regenerated.order());
        prop_assert_eq!(group.orbits(), regenerated.orbits());
        prop_assert_eq!(group.orbit_representatives(), regenerated.orbit_representatives());

        // Conjugation / relabeling equivariance: `σ G σ^{-1}`.
        let conj_gens: Vec<DynPermutation> = generators
            .iter()
            .map(|g| conjugate_permutation(&conjugator, g))
            .collect();
        let conj_group = DynPermutationGroup::generate(degree, &conj_gens);
        prop_assert_eq!(conj_group.order(), group.order());
        prop_assert_eq!(conj_group.orbit_count(), group.orbit_count());
        for gen in &generators {
            let conj_gen = conjugate_permutation(&conjugator, gen);
            prop_assert!(conj_group.contains(&conj_gen));
        }
        let probe = conjugate_permutation(&conjugator, &conjugator);
        prop_assert_eq!(
            group.contains(&probe),
            conj_group.contains(&conjugate_permutation(&conjugator, &probe)),
        );
        for point in 0..degree {
            let mut mapped_orbit: Vec<usize> = group
                .orbit_of(point)
                .into_iter()
                .map(|p| conjugator.apply(p))
                .collect();
            mapped_orbit.sort_unstable();
            prop_assert_eq!(conj_group.orbit_of(conjugator.apply(point)), mapped_orbit);
        }

        // Orbit--Stabilizer theorem on every point.
        for point in 0..degree {
            let stab = group.stabilize(&[point]).expect("point in range");
            let orbit_len = group.orbit_of(point).len() as u128;
            prop_assert!(group_orders_agree(stab.order().multiply(orbit_len), group.order()));
            prop_assert!(stab.is_subgroup_of(&group));
        }

        // Stabilizer composition, order/duplicate invariance, and OOB boundary.
        prop_assert_eq!(group.stabilize(&[]), Some(group.clone()));
        prop_assert_eq!(group.stabilize(&[degree]), None);
        let stab_a = group.stabilize(&fixed_a).expect("fixed_a in range");
        let stab_seq = stab_a.stabilize(&fixed_b).expect("fixed_b in range");
        let mut combined = fixed_a.clone();
        combined.extend_from_slice(&fixed_b);
        let stab_joint = group.stabilize(&combined).expect("combined in range");
        prop_assert_eq!(&stab_seq, &stab_joint);
        combined.reverse();
        combined.extend_from_slice(&fixed_a);
        prop_assert_eq!(group.stabilize(&combined), Some(stab_joint.clone()));
        // Subgroup transitivity: `Stab(a, b) <= Stab(a) <= G`.
        prop_assert!(stab_joint.is_subgroup_of(&stab_a));
        prop_assert!(stab_a.is_subgroup_of(&group));
        prop_assert!(stab_joint.is_subgroup_of(&group));
    }

    #[test]
    fn test_dyn_permutation_group_wide_support_laws(
        ((degree, generators), point_seed) in (wide_dyn_group_inputs(), any::<usize>()),
    ) {
        let group = DynPermutationGroup::generate(degree, &generators);
        let point = point_seed % degree;
        let stab = group.stabilize(&[point]).expect("point in range");
        let orbit_len = group.orbit_of(point).len() as u128;
        prop_assert!(group_orders_agree(stab.order().multiply(orbit_len), group.order()));
        prop_assert!(stab.is_subgroup_of(&group));
        for gen in stab.generators() {
            prop_assert_eq!(gen.apply(point), point);
            prop_assert!(group.contains(gen));
        }
        // Reverse generator order must yield an equal BSGS group.
        let mut reversed = generators;
        reversed.reverse();
        prop_assert_eq!(DynPermutationGroup::generate(degree, &reversed), group);
    }

    #[test]
    fn test_dyn_permutation_group_traversal_arbitrary_and_large_order(
        (degree, generators) in bounded_order_dyn_group_inputs(),
        (large_degree, conjugator) in (21usize..=36)
            .prop_flat_map(|degree| (Just(degree), dyn_permutation(degree))),
    ) {
        let group = DynPermutationGroup::generate(degree, &generators);
        let exact_order = group
            .order()
            .exact_value()
            .expect("bounded-order group fits in u128") as usize;

        let mut iter = group.iter_elements();
        let mut iterated = Vec::with_capacity(exact_order);
        for rem in (1..=exact_order).rev() {
            prop_assert_eq!(iter.size_hint(), (rem, Some(rem)));
            let elem = iter.next().expect("remaining element");
            prop_assert!(group.contains(&elem));
            iterated.push(elem);
        }
        prop_assert_eq!(iter.size_hint(), (0, Some(0)));
        prop_assert_eq!(iter.next(), None);
        prop_assert_eq!(iter.next(), None);
        prop_assert_eq!(&iterated[0], &DynPermutation::identity(degree));
        let unique: BTreeSet<&DynPermutation> = iterated.iter().collect();
        prop_assert_eq!(unique.len(), exact_order);

        let mut visited = Vec::with_capacity(exact_order);
        let _: ControlFlow<()> = group.visit_elements(|elem| {
            visited.push(elem.clone());
            ControlFlow::Continue(())
        });
        prop_assert_eq!(visited, iterated);

        // Conjugated `S_n` (`n ∈ 21..=36`) exceeds `usize::MAX` (`Exact` for `21..=34`,
        // `Scientific` for `35..=36`): `size_hint` reports `(usize::MAX, None)` and prefix matches.
        let mut swap: Vec<u32> = (0..large_degree as u32).collect();
        swap.swap(0, 1);
        let cycle: Vec<u32> = (0..large_degree as u32)
            .map(|i| (i + 1) % large_degree as u32)
            .collect();
        let large_gens = [
            conjugate_permutation(&conjugator, &DynPermutation::from_image(&swap)),
            conjugate_permutation(&conjugator, &DynPermutation::from_image(&cycle)),
        ];
        let large_group = DynPermutationGroup::generate(large_degree, &large_gens);
        let mut large_iter = large_group.iter_elements();
        prop_assert_eq!(large_iter.size_hint(), (usize::MAX, None));
        let prefix: Vec<DynPermutation> = (&mut large_iter).take(8).collect();
        prop_assert_eq!(prefix.len(), 8);
        prop_assert_eq!(large_iter.size_hint(), (usize::MAX, None));
        prop_assert_eq!(&prefix[0], &DynPermutation::identity(large_degree));
        let unique_prefix: BTreeSet<&DynPermutation> = prefix.iter().collect();
        prop_assert_eq!(unique_prefix.len(), 8);
        prop_assert!(prefix.iter().all(|elem| large_group.contains(elem)));

        let mut visited_prefix = Vec::with_capacity(8);
        let stopped = large_group.visit_elements(|elem| {
            visited_prefix.push(elem.clone());
            if visited_prefix.len() == 8 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        });
        prop_assert_eq!(stopped, ControlFlow::Break(()));
        prop_assert_eq!(visited_prefix, prefix);
    }
}
