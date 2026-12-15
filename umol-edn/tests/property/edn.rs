//! Equality, ordering, hashing and lookup for EDN values.
//! Compare nested collections and user tags structurally. Check equivalent
//! keys by changing insertion order, sequence type, decimal scale, UUID
//! case or timestamp offset while preserving the represented value.

use std::cmp::Ordering;
use std::hash::{DefaultHasher, Hash, Hasher};

use proptest::prelude::*;
use proptest::test_runner::TestCaseResult;
#[cfg(any(feature = "uuid", feature = "jiff"))]
use umol_edn::read_string;
#[cfg(feature = "bignum")]
use umol_edn::serde::EdnBigDecimal;
#[cfg(feature = "uuid")]
use umol_edn::uuid_to_edn;
use umol_edn::{Edn, EdnKeyRef, EdnMap, EdnSeq, EdnSet};
#[cfg(feature = "uuid")]
use uuid::Uuid;

#[cfg(feature = "bignum")]
use super::strategy::decimal_strategy;
use super::strategy::edn_strategy;

fn hash_of(v: &impl Hash) -> u64 {
    let mut h = DefaultHasher::new();
    v.hash(&mut h);
    h.finish()
}

fn assert_equivalent_keys(key: Edn<'_>, query: &Edn<'_>) -> TestCaseResult {
    prop_assert_eq!(&key, query);
    prop_assert_eq!(key.cmp(query), Ordering::Equal);
    let hash = hash_of(&key);
    prop_assert_eq!(hash_of(query), hash);
    prop_assert_eq!(hash_of(&EdnKeyRef::from(query)), hash);

    let map = EdnMap::from_iter([(key.clone(), Edn::Int(7))]);
    prop_assert_eq!(map.get(query), Some(&Edn::Int(7)));
    prop_assert_eq!(map.get_ref(EdnKeyRef::from(query)), Some(&Edn::Int(7)));
    let set = EdnSet::from_iter([key]);
    prop_assert!(set.contains(query));
    prop_assert!(set.contains_ref(EdnKeyRef::from(query)));
    Ok(())
}

// Delegate scalars, built-in tags and cross-kind comparisons to Edn.
fn recursive_cmp(left: &Edn<'_>, right: &Edn<'_>) -> Ordering {
    match (left, right) {
        (Edn::List(a) | Edn::Vector(a), Edn::List(b) | Edn::Vector(b)) => {
            sequence_cmp(a.iter(), b.iter())
        }
        (Edn::Map(a), Edn::Map(b)) => {
            let mut a: Vec<_> = a.iter().collect();
            let mut b: Vec<_> = b.iter().collect();
            let compare = |a: &(&Edn<'_>, &Edn<'_>), b: &(&Edn<'_>, &Edn<'_>)| {
                recursive_cmp(a.0, b.0).then_with(|| recursive_cmp(a.1, b.1))
            };
            a.sort_by(compare);
            b.sort_by(compare);
            sequence_cmp(
                a.into_iter().flat_map(|(key, value)| [key, value]),
                b.into_iter().flat_map(|(key, value)| [key, value]),
            )
        }
        (Edn::Set(a), Edn::Set(b)) => {
            let mut a: Vec<_> = a.iter().collect();
            let mut b: Vec<_> = b.iter().collect();
            a.sort_by(|a, b| recursive_cmp(a, b));
            b.sort_by(|a, b| recursive_cmp(a, b));
            sequence_cmp(a, b)
        }
        (Edn::Tagged(a_tag, a), Edn::Tagged(b_tag, b))
            if a_tag.contains('/') && b_tag.contains('/') =>
        {
            a_tag.cmp(b_tag).then_with(|| recursive_cmp(a, b))
        }
        _ => left.cmp(right),
    }
}

fn sequence_cmp<'a>(
    left: impl IntoIterator<Item = &'a Edn<'a>>,
    right: impl IntoIterator<Item = &'a Edn<'a>>,
) -> Ordering {
    let mut left = left.into_iter();
    let mut right = right.into_iter();
    loop {
        match (left.next(), right.next()) {
            (Some(a), Some(b)) => match recursive_cmp(a, b) {
                Ordering::Equal => {}
                order => return order,
            },
            (Some(_), None) => return Ordering::Greater,
            (None, Some(_)) => return Ordering::Less,
            (None, None) => return Ordering::Equal,
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(1000))]

    #[test]
    fn test_edn_hash(a in edn_strategy(), b in edn_strategy()) {
        if a == b {
            prop_assert_eq!(hash_of(&a), hash_of(&b));
        }
    }

    #[test]
    fn test_edn_hash_collections(values in prop::collection::vec(edn_strategy(), 2..=4)) {
        // Indices keep the keys and members distinct even when values repeat.
        let entries = values.iter().enumerate().map(|(i, v)| (Edn::Int(i as i64), v.clone()));
        let map = Edn::Map(entries.clone().collect());
        let reversed_map = Edn::Map(entries.clone().rev().collect());
        let members = entries.map(|(i, v)| EdnSeq::from(vec![i, v]));
        let set = Edn::Set(members.clone().map(Edn::List).collect());
        let reversed_set = Edn::Set(members.rev().map(Edn::Vector).collect());
        let sequence = EdnSeq::from(values);

        for (key, query) in [
            (map, reversed_map),
            (set, reversed_set),
            (Edn::List(sequence.clone()), Edn::Vector(sequence)),
        ] {
            assert_equivalent_keys(key, &query)?;
        }
    }

    #[test]
    fn test_edn_eq_reflexivity(edn in edn_strategy()) {
        prop_assert!(edn == edn);
    }

    #[test]
    fn test_edn_cmp(a in edn_strategy(), b in edn_strategy()) {
        let order = a.cmp(&b);
        prop_assert_eq!(order, recursive_cmp(&a, &b));
        prop_assert_eq!(order, b.cmp(&a).reverse());
        prop_assert_eq!(order == Ordering::Equal, a == b);
    }

    #[cfg(feature = "bignum")]
    #[test]
    fn test_edn_cmp_decimal(decimal in decimal_strategy(), places in 1i64..=12) {
        let scaled = decimal.with_scale(decimal.fractional_digit_count() + places);
        let key = Edn::BigDecimal(EdnBigDecimal::new(decimal));
        let query = Edn::BigDecimal(EdnBigDecimal::new(scaled));
        assert_equivalent_keys(key, &query)?;
    }

    #[cfg(feature = "uuid")]
    #[test]
    fn test_edn_cmp_uuid(bits in any::<u128>(), other in any::<u128>()) {
        let id = Uuid::from_u128(bits);
        let lower = format!(r#"#uuid "{id}""#);
        let upper = format!(r#"#uuid "{id:X}""#);
        prop_assume!(lower != upper);
        let key = uuid_to_edn(&id);
        let query = read_string(&upper).unwrap();
        prop_assert_eq!(key.to_string(), lower);
        prop_assert_eq!(query.to_string(), upper.as_str());
        let third = uuid_to_edn(&Uuid::from_u128(other));
        prop_assert_eq!(query.cmp(&third), bits.cmp(&other));
        assert_equivalent_keys(key, &query)?;
    }

    #[cfg(feature = "jiff")]
    #[test]
    fn test_edn_cmp_inst(offset in 1u8..24, minute in 0u8..60, other in 0u8..60) {
        let forms = [
            format!(r#"#inst "2026-02-01T00:{minute:02}:00Z""#),
            format!(r#"#inst "2026-02-01T{offset:02}:{minute:02}:00+{offset:02}:00""#),
            format!(r#"#inst "2026-02-01T00:{other:02}:00Z""#),
        ];
        let [a, b, c] = forms.each_ref().map(|s| read_string(s).unwrap());
        prop_assert_eq!(a.cmp(&c), minute.cmp(&other));
        prop_assert_eq!(b.cmp(&c), minute.cmp(&other));
        assert_equivalent_keys(a, &b)?;
    }

    #[test]
    fn test_edn_cmp_transitivity(a in edn_strategy(), b in edn_strategy(), c in edn_strategy()) {
        if a <= b && b <= c {
            prop_assert!(a <= c);
        }
    }
}
