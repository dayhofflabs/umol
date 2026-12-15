use std::collections::{HashMap, HashSet};

use umol_edn::Edn;

pub(super) fn assert_value_and_shape(expected: &Edn<'_>, actual: &Edn<'_>) {
    assert_eq!(expected, actual);
    assert_sequence_shape(expected, actual);
}

// EDN equality ignores list versus vector, even in keys and set members.
fn assert_sequence_shape(expected: &Edn<'_>, actual: &Edn<'_>) {
    match (expected, actual) {
        (Edn::List(a), Edn::List(b)) | (Edn::Vector(a), Edn::Vector(b)) => {
            for (left, right) in a.iter().zip(b) {
                assert_sequence_shape(left, right);
            }
        }
        (Edn::Map(a), Edn::Map(b)) => {
            let entries: HashMap<_, _> = b.iter().collect();
            for (key, value) in a {
                let (other_key, other_value) = entries.get_key_value(key).unwrap();
                assert_sequence_shape(key, other_key);
                assert_sequence_shape(value, other_value);
            }
        }
        (Edn::Set(a), Edn::Set(b)) => {
            let members: HashSet<_> = b.iter().collect();
            for member in a {
                assert_sequence_shape(member, members.get(member).unwrap());
            }
        }
        (Edn::Tagged(_, a), Edn::Tagged(_, b)) => assert_sequence_shape(a, b),
        _ => assert_eq!(expected.kind(), actual.kind()),
    }
}
