#![no_main]

mod compare;

use compare::assert_value_and_shape;
use libfuzzer_sys::fuzz_target;
use umol_edn::serde::{DynEdn, EdnStreamDeserializer};
use umol_edn::{read_all, Edn, EdnError, Reader};

fn check_stream<'de>(
    expected: &Result<Vec<Edn<'_>>, EdnError>,
    mut stream: impl Iterator<Item = Result<Edn<'de>, EdnError>>,
) {
    match expected {
        Ok(values) => {
            for value in values {
                let next = stream.next().expect("stream ended early").unwrap();
                assert_value_and_shape(value, &next);
            }
        }
        Err(_) => assert!(matches!(
            stream.find(Result::is_err),
            Some(Err(EdnError::Parse(_)))
        )),
    }
    assert_eq!(stream.next(), None);
}

fuzz_target!(|input: &str| {
    let expected = read_all(input);
    check_stream(&expected, Reader::new(input));
    let values = EdnStreamDeserializer::<DynEdn>::new(input).map(|item| item.map(DynEdn::into_edn));
    check_stream(&expected, values);
});
