#![no_main]

mod compare;

use compare::assert_value_and_shape;
use libfuzzer_sys::fuzz_target;
use umol_edn::serde::{from_str_with, to_string, DynEdn};
use umol_edn::{EdnError, ParseConfig};

fuzz_target!(|input: &str| {
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    let value = match from_str_with::<DynEdn>(input, &config) {
        Ok(value) => value,
        Err(EdnError::Parse(_)) => return,
        Err(error) => panic!("DynEdn conversion failed: {error}"),
    };
    let text = to_string(&value).unwrap();
    let parsed = from_str_with::<DynEdn>(&text, &config).unwrap();
    assert_value_and_shape(value.as_edn(), parsed.as_edn());
});
