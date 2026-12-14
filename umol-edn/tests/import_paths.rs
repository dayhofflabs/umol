//! Public imports from the crate root and `umol_edn::serde` in each feature combination.

use rstest::rstest;
#[cfg(feature = "macros")]
#[allow(unused_imports)]
use umol_edn::edn;
#[cfg(feature = "jiff")]
#[allow(unused_imports)]
use umol_edn::inst_to_edn;
#[cfg(feature = "serde")]
#[allow(unused_imports)]
use umol_edn::serde::{
    from_str, from_str_with, from_value, from_value_ref, to_string, to_string_pretty,
    to_string_with, to_value, EdnDeserializer, EdnSerializer, EdnStreamDeserializer as SerdeStream,
};
#[allow(unused_imports)]
use umol_edn::serde::{DynEdn, EdnList, EdnSet as SerdeEdnSet, EdnTagged};
#[cfg(feature = "bignum")]
#[allow(unused_imports)]
use umol_edn::serde::{EdnBigDecimal, EdnBigInt};
#[cfg(feature = "uuid")]
#[allow(unused_imports)]
use umol_edn::uuid_to_edn;
#[allow(unused_imports)]
use umol_edn::{
    read_all, read_all_with, read_string, read_string_with, DeError, DuplicateKeyPolicy, Edn,
    EdnError, EdnKeyRef, EdnKeyword, EdnMap, EdnMapHelper, EdnSeq, EdnSet, EdnStreamDeserializer,
    EdnSymbol, FormatConfig, FromEdn, ParseConfig, ParseError, Reader, SerError, TagFn, TagReaders,
    ToEdn,
};

#[rstest]
#[case::empty("#app/values ()", vec![])]
#[case::integers("#app/values (1 -2)", vec![1, -2])]
fn test_edn_tagged_roundtrip(#[case] input: &str, #[case] items: Vec<i64>) {
    let expected = EdnTagged::new("app/values", EdnList(items));
    assert_eq!(EdnTagged::from_edn_str(input).unwrap(), expected);
    assert_eq!(expected.to_edn().to_string(), input);
    #[cfg(feature = "serde")]
    {
        assert_eq!(
            from_str::<EdnTagged<EdnList<i64>>>(input).unwrap(),
            expected
        );
        assert_eq!(to_string(&expected).unwrap(), input);
    }
}
