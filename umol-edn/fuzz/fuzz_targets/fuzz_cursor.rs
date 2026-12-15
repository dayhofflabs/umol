#![no_main]

use std::borrow::Cow;
use std::fmt::Debug;

use libfuzzer_sys::fuzz_target;
use umol_edn::{read_string, Edn, EdnKeyword, EdnStreamDeserializer, EdnSymbol, FromEdn};

fn check_typed_read<'de, T>(input: &'de str, expected: Option<(&Edn<'de>, usize)>)
where
    T: FromEdn<'de> + Debug + PartialEq,
{
    let mut cursor = EdnStreamDeserializer::new(input);
    let direct = T::from_edn_stream(&mut cursor);
    if let Some((tree, consumed)) = expected {
        if direct.is_ok() {
            assert_eq!(cursor.position(), consumed);
        }
        assert_eq!(direct.ok(), T::from_edn(tree).ok());
    }
}

fuzz_target!(|input: &str| {
    let mut slices = EdnStreamDeserializer::new(input);
    let mut skips = EdnStreamDeserializer::new(input);
    let mut values = EdnStreamDeserializer::new(input);

    loop {
        let offset = slices.position();
        let before = values.position();
        let value = values.read_value();
        let skipped = skips.read_skip_value();
        let next = slices.peek_byte();
        let start = slices.position();
        if let Ok(byte) = next {
            assert_eq!(byte, input.as_bytes().get(start).copied());
        }
        let Ok(Some(first)) = next else {
            assert!(value.is_err());
            assert!(skipped.is_err());
            break;
        };

        // Give typed readers the leading ignored text and any following forms.
        let rest = &input[offset..];
        let expected = value
            .as_ref()
            .ok()
            .map(|tree| (tree, values.position() - before));
        match first {
            b'(' | b'[' => {
                check_typed_read::<Vec<Option<i64>>>(rest, expected);
                check_typed_read::<(EdnKeyword, [i64; 2])>(rest, expected);
            }
            b'0'..=b'9' | b'+' | b'-' => {
                check_typed_read::<i64>(rest, expected);
                check_typed_read::<f64>(rest, expected);
            }
            b'n' => check_typed_read::<Option<EdnSymbol>>(rest, expected),
            b't' | b'f' => check_typed_read::<bool>(rest, expected),
            b':' => check_typed_read::<EdnKeyword>(rest, expected),
            b'"' => check_typed_read::<Cow<str>>(rest, expected),
            b'\\' => check_typed_read::<char>(rest, expected),
            _ => check_typed_read::<EdnSymbol>(rest, expected),
        }

        let Ok(form) = slices.read_value_slice() else {
            assert!(value.is_err());
            assert!(skipped.is_err());
            break;
        };
        let end = slices.position();
        assert!(offset <= start && start < end);
        assert_eq!(form, &input[start..end]);
        skipped.unwrap();
        assert_eq!(skips.position(), end);

        if value.is_ok() {
            assert_eq!(values.position() - before, end - offset);
        } else {
            // Readability does not imply successful interpretation.
            assert!(read_string(form).is_err());
            values = EdnStreamDeserializer::new(&input[end..]);
        }
    }
});
