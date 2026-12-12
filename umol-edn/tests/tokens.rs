//! Boundaries of numeric tokens and character literals across EDN readers.

use rstest::rstest;
#[cfg(feature = "serde")]
use umol_edn::serde;
#[cfg(feature = "bignum")]
use umol_edn::serde::EdnBigDecimal;
use umol_edn::{read_all, read_string, Edn, EdnError, EdnStreamDeserializer, ParseError, Reader};

fn assert_token_error(input: &str, error: ParseError) {
    let expected = EdnError::Parse(error.clone());
    assert_eq!(read_string(input), Err(expected.clone()), "{input:?}");
    assert_eq!(read_all(input), Err(expected.clone()), "{input:?}");
    let mut reader = Reader::new(input);
    assert_eq!(reader.next(), Some(Err(expected.clone())), "{input:?}");
    assert_eq!(reader.next(), None);
    #[cfg(feature = "serde")]
    {
        let mut iter = serde::EdnStreamDeserializer::<serde::DynEdn>::new(input);
        assert_eq!(iter.next(), Some(Err(expected)), "{input:?}");
        assert_eq!(iter.next(), None);
    }
    assert_eq!(
        EdnStreamDeserializer::new(input).read_skip_value(),
        Err(error.clone()),
        "{input:?}"
    );
    assert_eq!(
        EdnStreamDeserializer::new(input).read_value_slice(),
        Err(error),
        "{input:?}"
    );
}

#[rstest]
#[case::zero("0e1", 0.0)]
#[case::negative_zero("-0E+2", -0.0)]
#[case::signed("+0e-01", 0.0)]
#[case::fraction("0.05e+02", 5.0)]
#[case::exponent("1e003", 1000.0)]
fn test_read_string_exponent(#[case] token: &str, #[case] expected: f64) {
    let Edn::Float(value) = read_string(token).unwrap() else {
        panic!("expected a float for {token}");
    };
    assert_eq!(value.to_bits(), expected.to_bits());
    assert_eq!(
        read_all(&format!("[{token}]")).unwrap(),
        [Edn::Vector(vec![Edn::Float(expected)].into())]
    );
    assert_eq!(
        EdnStreamDeserializer::new(token).read_i64(),
        Err(ParseError::InvalidNumber { offset: 0 })
    );
}

#[rstest]
#[case::letters("123abc")]
#[case::exponent("1e")]
#[case::exponent_sign("1e+")]
#[case::negative_exponent_sign("-1E-")]
#[case::missing_fraction("1.")]
#[case::missing_fraction_exponent("1.e2")]
#[case::two_dots("1.2.3")]
#[case::hex("0xFF")]
#[case::sign("1-2")]
#[case::keyword("1:foo")]
#[case::discard("1#_ 2")]
#[case::set("1#{2}")]
#[case::unicode_letter("1λ")]
#[case::unicode_digit("+1٢")]
#[case::punctuation("2@")]
#[case::leading_zero("007")]
#[case::signed_zero("-00")]
#[case::zero_fraction("00.5")]
#[case::zero_exponent("+01e2")]
#[case::zero_bigint("007N")]
#[case::zero_decimal("007M")]
#[case::zero_fractional_decimal("00.5M")]
#[case::zero_exponential_decimal("-00E1M")]
#[case::fraction_bigint("1.5N")]
#[case::exponent_bigint("1e2N")]
#[case::exponent_decimal("1e+M")]
#[case::fraction_decimal("1.M")]
#[case::double_suffix("1NN")]
#[case::mixed_suffix("1MN")]
#[case::suffix_digit("1N0")]
#[case::suffix_letter("-1.5Mfoo")]
#[case::suffix_lowercase("2n")]
fn test_read_string_number_error(#[case] token: &str) {
    assert_token_error(token, ParseError::InvalidNumber { offset: 0 });
    let input = format!(r#"["é" {token}]"#);
    let error = ParseError::InvalidNumber { offset: 6 };
    assert_token_error(&input, error.clone());
    let mut stream = EdnStreamDeserializer::new(&input);
    stream.consume_byte(b'[').unwrap();
    assert_eq!(stream.read_string().unwrap(), "é");
    assert_eq!(stream.read_i64(), Err(error));
}

#[cfg(not(feature = "bignum"))]
#[rstest]
#[case::integer("3N")]
#[case::decimal("3M")]
#[case::fraction("-0.5M")]
#[case::exponent("0e1M")]
fn test_read_string_bignum_error(#[case] input: &str) {
    let error = ParseError::UnsupportedFeature {
        offset: 0,
        feature: "bignum",
    };
    assert_token_error(input, error.clone());
    assert_eq!(EdnStreamDeserializer::new(input).read_i64(), Err(error));
}

#[cfg(feature = "bignum")]
#[rstest]
#[case::integer("3N", Edn::BigInt(3.into()))]
#[case::decimal("3M", Edn::BigDecimal(EdnBigDecimal::new(3.into())))]
#[case::exponent("0e1M", Edn::BigDecimal(EdnBigDecimal::new(0.into())))]
#[case::fraction("-0.5e1M", Edn::BigDecimal(EdnBigDecimal::new((-5).into())))]
#[case::overflow("9223372036854775808", Edn::BigInt((1u64 << 63).into()))]
fn test_read_string_bignum(#[case] token: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(token), Ok(expected.clone()));
    let input = format!(r"{token}\a");
    assert_eq!(read_all(&input).unwrap(), [expected, Edn::Char('a')]);
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_value_slice(), Ok(token));
    assert_eq!(stream.read_value_slice(), Ok(r"\a"));
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_i64(),
        Err(ParseError::InvalidNumber { offset: 0 })
    );
}

#[rstest]
#[case::letter(r"\ab")]
#[case::multibyte(r"\λb")]
#[case::four_bytes(r"\😀1")]
#[case::combining_mark("\\e\u{301}")]
#[case::unicode_after_ascii(r"\aλ")]
#[case::bad_punctuation(r"\a@")]
#[case::hash(r"\a#_ b")]
#[case::short_name(r"\newlin")]
#[case::long_name(r"\spaceb")]
#[case::unicode_after_name(r"\tabé")]
#[case::short_hex(r"\u006")]
#[case::multibyte_in_hex(r"\u00λ")]
#[case::split_scalar_in_hex(r"\u000λ")]
#[case::long_hex(r"\u0061b")]
#[case::signed_hex(r"\u+041")]
#[case::surrogate(r"\uD800")]
#[case::unicode_after_hex(r"\u03BBλ")]
fn test_read_string_character_error(#[case] token: &str) {
    assert_token_error(token, ParseError::InvalidCharLiteral { offset: 1 });
    let input = format!(r#"["é" {token}]"#);
    assert_token_error(&input, ParseError::InvalidCharLiteral { offset: 7 });
}

#[rstest]
#[case::integer("1 -2", Edn::Int(1), Edn::Int(-2))]
#[case::vector("1[2]", Edn::Int(1), Edn::Vector(vec![Edn::Int(2)].into()))]
#[case::list("1(2)", Edn::Int(1), Edn::List(vec![Edn::Int(2)].into()))]
#[case::map("1{}", Edn::Int(1), Edn::Map(Default::default()))]
#[case::quote(r#"1"x""#, Edn::Int(1), Edn::string("x"))]
#[case::closing_quote(r#""x"-2"#, Edn::string("x"), Edn::Int(-2))]
#[case::strings(r#""a""b""#, Edn::string("a"), Edn::string("b"))]
#[case::keyword_string(r#":name"Ada""#, Edn::keyword("name"), Edn::string("Ada"))]
#[case::number(r"1\a", Edn::Int(1), Edn::Char('a'))]
#[case::symbol(r"foo\a", Edn::symbol("foo"), Edn::Char('a'))]
#[case::keyword(r":k\space", Edn::keyword("k"), Edn::Char(' '))]
#[case::literal(r"\a\b", Edn::Char('a'), Edn::Char('b'))]
#[case::separated(r"\a b", Edn::Char('a'), Edn::symbol("b"))]
#[case::named(r"\space\λ", Edn::Char(' '), Edn::Char('λ'))]
#[case::unicode(r#"\u0061"x""#, Edn::Char('a'), Edn::string("x"))]
#[case::single_u(r"\u\😀", Edn::Char('u'), Edn::Char('😀'))]
#[case::semicolon(r"\;\a", Edn::Char(';'), Edn::Char('a'))]
#[case::delimiter_chars(r"\]\\", Edn::Char(']'), Edn::Char('\\'))]
#[case::comment("\\λ;é\r\n2", Edn::Char('λ'), Edn::Int(2))]
#[case::discard("1 #_ 2 3", Edn::Int(1), Edn::Int(3))]
fn test_read_all_tokens(#[case] input: &str, #[case] first: Edn<'_>, #[case] second: Edn<'_>) {
    let expected = [first, second];
    let check = |values: &[Edn<'_>]| {
        assert_eq!(values, expected);
        assert_eq!(values[0].kind(), expected[0].kind());
        assert_eq!(values[1].kind(), expected[1].kind());
    };
    check(&read_all(input).unwrap());
    check(&Reader::new(input).collect::<Result<Vec<_>, _>>().unwrap());
    #[cfg(feature = "serde")]
    {
        let values = serde::EdnStreamDeserializer::<serde::DynEdn>::new(input)
            .map(|item| item.map(serde::DynEdn::into_edn))
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        check(&values);
    }
    let wrapped = format!("[{input}]");
    let Edn::Vector(items) = read_string(&wrapped).unwrap() else {
        panic!("expected a vector for {wrapped}");
    };
    check(&items);
}

#[rstest]
#[case::end("")]
#[case::list("(")]
#[case::close_list(")")]
#[case::vector("[")]
#[case::close_vector("]")]
#[case::map("{")]
#[case::close_map("}")]
#[case::quote("\"")]
#[case::backslash(r"\")]
#[case::comment(";comment")]
#[case::comma(",")]
#[case::unicode_space("\u{2003}")]
fn test_edn_stream_deserializer_read_i64_boundary(#[case] after: &str) {
    let input = format!("+17{after}");
    let mut stream = EdnStreamDeserializer::new(&input);
    assert_eq!(stream.read_i64(), Ok(17));
    assert_eq!(stream.position(), 3);
}
