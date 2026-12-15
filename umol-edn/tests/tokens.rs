//! Numeric, string, character and identifier tokens across EDN readers.

use std::borrow::Cow;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::sync::Arc;

use rstest::rstest;
#[cfg(feature = "serde")]
use umol_edn::serde;
#[cfg(feature = "bignum")]
use umol_edn::serde::EdnBigDecimal;
use umol_edn::{
    read_all, read_string, read_string_with, Edn, EdnError, EdnKeyRef, EdnStreamDeserializer,
    FormatConfig, ParseConfig, ParseError, Reader,
};
#[cfg(feature = "bignum")]
use umol_edn::{EdnMap, EdnSet};

fn assert_value_error(input: &str, error: ParseError) {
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
}

fn assert_token_error(input: &str, error: ParseError) {
    assert_value_error(input, error.clone());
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
    assert_value_error(input, error.clone());
    assert_eq!(
        EdnStreamDeserializer::new(input).read_value_slice(),
        Ok(input)
    );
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

#[cfg(feature = "bignum")]
#[rstest]
#[case::integer("1M", "1.00M", 0)]
#[case::exponent("100e-2M", "1M", 2)]
#[case::zero("0e9223372036854775808M", "0.0M", i64::MIN)]
#[case::minimum_scale("1e9223372036854775808M", "10e9223372036854775807M", i64::MIN)]
#[case::trailing_zero("10e9223372036854775808M", "100e9223372036854775807M", i64::MIN)]
fn test_edn_hash_decimal(#[case] stored: &str, #[case] query: &str, #[case] scale: i64) {
    let key = read_string(stored).unwrap();
    let other = read_string(query).unwrap();
    let hasher = BuildHasherDefault::<DefaultHasher>::default();
    let digest = hasher.hash_one(&key);
    assert_eq!(key, other);
    assert_eq!(digest, hasher.hash_one(&other));
    assert_eq!(digest, hasher.hash_one(EdnKeyRef::from(&other)));
    assert_eq!(key.as_bigdecimal().unwrap().fractional_digit_count(), scale);

    let entries = EdnMap::from_iter([(key.clone(), Edn::Int(7))]);
    let members = EdnSet::from_iter([key]);
    assert_eq!(entries.get(&other), Some(&Edn::Int(7)));
    assert_eq!(entries.get_ref(EdnKeyRef::from(&other)), Some(&Edn::Int(7)));
    assert!(members.contains(&other));
    assert!(members.contains_ref(EdnKeyRef::from(&other)));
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
#[case::high_surrogate(r"\uD800")]
#[case::low_surrogate(r"\uDFFF")]
#[case::unicode_after_hex(r"\u03BBλ")]
fn test_read_string_character_error(#[case] token: &str) {
    assert_token_error(token, ParseError::InvalidCharLiteral { offset: 1 });
    let input = format!(r#"["é" {token}]"#);
    assert_token_error(&input, ParseError::InvalidCharLiteral { offset: 7 });
}

#[rstest]
#[case::empty(r#""""#, "")]
#[case::escapes(r#""é\t\r\n\\\"例""#, "é\t\r\n\\\"例")]
#[case::quotes(r#""a\"b\"c\"d""#, "a\"b\"c\"d")]
#[case::backslash(r#""\\u00E9""#, r"\u00E9")]
#[case::controls("\"a\0\x08\x0cb\"", "a\0\x08\x0cb")]
#[case::supplementary(r#""𐐀\n🙂""#, "𐐀\n🙂")]
fn test_read_string_escape(#[case] input: &str, #[case] decoded: &str) {
    let value = read_string(input).unwrap();
    assert_eq!(value, Edn::string(decoded));
    assert_eq!(value.to_string(), input);
    assert_eq!(value.to_string_with(&FormatConfig::default()), input);
    #[cfg(feature = "serde")]
    {
        assert_eq!(serde::to_string(&decoded).unwrap(), input);
        assert_eq!(serde::to_string_pretty(&decoded).unwrap(), input);
        assert_eq!(serde::from_str::<String>(input).unwrap(), decoded);
    }
    let adjacent = format!(r#"{input}"é""#);
    let expected = [Edn::string(decoded), Edn::string("é")];
    assert_eq!(read_all(&adjacent).unwrap(), expected);
    assert_eq!(
        Reader::new(&adjacent)
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        expected
    );
    let mut stream = EdnStreamDeserializer::new(&adjacent);
    assert_eq!(stream.read_string_or_keyword().unwrap(), decoded);
    assert_eq!(stream.position(), input.len());
    assert!(matches!(stream.read_string(), Ok(Cow::Borrowed("é"))));
    stream.expect_eof().unwrap();
    assert_eq!(
        EdnStreamDeserializer::new(&adjacent).read_value_slice(),
        Ok(input)
    );
}

#[rstest]
#[case::unicode(r#""\u00E9""#, ParseError::InvalidEscape { offset: 1 })]
#[case::signed(r#""\u+041""#, ParseError::InvalidEscape { offset: 1 })]
#[case::backspace(r#""\b""#, ParseError::InvalidEscape { offset: 1 })]
#[case::formfeed(r#""\f""#, ParseError::InvalidEscape { offset: 1 })]
#[case::multibyte(r#""é\λ""#, ParseError::InvalidEscape { offset: 3 })]
#[case::after_escape(r#""é\n\u0041""#, ParseError::InvalidEscape { offset: 5 })]
#[case::after_discard(r#"#_ "é" "λ\t\u00E9""#, ParseError::InvalidEscape { offset: 13 })]
#[case::unknown_at_eof(r#""é\n\u"#, ParseError::InvalidEscape { offset: 5 })]
#[case::missing_end(r#""é\n例"#, ParseError::UnexpectedEof { offset: 8 })]
#[case::missing_code(r#""é\t\"#, ParseError::UnexpectedEof { offset: 6 })]
fn test_read_string_escape_error(#[case] input: &str, #[case] error: ParseError) {
    assert_token_error(input, error.clone());
    assert_eq!(
        EdnStreamDeserializer::new(input).read_string(),
        Err(error.clone())
    );
    assert_eq!(
        EdnStreamDeserializer::new(input).read_string_or_keyword(),
        Err(error)
    );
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
#[case::accent(r#"\u00E9"é""#, Edn::Char('é'), Edn::string("é"))]
#[case::surrogate_boundaries(r"\uD7FF \uE000", Edn::Char('\u{D7FF}'), Edn::Char('\u{E000}'))]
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

#[rstest]
#[case::lowercase("λ", None, "λ")]
#[case::question("?α", None, "?α")]
#[case::uppercase("mol/Δ", Some("mol"), "Δ")]
#[case::titlecase("ǅ/例", Some("ǅ"), "例")]
#[case::modifier_letter("\u{2bc}name", None, "\u{2bc}name")]
#[case::unicode_18("\u{558}\u{5c8}\u{1246f}", None, "\u{558}\u{5c8}\u{1246f}")]
#[case::supplementary("𐐀/𐐨", Some("𐐀"), "𐐨")]
#[case::decimal("x٢", None, "x٢")]
#[case::letter_number("xⅣ", None, "xⅣ")]
#[case::other_number("H₂O", None, "H₂O")]
#[case::fraction("x½", None, "x½")]
#[case::nonspacing("cafe\u{301}", None, "cafe\u{301}")]
#[case::spacing("कि", None, "कि")]
#[case::qualified_marks("कि/e\u{301}", Some("कि"), "e\u{301}")]
#[case::signed("-/-", Some("-"), "-")]
#[case::leading_dot("./.a2", Some("."), ".a2")]
#[case::plus("+α/+β٢", Some("+α"), "+β٢")]
#[case::interior("a-2:a#b/.#2", Some("a-2:a#b"), ".#2")]
fn test_read_string_identifier(
    #[case] name: &str,
    #[case] prefix: Option<&str>,
    #[case] local: &str,
) {
    let Edn::Symbol(symbol) = read_string(name).unwrap() else {
        panic!("expected a symbol for {name}");
    };
    assert_eq!(symbol.namespace(), prefix);
    assert_eq!(symbol.name(), local);
    assert!(matches!(symbol.into_cow(), Cow::Borrowed(s) if s == name));
    let input = format!(":{name}");
    let Edn::Keyword(keyword) = read_string(&input).unwrap() else {
        panic!("expected a keyword for {input}");
    };
    assert_eq!(keyword.namespace(), prefix);
    assert_eq!(keyword.name(), local);
    assert!(matches!(keyword.into_cow(), Cow::Borrowed(s) if s == name));

    let surrounded = format!("\u{2003}{input}\"x\"");
    let mut stream = EdnStreamDeserializer::new(&surrounded);
    let borrowed = stream.read_keyword_name().unwrap();
    assert_eq!(borrowed, name);
    assert_eq!(borrowed.as_ptr(), surrounded[4..].as_ptr());
    assert_eq!(stream.position(), 3 + input.len());
    assert_eq!(stream.read_string(), Ok(Cow::Borrowed("x")));
    let mut stream = EdnStreamDeserializer::new(&surrounded);
    assert!(matches!(stream.read_string_or_keyword(), Ok(Cow::Borrowed(s)) if s == name));
    assert_eq!(stream.position(), 3 + input.len());
    assert_eq!(
        read_all(&surrounded).unwrap(),
        [Edn::keyword(name), Edn::string("x")]
    );
}

#[rstest]
#[case::unicode("例/type")]
#[case::second_component("ex/+α")]
#[case::qualified("ǅ٢/कि")]
#[case::decomposed("cafe\u{301}/Δ")]
#[case::namespace("λ#/.-1")]
fn test_read_string_tag(#[case] tag: &str) {
    let input = format!("#{tag} 3");
    let value = read_string(&input).unwrap();
    assert!(
        matches!(&value, Edn::Tagged(Cow::Borrowed(s), payload) if *s == tag && **payload == Edn::Int(3))
    );
    assert_eq!(value.to_string(), input);
    assert_eq!(value.to_string_with(&FormatConfig::default()), input);
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_value_slice(),
        Ok(input.as_str())
    );
}

#[rstest]
#[case::slash("/", Edn::symbol("/"))]
#[case::plus("+", Edn::symbol("+"))]
#[case::minus("-", Edn::symbol("-"))]
#[case::signed_integer("+2", Edn::Int(2))]
#[case::apostrophe(r"\'", Edn::Char('\''))]
#[case::string(r#""don't""#, Edn::string("don't"))]
fn test_read_string_punctuation(#[case] input: &str, #[case] expected: Edn<'_>) {
    assert_eq!(read_string(input), Ok(expected));
}

#[rstest]
#[case::digit("٢x", '٢')]
#[case::roman("Ⅳx", 'Ⅳ')]
#[case::fraction("½", '½')]
#[case::nonspacing("\u{301}x", '\u{301}')]
#[case::alphabetic_mark("\u{345}x", '\u{345}')]
#[case::spacing("\u{93f}क", '\u{93f}')]
#[case::enclosing("\u{20dd}", '\u{20dd}')]
#[case::circled_letter("Ⓐ", 'Ⓐ')]
#[case::emoji("😀", '😀')]
#[case::apostrophe("'x", '\'')]
fn test_read_string_identifier_start_error(#[case] name: &str, #[case] found: char) {
    assert_token_error(name, ParseError::UnexpectedToken { offset: 0, found });
    let keyword = format!(":{name}");
    let error = ParseError::UnexpectedToken { offset: 1, found };
    assert_token_error(&keyword, error.clone());
    assert_eq!(
        EdnStreamDeserializer::new(&keyword).read_keyword_name(),
        Err(error.clone())
    );
    assert_token_error(&format!("#{name}/t 1"), error);
}

#[rstest]
#[case::dot_number(".5")]
#[case::plus_nd("+٢")]
#[case::minus_no("-½")]
#[case::plus_nl("+Ⅳ")]
#[case::dot_no(".₂")]
#[case::prefix("+Ⅳ/ok")]
#[case::after_slash("ns/+9")]
#[case::name_dot("n/.4")]
#[case::name_number("ns/Ⅳx")]
#[case::decimal_local("id/1")]
#[case::name_signed("ns/-٢")]
#[case::name_nonspacing("ns/\u{301}a")]
#[case::name_spacing("ns/\u{93f}")]
#[case::enclosing("a\u{20dd}")]
#[case::emoji("a😀")]
#[case::zero_width("x\u{200b}y")]
#[case::symbol("x'")]
#[case::query("?x'")]
#[case::keyword("name'")]
#[case::interior("foo+bar-baz#qux:quux'end")]
#[case::namespace("ns'/name")]
#[case::name("ns/na'me")]
#[case::double_slash("a/b/c")]
#[case::empty_name("a/")]
#[case::empty_component("a//b")]
fn test_read_string_identifier_error(#[case] name: &str) {
    assert_token_error(name, ParseError::InvalidSymbol { offset: 0 });
    let input = format!(":{name}");
    let error = ParseError::InvalidSymbol { offset: 1 };
    assert_token_error(&input, error.clone());
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_keyword_name(),
        Err(error.clone())
    );
    assert_eq!(
        EdnStreamDeserializer::new(&input).read_string_or_keyword(),
        Err(error)
    );
}

#[rstest]
#[case::minus(":-2")]
#[case::plus(":+2")]
#[case::prefix(":-2/x")]
#[case::name(":α/-½")]
fn test_read_string_keyword_error(#[case] token: &str) {
    let input = format!(r#"["é" {token}]"#);
    let error = ParseError::InvalidSymbol { offset: 7 };
    assert_token_error(&input, error.clone());
    let mut stream = EdnStreamDeserializer::new(&input);
    stream.consume_byte(b'[').unwrap();
    assert_eq!(stream.read_string().unwrap(), "é");
    assert_eq!(stream.read_keyword_name(), Err(error));
}

#[rstest]
#[case::slash("#/ 1", ParseError::UnexpectedToken { offset: 1, found: '/' })]
#[case::plus("#+ns/t 2", ParseError::UnexpectedToken { offset: 1, found: '+' })]
#[case::dot("#.ns/t 2", ParseError::UnexpectedToken { offset: 1, found: '.' })]
#[case::query("#?a/x 2", ParseError::UnexpectedToken { offset: 1, found: '?' })]
#[case::digit("#1/t 3", ParseError::UnexpectedToken { offset: 1, found: '1' })]
#[case::apostrophe("#ex/t' 1", ParseError::InvalidSymbol { offset: 1 })]
#[case::namespace("#ex'/t 1", ParseError::InvalidSymbol { offset: 1 })]
#[case::numeric("#ex/Ⅳ 1", ParseError::InvalidSymbol { offset: 1 })]
#[case::signed("#ex/+1 1", ParseError::InvalidSymbol { offset: 1 })]
fn test_read_string_tag_error(#[case] input: &str, #[case] error: ParseError) {
    assert_token_error(input, error.clone());
    let config = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    assert_eq!(
        read_string_with(input, &config),
        Err(EdnError::Parse(error))
    );
}

#[rstest]
#[case::nfc("app/café", "app/cafe\u{301}")]
#[case::angstrom("Å/id", "Å/id")]
#[case::combining("Å/id", "A\u{30a}/id")]
#[case::compatibility("app/H₂O", "app/H2O")]
fn test_read_string_identifier_equality(#[case] a: &str, #[case] b: &str) {
    let keys = format!("{a} {b} :{a} :{b} #{a} nil #{b} nil");
    let input = format!("{{{a} 1 {b} 2 :{a} 3 :{b} 4 #{a} nil 5 #{b} nil 6}}");
    let members = format!("#{{{keys}}}");
    let map = read_string(&input).unwrap();
    let set = read_string(&members).unwrap();
    let (Edn::Map(entries), Edn::Set(elements)) = (&map, &set) else {
        panic!("expected a map and a set");
    };
    assert_eq!(entries.len(), 6);
    assert_eq!(elements.len(), 6);
    let expected = [
        Edn::symbol(a),
        Edn::symbol(b),
        Edn::keyword(a),
        Edn::keyword(b),
        Edn::Tagged(a.into(), Box::new(Edn::Nil)),
        Edn::Tagged(b.into(), Box::new(Edn::Nil)),
    ];
    assert_eq!(read_all(&keys).unwrap(), expected);
    let hasher = BuildHasherDefault::<DefaultHasher>::default();
    for (key, n) in expected.iter().zip(1..=6) {
        assert_eq!(entries.get_ref(EdnKeyRef::from(key)), Some(&Edn::Int(n)));
        assert!(elements.contains_ref(EdnKeyRef::from(key)));
        assert_eq!(hasher.hash_one(key), hasher.hash_one(EdnKeyRef::from(key)));
    }
    for value in [map, set] {
        for text in [
            value.to_string(),
            value.to_string_with(&FormatConfig::default()),
        ] {
            assert_eq!(read_string(&text).unwrap(), value);
        }
    }

    let mut config = ParseConfig::default();
    config.tag_readers.insert(a, Arc::new(|_| Ok(Edn::Int(7))));
    config.tag_readers.insert(b, Arc::new(|_| Ok(Edn::Int(8))));
    assert_eq!(
        read_string_with(&format!("#{a} nil"), &config),
        Ok(Edn::Int(7))
    );
    assert_eq!(
        read_string_with(&format!("#{b} nil"), &config),
        Ok(Edn::Int(8))
    );
}
