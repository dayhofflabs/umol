//! Content-independent EDN serialization helpers shared across the DSL boundary types.

use std::borrow::Cow;
use std::fmt::Display;
use std::str::FromStr;

use smallvec::SmallVec;
use umol_edn::{
    DeError, Edn, EdnError, EdnKeyword, EdnMap, EdnStreamDeserializer, FromEdn, ParseError,
};

use super::refs::AtomRef;

pub(super) fn eof_err() -> EdnError {
    DeError::Custom("unexpected end of input".into()).into()
}

pub(super) fn two_atom_refs(
    atoms: Vec<AtomRef>,
    entry: &'static str,
) -> Result<[AtomRef; 2], DeError> {
    atoms.try_into().map_err(|v: Vec<AtomRef>| {
        DeError::Custom(format!(
            "{entry} :atoms must have exactly 2 atoms, got {}",
            v.len()
        ))
    })
}

/// The `:atoms` key of an entry / structural map as exactly two atom refs (bond, noncovalent).
pub(super) fn atoms_pair(m: &EdnMap<'_>, context: &'static str) -> Result<[AtomRef; 2], DeError> {
    let atoms = parse_vec(required_key(m, "atoms", context)?, ":atoms", |e| {
        AtomRef::from_edn(e)
    })?;
    two_atom_refs(atoms, context)
}

/// The `:atoms` key of an entry / structural map as a vector of atom refs (aromatic, multicenter).
pub(super) fn atoms_vec(m: &EdnMap<'_>, context: &'static str) -> Result<Vec<AtomRef>, DeError> {
    parse_vec(required_key(m, "atoms", context)?, ":atoms", |e| {
        AtomRef::from_edn(e)
    })
}

pub(super) fn required_key<'e>(
    m: &'e EdnMap<'e>,
    key: &'static str,
    context: &'static str,
) -> Result<&'e Edn<'e>, DeError> {
    m.get_keyword(key).ok_or_else(|| DeError::MissingField {
        key: key.to_string(),
        path: vec![context.into()],
    })
}

pub(super) fn optional_id_keyword(m: &EdnMap<'_>) -> Result<Option<String>, DeError> {
    match m.get_keyword("id") {
        Some(Edn::Keyword(k)) => Ok(Some(k.as_str().to_string())),
        Some(other) => Err(DeError::TypeMismatch {
            expected: "keyword",
            got: other.kind(),
            path: vec![":id".into()],
        }),
        None => Ok(None),
    }
}

/// The two elements of a `[left right]` vector.
pub(super) fn pair<'a, 'de>(
    edn: &'a Edn<'de>,
    context: &'static str,
) -> Result<(&'a Edn<'de>, &'a Edn<'de>), DeError> {
    if let Edn::Vector(v) = edn {
        if v.len() == 2 {
            return Ok((&v[0], &v[1]));
        }
    }
    Err(DeError::Custom(format!("{context} expects [left right]")))
}

pub(super) fn missing(key: &str, context: &'static str) -> EdnError {
    DeError::MissingField {
        key: key.to_string(),
        path: vec![context.into()],
    }
    .into()
}

pub(super) fn unexpected_byte_kind(b: u8) -> &'static str {
    match b {
        b'"' => "string",
        b':' => "keyword",
        b'[' => "vector",
        b'{' => "map",
        b'0'..=b'9' | b'-' | b'+' => "number",
        _ => "token",
    }
}

pub(crate) fn single_key_map(key: &str, value: Edn<'static>) -> Edn<'static> {
    let mut m = EdnMap::with_capacity(1);
    m.insert(Edn::Keyword(EdnKeyword::owned(key.into())), value);
    Edn::Map(m)
}

/// The entity reader consumes one value even when conversion fails.
/// Check trailing syntax before returning a conversion error.
pub(super) fn read_entity<'de, T>(
    input: &'de str,
    read: impl FnOnce(&mut EdnStreamDeserializer<'de>) -> Result<T, EdnError>,
) -> Result<T, EdnError> {
    let mut de = EdnStreamDeserializer::new(input);
    let result = read(&mut de);
    if !matches!(result, Err(EdnError::Parse(_))) {
        de.expect_eof()?;
    }
    result
}

pub(super) fn read_subgrammar_or_keyword<T: FromStr>(
    de: &mut EdnStreamDeserializer<'_>,
    grammar: &'static str,
    expected: &'static str,
    expand: impl FnOnce(&str) -> Option<&'static str>,
) -> Result<T, EdnError>
where
    T::Err: Display,
{
    match de.peek_byte()? {
        Some(b'"') => de.read_subgrammar(grammar),
        Some(b':') => {
            let name = de.read_keyword_name()?;
            let text = expand(name.as_ref())
                .ok_or_else(|| DeError::Custom(format!("unknown {grammar} keyword :{name}")))?;
            text.parse()
                .map_err(|e| DeError::subgrammar(grammar, e).into())
        }
        _ => Err(DeError::TypeMismatch {
            expected,
            got: de.read_value()?.kind(),
            path: Vec::new(),
        }
        .into()),
    }
}

pub(super) fn read_vec<T>(
    de: &mut EdnStreamDeserializer<'_>,
    mut read_element: impl FnMut(&mut EdnStreamDeserializer<'_>) -> Result<T, EdnError>,
) -> Result<Vec<T>, EdnError> {
    de.consume_byte(b'[')?;
    let mut out = Vec::new();
    loop {
        if de.try_consume_byte(b']')? {
            break;
        }
        out.push(read_element(de)?);
    }
    Ok(out)
}

pub(super) fn read_map<'de>(
    de: &mut EdnStreamDeserializer<'de>,
    mut on_entry: impl FnMut(&mut EdnStreamDeserializer<'de>, &str) -> Result<(), EdnError>,
) -> Result<(), EdnError> {
    de.consume_byte(b'{')?;
    let mut keys = SmallVec::<[Cow<'de, str>; 16]>::new();
    loop {
        if de.try_consume_byte(b'}')? {
            break;
        }
        let offset = de.position();
        let key = de.read_keyword_name()?;
        if keys.contains(&key) {
            de.read_skip_value()?;
            return Err(ParseError::DuplicateKey { offset }.into());
        }
        on_entry(de, key.as_ref())?;
        keys.push(key);
    }
    Ok(())
}

pub(super) fn read_edn_map_keys(
    map: &EdnMap<'_>,
    allowed: &[&str],
    context: &'static str,
) -> Result<(), DeError> {
    for (key, _) in map.iter() {
        let Edn::Keyword(key) = key else {
            return Err(DeError::TypeMismatch {
                expected: "keyword key",
                got: key.kind(),
                path: vec![context.into()],
            });
        };
        if !allowed.contains(&key.as_str()) {
            return Err(DeError::UnknownField {
                key: key.as_str().to_string(),
                path: vec![context.into()],
            });
        }
    }
    Ok(())
}

/// Consume `{:key value}` as a single-key map, returning the key and
/// leaving the stream positioned at the opening-map byte (caller has already
/// read the value). Errors if the map contains more than one key.
pub(super) fn read_single_key_map_header(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<String, EdnError> {
    de.consume_byte(b'{')?;
    Ok(de.read_keyword_name()?.into_owned())
}

pub(super) fn consume_single_key_map_close(
    de: &mut EdnStreamDeserializer<'_>,
    context: &'static str,
) -> Result<(), EdnError> {
    if !de.try_consume_byte(b'}')? {
        return Err(DeError::Custom(format!("{} must have exactly one key", context)).into());
    }
    Ok(())
}

pub(super) fn parse_vec<T>(
    edn: &Edn<'_>,
    context: &'static str,
    f: impl FnMut(&Edn<'_>) -> Result<T, DeError>,
) -> Result<Vec<T>, DeError> {
    let Edn::Vector(v) = edn else {
        return Err(DeError::TypeMismatch {
            expected: "vector",
            got: edn.kind(),
            path: vec![context.into()],
        });
    };
    v.iter().map(f).collect()
}

pub(super) fn parse_single_key_map<'a, 'de>(
    edn: &'a Edn<'de>,
    context: &'static str,
) -> Result<(&'a str, &'a Edn<'de>), DeError> {
    let Edn::Map(m) = edn else {
        return Err(DeError::TypeMismatch {
            expected: "single-key map",
            got: edn.kind(),
            path: vec![context.into()],
        });
    };
    if m.len() != 1 {
        return Err(DeError::Custom(format!(
            "{context} must have exactly one key, got {}",
            m.len()
        )));
    }
    let (k, v) = m.iter().next().unwrap();
    let Edn::Keyword(key) = k else {
        return Err(DeError::TypeMismatch {
            expected: "keyword key",
            got: k.kind(),
            path: vec![context.into()],
        });
    };
    Ok((key.as_str(), v))
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_edn::read_string;

    use super::*;

    #[rstest]
    #[case::absent("{:atoms [0 1]}", None)]
    #[case::valid("{:id :bond-1 :atoms [0 1]}", Some("bond-1".to_string()))]
    fn test_optional_id_keyword(#[case] input: &str, #[case] expected: Option<String>) {
        let Edn::Map(map) = read_string(input).unwrap() else {
            panic!("expected map");
        };

        assert_eq!(optional_id_keyword(&map).unwrap(), expected);
    }

    #[rstest]
    #[case::string(
        r#"{:id "bond-1"}"#,
        DeError::TypeMismatch {
            expected: "keyword",
            got: "string",
            path: vec![":id".into()],
        }
    )]
    #[case::integer(
        "{:id 1}",
        DeError::TypeMismatch {
            expected: "keyword",
            got: "int",
            path: vec![":id".into()],
        }
    )]
    fn test_optional_id_keyword_error(#[case] input: &str, #[case] expected: DeError) {
        let Edn::Map(map) = read_string(input).unwrap() else {
            panic!("expected map");
        };

        assert_eq!(optional_id_keyword(&map).unwrap_err(), expected);
    }

    #[rstest]
    #[case::comments("{,:x 3 ;é\r#_ :x :y 5 #_ 7}")]
    #[case::discards("{:x #_ 7 3 #_ #_ :y :x :y 5}")]
    fn test_read_map(#[case] input: &str) {
        let mut de = EdnStreamDeserializer::new(input);
        let mut pairs = Vec::new();
        read_map(&mut de, |de, key| {
            pairs.push((key.to_owned(), de.read_i64()?));
            Ok(())
        })
        .unwrap();
        assert_eq!(pairs, [("x".to_owned(), 3), ("y".to_owned(), 5)]);
        assert_eq!(de.position(), input.len());
    }

    #[rstest]
    #[case::duplicate("{:n 1 :n [1 #_ 3]}", ParseError::DuplicateKey { offset: 6 })]
    #[case::nested("{:n 1 :n {:x 1 :x 2}}", ParseError::DuplicateKey { offset: 15 })]
    #[case::missing("{:n 1 :n}", ParseError::UnexpectedToken { offset: 8, found: '}' })]
    #[case::discard("{:n 1 :n #_ 2}", ParseError::UnexpectedToken { offset: 13, found: '}' })]
    #[case::escape(r#"{:n 1 :n "\q"}"#, ParseError::InvalidEscape { offset: 10 })]
    fn test_read_map_error(#[case] input: &str, #[case] error: ParseError) {
        let expected = EdnError::Parse(error);
        assert_eq!(read_string(input), Err(expected.clone()));
        let mut de = EdnStreamDeserializer::new(input);
        let mut values = Vec::new();
        let result = read_map(&mut de, |de, _| {
            values.push(de.read_i64()?);
            Ok(())
        });
        assert_eq!(result, Err(expected));
        assert_eq!(values, [1]);
    }
}
