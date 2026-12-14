//! Proc macros for `umol-edn`: the `edn!` literal constructor and the
//! `#[derive(FromEdn)]` / `#[derive(ToEdn)]` derives.

mod derive_from_edn;
mod derive_to_edn;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use proc_macro2::{Delimiter, Group, Spacing, Span, TokenStream as TokenStream2, TokenTree};
use quote::{quote, quote_spanned};
use syn::{parse_macro_input, DeriveInput};
use unicode_properties::{GeneralCategory, UnicodeGeneralCategory};

/// Constructs one EDN value from Rust tokens. Use the `macros` feature of
/// `umol-edn` to import this macro. A Rust string literal yields an EDN string.
///
/// Duplicate map keys and set members visible in the tokens are compile errors.
///
/// # Panics
///
/// Construction panics if enabling timestamp or UUID equality makes two
/// otherwise distinct map keys or set members equal.
#[proc_macro]
pub fn edn(input: proc_macro::TokenStream) -> proc_macro::TokenStream {
    expand_edn(input.into())
        .unwrap_or_else(syn::Error::into_compile_error)
        .into()
}

#[proc_macro_derive(FromEdn, attributes(edn))]
pub fn derive_from_edn(input: proc_macro::TokenStream) -> proc_macro::TokenStream {
    let input = parse_macro_input!(input as DeriveInput);
    derive_from_edn::expand(input)
        .unwrap_or_else(syn::Error::into_compile_error)
        .into()
}

#[proc_macro_derive(ToEdn, attributes(edn))]
pub fn derive_to_edn(input: proc_macro::TokenStream) -> proc_macro::TokenStream {
    let input = parse_macro_input!(input as DeriveInput);
    derive_to_edn::expand(input)
        .unwrap_or_else(syn::Error::into_compile_error)
        .into()
}

fn is_keyword_name(name: &str) -> bool {
    let component = |s: &str| {
        let mut number_allowed = false;
        for (i, c) in s.char_indices() {
            let valid = match c {
                '.' | '*' | '+' | '!' | '-' | '_' | '?' | '$' | '%' | '&' | '=' | '<' | '>' => true,
                ':' | '#' => i != 0,
                _ => match c.general_category() {
                    GeneralCategory::UppercaseLetter
                    | GeneralCategory::LowercaseLetter
                    | GeneralCategory::TitlecaseLetter
                    | GeneralCategory::ModifierLetter
                    | GeneralCategory::OtherLetter => true,
                    GeneralCategory::DecimalNumber
                    | GeneralCategory::LetterNumber
                    | GeneralCategory::OtherNumber => number_allowed,
                    GeneralCategory::NonspacingMark | GeneralCategory::SpacingMark => i != 0,
                    _ => false,
                },
            };
            if !valid {
                return false;
            }
            number_allowed = i != 0 || !matches!(c, '+' | '-' | '.');
        }
        !s.is_empty()
    };
    match name.split_once('/') {
        Some((namespace, local)) => component(namespace) && component(local),
        None => component(name),
    }
}

fn check_keys<'a>(
    kind: &str,
    keys: impl Iterator<Item = (&'a syn::Ident, &'a str)>,
) -> syn::Result<()> {
    let mut seen = HashMap::new();
    for (ident, key) in keys {
        if !is_keyword_name(key) {
            return Err(syn::Error::new(
                ident.span(),
                format!("invalid EDN keyword name {key:?} for `{ident}`"),
            ));
        }
        if let Some(first) = seen.insert(key, ident) {
            return Err(syn::Error::new(
                ident.span(),
                format!("{kind} `{first}` and `{ident}` both map to `:{key}`"),
            ));
        }
    }
    Ok(())
}

// Lists and vectors share a key. Collection order matters only for sequences.
#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum LiteralKey {
    Nil,
    Bool(bool),
    Int(i64),
    Float(u64),
    Str(String),
    Keyword(String),
    Symbol(String),
    Sequence(Vec<Self>),
    Map(BTreeMap<Self, Self>),
    Set(BTreeSet<Self>),
    Tagged(String, Box<Self>),
}

impl LiteralKey {
    fn has_builtin_tag(&self) -> bool {
        match self {
            Self::Tagged(tag, value) => {
                matches!(tag.as_str(), "inst" | "uuid") || value.has_builtin_tag()
            }
            Self::Sequence(items) => items.iter().any(Self::has_builtin_tag),
            Self::Map(map) => map
                .iter()
                .any(|(k, v)| k.has_builtin_tag() || v.has_builtin_tag()),
            Self::Set(set) => set.iter().any(Self::has_builtin_tag),
            _ => false,
        }
    }
}

struct Literal {
    span: Span,
    key: LiteralKey,
    code: TokenStream2,
}

fn expand_edn(input: TokenStream2) -> syn::Result<TokenStream2> {
    let input = input.into_iter().collect::<Vec<_>>();
    let mut tokens = input.as_slice();
    let value = parse_value(&mut tokens)?
        .ok_or_else(|| syn::Error::new(Span::call_site(), "expected one EDN value"))?;
    if let Some(extra) = parse_value(&mut tokens)? {
        return Err(syn::Error::new(extra.span, "unexpected trailing EDN value"));
    }
    Ok(value.code)
}

fn parse_value(tokens: &mut &[TokenTree]) -> syn::Result<Option<Literal>> {
    while let Some((first, rest)) = tokens.split_first() {
        let span = first.span();
        let (key, code) = match first {
            TokenTree::Punct(p) if p.as_char() == ',' => {
                *tokens = rest;
                continue;
            }
            TokenTree::Punct(p) if p.as_char() == '#' => {
                *tokens = rest;
                if matches!(rest.first(), Some(TokenTree::Ident(id)) if id == "_") {
                    *tokens = &rest[1..];
                    parse_value(tokens)?
                        .ok_or_else(|| syn::Error::new(span, "missing value after #_"))?;
                    continue;
                }
                parse_hash(tokens, span)?
            }
            TokenTree::Punct(p) if p.as_char() == ':' => {
                *tokens = rest;
                let name = parse_name(tokens, span)?;
                let code = quote! { ::umol_edn::Edn::keyword(#name) };
                (LiteralKey::Keyword(name), code)
            }
            TokenTree::Punct(p) if p.as_char() == '/' => {
                *tokens = rest;
                (
                    LiteralKey::Symbol("/".into()),
                    quote! { ::umol_edn::Edn::symbol("/") },
                )
            }
            TokenTree::Punct(p) if matches!(p.as_char(), '+' | '-') && starts_number(rest) => {
                *tokens = &rest[1..];
                parse_number(&format!("{p}{}", rest[0]), span)?
            }
            TokenTree::Literal(lit) => {
                *tokens = rest;
                let text = lit.to_string();
                if text.starts_with(|c: char| c.is_ascii_digit()) {
                    parse_number(&text, span)?
                } else {
                    let string = syn::parse2::<syn::LitStr>(quote! { #lit })?;
                    if !string.suffix().is_empty() {
                        return Err(syn::Error::new(span, "unexpected string suffix"));
                    }
                    (
                        LiteralKey::Str(string.value()),
                        quote! { ::umol_edn::Edn::string(#lit) },
                    )
                }
            }
            TokenTree::Group(group) => {
                *tokens = rest;
                parse_group(group, false)?
            }
            TokenTree::Ident(_) | TokenTree::Punct(_) => {
                let name = parse_name(tokens, span)?;
                match name.as_str() {
                    "nil" => (LiteralKey::Nil, quote! { ::umol_edn::Edn::Nil }),
                    "true" | "false" => {
                        let value = name == "true";
                        (
                            LiteralKey::Bool(value),
                            quote! { ::umol_edn::Edn::Bool(#value) },
                        )
                    }
                    _ => {
                        let code = quote! { ::umol_edn::Edn::symbol(#name) };
                        (LiteralKey::Symbol(name), code)
                    }
                }
            }
        };
        return Ok(Some(Literal { span, key, code }));
    }
    Ok(None)
}

fn starts_number(tokens: &[TokenTree]) -> bool {
    let Some(TokenTree::Literal(lit)) = tokens.first() else {
        return false;
    };
    lit.to_string().starts_with(|c: char| c.is_ascii_digit())
}

fn parse_number(text: &str, span: Span) -> syn::Result<(LiteralKey, TokenStream2)> {
    let invalid = || syn::Error::new(span, format!("invalid EDN number {text}"));
    let unsigned = text.trim_start_matches(['+', '-']);
    if matches!(unsigned.as_bytes(), [b'0', b'0'..=b'9', ..]) || unsigned.ends_with('.') {
        return Err(invalid());
    }
    if text.contains(['.', 'e', 'E']) {
        let n: f64 = text.parse().map_err(|_| invalid())?;
        if !n.is_finite() {
            return Err(invalid());
        }
        Ok((
            LiteralKey::Float(n.to_bits()),
            quote! { ::umol_edn::Edn::Float(#n) },
        ))
    } else {
        let n: i64 = text.parse().map_err(|_| invalid())?;
        Ok((LiteralKey::Int(n), quote! { ::umol_edn::Edn::Int(#n) }))
    }
}

fn parse_name(tokens: &mut &[TokenTree], span: Span) -> syn::Result<String> {
    let mut name = name_component(tokens);
    if matches!(tokens.first(), Some(TokenTree::Punct(p)) if p.as_char() == '/') {
        *tokens = &tokens[1..];
        name.push('/');
        name += &name_component(tokens);
    }
    let local = name.rsplit('/').next().unwrap();
    if !is_keyword_name(&name) || (matches!(local, "." | "+" | "-") && starts_number(tokens)) {
        return Err(syn::Error::new(span, "invalid EDN identifier"));
    }
    Ok(name)
}

fn name_component(tokens: &mut &[TokenTree]) -> String {
    let mut name = String::new();
    while let Some((TokenTree::Punct(p), rest)) = tokens.split_first() {
        if !".*+!-_?$%&=<>".contains(p.as_char()) {
            break;
        }
        name.push(p.as_char());
        *tokens = rest;
        if p.spacing() == Spacing::Alone {
            break;
        }
    }
    if name.len() > 1 {
        return name;
    }
    if let Some((TokenTree::Ident(id), rest)) = tokens.split_first() {
        name += &id.to_string();
        *tokens = rest;
        while let [TokenTree::Punct(p), TokenTree::Ident(id), rest @ ..] = *tokens {
            if p.as_char() != '-' {
                break;
            }
            name.push('-');
            name += &id.to_string();
            *tokens = rest;
        }
    }
    name
}

fn parse_hash(tokens: &mut &[TokenTree], span: Span) -> syn::Result<(LiteralKey, TokenStream2)> {
    if let Some((TokenTree::Group(group), rest)) = tokens.split_first() {
        if group.delimiter() == Delimiter::Brace {
            *tokens = rest;
            return parse_group(group, true);
        }
    }
    let tag = parse_name(tokens, span)?;
    if !tag.starts_with(char::is_alphabetic) {
        return Err(syn::Error::new(span, "EDN tag must start with a letter"));
    }
    let value =
        parse_value(tokens)?.ok_or_else(|| syn::Error::new(span, "missing EDN tag value"))?;
    let inner = value.code;
    let code = quote! {
        ::umol_edn::Edn::Tagged(::std::borrow::Cow::Borrowed(#tag), ::std::boxed::Box::new(#inner))
    };
    Ok((LiteralKey::Tagged(tag, Box::new(value.key)), code))
}

fn parse_group(group: &Group, set: bool) -> syn::Result<(LiteralKey, TokenStream2)> {
    let input = group.stream().into_iter().collect::<Vec<_>>();
    let mut tokens = input.as_slice();
    match group.delimiter() {
        Delimiter::Bracket | Delimiter::Parenthesis => {
            let mut keys = Vec::new();
            let mut elems = Vec::new();
            while let Some(item) = parse_value(&mut tokens)? {
                keys.push(item.key);
                elems.push(item.code);
            }
            let code = if group.delimiter() == Delimiter::Bracket {
                quote! { ::umol_edn::Edn::Vector(::std::vec![#(#elems),*].into()) }
            } else {
                quote! { ::umol_edn::Edn::List(::std::vec![#(#elems),*].into()) }
            };
            Ok((LiteralKey::Sequence(keys), code))
        }
        Delimiter::Brace if set => {
            let mut keys = BTreeSet::new();
            let mut elems = Vec::new();
            while let Some(item) = parse_value(&mut tokens)? {
                let check = !keys.is_empty() && item.key.has_builtin_tag();
                if !keys.insert(item.key) {
                    return Err(syn::Error::new(item.span, "duplicate EDN set member"));
                }
                let code = item.code;
                let insert = quote! { set.insert(#code) };
                elems.push(if check {
                    let message = format!("duplicate EDN set member at entry {}", keys.len());
                    quote_spanned! {item.span=> ::core::assert!(#insert, #message); }
                } else {
                    quote! { #insert; }
                });
            }
            Ok((
                LiteralKey::Set(keys),
                quote! {{
                    let mut set = ::umol_edn::EdnSet::new();
                    #(#elems)*
                    ::umol_edn::Edn::Set(set)
                }},
            ))
        }
        Delimiter::Brace => parse_map(&mut tokens),
        Delimiter::None => Err(syn::Error::new(group.span(), "unexpected token group")),
    }
}

fn parse_map(tokens: &mut &[TokenTree]) -> syn::Result<(LiteralKey, TokenStream2)> {
    let mut keys = BTreeMap::new();
    let mut pairs = Vec::new();
    while let Some(entry) = parse_value(tokens)? {
        let value = parse_value(tokens)?
            .ok_or_else(|| syn::Error::new(entry.span, "missing EDN map value"))?;
        let check = !keys.is_empty() && entry.key.has_builtin_tag();
        if keys.insert(entry.key, value.key).is_some() {
            return Err(syn::Error::new(entry.span, "duplicate EDN map key"));
        }
        let key = entry.code;
        let value = value.code;
        let insert = quote! { map.insert(#key, #value) };
        pairs.push(if check {
            let message = format!("duplicate EDN map key at entry {}", keys.len());
            quote_spanned! {entry.span=> ::core::assert!(#insert.is_none(), #message); }
        } else {
            quote! { #insert; }
        });
    }
    let len = pairs.len();
    Ok((
        LiteralKey::Map(keys),
        quote! {{
            let mut map = ::umol_edn::EdnMap::with_capacity(#len);
            #(#pairs)*
            ::umol_edn::Edn::Map(map)
        }},
    ))
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use syn::DeriveInput;

    use super::{derive_from_edn, derive_to_edn, expand_edn, is_keyword_name};

    #[rstest]
    #[case::qualified("app/é", true)]
    #[case::marks("कि/e\u{301}", true)]
    #[case::numbers("H₂O/αⅣ", true)]
    #[case::punctuation(".*+!-_?$%&=<>:#", true)]
    #[case::empty("", false)]
    #[case::prefix(":x", false)]
    #[case::slash("/", false)]
    #[case::empty_namespace("/y", false)]
    #[case::empty_local("x/", false)]
    #[case::two_slashes("x/y/z", false)]
    #[case::numeric_local("id/1", false)]
    #[case::signed_number("id/+Ⅳ", false)]
    #[case::dot_number(".₂", false)]
    #[case::initial_mark("id/\u{301}a", false)]
    #[case::enclosing_mark("x\u{20dd}", false)]
    #[case::comment("x;ignored", false)]
    #[case::separator("x,", false)]
    fn test_is_keyword_name(#[case] name: &str, #[case] expected: bool) {
        assert_eq!(is_keyword_name(name), expected);
    }

    #[rstest]
    #[case::empty("", "expected one EDN value")]
    #[case::discard_only("#_ 1", "expected one EDN value")]
    #[case::trailing("1 2", "unexpected trailing EDN value")]
    #[case::after_discard("1 #_ 2 3", "unexpected trailing EDN value")]
    #[case::incomplete("1 #_", "missing value after #_")]
    #[case::nested("[#_ #_ 1]", "missing value after #_")]
    #[case::key("{:n #_ 1}", "missing EDN map value")]
    #[case::tag("#app/n #_ 1", "missing EDN tag value")]
    #[case::number(":0", "invalid EDN identifier")]
    #[case::local("[:app/1]", "invalid EDN identifier")]
    #[case::signed("[:app/-2]", "invalid EDN identifier")]
    #[case::start("[:Ⅳ]", "invalid EDN identifier")]
    #[case::tag_start("#+ns/t 3", "EDN tag must start with a letter")]
    #[case::leading_zero("00", "invalid EDN number 00")]
    #[case::overflow("1e999", "invalid EDN number 1e999")]
    #[case::keyword("{:x 1 :x 2}", "duplicate EDN map key")]
    #[case::discard("#_ {:n 1 :n 2} 3", "duplicate EDN map key")]
    #[case::sequence("{[1] 2 (1) 3}", "duplicate EDN map key")]
    #[case::tagged(r#"{#inst "s" 1 #inst "s" 2}"#, "duplicate EDN map key")]
    #[case::strings(r#"#{"a" "\x61"}"#, "duplicate EDN set member")]
    #[case::float("#{1e0 1.0}", "duplicate EDN set member")]
    #[case::maps("#{{:a 1 :b [2]} {:b (2) :a 1}}", "duplicate EDN set member")]
    #[case::sets("#{#{1 2} #{2 1}}", "duplicate EDN set member")]
    fn test_expand_edn_error(#[case] input: &str, #[case] expected: &str) {
        let error = expand_edn(input.parse().unwrap()).unwrap_err();
        assert_eq!(error.to_string(), expected);
    }

    #[rstest]
    #[case::field_name("struct Row { _1: i64 }", r#"invalid EDN keyword name "1" for `_1`"#)]
    #[case::variant_name("enum Data { _1 }", r#"invalid EDN keyword name "1" for `_1`"#)]
    #[case::field_rename(
        r#"struct Row { #[edn(rename = "bad key")] count: Option<i64> }"#,
        r#"invalid EDN keyword name "bad key" for `count`"#
    )]
    #[case::variant_rename(
        r#"enum Data { #[edn(rename = "id/1")] Item(i64) }"#,
        r#"invalid EDN keyword name "id/1" for `Item`"#
    )]
    #[case::variant_field_rename(
        r#"enum Data { Row { #[edn(rename = ":n", skip_if = "is_zero")] count: i64 } }"#,
        r#"invalid EDN keyword name ":n" for `count`"#
    )]
    #[case::rename(
        r#"struct Row { n: i64, #[edn(rename = "n")] count: i64 }"#,
        "fields `n` and `count` both map to `:n`"
    )]
    #[case::kebab_case(
        "struct Row { batch_id: i64, batch__id: i64 }",
        "fields `batch_id` and `batch__id` both map to `:batch-id`"
    )]
    #[case::conditional(
        r#"struct Row { n: Option<i64>, #[edn(rename = "n", skip_if = "is_zero")] count: i64 }"#,
        "fields `n` and `count` both map to `:n`"
    )]
    #[case::variant_fields(
        r#"enum Data { Row { #[edn(rename = "item-id")] id: i64, item_id: i64 } }"#,
        "fields `id` and `item_id` both map to `:item-id`"
    )]
    #[case::units(
        r#"enum Color { Red, #[edn(rename = "red")] Crimson }"#,
        "variants `Red` and `Crimson` both map to `:red`"
    )]
    #[case::mixed(
        r#"enum Value { Red, #[edn(rename = "red")] Count(i64) }"#,
        "variants `Red` and `Count` both map to `:red`"
    )]
    #[case::data(
        r#"enum Data { #[edn(rename = "row")] Entry { n: i64 }, Row(i64, i64) }"#,
        "variants `Entry` and `Row` both map to `:row`"
    )]
    #[case::initials(
        "enum Format { HttpStatus, HTTPStatus }",
        "variants `HttpStatus` and `HTTPStatus` both map to `:http-status`"
    )]
    fn test_expand_error(#[case] input: &str, #[case] expected: &str) {
        let item = syn::parse_str::<DeriveInput>(input).unwrap();
        assert_eq!(
            derive_from_edn::expand(item.clone())
                .unwrap_err()
                .to_string(),
            expected
        );
        assert_eq!(
            derive_to_edn::expand(item).unwrap_err().to_string(),
            expected
        );
    }
}
