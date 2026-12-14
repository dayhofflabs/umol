//! `#[derive(FromEdn)]` proc macro for structs and enums.
//!
//! ## Structs
//!
//! The tree reader looks up fields by keyword. The cursor reader converts
//! fields in input order, retaining each recognized value until the map closes.
//!
//! Field key naming: Rust `snake_case` → EDN `kebab-case` by default.
//! Non-skipped fields must have distinct keys within each struct or named variant.
//!
//! ## Container attributes
//!
//! - `#[edn(transparent)]` — single-field struct (named or tuple) delegates
//!   to the inner type's `FromEdn`.
//! - `#[edn(deny_unknown_fields)]` — error on unrecognized map keys in both
//!   `from_edn` and `from_edn_str`.
//! - `#[edn(default)]` — all fields become optional, using
//!   `Default::default()` when missing.
//!
//! ## Field attributes
//!
//! - `#[edn(rename = "key")]` — override the EDN key for this field.
//! - `#[edn(default)]` — use `Default::default()` when this key is missing.
//! - `#[edn(skip)]` — exclude from deserialization; always `Default::default()`.
//!
//! Field rules (first match wins):
//!
//! - `#[edn(skip)]`     → always `Default::default()`, no key matched.
//! - `Option<T>`         → optional, missing key yields `None`.
//! - `#[edn(default)]` (field or container) → missing key yields `Default::default()`.
//! - everything else     → required, missing key is an error.
//!
//! ## Enums
//!
//! Generates an `impl FromEdn<'de>` with both `from_edn` and `from_edn_stream`:
//! - Unit variants from `:variant-name`, `"variant-name"` or `{:variant-name nil}`
//! - Newtype variants from single-key maps: `{:variant-name value}`
//! - Tuple variants from single-key maps with vector values: `{:variant-name [v1 v2]}`
//! - Struct variants from single-key maps with map values: `{:variant-name {:field v}}`
//!
//! Variant naming: Rust `PascalCase` → `kebab-case` by default.
//! Override with `#[edn(rename = "...")]`. Each variant must have a distinct name.

use heck::ToKebabCase;
use proc_macro2::TokenStream as TokenStream2;
use quote::{format_ident, quote};
use syn::{
    Data, DataEnum, DataStruct, DeriveInput, Fields, FieldsNamed, GenericArgument, PathArguments,
    Type,
};

use crate::{check_keys, edn_crate};

pub fn expand(input: DeriveInput) -> Result<TokenStream2, syn::Error> {
    let edn = edn_crate();
    let container = ContainerAttrs::parse(&input.attrs)?;

    if container.transparent {
        return expand_transparent(&input, &edn);
    }

    match &input.data {
        Data::Struct(DataStruct {
            fields: Fields::Named(named),
            ..
        }) => expand_struct(&input.ident, named, &container, &edn),
        Data::Enum(data_enum) => {
            if container.deny_unknown_fields {
                return Err(syn::Error::new_spanned(
                    &input.ident,
                    "deny_unknown_fields is not supported on enums",
                ));
            }
            expand_enum(&input.ident, data_enum, container.default, &edn)
        }
        _ => Err(syn::Error::new_spanned(
            input.ident,
            "FromEdn can only be derived on structs with named fields or enums",
        )),
    }
}

// ---------------------------------------------------------------------------
// Structs
// ---------------------------------------------------------------------------

fn expand_struct(
    struct_name: &syn::Ident,
    fields: &FieldsNamed,
    container: &ContainerAttrs,
    edn: &syn::Ident,
) -> Result<TokenStream2, syn::Error> {
    let fields = parse_fields(fields, container.default)?;
    let stream_fields =
        expand_stream_fields(&fields, container.deny_unknown_fields, quote!(Self), edn);
    let bindings = expand_tree_fields(&fields, container.deny_unknown_fields, edn);
    let setup = container.deny_unknown_fields.then(|| {
        quote! {
            let mut __helper = ::#edn::EdnMapHelper::new(__map);
        }
    });
    let finalize = container
        .deny_unknown_fields
        .then(|| quote! { __helper.finalize()?; });

    let expected_label = format!("{} map", struct_name);

    Ok(quote! {
        impl<'de> ::#edn::FromEdn<'de> for #struct_name {
            fn from_edn(
                edn: &::#edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::#edn::DeError> {
                let __map = match edn {
                    ::#edn::Edn::Map(m) => m,
                    other => {
                        return ::std::result::Result::Err(
                            ::#edn::DeError::TypeMismatch {
                                expected: #expected_label,
                                got: other.kind(),
                                path: ::std::vec::Vec::new(),
                            },
                        );
                    }
                };
                #setup
                let __value = Self { #bindings };
                #finalize
                ::std::result::Result::Ok(__value)
            }

            fn from_edn_stream(
                __de: &mut ::#edn::EdnStreamDeserializer<'de>,
            ) -> ::std::result::Result<Self, ::#edn::EdnError> {
                ::std::result::Result::Ok({ #stream_fields })
            }
        }
    })
}

fn expand_tree_fields(fields: &[FieldInfo], strict: bool, edn: &syn::Ident) -> TokenStream2 {
    let bindings = fields.iter().map(|FieldInfo { ident, key, kind }| {
        let ty = match kind {
            FieldKind::Skip => return quote! { #ident: ::std::default::Default::default() },
            FieldKind::Option(ty) | FieldKind::Defaulted(ty) | FieldKind::Required(ty) => ty,
        };
        let value = if strict {
            quote! { __helper.optional::<#ty>(#key)? }
        } else {
            quote! {
                __map.get_keyword(#key)
                    .map(<#ty as ::#edn::FromEdn<'de>>::from_edn)
                    .transpose()?
            }
        };
        let binding = field_value(kind, key, value, edn);
        quote! { #ident: #binding }
    });
    quote! { #(#bindings),* }
}

fn field_value(kind: &FieldKind, key: &str, value: TokenStream2, edn: &syn::Ident) -> TokenStream2 {
    match kind {
        FieldKind::Option(_) => value,
        FieldKind::Defaulted(_) => quote! { #value.unwrap_or_default() },
        FieldKind::Required(_) => quote! {
            #value.ok_or_else(|| ::#edn::DeError::MissingField {
                key: #key.to_string(),
                path: ::std::vec::Vec::new(),
            })?
        },
        FieldKind::Skip => unreachable!(),
    }
}

fn expand_stream_fields(
    fields: &[FieldInfo],
    strict: bool,
    constructor: TokenStream2,
    edn: &syn::Ident,
) -> TokenStream2 {
    let mut declarations = Vec::new();
    let mut arms = Vec::new();
    let mut bindings = Vec::new();
    for (index, FieldInfo { ident, key, kind }) in fields.iter().enumerate() {
        let ty = match kind {
            FieldKind::Skip => {
                bindings.push(quote! { #ident: ::std::default::Default::default() });
                continue;
            }
            FieldKind::Option(ty) | FieldKind::Defaulted(ty) | FieldKind::Required(ty) => ty,
        };
        let slot = format_ident!("__field_{}", index);
        declarations.push(quote! { let mut #slot = ::std::option::Option::None; });
        arms.push(quote! {
            #key => {
                if #slot.is_some() {
                    return ::std::result::Result::Err(
                        ::#edn::ParseError::DuplicateKey { offset: __offset }.into()
                    );
                }
                #slot = ::std::option::Option::Some(
                    <#ty as ::#edn::FromEdn<'de>>::from_edn_stream(__de)?
                );
            }
        });
        let value = field_value(kind, key, quote!(#slot), edn);
        bindings.push(quote! { #ident: #value });
    }
    let (non_keyword, unknown) = if strict {
        let reject = |key: TokenStream2| {
            quote! {
                return ::std::result::Result::Err(::#edn::DeError::UnknownField {
                    key: #key.to_owned(),
                    path: ::std::vec::Vec::new(),
                }.into())
            }
        };
        (
            reject(quote!(__de.read_value_slice()?)),
            reject(quote!(__key)),
        )
    } else {
        (
            quote! {
                __de.read_skip_value()?;
                __de.read_skip_value()?;
                continue;
            },
            quote! { __de.read_skip_value()? },
        )
    };
    quote! {
        __de.consume_byte(b'{')?;
        #(#declarations)*
        while !__de.try_consume_byte(b'}')? {
            let __offset = __de.position();
            if __de.peek_byte()? != ::std::option::Option::Some(b':') {
                #non_keyword
            }
            match __de.read_keyword_name()? {
                #(#arms)*
                __key => #unknown,
            }
        }
        #constructor { #(#bindings),* }
    }
}

fn expand_enum(
    name: &syn::Ident,
    data: &DataEnum,
    default: bool,
    edn: &syn::Ident,
) -> Result<TokenStream2, syn::Error> {
    let type_name = name.to_string();
    let mut keys = Vec::with_capacity(data.variants.len());
    let mut unit_arms = Vec::new();
    let mut map_arms = Vec::new();
    let mut stream_map_arms = Vec::new();

    for variant in &data.variants {
        let ident = &variant.ident;
        let key = FieldAttrs::parse(&variant.attrs)?
            .rename
            .unwrap_or_else(|| ident.to_string().to_kebab_case());
        let constructor = quote!(Self::#ident);
        let unit = match &variant.fields {
            Fields::Unit => Some(constructor.clone()),
            Fields::Unnamed(fields)
                if fields.unnamed.len() == 1
                    && FieldAttrs::parse(&fields.unnamed[0].attrs)?.skip =>
            {
                Some(quote!(#constructor(::std::default::Default::default())))
            }
            _ => None,
        };
        if let Some(value) = unit {
            unit_arms.push(quote! { #key => ::std::result::Result::Ok(#value), });
            map_arms.push(quote! {
                #key => {
                    if !__val.is_nil() {
                        return ::std::result::Result::Err(::#edn::DeError::TypeMismatch {
                            expected: "nil",
                            got: __val.kind(),
                            path: ::std::vec::Vec::new(),
                        });
                    }
                    ::std::result::Result::Ok(#value)
                }
            });
            stream_map_arms.push(quote! {
                #key => {
                    if __de.peek_byte()? != ::std::option::Option::Some(b'n')
                        || __de.read_value_slice()? != "nil" {
                        return ::std::result::Result::Err(::#edn::DeError::Custom(
                            format!("expected nil for {} variant {}", #type_name, #key),
                        ).into());
                    }
                    #value
                }
            });
        } else {
            match &variant.fields {
                Fields::Unit => unreachable!(),
                Fields::Unnamed(fields) if fields.unnamed.len() == 1 => {
                    let ty = &fields.unnamed[0].ty;
                    map_arms.push(quote! {
                        #key => ::std::result::Result::Ok(#constructor(
                            <#ty as ::#edn::FromEdn<'de>>::from_edn(__val)?
                        )),
                    });
                    stream_map_arms.push(quote! {
                        #key => #constructor(<#ty as ::#edn::FromEdn<'de>>::from_edn_stream(__de)?),
                    });
                }
                Fields::Unnamed(fields) => {
                    let mut tree = Vec::new();
                    let mut stream = Vec::new();
                    let mut count = 0usize;
                    for field in &fields.unnamed {
                        if FieldAttrs::parse(&field.attrs)?.skip {
                            tree.push(quote!(::std::default::Default::default()));
                            stream.push(quote!(::std::default::Default::default()));
                        } else {
                            let ty = &field.ty;
                            tree.push(
                                quote!(<#ty as ::#edn::FromEdn<'de>>::from_edn(&__seq[#count])?),
                            );
                            stream.push(
                                quote!(<#ty as ::#edn::FromEdn<'de>>::from_edn_stream(__de)?),
                            );
                            count += 1;
                        }
                    }
                    map_arms.push(quote! {
                        #key => {
                            let ::#edn::Edn::Vector(__seq) = __val else {
                                return ::std::result::Result::Err(::#edn::DeError::TypeMismatch {
                                    expected: "vector", got: __val.kind(), path: ::std::vec::Vec::new(),
                                });
                            };
                            if __seq.len() != #count {
                                return ::std::result::Result::Err(::#edn::DeError::Custom(
                                    format!("expected {} elements for {} variant {}, got {}",
                                        #count, #type_name, #key, __seq.len()),
                                ));
                            }
                            ::std::result::Result::Ok(#constructor(#(#tree),*))
                        }
                    });
                    stream_map_arms.push(quote! {
                        #key => {
                            __de.consume_byte(b'[')?;
                            let __value = #constructor(#(#stream),*);
                            __de.consume_byte(b']')?;
                            __value
                        }
                    });
                }
                Fields::Named(fields) => {
                    let fields = parse_fields(fields, default)?;
                    let bindings = expand_tree_fields(&fields, false, edn);
                    let read = expand_stream_fields(&fields, false, constructor.clone(), edn);
                    map_arms.push(quote! {
                        #key => {
                            let ::#edn::Edn::Map(__map) = __val else {
                                return ::std::result::Result::Err(::#edn::DeError::TypeMismatch {
                                    expected: "map", got: __val.kind(), path: ::std::vec::Vec::new(),
                                });
                            };
                            ::std::result::Result::Ok(#constructor { #bindings })
                        }
                    });
                    stream_map_arms.push(quote! { #key => { #read }, });
                }
            }
        }
        keys.push((ident, key));
    }
    check_keys(
        "variants",
        keys.iter().map(|(ident, key)| (*ident, key.as_str())),
    )?;
    let has_units = !unit_arms.is_empty();
    let expected = if has_units {
        "keyword, string or single-key map"
    } else {
        "single-key map"
    };
    let unit = quote! {
        match __name {
            #(#unit_arms)*
            _ => ::std::result::Result::Err(::#edn::DeError::Custom(
                format!("unknown {} variant: {:?}", #type_name, __name),
            )),
        }
    };
    let read_unit = has_units.then(|| {
        quote! {
            if let ::std::option::Option::Some(__name) = edn.as_keyword()
                .map(|k| k.as_str()).or_else(|| edn.as_str())
            {
                return #unit;
            }
        }
    });
    let stream_unit = has_units.then(|| {
        quote! {
            if ::std::matches!(__de.peek_byte()?, ::std::option::Option::Some(b':' | b'"')) {
                let __text = __de.read_string_or_keyword()?;
                let __name = __text.as_ref();
                return (#unit).map_err(::#edn::EdnError::De);
            }
        }
    });

    Ok(quote! {
        impl<'de> ::#edn::FromEdn<'de> for #name {
            fn from_edn(
                edn: &::#edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::#edn::DeError> {
                #read_unit
                let ::#edn::Edn::Map(__map) = edn else {
                    return ::std::result::Result::Err(::#edn::DeError::TypeMismatch {
                        expected: #expected,
                        got: edn.kind(),
                        path: ::std::vec::Vec::new(),
                    });
                };
                if __map.len() != 1 {
                    return ::std::result::Result::Err(::#edn::DeError::Custom(
                        format!("expected single-key map for {} variant, got {} keys",
                                #type_name, __map.len()),
                    ));
                }
                let (__key, __val) = __map.iter().next().unwrap();
                let ::#edn::Edn::Keyword(__tag) = __key else {
                    return ::std::result::Result::Err(::#edn::DeError::TypeMismatch {
                        expected: "keyword",
                        got: __key.kind(),
                        path: ::std::vec::Vec::new(),
                    });
                };
                match __tag.as_str() {
                    #(#map_arms)*
                    _ => ::std::result::Result::Err(::#edn::DeError::Custom(
                        format!("unknown {} variant: {:?}", #type_name, __tag.as_str()),
                    )),
                }
            }

            fn from_edn_stream(
                __de: &mut ::#edn::EdnStreamDeserializer<'de>,
            ) -> ::std::result::Result<Self, ::#edn::EdnError> {
                #stream_unit
                __de.consume_byte(b'{')?;
                let __tag = __de.read_keyword_name()?;
                let __value = match __tag {
                    #(#stream_map_arms)*
                    _ => return ::std::result::Result::Err(::#edn::DeError::Custom(
                        format!("unknown {} variant: {:?}", #type_name, __tag),
                    ).into()),
                };
                __de.consume_byte(b'}')?;
                ::std::result::Result::Ok(__value)
            }
        }
    })
}

fn expand_transparent(input: &DeriveInput, edn: &syn::Ident) -> Result<TokenStream2, syn::Error> {
    let name = &input.ident;
    let (field, constructor) = match &input.data {
        Data::Struct(DataStruct {
            fields: Fields::Named(named),
            ..
        }) => {
            if named.named.len() != 1 {
                return Err(syn::Error::new_spanned(
                    name,
                    "transparent requires exactly one field",
                ));
            }
            let field = named.named.first().unwrap();
            let ident = field.ident.as_ref().unwrap();
            (field, quote! { Self { #ident: __inner } })
        }
        Data::Struct(DataStruct {
            fields: Fields::Unnamed(unnamed),
            ..
        }) => {
            if unnamed.unnamed.len() != 1 {
                return Err(syn::Error::new_spanned(
                    name,
                    "transparent requires exactly one field",
                ));
            }
            (unnamed.unnamed.first().unwrap(), quote! { Self(__inner) })
        }
        _ => {
            return Err(syn::Error::new_spanned(
                name,
                "transparent can only be used on single-field structs",
            ));
        }
    };

    let ty = &field.ty;
    let (tree, stream) = if FieldAttrs::parse(&field.attrs)?.skip {
        (
            quote! { ::std::default::Default::default() },
            quote! {{
                __de.read_skip_value()?;
                ::std::default::Default::default()
            }},
        )
    } else {
        (
            quote! { <#ty as ::#edn::FromEdn<'de>>::from_edn(edn)? },
            quote! { <#ty as ::#edn::FromEdn<'de>>::from_edn_stream(__de)? },
        )
    };
    Ok(quote! {
        impl<'de> ::#edn::FromEdn<'de> for #name {
            fn from_edn(
                edn: &::#edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::#edn::DeError> {
                let __inner = #tree;
                ::std::result::Result::Ok(#constructor)
            }

            fn from_edn_stream(
                __de: &mut ::#edn::EdnStreamDeserializer<'de>,
            ) -> ::std::result::Result<Self, ::#edn::EdnError> {
                let __inner = #stream;
                ::std::result::Result::Ok(#constructor)
            }
        }
    })
}

// ---------------------------------------------------------------------------
// Container attributes
// ---------------------------------------------------------------------------

struct ContainerAttrs {
    transparent: bool,
    deny_unknown_fields: bool,
    default: bool,
}

impl ContainerAttrs {
    fn parse(attrs: &[syn::Attribute]) -> Result<Self, syn::Error> {
        let mut transparent = false;
        let mut deny_unknown_fields = false;
        let mut default = false;
        for attr in attrs {
            if !attr.path().is_ident("edn") {
                continue;
            }
            attr.parse_nested_meta(|meta| {
                if meta.path.is_ident("transparent") {
                    transparent = true;
                    Ok(())
                } else if meta.path.is_ident("deny_unknown_fields") {
                    deny_unknown_fields = true;
                    Ok(())
                } else if meta.path.is_ident("default") {
                    default = true;
                    Ok(())
                } else {
                    Err(meta.error("unsupported container #[edn(...)] attribute"))
                }
            })?;
        }
        if transparent && (deny_unknown_fields || default) {
            return Err(syn::Error::new(
                proc_macro2::Span::call_site(),
                "transparent cannot be combined with other container attributes",
            ));
        }
        Ok(ContainerAttrs {
            transparent,
            deny_unknown_fields,
            default,
        })
    }
}

// ---------------------------------------------------------------------------
// Field parsing helpers
// ---------------------------------------------------------------------------

struct FieldInfo {
    ident: syn::Ident,
    key: String,
    kind: FieldKind,
}

enum FieldKind {
    Skip,
    Option(Type),
    Defaulted(Type),
    Required(Type),
}

fn parse_fields(fields: &FieldsNamed, container_default: bool) -> syn::Result<Vec<FieldInfo>> {
    let mut parsed = Vec::with_capacity(fields.named.len());
    for field in &fields.named {
        let ident = field
            .ident
            .clone()
            .ok_or_else(|| syn::Error::new_spanned(field, "field must be named"))?;

        let attrs = FieldAttrs::parse(&field.attrs)?;
        let key = attrs
            .rename
            .unwrap_or_else(|| ident.to_string().to_kebab_case());

        let kind = if attrs.skip {
            FieldKind::Skip
        } else if let Some(inner) = inner_of(&field.ty, "Option") {
            FieldKind::Option(inner.clone())
        } else if attrs.default || container_default {
            FieldKind::Defaulted(field.ty.clone())
        } else {
            FieldKind::Required(field.ty.clone())
        };

        parsed.push(FieldInfo { ident, key, kind });
    }
    check_keys(
        "fields",
        parsed
            .iter()
            .filter(|field| !matches!(field.kind, FieldKind::Skip))
            .map(|field| (&field.ident, field.key.as_str())),
    )?;
    Ok(parsed)
}

struct FieldAttrs {
    rename: Option<String>,
    default: bool,
    skip: bool,
}

impl FieldAttrs {
    fn parse(attrs: &[syn::Attribute]) -> Result<Self, syn::Error> {
        let mut rename = None;
        let mut default = false;
        let mut skip = false;
        for attr in attrs {
            if !attr.path().is_ident("edn") {
                continue;
            }
            attr.parse_nested_meta(|meta| {
                if meta.path.is_ident("rename") {
                    let value: syn::LitStr = meta.value()?.parse()?;
                    rename = Some(value.value());
                    Ok(())
                } else if meta.path.is_ident("default") {
                    default = true;
                    Ok(())
                } else if meta.path.is_ident("skip") {
                    skip = true;
                    Ok(())
                } else if meta.path.is_ident("skip_if") {
                    // skip_if is ser-only, accept silently
                    let _: syn::LitStr = meta.value()?.parse()?;
                    Ok(())
                } else {
                    Err(meta.error("unsupported #[edn(...)] attribute"))
                }
            })?;
        }
        Ok(FieldAttrs {
            rename,
            default,
            skip,
        })
    }
}

/// If `ty` is `Wrapper<T>`, return `T`. Otherwise return `None`.
fn inner_of<'a>(ty: &'a Type, wrapper: &str) -> Option<&'a Type> {
    if let Type::Path(type_path) = ty {
        if let Some(segment) = type_path.path.segments.last() {
            if segment.ident == wrapper {
                if let PathArguments::AngleBracketed(args) = &segment.arguments {
                    if let Some(GenericArgument::Type(inner)) = args.args.first() {
                        return Some(inner);
                    }
                }
            }
        }
    }
    None
}
