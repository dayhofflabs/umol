//! `#[derive(ToEdn)]` proc macro for structs and enums.
//!
//! ## Structs
//!
//! Generates an `impl ToEdn` that builds an `EdnMap` from each field.
//!
//! Field key naming: Rust `snake_case` → EDN `kebab-case` by default.
//! Non-skipped fields must have distinct keys within each struct or named variant.
//!
//! ## Container attributes
//!
//! - `#[edn(transparent)]` — single-field struct (named or tuple) delegates
//!   to the inner type's `ToEdn`.
//!
//! ## Field attributes
//!
//! - `#[edn(rename = "key")]` — override the EDN key for this field.
//! - `#[edn(skip)]` — exclude from serialization entirely.
//! - `#[edn(skip_if = "path::to::fn")]` — omit when the predicate returns
//!   true. The predicate receives `&FieldType`.
//!
//! Serialization rules (first match wins):
//!
//! - `#[edn(skip)]`      → never emitted.
//! - `#[edn(skip_if)]`   → emitted unless the predicate returns true.
//! - `Option<T>`          → emitted when `Some`, omitted when `None`.
//! - everything else      → always emitted.
//!
//! ## Enums
//!
//! Generates an `impl ToEdn` that serializes:
//! - Unit variants as EDN keywords: `:variant-name`
//! - Newtype variants as single-key maps: `{:variant-name value}`
//! - Tuple variants as single-key maps with vector values: `{:variant-name [v1 v2]}`
//! - Struct variants as single-key maps with map values: `{:variant-name {:field v}}`
//!
//! Variant naming: Rust `PascalCase` → `kebab-case` by default.
//! Override with `#[edn(rename = "...")]`. Each variant must have a distinct name.

use heck::ToKebabCase;
use proc_macro2::{Span, TokenStream as TokenStream2};
use quote::{format_ident, quote, quote_spanned};
use syn::{
    Data, DataEnum, DataStruct, DeriveInput, Fields, FieldsNamed, GenericArgument, PathArguments,
    Type,
};

use crate::{check_keys, edn_crate};

pub fn expand(input: DeriveInput) -> Result<TokenStream2, syn::Error> {
    let edn = edn_crate();
    if has_container_attr(&input.attrs, "transparent") {
        return expand_transparent(&input, &edn);
    }

    match &input.data {
        Data::Struct(DataStruct {
            fields: Fields::Named(named),
            ..
        }) => expand_struct(&input.ident, named, &edn),
        Data::Enum(data_enum) => expand_enum(&input.ident, data_enum, &edn),
        _ => Err(syn::Error::new_spanned(
            input.ident,
            "ToEdn can only be derived on structs with named fields or enums",
        )),
    }
}

// Structs
fn expand_struct(
    struct_name: &syn::Ident,
    fields: &FieldsNamed,
    edn: &syn::Ident,
) -> Result<TokenStream2, syn::Error> {
    let fields = parse_fields(fields)?;
    let len = fields.len();
    let map = syn::Ident::new("m", Span::mixed_site());
    let inserts = fields.iter().map(|field| {
        let ident = &field.ident;
        field.expand_insert(&map, quote! { &self.#ident }, edn)
    });

    Ok(quote! {
        impl ::#edn::ToEdn for #struct_name {
            fn to_edn(&self) -> ::#edn::Edn<'static> {
                let mut #map = ::#edn::EdnMap::with_capacity(#len);
                #(#inserts)*
                ::#edn::Edn::Map(#map)
            }
        }
    })
}

// Enums
fn expand_enum(
    name: &syn::Ident,
    data: &DataEnum,
    edn: &syn::Ident,
) -> Result<TokenStream2, syn::Error> {
    let span = Span::mixed_site();
    let mut arms = Vec::new();
    let mut keys = Vec::with_capacity(data.variants.len());

    for variant in &data.variants {
        let ident = &variant.ident;
        let rename = FieldAttrs::parse(&variant.attrs)?.rename;
        let key = rename.unwrap_or_else(|| ident.to_string().to_kebab_case());

        let arm = match &variant.fields {
            Fields::Unit => {
                quote! {
                    #name::#ident => ::#edn::Edn::keyword(#key),
                }
            }
            Fields::Unnamed(fields)
                if fields.unnamed.len() == 1
                    && FieldAttrs::parse(&fields.unnamed[0].attrs)?.skip =>
            {
                quote! { Self::#ident(_) => ::#edn::Edn::keyword(#key), }
            }
            Fields::Unnamed(fields) if fields.unnamed.len() == 1 => {
                quote_spanned! {span=>
                    #name::#ident(__field_0) => {
                        let mut __m = ::#edn::EdnMap::with_capacity(1);
                        __m.insert(
                            ::#edn::Edn::keyword(#key),
                            ::#edn::ToEdn::to_edn(__field_0),
                        );
                        ::#edn::Edn::Map(__m)
                    }
                }
            }
            Fields::Unnamed(fields) => {
                let mut field_refs = Vec::new();
                let mut field_edns = Vec::new();
                for (index, field) in fields.unnamed.iter().enumerate() {
                    if FieldAttrs::parse(&field.attrs)?.skip {
                        field_refs.push(quote! { _ });
                    } else {
                        let binding = format_ident!("__field_{index}", span = span);
                        field_refs.push(quote! { #binding });
                        field_edns.push(quote! { ::#edn::ToEdn::to_edn(#binding) });
                    }
                }
                quote_spanned! {span=>
                    #name::#ident(#(#field_refs),*) => {
                        let mut __m = ::#edn::EdnMap::with_capacity(1);
                        __m.insert(
                            ::#edn::Edn::keyword(#key),
                            ::#edn::Edn::Vector(
                                vec![#(#field_edns),*].into(),
                            ),
                        );
                        ::#edn::Edn::Map(__m)
                    }
                }
            }
            Fields::Named(fields) => {
                let fields = parse_fields(fields)?;
                let inner = syn::Ident::new("__inner", span);
                let mut field_refs = Vec::new();
                let mut field_inserts = Vec::new();
                let field_count = fields.len();

                for (index, field) in fields.iter().enumerate() {
                    let field_ident = &field.ident;
                    if matches!(field.ser, FieldSer::Skip) {
                        field_refs.push(quote! { #field_ident: _ });
                    } else {
                        let binding = format_ident!("__field_{index}", span = span);
                        field_refs.push(quote! { #field_ident: #binding });
                        field_inserts.push(field.expand_insert(&inner, quote! { #binding }, edn));
                    }
                }

                quote_spanned! {span=>
                    #name::#ident { #(#field_refs),* } => {
                        let mut #inner = ::#edn::EdnMap::with_capacity(#field_count);
                        #(#field_inserts)*
                        let mut __m = ::#edn::EdnMap::with_capacity(1);
                        __m.insert(
                            ::#edn::Edn::keyword(#key),
                            ::#edn::Edn::Map(#inner),
                        );
                        ::#edn::Edn::Map(__m)
                    }
                }
            }
        };

        arms.push(arm);
        keys.push((ident, key));
    }
    check_keys(
        "variants",
        keys.iter().map(|(ident, key)| (*ident, key.as_str())),
    )?;

    Ok(quote! {
        impl ::#edn::ToEdn for #name {
            fn to_edn(&self) -> ::#edn::Edn<'static> {
                match self {
                    #(#arms)*
                }
            }
        }
    })
}

// Transparent structs
fn expand_transparent(input: &DeriveInput, edn: &syn::Ident) -> Result<TokenStream2, syn::Error> {
    let name = &input.ident;
    let (field, accessor) = match &input.data {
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
            let field = &named.named[0];
            let ident = field.ident.as_ref().unwrap();
            (field, quote! { &self.#ident })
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
            (&unnamed.unnamed[0], quote! { &self.0 })
        }
        _ => {
            return Err(syn::Error::new_spanned(
                name,
                "transparent can only be used on single-field structs",
            ));
        }
    };

    let value = if FieldAttrs::parse(&field.attrs)?.skip {
        quote! { ::#edn::Edn::Nil }
    } else {
        quote! { ::#edn::ToEdn::to_edn(#accessor) }
    };
    Ok(quote! {
        impl ::#edn::ToEdn for #name {
            fn to_edn(&self) -> ::#edn::Edn<'static> {
                #value
            }
        }
    })
}

fn has_container_attr(attrs: &[syn::Attribute], name: &str) -> bool {
    for attr in attrs {
        if !attr.path().is_ident("edn") {
            continue;
        }
        let mut found = false;
        let _ = attr.parse_nested_meta(|meta| {
            if meta.path.is_ident(name) {
                found = true;
            }
            Ok(())
        });
        if found {
            return true;
        }
    }
    false
}

// Helpers
enum FieldSer {
    Normal,
    Option,
    Skip,
    SkipIf(syn::Path),
}

struct FieldInfo {
    ident: syn::Ident,
    key: String,
    ser: FieldSer,
}

impl FieldInfo {
    fn expand_insert(
        &self,
        map: &syn::Ident,
        value: TokenStream2,
        edn: &syn::Ident,
    ) -> TokenStream2 {
        let key = &self.key;
        match &self.ser {
            FieldSer::Skip => TokenStream2::new(),
            FieldSer::Option => quote_spanned! {Span::mixed_site()=>
                if let ::std::option::Option::Some(__value) = #value {
                    #map.insert(
                        ::#edn::Edn::keyword(#key),
                        ::#edn::ToEdn::to_edn(__value),
                    );
                }
            },
            FieldSer::SkipIf(predicate) => quote! {
                if !#predicate(#value) {
                    #map.insert(
                        ::#edn::Edn::keyword(#key),
                        ::#edn::ToEdn::to_edn(#value),
                    );
                }
            },
            FieldSer::Normal => quote! {
                #map.insert(
                    ::#edn::Edn::keyword(#key),
                    ::#edn::ToEdn::to_edn(#value),
                );
            },
        }
    }
}

fn parse_fields(fields: &FieldsNamed) -> syn::Result<Vec<FieldInfo>> {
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

        let ser = if attrs.skip {
            FieldSer::Skip
        } else if let Some(path) = attrs.skip_if {
            FieldSer::SkipIf(path)
        } else if is_option_type(&field.ty) {
            FieldSer::Option
        } else {
            FieldSer::Normal
        };

        parsed.push(FieldInfo { ident, key, ser });
    }
    check_keys(
        "fields",
        parsed
            .iter()
            .filter(|field| !matches!(field.ser, FieldSer::Skip))
            .map(|field| (&field.ident, field.key.as_str())),
    )?;
    Ok(parsed)
}

struct FieldAttrs {
    rename: Option<String>,
    skip: bool,
    skip_if: Option<syn::Path>,
}

impl FieldAttrs {
    fn parse(attrs: &[syn::Attribute]) -> Result<Self, syn::Error> {
        let mut rename = None;
        let mut skip = false;
        let mut skip_if = None;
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
                    Ok(()) // only relevant for FromEdn
                } else if meta.path.is_ident("skip") {
                    skip = true;
                    Ok(())
                } else if meta.path.is_ident("skip_if") {
                    let value: syn::LitStr = meta.value()?.parse()?;
                    skip_if = Some(value.parse()?);
                    Ok(())
                } else {
                    Err(meta.error("unsupported #[edn(...)] attribute"))
                }
            })?;
        }
        Ok(FieldAttrs {
            rename,
            skip,
            skip_if,
        })
    }
}

fn is_option_type(ty: &Type) -> bool {
    if let Type::Path(type_path) = ty {
        if let Some(segment) = type_path.path.segments.last() {
            if segment.ident == "Option" {
                if let PathArguments::AngleBracketed(args) = &segment.arguments {
                    if matches!(args.args.first(), Some(GenericArgument::Type(_))) {
                        return true;
                    }
                }
            }
        }
    }
    false
}
