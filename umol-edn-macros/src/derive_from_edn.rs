//! `#[derive(FromEdn)]` proc macro for structs and enums.
//!
//! ## Structs
//!
//! Generates an `impl FromEdn<'de>` providing both `from_edn` (tree walk) and
//! `from_edn_str` (via `EdnStreamDeserializer`). The text reader checks the
//! enclosing form before converting borrowed field slices in declaration order.
//! Duplicate keys are errors even among unrecognized entries.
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
//! Generates an `impl FromEdn<'de>` with both `from_edn` and `from_edn_str`:
//! - Unit variants from EDN keywords or strings, such as `:variant-name` or `"variant-name"`
//! - Newtype variants from single-key maps: `{:variant-name value}`
//! - Tuple variants from single-key maps with vector values: `{:variant-name [v1 v2]}`
//! - Struct variants from single-key maps with map values: `{:variant-name {:field v}}`
//!
//! Variant naming: Rust `PascalCase` → `kebab-case` by default.
//! Override with `#[edn(rename = "...")]`.

use heck::ToKebabCase;
use proc_macro2::{Span, TokenStream as TokenStream2};
use quote::quote;
use syn::{
    Data, DataEnum, DataStruct, DeriveInput, Fields, FieldsNamed, GenericArgument, Index,
    PathArguments, Type,
};

use crate::check_field_keys;

pub fn expand(input: DeriveInput) -> Result<TokenStream2, syn::Error> {
    let container = ContainerAttrs::parse(&input.attrs)?;

    if container.transparent {
        return expand_transparent(&input);
    }

    match &input.data {
        Data::Struct(DataStruct {
            fields: Fields::Named(named),
            ..
        }) => expand_struct(&input.ident, named, &container),
        Data::Enum(data_enum) => {
            if container.deny_unknown_fields {
                return Err(syn::Error::new_spanned(
                    &input.ident,
                    "deny_unknown_fields is not supported on enums",
                ));
            }
            expand_enum(&input.ident, data_enum)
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
) -> Result<TokenStream2, syn::Error> {
    let fields = parse_fields(fields, container.default)?;
    let field_idents: Vec<_> = fields.iter().map(|field| &field.ident).collect();
    let (read_fields, convert_fields) =
        expand_stream_fields(&fields, container.deny_unknown_fields);

    let helper = syn::Ident::new("__map", Span::mixed_site());
    let bindings = fields
        .iter()
        .map(|FieldInfo { ident, key, kind }| match kind {
            FieldKind::Skip(ty) => quote! {
                let #ident: #ty = <#ty as ::std::default::Default>::default();
            },
            FieldKind::Option(inner) => quote! {
                let #ident: ::std::option::Option<#inner> = #helper.optional(#key)?;
            },
            FieldKind::Defaulted(ty) => quote! {
                let #ident: #ty = #helper.optional::<#ty>(#key)?.unwrap_or_default();
            },
            FieldKind::Required(ty) => quote! {
                let #ident: #ty = #helper.required(#key)?;
            },
        });

    let finalize = if container.deny_unknown_fields {
        quote! { #helper.finalize()?; }
    } else {
        quote! {}
    };

    let expected_label = format!("{} map", struct_name);
    let from_tree = expand_from_tree();

    Ok(quote! {
        impl<'de> ::umol_edn::FromEdn<'de> for #struct_name {
            fn from_edn(
                edn: &::umol_edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::umol_edn::DeError> {
                let m = match edn {
                    ::umol_edn::Edn::Map(m) => m,
                    other => {
                        return ::std::result::Result::Err(
                            ::umol_edn::DeError::TypeMismatch {
                                expected: #expected_label,
                                got: other.kind(),
                                path: ::std::vec::Vec::new(),
                            },
                        );
                    }
                };
                let mut #helper = ::umol_edn::EdnMapHelper::new(m);
                #(#bindings)*
                #finalize
                ::std::result::Result::Ok(Self {
                    #(#field_idents),*
                })
            }

            fn from_edn_str(
                input: &'de str,
            ) -> ::std::result::Result<Self, ::umol_edn::EdnError> {
                let mut __de = ::umol_edn::EdnStreamDeserializer::new(input);
                if !__de.try_consume_byte(b'{')? {
                    return #from_tree;
                }
                #read_fields
                __de.expect_eof()?;
                #convert_fields
                ::std::result::Result::Ok(Self {
                    #(#field_idents),*
                })
            }
        }
    })
}

// For a different EDN shape, let the tree reader diagnose the entire input.
fn expand_from_tree() -> TokenStream2 {
    quote! {
        <Self as ::umol_edn::FromEdn<'de>>::from_edn(&::umol_edn::read_string(input)?)
            .map_err(::umol_edn::EdnError::De)
    }
}

// Validate the whole form before converting fields in declaration order.
fn expand_stream_fields(
    fields: &[FieldInfo],
    deny_unknown_fields: bool,
) -> (TokenStream2, TokenStream2) {
    let slots = syn::Ident::new("__fields", Span::mixed_site());
    let mut keys = Vec::new();
    let mut bindings = Vec::new();
    for FieldInfo { ident, key, kind } in fields {
        let ty = match kind {
            FieldKind::Skip(ty) => {
                bindings.push(quote! {
                    let #ident: #ty = <#ty as ::std::default::Default>::default();
                });
                continue;
            }
            FieldKind::Option(ty) | FieldKind::Defaulted(ty) | FieldKind::Required(ty) => ty,
        };
        let index = keys.len();
        keys.push(quote! { #key => ::std::option::Option::Some(#index), });
        let value = quote! {
            #slots[#index].map(|(__slice, __offset)| {
                <#ty as ::umol_edn::FromEdn<'de>>::from_edn_str(__slice)
                    .map_err(|__error| __error.shift_offset(__offset))
            }).transpose()?
        };
        let binding = match kind {
            FieldKind::Option(_) => value,
            FieldKind::Defaulted(_) => quote! { #value.unwrap_or_default() },
            FieldKind::Required(_) => quote! {
                #value.ok_or_else(|| ::umol_edn::DeError::MissingField {
                    key: #key.to_string(),
                    path: ::std::vec::Vec::new(),
                })?
            },
            FieldKind::Skip(_) => unreachable!(),
        };
        bindings.push(quote! { let #ident = #binding; });
    }

    let count = keys.len();
    let duplicate = quote! {
        return ::std::result::Result::Err(::umol_edn::EdnError::Parse(
            ::umol_edn::ParseError::DuplicateKey { offset: __key_offset },
        ));
    };
    let ignored = syn::Ident::new("__unknown", Span::mixed_site());
    if deny_unknown_fields {
        bindings.push(quote! {
            if let ::std::option::Option::Some(__key) =
                #ignored.as_ref().and_then(|__keys| __keys.iter().min())
            {
                return ::std::result::Result::Err(::umol_edn::EdnError::De(
                    ::umol_edn::DeError::UnknownField {
                        key: match __key {
                            ::umol_edn::Edn::Keyword(__name) => __name.as_str().to_owned(),
                            __other => __other.to_string(),
                        },
                        path: ::std::vec::Vec::new(),
                    },
                ));
            }
        });
    }

    let read = quote! {
        let mut #slots = [::std::option::Option::None; #count];
        let mut #ignored = ::std::option::Option::None;
        while !__de.try_consume_byte(b'}')? {
            let __key_offset = __de.position();
            let __key = if input.as_bytes().get(__key_offset) == ::std::option::Option::Some(&b':') {
                let __name = __de.read_keyword_name()?;
                let __index: ::std::option::Option<usize> = match __name.as_ref() {
                    #(#keys)*
                    _ => ::std::option::Option::None,
                };
                if let ::std::option::Option::Some(__index) = __index {
                    let __slice = __de.read_value_slice()?;
                    let __offset = __de.position() - __slice.len();
                    if #slots[__index].replace((__slice, __offset)).is_some() {
                        #duplicate
                    }
                    continue;
                }
                ::umol_edn::Edn::Keyword(match __name {
                    ::std::borrow::Cow::Borrowed(__s) => __s.into(),
                    ::std::borrow::Cow::Owned(__s) => __s.into(),
                })
            } else {
                ::umol_edn::read_string(__de.read_value_slice()?)?
            };
            __de.read_skip_value()?;
            let __seen = #ignored.get_or_insert_with(::umol_edn::EdnSet::new);
            if !__seen.insert(__key) {
                #duplicate
            }
        }
    };
    (read, quote! { #(#bindings)* })
}

fn expand_enum(name: &syn::Ident, data: &DataEnum) -> Result<TokenStream2, syn::Error> {
    let is_all_unit = data
        .variants
        .iter()
        .all(|v| matches!(v.fields, Fields::Unit));

    let mut infos = Vec::new();
    for variant in &data.variants {
        let rename = FieldAttrs::parse(&variant.attrs)?.rename;
        let key = rename.unwrap_or_else(|| variant.ident.to_string().to_kebab_case());
        infos.push(VariantInfo {
            ident: &variant.ident,
            key,
            fields: &variant.fields,
        });
    }

    if is_all_unit {
        expand_unit_enum(name, &infos)
    } else {
        expand_mixed_enum(name, &infos)
    }
}

struct VariantInfo<'a> {
    ident: &'a syn::Ident,
    key: String,
    fields: &'a Fields,
}

fn expand_unit_enum(
    name: &syn::Ident,
    variants: &[VariantInfo],
) -> Result<TokenStream2, syn::Error> {
    let from_arms: Vec<_> = variants
        .iter()
        .map(|v| {
            let ident = v.ident;
            let key = &v.key;
            quote! { #key => ::std::result::Result::Ok(#name::#ident), }
        })
        .collect();

    let stream_arms = from_arms.clone();
    let type_name = name.to_string();
    let from_tree = expand_from_tree();

    Ok(quote! {
        impl<'de> ::umol_edn::FromEdn<'de> for #name {
            fn from_edn(
                edn: &::umol_edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::umol_edn::DeError> {
                let s = match edn {
                    ::umol_edn::Edn::Keyword(k) => k.as_str(),
                    ::umol_edn::Edn::Str(s) => s.as_ref(),
                    other => return ::std::result::Result::Err(
                        ::umol_edn::DeError::TypeMismatch {
                            expected: "keyword or string",
                            got: other.kind(),
                            path: ::std::vec::Vec::new(),
                        },
                    ),
                };
                match s {
                    #(#from_arms)*
                    _ => ::std::result::Result::Err(::umol_edn::DeError::Custom(
                        format!("unknown {} variant: {:?}", #type_name, s),
                    )),
                }
            }

            fn from_edn_str(
                input: &'de str,
            ) -> ::std::result::Result<Self, ::umol_edn::EdnError> {
                let mut __de = ::umol_edn::EdnStreamDeserializer::new(input);
                let ::std::result::Result::Ok(__kw) = __de.read_string_or_keyword() else {
                    return #from_tree;
                };
                __de.expect_eof()?;
                match __kw.as_ref() {
                    #(#stream_arms)*
                    _ => ::std::result::Result::Err(::umol_edn::EdnError::De(
                        ::umol_edn::DeError::Custom(
                            format!("unknown {} variant: {:?}", #type_name, __kw),
                        ),
                    )),
                }
            }
        }
    })
}

fn expand_mixed_enum(
    name: &syn::Ident,
    variants: &[VariantInfo],
) -> Result<TokenStream2, syn::Error> {
    let type_name = name.to_string();

    let mut unit_arms = Vec::new();
    let mut map_arms = Vec::new();
    let mut stream_unit_arms = Vec::new();
    let mut stream_map_arms = Vec::new();
    let from_tree = expand_from_tree();
    let finish_map = quote! {
        __de.consume_byte(b'}')?;
        __de.expect_eof()?;
    };

    for v in variants {
        let ident = v.ident;
        let key = &v.key;
        match v.fields {
            Fields::Unit => {
                unit_arms.push(quote! {
                    #key => ::std::result::Result::Ok(#name::#ident),
                });
                // Also accept unit variants in map form: {:variant nil}
                map_arms.push(quote! {
                    #key => ::std::result::Result::Ok(#name::#ident),
                });
                stream_unit_arms.push(quote! {
                    #key => ::std::result::Result::Ok(#name::#ident),
                });
                stream_map_arms.push(quote! {
                    #key => {
                        __de.read_skip_value()?;
                        #finish_map
                        ::std::result::Result::Ok(#name::#ident)
                    }
                });
            }
            Fields::Unnamed(fields) if fields.unnamed.len() == 1 => {
                let inner_ty = &fields.unnamed[0].ty;
                map_arms.push(quote! {
                    #key => {
                        let __inner = <#inner_ty as ::umol_edn::FromEdn<'de>>::from_edn(__val)?;
                        ::std::result::Result::Ok(#name::#ident(__inner))
                    }
                });
                stream_map_arms.push(quote! {
                    #key => {
                        let __slice = __de.read_value_slice()?;
                        let __offset = __de.position() - __slice.len();
                        #finish_map
                        let __inner = <#inner_ty as ::umol_edn::FromEdn<'de>>::from_edn_str(__slice)
                            .map_err(|__error| __error.shift_offset(__offset))?;
                        ::std::result::Result::Ok(#name::#ident(__inner))
                    }
                });
            }
            Fields::Unnamed(fields) => {
                let count = fields.unnamed.len();
                let field_parsers: Vec<_> = fields
                    .unnamed
                    .iter()
                    .enumerate()
                    .map(|(i, f)| {
                        let ty = &f.ty;
                        let idx = Index::from(i);
                        quote! {
                            <#ty as ::umol_edn::FromEdn<'de>>::from_edn(&__seq[#idx])?
                        }
                    })
                    .collect();

                map_arms.push(quote! {
                    #key => {
                        let __seq = match __val {
                            ::umol_edn::Edn::Vector(s) => s,
                            other => return ::std::result::Result::Err(
                                ::umol_edn::DeError::TypeMismatch {
                                    expected: "vector",
                                    got: other.kind(),
                                    path: ::std::vec::Vec::new(),
                                },
                            ),
                        };
                        if __seq.len() != #count {
                            return ::std::result::Result::Err(::umol_edn::DeError::Custom(
                                format!(
                                    "expected {} elements for {} variant {}, got {}",
                                    #count, #type_name, #key, __seq.len(),
                                ),
                            ));
                        }
                        ::std::result::Result::Ok(#name::#ident(#(#field_parsers),*))
                    }
                });

                let stream_fields = fields.unnamed.iter().enumerate().map(|(i, field)| {
                    let ty = &field.ty;
                    quote! {{
                        let (__slice, __offset) = __values[#i];
                        <#ty as ::umol_edn::FromEdn<'de>>::from_edn_str(__slice)
                            .map_err(|__error| __error.shift_offset(__offset))?
                    }}
                });
                stream_map_arms.push(quote! {
                    #key => {
                        if !__de.try_consume_byte(b'[')? {
                            return #from_tree;
                        }
                        let mut __values = [("", 0usize); #count];
                        let mut __len = 0usize;
                        while !__de.try_consume_byte(b']')? {
                            let __slice = __de.read_value_slice()?;
                            if let ::std::option::Option::Some(__slot) = __values.get_mut(__len) {
                                *__slot = (__slice, __de.position() - __slice.len());
                            }
                            __len += 1;
                        }
                        #finish_map
                        if __len != #count {
                            return ::std::result::Result::Err(::umol_edn::EdnError::De(
                                ::umol_edn::DeError::Custom(format!(
                                    "expected {} elements for {} variant {}, got {}",
                                    #count, #type_name, #key, __len,
                                )),
                            ));
                        }
                        ::std::result::Result::Ok(#name::#ident(#(#stream_fields),*))
                    }
                });
            }
            Fields::Named(fields) => {
                let parsed_fields = parse_fields(fields, false)?;

                let (read_fields, convert_fields) = expand_stream_fields(&parsed_fields, false);
                let helper = syn::Ident::new("__map", Span::mixed_site());
                let field_bindings = parsed_fields.iter().map(|FieldInfo { ident, key, kind }| {
                    match kind {
                        FieldKind::Skip(ty) => quote! {
                            let #ident: #ty = <#ty as ::std::default::Default>::default();
                        },
                        FieldKind::Option(inner) => quote! {
                            let #ident: ::std::option::Option<#inner> = #helper.optional(#key)?;
                        },
                        FieldKind::Defaulted(ty) => quote! {
                            let #ident: #ty = #helper.optional::<#ty>(#key)?.unwrap_or_default();
                        },
                        FieldKind::Required(ty) => quote! {
                            let #ident: #ty = #helper.required(#key)?;
                        },
                    }
                });

                let f_idents: Vec<_> = parsed_fields.iter().map(|fi| &fi.ident).collect();

                map_arms.push(quote! {
                    #key => {
                        let __inner_map = match __val {
                            ::umol_edn::Edn::Map(m) => m,
                            other => return ::std::result::Result::Err(
                                ::umol_edn::DeError::TypeMismatch {
                                    expected: "map",
                                    got: other.kind(),
                                    path: ::std::vec::Vec::new(),
                                },
                            ),
                        };
                        let mut #helper = ::umol_edn::EdnMapHelper::new(__inner_map);
                        #(#field_bindings)*
                        ::std::result::Result::Ok(#name::#ident { #(#f_idents),* })
                    }
                });

                stream_map_arms.push(quote! {
                    #key => {
                        if !__de.try_consume_byte(b'{')? {
                            return #from_tree;
                        }
                        #read_fields
                        #finish_map
                        #convert_fields
                        ::std::result::Result::Ok(#name::#ident { #(#f_idents),* })
                    }
                });
            }
        }
    }

    let has_unit_variants = !unit_arms.is_empty();
    let has_data_variants = !map_arms.is_empty();

    let unit_branch = if has_unit_variants {
        quote! {
            if let ::std::option::Option::Some(__name) = edn.as_keyword()
                .map(|k| k.as_str()).or_else(|| edn.as_str())
            {
                return match __name {
                    #(#unit_arms)*
                    _ => ::std::result::Result::Err(::umol_edn::DeError::Custom(
                        format!("unknown {} variant: {:?}", #type_name, __name),
                    )),
                };
            }
        }
    } else {
        quote! {}
    };

    let map_branch = if has_data_variants {
        quote! {
            ::umol_edn::Edn::Map(m) => {
                if m.len() != 1 {
                    return ::std::result::Result::Err(::umol_edn::DeError::Custom(
                        format!("expected single-key map for {} variant, got {} keys",
                                #type_name, m.len()),
                    ));
                }
                let (__k, __val) = m.iter().next().unwrap();
                let __tag = match __k {
                    ::umol_edn::Edn::Keyword(k) => k.as_str(),
                    other => return ::std::result::Result::Err(
                        ::umol_edn::DeError::TypeMismatch {
                            expected: "keyword",
                            got: other.kind(),
                            path: ::std::vec::Vec::new(),
                        },
                    ),
                };
                match __tag {
                    #(#map_arms)*
                    _ => ::std::result::Result::Err(::umol_edn::DeError::Custom(
                        format!("unknown {} variant: {:?}", #type_name, __tag),
                    )),
                }
            }
        }
    } else {
        quote! {}
    };

    let expected = if has_unit_variants && has_data_variants {
        "keyword, string or single-key map"
    } else if has_unit_variants {
        "keyword or string"
    } else {
        "single-key map"
    };

    let stream_unit_branch = if has_unit_variants {
        quote! {
            Some(b':' | b'"') => {
                let __kw = __de.read_string_or_keyword()?;
                __de.expect_eof()?;
                match __kw.as_ref() {
                    #(#stream_unit_arms)*
                    _ => ::std::result::Result::Err(::umol_edn::EdnError::De(
                        ::umol_edn::DeError::Custom(
                            format!("unknown {} variant: {:?}", #type_name, __kw),
                        ),
                    )),
                }
            }
        }
    } else {
        quote! {}
    };

    let stream_map_branch = if has_data_variants {
        quote! {
            Some(b'{') => {
                __de.consume_byte(b'{')?;
                let __tag = __de.read_keyword_name()?;
                match __tag.as_ref() {
                    #(#stream_map_arms)*
                    _ => {
                        __de.read_skip_value()?;
                        #finish_map
                        ::std::result::Result::Err(::umol_edn::EdnError::De(
                            ::umol_edn::DeError::Custom(
                                format!("unknown {} variant: {:?}", #type_name, __tag),
                            ),
                        ))
                    }
                }
            }
        }
    } else {
        quote! {}
    };

    Ok(quote! {
        impl<'de> ::umol_edn::FromEdn<'de> for #name {
            fn from_edn(
                edn: &::umol_edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::umol_edn::DeError> {
                #unit_branch
                match edn {
                    #map_branch
                    other => ::std::result::Result::Err(
                        ::umol_edn::DeError::TypeMismatch {
                            expected: #expected,
                            got: other.kind(),
                            path: ::std::vec::Vec::new(),
                        },
                    ),
                }
            }

            fn from_edn_str(
                input: &'de str,
            ) -> ::std::result::Result<Self, ::umol_edn::EdnError> {
                let mut __de = ::umol_edn::EdnStreamDeserializer::new(input);
                match __de.peek_byte()? {
                    #stream_unit_branch
                    #stream_map_branch
                    _ => #from_tree,
                }
            }
        }
    })
}

// ---------------------------------------------------------------------------
// Transparent structs
// ---------------------------------------------------------------------------

fn expand_transparent(input: &DeriveInput) -> Result<TokenStream2, syn::Error> {
    let name = &input.ident;
    let (inner_ty, constructor) = match &input.data {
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
            (&field.ty, quote! { Self { #ident: __inner } })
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
            (
                &unnamed.unnamed.first().unwrap().ty,
                quote! { Self(__inner) },
            )
        }
        _ => {
            return Err(syn::Error::new_spanned(
                name,
                "transparent can only be used on single-field structs",
            ));
        }
    };

    Ok(quote! {
        impl<'de> ::umol_edn::FromEdn<'de> for #name {
            fn from_edn(
                edn: &::umol_edn::Edn<'de>,
            ) -> ::std::result::Result<Self, ::umol_edn::DeError> {
                let __inner = <#inner_ty as ::umol_edn::FromEdn<'de>>::from_edn(edn)?;
                ::std::result::Result::Ok(#constructor)
            }

            fn from_edn_str(
                input: &'de str,
            ) -> ::std::result::Result<Self, ::umol_edn::EdnError> {
                let __inner = <#inner_ty as ::umol_edn::FromEdn<'de>>::from_edn_str(input)?;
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
    Skip(Type),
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
            FieldKind::Skip(field.ty.clone())
        } else if let Some(inner) = inner_of(&field.ty, "Option") {
            FieldKind::Option(inner.clone())
        } else if attrs.default || container_default {
            FieldKind::Defaulted(field.ty.clone())
        } else {
            FieldKind::Required(field.ty.clone())
        };

        parsed.push(FieldInfo { ident, key, kind });
    }
    check_field_keys(
        parsed
            .iter()
            .filter(|field| !matches!(field.kind, FieldKind::Skip(_)))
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
