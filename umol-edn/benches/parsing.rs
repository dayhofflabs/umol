mod fixtures;

#[cfg(feature = "macros")]
use std::fmt::Debug;
use std::hint::black_box;

use ::serde::{Deserialize, Serialize};
#[cfg(feature = "macros")]
use criterion::measurement::WallTime;
use criterion::{criterion_group, criterion_main, BatchSize, Criterion, Throughput};
#[cfg(feature = "jiff")]
use jiff::{tz, Timestamp};
use umol_edn::serde::{
    self, from_str, from_str_with, from_value, to_string, to_value, DynEdn, EdnList, EdnSet,
    EdnTagged,
};
#[cfg(feature = "macros")]
use umol_edn::FromEdn;
use umol_edn::{
    read_all, read_string, read_string_with, DuplicateKeyPolicy, Edn, EdnError, EdnKeyRef,
    EdnKeyword, EdnMap, EdnStreamDeserializer, EdnSymbol, FormatConfig, ParseConfig, ParseError,
    Reader,
};

const MOLECULE_SMALL: &str = r#"{:atoms [C O] :bonds [["0" "1" :single]]}"#;

const MOLECULE_LARGE: &str = r#"
{:atoms [C C C C C C C C C C]
 :bonds [[0 1 :single] [1 2 :single] [2 3 :single] [3 4 :single]
         [4 5 :single] [5 0 :single] [3 6 :single] [6 7 :single]
         [7 8 :single] [8 9 :single] [9 4 :single]]
 :config-overrides {:atom {:implicit-h-mode :normal :charge-mode :zero :aromatic-valence-mode :aromatic}}
 :context {:atom_candidates {}
           :atom_aromatic_hints {0 true 1 true 2 true 3 true 4 true 5 true 6 true 7 true 8 true 9 true}
           :bond_aromatic_hints {0 true 1 true 2 true 3 true 4 true 5 true 6 true 7 true 8 true 9 true 10 true}
           :atom_normal_implicit_hydrogens [0 1 2 3 4 5 6 7 8 9]}}
"#;

fn keyword_heavy() -> String {
    let mut s = String::from("{");
    for i in 0..200 {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(&format!(":key-{i} {i}"));
    }
    s.push('}');
    s
}

fn comment_heavy() -> String {
    let mut s = String::from("[");
    for i in 0..50 {
        s.push_str(&format!("; comment line {i}\n"));
        s.push_str(&format!("#_ :discarded-{i} "));
        s.push_str(&format!("{i} "));
    }
    s.push(']');
    s
}

fn set_50() -> String {
    let mut s = String::from("#{");
    for i in 0..50 {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(&format!(":item-{i}"));
    }
    s.push('}');
    s
}

fn deeply_nested(depth: usize) -> String {
    let open: String = "[".repeat(depth);
    let close: String = "]".repeat(depth);
    format!("{open}1{close}")
}

fn many_values(count: usize) -> String {
    (0..count)
        .map(|i| format!(":val-{i}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn bench_parse_atoms(c: &mut Criterion) {
    let mut group = c.benchmark_group("parse_atoms");
    group.bench_function("nil", |b| b.iter(|| read_string(black_box("nil"))));
    group.bench_function("int", |b| b.iter(|| read_string(black_box("12345"))));
    group.bench_function("float", |b| b.iter(|| read_string(black_box("3.14159e10"))));
    group.bench_function("string_short", |b| {
        b.iter(|| read_string(black_box(r#""hello""#)))
    });
    let escaped = r#""line\nwith\ttabs\\path""#;
    assert_eq!(
        read_string(escaped).unwrap(),
        Edn::string("line\nwith\ttabs\\path")
    );
    group.bench_function("string_escaped", |b| {
        b.iter(|| read_string(black_box(escaped)))
    });
    group.bench_function("keyword", |b| {
        b.iter(|| read_string(black_box(":ns/some-name")))
    });
    group.bench_function("symbol", |b| {
        b.iter(|| read_string(black_box("my.ns/some-symbol")))
    });
    group.bench_function("string_unicode", |b| {
        b.iter(|| read_string(black_box("\"héllo wörld αβγ 世界\"")))
    });
    group.finish();
}

fn bench_parse_collections(c: &mut Criterion) {
    let keyword_input = keyword_heavy();
    let nested_50 = deeply_nested(50);
    let nested_100 = deeply_nested(100);
    let comments = comment_heavy();
    let set = set_50();

    let mut group = c.benchmark_group("parse_collections");
    group.bench_function("molecule_small", |b| {
        b.iter(|| read_string(black_box(MOLECULE_SMALL)))
    });
    group.bench_function("molecule_large", |b| {
        b.iter(|| read_string(black_box(MOLECULE_LARGE)))
    });
    group.bench_function("keyword_map_200", |b| {
        b.iter(|| read_string(black_box(&keyword_input)))
    });
    group.bench_function("nested_50", |b| {
        b.iter(|| read_string(black_box(&nested_50)))
    });
    group.bench_function("nested_100", |b| {
        b.iter(|| read_string(black_box(&nested_100)))
    });
    group.bench_function("comment_heavy", |b| {
        b.iter(|| read_string(black_box(&comments)))
    });
    group.bench_function("set_50", |b| b.iter(|| read_string(black_box(&set))));
    group.finish();
}

fn bench_read_all(c: &mut Criterion) {
    let stream_100 = many_values(100);
    let stream_1000 = many_values(1000);

    let mut group = c.benchmark_group("read_all");
    group.bench_function("100_values", |b| {
        b.iter(|| read_all(black_box(&stream_100)))
    });
    group.bench_function("1000_values", |b| {
        b.iter(|| read_all(black_box(&stream_1000)))
    });
    group.finish();
}

#[cfg(feature = "macros")]
fn bench_derived<T>(
    group: &mut criterion::BenchmarkGroup<'_, WallTime>,
    label: &str,
    input: &str,
    expected: T,
) where
    T: for<'de> FromEdn<'de> + PartialEq + Debug,
{
    assert_eq!(T::from_edn(&read_string(input).unwrap()).unwrap(), expected);
    assert_eq!(T::from_edn_str(input).unwrap(), expected);
    group.bench_function(format!("{label}/tree_then_from_edn"), |b| {
        b.iter(|| T::from_edn(&read_string(black_box(input)).unwrap()).unwrap())
    });
    group.bench_function(format!("{label}/generated"), |b| {
        b.iter(|| T::from_edn_str(black_box(input)).unwrap())
    });
}

fn bench_conformance(c: &mut Criterion) {
    let mut group = c.benchmark_group("conformance");
    let ascii = many_values(1024);
    for (label, input, count) in [fixtures::datalog(), ("ascii", ascii.as_str(), 1024)] {
        let all = read_all(input).unwrap();
        assert_eq!(all.len(), count);
        assert!(Reader::new(input).map(Result::unwrap).eq(all));
        group.bench_function(format!("{label}/read_all"), |b| {
            b.iter(|| read_all(black_box(input)).unwrap())
        });
        group.bench_function(format!("{label}/iter"), |b| {
            b.iter(|| {
                for item in Reader::new(black_box(input)) {
                    black_box(item.unwrap());
                }
            })
        });
    }

    let mut map = String::from("{:n 3");
    for i in 0..1024 {
        map.push_str(&format!(" :extra{i} 8"));
    }
    map.push('}');
    let last_wins = ParseConfig {
        duplicate_keys: DuplicateKeyPolicy::LastWins,
        ..Default::default()
    };
    let unique = read_string(&map).unwrap();
    assert_eq!(unique.as_map().unwrap().len(), 1025);
    assert_eq!(read_string_with(&map, &last_wins).unwrap(), unique);
    let repeated = format!("{} :n 4}}", &map[..map.len() - 1]);
    assert_eq!(
        read_string(&repeated).unwrap_err(),
        EdnError::Parse(ParseError::DuplicateKey { offset: map.len() })
    );
    group.bench_function("duplicates/check", |b| {
        b.iter(|| read_string(black_box(&map)).unwrap())
    });
    group.bench_function("duplicates/last_wins", |b| {
        b.iter(|| read_string_with(black_box(&map), &last_wins).unwrap())
    });
    group.bench_function("duplicates/reject_last", |b| {
        b.iter(|| read_string(black_box(&repeated)).unwrap_err())
    });

    let rows = format!("[{}]", "[1 2 3] ".repeat(1024));
    let discard = format!("#_ {rows} nil");
    assert_eq!(read_string(&rows).unwrap().as_vector().unwrap().len(), 1024);
    let mut reader = EdnStreamDeserializer::new(&rows);
    reader.read_skip_value().unwrap();
    assert_eq!(reader.position(), rows.len());
    assert_eq!(
        EdnStreamDeserializer::new(&rows)
            .read_value_slice()
            .unwrap(),
        rows
    );
    assert_eq!(read_string(&discard).unwrap(), Edn::Nil);
    group.bench_function("vector/tree", |b| {
        b.iter(|| read_string(black_box(&rows)).unwrap())
    });
    group.bench_function("vector/skip", |b| {
        b.iter(|| {
            EdnStreamDeserializer::new(black_box(&rows))
                .read_skip_value()
                .unwrap()
        })
    });
    group.bench_function("vector/slice", |b| {
        b.iter(|| {
            EdnStreamDeserializer::new(black_box(&rows))
                .read_value_slice()
                .unwrap()
        })
    });
    group.bench_function("vector/discard", |b| {
        b.iter(|| read_string(black_box(&discard)).unwrap())
    });

    #[cfg(feature = "macros")]
    {
        #[derive(Debug, PartialEq, FromEdn)]
        struct Number {
            n: i64,
        }
        #[derive(Debug, PartialEq, FromEdn)]
        struct Rows {
            rows: Vec<Vec<i64>>,
        }
        #[derive(Debug, PartialEq, FromEdn)]
        struct Data {
            data: Rows,
        }
        bench_derived(&mut group, "small", "{:n 3}", Number { n: 3 });
        bench_derived(&mut group, "ignored", &map, Number { n: 3 });
        bench_derived(
            &mut group,
            "rows",
            &format!("{{:rows {rows}}}"),
            Rows {
                rows: vec![vec![1, 2, 3]; 1024],
            },
        );
        bench_derived(
            &mut group,
            "data",
            &format!("{{:data {{:rows {rows}}}}}"),
            Data {
                data: Rows {
                    rows: vec![vec![1, 2, 3]; 1024],
                },
            },
        );
    }
    group.finish();
}

fn bench_tagged_keys(c: &mut Criterion) {
    let mut group = c.benchmark_group("tagged_keys");
    let seconds = (0..1024).map(|i| i * 613 % 1024);
    let inst: Vec<_> = seconds
        .clone()
        .map(|s| format!("2026-02-01T00:{:02}:{:02}.123456789+01:00", s / 60, s % 60))
        .collect();
    let uuid: Vec<_> = seconds
        .map(|s| format!("00000000-0000-4000-8000-{s:012x}"))
        .collect();
    #[cfg(feature = "jiff")]
    for timestamp in &inst {
        let parsed = timestamp.parse::<Timestamp>().unwrap();
        assert_eq!(
            parsed.display_with_offset(tz::offset(1)).to_string(),
            *timestamp
        );
    }
    #[cfg(feature = "jiff")]
    group.bench_function("instant_conversion", |b| {
        b.iter(|| {
            for timestamp in black_box(&inst) {
                black_box(timestamp.parse::<Timestamp>().unwrap());
            }
        })
    });
    for (tag, payloads) in [(fixtures::INST_TAG, inst), (fixtures::UUID_TAG, uuid)] {
        let mut input = String::from("{");
        let mut keys = Vec::new();
        for (i, payload) in payloads.iter().enumerate() {
            let key = format!(r#"#{tag} "{payload}""#);
            keys.push(read_string(&key).unwrap().into_owned());
            input.push_str(&format!("{key} {i} "));
        }
        input.push('}');
        let value = read_string(&input).unwrap();
        let map = value.as_map().unwrap();
        assert_eq!(map.len(), keys.len());
        for (i, key) in keys.iter().enumerate() {
            assert_eq!(map.get_ref(EdnKeyRef::from(key)), Some(&Edn::Int(i as i64)));
        }
        assert_eq!(read_string(&value.to_string()).unwrap(), value);
        group.bench_function(format!("{tag}/parse"), |b| {
            b.iter(|| read_string(black_box(&input)).unwrap())
        });
        group.bench_function(format!("{tag}/lookup"), |b| {
            b.iter(|| {
                for key in black_box(&keys) {
                    black_box(map.get_ref(EdnKeyRef::from(key)));
                }
            })
        });
        group.bench_function(format!("{tag}/display"), |b| {
            b.iter(|| black_box(&value).to_string())
        });
    }
    group.finish();
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
enum Sample {
    Scalar(i64),
    Vector(Vec<i64>),
}

fn bench_enum_shapes(c: &mut Criterion) {
    let mut group = c.benchmark_group("enum_shapes");
    let cfg = permissive_config();
    let vector = format!("[{}]", "1 ".repeat(64));
    for (label, payload) in [("scalar", "5"), ("vector", vector.as_str())] {
        let expected = read_string(payload).unwrap();
        for (shape, item) in [
            ("tagged", format!("#Circle {payload}")),
            ("map", format!("{{:Circle {payload}}}")),
        ] {
            let input = format!("[{}]", vec![item; 1024].join(" "));
            let tree = read_string_with(&input, &cfg).unwrap();
            let items = tree.as_vector().unwrap();
            assert_eq!(items.len(), 1024);
            for item in items {
                let actual = match (shape, item) {
                    ("tagged", Edn::Tagged(tag, inner)) if tag == "Circle" => inner.as_ref(),
                    ("map", Edn::Map(map)) if map.len() == 1 => map.get_keyword("Circle").unwrap(),
                    _ => panic!("unexpected variant {item}"),
                };
                assert_eq!(actual, &expected);
            }
            group.bench_function(format!("{label}/{shape}"), |b| {
                b.iter(|| read_string_with(black_box(&input), &cfg).unwrap())
            });
        }
    }
    for (label, sample) in [
        ("scalar", Sample::Scalar(5)),
        ("vector", Sample::Vector(vec![1; 64])),
    ] {
        let values = vec![sample; 1024];
        let compact = to_string(&values).unwrap();
        let pretty = serde::to_string_pretty(&values).unwrap();
        let tree = to_value(&values).unwrap();
        assert_eq!(read_string(&compact).unwrap(), tree);
        assert_eq!(read_string(&pretty).unwrap(), tree);
        assert_eq!(from_value::<Vec<Sample>>(tree).unwrap(), values);
        group.bench_function(format!("{label}/to_string"), |b| {
            b.iter(|| to_string(black_box(&values)).unwrap())
        });
        group.bench_function(format!("{label}/to_value"), |b| {
            b.iter(|| to_value(black_box(&values)).unwrap())
        });
        group.bench_function(format!("{label}/to_string_pretty"), |b| {
            b.iter(|| serde::to_string_pretty(black_box(&values)).unwrap())
        });
    }
    group.finish();
}

fn bench_display(c: &mut Criterion) {
    let edn_small = read_string(MOLECULE_SMALL).unwrap();
    let edn_large = read_string(MOLECULE_LARGE).unwrap();
    let fmt = FormatConfig::default();

    let mut group = c.benchmark_group("display");
    group.bench_function("to_string_small", |b| {
        b.iter(|| black_box(&edn_small).to_string())
    });
    group.bench_function("to_string_large", |b| {
        b.iter(|| black_box(&edn_large).to_string())
    });
    group.bench_function("formatter_small", |b| {
        b.iter(|| black_box(&edn_small).to_string_with(&fmt))
    });
    group.bench_function("formatter_large", |b| {
        b.iter(|| black_box(&edn_large).to_string_with(&fmt))
    });

    for (label, input) in fixtures::SORTED_COLLECTIONS {
        let value = read_string(input).unwrap();
        assert_eq!(value.to_string(), input);
        assert_eq!(value.to_string_with(&fmt), input);
        group.bench_function(format!("{label}/to_string"), |b| {
            b.iter(|| black_box(&value).to_string())
        });
        group.bench_function(format!("{label}/to_string_with"), |b| {
            b.iter(|| black_box(&value).to_string_with(&fmt))
        });
    }

    let short: Vec<i64> = (-512..512).collect();
    let long = [
        12_345_678_901_234,
        -123_456_789_012_345,
        1_234_567_890_123_456,
        -12_345_678_901_234_567,
        123_456_789_012_345_678,
        -1_234_567_890_123_456_789,
        i64::MIN,
        i64::MAX,
    ]
    .repeat(128);
    for (label, numbers) in [("short", short), ("long", long)] {
        let expected = to_string(&numbers).unwrap();
        let vector = Edn::Vector(numbers.into_iter().map(Edn::Int).collect());
        assert_eq!(vector.to_string(), expected);
        group.bench_function(format!("integer_1024/{label}"), |b| {
            b.iter(|| black_box(&vector).to_string())
        });
    }

    let mut tab = "a".repeat(4096);
    tab.replace_range(2048..2049, "\t");
    for (label, input) in [
        ("short_plain", "phenol".to_owned()),
        ("short_escaped", "\\\"".to_owned()),
        ("plain_64", "a".repeat(64)),
        ("plain_4096", "a".repeat(4096)),
        ("unicode_4096", "λ".repeat(2048)),
        ("tab_4096", tab),
        ("lf_4096", "abc\n".repeat(1024)),
    ] {
        let value = Edn::string(&input);
        let quoted = value.to_string();
        assert_eq!(quoted, to_string(&input).unwrap());
        group.bench_function(format!("string/{label}"), |b| {
            b.iter(|| black_box(&value).to_string())
        });
        let vector = Edn::Vector(vec![value].into());
        let expected = format!("[{quoted}]");
        let layout = FormatConfig {
            line_width: Some(expected.len()),
            ..Default::default()
        };
        assert_eq!(vector.to_string_with(&layout), expected);
        group.bench_function(format!("string_layout/{label}"), |b| {
            b.iter(|| black_box(&vector).to_string_with(&layout))
        });

        let strings = [input.as_str(); 32];
        let expected = format!("[{}]", [quoted.as_str(); 32].join(" "));
        assert_eq!(to_string(&strings).unwrap(), expected);
        group.bench_function(format!("string_serde_32/{label}"), |b| {
            b.iter(|| to_string(black_box(&strings)).unwrap())
        });
    }

    let escape_heavy =
        Edn::Str("line1\nline2\nline3\ttab\there\r\nquote\"end\\back\nmore\tescapes\n".into());
    group.bench_function("string_escape_heavy", |b| {
        b.iter(|| black_box(&escape_heavy).to_string())
    });

    let float_heavy = Edn::Vector(
        (0..100)
            .map(|i| Edn::Float(i as f64 * 0.1 + 0.001))
            .collect::<Vec<_>>()
            .into(),
    );
    group.bench_function("float_heavy_100", |b| {
        b.iter(|| black_box(&float_heavy).to_string())
    });

    group.finish();
}

fn bench_nested_ordering(c: &mut Criterion) {
    let mut group = c.benchmark_group("nested_ordering");
    let flat_map = read_string("{:a 0 :b 1 :c 2 :d 3}").unwrap();
    let flat_map_equal = flat_map.clone();
    group.bench_function("flat_map", |b| {
        b.iter(|| black_box(&flat_map).cmp(black_box(&flat_map_equal)))
    });
    let flat_set = read_string("#{0 1 2 3}").unwrap();
    let flat_set_equal = flat_set.clone();
    group.bench_function("flat_set", |b| {
        b.iter(|| black_box(&flat_set).cmp(black_box(&flat_set_equal)))
    });
    let input = format!("{{[:k] [{}]}}", "[1 2 3] ".repeat(1024));
    let map = read_string(&input).unwrap();
    let other = map.clone();
    group.bench_function("singleton", |b| {
        b.iter(|| black_box(&map).cmp(black_box(&other)))
    });
    let mut input = String::from("{0 1}");
    for depth in 1..=12 {
        input = format!("{{{{3 0}} 3 {{1 0}} 1 {input} 0 0 0}}");
        if matches!(depth, 4 | 8 | 12) {
            let value = read_string(&input).unwrap();
            group.bench_function(format!("map_keys/{depth}"), |b| {
                b.iter(|| black_box(&value).to_string())
            });
        }
    }
    let input = format!("#{{{{3 0}} {input}}}");
    let value = read_string(&input).unwrap();
    group.bench_function("set_elements/12", |b| {
        b.iter(|| black_box(&value).to_string())
    });
    group.finish();
}

fn bench_roundtrip(c: &mut Criterion) {
    let mut group = c.benchmark_group("roundtrip");
    group.bench_function("molecule_large", |b| {
        b.iter(|| {
            let edn = read_string(black_box(MOLECULE_LARGE)).unwrap();
            let s = edn.to_string();
            let _ = read_string(black_box(&s)).unwrap();
        })
    });
    group.finish();
}

#[derive(Debug, PartialEq, Deserialize, Serialize)]
struct Molecule {
    atoms: Vec<String>,
    bonds: Vec<(String, String, String)>,
}

const MOLECULE_SMALL_JSON: &str = r#"{"atoms":["C","O"],"bonds":[["0","1","single"]]}"#;

fn bench_deserialize(c: &mut Criterion) {
    let edn = read_string(MOLECULE_SMALL).unwrap();
    let json: serde_json::Value = serde_json::from_str(MOLECULE_SMALL_JSON).unwrap();
    let expected = serde_json::from_str::<Molecule>(MOLECULE_SMALL_JSON).unwrap();
    assert_eq!(
        serde_json::from_value::<Molecule>(json.clone()).unwrap(),
        expected
    );
    assert_eq!(from_str::<Molecule>(MOLECULE_SMALL).unwrap(), expected);
    assert_eq!(from_value::<Molecule>(edn.clone()).unwrap(), expected);

    let mut group = c.benchmark_group("deserialize");

    group.bench_function("serde_from_str", |b| {
        b.iter(|| from_str::<Molecule>(black_box(MOLECULE_SMALL)).unwrap())
    });

    group.bench_function("read_string", |b| {
        b.iter(|| read_string(black_box(MOLECULE_SMALL)).unwrap())
    });

    group.bench_function("read_string_then_from_value", |b| {
        b.iter(|| {
            let edn = read_string(black_box(MOLECULE_SMALL)).unwrap();
            from_value::<Molecule>(edn).unwrap()
        })
    });

    group.bench_function("from_value_only", |b| {
        b.iter_batched(
            || edn.clone(),
            |val| {
                black_box(from_value::<Molecule>(val).unwrap());
            },
            BatchSize::LargeInput,
        )
    });

    group.bench_function("json_from_str_struct", |b| {
        b.iter(|| serde_json::from_str::<Molecule>(black_box(MOLECULE_SMALL_JSON)).unwrap())
    });

    group.bench_function("json_parse_to_value", |b| {
        b.iter(|| {
            serde_json::from_str::<serde_json::Value>(black_box(MOLECULE_SMALL_JSON)).unwrap()
        })
    });

    group.bench_function("json_value_to_struct", |b| {
        b.iter_batched(
            || json.clone(),
            |val| {
                black_box(serde_json::from_value::<Molecule>(val).unwrap());
            },
            BatchSize::LargeInput,
        )
    });

    group.finish();
}

fn bench_serialize(c: &mut Criterion) {
    let proxy = from_str::<Molecule>(MOLECULE_SMALL).unwrap();
    let large_proxy = Molecule {
        atoms: (0..100).map(|i| format!("C{i}")).collect(),
        bonds: (0..99)
            .map(|i| (i.to_string(), (i + 1).to_string(), "single".into()))
            .collect(),
    };
    let mut group = c.benchmark_group("serialize");
    for (label, value) in [("small", proxy), ("large", large_proxy)] {
        let text = to_string(&value).unwrap();
        assert_eq!(read_string(&text).unwrap(), to_value(&value).unwrap());
        assert_eq!(from_str::<Molecule>(&text).unwrap(), value);
        group.bench_function(format!("to_string_{label}"), |b| {
            b.iter(|| to_string(black_box(&value)).unwrap())
        });
        group.bench_function(format!("to_value_{label}"), |b| {
            b.iter(|| to_value(black_box(&value)).unwrap())
        });
    }

    group.finish();
}

fn many_molecules(count: usize) -> String {
    let mut s = String::with_capacity(count * (MOLECULE_SMALL.len() + 1));
    for _ in 0..count {
        s.push_str(MOLECULE_SMALL);
        s.push('\n');
    }
    s
}

fn bench_stream_throughput(c: &mut Criterion) {
    let stream_1k = many_molecules(1_000);
    let stream_10k = many_molecules(10_000);

    let mut group = c.benchmark_group("stream_throughput");

    for (label, stream, count) in [("1k", &stream_1k, 1_000), ("10k", &stream_10k, 10_000)] {
        let all = read_all(stream).unwrap();
        assert_eq!(all.len(), count);
        assert!(serde::EdnStreamDeserializer::<Molecule>::new(stream)
            .map(Result::unwrap)
            .eq(all.into_iter().map(|v| from_value::<Molecule>(v).unwrap())));
        group.throughput(Throughput::Bytes(stream.len() as u64));

        group.bench_function(format!("serde_iter_{label}"), |b| {
            b.iter(|| {
                let iter = serde::EdnStreamDeserializer::<Molecule>::new(black_box(stream));
                let mut count = 0usize;
                for r in iter {
                    black_box(r.unwrap());
                    count += 1;
                }
                count
            })
        });

        group.bench_function(format!("read_all_then_from_value_{label}"), |b| {
            b.iter(|| {
                let all = read_all(black_box(stream)).unwrap();
                let mut count = 0usize;
                for v in all {
                    black_box(from_value::<Molecule>(v).unwrap());
                    count += 1;
                }
                count
            })
        });
    }

    group.finish();
}

fn make_keyword_map(n: usize) -> (EdnMap<'static>, Vec<String>) {
    let mut m = EdnMap::with_capacity(n);
    let mut keys = Vec::with_capacity(n);
    for i in 0..n {
        let k = format!("key-{i}");
        m.insert(Edn::keyword(&k).into_owned(), Edn::Int(i as i64));
        keys.push(k);
    }
    (m, keys)
}

fn make_mixed_map(n: usize) -> (EdnMap<'static>, Vec<Edn<'static>>) {
    let mut m = EdnMap::with_capacity(n);
    let mut keys = Vec::with_capacity(n);
    for i in 0..n {
        let key = match i % 3 {
            0 => Edn::keyword(&format!("k-{i}")).into_owned(),
            1 => Edn::Int(i as i64),
            _ => Edn::Str(format!("s-{i}").into()),
        };
        m.insert(key.clone(), Edn::Int(i as i64));
        keys.push(key);
    }
    (m, keys)
}

fn bench_map_lookup(c: &mut Criterion) {
    let mut group = c.benchmark_group("map_lookup");

    for &size in &[8, 32, 128, 512, 1024] {
        let (kw_map, kw_keys) = make_keyword_map(size);
        let (mixed_map, mixed_keys) = make_mixed_map(size);

        group.bench_function(format!("get_keyword_{size}"), |b| {
            b.iter(|| {
                for k in &kw_keys {
                    black_box(kw_map.get_ref(EdnKeyRef::keyword(k)));
                }
            })
        });

        group.bench_function(format!("get_ref_mixed_{size}"), |b| {
            b.iter(|| {
                for k in &mixed_keys {
                    black_box(mixed_map.get_ref(EdnKeyRef::from(k)));
                }
            })
        });

        group.bench_function(format!("get_exact_mixed_{size}"), |b| {
            b.iter(|| {
                for k in &mixed_keys {
                    black_box(mixed_map.get(k));
                }
            })
        });

        let miss_keys: Vec<String> = (0..size).map(|i| format!("miss-{i}")).collect();
        group.bench_function(format!("get_ref_miss_{size}"), |b| {
            b.iter(|| {
                for k in &miss_keys {
                    black_box(kw_map.get_ref(EdnKeyRef::keyword(k)));
                }
            })
        });
    }

    group.finish();
}

const VALUE_MIXED: &str = r#"{:name :salt
                              :sym chem/NaCl
                              :list (1 2 3 4 5)
                              :set #{:a :b :c :d}
                              :tagged #score 99
                              :atoms [C C C C C]
                              :nested {:k1 1 :k2 [2 3] :k3 #{:x :y}}}"#;

fn permissive_config() -> ParseConfig {
    ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    }
}

fn bench_value_native(c: &mut Criterion) {
    let mut group = c.benchmark_group("value_native");

    let cfg = permissive_config();
    let value = DynEdn::parse_with(VALUE_MIXED, &cfg).unwrap();
    assert_eq!(from_str_with::<DynEdn>(VALUE_MIXED, &cfg).unwrap(), value);
    assert_eq!(
        DynEdn::parse_with(&to_string(&value).unwrap(), &cfg).unwrap(),
        value
    );
    group.bench_function("parse_mixed", |b| {
        b.iter(|| DynEdn::parse_with(black_box(VALUE_MIXED), &cfg).unwrap())
    });

    group.bench_function("display_mixed", |b| {
        b.iter(|| black_box(&value).to_string())
    });

    group.bench_function("clone_mixed", |b| b.iter(|| black_box(&value).clone()));

    group.finish();
}

fn bench_value_serde(c: &mut Criterion) {
    let mut group = c.benchmark_group("value_serde");

    let cfg = permissive_config();

    group.bench_function("from_str_mixed", |b| {
        b.iter(|| from_str_with::<DynEdn>(black_box(VALUE_MIXED), &cfg).unwrap())
    });

    let value: DynEdn = from_str_with(VALUE_MIXED, &cfg).unwrap();

    group.bench_function("to_string_mixed", |b| {
        b.iter(|| to_string(black_box(&value)).unwrap())
    });

    group.bench_function("roundtrip_mixed", |b| {
        b.iter(|| {
            let v: DynEdn = from_str_with(black_box(VALUE_MIXED), &cfg).unwrap();
            to_string(&v).unwrap()
        })
    });

    group.bench_function("json_to_string_mixed", |b| {
        b.iter(|| serde_json::to_string(black_box(&value)).unwrap())
    });

    group.finish();
}

#[derive(Debug, PartialEq, Serialize, Deserialize)]
struct WrapperHeavy {
    name: EdnKeyword<'static>,
    ns: EdnSymbol<'static>,
    aliases: EdnList<String>,
    ids: EdnSet<i64>,
    marker: EdnTagged<String>,
}

fn wrapper_heavy_fixture() -> WrapperHeavy {
    WrapperHeavy {
        name: EdnKeyword::new("salt"),
        ns: EdnSymbol::new("chem/NaCl"),
        aliases: vec![
            "NaCl".into(),
            "halite".into(),
            "rock-salt".into(),
            "table-salt".into(),
        ]
        .into(),
        ids: (0..16).collect(),
        marker: EdnTagged::new(fixtures::INST_TAG, "2026-04-08T00:00:00Z".to_string()),
    }
}

fn bench_wrappers_serde(c: &mut Criterion) {
    let mut group = c.benchmark_group(if cfg!(feature = "jiff") {
        "wrappers_serde"
    } else {
        "wrappers_serde_user_tag"
    });

    let fixture = wrapper_heavy_fixture();
    let serialized = to_string(&fixture).unwrap();
    let cfg = permissive_config();
    assert_eq!(
        from_str_with::<WrapperHeavy>(&serialized, &cfg).unwrap(),
        fixture
    );

    group.bench_function("serialize_wrappers", |b| {
        b.iter(|| to_string(black_box(&fixture)).unwrap())
    });

    group.bench_function("deserialize_wrappers", |b| {
        b.iter(|| from_str_with::<WrapperHeavy>(black_box(&serialized), &cfg).unwrap())
    });

    group.bench_function("roundtrip_wrappers", |b| {
        b.iter(|| {
            let s = to_string(black_box(&fixture)).unwrap();
            from_str_with::<WrapperHeavy>(&s, &cfg).unwrap()
        })
    });

    group.finish();
}

criterion_group!(
    benches,
    bench_parse_atoms,
    bench_parse_collections,
    bench_read_all,
    bench_conformance,
    bench_tagged_keys,
    bench_enum_shapes,
    bench_display,
    bench_nested_ordering,
    bench_roundtrip,
    bench_deserialize,
    bench_serialize,
    bench_stream_throughput,
    bench_map_lookup,
    bench_value_native,
    bench_value_serde,
    bench_wrappers_serde,
);
criterion_main!(benches);
