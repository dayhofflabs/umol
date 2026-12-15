//! Requested, peak and retained heap bytes for a single operation after warmup.
//! Keep allocator instrumentation out of the Criterion timings.

mod fixtures;

use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering};

use ::serde::{Deserialize, Serialize};
#[cfg(feature = "jiff")]
use jiff::Timestamp;
use umol_edn::serde::{self, from_str, from_value, to_string, to_value, DynEdn};
use umol_edn::{
    read_all, read_string, read_string_with, DuplicateKeyPolicy, Edn, EdnKeyRef, EdnMap, EdnSeq,
    EdnSet, EdnStreamDeserializer, FormatConfig, FromEdn, ParseConfig, Reader, ToEdn,
};

struct TrackingAlloc;

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static REQUESTED: AtomicUsize = AtomicUsize::new(0);
static REQUESTS: AtomicUsize = AtomicUsize::new(0);

fn record_allocation(size: usize) {
    REQUESTED.fetch_add(size, Ordering::Relaxed);
    REQUESTS.fetch_add(1, Ordering::Relaxed);
    let live = LIVE.fetch_add(size, Ordering::Relaxed) + size;
    PEAK.fetch_max(live, Ordering::Relaxed);
}

unsafe impl GlobalAlloc for TrackingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            record_allocation(layout.size());
        }
        ptr
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let new = unsafe { System.realloc(ptr, layout, size) };
        if !new.is_null() {
            LIVE.fetch_sub(layout.size(), Ordering::Relaxed);
            record_allocation(size);
        }
        new
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) };
        LIVE.fetch_sub(layout.size(), Ordering::Relaxed);
    }
}

#[global_allocator]
static ALLOCATOR: TrackingAlloc = TrackingAlloc;

fn measure<R>(label: &str, f: impl Fn() -> R) {
    drop(black_box(f()));
    let baseline = LIVE.load(Ordering::Relaxed);
    PEAK.store(baseline, Ordering::Relaxed);
    REQUESTED.store(0, Ordering::Relaxed);
    REQUESTS.store(0, Ordering::Relaxed);

    let result = black_box(f());
    let retained = LIVE.load(Ordering::Relaxed) - baseline;
    let peak = PEAK.load(Ordering::Relaxed) - baseline;
    let bytes = REQUESTED.load(Ordering::Relaxed);
    let requests = REQUESTS.load(Ordering::Relaxed);
    drop(result);
    assert_eq!(LIVE.load(Ordering::Relaxed), baseline, "{label}");
    println!("{label:36} {requests:>10} {bytes:>12} {peak:>12} {retained:>12}");
}

#[derive(Debug, PartialEq, Deserialize, Serialize)]
struct Record {
    atoms: Vec<String>,
    bonds: Vec<(String, String, String)>,
}

const MOLECULE_SMALL: &str = r#"{:atoms ["C" "O"] :bonds [["0" "1" "single"]]}"#;

fn build_input(bytes_target: usize) -> String {
    let unit = MOLECULE_SMALL;
    let count = bytes_target / (unit.len() + 1);
    let mut s = String::with_capacity(count * (unit.len() + 1) + 1);
    s.push('[');
    for i in 0..count {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(unit);
    }
    s.push(']');
    s
}

fn run_sizes() {
    for target in [10 * 1024, 100 * 1024, 1024 * 1024, 10 * 1024 * 1024] {
        let input = build_input(target);
        println!("\nVector of records ({} bytes)", input.len());
        let from_text = || from_str::<Vec<Record>>(black_box(&input)).unwrap();
        let from_tree =
            || from_value::<Vec<Record>>(read_string(black_box(&input)).unwrap()).unwrap();
        assert_eq!(from_text(), from_tree());
        measure("serde/from_str", from_text);
        measure("read_string + serde/from_value", from_tree);
        measure("read_string", || read_string(black_box(&input)).unwrap());
    }
}

#[derive(Clone, Serialize)]
enum Sample {
    Scalar(i64),
    Vector(Vec<i64>),
}

fn run_serde() {
    let input = r#"{:atoms [C O] :bonds [["0" "1" :single]]}"#;
    let value = from_str::<Record>(input).unwrap();
    assert_eq!(
        value,
        from_value::<Record>(read_string(input).unwrap()).unwrap()
    );
    assert_eq!(
        read_string(&to_string(&value).unwrap()).unwrap(),
        to_value(&value).unwrap()
    );
    measure("deserialize/serde_from_str", || {
        from_str::<Record>(input).unwrap()
    });
    measure("deserialize/read_string", || read_string(input).unwrap());
    measure("deserialize/read_string + from_value", || {
        from_value::<Record>(read_string(input).unwrap()).unwrap()
    });
    measure("serialize/to_string", || to_string(&value).unwrap());
    measure("serialize/to_value", || to_value(&value).unwrap());
    for (label, sample) in [
        ("scalar", Sample::Scalar(5)),
        ("vector", Sample::Vector(vec![1; 64])),
    ] {
        let values = vec![sample; 1024];
        measure(&format!("enum_shapes/{label}/to_string"), || {
            to_string(&values).unwrap()
        });
        measure(&format!("enum_shapes/{label}/to_value"), || {
            to_value(&values).unwrap()
        });
        measure(&format!("enum_shapes/{label}/to_string_pretty"), || {
            serde::to_string_pretty(&values).unwrap()
        });
    }

    let stream = format!("{input}\n").repeat(1000);
    measure("serde/iter_1k", || {
        for item in serde::EdnStreamDeserializer::<Record>::new(&stream) {
            black_box(item.unwrap());
        }
    });
    measure("serde/read_all + from_value_1k", || {
        for item in read_all(&stream).unwrap() {
            black_box(from_value::<Record>(item).unwrap());
        }
    });
}

fn run_conformance() {
    let ascii = (0..1024)
        .map(|i| format!(":val-{i}"))
        .collect::<Vec<_>>()
        .join(" ");
    let (datalog_label, datalog, _) = fixtures::datalog();
    for (label, input) in [(datalog_label, datalog), ("ascii", ascii.as_str())] {
        measure(&format!("{label}/read_all"), || read_all(input).unwrap());
        measure(&format!("{label}/iter"), || {
            for item in Reader::new(input) {
                black_box(item.unwrap());
            }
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
    let repeated = format!("{} :n 4}}", &map[..map.len() - 1]);
    measure("duplicates/check", || read_string(&map).unwrap());
    measure("duplicates/last_wins", || {
        read_string_with(&map, &last_wins).unwrap()
    });
    measure("duplicates/reject_last", || {
        read_string(&repeated).unwrap_err()
    });

    let rows = format!("[{}]", "[1 2 3] ".repeat(1024));
    let flat = format!("[{}]", "1 ".repeat(1024));
    let measure_form = |label: &str, form: &str| {
        let discard = format!("#_ {form} nil");
        measure(&format!("{label}/tree"), || read_string(form).unwrap());
        measure(&format!("{label}/skip"), || {
            EdnStreamDeserializer::new(form).read_skip_value().unwrap()
        });
        measure(&format!("{label}/slice"), || {
            EdnStreamDeserializer::new(form).read_value_slice().unwrap()
        });
        measure(&format!("{label}/discard"), || {
            read_string(&discard).unwrap()
        });
    };
    measure_form("vector", &rows);
    measure_form("flat", &flat);
    measure("flat/Edn", || Edn::from_edn_str(&flat).unwrap());
    measure("flat/EdnSeq", || EdnSeq::from_edn_str(&flat).unwrap());
    measure("flat/DynEdn", || DynEdn::from_edn_str(&flat).unwrap());
    measure("flat/serde/Vec<i64>", || {
        from_str::<Vec<i64>>(&flat).unwrap()
    });
    let vector = read_string(&flat).unwrap();
    let wide = FormatConfig {
        line_width: Some(4096),
        ..Default::default()
    };
    assert_eq!(vector.to_string_with(&wide), vector.to_string());
    measure("flat/Display", || vector.to_string());
    measure("flat/to_string_with", || vector.to_string_with(&wide));
    let fmt = FormatConfig::default();
    for (label, input) in fixtures::SORTED_COLLECTIONS {
        let value = read_string(input).unwrap();
        measure(&format!("{label}/Display"), || value.to_string());
        measure(&format!("{label}/to_string_with"), || {
            value.to_string_with(&fmt)
        });
    }
    let mut integers = String::from("#{");
    for i in 0..1024 {
        integers.push_str(&format!(" {i}"));
    }
    integers.push('}');
    measure("set/1024/serde/DynEdn", || {
        from_str::<DynEdn>(&integers).unwrap()
    });
    for (label, input) in [
        ("flat", flat.as_str()),
        ("map", "{:a 1 :b 2}"),
        ("set", "#{:a :b}"),
        ("tags", "#a/b #a/b #a/b 1"),
    ] {
        let tree = read_string(input).unwrap();
        measure(&format!("{label}/clone"), || tree.clone());
        measure(&format!("{label}/to_edn"), || tree.to_edn());
        measure(&format!("{label}/DynEdn_from_tree"), || DynEdn::from(&tree));
    }
    for size in [16, 1024] {
        let mut keys = String::from("{");
        let mut members = String::from("#{");
        for i in 0..size {
            keys.push_str(&format!(" :k{i} 1"));
            members.push_str(&format!(" :k{i}"));
        }
        keys.push('}');
        members.push('}');
        measure_form(&format!("map/{size}"), &keys);
        measure_form(&format!("set/{size}"), &members);
        measure(&format!("map/{size}/EdnMap"), || {
            EdnMap::from_edn_str(&keys).unwrap()
        });
        measure(&format!("set/{size}/EdnSet"), || {
            EdnSet::from_edn_str(&members).unwrap()
        });
    }
    #[cfg(feature = "bignum")]
    for exponent in [10, 100_000, -10, -100_000] {
        let input = format!("#{{1e{exponent}M}}");
        measure(&format!("decimal/set/1e{exponent}M"), || {
            read_string(&input).unwrap()
        });
    }
    for (label, key) in [("simple", ":k"), ("structured", "[:k]")] {
        let input = format!("{{{key} {rows}}}");
        let value = read_string(&input).unwrap();
        let other = value.clone();
        measure(&format!("singleton/{label}"), || value.cmp(&other));
    }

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
        for (label, input) in [("small", "{:n 3}"), ("ignored", map.as_str())] {
            let tree = read_string(input).unwrap();
            measure(&format!("{label}/from_edn"), || {
                Number::from_edn(&tree).unwrap()
            });
            measure(&format!("{label}/tree_then_from_edn"), || {
                Number::from_edn(&read_string(input).unwrap()).unwrap()
            });
            measure(&format!("{label}/generated"), || {
                Number::from_edn_str(input).unwrap()
            });
        }
        let record = format!("{{:rows {rows}}}");
        measure("rows/tree_then_from_edn", || {
            Rows::from_edn(&read_string(&record).unwrap()).unwrap()
        });
        measure("rows/generated", || Rows::from_edn_str(&record).unwrap());
        let nested = format!("{{:data {record}}}");
        measure("data/tree_then_from_edn", || {
            Data::from_edn(&read_string(&nested).unwrap()).unwrap()
        });
        measure("data/generated", || Data::from_edn_str(&nested).unwrap());
    }
}

fn run_tags() {
    let seconds = (0..1024).map(|i| i * 613 % 1024);
    let inst: Vec<_> = seconds
        .clone()
        .map(|s| format!("2026-02-01T00:{:02}:{:02}.123456789+01:00", s / 60, s % 60))
        .collect();
    let uuid: Vec<_> = seconds
        .map(|s| format!("00000000-0000-4000-8000-{s:012x}"))
        .collect();
    #[cfg(feature = "jiff")]
    measure("instant_conversion", || {
        for timestamp in &inst {
            black_box(timestamp.parse::<Timestamp>().unwrap());
        }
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
        measure(&format!("{tag}/parse"), || read_string(&input).unwrap());
        measure(&format!("{tag}/lookup"), || {
            for key in &keys {
                black_box(map.get_ref(EdnKeyRef::from(key)));
            }
        });
        measure(&format!("{tag}/display"), || value.to_string());
    }
    let cfg = ParseConfig {
        allow_unqualified_user_tags: true,
        ..Default::default()
    };
    let vector = format!("[{}]", "1 ".repeat(64));
    for (label, payload) in [("scalar", "5"), ("vector", vector.as_str())] {
        for (shape, item) in [
            ("tagged", format!("#Circle {payload}")),
            ("map", format!("{{:Circle {payload}}}")),
        ] {
            let input = format!("[{}]", vec![item; 1024].join(" "));
            measure(&format!("enum_shapes/{label}/{shape}"), || {
                read_string_with(&input, &cfg).unwrap()
            });
        }
    }
}

fn main() {
    println!("Heap bytes excluding input, counting reallocations at the full new size");
    println!(
        "{:36} {:>10} {:>12} {:>12} {:>12}",
        "Operation", "Requests", "Requested", "Peak", "Retained"
    );
    run_serde();
    run_conformance();
    run_tags();
    run_sizes();
}
