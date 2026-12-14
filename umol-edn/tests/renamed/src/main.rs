use edn::{edn, FromEdn, ToEdn};

#[derive(Debug, PartialEq, FromEdn, ToEdn)]
#[edn(deny_unknown_fields)]
struct Reading {
    sensor: String,
    samples: Vec<i64>,
}

fn main() {
    let map = edn!({:sensor "inlet" :samples [2 5]});
    let reading = Reading::from_edn(&map).unwrap();
    assert_eq!(reading.sensor, "inlet");
    assert_eq!(reading.samples, [2, 5]);
    assert_eq!(reading.to_edn(), map);

    let text = r#"{:sensor "inlet" :samples [2 5]}"#;
    assert_eq!(Reading::from_edn_str(text).unwrap(), reading);
}
