//! Inputs shared by the timing and allocation benchmarks.

pub const INST_TAG: &str = if cfg!(feature = "jiff") {
    "inst"
} else {
    "app/inst"
};
pub const UUID_TAG: &str = if cfg!(feature = "uuid") {
    "uuid"
} else {
    "app/uuid"
};

pub fn datalog() -> (&'static str, &'static str, usize) {
    let input = include_str!("datalog.edn");
    if cfg!(feature = "jiff") {
        ("datalog", input, 12)
    } else {
        // Only the final query contains an instant.
        let (queries, _) = input.trim_end().rsplit_once('\n').unwrap();
        ("datalog_no_inst", queries, 11)
    }
}
