//! Simple-path predicate readings over an atom pair in a molecule.

use std::ops::ControlFlow;

use smallvec::SmallVec;
use umol_graph_core::{NodeId, PathEnumerationAlgorithm, ShortestPathAlgorithm};

use super::super::bond::BondForm;
use super::super::boolean::BooleanValue;
use super::super::components::ConnectedComponents;
use super::super::constraint::PathExpr;
use super::super::id::{AtomId, BondId};
use super::super::molecule::Molecule;
use super::super::num::NumForm;
use super::super::ring::RingSet;
use super::super::traits::{Lattice, Normalize};

/// Stateless simple-path reading over an ordered pair of atoms `(start, end)`
/// in a [`Molecule`]'s localized-bond topology.
///
/// Construct via [`Molecule::path`]. Attach ring context with
/// [`Self::with_rings`] when evaluating expressions containing ring predicates
/// (`PathExpr::needs_rings`). Attach precomputed [`ConnectedComponents`]
/// with [`Self::with_components`] to accelerate reachability and disconnected
/// short-circuiting to `O(1)`; omitting components falls back to single-pair
/// traversal.
///
/// # Semantic properties
///
/// - Paths are simple paths (no repeated vertices) over localized bonds only;
///   overlays do not carry paths.
/// - For `start == end`, the only simple path is the trivial 0-edge path.
/// - `satisfies(expr)` holds iff `evaluate_complete(expr) == BooleanValue::True`.
/// - `is_compatible(expr)` holds iff `evaluate(expr) != BooleanValue::False`.
/// - Attaching a matching [`ConnectedComponents`] preserves every reading.
///   Mismatched components do not panic but have no specified semantic result.
#[derive(Clone, Copy, Debug)]
pub struct PathView<'a> {
    molecule: &'a Molecule,
    start: AtomId,
    end: AtomId,
    rings: Option<&'a RingSet>,
    components: Option<&'a ConnectedComponents>,
}

impl<'a> PathView<'a> {
    pub(crate) fn new(molecule: &'a Molecule, start: AtomId, end: AtomId) -> Self {
        Self {
            molecule,
            start,
            end,
            rings: None,
            components: None,
        }
    }

    /// Start atom of this pair view.
    pub fn start(&self) -> AtomId {
        self.start
    }

    /// End atom of this pair view.
    pub fn end(&self) -> AtomId {
        self.end
    }

    /// Attach ring context required for `#R` predicates in [`PathExpr`].
    pub fn with_rings(mut self, rings: &'a RingSet) -> Self {
        self.rings = Some(rings);
        self
    }

    /// Attach precomputed localized-bond connected components for `O(1)`
    /// reachability and disconnected short-circuiting.
    pub fn with_components(mut self, components: &'a ConnectedComponents) -> Self {
        self.components = Some(components);
        self
    }

    /// Whether this pair definitely satisfies `expr` under closed
    /// (`evidenced_complete`) bond readings — the query-against-host reading
    /// used by substructure matching.
    ///
    /// # Panics
    ///
    /// Panics if `expr.needs_rings()` is `true` and [`Self::with_rings`] was
    /// not called.
    pub fn satisfies(&self, expr: &PathExpr) -> bool {
        self.check_rings(expr);
        let (step, lengths) = self.compile_expr(expr);
        match lengths {
            PathLengthSet::Symbolic => false,
            _ => self.path_exists(step, &lengths, BondStepMode::Definite, true),
        }
    }

    /// Whether `expr` is compatible with this pair under open (`evidenced`)
    /// bond readings — the narrowing-admissibility reading.
    ///
    /// # Panics
    ///
    /// Panics if `expr.needs_rings()` is `true` and [`Self::with_rings`] was
    /// not called.
    pub fn is_compatible(&self, expr: &PathExpr) -> bool {
        self.check_rings(expr);
        let (step, lengths) = self.compile_expr(expr);
        match lengths {
            PathLengthSet::Symbolic => true,
            _ => self.path_exists(step, &lengths, BondStepMode::Compatible, false),
        }
    }

    /// Evaluate `expr` to a 3-valued [`BooleanValue`] under open (`evidenced`)
    /// bond readings.
    ///
    /// # Panics
    ///
    /// Panics if `expr.needs_rings()` is `true` and [`Self::with_rings`] was
    /// not called.
    pub fn evaluate(&self, expr: &PathExpr) -> BooleanValue {
        self.evaluate_with_closure(expr, false)
    }

    /// Evaluate `expr` to a 3-valued [`BooleanValue`] under closed
    /// (`evidenced_complete`) bond readings.
    ///
    /// # Panics
    ///
    /// Panics if `expr.needs_rings()` is `true` and [`Self::with_rings`] was
    /// not called.
    pub fn evaluate_complete(&self, expr: &PathExpr) -> BooleanValue {
        self.evaluate_with_closure(expr, true)
    }

    fn evaluate_with_closure(&self, expr: &PathExpr, complete: bool) -> BooleanValue {
        self.check_rings(expr);
        let (step, lengths) = self.compile_expr(expr);
        if matches!(lengths, PathLengthSet::Symbolic) {
            return BooleanValue::Unknown;
        }
        if self.path_exists(step, &lengths, BondStepMode::Definite, complete) {
            BooleanValue::True
        } else if step.is_undetermined() {
            BooleanValue::False
        } else if self.path_exists(step, &lengths, BondStepMode::Compatible, complete) {
            BooleanValue::Unknown
        } else {
            BooleanValue::False
        }
    }

    fn check_rings(&self, expr: &PathExpr) {
        assert!(
            !expr.needs_rings() || self.rings.is_some(),
            "ring context required to evaluate ring predicate in PathExpr; attach with PathView::with_rings",
        );
    }

    fn compile_expr<'e>(&self, expr: &'e PathExpr) -> (&'e BondForm, PathLengthSet) {
        let mut repeats: SmallVec<[&'e NumForm; 4]> = SmallVec::new();
        let mut cursor = expr;
        let step = loop {
            match cursor {
                PathExpr::Bond(bond) => break bond,
                PathExpr::Repeat { expr: inner, count } => {
                    repeats.push(count);
                    cursor = inner;
                }
            }
        };
        repeats.reverse();
        let lengths = PathLengthSet::from_repeats(&repeats, self.molecule.atoms().count());
        (step, lengths)
    }

    fn path_exists(
        &self,
        step: &BondForm,
        lengths: &PathLengthSet,
        mode: BondStepMode,
        complete: bool,
    ) -> bool {
        if self.start == self.end {
            return lengths.admits(0);
        }
        let Some(max_len) = lengths.max_positive() else {
            return false;
        };
        if lengths.is_single_step() {
            return self.single_step_matches(step, mode, complete);
        }

        if let Some(components) = self.components {
            if components.same_component(self.start, self.end) == Some(false) {
                return false;
            }
        }

        let start = NodeId::from(self.start);
        let end = NodeId::from(self.end);
        let graph = self.molecule.raw_graph();

        if step.is_undetermined() {
            if let Some(prefix_max) = lengths.prefix_max() {
                if prefix_max == self.molecule.atoms().count() - 1 {
                    if let Some(components) = self.components {
                        if let Some(same) = components.same_component(self.start, self.end) {
                            return same;
                        }
                    }
                    return graph
                        .distance(start, end, None, ShortestPathAlgorithm::Bfs)
                        .is_some();
                }
                return graph
                    .distance(start, end, Some(prefix_max), ShortestPathAlgorithm::Bfs)
                    .is_some();
            }
        }

        graph
            .visit_simple_paths_between(
                start,
                end,
                max_len,
                |edge| self.bond_matches(BondId::from(edge), step, mode, complete),
                PathEnumerationAlgorithm::Dfs,
                |edges| {
                    if lengths.admits(edges.len()) {
                        ControlFlow::Break(())
                    } else {
                        ControlFlow::Continue(())
                    }
                },
            )
            .is_break()
    }

    fn single_step_matches(&self, step: &BondForm, mode: BondStepMode, complete: bool) -> bool {
        let Some(edge) = self
            .molecule
            .raw_graph()
            .find_edge(NodeId::from(self.start), NodeId::from(self.end))
        else {
            return false;
        };
        self.bond_matches(BondId::from(edge), step, mode, complete)
    }

    // Revisit once constraint readings settle: this combines inherent-field
    // lattice checks on `BondForm` with open/closed constraint readings on
    // `BondConstraintsView`.
    fn bond_matches(
        &self,
        bond_id: BondId,
        step: &BondForm,
        mode: BondStepMode,
        complete: bool,
    ) -> bool {
        if step.is_undetermined() {
            return true;
        }
        let host = self.molecule.bond(bond_id).attributes();
        let fields_ok = match mode {
            BondStepMode::Definite => step.inherent_matches(host),
            BondStepMode::Compatible => step.inherent_is_compatible(host),
        };
        if !fields_ok {
            return false;
        }
        if step.constraints.is_empty() {
            return true;
        }
        let mut reading = self.molecule.bond(bond_id).constraints();
        if let Some(rings) = self.rings {
            reading = reading.with_rings(rings);
        }
        step.constraints.iter().all(|entry| {
            let value = if complete {
                reading.evidenced_complete(entry.key())
            } else {
                reading.evidenced(entry.key())
            };
            match mode {
                BondStepMode::Definite => value.is_some_and(|host| host.satisfies(entry)),
                BondStepMode::Compatible => value.is_some_and(|host| host.is_compatible(entry)),
            }
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BondStepMode {
    Definite,
    Compatible,
}

/// Set of admissible simple-path lengths (edge counts in `0..atom_count`)
/// induced by a `PathExpr`'s `Repeat` stack.
#[derive(Debug, PartialEq, Eq)]
enum PathLengthSet {
    Symbolic,
    Range { zero: bool, min: usize, max: usize },
    Mask { allowed: Vec<bool>, max: usize },
}

impl PathLengthSet {
    fn empty() -> Self {
        Self::Range {
            zero: false,
            min: 1,
            max: 0,
        }
    }

    fn from_repeats(repeats_inner_to_outer: &[&NumForm], atom_count: usize) -> Self {
        if atom_count == 0 {
            return Self::empty();
        }
        if repeats_inner_to_outer.is_empty() {
            return if atom_count <= 1 {
                Self::empty()
            } else {
                Self::Range {
                    zero: false,
                    min: 1,
                    max: 1,
                }
            };
        }
        if repeats_inner_to_outer.len() == 1 {
            if let Some(range) = Self::from_single_repeat(repeats_inner_to_outer[0], atom_count) {
                return range;
            }
        }

        let mut current = vec![false; atom_count];
        if atom_count > 1 {
            current[1] = true;
        }
        for &count in repeats_inner_to_outer {
            match apply_repeat_layer(&current, count, atom_count) {
                Some(next) => current = next,
                None => return Self::Symbolic,
            }
        }
        Self::from_mask(current)
    }

    fn from_single_repeat(count: &NumForm, atom_count: usize) -> Option<Self> {
        let max_possible = atom_count - 1;
        let max_i64 = max_possible as i64;
        Some(match count {
            NumForm::Undetermined => Self::Range {
                zero: true,
                min: 1,
                max: max_possible,
            },
            NumForm::Lit(v) => {
                if *v < 0 || *v > max_i64 {
                    Self::empty()
                } else if *v == 0 {
                    Self::Range {
                        zero: true,
                        min: 1,
                        max: 0,
                    }
                } else {
                    let k = *v as usize;
                    Self::Range {
                        zero: false,
                        min: k,
                        max: k,
                    }
                }
            }
            NumForm::RangeFrom(lo) => {
                let zero = *lo <= 0;
                if *lo > max_i64 {
                    Self::Range {
                        zero,
                        min: 1,
                        max: 0,
                    }
                } else {
                    Self::Range {
                        zero,
                        min: (*lo).max(1) as usize,
                        max: max_possible,
                    }
                }
            }
            NumForm::RangeTo(hi) => {
                if *hi <= 0 {
                    Self::empty()
                } else if *hi == 1 {
                    Self::Range {
                        zero: true,
                        min: 1,
                        max: 0,
                    }
                } else {
                    Self::Range {
                        zero: true,
                        min: 1,
                        max: (*hi - 1).min(max_i64) as usize,
                    }
                }
            }
            NumForm::LitSet(_) | NumForm::ArithExpr(_) | NumForm::PredExpr(_) => return None,
        })
    }

    fn from_mask(allowed: Vec<bool>) -> Self {
        let zero = allowed.first().copied().unwrap_or(false);
        let mut positive = allowed
            .iter()
            .enumerate()
            .skip(1)
            .filter_map(|(d, &ok)| ok.then_some(d));
        let Some(min) = positive.next() else {
            return Self::Range {
                zero,
                min: 1,
                max: 0,
            };
        };
        let max = positive.next_back().unwrap_or(min);
        if allowed[min..=max].iter().all(|&ok| ok) {
            Self::Range { zero, min, max }
        } else {
            Self::Mask { allowed, max }
        }
    }

    fn admits(&self, len: usize) -> bool {
        match self {
            Self::Symbolic => false,
            Self::Range { zero, min, max } => {
                if len == 0 {
                    *zero
                } else {
                    len >= *min && len <= *max
                }
            }
            Self::Mask { allowed, .. } => allowed.get(len).copied().unwrap_or(false),
        }
    }

    fn max_positive(&self) -> Option<usize> {
        match self {
            Self::Symbolic => None,
            Self::Range { min, max, .. } => (*min <= *max).then_some(*max),
            Self::Mask { max, .. } => Some(*max),
        }
    }

    fn is_single_step(&self) -> bool {
        matches!(self, Self::Range { min: 1, max: 1, .. })
    }

    fn prefix_max(&self) -> Option<usize> {
        match self {
            Self::Range { min: 1, max, .. } if *max >= 1 => Some(*max),
            _ => None,
        }
    }
}

fn apply_repeat_layer(current: &[bool], count: &NumForm, atom_count: usize) -> Option<Vec<bool>> {
    let normalized = match count.clone().normalize() {
        Ok(form) => form,
        Err(_) => return Some(vec![false; atom_count]),
    };
    if matches!(normalized, NumForm::ArithExpr(_) | NumForm::PredExpr(_)) {
        return None;
    }

    let mut out = vec![false; atom_count];
    if num_admits_nonneg(&normalized, 0) {
        out[0] = true;
    }
    if !current.iter().any(|&b| b) {
        return Some(out);
    }

    let mut reachable = vec![false; atom_count];
    reachable[0] = true;
    let current_has_zero = current[0];

    for k in 1..atom_count {
        let mut next = vec![false; atom_count];
        let mut any_next = false;
        for (a, &in_reach) in reachable.iter().enumerate() {
            if !in_reach {
                continue;
            }
            for (b, &in_cur) in current.iter().enumerate() {
                if !in_cur {
                    continue;
                }
                let sum = a + b;
                if sum < atom_count {
                    next[sum] = true;
                    any_next = true;
                }
            }
        }
        if !any_next {
            break;
        }
        let unchanged = current_has_zero && next == reachable;
        reachable = next;
        if num_admits_nonneg(&normalized, k) {
            for (dst, &src) in out.iter_mut().zip(&reachable) {
                *dst |= src;
            }
        }
        if unchanged {
            if num_admits_any_ge(&normalized, k + 1) {
                for (dst, &src) in out.iter_mut().zip(&reachable) {
                    *dst |= src;
                }
            }
            return Some(out);
        }
    }

    if current_has_zero && num_admits_any_ge(&normalized, atom_count) {
        for (dst, &src) in out.iter_mut().zip(&reachable) {
            *dst |= src;
        }
    }
    Some(out)
}

fn num_admits_nonneg(form: &NumForm, k: usize) -> bool {
    let k = k as i64;
    match form {
        NumForm::Undetermined => true,
        NumForm::Lit(v) => *v == k,
        NumForm::LitSet(set) => set.contains(&k),
        NumForm::RangeFrom(lo) => k >= *lo,
        NumForm::RangeTo(hi) => k < *hi,
        NumForm::ArithExpr(_) | NumForm::PredExpr(_) => unreachable!("filtered before query"),
    }
}

fn num_admits_any_ge(form: &NumForm, min_k: usize) -> bool {
    let min_k = min_k as i64;
    match form {
        NumForm::Undetermined | NumForm::RangeFrom(_) => true,
        NumForm::Lit(v) => *v >= min_k,
        NumForm::LitSet(set) => set.iter().any(|&v| v >= min_k),
        NumForm::RangeTo(hi) => *hi > min_k,
        NumForm::ArithExpr(_) | NumForm::PredExpr(_) => unreachable!("filtered before query"),
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;
    use umol_graph_core::ConnectedComponentsAlgorithm;

    use super::*;
    use crate::ir::boolean::BooleanForm;
    use crate::ir::constraint::{BondConstraintForm, RingScope};
    use crate::ir::num::{ArithExpr, PredExpr};
    use crate::ir::operators::RelOp;
    use crate::ir::ring::{RingConfig, RingModel};
    use crate::mol_dsl;

    #[rstest]
    #[case::singleton_bond(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::bond(BondForm::default()),
        BooleanValue::False,
    )]
    #[case::singleton_repeat_zero(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(0)),
        BooleanValue::True,
    )]
    #[case::singleton_repeat_undetermined(
        mol_dsl!(r#"{:atoms ["C"] :bonds []}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Undetermined),
        BooleanValue::True,
    )]
    #[case::triangle_same_endpoint_cycle_excluded(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        BooleanValue::False,
    )]
    #[case::triangle_same_endpoint_range_from_zero(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(0)),
        BooleanValue::True,
    )]
    #[case::triangle_same_endpoint_range_to_zero(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(0)),
        BooleanValue::False,
    )]
    #[case::triangle_same_endpoint_range_to_one(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(1)),
        BooleanValue::True,
    )]
    #[case::same_endpoint_negative_count(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(-1)),
        BooleanValue::False,
    )]
    #[case::same_endpoint_empty_litset(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(
            PathExpr::bond(BondForm::default()),
            NumForm::lit_set(Vec::<i64>::new()),
        ),
        BooleanValue::False,
    )]
    fn test_path_view_same_endpoint(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.path(start, end),
            molecule.path(start, end).with_components(&components),
        ] {
            assert_eq!(view.start(), start);
            assert_eq!(view.end(), end);
            assert_eq!(view.evaluate(&expr), expected);
            assert_eq!(view.evaluate_complete(&expr), expected);
            assert_eq!(view.satisfies(&expr), expected == BooleanValue::True);
            assert_eq!(view.is_compatible(&expr), expected != BooleanValue::False);
        }
    }

    #[rstest]
    #[case::adjacent_any(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(BondForm::default()),
        BooleanValue::True,
    )]
    #[case::non_adjacent_any(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::bond(BondForm::default()),
        BooleanValue::False,
    )]
    #[case::adjacent_matching_order(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(1),
        AtomId(2),
        PathExpr::bond(BondForm::from_order(2)),
        BooleanValue::True,
    )]
    #[case::adjacent_wrong_order(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(1),
        AtomId(2),
        PathExpr::bond(BondForm::from_order(1)),
        BooleanValue::False,
    )]
    #[case::reachability_same_component(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        BooleanValue::True,
    )]
    #[case::reachability_disconnected(
        mol_dsl!(r#"{:atoms ["C" "C" "O" "N"] :bonds [[0 1 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        BooleanValue::False,
    )]
    #[case::reachability_ignores_overlays(
        mol_dsl!(r#"{:atoms ["C" "N"] :bonds [] :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}] :noncovalent-bonds [{:atoms [0 1] :attrs "Hbd"}]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        BooleanValue::False,
    )]
    #[case::range_to_half_open_admits_two(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(3)),
        BooleanValue::True,
    )]
    #[case::range_to_half_open_rejects_three(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(3)),
        BooleanValue::False,
    )]
    #[case::triangle_exact_two(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(2)),
        BooleanValue::True,
    )]
    #[case::lollipop_no_simple_path_through_end(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(4)),
        BooleanValue::False,
    )]
    #[case::range_from_two_on_cycle(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(3)),
        BooleanValue::True,
    )]
    #[case::range_from_two_on_single_edge(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(2)),
        BooleanValue::False,
    )]
    #[case::litset_lengths(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set([2, 4])),
        BooleanValue::False,
    )]
    #[case::litset_lengths_hit(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set([1, 3])),
        BooleanValue::True,
    )]
    #[case::arith_folds_to_lit(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(
            PathExpr::bond(BondForm::default()),
            NumForm::arith_expr(ArithExpr::Sum(vec![ArithExpr::Lit(1), ArithExpr::Lit(1)])),
        ),
        BooleanValue::True,
    )]
    #[case::bond_filtered_single_chain(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [0 3 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::RangeFrom(1)),
        BooleanValue::True,
    )]
    #[case::bond_filtered_blocked(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::RangeFrom(1)),
        BooleanValue::False,
    )]
    fn test_path_view_topology_and_lengths(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.path(start, end),
            molecule.path(start, end).with_components(&components),
        ] {
            assert_eq!(view.evaluate(&expr), expected);
            assert_eq!(view.evaluate_complete(&expr), expected);
            assert_eq!(view.satisfies(&expr), expected == BooleanValue::True);
            assert_eq!(view.is_compatible(&expr), expected != BooleanValue::False);
        }
    }

    #[rstest]
    #[case::two_times_two_exact_four(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]]}"#),
        AtomId(0),
        AtomId(4),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(2)),
            NumForm::Lit(2),
        ),
        BooleanValue::True,
    )]
    #[case::two_times_two_rejects_three(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(2)),
            NumForm::Lit(2),
        ),
        BooleanValue::False,
    )]
    #[case::set_two_three_repeated_twice_hits_five(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"]]}"#),
        AtomId(0),
        AtomId(5),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set([2, 3])),
            NumForm::Lit(2),
        ),
        BooleanValue::True,
    )]
    #[case::set_two_three_repeated_twice_misses_three(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::lit_set([2, 3])),
            NumForm::Lit(2),
        ),
        BooleanValue::False,
    )]
    #[case::zero_or_one_repeated_twice_hits_zero_one_two(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(2)),
            NumForm::Lit(2),
        ),
        BooleanValue::True,
    )]
    #[case::zero_or_one_repeated_twice_rejects_three(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeTo(2)),
            NumForm::Lit(2),
        ),
        BooleanValue::False,
    )]
    #[case::zero_repeated_beyond_atom_count(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(0)),
            NumForm::Lit(100),
        ),
        BooleanValue::True,
    )]
    #[case::contradiction_repeated_zero_times(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(
            PathExpr::repeat(
                PathExpr::bond(BondForm::default()),
                NumForm::lit_set(Vec::<i64>::new()),
            ),
            NumForm::Lit(0),
        ),
        BooleanValue::True,
    )]
    fn test_path_view_nested_repeat(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.path(start, end),
            molecule.path(start, end).with_components(&components),
        ] {
            assert_eq!(view.evaluate(&expr), expected);
            assert_eq!(view.evaluate_complete(&expr), expected);
            assert_eq!(view.satisfies(&expr), expected == BooleanValue::True);
            assert_eq!(view.is_compatible(&expr), expected != BooleanValue::False);
        }
    }

    #[rstest]
    #[case::undetermined_order_bond(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(BondForm::from_order(1)),
        BooleanValue::Unknown,
        BooleanValue::Unknown,
    )]
    #[case::parallel_paths_one_definite_one_undetermined(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "*"] [1 3 "*"] [0 2 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(2)),
        BooleanValue::True,
        BooleanValue::True,
    )]
    #[case::parallel_paths_one_wrong_one_undetermined(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C"] :bonds [[0 1 "*"] [1 3 "1"] [0 2 "2"] [2 3 "2"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(2)),
        BooleanValue::Unknown,
        BooleanValue::Unknown,
    )]
    #[case::aromatic_overlay_present(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*#e6"}]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
            NumForm::Lit(3),
        ),
        BooleanValue::True,
        BooleanValue::True,
    )]
    #[case::aromatic_overlay_absent_open_vs_closed(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(
            BondForm::from_order(1)
                .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ),
        BooleanValue::Unknown,
        BooleanValue::False,
    )]
    #[case::aromatic_conflict_bottom(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*#e6"}]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(
            BondForm::from_order(1)
                .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ),
        BooleanValue::False,
        BooleanValue::False,
    )]
    #[case::symbolic_arith_count(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::var("k")),
        BooleanValue::Unknown,
        BooleanValue::Unknown,
    )]
    #[case::symbolic_pred_count(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(
            PathExpr::bond(BondForm::default()),
            NumForm::pred_expr(PredExpr::Rel(
                ArithExpr::Var("k".into()),
                RelOp::Ge,
                ArithExpr::Lit(1),
            )),
        ),
        BooleanValue::Unknown,
        BooleanValue::Unknown,
    )]
    fn test_path_view_three_valued_readings(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected_open: BooleanValue,
        #[case] expected_closed: BooleanValue,
    ) {
        let view = molecule.path(start, end);
        assert_eq!(view.evaluate(&expr), expected_open);
        assert_eq!(view.evaluate_complete(&expr), expected_closed);
        assert_eq!(view.satisfies(&expr), expected_closed == BooleanValue::True);
        assert_eq!(
            view.is_compatible(&expr),
            expected_open != BooleanValue::False
        );
    }

    #[rstest]
    #[case::ring_path_in_cycle(AtomId(0), AtomId(2), BooleanValue::True)]
    #[case::exocyclic_blocked(AtomId(0), AtomId(3), BooleanValue::False)]
    fn test_path_view_ring_predicates(
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expected: BooleanValue,
    ) {
        let molecule = mol_dsl!(
            r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]]}"#
        );
        let rings = molecule
            .rings(RingModel::default(), RingConfig::default())
            .into_ring_set();
        let expr = PathExpr::repeat(
            PathExpr::bond(BondForm::from_order(1).with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
            NumForm::RangeFrom(1),
        );
        let view = molecule.path(start, end).with_rings(&rings);
        assert_eq!(view.evaluate(&expr), expected);
        assert_eq!(view.evaluate_complete(&expr), expected);
        assert_eq!(view.satisfies(&expr), expected == BooleanValue::True);
    }

    #[rstest]
    #[case::disconnected(AtomId(0), AtomId(2))]
    #[case::same_endpoint(AtomId(0), AtomId(0))]
    #[should_panic(expected = "ring context required")]
    fn test_path_view_missing_rings_error(#[case] start: AtomId, #[case] end: AtomId) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"]]}"#);
        let expr = PathExpr::bond(BondForm::from_order(1).with_constraint(
            BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
        ));
        let _ = molecule.path(start, end).satisfies(&expr);
    }

    #[rstest]
    #[case::invalid_start(AtomId(2), AtomId(0))]
    #[case::invalid_end(AtomId(0), AtomId(2))]
    #[should_panic(expected = "atom id must refer to an atom in this molecule")]
    fn test_molecule_path_invalid_atom_error(#[case] start: AtomId, #[case] end: AtomId) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let _ = molecule.path(start, end);
    }

    #[rstest]
    fn test_path_view_mismatched_components() {
        let small = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        let large = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#);
        let small_components = small
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        let expr = PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1));
        assert_eq!(
            large
                .path(AtomId(0), AtomId(2))
                .with_components(&small_components)
                .evaluate_complete(&expr),
            BooleanValue::True,
        );
    }
}
