//! Internal simple-path evaluation engine backing `MoleculeConstraintsView::derived`,
//! `MoleculeConstraintsView::derived_complete`, and `MoleculeConstraintsView::satisfies` for
//! `MoleculeConstraint::Path`.

use std::ops::ControlFlow;

use smallvec::SmallVec;
use umol_graph_core::{NodeId, PathEnumerationAlgorithm, ShortestPathAlgorithm};

use super::MoleculeConstraintsView;
use crate::ir::bond::BondForm;
use crate::ir::boolean::BooleanValue;
use crate::ir::components::ConnectedComponents;
use crate::ir::constraint::PathExpr;
use crate::ir::id::{AtomId, BondId};
use crate::ir::molecule::Molecule;
use crate::ir::num::NumForm;
use crate::ir::ring::RingSet;
use crate::ir::traits::{Lattice, Normalize};

impl<'a> MoleculeConstraintsView<'a> {
    pub(super) fn derived_path(
        &self,
        start: AtomId,
        end: AtomId,
        expr: &PathExpr,
        complete: bool,
    ) -> BooleanValue {
        assert!(
            self.molecule.atoms().contains(start),
            "start atom id must refer to an atom in this molecule",
        );
        assert!(
            self.molecule.atoms().contains(end),
            "end atom id must refer to an atom in this molecule",
        );
        assert!(
            !expr.has_ring_constraints() || self.rings.is_some(),
            "ring context required to evaluate ring predicate in PathExpr; attach with MoleculeConstraintsView::with_rings",
        );
        let (step, lengths) = compile_expr(expr, self.molecule.atoms().count());
        if matches!(lengths, PathLengthSet::Symbolic) {
            return BooleanValue::Unknown;
        }
        if path_exists(
            self.molecule,
            start,
            end,
            step,
            &lengths,
            self.rings,
            self.components,
            BondStepMode::Definite,
            complete,
        ) {
            BooleanValue::True
        } else if step.is_undetermined() {
            BooleanValue::False
        } else if path_exists(
            self.molecule,
            start,
            end,
            step,
            &lengths,
            self.rings,
            self.components,
            BondStepMode::Compatible,
            complete,
        ) {
            BooleanValue::Unknown
        } else {
            BooleanValue::False
        }
    }
}

fn compile_expr(expr: &PathExpr, atom_count: usize) -> (&BondForm, PathLengthSet) {
    let mut repeats: SmallVec<[&NumForm; 4]> = SmallVec::new();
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
    let lengths = PathLengthSet::from_repeats(&repeats, atom_count);
    (step, lengths)
}

#[allow(clippy::too_many_arguments)]
fn path_exists(
    molecule: &Molecule,
    start: AtomId,
    end: AtomId,
    step: &BondForm,
    lengths: &PathLengthSet,
    rings: Option<&RingSet>,
    components: Option<&ConnectedComponents>,
    mode: BondStepMode,
    complete: bool,
) -> bool {
    if start == end {
        return lengths.admits(0);
    }
    let Some(max_len) = lengths.max_positive() else {
        return false;
    };
    if lengths.is_single_step() {
        return single_step_matches(molecule, start, end, step, rings, mode, complete);
    }

    if let Some(components) = components {
        if components.same_component(start, end) == Some(false) {
            return false;
        }
    }

    let start_node = NodeId::from(start);
    let end_node = NodeId::from(end);
    let graph = molecule.raw_graph();

    if step.is_undetermined() {
        if let Some(prefix_max) = lengths.prefix_max() {
            if prefix_max == molecule.atoms().count() - 1 {
                if let Some(components) = components {
                    if let Some(same) = components.same_component(start, end) {
                        return same;
                    }
                }
                return graph
                    .distance(start_node, end_node, None, ShortestPathAlgorithm::Bfs)
                    .is_some();
            }
            return graph
                .distance(
                    start_node,
                    end_node,
                    Some(prefix_max),
                    ShortestPathAlgorithm::Bfs,
                )
                .is_some();
        }
    }

    graph
        .visit_simple_paths_between(
            start_node,
            end_node,
            max_len,
            |edge| bond_matches(molecule, BondId::from(edge), step, rings, mode, complete),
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

fn single_step_matches(
    molecule: &Molecule,
    start: AtomId,
    end: AtomId,
    step: &BondForm,
    rings: Option<&RingSet>,
    mode: BondStepMode,
    complete: bool,
) -> bool {
    let Some(edge) = molecule
        .raw_graph()
        .find_edge(NodeId::from(start), NodeId::from(end))
    else {
        return false;
    };
    bond_matches(molecule, BondId::from(edge), step, rings, mode, complete)
}

// Revisit once constraint readings settle: this combines inherent-field
// lattice checks on `BondForm` with open/closed constraint readings on
// `BondConstraintsView`.
fn bond_matches(
    molecule: &Molecule,
    bond_id: BondId,
    step: &BondForm,
    rings: Option<&RingSet>,
    mode: BondStepMode,
    complete: bool,
) -> bool {
    if step.is_undetermined() {
        return true;
    }
    let host = molecule.bond(bond_id).attributes();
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
    let mut reading = molecule.bond(bond_id).constraints();
    if let Some(rings) = rings {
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
    if normalized.is_expr() {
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
    use crate::ir::constraint::{BondConstraintForm, MoleculeConstraint, RingScope};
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
    fn test_molecule_constraints_view_derived_path_same_endpoint(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let constraint = MoleculeConstraint::Path { start, end, expr };
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.constraints(),
            molecule.constraints().with_components(&components),
        ] {
            assert_eq!(view.derived(&constraint), expected);
            assert_eq!(view.derived_complete(&constraint), expected);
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
    fn test_molecule_constraints_view_derived_path(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let constraint = MoleculeConstraint::Path { start, end, expr };
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.constraints(),
            molecule.constraints().with_components(&components),
        ] {
            assert_eq!(view.derived(&constraint), expected);
            assert_eq!(view.derived_complete(&constraint), expected);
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
    fn test_molecule_constraints_view_derived_path_nested_repeat(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected: BooleanValue,
    ) {
        let constraint = MoleculeConstraint::Path { start, end, expr };
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for view in [
            molecule.constraints(),
            molecule.constraints().with_components(&components),
        ] {
            assert_eq!(view.derived(&constraint), expected);
            assert_eq!(view.derived_complete(&constraint), expected);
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
            PathExpr::bond(
                BondForm::from_order(1)
                    .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            ),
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
    fn test_molecule_constraints_view_derived_path_partial(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] expected_open: BooleanValue,
        #[case] expected_closed: BooleanValue,
    ) {
        let constraint = MoleculeConstraint::Path { start, end, expr };
        let view = molecule.constraints();
        assert_eq!(view.derived(&constraint), expected_open);
        assert_eq!(view.derived_complete(&constraint), expected_closed);
    }

    #[rstest]
    #[case::ring_path_in_cycle(AtomId(0), AtomId(2), BooleanValue::True)]
    #[case::exocyclic_blocked(AtomId(0), AtomId(3), BooleanValue::False)]
    fn test_molecule_constraints_view_derived_path_rings(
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
        let constraint = MoleculeConstraint::Path {
            start,
            end,
            expr: PathExpr::repeat(
                PathExpr::bond(BondForm::from_order(1).with_constraint(
                    BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
                )),
                NumForm::RangeFrom(1),
            ),
        };
        let view = molecule.constraints().with_rings(&rings);
        assert_eq!(view.derived(&constraint), expected);
        assert_eq!(view.derived_complete(&constraint), expected);
    }

    #[rstest]
    #[case::disconnected(AtomId(0), AtomId(2))]
    #[case::same_endpoint(AtomId(0), AtomId(0))]
    #[should_panic(expected = "ring context required")]
    fn test_molecule_constraints_view_derived_path_missing_rings_error(
        #[case] start: AtomId,
        #[case] end: AtomId,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"]]}"#);
        let constraint = MoleculeConstraint::Path {
            start,
            end,
            expr: PathExpr::bond(BondForm::from_order(1).with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
        };
        let _ = molecule.constraints().derived_complete(&constraint);
    }

    #[rstest]
    #[case::invalid_start(AtomId(2), AtomId(0))]
    #[case::invalid_end(AtomId(0), AtomId(2))]
    #[should_panic(expected = "atom id must refer to an atom in this molecule")]
    fn test_molecule_constraints_view_derived_path_invalid_atom_error(
        #[case] start: AtomId,
        #[case] end: AtomId,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let constraint = MoleculeConstraint::Path {
            start,
            end,
            expr: PathExpr::bond(BondForm::default()),
        };
        let _ = molecule.constraints().derived(&constraint);
    }

    #[rstest]
    fn test_molecule_constraints_view_derived_path_mismatched_components() {
        let small = mol_dsl!(r#"{:atoms ["C"] :bonds []}"#);
        let large = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#);
        let small_components = small
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        let constraint = MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(2),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        };
        assert_eq!(
            large
                .constraints()
                .with_components(&small_components)
                .derived_complete(&constraint),
            BooleanValue::True,
        );
    }

    #[rstest]
    #[case::adjacent_any(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(BondForm::default()),
        false,
        true,
    )]
    #[case::non_adjacent_any(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::bond(BondForm::default()),
        false,
        false,
    )]
    #[case::matching_order(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(1),
        AtomId(2),
        PathExpr::bond(BondForm::from_order(2)),
        false,
        true,
    )]
    #[case::wrong_order(
        mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "2"]]}"#),
        AtomId(1),
        AtomId(2),
        PathExpr::bond(BondForm::from_order(1)),
        false,
        false,
    )]
    #[case::partial_bond_unknown_is_false(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "*"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(BondForm::from_order(2)),
        false,
        false,
    )]
    #[case::aromatic_overlay_present(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]] :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "*#e6"}]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::bond(
                BondForm::from_order(1)
                    .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
            ),
            NumForm::Lit(3),
        ),
        false,
        true,
    )]
    #[case::aromatic_overlay_absent_closed(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::bond(
            BondForm::from_order(1)
                .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        ),
        false,
        false,
    )]
    #[case::ring_path_in_cycle(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(2),
        PathExpr::repeat(
            PathExpr::bond(BondForm::from_order(1).with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
            NumForm::RangeFrom(1),
        ),
        true,
        true,
    )]
    #[case::ring_path_exocyclic_blocked(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [2 3 "1"]]}"#),
        AtomId(0),
        AtomId(3),
        PathExpr::repeat(
            PathExpr::bond(BondForm::from_order(1).with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
            NumForm::RangeFrom(1),
        ),
        true,
        false,
    )]
    #[case::same_endpoint_repeat_zero(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Lit(0)),
        false,
        true,
    )]
    #[case::same_endpoint_bond_false(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(0),
        PathExpr::bond(BondForm::default()),
        false,
        false,
    )]
    #[case::symbolic_count_false(
        mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#),
        AtomId(0),
        AtomId(1),
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::var("k")),
        false,
        false,
    )]
    fn test_molecule_constraints_view_satisfies_path(
        #[case] molecule: Molecule,
        #[case] start: AtomId,
        #[case] end: AtomId,
        #[case] expr: PathExpr,
        #[case] attach_rings: bool,
        #[case] expected: bool,
    ) {
        let constraint = MoleculeConstraint::Path { start, end, expr };
        let rings = attach_rings.then(|| {
            molecule
                .rings(RingModel::default(), RingConfig::default())
                .into_ring_set()
        });
        let components = molecule
            .graph()
            .connected_components(ConnectedComponentsAlgorithm::Bfs);
        for with_comp in [false, true] {
            let mut view = molecule.constraints();
            if let Some(ring_set) = rings.as_ref() {
                view = view.with_rings(ring_set);
            }
            if with_comp {
                view = view.with_components(&components);
            }
            let satisfied = view.satisfies(&constraint);
            assert_eq!(satisfied, expected);
            assert_eq!(
                satisfied,
                view.derived_complete(&constraint) == BooleanValue::True,
            );
        }
    }

    #[rstest]
    #[case::disconnected(AtomId(0), AtomId(2))]
    #[case::same_endpoint(AtomId(0), AtomId(0))]
    #[should_panic(expected = "ring context required")]
    fn test_molecule_constraints_view_satisfies_path_missing_rings_error(
        #[case] start: AtomId,
        #[case] end: AtomId,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"]]}"#);
        let constraint = MoleculeConstraint::Path {
            start,
            end,
            expr: PathExpr::bond(BondForm::from_order(1).with_constraint(
                BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)),
            )),
        };
        let _ = molecule.constraints().satisfies(&constraint);
    }

    #[rstest]
    #[case::invalid_start(AtomId(2), AtomId(0))]
    #[case::invalid_end(AtomId(0), AtomId(2))]
    #[should_panic(expected = "atom id must refer to an atom in this molecule")]
    fn test_molecule_constraints_view_satisfies_path_invalid_atom_error(
        #[case] start: AtomId,
        #[case] end: AtomId,
    ) {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let constraint = MoleculeConstraint::Path {
            start,
            end,
            expr: PathExpr::bond(BondForm::default()),
        };
        let _ = molecule.constraints().satisfies(&constraint);
    }
}
