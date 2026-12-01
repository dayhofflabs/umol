//! Bond forms and updates shared across crates.

use strum::VariantArray;
use umol_graph_ir_macros::{Lattice, Normalize};

use super::constraint::{BondConstraintForm, BondConstraintsForm};
use super::num::NumForm;
use super::spin::{UnpairedElectronsForm, UnpairedElectronsUpdate};
use super::traits::{AsColor, Lattice, Normalize, ReframeKind};

/// Bond form: structural representation of a bond plus bond-level constraints
/// (aromatic flag, ring membership).
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Normalize, Lattice)]
pub struct BondForm {
    pub order: NumForm,
    pub charge: NumForm,
    pub unpaired_electrons: UnpairedElectronsForm,
    pub constraints: BondConstraintsForm,
}

/// Attribute update for a localized bond. Scalar fields are optional, unpaired-electron components
/// are updated independently, and undetermined constraints remove their key.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BondUpdate {
    pub order: Option<NumForm>,
    pub charge: Option<NumForm>,
    pub unpaired_electrons: UnpairedElectronsUpdate,
    pub constraints: BondConstraintsForm,
}

/// Field discriminants of [`BondForm`], mirroring `BondFieldChange`'s variants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, VariantArray)]
pub enum BondFieldKind {
    Order,
    Charge,
    UnpairedElectrons,
}

impl BondFieldKind {
    /// The behavior of the field under an action on the participant frame of its entity.
    pub fn reframe_kind(self) -> ReframeKind {
        match self {
            Self::Order | Self::Charge | Self::UnpairedElectrons => ReframeKind::Independent,
        }
    }
}

impl BondForm {
    pub fn new(order: NumForm) -> Self {
        Self {
            order,
            charge: NumForm::default(),
            unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::new(),
        }
    }

    pub fn from_order(order: u8) -> Self {
        Self::new(NumForm::Lit(order as i64))
    }

    pub fn with_order(mut self, order: impl Into<NumForm>) -> Self {
        self.order = order.into();
        self
    }

    pub fn with_charge(mut self, charge: impl Into<NumForm>) -> Self {
        self.charge = charge.into();
        self
    }

    pub fn with_unpaired_electrons(
        mut self,
        unpaired_electrons: impl Into<UnpairedElectronsForm>,
    ) -> Self {
        self.unpaired_electrons = unpaired_electrons.into();
        self
    }

    /// Add a single constraint, replacing any existing entry of the same
    /// key (last-wins per `BondConstraintsForm::set`). Chainable.
    pub fn with_constraint(mut self, constraint: impl Into<BondConstraintForm>) -> Self {
        self.constraints.set(constraint.into());
        self
    }

    /// Add each constraint from the iterator, replacing any existing entry
    /// of the same key (last-wins per `BondConstraintsForm::set`). Does not
    /// clear existing constraints; use `bond.constraints.clear()` or direct
    /// field assignment for wipe-and-replace.
    pub fn with_constraints<I>(mut self, constraints: I) -> Self
    where
        I: IntoIterator,
        I::Item: Into<BondConstraintForm>,
    {
        self.constraints
            .extend(constraints.into_iter().map(Into::into));
        self
    }

    /// Fill non-principal inherent fields bearing `Undetermined`. charge → `Lit(0)`;
    /// unpaired electrons → high-spin default.
    pub fn into_concrete(mut self) -> Self {
        if self.charge.is_undetermined() {
            self.charge = NumForm::Lit(0);
        }
        if self.unpaired_electrons.is_undetermined() {
            self.unpaired_electrons = self.unpaired_electrons.into_high_spin();
        }
        self
    }

    /// Return true exactly when the stored bond order is [`NumForm::Undetermined`].
    pub fn is_wildcard(&self) -> bool {
        self.order.is_undetermined()
    }

    /// Return true if every inherent field is ground, constraints are ignored.
    pub fn is_concrete(&self) -> bool {
        let BondForm {
            order,
            charge,
            unpaired_electrons,
            constraints: _,
        } = self;
        order.is_ground() && charge.is_ground() && unpaired_electrons.is_ground()
    }

    // Revisit once constraint readings settle: molecule-backed bond matching
    // currently splits inherent-field lattice checks here from constraint
    // readings on `BondConstraintsView`.
    pub(crate) fn inherent_matches(&self, target: &Self) -> bool {
        let BondForm {
            order,
            charge,
            unpaired_electrons,
            constraints: _,
        } = self;
        order.matches(&target.order)
            && charge.matches(&target.charge)
            && unpaired_electrons.matches(&target.unpaired_electrons)
    }

    pub(crate) fn inherent_is_compatible(&self, other: &Self) -> bool {
        let BondForm {
            order,
            charge,
            unpaired_electrons,
            constraints: _,
        } = self;
        order.is_compatible(&other.order)
            && charge.is_compatible(&other.charge)
            && unpaired_electrons.is_compatible(&other.unpaired_electrons)
    }

    /// Apply an attribute update, leaving omitted leaves and constraint keys unchanged.
    pub fn update(&self, update: &BondUpdate) -> Self {
        let mut constraints = self.constraints.clone();
        constraints.update(&update.constraints);
        BondForm {
            order: update.order.clone().unwrap_or_else(|| self.order.clone()),
            charge: update.charge.clone().unwrap_or_else(|| self.charge.clone()),
            unpaired_electrons: self.unpaired_electrons.update(&update.unpaired_electrons),
            constraints,
        }
    }

    /// Derive the minimal normalized attribute update carrying `self` to `other`.
    pub fn difference_to(&self, other: &Self) -> BondUpdate {
        let mut constraints = BondConstraintsForm::new();
        for new in other.constraints.iter() {
            if self
                .constraints
                .get(new.key())
                .is_none_or(|old| !old.normalized_eq(new))
            {
                constraints.set(new.clone());
            }
        }
        for old in self.constraints.iter() {
            if other.constraints.get(old.key()).is_none() {
                constraints.set(old.as_undetermined());
            }
        }
        BondUpdate {
            order: (!self.order.normalized_eq(&other.order)).then(|| other.order.clone()),
            charge: (!self.charge.normalized_eq(&other.charge)).then(|| other.charge.clone()),
            unpaired_electrons: self
                .unpaired_electrons
                .difference_to(&other.unpaired_electrons),
            constraints,
        }
    }
}

impl From<&str> for BondForm {
    fn from(s: &str) -> Self {
        s.parse().expect("invalid bond string")
    }
}

/// The inherent fields and constraint container of a [`BondForm`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct BondColor<'a>(&'a BondForm);

/// The field color of [`BondForm`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct BondFieldColor<'a> {
    order: &'a NumForm,
    charge: &'a NumForm,
    unpaired_electrons: &'a UnpairedElectronsForm,
}

impl AsColor for BondForm {
    type Color<'a> = BondColor<'a>;
    type FieldColor<'a> = BondFieldColor<'a>;

    fn as_color(&self) -> Self::Color<'_> {
        BondColor(self)
    }

    fn as_field_color(&self) -> Self::FieldColor<'_> {
        BondFieldColor {
            order: &self.order,
            charge: &self.charge,
            unpaired_electrons: &self.unpaired_electrons,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;
    use std::hash::{DefaultHasher, Hash, Hasher};
    use std::mem::size_of;

    use pretty_assertions::assert_eq;
    use rstest::*;

    use super::*;
    use crate::ir::constraint::RingScope;
    use crate::ir::error::Contradiction;
    use crate::ir::num::PredExpr;
    use crate::ir::traits::{Lattice, Normalize};
    use crate::ir::{BooleanForm, CisTransStereoForm};

    #[rstest]
    #[case::order(BondFieldKind::Order, ReframeKind::Independent)]
    #[case::charge(BondFieldKind::Charge, ReframeKind::Independent)]
    #[case::unpaired_electrons(BondFieldKind::UnpairedElectrons, ReframeKind::Independent)]
    fn test_bond_field_kind_reframe_kind(
        #[case] kind: BondFieldKind,
        #[case] expected: ReframeKind,
    ) {
        assert_eq!(kind.reframe_kind(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::new(BondForm::new(NumForm::Lit(2)),
        BondForm { order: NumForm::Lit(2), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() })]
    #[case::from_order(BondForm::from_order(3),
        BondForm { order: NumForm::Lit(3), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() })]
    fn test_bond_form_new(#[case] actual: BondForm, #[case] expected: BondForm) {
        assert_eq!(actual, expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::with_order(BondForm::default().with_order(2_i64),
        BondForm { order: NumForm::Lit(2), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() })]
    #[case::with_charge(BondForm::from_order(1).with_charge(-1_i64),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(-1), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() })]
    #[case::with_unpaired_electrons(BondForm::from_order(1).with_unpaired_electrons((0_u8, 1_u8)),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: BondConstraintsForm::new() })]
    #[case::with_constraint(BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))) })]
    #[case::with_constraints_extends(
        BondForm::from_order(1)
            .with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true)))
            .with_constraints([BondConstraintForm::ring_membership(RingScope::All, 1), BondConstraintForm::ring_membership(RingScope::Size(6), 1)]),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from_iter([
                BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
                BondConstraintForm::ring_membership(RingScope::All, 1),
                BondConstraintForm::ring_membership(RingScope::Size(6), 1),
            ]) })]
    #[case::with_constraint_appends_same_scope(
        BondForm::from_order(1)
            .with_constraint(BondConstraintForm::ring_membership(RingScope::All, 1))
            .with_constraint(BondConstraintForm::ring_membership(RingScope::All, 2)),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from_iter([
                BondConstraintForm::ring_membership(RingScope::All, 1),
                BondConstraintForm::ring_membership(RingScope::All, 2),
            ]) })]
    #[case::with_constraint_appends_multi_valued_ring_size(
        BondForm::from_order(1)
            .with_constraint(BondConstraintForm::ring_membership(RingScope::Size(5), 1))
            .with_constraint(BondConstraintForm::ring_membership(RingScope::Size(6), 1)),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from_iter([
                BondConstraintForm::ring_membership(RingScope::Size(5), 1),
                BondConstraintForm::ring_membership(RingScope::Size(6), 1),
            ]) })]
    fn test_bond_form_with_methods(#[case] actual: BondForm, #[case] expected: BondForm) {
        assert_eq!(actual, expected);
    }

    #[rstest]
    #[case::undetermined(NumForm::Undetermined, true)]
    #[case::literal(NumForm::Lit(1), false)]
    #[case::set(NumForm::lit_set([1, 2]), false)]
    #[case::lower_bound(NumForm::range_from(1), false)]
    #[case::upper_bound(NumForm::range_to(2), false)]
    #[case::variable(NumForm::var("order"), false)]
    #[case::predicate(NumForm::pred_expr(PredExpr::And(vec![])), false)]
    fn test_bond_form_is_wildcard(
        #[case] order: NumForm,
        #[case] expected: bool,
        #[values(
            BondForm::default(),
            BondForm::default().with_charge(0_i64),
            BondForm::default().with_constraint(BondConstraintForm::aromatic(true))
        )]
        form: BondForm,
    ) {
        assert_eq!(form.with_order(order).is_wildcard(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::order(BondForm::from_order(1), BondUpdate { order: Some(NumForm::Lit(2)), ..Default::default() }, BondForm::from_order(2))]
    #[case::order_undetermined(BondForm::from_order(1), BondUpdate { order: Some(NumForm::Undetermined), ..Default::default() }, BondForm::default())]
    #[case::charge(BondForm::from_order(1).with_charge(0_i64), BondUpdate { charge: Some(NumForm::Lit(-1)), ..Default::default() }, BondForm::from_order(1).with_charge(-1_i64))]
    #[case::charge_undetermined(BondForm::from_order(1).with_charge(-1_i64), BondUpdate { charge: Some(NumForm::Undetermined), ..Default::default() }, BondForm::from_order(1))]
    #[case::unpaired_electrons_count(BondForm::from_order(1).with_unpaired_electrons((2_u8, 3_u8)), BondUpdate { unpaired_electrons: UnpairedElectronsUpdate { count: Some(NumForm::Lit(0)), multiplicity: None }, ..Default::default() }, BondForm::from_order(1).with_unpaired_electrons((0_u8, 3_u8)))]
    #[case::unpaired_electrons_multiplicity(BondForm::from_order(1).with_unpaired_electrons((2_u8, 3_u8)), BondUpdate { unpaired_electrons: UnpairedElectronsUpdate { count: None, multiplicity: Some(NumForm::Lit(1)) }, ..Default::default() }, BondForm::from_order(1).with_unpaired_electrons((2_u8, 1_u8)))]
    #[case::unpaired_electrons_count_undetermined(BondForm::from_order(1).with_unpaired_electrons((2_u8, 3_u8)), BondUpdate { unpaired_electrons: UnpairedElectronsUpdate { count: Some(NumForm::Undetermined), multiplicity: None }, ..Default::default() }, BondForm::from_order(1).with_unpaired_electrons(UnpairedElectronsForm { count: NumForm::Undetermined, multiplicity: NumForm::Lit(3) }))]
    #[case::unpaired_electrons_multiplicity_undetermined(BondForm::from_order(1).with_unpaired_electrons((2_u8, 3_u8)), BondUpdate { unpaired_electrons: UnpairedElectronsUpdate { count: None, multiplicity: Some(NumForm::Undetermined) }, ..Default::default() }, BondForm::from_order(1).with_unpaired_electrons(UnpairedElectronsForm { count: NumForm::Lit(2), multiplicity: NumForm::Undetermined }))]
    #[case::constraint_set(BondForm::from_order(1), BondUpdate { constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))), ..Default::default() }, BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))))]
    #[case::constraint_replace(BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::Size(6), 1_i64)), BondUpdate { constraints: BondConstraintsForm::from(BondConstraintForm::ring_membership(RingScope::Size(6), 2_i64)), ..Default::default() }, BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::Size(6), 2_i64)))]
    #[case::constraint_remove(BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::Size(6), 1_i64)), BondUpdate { constraints: BondConstraintsForm::from(BondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined)), ..Default::default() }, BondForm::from_order(1))]
    fn test_bond_form_update(#[case] bond: BondForm, #[case] update: BondUpdate, #[case] expected: BondForm) {
        assert_eq!(bond.update(&update), expected);
    }

    #[rstest]
    #[case::empty(BondForm::from_order(1).with_charge(-1_i64).with_unpaired_electrons((2_u8, 3_u8)).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))))]
    fn test_bond_form_update_identity(#[case] bond: BondForm) {
        assert_eq!(bond.update(&BondUpdate::default()), bond);
    }

    #[rstest]
    fn test_bond_form_difference_to() {
        let bond = BondForm::from_order(1)
            .with_charge(0_i64)
            .with_unpaired_electrons((2_u8, 3_u8))
            .with_constraints([
                BondConstraintForm::Aromatic(BooleanForm::Lit(true)),
                BondConstraintForm::ring_membership(RingScope::Size(6), 1_i64),
            ]);
        let other = BondForm::from_order(2)
            .with_unpaired_electrons((2_u8, 1_u8))
            .with_constraints([
                BondConstraintForm::Aromatic(BooleanForm::Lit(false)),
                BondConstraintForm::CisTransStereo(CisTransStereoForm::NotStereo),
            ]);
        assert_eq!(
            bond.difference_to(&other),
            BondUpdate {
                order: Some(NumForm::Lit(2)),
                charge: Some(NumForm::Undetermined),
                unpaired_electrons: UnpairedElectronsUpdate {
                    count: None,
                    multiplicity: Some(NumForm::Lit(1)),
                },
                constraints: BondConstraintsForm::from_iter([
                    BondConstraintForm::Aromatic(BooleanForm::Lit(false)),
                    BondConstraintForm::CisTransStereo(CisTransStereoForm::NotStereo),
                    BondConstraintForm::ring_membership(RingScope::Size(6), NumForm::Undetermined,),
                ]),
            }
        );
    }

    #[rstest]
    #[case::normalized(BondForm::from_order(1).with_charge(1_i64), BondForm::from_order(1).with_charge(NumForm::lit_set([1])))]
    fn test_bond_form_difference_to_identity(#[case] bond: BondForm, #[case] other: BondForm) {
        assert_eq!(bond.difference_to(&other), BondUpdate::default());
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::from_ground_order(
        BondForm::from_order(1).into_concrete(),
        BondForm {
            order: NumForm::Lit(1),
            charge: NumForm::Lit(0),
            unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)),
            constraints: BondConstraintsForm::new(),
        },
    )]
    #[case::preserves_set_charge(
        BondForm::from_order(2).with_charge(1_i64).into_concrete(),
        BondForm {
            order: NumForm::Lit(2),
            charge: NumForm::Lit(1),
            unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)),
            constraints: BondConstraintsForm::new(),
        },
    )]
    #[case::preserves_constraints(
        BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))).into_concrete(),
        BondForm {
            order: NumForm::Lit(1),
            charge: NumForm::Lit(0),
            unpaired_electrons: UnpairedElectronsForm::from((0_u8, 1_u8)),
            constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))),
        },
    )]
    fn test_bond_form_into_concrete(#[case] actual: BondForm, #[case] expected: BondForm) {
        assert_eq!(actual, expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::default_(BondForm::default(), false)]
    #[case::order_only(BondForm::from_order(1), false)]
    #[case::all_ground(BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(0), unpaired_electrons: UnpairedElectronsForm::closed_shell(),
        constraints: BondConstraintsForm::new() }, true)]
    #[case::charge_undetermined(BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::closed_shell(),
        constraints: BondConstraintsForm::new() }, false)]
    #[case::ground_with_constraint(BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(0), unpaired_electrons: UnpairedElectronsForm::closed_shell(),
        constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))) }, true)]
    fn test_bond_form_is_ground(#[case] form: BondForm, #[case] expected: bool) {
        assert_eq!(form.is_ground(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::folds_order(
        BondForm { order: NumForm::lit_set([2]), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() },
        Ok(BondForm { order: NumForm::Lit(2), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() }),
    )]
    #[case::order_empty_litset_contradiction(
        BondForm { order: NumForm::lit_set(Vec::<i64>::new()), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() },
        Err(Contradiction),
    )]
    fn test_bond_form_normalize(
        #[case] input: BondForm,
        #[case] expected: Result<BondForm, Contradiction>,
    ) {
        assert_eq!(input.normalize(), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::default_matches_ground(BondForm::default(),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(0), unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: BondConstraintsForm::new() }, true)]
    #[case::same_order(BondForm::from_order(2), BondForm::from_order(2), true)]
    #[case::order_mismatch(BondForm::from_order(2), BondForm::from_order(1), false)]
    #[case::pattern_more_specific_than_target(BondForm::from_order(2), BondForm::default(), false)]
    #[case::charge_mismatch(BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(0), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() },
        BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(1), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() }, false)]
    #[case::charge_wildcard_pattern(BondForm::from_order(1),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Lit(1), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() }, true)]
    #[case::unpaired_electrons_mismatch(BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: BondConstraintsForm::new() },
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: (2_u8, 3_u8).into(), constraints: BondConstraintsForm::new() }, false)]
    #[case::unpaired_electrons_wildcard_pattern(BondForm::from_order(1),
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::closed_shell(), constraints: BondConstraintsForm::new() }, true)]
    #[case::constraint_required_present(
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))) },
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))) }, true)]
    #[case::constraint_required_absent(
        BondForm { order: NumForm::Lit(1), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
            constraints: BondConstraintsForm::from(BondConstraintForm::Aromatic(BooleanForm::Lit(true))) },
        BondForm::from_order(1), false)]
    fn test_bond_form_matches(
        #[case] pattern: BondForm,
        #[case] target: BondForm,
        #[case] expected: bool,
    ) {
        assert_eq!(pattern.matches(&target), expected);
    }

    #[rstest]
    #[case::both_default(BondForm::default(), BondForm::default(), Some(BondForm::default()))]
    #[case::narrows_field(
        BondForm::from_order(2),
        BondForm { order: NumForm::Undetermined, charge: NumForm::Lit(1), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() },
        Some(BondForm { order: NumForm::Lit(2), charge: NumForm::Lit(1), unpaired_electrons: UnpairedElectronsForm::default(), constraints: BondConstraintsForm::new() }),
    )]
    #[case::incompatible_order(BondForm::from_order(2), BondForm::from_order(3), None)]
    fn test_bond_form_meet(
        #[case] a: BondForm,
        #[case] b: BondForm,
        #[case] expected: Option<BondForm>,
    ) {
        assert_eq!(a.meet(&b), expected);
    }

    #[rstest]
    #[case::widens_to_set(BondForm::from_order(2), BondForm::from_order(3),
        BondForm { order: NumForm::lit_set([2, 3]), charge: NumForm::Undetermined, unpaired_electrons: UnpairedElectronsForm::default(),
        constraints: BondConstraintsForm::new() },
    )]
    fn test_bond_form_join(#[case] a: BondForm, #[case] b: BondForm, #[case] expected: BondForm) {
        assert_eq!(a.join(&b), Ok(expected));
    }

    #[rstest]
    #[case::changed(
        BondForm::default(),
        BondForm::from_order(2),
        true,
        BondForm::from_order(2)
    )]
    #[case::no_change(
        BondForm::from_order(2),
        BondForm::from_order(2),
        false,
        BondForm::from_order(2)
    )]
    fn test_bond_form_narrow_from(
        #[case] mut target: BondForm,
        #[case] source: BondForm,
        #[case] expected_changed: bool,
        #[case] expected_after: BondForm,
    ) {
        let changed = target.narrow_from(&source);
        assert_eq!(changed, expected_changed);
        assert_eq!(target, expected_after);
    }

    #[rstest]
    #[case::equal(BondForm::from_order(1), BondForm::from_order(1), true)]
    #[case::order(BondForm::from_order(2), BondForm::default(), false)]
    #[case::charge(
        BondForm { charge: NumForm::Lit(1), ..Default::default() },
        BondForm::default(),
        false
    )]
    #[case::unpaired_electrons(
        BondForm {
            unpaired_electrons: UnpairedElectronsForm::from((1_u8, 2_u8)),
            ..Default::default()
        },
        BondForm::default(),
        false
    )]
    #[case::constraint(
        BondForm::default().with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::default(),
        false
    )]
    fn test_bond_form_as_color(
        #[case] lhs: BondForm,
        #[case] rhs: BondForm,
        #[case] expected: bool,
    ) {
        assert_eq!(lhs.as_color() == rhs.as_color(), expected);
        if expected {
            let mut lhs_hash = DefaultHasher::new();
            let mut rhs_hash = DefaultHasher::new();
            lhs.as_color().hash(&mut lhs_hash);
            rhs.as_color().hash(&mut rhs_hash);
            assert_eq!(lhs_hash.finish(), rhs_hash.finish());
        }
    }

    #[rstest]
    #[case::order_priority(
        BondForm::from_order(1).with_charge(2).with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::from_order(2).with_charge(-2),
        Ordering::Less
    )]
    #[case::charge_priority(
        BondForm::default().with_charge(-1).with_unpaired_electrons((1_u8, 2_u8)),
        BondForm::default().with_charge(1),
        Ordering::Less
    )]
    #[case::electron_priority(
        BondForm::default().with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::default().with_unpaired_electrons((1_u8, 2_u8)),
        Ordering::Less
    )]
    #[case::constraint(
        BondForm::default(),
        BondForm::default().with_constraint(BondConstraintForm::aromatic(true)),
        Ordering::Less
    )]
    #[case::raw_order(
        BondForm::from_order(1),
        BondForm::new(NumForm::lit_set([1])),
        Ordering::Less
    )]
    fn test_bond_form_as_color_order(
        #[case] lhs: BondForm,
        #[case] rhs: BondForm,
        #[case] expected: Ordering,
    ) {
        assert_eq!(lhs.as_color().cmp(&rhs.as_color()), expected);
    }

    #[rstest]
    #[case::empty(BondForm::default(), BondForm::default())]
    #[case::constraint(
        BondForm::from_order(2).with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::from_order(2)
    )]
    #[case::fields(
        BondForm::from_order(2).with_charge(-1).with_unpaired_electrons((1_u8, 2_u8)).with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::from_order(2).with_charge(-1).with_unpaired_electrons((1_u8, 2_u8))
    )]
    #[case::raw_order(
        BondForm::new(NumForm::lit_set([1])).with_charge(NumForm::lit_set([-1])).with_constraint(BondConstraintForm::aromatic(true)),
        BondForm::new(NumForm::lit_set([1])).with_charge(NumForm::lit_set([-1]))
    )]
    fn test_bond_form_as_field_color(#[case] input: BondForm, #[case] expected: BondForm) {
        let original = input.clone();
        let color = input.as_field_color();
        let expected_color = BondFieldColor {
            order: &expected.order,
            charge: &expected.charge,
            unpaired_electrons: &expected.unpaired_electrons,
        };
        assert_eq!(color, expected_color);
        let mut actual_hash = DefaultHasher::new();
        let mut expected_hash = DefaultHasher::new();
        color.hash(&mut actual_hash);
        expected_color.hash(&mut expected_hash);
        assert_eq!(actual_hash.finish(), expected_hash.finish());
        assert_eq!(input, original);
    }

    #[rstest]
    fn test_bond_color_size() {
        assert_eq!(size_of::<BondColor<'_>>(), size_of::<&BondForm>());
    }
}
