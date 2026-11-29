//! Boolean form and computational 3-valued boolean.

use std::ops::{BitAnd, BitOr, Not};

use super::error::{Contradiction, NoJoinError};
use super::traits::{AsLit, Lattice, Normalize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BooleanForm {
    #[default]
    Undetermined,
    Lit(bool),
}

impl BooleanForm {
    pub fn undetermined() -> Self {
        Self::Undetermined
    }

    pub fn lit(b: bool) -> Self {
        Self::Lit(b)
    }
}

impl From<bool> for BooleanForm {
    fn from(b: bool) -> Self {
        Self::lit(b)
    }
}

impl Normalize for BooleanForm {
    fn normalize(self) -> Result<Self, Contradiction> {
        Ok(self)
    }

    fn normalized_eq(&self, other: &Self) -> bool {
        self == other
    }
}

impl AsLit for BooleanForm {
    type Lit = bool;

    fn as_lit(&self) -> Option<bool> {
        match self {
            Self::Lit(b) => Some(*b),
            Self::Undetermined => None,
        }
    }
}

impl Lattice for BooleanForm {
    fn is_undetermined(&self) -> bool {
        matches!(self, Self::Undetermined)
    }

    fn is_ground(&self) -> bool {
        matches!(self, Self::Lit(_))
    }

    fn is_compatible(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Undetermined, _) | (_, Self::Undetermined) => true,
            (Self::Lit(a), Self::Lit(b)) => a == b,
        }
    }

    fn meet(&self, other: &Self) -> Option<Self> {
        match (self, other) {
            (Self::Undetermined, _) => Some(*other),
            (_, Self::Undetermined) => Some(*self),
            (Self::Lit(a), Self::Lit(b)) => (a == b).then_some(Self::Lit(*a)),
        }
    }

    fn join(&self, other: &Self) -> Result<Self, NoJoinError> {
        Ok(match (self, other) {
            (Self::Lit(a), Self::Lit(b)) if a == b => Self::Lit(*a),
            _ => Self::Undetermined,
        })
    }
}

/// Computational 3-valued boolean under strong Kleene (`K₃`) logic with truth
/// order `False < Unknown < True`.
///
/// # Semantic properties
///
/// `not`, `and`, `or`, `all`, and `any` satisfy the strong Kleene `K₃` laws
/// (commutativity, associativity, absorption, De Morgan, `all([]) == True`,
/// `any([]) == False`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BooleanValue {
    False,
    Unknown,
    True,
}

impl BooleanValue {
    /// Convert decided truth values to `Some(bool)` and `Unknown` to `None`.
    pub fn as_bool(self) -> Option<bool> {
        match self {
            Self::True => Some(true),
            Self::False => Some(false),
            Self::Unknown => None,
        }
    }

    /// Strong Kleene negation.
    #[allow(clippy::should_implement_trait)]
    pub fn not(self) -> Self {
        match self {
            Self::True => Self::False,
            Self::False => Self::True,
            Self::Unknown => Self::Unknown,
        }
    }

    /// Strong Kleene conjunction (`False` absorbs `Unknown`).
    pub fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::False, _) | (_, Self::False) => Self::False,
            (Self::True, Self::True) => Self::True,
            _ => Self::Unknown,
        }
    }

    /// Strong Kleene disjunction (`True` absorbs `Unknown`).
    pub fn or(self, other: Self) -> Self {
        match (self, other) {
            (Self::True, _) | (_, Self::True) => Self::True,
            (Self::False, Self::False) => Self::False,
            _ => Self::Unknown,
        }
    }

    /// Conjunction over an iterator (`all([]) == True`); short-circuits on `False`.
    pub fn all(iter: impl IntoIterator<Item = Self>) -> Self {
        let mut acc = Self::True;
        for value in iter {
            match value {
                Self::False => return Self::False,
                Self::Unknown => acc = Self::Unknown,
                Self::True => {}
            }
        }
        acc
    }

    /// Disjunction over an iterator (`any([]) == False`); short-circuits on `True`.
    pub fn any(iter: impl IntoIterator<Item = Self>) -> Self {
        let mut acc = Self::False;
        for value in iter {
            match value {
                Self::True => return Self::True,
                Self::Unknown => acc = Self::Unknown,
                Self::False => {}
            }
        }
        acc
    }
}

impl Not for BooleanValue {
    type Output = Self;

    fn not(self) -> Self::Output {
        BooleanValue::not(self)
    }
}

impl BitAnd for BooleanValue {
    type Output = Self;

    fn bitand(self, rhs: Self) -> Self::Output {
        self.and(rhs)
    }
}

impl BitOr for BooleanValue {
    type Output = Self;

    fn bitor(self, rhs: Self) -> Self::Output {
        self.or(rhs)
    }
}

impl From<bool> for BooleanValue {
    fn from(value: bool) -> Self {
        if value {
            Self::True
        } else {
            Self::False
        }
    }
}

impl From<Option<bool>> for BooleanValue {
    fn from(value: Option<bool>) -> Self {
        match value {
            Some(b) => Self::from(b),
            None => Self::Unknown,
        }
    }
}

impl From<BooleanForm> for BooleanValue {
    fn from(form: BooleanForm) -> Self {
        match form {
            BooleanForm::Lit(b) => Self::from(b),
            BooleanForm::Undetermined => Self::Unknown,
        }
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::*;

    use super::*;

    #[rstest]
    #[case::lit_true(BooleanForm::Lit(true), Some(true))]
    #[case::lit_false(BooleanForm::Lit(false), Some(false))]
    #[case::undetermined(BooleanForm::Undetermined, None)]
    fn test_boolean_form_as_lit(#[case] b: BooleanForm, #[case] expected: Option<bool>) {
        assert_eq!(b.as_lit(), expected);
    }

    #[rstest]
    #[case::t(BooleanValue::True, Some(true))]
    #[case::f(BooleanValue::False, Some(false))]
    #[case::u(BooleanValue::Unknown, None)]
    fn test_boolean_value_as_bool(#[case] value: BooleanValue, #[case] expected: Option<bool>) {
        assert_eq!(value.as_bool(), expected);
        assert_eq!(BooleanValue::from(expected), value);
    }

    #[rstest]
    #[case::true_bool(true, BooleanValue::True)]
    #[case::false_bool(false, BooleanValue::False)]
    fn test_boolean_value_from_bool(#[case] input: bool, #[case] expected: BooleanValue) {
        assert_eq!(BooleanValue::from(input), expected);
    }

    #[rstest]
    #[case::lit_true(BooleanForm::Lit(true), BooleanValue::True)]
    #[case::lit_false(BooleanForm::Lit(false), BooleanValue::False)]
    #[case::undetermined(BooleanForm::Undetermined, BooleanValue::Unknown)]
    fn test_boolean_value_from_boolean_form(
        #[case] form: BooleanForm,
        #[case] expected: BooleanValue,
    ) {
        assert_eq!(BooleanValue::from(form), expected);
    }

    #[rstest]
    #[case::t(BooleanValue::True, BooleanValue::False)]
    #[case::f(BooleanValue::False, BooleanValue::True)]
    #[case::u(BooleanValue::Unknown, BooleanValue::Unknown)]
    fn test_boolean_value_not(#[case] input: BooleanValue, #[case] expected: BooleanValue) {
        assert_eq!(input.not(), expected);
        assert_eq!(!input, expected);
    }

    #[rstest]
    #[case::ff(BooleanValue::False, BooleanValue::False, BooleanValue::False)]
    #[case::fu(BooleanValue::False, BooleanValue::Unknown, BooleanValue::False)]
    #[case::ft(BooleanValue::False, BooleanValue::True, BooleanValue::False)]
    #[case::uf(BooleanValue::Unknown, BooleanValue::False, BooleanValue::False)]
    #[case::uu(BooleanValue::Unknown, BooleanValue::Unknown, BooleanValue::Unknown)]
    #[case::ut(BooleanValue::Unknown, BooleanValue::True, BooleanValue::Unknown)]
    #[case::tf(BooleanValue::True, BooleanValue::False, BooleanValue::False)]
    #[case::tu(BooleanValue::True, BooleanValue::Unknown, BooleanValue::Unknown)]
    #[case::tt(BooleanValue::True, BooleanValue::True, BooleanValue::True)]
    fn test_boolean_value_and(
        #[case] left: BooleanValue,
        #[case] right: BooleanValue,
        #[case] expected: BooleanValue,
    ) {
        assert_eq!(left.and(right), expected);
        assert_eq!(left & right, expected);
    }

    #[rstest]
    #[case::ff(BooleanValue::False, BooleanValue::False, BooleanValue::False)]
    #[case::fu(BooleanValue::False, BooleanValue::Unknown, BooleanValue::Unknown)]
    #[case::ft(BooleanValue::False, BooleanValue::True, BooleanValue::True)]
    #[case::uf(BooleanValue::Unknown, BooleanValue::False, BooleanValue::Unknown)]
    #[case::uu(BooleanValue::Unknown, BooleanValue::Unknown, BooleanValue::Unknown)]
    #[case::ut(BooleanValue::Unknown, BooleanValue::True, BooleanValue::True)]
    #[case::tf(BooleanValue::True, BooleanValue::False, BooleanValue::True)]
    #[case::tu(BooleanValue::True, BooleanValue::Unknown, BooleanValue::True)]
    #[case::tt(BooleanValue::True, BooleanValue::True, BooleanValue::True)]
    fn test_boolean_value_or(
        #[case] left: BooleanValue,
        #[case] right: BooleanValue,
        #[case] expected: BooleanValue,
    ) {
        assert_eq!(left.or(right), expected);
        assert_eq!(left | right, expected);
    }

    #[rstest]
    #[case::empty(vec![], BooleanValue::True)]
    #[case::all_true(vec![BooleanValue::True, BooleanValue::True], BooleanValue::True)]
    #[case::true_unknown(vec![BooleanValue::True, BooleanValue::Unknown], BooleanValue::Unknown)]
    #[case::unknown_false(vec![BooleanValue::Unknown, BooleanValue::False], BooleanValue::False)]
    #[case::false_unknown(vec![BooleanValue::False, BooleanValue::Unknown], BooleanValue::False)]
    fn test_boolean_value_all(#[case] values: Vec<BooleanValue>, #[case] expected: BooleanValue) {
        assert_eq!(BooleanValue::all(values), expected);
    }

    #[rstest]
    #[case::empty(vec![], BooleanValue::False)]
    #[case::all_false(vec![BooleanValue::False, BooleanValue::False], BooleanValue::False)]
    #[case::false_unknown(vec![BooleanValue::False, BooleanValue::Unknown], BooleanValue::Unknown)]
    #[case::unknown_true(vec![BooleanValue::Unknown, BooleanValue::True], BooleanValue::True)]
    #[case::true_unknown(vec![BooleanValue::True, BooleanValue::Unknown], BooleanValue::True)]
    fn test_boolean_value_any(#[case] values: Vec<BooleanValue>, #[case] expected: BooleanValue) {
        assert_eq!(BooleanValue::any(values), expected);
    }

    #[rstest]
    fn test_boolean_value_kleene_laws(
        #[values(BooleanValue::False, BooleanValue::Unknown, BooleanValue::True)] a: BooleanValue,
        #[values(BooleanValue::False, BooleanValue::Unknown, BooleanValue::True)] b: BooleanValue,
        #[values(BooleanValue::False, BooleanValue::Unknown, BooleanValue::True)] c: BooleanValue,
    ) {
        assert_eq!(a.not().not(), a);
        assert_eq!(a.and(b), b.and(a));
        assert_eq!(a.or(b), b.or(a));
        assert_eq!(a.and(b).and(c), a.and(b.and(c)));
        assert_eq!(a.or(b).or(c), a.or(b.or(c)));
        assert_eq!(a.and(a.or(b)), a);
        assert_eq!(a.or(a.and(b)), a);
        assert_eq!(a.and(b.or(c)), a.and(b).or(a.and(c)));
        assert_eq!(a.or(b.and(c)), a.or(b).and(a.or(c)));
        assert_eq!(a.and(b).not(), a.not().or(b.not()));
        assert_eq!(a.or(b).not(), a.not().and(b.not()));
        assert_eq!(a.and(b), a.min(b));
        assert_eq!(a.or(b), a.max(b));
    }

    #[rstest]
    #[case::undetermined(BooleanForm::Undetermined, true)]
    #[case::lit(BooleanForm::Lit(true), false)]
    fn test_boolean_form_is_undetermined(#[case] b: BooleanForm, #[case] expected: bool) {
        assert_eq!(b.is_undetermined(), expected);
    }

    #[rstest]
    #[case::lit(BooleanForm::Lit(false), true)]
    #[case::undetermined(BooleanForm::Undetermined, false)]
    fn test_boolean_form_is_ground(#[case] b: BooleanForm, #[case] expected: bool) {
        assert_eq!(b.is_ground(), expected);
    }

    #[rstest]
    #[case::top_left(
        BooleanForm::Undetermined,
        BooleanForm::Lit(true),
        Some(BooleanForm::Lit(true))
    )]
    #[case::top_right(
        BooleanForm::Lit(false),
        BooleanForm::Undetermined,
        Some(BooleanForm::Lit(false))
    )]
    #[case::same(
        BooleanForm::Lit(true),
        BooleanForm::Lit(true),
        Some(BooleanForm::Lit(true))
    )]
    #[case::incompatible(BooleanForm::Lit(true), BooleanForm::Lit(false), None)]
    fn test_boolean_form_meet(
        #[case] a: BooleanForm,
        #[case] b: BooleanForm,
        #[case] expected: Option<BooleanForm>,
    ) {
        assert_eq!(a.meet(&b), expected);
    }

    #[rstest]
    #[case::same(BooleanForm::Lit(true), BooleanForm::Lit(true), BooleanForm::Lit(true))]
    #[case::differ(
        BooleanForm::Lit(true),
        BooleanForm::Lit(false),
        BooleanForm::Undetermined
    )]
    #[case::top(
        BooleanForm::Undetermined,
        BooleanForm::Lit(true),
        BooleanForm::Undetermined
    )]
    fn test_boolean_form_join(
        #[case] a: BooleanForm,
        #[case] b: BooleanForm,
        #[case] expected: BooleanForm,
    ) {
        assert_eq!(a.join(&b), Ok(expected));
    }

    #[rstest]
    #[case::lit(BooleanForm::Lit(true))]
    #[case::undetermined(BooleanForm::Undetermined)]
    fn test_boolean_form_normalize(#[case] b: BooleanForm) {
        assert_eq!(b.normalize(), Ok(b));
    }

    #[rustfmt::skip]
    #[rstest]
    fn test_boolean_form_normalized_eq_default(
        #[values(BooleanForm::Undetermined, BooleanForm::Lit(true), BooleanForm::Lit(false))] left: BooleanForm,
        #[values(BooleanForm::Undetermined, BooleanForm::Lit(true), BooleanForm::Lit(false))] right: BooleanForm,
    ) {
        assert_eq!(left.normalized_eq(&right), left.normalize() == right.normalize());
    }
}
