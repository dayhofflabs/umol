//! Dimensionless 2D and 3D Euclidean displacement and direction vectors.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Two-dimensional Euclidean displacement or direction vector.
///
/// This is an open value carrier with no field-level invariants. Operations that require a
/// finite, nonzero vector return `None` when given a zero-length or non-finite vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vector2D {
    pub x: f64,
    pub y: f64,
}

impl Vector2D {
    /// Creates a 2D vector with components `(x, y)`.
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Returns the zero vector `(0.0, 0.0)`.
    pub const fn zero() -> Self {
        Self { x: 0.0, y: 0.0 }
    }

    /// Returns the unit vector at counter-clockwise `angle` (in radians) from the positive x-axis.
    pub fn from_angle(angle: f64) -> Self {
        Self {
            x: angle.cos(),
            y: angle.sin(),
        }
    }

    /// Returns whether both components are finite.
    pub const fn is_finite(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns whether both components are bitwise positive zero.
    pub const fn is_zero(&self) -> bool {
        self.x.to_bits() == 0 && self.y.to_bits() == 0
    }

    /// Returns the Euclidean dot product `self · other`.
    pub fn dot(self, other: Vector2D) -> f64 {
        self.x * other.x + self.y * other.y
    }

    /// Returns the 2D scalar cross product `self.x * other.y - self.y * other.x`.
    ///
    /// Positive when `other` lies counter-clockwise from `self` in a right-handed (y-up) frame.
    pub fn cross(self, other: Vector2D) -> f64 {
        self.x * other.y - self.y * other.x
    }

    /// Returns the squared Euclidean length `self · self`.
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    /// Returns the Euclidean length, computed without intermediate overflow.
    pub fn length(self) -> f64 {
        self.x.hypot(self.y)
    }

    /// Returns the unit vector in the same direction, or `None` if zero-length or non-finite.
    pub fn normalize(self) -> Option<Vector2D> {
        if !self.is_finite() {
            return None;
        }
        let length = self.length();
        if length == 0.0 || !length.is_finite() {
            return None;
        }
        let unit = Self {
            x: self.x / length,
            y: self.y / length,
        };
        unit.is_finite().then_some(unit)
    }

    /// Returns the vector rotated 90° counter-clockwise `(-y, x)`.
    pub const fn left_normal(self) -> Vector2D {
        Self {
            x: -self.y,
            y: self.x,
        }
    }

    /// Returns the vector rotated 90° clockwise `(y, -x)`.
    pub const fn right_normal(self) -> Vector2D {
        Self {
            x: self.y,
            y: -self.x,
        }
    }

    /// Returns the angle in radians in `(-π, π]` measured counter-clockwise from the positive
    /// x-axis.
    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }

    /// Returns the unsigned interior angle in `[0, π]` between `self` and `other`, or `None` if
    /// either vector is zero-length or non-finite.
    ///
    /// # Semantic properties
    ///
    /// Symmetric (`u.angle_between(v) == v.angle_between(u)`) and invariant under positive scaling
    /// of either operand.
    pub fn angle_between(self, other: Vector2D) -> Option<f64> {
        let first = self.normalize()?;
        let second = other.normalize()?;
        Some(first.cross(second).abs().atan2(first.dot(second)))
    }
}

impl Add for Vector2D {
    type Output = Vector2D;

    fn add(self, rhs: Vector2D) -> Self::Output {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
        }
    }
}

impl Sub for Vector2D {
    type Output = Vector2D;

    fn sub(self, rhs: Vector2D) -> Self::Output {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
        }
    }
}

impl Neg for Vector2D {
    type Output = Vector2D;

    fn neg(self) -> Self::Output {
        Self {
            x: -self.x,
            y: -self.y,
        }
    }
}

impl Mul<f64> for Vector2D {
    type Output = Vector2D;

    fn mul(self, rhs: f64) -> Self::Output {
        Self {
            x: self.x * rhs,
            y: self.y * rhs,
        }
    }
}

impl Mul<Vector2D> for f64 {
    type Output = Vector2D;

    fn mul(self, rhs: Vector2D) -> Self::Output {
        Vector2D {
            x: self * rhs.x,
            y: self * rhs.y,
        }
    }
}

impl Div<f64> for Vector2D {
    type Output = Vector2D;

    fn div(self, rhs: f64) -> Self::Output {
        Self {
            x: self.x / rhs,
            y: self.y / rhs,
        }
    }
}

/// Three-dimensional Euclidean displacement or direction vector.
///
/// This is an open value carrier with no field-level invariants. Operations that require a
/// finite, nonzero vector return `None` when given a zero-length or non-finite vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vector3D {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vector3D {
    /// Creates a 3D vector with components `(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns the zero vector `(0.0, 0.0, 0.0)`.
    pub const fn zero() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    /// Returns whether all three components are finite.
    pub const fn is_finite(&self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Returns whether all three components are bitwise positive zero.
    pub const fn is_zero(&self) -> bool {
        self.x.to_bits() == 0 && self.y.to_bits() == 0 && self.z.to_bits() == 0
    }

    /// Returns the Euclidean dot product `self · other`.
    pub fn dot(self, other: Vector3D) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Returns the right-handed 3D cross product `self × other`.
    pub fn cross(self, other: Vector3D) -> Vector3D {
        Self {
            x: self.y * other.z - self.z * other.y,
            y: self.z * other.x - self.x * other.z,
            z: self.x * other.y - self.y * other.x,
        }
    }

    /// Returns the squared Euclidean length `self · self`.
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    /// Returns the Euclidean length, rescaled to avoid intermediate overflow or underflow.
    pub fn length(self) -> f64 {
        if self.x.is_nan() || self.y.is_nan() || self.z.is_nan() {
            return f64::NAN;
        }
        if self.x.is_infinite() || self.y.is_infinite() || self.z.is_infinite() {
            return f64::INFINITY;
        }
        let scale = self.x.abs().max(self.y.abs()).max(self.z.abs());
        if scale == 0.0 {
            return 0.0;
        }
        let x = self.x / scale;
        let y = self.y / scale;
        let z = self.z / scale;
        scale * (x * x + y * y + z * z).sqrt()
    }

    /// Returns the unit vector in the same direction, or `None` if zero-length or non-finite.
    pub fn normalize(self) -> Option<Vector3D> {
        if !self.is_finite() {
            return None;
        }
        let length = self.length();
        if length == 0.0 || !length.is_finite() {
            return None;
        }
        let unit = Self {
            x: self.x / length,
            y: self.y / length,
            z: self.z / length,
        };
        unit.is_finite().then_some(unit)
    }

    /// Returns the unsigned interior angle in `[0, π]` between `self` and `other`, or `None` if
    /// either vector is zero-length or non-finite.
    ///
    /// # Semantic properties
    ///
    /// Symmetric (`u.angle_between(v) == v.angle_between(u)`) and invariant under positive scaling
    /// of either operand.
    pub fn angle_between(self, other: Vector3D) -> Option<f64> {
        let first = self.normalize()?;
        let second = other.normalize()?;
        Some(first.cross(second).length().atan2(first.dot(second)))
    }
}

impl Add for Vector3D {
    type Output = Vector3D;

    fn add(self, rhs: Vector3D) -> Self::Output {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }
}

impl Sub for Vector3D {
    type Output = Vector3D;

    fn sub(self, rhs: Vector3D) -> Self::Output {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }
}

impl Neg for Vector3D {
    type Output = Vector3D;

    fn neg(self) -> Self::Output {
        Self {
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }
}

impl Mul<f64> for Vector3D {
    type Output = Vector3D;

    fn mul(self, rhs: f64) -> Self::Output {
        Self {
            x: self.x * rhs,
            y: self.y * rhs,
            z: self.z * rhs,
        }
    }
}

impl Mul<Vector3D> for f64 {
    type Output = Vector3D;

    fn mul(self, rhs: Vector3D) -> Self::Output {
        Vector3D {
            x: self * rhs.x,
            y: self * rhs.y,
            z: self * rhs.z,
        }
    }
}

impl Div<f64> for Vector3D {
    type Output = Vector3D;

    fn div(self, rhs: f64) -> Self::Output {
        Self {
            x: self.x / rhs,
            y: self.y / rhs,
            z: self.z / rhs,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, PI};

    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::zero(0.0, Vector2D::new(1.0, 0.0))]
    #[case::quarter_turn(FRAC_PI_2, Vector2D::new(0.0, 1.0))]
    #[case::half_turn(PI, Vector2D::new(-1.0, 0.0))]
    fn test_vector2d_from_angle(#[case] angle: f64, #[case] expected: Vector2D) {
        let actual = Vector2D::from_angle(angle);
        assert!((actual.x - expected.x).abs() < 1e-12);
        assert!((actual.y - expected.y).abs() < 1e-12);
    }

    #[rstest]
    #[case::finite(Vector2D::new(1.0, -2.0), true)]
    #[case::infinite(Vector2D::new(f64::INFINITY, 0.0), false)]
    #[case::nan(Vector2D::new(0.0, f64::NAN), false)]
    fn test_vector2d_is_finite(#[case] vector: Vector2D, #[case] expected: bool) {
        assert_eq!(vector.is_finite(), expected);
    }

    #[rstest]
    #[case::zero(Vector2D::zero(), true)]
    #[case::negative_zero(Vector2D::new(-0.0, 0.0), false)]
    #[case::nonzero(Vector2D::new(1.0, 0.0), false)]
    fn test_vector2d_is_zero(#[case] vector: Vector2D, #[case] expected: bool) {
        assert_eq!(vector.is_zero(), expected);
    }

    #[rstest]
    #[case::orthogonal(Vector2D::new(1.0, 0.0), Vector2D::new(0.0, 1.0), 0.0, 1.0)]
    #[case::general(Vector2D::new(2.0, 3.0), Vector2D::new(4.0, -5.0), -7.0, -22.0)]
    fn test_vector2d_dot_and_cross(
        #[case] first: Vector2D,
        #[case] second: Vector2D,
        #[case] expected_dot: f64,
        #[case] expected_cross: f64,
    ) {
        assert_eq!(first.dot(second), expected_dot);
        assert_eq!(first.cross(second), expected_cross);
        assert_eq!(second.cross(first), -expected_cross);
    }

    #[rstest]
    #[case::unit(Vector2D::new(3.0, 4.0), Some(Vector2D::new(0.6, 0.8)))]
    #[case::large(Vector2D::new(3e200, 4e200), Some(Vector2D::new(0.6, 0.8)))]
    #[case::zero(Vector2D::zero(), None)]
    #[case::negative_zero(Vector2D::new(-0.0, -0.0), None)]
    #[case::infinite(Vector2D::new(f64::INFINITY, 1.0), None)]
    #[case::nan(Vector2D::new(f64::NAN, 1.0), None)]
    fn test_vector2d_normalize(#[case] vector: Vector2D, #[case] expected: Option<Vector2D>) {
        match (vector.normalize(), expected) {
            (Some(actual), Some(expected)) => {
                assert!((actual.x - expected.x).abs() < 1e-12);
                assert!((actual.y - expected.y).abs() < 1e-12);
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }

    #[rstest]
    #[case::x_axis(
        Vector2D::new(2.0, 0.0),
        Vector2D::new(0.0, 2.0),
        Vector2D::new(0.0, -2.0)
    )]
    #[case::diagonal(
        Vector2D::new(1.0, 3.0),
        Vector2D::new(-3.0, 1.0),
        Vector2D::new(3.0, -1.0)
    )]
    fn test_vector2d_normals(
        #[case] vector: Vector2D,
        #[case] expected_left: Vector2D,
        #[case] expected_right: Vector2D,
    ) {
        assert_eq!(vector.left_normal(), expected_left);
        assert_eq!(vector.right_normal(), expected_right);
        assert_eq!(vector.dot(vector.left_normal()), 0.0);
        assert_eq!(vector.dot(vector.right_normal()), 0.0);
    }

    #[rstest]
    #[case::same(Vector2D::new(2.0, 0.0), Vector2D::new(5.0, 0.0), Some(0.0))]
    #[case::orthogonal(Vector2D::new(1.0, 0.0), Vector2D::new(0.0, -3.0), Some(FRAC_PI_2))]
    #[case::opposite(Vector2D::new(1.0, 1.0), Vector2D::new(-2.0, -2.0), Some(PI))]
    #[case::zero_first(Vector2D::zero(), Vector2D::new(1.0, 0.0), None)]
    #[case::nan_second(Vector2D::new(1.0, 0.0), Vector2D::new(f64::NAN, 0.0), None)]
    fn test_vector2d_angle_between(
        #[case] first: Vector2D,
        #[case] second: Vector2D,
        #[case] expected: Option<f64>,
    ) {
        match (first.angle_between(second), expected) {
            (Some(actual), Some(expected)) => {
                assert!((actual - expected).abs() < 1e-12);
                assert!((second.angle_between(first).unwrap() - expected).abs() < 1e-12);
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }

    #[rstest]
    fn test_vector2d_arithmetic() {
        let first = Vector2D::new(1.0, 2.0);
        let second = Vector2D::new(3.0, -4.0);
        assert_eq!(first + second, Vector2D::new(4.0, -2.0));
        assert_eq!(first - second, Vector2D::new(-2.0, 6.0));
        assert_eq!(-first, Vector2D::new(-1.0, -2.0));
        assert_eq!(first * 2.5, Vector2D::new(2.5, 5.0));
        assert_eq!(2.5 * first, Vector2D::new(2.5, 5.0));
        assert_eq!(first / 2.0, Vector2D::new(0.5, 1.0));
    }

    #[rstest]
    #[case::finite(Vector3D::new(1.0, -2.0, 3.0), true)]
    #[case::infinite(Vector3D::new(0.0, f64::INFINITY, 0.0), false)]
    #[case::nan(Vector3D::new(0.0, 0.0, f64::NAN), false)]
    fn test_vector3d_is_finite(#[case] vector: Vector3D, #[case] expected: bool) {
        assert_eq!(vector.is_finite(), expected);
    }

    #[rstest]
    #[case::zero(Vector3D::zero(), true)]
    #[case::negative_zero(Vector3D::new(0.0, -0.0, 0.0), false)]
    #[case::nonzero(Vector3D::new(0.0, 0.0, 1.0), false)]
    fn test_vector3d_is_zero(#[case] vector: Vector3D, #[case] expected: bool) {
        assert_eq!(vector.is_zero(), expected);
    }

    #[rstest]
    #[case::basis(
        Vector3D::new(1.0, 0.0, 0.0),
        Vector3D::new(0.0, 1.0, 0.0),
        0.0,
        Vector3D::new(0.0, 0.0, 1.0)
    )]
    #[case::general(
        Vector3D::new(1.0, 2.0, 3.0),
        Vector3D::new(4.0, -5.0, 6.0),
        12.0,
        Vector3D::new(27.0, 6.0, -13.0)
    )]
    fn test_vector3d_dot_and_cross(
        #[case] first: Vector3D,
        #[case] second: Vector3D,
        #[case] expected_dot: f64,
        #[case] expected_cross: Vector3D,
    ) {
        assert_eq!(first.dot(second), expected_dot);
        assert_eq!(first.cross(second), expected_cross);
        assert_eq!(second.cross(first), -expected_cross);
    }

    #[rstest]
    #[case::unit(Vector3D::new(2.0, 3.0, 6.0), Some(Vector3D::new(2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0)))]
    #[case::large(Vector3D::new(2e200, 3e200, 6e200), Some(Vector3D::new(2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0)))]
    #[case::zero(Vector3D::zero(), None)]
    #[case::infinite(Vector3D::new(f64::INFINITY, 1.0, 0.0), None)]
    #[case::nan(Vector3D::new(1.0, f64::NAN, 0.0), None)]
    fn test_vector3d_normalize(#[case] vector: Vector3D, #[case] expected: Option<Vector3D>) {
        match (vector.normalize(), expected) {
            (Some(actual), Some(expected)) => {
                assert!((actual.x - expected.x).abs() < 1e-12);
                assert!((actual.y - expected.y).abs() < 1e-12);
                assert!((actual.z - expected.z).abs() < 1e-12);
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }

    #[rstest]
    #[case::same(Vector3D::new(1.0, 2.0, 3.0), Vector3D::new(2.0, 4.0, 6.0), Some(0.0))]
    #[case::orthogonal(Vector3D::new(1.0, 0.0, 0.0), Vector3D::new(0.0, 0.0, -5.0), Some(FRAC_PI_2))]
    #[case::opposite(Vector3D::new(1.0, -1.0, 2.0), Vector3D::new(-3.0, 3.0, -6.0), Some(PI))]
    #[case::zero_first(Vector3D::zero(), Vector3D::new(1.0, 0.0, 0.0), None)]
    #[case::nan_second(Vector3D::new(1.0, 0.0, 0.0), Vector3D::new(0.0, f64::NAN, 0.0), None)]
    fn test_vector3d_angle_between(
        #[case] first: Vector3D,
        #[case] second: Vector3D,
        #[case] expected: Option<f64>,
    ) {
        match (first.angle_between(second), expected) {
            (Some(actual), Some(expected)) => {
                assert!((actual - expected).abs() < 1e-12);
                assert!((second.angle_between(first).unwrap() - expected).abs() < 1e-12);
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }

    #[rstest]
    fn test_vector3d_arithmetic() {
        let first = Vector3D::new(1.0, 2.0, 3.0);
        let second = Vector3D::new(4.0, -5.0, 6.0);
        assert_eq!(first + second, Vector3D::new(5.0, -3.0, 9.0));
        assert_eq!(first - second, Vector3D::new(-3.0, 7.0, -3.0));
        assert_eq!(-first, Vector3D::new(-1.0, -2.0, -3.0));
        assert_eq!(first * 2.0, Vector3D::new(2.0, 4.0, 6.0));
        assert_eq!(2.0 * first, Vector3D::new(2.0, 4.0, 6.0));
        assert_eq!(first / 2.0, Vector3D::new(0.5, 1.0, 1.5));
    }
}
