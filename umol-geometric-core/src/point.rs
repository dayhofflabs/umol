//! Dimensionless 2D and 3D Cartesian coordinate types.

use std::ops::{Add, Sub};

use crate::vector::{Vector2D, Vector3D};

/// Two-dimensional Cartesian point.
///
/// This is an open value carrier with no field-level invariants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point2D {
    pub x: f64,
    pub y: f64,
}

impl Point2D {
    /// Creates a 2D point at `(x, y)`.
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Returns the origin `(0.0, 0.0)`.
    pub const fn zero() -> Self {
        Self { x: 0.0, y: 0.0 }
    }

    /// Returns whether both coordinates are finite.
    pub const fn is_finite(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns whether both coordinates are bitwise positive zero.
    pub const fn is_zero(&self) -> bool {
        self.x.to_bits() == 0 && self.y.to_bits() == 0
    }

    /// Returns the midpoint between `self` and `other`.
    pub fn midpoint(self, other: Point2D) -> Point2D {
        Self {
            x: (self.x + other.x) / 2.0,
            y: (self.y + other.y) / 2.0,
        }
    }

    /// Returns the squared Euclidean distance between `self` and `other`.
    pub fn distance_squared(self, other: Point2D) -> f64 {
        (other - self).length_squared()
    }

    /// Returns the Euclidean distance between `self` and `other`.
    pub fn distance(self, other: Point2D) -> f64 {
        (other - self).length()
    }

    /// Lifts this point into 3D with the given `z` coordinate.
    pub const fn with_z(self, z: f64) -> Point3D {
        Point3D::new(self.x, self.y, z)
    }
}

impl Sub<Point2D> for Point2D {
    type Output = Vector2D;

    fn sub(self, rhs: Point2D) -> Self::Output {
        Vector2D::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl Add<Vector2D> for Point2D {
    type Output = Point2D;

    fn add(self, rhs: Vector2D) -> Self::Output {
        Point2D::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl Sub<Vector2D> for Point2D {
    type Output = Point2D;

    fn sub(self, rhs: Vector2D) -> Self::Output {
        Point2D::new(self.x - rhs.x, self.y - rhs.y)
    }
}

/// Three-dimensional Cartesian point.
///
/// This is an open value carrier with no field-level invariants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point3D {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3D {
    /// Creates a 3D point at `(x, y, z)`.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns the origin `(0.0, 0.0, 0.0)`.
    pub const fn zero() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    /// Returns whether all three coordinates are bitwise positive zero.
    pub const fn is_zero(&self) -> bool {
        self.x.to_bits() == 0 && self.y.to_bits() == 0 && self.z.to_bits() == 0
    }

    /// Returns whether all three coordinates are finite.
    pub const fn is_finite(&self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Returns whether every point in `positions` is bitwise positive zero.
    pub fn all_zero(positions: &[Point3D]) -> bool {
        positions.iter().all(|p| p.is_zero())
    }

    /// Returns the midpoint between `self` and `other`.
    pub fn midpoint(self, other: Point3D) -> Point3D {
        Self {
            x: (self.x + other.x) / 2.0,
            y: (self.y + other.y) / 2.0,
            z: (self.z + other.z) / 2.0,
        }
    }

    /// Returns the squared Euclidean distance between `self` and `other`.
    pub fn distance_squared(self, other: Point3D) -> f64 {
        (other - self).length_squared()
    }

    /// Returns the Euclidean distance between `self` and `other`.
    pub fn distance(self, other: Point3D) -> f64 {
        (other - self).length()
    }

    /// Projects this point orthogonally onto the xy-plane.
    pub const fn xy(self) -> Point2D {
        Point2D::new(self.x, self.y)
    }
}

impl Sub<Point3D> for Point3D {
    type Output = Vector3D;

    fn sub(self, rhs: Point3D) -> Self::Output {
        Vector3D::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Add<Vector3D> for Point3D {
    type Output = Point3D;

    fn add(self, rhs: Vector3D) -> Self::Output {
        Point3D::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub<Vector3D> for Point3D {
    type Output = Point3D;

    fn sub(self, rhs: Vector3D) -> Self::Output {
        Point3D::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::finite(Point2D::new(1.0, 2.0), true)]
    #[case::infinite(Point2D::new(f64::INFINITY, 2.0), false)]
    #[case::nan(Point2D::new(f64::NAN, 2.0), false)]
    fn test_point2d_is_finite(#[case] point: Point2D, #[case] expected: bool) {
        assert_eq!(point.is_finite(), expected);
    }

    #[rstest]
    #[case::zero(Point2D::zero(), true)]
    #[case::negative_zero(Point2D::new(-0.0, 0.0), false)]
    #[case::nonzero(Point2D::new(0.0, 1.0), false)]
    fn test_point2d_is_zero(#[case] point: Point2D, #[case] expected: bool) {
        assert_eq!(point.is_zero(), expected);
    }

    #[rstest]
    #[case::symmetric(Point2D::new(-2.0, 4.0), Point2D::new(6.0, -2.0), Point2D::new(2.0, 1.0))]
    #[case::coincident(Point2D::new(1.5, -3.5), Point2D::new(1.5, -3.5), Point2D::new(1.5, -3.5))]
    fn test_point2d_midpoint(
        #[case] first: Point2D,
        #[case] second: Point2D,
        #[case] expected: Point2D,
    ) {
        assert_eq!(first.midpoint(second), expected);
        assert_eq!(second.midpoint(first), expected);
    }

    #[rstest]
    #[case::pythagorean(Point2D::new(1.0, 2.0), Point2D::new(4.0, 6.0), 25.0, 5.0)]
    #[case::coincident(Point2D::new(1.0, 2.0), Point2D::new(1.0, 2.0), 0.0, 0.0)]
    fn test_point2d_distance(
        #[case] first: Point2D,
        #[case] second: Point2D,
        #[case] expected_squared: f64,
        #[case] expected: f64,
    ) {
        assert_eq!(first.distance_squared(second), expected_squared);
        assert_eq!(first.distance(second), expected);
    }

    #[rstest]
    fn test_point2d_affine_and_lift() {
        let first = Point2D::new(1.0, 2.0);
        let second = Point2D::new(4.0, -3.0);
        let delta = second - first;
        assert_eq!(delta, Vector2D::new(3.0, -5.0));
        assert_eq!(first + delta, second);
        assert_eq!(second - delta, first);
        assert_eq!(first.with_z(7.0), Point3D::new(1.0, 2.0, 7.0));
    }

    #[rstest]
    #[case::zero(Point3D::zero(), true)]
    #[case::negative_zero(Point3D::new(-0.0, 0.0, 0.0), false)]
    #[case::nonzero(Point3D::new(0.0, 1.0, 0.0), false)]
    fn test_point3d_is_zero(#[case] point: Point3D, #[case] expected: bool) {
        assert_eq!(point.is_zero(), expected);
    }

    #[rstest]
    #[case::finite(Point3D::new(1.0, 2.0, 3.0), true)]
    #[case::infinite(Point3D::new(f64::INFINITY, 2.0, 3.0), false)]
    #[case::nan(Point3D::new(f64::NAN, 2.0, 3.0), false)]
    fn test_point3d_is_finite(#[case] point: Point3D, #[case] expected: bool) {
        assert_eq!(point.is_finite(), expected);
    }

    #[rstest]
    #[case::zero(vec![Point3D::zero()], true)]
    #[case::negative_zero(vec![Point3D::new(-0.0, 0.0, 0.0)], false)]
    #[case::nonzero(vec![Point3D::new(0.0, 1.0, 0.0)], false)]
    fn test_point3d_all_zero(#[case] positions: Vec<Point3D>, #[case] expected: bool) {
        assert_eq!(Point3D::all_zero(&positions), expected);
    }

    #[rstest]
    #[case::general(
        Point3D::new(1.0, 2.0, 3.0),
        Point3D::new(3.0, 5.0, 9.0),
        Point3D::new(2.0, 3.5, 6.0),
        49.0,
        7.0
    )]
    fn test_point3d_midpoint_and_distance(
        #[case] first: Point3D,
        #[case] second: Point3D,
        #[case] expected_midpoint: Point3D,
        #[case] expected_squared: f64,
        #[case] expected_distance: f64,
    ) {
        assert_eq!(first.midpoint(second), expected_midpoint);
        assert_eq!(first.distance_squared(second), expected_squared);
        assert_eq!(first.distance(second), expected_distance);
    }

    #[rstest]
    fn test_point3d_affine_and_xy() {
        let first = Point3D::new(1.0, 2.0, 3.0);
        let second = Point3D::new(4.0, -3.0, 8.0);
        let delta = second - first;
        assert_eq!(delta, Vector3D::new(3.0, -5.0, 5.0));
        assert_eq!(first + delta, second);
        assert_eq!(second - delta, first);
        assert_eq!(first.xy(), Point2D::new(1.0, 2.0));
        assert_eq!(first.xy().with_z(first.z), first);
    }
}
