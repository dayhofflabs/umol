//! In-plane direction and angular-sector primitives for 2D depictions.

use std::f64::consts::{PI, TAU};

use crate::point::Point3D;
use crate::vector::Vector2D;

/// The largest open angular sector around a vertex, produced by [`largest_angular_gap`].
///
/// `bisector` is a finite unit vector pointing along the midpoint of the gap, and `span` is the
/// angular extent in radians in `(0, 2π]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AngularGap {
    bisector: Vector2D,
    span: f64,
}

impl AngularGap {
    /// Returns the unit vector bisecting this angular gap.
    pub const fn bisector(&self) -> Vector2D {
        self.bisector
    }

    /// Returns the angular width of this gap in radians, in `(0, 2π]`.
    pub const fn span(&self) -> f64 {
        self.span
    }
}

/// The open in-plane (z = 0) direction at `center`: opposite the mean of the unit
/// vectors to `neighbors`. This is where a virtual ligand sits when a wedge is read
/// against a 2D depiction.
pub fn complementary_direction(center: Point3D, neighbors: &[Point3D]) -> Point3D {
    let directions = neighbors
        .iter()
        .map(|neighbor| neighbor.xy() - center.xy())
        .collect::<Vec<_>>();
    let offset = complementary_direction_2d(&directions);
    Point3D::new(center.x + offset.x, center.y + offset.y, 0.0)
}

/// Returns the negated sum of the normalized finite nonzero vectors in `directions`.
///
/// Zero-length and non-finite directions are ignored. Returns [`Vector2D::zero`] when no valid
/// directions are supplied or their unit vectors cancel symmetrically.
pub fn complementary_direction_2d(directions: &[Vector2D]) -> Vector2D {
    let mut sum = Vector2D::zero();
    for &direction in directions {
        if let Some(unit) = direction.normalize() {
            sum = sum + unit;
        }
    }
    if sum.x == 0.0 && sum.y == 0.0 {
        Vector2D::zero()
    } else {
        -sum
    }
}

/// Finds the largest open angular sector among the finite nonzero rays in `directions`, or
/// returns `None` when no finite nonzero direction is present.
///
/// A single ray yields a full `2π` complement pointing directly opposite that ray. When multiple
/// gaps tie for the maximum span, the gap starting at the smallest counter-clockwise angle in
/// `[0, 2π)` is selected.
///
/// # Semantic properties
///
/// Invariant under permutation of `directions` and under positive scaling of each direction.
pub fn largest_angular_gap(directions: &[Vector2D]) -> Option<AngularGap> {
    let mut angles = directions
        .iter()
        .filter_map(|direction| {
            let unit = direction.normalize()?;
            let angle = unit.angle();
            let normalized = if angle < 0.0 {
                angle + TAU
            } else if angle == 0.0 {
                0.0
            } else {
                angle
            };
            Some(normalized)
        })
        .collect::<Vec<_>>();

    match angles.len() {
        0 => None,
        1 => Some(AngularGap {
            bisector: Vector2D::from_angle(angles[0] + PI),
            span: TAU,
        }),
        _ => {
            angles.sort_by(f64::total_cmp);
            let mut largest_start = angles[0];
            let mut largest_span = 0.0;
            for index in 0..angles.len() {
                let start = angles[index];
                let end = if index + 1 == angles.len() {
                    angles[0] + TAU
                } else {
                    angles[index + 1]
                };
                let span = end - start;
                if span > largest_span {
                    largest_start = start;
                    largest_span = span;
                }
            }
            Some(AngularGap {
                bisector: Vector2D::from_angle(largest_start + largest_span / 2.0),
                span: largest_span,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::two_orthogonal(
        vec![Point3D::new(1.0, 0.0, 0.0), Point3D::new(0.0, 1.0, 0.0)],
        Point3D::new(-1.0, -1.0, 0.0)
    )]
    #[case::opposite_pair_cancels(
        vec![Point3D::new(1.0, 0.0, 0.0), Point3D::new(-1.0, 0.0, 0.0)],
        Point3D::new(0.0, 0.0, 0.0)
    )]
    fn test_complementary_direction(#[case] neighbors: Vec<Point3D>, #[case] expected: Point3D) {
        assert_eq!(
            complementary_direction(Point3D::zero(), &neighbors),
            expected
        );
    }

    #[rstest]
    #[case::empty(vec![], Vector2D::zero())]
    #[case::two_orthogonal(
        vec![Vector2D::new(3.0, 0.0), Vector2D::new(0.0, 5.0)],
        Vector2D::new(-1.0, -1.0)
    )]
    #[case::opposite_cancels(
        vec![Vector2D::new(1.0, 0.0), Vector2D::new(-2.0, 0.0)],
        Vector2D::zero()
    )]
    #[case::skips_zero_and_nan(
        vec![Vector2D::zero(), Vector2D::new(f64::NAN, 1.0), Vector2D::new(0.0, 4.0)],
        Vector2D::new(0.0, -1.0)
    )]
    fn test_complementary_direction_2d(
        #[case] directions: Vec<Vector2D>,
        #[case] expected: Vector2D,
    ) {
        assert_eq!(complementary_direction_2d(&directions), expected);
    }

    #[rstest]
    #[case::empty(vec![])]
    #[case::zero_and_non_finite(vec![Vector2D::zero(), Vector2D::new(f64::NAN, 0.0)])]
    fn test_largest_angular_gap_none(#[case] directions: Vec<Vector2D>) {
        assert_eq!(largest_angular_gap(&directions), None);
    }

    #[rstest]
    #[case::single_right(vec![Vector2D::new(2.0, 0.0)], Vector2D::new(-1.0, 0.0), TAU)]
    #[case::two_orthogonal(
        vec![Vector2D::new(1.0, 0.0), Vector2D::new(0.0, 1.0)],
        Vector2D::from_angle(5.0 * FRAC_PI_4),
        3.0 * FRAC_PI_2
    )]
    #[case::two_orthogonal_reordered(
        vec![Vector2D::new(0.0, 3.0), Vector2D::new(2.0, 0.0)],
        Vector2D::from_angle(5.0 * FRAC_PI_4),
        3.0 * FRAC_PI_2
    )]
    #[case::three_asymmetric(
        vec![
            Vector2D::new(1.0, 0.0),
            Vector2D::new(0.0, 1.0),
            Vector2D::new(-1.0, 0.0),
        ],
        Vector2D::new(0.0, -1.0),
        PI
    )]
    #[case::collinear_tie(
        vec![Vector2D::new(-1.0, 0.0), Vector2D::new(1.0, 0.0)],
        Vector2D::new(0.0, 1.0),
        PI
    )]
    fn test_largest_angular_gap(
        #[case] directions: Vec<Vector2D>,
        #[case] expected_bisector: Vector2D,
        #[case] expected_span: f64,
    ) {
        let gap = largest_angular_gap(&directions).unwrap();
        assert!((gap.bisector().x - expected_bisector.x).abs() < 1e-12);
        assert!((gap.bisector().y - expected_bisector.y).abs() < 1e-12);
        assert!((gap.span() - expected_span).abs() < 1e-12);
        assert!((gap.bisector().length() - 1.0).abs() < 1e-12);
    }
}
