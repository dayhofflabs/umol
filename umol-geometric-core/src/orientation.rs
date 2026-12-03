//! Orientation (handedness) of ordered point tuples.

use crate::point::{Point2D, Point3D};
use crate::vector::Vector3D;

/// Twice the signed area of triangle `(a, b, c)`, i.e. `(b - a) × (c - a)`.
///
/// Positive when `(a, b, c)` winds counter-clockwise (`c` lies left of the directed line from
/// `a` to `b` in a y-up frame), negative when clockwise, and zero when collinear.
pub fn orientation_2d(a: Point2D, b: Point2D, c: Point2D) -> f64 {
    (b - a).cross(c - a)
}

/// Signed volume of the tetrahedron `(a, b, c, d)` — the 3×3 determinant of the
/// edge vectors from `a`, i.e. six times the geometric volume. Its **sign** is the
/// orientation / handedness of the ordered tuple; callers take the sign.
pub fn signed_volume(a: Point3D, b: Point3D, c: Point3D, d: Point3D) -> f64 {
    (b - a).dot((c - a).cross(d - a))
}

/// Relative tolerance below which a component perpendicular to an axis counts as absent: the
/// perpendicular length is compared with `AXIS_SIDE_TOLERANCE` times the axis length.
pub const AXIS_SIDE_TOLERANCE: f64 = 1e-6;

/// Whether `first` and `second` lie on the same side of the line through `axis_start` and
/// `axis_end`, judged by their components perpendicular to it. `None` when the axis has no
/// length, any input is non-finite, or either perpendicular component is within
/// [`AXIS_SIDE_TOLERANCE`] of the axis length, so all-zero and collinear positions are never read
/// as a side. One formula serves planar and spatial coordinates.
pub fn same_side_of_axis(
    axis_start: Point3D,
    axis_end: Point3D,
    first: Point3D,
    second: Point3D,
) -> Option<bool> {
    if !axis_start.is_finite() || !axis_end.is_finite() || !first.is_finite() || !second.is_finite()
    {
        return None;
    }
    let mut axis = axis_end - axis_start;
    let mut rel_first = first - axis_start;
    let mut rel_second = second - axis_start;
    if !axis.is_finite() || !rel_first.is_finite() || !rel_second.is_finite() {
        let scale = [axis_start, axis_end, first, second]
            .into_iter()
            .flat_map(|point| [point.x.abs(), point.y.abs(), point.z.abs()])
            .fold(0.0, f64::max);
        if scale == 0.0 || !scale.is_finite() {
            return None;
        }
        let scaled =
            |point: Point3D| Point3D::new(point.x / scale, point.y / scale, point.z / scale);
        let origin = scaled(axis_start);
        axis = scaled(axis_end) - origin;
        rel_first = scaled(first) - origin;
        rel_second = scaled(second) - origin;
    }
    let unit_axis = axis.normalize()?;
    let axis_length = axis.length();
    let perpendicular_unit = |relative: Vector3D| {
        let scale = relative.x.abs().max(relative.y.abs()).max(relative.z.abs());
        if scale == 0.0 {
            return None;
        }
        let scaled = relative / scale;
        let perpendicular = scaled - unit_axis * scaled.dot(unit_axis);
        let perp_length = perpendicular.length();
        let within_tolerance = if scale <= axis_length {
            perp_length * (scale / axis_length) <= AXIS_SIDE_TOLERANCE
        } else {
            perp_length <= AXIS_SIDE_TOLERANCE * (axis_length / scale)
        };
        if within_tolerance {
            return None;
        }
        perpendicular.normalize()
    };
    let p = perpendicular_unit(rel_first)?;
    let q = perpendicular_unit(rel_second)?;
    Some(p.dot(q) > 0.0)
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::ccw(Point2D::new(1.0, 0.0), Point2D::new(0.0, 1.0), 1.0)]
    #[case::cw(Point2D::new(0.0, 1.0), Point2D::new(1.0, 0.0), -1.0)]
    #[case::collinear(Point2D::new(1.0, 2.0), Point2D::new(2.0, 4.0), 0.0)]
    fn test_orientation_2d(#[case] b: Point2D, #[case] c: Point2D, #[case] expected: f64) {
        assert_eq!(orientation_2d(Point2D::zero(), b, c), expected);
    }

    #[rstest]
    #[case::right_handed(
        Point3D::new(1.0, 0.0, 0.0),
        Point3D::new(0.0, 1.0, 0.0),
        Point3D::new(0.0, 0.0, 1.0),
        1.0
    )]
    #[case::left_handed(
        Point3D::new(0.0, 1.0, 0.0),
        Point3D::new(1.0, 0.0, 0.0),
        Point3D::new(0.0, 0.0, 1.0),
        -1.0
    )]
    #[case::degenerate_coplanar(
        Point3D::new(1.0, 0.0, 0.0),
        Point3D::new(0.0, 1.0, 0.0),
        Point3D::new(1.0, 1.0, 0.0),
        0.0
    )]
    fn test_signed_volume(
        #[case] b: Point3D,
        #[case] c: Point3D,
        #[case] d: Point3D,
        #[case] expected: f64,
    ) {
        assert_eq!(signed_volume(Point3D::zero(), b, c, d), expected);
    }

    #[rstest]
    #[case::same_side_planar(Point3D::new(0.3, 1.0, 0.0), Point3D::new(0.7, 0.5, 0.0), Some(true))]
    #[case::opposite_side_planar(Point3D::new(0.3, 1.0, 0.0), Point3D::new(0.7, -0.5, 0.0), Some(false))]
    #[case::same_side_spatial(Point3D::new(0.3, 0.0, 1.0), Point3D::new(0.7, 0.4, 0.9), Some(true))]
    #[case::opposite_side_spatial(Point3D::new(0.3, 0.0, 1.0), Point3D::new(0.7, 0.0, -1.0), Some(false))]
    #[case::perpendicular_in_space(
        Point3D::new(0.3, 1.0, 0.0),
        Point3D::new(0.7, 0.0, 1.0),
        Some(false)
    )]
    #[case::first_on_axis(Point3D::new(0.3, 0.0, 0.0), Point3D::new(0.7, 1.0, 0.0), None)]
    #[case::second_on_axis(Point3D::new(0.3, 1.0, 0.0), Point3D::new(1.5, 0.0, 0.0), None)]
    #[case::at_tolerance(Point3D::new(0.3, 1e-6, 0.0), Point3D::new(0.7, 1.0, 0.0), None)]
    #[case::above_tolerance(Point3D::new(0.3, 2e-6, 0.0), Point3D::new(0.7, 1.0, 0.0), Some(true))]
    #[case::nan_point(Point3D::new(f64::NAN, 1.0, 0.0), Point3D::new(0.7, 1.0, 0.0), None)]
    fn test_same_side_of_axis(
        #[case] first: Point3D,
        #[case] second: Point3D,
        #[case] expected: Option<bool>,
    ) {
        assert_eq!(
            same_side_of_axis(Point3D::zero(), Point3D::new(1.0, 0.0, 0.0), first, second),
            expected
        );
    }

    #[rstest]
    #[case::large_scale(
        Point3D::zero(),
        Point3D::new(2e300, 0.0, 0.0),
        Point3D::new(0.0, 1e300, 0.0),
        Point3D::new(2e300, -1e300, 0.0),
        Some(false)
    )]
    #[case::tiny_scale(
        Point3D::zero(),
        Point3D::new(2e-200, 0.0, 0.0),
        Point3D::new(0.0, 1e-200, 0.0),
        Point3D::new(2e-200, 1e-200, 0.0),
        Some(true)
    )]
    #[case::spanning_f64_max(
        Point3D::new(-1e308, 0.0, 0.0),
        Point3D::new(1e308, 0.0, 0.0),
        Point3D::new(0.0, 1e308, 0.0),
        Point3D::new(0.0, -1e308, 0.0),
        Some(false)
    )]
    fn test_same_side_of_axis_extreme_scale(
        #[case] axis_start: Point3D,
        #[case] axis_end: Point3D,
        #[case] first: Point3D,
        #[case] second: Point3D,
        #[case] expected: Option<bool>,
    ) {
        assert_eq!(
            same_side_of_axis(axis_start, axis_end, first, second),
            expected
        );
    }

    #[rstest]
    #[case::zero_length_axis(Point3D::zero(), Point3D::zero())]
    #[case::all_zero_positions(Point3D::zero(), Point3D::zero())]
    #[case::infinite_axis(Point3D::zero(), Point3D::new(f64::INFINITY, 0.0, 0.0))]
    fn test_same_side_of_axis_degenerate_axis(
        #[case] axis_start: Point3D,
        #[case] axis_end: Point3D,
    ) {
        assert_eq!(
            same_side_of_axis(
                axis_start,
                axis_end,
                Point3D::new(0.0, 1.0, 0.0),
                Point3D::zero()
            ),
            None
        );
    }
}
