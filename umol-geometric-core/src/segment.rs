//! Directed 2D line segments and infinite-line intersection.

use crate::orientation::orientation_2d;
use crate::point::Point2D;
use crate::vector::Vector2D;

/// A directed 2D line segment from `start` to `end`.
///
/// This is an open value carrier with no field-level invariants. Zero-length and non-finite
/// segments are representable; direction-dependent operations return `None` for them, and
/// geometric predicates return `false`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment2D {
    pub start: Point2D,
    pub end: Point2D,
}

impl Segment2D {
    /// Creates a directed segment from `start` to `end`.
    pub const fn new(start: Point2D, end: Point2D) -> Self {
        Self { start, end }
    }

    /// Returns the displacement vector `end - start`.
    pub fn vector(self) -> Vector2D {
        self.end - self.start
    }

    /// Returns the squared Euclidean length of the segment.
    pub fn length_squared(self) -> f64 {
        self.vector().length_squared()
    }

    /// Returns the Euclidean length of the segment.
    pub fn length(self) -> f64 {
        self.vector().length()
    }

    /// Returns the unit direction vector from `start` toward `end`, or `None` if degenerate or
    /// non-finite.
    pub fn direction(self) -> Option<Vector2D> {
        self.vector().normalize()
    }

    /// Returns the unit vector perpendicular to the left of `start -> end` (90° CCW), or `None`
    /// if degenerate or non-finite.
    pub fn unit_left_normal(self) -> Option<Vector2D> {
        self.direction().map(Vector2D::left_normal)
    }

    /// Returns the unit vector perpendicular to the right of `start -> end` (90° CW), or `None`
    /// if degenerate or non-finite.
    pub fn unit_right_normal(self) -> Option<Vector2D> {
        self.direction().map(Vector2D::right_normal)
    }

    /// Returns the midpoint of the segment.
    pub fn midpoint(self) -> Point2D {
        self.start.midpoint(self.end)
    }

    /// Evaluates `start + parameter * (end - start)`.
    pub fn point_at(self, parameter: f64) -> Point2D {
        self.start + self.vector() * parameter
    }

    /// Translates the segment parallel to itself along [`Self::unit_left_normal`] by
    /// `signed_distance`, or returns `None` if the segment is degenerate, an input is non-finite,
    /// or translation overflows to a non-finite endpoint.
    ///
    /// # Semantic properties
    ///
    /// Preserves length and direction. Positive `signed_distance` shifts left; negative shifts
    /// right.
    pub fn offset(self, signed_distance: f64) -> Option<Segment2D> {
        if !signed_distance.is_finite() {
            return None;
        }
        let shift = self.unit_left_normal()? * signed_distance;
        let result = Self::new(self.start + shift, self.end + shift);
        (result.start.is_finite() && result.end.is_finite()).then_some(result)
    }

    /// Shortens `start` forward by `start_distance` and `end` backward by `end_distance` along
    /// [`Self::direction`].
    ///
    /// Returns `None` if the segment is degenerate or non-finite, either distance is negative or
    /// non-finite, `start_distance + end_distance` exceeds `self.length()`, or either resulting
    /// endpoint is non-finite.
    pub fn trim(self, start_distance: f64, end_distance: f64) -> Option<Segment2D> {
        if !start_distance.is_finite()
            || !end_distance.is_finite()
            || start_distance < 0.0
            || end_distance < 0.0
        {
            return None;
        }
        let length = self.length();
        let direction = self.direction()?;
        if start_distance + end_distance > length {
            return None;
        }
        let result = Self::new(
            self.start + direction * start_distance,
            self.end - direction * end_distance,
        );
        (result.start.is_finite() && result.end.is_finite()).then_some(result)
    }

    /// Returns the squared Euclidean distance from `point` to the closest point on `self`.
    pub fn distance_squared_to_point(self, point: Point2D) -> f64 {
        let vector = self.vector();
        let length_squared = vector.length_squared();
        if length_squared == 0.0 {
            return self.start.distance_squared(point);
        }
        let projection = ((point - self.start).dot(vector) / length_squared).clamp(0.0, 1.0);
        (self.start + vector * projection).distance_squared(point)
    }

    /// Returns whether `point` lies within Euclidean distance `tolerance` of `self`.
    ///
    /// Returns `false` if any input is non-finite or `tolerance < 0.0`.
    pub fn contains_point(self, point: Point2D, tolerance: f64) -> bool {
        if !tolerance.is_finite()
            || tolerance < 0.0
            || !self.start.is_finite()
            || !self.end.is_finite()
            || !point.is_finite()
        {
            return false;
        }
        self.distance_squared_to_point(point) <= tolerance * tolerance
    }

    /// Returns whether `self` and `other` intersect, including endpoint contact and collinear
    /// overlap within Euclidean distance `tolerance`.
    ///
    /// Returns `false` if any input is non-finite or `tolerance < 0.0`.
    ///
    /// # Semantic properties
    ///
    /// Symmetric (`a.intersects(b, tol) == b.intersects(a, tol)`) and invariant under reversing
    /// either segment.
    pub fn intersects(self, other: Segment2D, tolerance: f64) -> bool {
        if !tolerance.is_finite()
            || tolerance < 0.0
            || !self.start.is_finite()
            || !self.end.is_finite()
            || !other.start.is_finite()
            || !other.end.is_finite()
        {
            return false;
        }
        if self.contains_point(other.start, tolerance)
            || self.contains_point(other.end, tolerance)
            || other.contains_point(self.start, tolerance)
            || other.contains_point(self.end, tolerance)
        {
            return true;
        }
        let ab_c = orientation_2d(self.start, self.end, other.start);
        let ab_d = orientation_2d(self.start, self.end, other.end);
        let cd_a = orientation_2d(other.start, other.end, self.start);
        let cd_b = orientation_2d(other.start, other.end, self.end);
        opposite_nonzero_signs(ab_c, ab_d) && opposite_nonzero_signs(cd_a, cd_b)
    }
}

/// Returns the intersection of the two infinite lines `first_point + t * first_direction` and
/// `second_point + u * second_direction`, or `None` when the lines are parallel within
/// `|first_direction × second_direction| <= tolerance`, any input is non-finite, `tolerance < 0.0`,
/// or the intersection point overflows to non-finite coordinates.
pub fn line_intersection(
    first_point: Point2D,
    first_direction: Vector2D,
    second_point: Point2D,
    second_direction: Vector2D,
    tolerance: f64,
) -> Option<Point2D> {
    if !tolerance.is_finite()
        || tolerance < 0.0
        || !first_point.is_finite()
        || !first_direction.is_finite()
        || !second_point.is_finite()
        || !second_direction.is_finite()
    {
        return None;
    }
    let denominator = first_direction.cross(second_direction);
    if denominator.abs() <= tolerance || !denominator.is_finite() {
        return None;
    }
    let distance = (second_point - first_point).cross(second_direction) / denominator;
    let intersection = first_point + first_direction * distance;
    intersection.is_finite().then_some(intersection)
}

fn opposite_nonzero_signs(first: f64, second: f64) -> bool {
    (first > 0.0 && second < 0.0) || (first < 0.0 && second > 0.0)
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    fn test_segment2d_direction_and_normals() {
        let segment = Segment2D::new(Point2D::new(1.0, 2.0), Point2D::new(4.0, 6.0));
        assert_eq!(segment.vector(), Vector2D::new(3.0, 4.0));
        assert_eq!(segment.length_squared(), 25.0);
        assert_eq!(segment.length(), 5.0);
        assert_eq!(segment.midpoint(), Point2D::new(2.5, 4.0));
        assert_eq!(segment.point_at(0.25), Point2D::new(1.75, 3.0));
        assert_eq!(segment.direction(), Some(Vector2D::new(0.6, 0.8)));
        assert_eq!(segment.unit_left_normal(), Some(Vector2D::new(-0.8, 0.6)));
        assert_eq!(segment.unit_right_normal(), Some(Vector2D::new(0.8, -0.6)));
    }

    #[rstest]
    #[case::zero_length(Segment2D::new(Point2D::new(1.0, 1.0), Point2D::new(1.0, 1.0)))]
    #[case::non_finite(Segment2D::new(Point2D::zero(), Point2D::new(f64::NAN, 1.0)))]
    fn test_segment2d_direction_error(#[case] segment: Segment2D) {
        assert_eq!(segment.direction(), None);
        assert_eq!(segment.unit_left_normal(), None);
        assert_eq!(segment.unit_right_normal(), None);
    }

    #[rstest]
    #[case::left(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        0.5,
        Some(Segment2D::new(Point2D::new(0.0, 0.5), Point2D::new(2.0, 0.5)))
    )]
    #[case::right(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        -0.5,
        Some(Segment2D::new(Point2D::new(0.0, -0.5), Point2D::new(2.0, -0.5)))
    )]
    #[case::degenerate(
        Segment2D::new(Point2D::new(1.0, 1.0), Point2D::new(1.0, 1.0)),
        0.5,
        None
    )]
    #[case::nan_distance(
        Segment2D::new(Point2D::zero(), Point2D::new(1.0, 0.0)),
        f64::NAN,
        None
    )]
    fn test_segment2d_offset(
        #[case] segment: Segment2D,
        #[case] distance: f64,
        #[case] expected: Option<Segment2D>,
    ) {
        assert_eq!(segment.offset(distance), expected);
    }

    #[rstest]
    #[case::both_ends(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(4.0, 0.0)),
        0.5,
        1.0,
        Some(Segment2D::new(Point2D::new(0.5, 0.0), Point2D::new(3.0, 0.0)))
    )]
    #[case::exact_collapse(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        1.0,
        1.0,
        Some(Segment2D::new(Point2D::new(1.0, 0.0), Point2D::new(1.0, 0.0)))
    )]
    #[case::exceeds_length(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        1.5,
        1.0,
        None
    )]
    #[case::negative_trim(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        -0.1,
        0.0,
        None
    )]
    #[case::degenerate(
        Segment2D::new(Point2D::new(1.0, 1.0), Point2D::new(1.0, 1.0)),
        0.0,
        0.0,
        None
    )]
    fn test_segment2d_trim(
        #[case] segment: Segment2D,
        #[case] start_distance: f64,
        #[case] end_distance: f64,
        #[case] expected: Option<Segment2D>,
    ) {
        assert_eq!(segment.trim(start_distance, end_distance), expected);
    }

    #[rstest]
    #[case::interior_projection(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(4.0, 0.0)),
        Point2D::new(1.5, 3.0),
        9.0
    )]
    #[case::before_start(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(4.0, 0.0)),
        Point2D::new(-3.0, 4.0),
        25.0
    )]
    #[case::beyond_end(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(4.0, 0.0)),
        Point2D::new(7.0, 4.0),
        25.0
    )]
    #[case::degenerate(
        Segment2D::new(Point2D::new(1.0, 2.0), Point2D::new(1.0, 2.0)),
        Point2D::new(4.0, 6.0),
        25.0
    )]
    fn test_segment2d_distance_squared_to_point(
        #[case] segment: Segment2D,
        #[case] point: Point2D,
        #[case] expected: f64,
    ) {
        assert_eq!(segment.distance_squared_to_point(point), expected);
    }

    #[rstest]
    #[case::on_segment(Point2D::new(1.0, 0.0), 1e-9, true)]
    #[case::within_tolerance(Point2D::new(1.0, 5e-10), 1e-9, true)]
    #[case::outside_tolerance(Point2D::new(1.0, 1e-3), 1e-9, false)]
    #[case::beyond_endpoint(Point2D::new(3.0, 0.0), 1e-9, false)]
    #[case::negative_tolerance(Point2D::new(1.0, 0.0), -1e-9, false)]
    #[case::nan_point(Point2D::new(f64::NAN, 0.0), 1e-9, false)]
    fn test_segment2d_contains_point(
        #[case] point: Point2D,
        #[case] tolerance: f64,
        #[case] expected: bool,
    ) {
        let segment = Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0));
        assert_eq!(segment.contains_point(point, tolerance), expected);
    }

    #[rstest]
    #[case::crossing(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 2.0)),
        Segment2D::new(Point2D::new(0.0, 2.0), Point2D::new(2.0, 0.0)),
        true
    )]
    #[case::t_junction(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        Segment2D::new(Point2D::new(1.0, 0.0), Point2D::new(1.0, 2.0)),
        true
    )]
    #[case::collinear_overlap(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        Segment2D::new(Point2D::new(1.0, 0.0), Point2D::new(3.0, 0.0)),
        true
    )]
    #[case::collinear_disjoint(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(1.0, 0.0)),
        Segment2D::new(Point2D::new(2.0, 0.0), Point2D::new(3.0, 0.0)),
        false
    )]
    #[case::parallel(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)),
        Segment2D::new(Point2D::new(0.0, 1.0), Point2D::new(2.0, 1.0)),
        false
    )]
    #[case::skew_non_intersecting(
        Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(1.0, 0.0)),
        Segment2D::new(Point2D::new(2.0, -1.0), Point2D::new(2.0, 1.0)),
        false
    )]
    fn test_segment2d_intersects(
        #[case] first: Segment2D,
        #[case] second: Segment2D,
        #[case] expected: bool,
    ) {
        let reversed_first = Segment2D::new(first.end, first.start);
        let reversed_second = Segment2D::new(second.end, second.start);
        assert_eq!(first.intersects(second, 1e-9), expected);
        assert_eq!(second.intersects(first, 1e-9), expected);
        assert_eq!(reversed_first.intersects(second, 1e-9), expected);
        assert_eq!(first.intersects(reversed_second, 1e-9), expected);
    }

    #[rstest]
    #[case::orthogonal(
        Point2D::new(0.0, 1.0),
        Vector2D::new(1.0, 0.0),
        Point2D::new(3.0, 0.0),
        Vector2D::new(0.0, 1.0),
        Some(Point2D::new(3.0, 1.0))
    )]
    #[case::parallel(
        Point2D::new(0.0, 0.0),
        Vector2D::new(1.0, 1.0),
        Point2D::new(0.0, 1.0),
        Vector2D::new(2.0, 2.0),
        None
    )]
    #[case::zero_direction(
        Point2D::new(0.0, 0.0),
        Vector2D::zero(),
        Point2D::new(1.0, 0.0),
        Vector2D::new(0.0, 1.0),
        None
    )]
    fn test_line_intersection(
        #[case] first_point: Point2D,
        #[case] first_direction: Vector2D,
        #[case] second_point: Point2D,
        #[case] second_direction: Vector2D,
        #[case] expected: Option<Point2D>,
    ) {
        assert_eq!(
            line_intersection(
                first_point,
                first_direction,
                second_point,
                second_direction,
                1e-9,
            ),
            expected
        );
    }
}
