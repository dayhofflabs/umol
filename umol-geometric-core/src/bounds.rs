//! Finite, non-empty axis-aligned 2D bounding boxes.

use crate::point::Point2D;

/// A finite, non-empty axis-aligned 2D bounding box.
///
/// Every value satisfies `min.is_finite()`, `max.is_finite()`, `min.x <= max.x`, and
/// `min.y <= max.y`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds2D {
    min: Point2D,
    max: Point2D,
}

impl Bounds2D {
    /// Constructs a bounding box from `min` and `max`, or returns `None` if either corner is
    /// non-finite or `min` exceeds `max` on either axis.
    pub fn new(min: Point2D, max: Point2D) -> Option<Self> {
        (min.is_finite() && max.is_finite() && min.x <= max.x && min.y <= max.y)
            .then_some(Self { min, max })
    }

    /// Constructs a degenerate bounding box covering a single finite `point`, or returns `None`
    /// if `point` is non-finite.
    pub fn from_point(point: Point2D) -> Option<Self> {
        point.is_finite().then_some(Self {
            min: point,
            max: point,
        })
    }

    /// Constructs the minimal bounding box enclosing `points`, or returns `None` if `points` is
    /// empty or contains a non-finite point.
    ///
    /// # Semantic properties
    ///
    /// Invariant under permutation of `points`.
    pub fn from_points(points: impl IntoIterator<Item = Point2D>) -> Option<Self> {
        let mut iter = points.into_iter();
        let mut bounds = Self::from_point(iter.next()?)?;
        for point in iter {
            bounds = bounds.include_point(point)?;
        }
        Some(bounds)
    }

    /// Returns the component-wise minimum corner.
    pub const fn min(&self) -> Point2D {
        self.min
    }

    /// Returns the component-wise maximum corner.
    pub const fn max(&self) -> Point2D {
        self.max
    }

    /// Returns the horizontal extent `max.x - min.x`.
    pub fn width(&self) -> f64 {
        self.max.x - self.min.x
    }

    /// Returns the vertical extent `max.y - min.y`.
    pub fn height(&self) -> f64 {
        self.max.y - self.min.y
    }

    /// Returns the midpoint between `min` and `max`.
    pub fn center(&self) -> Point2D {
        self.min.midpoint(self.max)
    }

    /// Returns the minimal bounding box covering `self` and `point`, or `None` if `point` is
    /// non-finite.
    pub fn include_point(self, point: Point2D) -> Option<Self> {
        if !point.is_finite() {
            return None;
        }
        Some(Self {
            min: Point2D::new(self.min.x.min(point.x), self.min.y.min(point.y)),
            max: Point2D::new(self.max.x.max(point.x), self.max.y.max(point.y)),
        })
    }

    /// Returns the minimal bounding box enclosing both `self` and `other`.
    ///
    /// # Semantic properties
    ///
    /// Commutative, associative, and idempotent.
    pub fn union(self, other: Self) -> Self {
        Self {
            min: Point2D::new(self.min.x.min(other.min.x), self.min.y.min(other.min.y)),
            max: Point2D::new(self.max.x.max(other.max.x), self.max.y.max(other.max.y)),
        }
    }

    /// Returns the bounding box expanded outward by `margin` on all four sides, or `None` if
    /// `margin` is negative, non-finite, or overflows to a non-finite corner.
    pub fn expand(self, margin: f64) -> Option<Self> {
        if !margin.is_finite() || margin < 0.0 {
            return None;
        }
        Self::new(
            Point2D::new(self.min.x - margin, self.min.y - margin),
            Point2D::new(self.max.x + margin, self.max.y + margin),
        )
    }

    /// Returns whether `point` lies inside or on the boundary of `self`.
    pub fn contains_point(&self, point: Point2D) -> bool {
        point.x >= self.min.x
            && point.x <= self.max.x
            && point.y >= self.min.y
            && point.y <= self.max.y
    }
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::ordered(
        Point2D::new(-1.0, -2.0),
        Point2D::new(3.0, 4.0),
        Some((Point2D::new(-1.0, -2.0), Point2D::new(3.0, 4.0)))
    )]
    #[case::single_point(
        Point2D::new(2.0, 5.0),
        Point2D::new(2.0, 5.0),
        Some((Point2D::new(2.0, 5.0), Point2D::new(2.0, 5.0)))
    )]
    #[case::inverted_x(Point2D::new(3.0, 0.0), Point2D::new(1.0, 2.0), None)]
    #[case::inverted_y(Point2D::new(0.0, 3.0), Point2D::new(2.0, 1.0), None)]
    #[case::nan_min(Point2D::new(f64::NAN, 0.0), Point2D::new(1.0, 1.0), None)]
    #[case::infinite_max(Point2D::new(0.0, 0.0), Point2D::new(f64::INFINITY, 1.0), None)]
    fn test_bounds2d_new(
        #[case] min: Point2D,
        #[case] max: Point2D,
        #[case] expected: Option<(Point2D, Point2D)>,
    ) {
        let actual = Bounds2D::new(min, max).map(|bounds| (bounds.min(), bounds.max()));
        assert_eq!(actual, expected);
    }

    #[rstest]
    #[case::finite(Point2D::new(1.0, -2.0), true)]
    #[case::nan(Point2D::new(f64::NAN, 0.0), false)]
    #[case::infinite(Point2D::new(0.0, f64::NEG_INFINITY), false)]
    fn test_bounds2d_from_point(#[case] point: Point2D, #[case] is_valid: bool) {
        let actual = Bounds2D::from_point(point);
        if is_valid {
            let bounds = actual.unwrap();
            assert_eq!(bounds.min(), point);
            assert_eq!(bounds.max(), point);
        } else {
            assert_eq!(actual, None);
        }
    }

    #[rstest]
    #[case::empty(vec![], None)]
    #[case::single(
        vec![Point2D::new(1.0, 2.0)],
        Bounds2D::new(Point2D::new(1.0, 2.0), Point2D::new(1.0, 2.0))
    )]
    #[case::multiple(
        vec![Point2D::new(2.0, -1.0), Point2D::new(-3.0, 5.0), Point2D::new(0.0, 2.0)],
        Bounds2D::new(Point2D::new(-3.0, -1.0), Point2D::new(2.0, 5.0))
    )]
    #[case::contains_nan(
        vec![Point2D::new(0.0, 0.0), Point2D::new(f64::NAN, 1.0)],
        None
    )]
    fn test_bounds2d_from_points(#[case] points: Vec<Point2D>, #[case] expected: Option<Bounds2D>) {
        assert_eq!(Bounds2D::from_points(points), expected);
    }

    #[rstest]
    fn test_bounds2d_queries() {
        let bounds = Bounds2D::new(Point2D::new(-2.0, 1.0), Point2D::new(4.0, 5.0)).unwrap();
        assert_eq!(bounds.width(), 6.0);
        assert_eq!(bounds.height(), 4.0);
        assert_eq!(bounds.center(), Point2D::new(1.0, 3.0));
    }

    #[rstest]
    #[case::inside(Point2D::new(0.0, 2.0), Some(Bounds2D::new(Point2D::new(-1.0, 0.0), Point2D::new(2.0, 3.0)).unwrap()))]
    #[case::outside(Point2D::new(-4.0, 5.0), Some(Bounds2D::new(Point2D::new(-4.0, 0.0), Point2D::new(2.0, 5.0)).unwrap()))]
    #[case::non_finite(Point2D::new(f64::INFINITY, 0.0), None)]
    fn test_bounds2d_include_point(#[case] point: Point2D, #[case] expected: Option<Bounds2D>) {
        let bounds = Bounds2D::new(Point2D::new(-1.0, 0.0), Point2D::new(2.0, 3.0)).unwrap();
        assert_eq!(bounds.include_point(point), expected);
    }

    #[rstest]
    fn test_bounds2d_union() {
        let first = Bounds2D::new(Point2D::new(-2.0, 0.0), Point2D::new(1.0, 3.0)).unwrap();
        let second = Bounds2D::new(Point2D::new(0.0, -4.0), Point2D::new(5.0, 2.0)).unwrap();
        let expected = Bounds2D::new(Point2D::new(-2.0, -4.0), Point2D::new(5.0, 3.0)).unwrap();
        assert_eq!(first.union(second), expected);
        assert_eq!(second.union(first), expected);
        assert_eq!(first.union(first), first);
    }

    #[rstest]
    #[case::zero(
        Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(3.0, 4.0)).unwrap(),
        0.0,
        Some(Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(3.0, 4.0)).unwrap())
    )]
    #[case::positive(
        Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(3.0, 4.0)).unwrap(),
        0.5,
        Some(Bounds2D::new(Point2D::new(-1.5, 1.5), Point2D::new(3.5, 4.5)).unwrap())
    )]
    #[case::negative(
        Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(3.0, 4.0)).unwrap(),
        -0.5,
        None
    )]
    #[case::nan(
        Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(3.0, 4.0)).unwrap(),
        f64::NAN,
        None
    )]
    #[case::overflow(
        Bounds2D::new(Point2D::zero(), Point2D::new(f64::MAX, f64::MAX)).unwrap(),
        f64::MAX,
        None
    )]
    fn test_bounds2d_expand(
        #[case] bounds: Bounds2D,
        #[case] margin: f64,
        #[case] expected: Option<Bounds2D>,
    ) {
        assert_eq!(bounds.expand(margin), expected);
    }

    #[rstest]
    #[case::interior(Point2D::new(0.0, 1.0), true)]
    #[case::boundary(Point2D::new(-1.0, 3.0), true)]
    #[case::outside(Point2D::new(2.5, 1.0), false)]
    #[case::nan(Point2D::new(f64::NAN, 1.0), false)]
    fn test_bounds2d_contains_point(#[case] point: Point2D, #[case] expected: bool) {
        let bounds = Bounds2D::new(Point2D::new(-1.0, 0.0), Point2D::new(2.0, 3.0)).unwrap();
        assert_eq!(bounds.contains_point(point), expected);
    }
}
