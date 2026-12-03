//! Simple 2D polygon operations over ordered vertex slices.

use crate::point::Point2D;
use crate::segment::{line_intersection, Segment2D};
use crate::vector::Vector2D;

/// Returns the signed area of the closed polygon defined by `vertices`.
///
/// Positive for counter-clockwise winding and negative for clockwise winding in a y-up frame.
/// Returns `0.0` for fewer than three vertices.
///
/// # Semantic properties
///
/// Reversing vertex order negates the signed area; cyclic rotation preserves it.
pub fn signed_area(vertices: &[Point2D]) -> f64 {
    let Some(&origin) = vertices.first() else {
        return 0.0;
    };
    if vertices.len() < 3 {
        return 0.0;
    }
    let mut double_area = 0.0;
    for index in 1..(vertices.len() - 1) {
        double_area += (vertices[index] - origin).cross(vertices[index + 1] - origin);
    }
    double_area / 2.0
}

/// Returns the area centroid of the simple polygon defined by `vertices`, or `None` if fewer than
/// three vertices are supplied, any vertex is non-finite, or the signed area is zero or
/// non-finite.
///
/// # Semantic properties
///
/// Invariant under cyclic rotation and reversal of `vertices`, and invariant under subdividing an
/// edge with collinear points.
pub fn centroid(vertices: &[Point2D]) -> Option<Point2D> {
    if vertices.len() < 3 || !vertices.iter().all(Point2D::is_finite) {
        return None;
    }
    let origin = vertices[0];
    let mut double_area = 0.0;
    let mut weighted = Vector2D::zero();
    for index in 1..(vertices.len() - 1) {
        let first = vertices[index] - origin;
        let second = vertices[index + 1] - origin;
        let cross = first.cross(second);
        double_area += cross;
        weighted = weighted + (first + second) * cross;
    }
    if double_area == 0.0 || !double_area.is_finite() {
        return None;
    }
    let result = origin + weighted / (3.0 * double_area);
    result.is_finite().then_some(result)
}

/// Returns whether `point` lies inside or within `tolerance` of the boundary of the polygon
/// defined by `vertices`.
///
/// Returns `false` if fewer than three vertices are supplied, any coordinate is non-finite, or
/// `tolerance < 0.0`.
pub fn contains_point(vertices: &[Point2D], point: Point2D, tolerance: f64) -> bool {
    if vertices.len() < 3
        || !point.is_finite()
        || !tolerance.is_finite()
        || tolerance < 0.0
        || !vertices.iter().all(Point2D::is_finite)
    {
        return false;
    }
    let mut inside = false;
    for index in 0..vertices.len() {
        let first = vertices[index];
        let second = vertices[(index + 1) % vertices.len()];
        if Segment2D::new(first, second).contains_point(point, tolerance) {
            return true;
        }
        if (first.y > point.y) != (second.y > point.y) {
            let crossing_x =
                (second.x - first.x) * (point.y - first.y) / (second.y - first.y) + first.x;
            if point.x < crossing_x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Returns whether any two non-adjacent edges of the closed polygon defined by `vertices`
/// intersect within `tolerance`.
///
/// Returns `false` if fewer than four vertices are supplied, any coordinate is non-finite, or
/// `tolerance < 0.0`.
pub fn self_intersects(vertices: &[Point2D], tolerance: f64) -> bool {
    if vertices.len() < 4
        || !tolerance.is_finite()
        || tolerance < 0.0
        || !vertices.iter().all(Point2D::is_finite)
    {
        return false;
    }
    (0..vertices.len()).any(|first| {
        let first_next = (first + 1) % vertices.len();
        let first_edge = Segment2D::new(vertices[first], vertices[first_next]);
        ((first + 1)..vertices.len()).any(|second| {
            let second_next = (second + 1) % vertices.len();
            first != second_next
                && first_next != second
                && first_edge.intersects(
                    Segment2D::new(vertices[second], vertices[second_next]),
                    tolerance,
                )
        })
    })
}

/// Offsets the boundary of a simple polygon inward by `distance` using mitered edge intersections,
/// accepting either clockwise or counter-clockwise winding.
///
/// Returns `None` if fewer than three vertices are supplied, inputs are invalid (`distance <= 0.0`,
/// `max_miter < 1.0`, `tolerance < 0.0`, or non-finite), the polygon area is degenerate
/// (`|signed_area| <= tolerance`), any edge length is `<= tolerance`, any corner miter exceeds
/// `max_miter * distance`, or the offset polygon flips or collapses any edge, reverses winding,
/// self-intersects, or places any vertex or edge midpoint outside the original polygon.
pub fn offset_inward(
    vertices: &[Point2D],
    distance: f64,
    max_miter: f64,
    tolerance: f64,
) -> Option<Vec<Point2D>> {
    if vertices.len() < 3
        || !distance.is_finite()
        || distance <= 0.0
        || !max_miter.is_finite()
        || max_miter < 1.0
        || !tolerance.is_finite()
        || tolerance < 0.0
        || !vertices.iter().all(Point2D::is_finite)
    {
        return None;
    }
    let area = signed_area(vertices);
    if !area.is_finite() || area.abs() <= tolerance {
        return None;
    }
    let inward_normal = if area > 0.0 {
        Vector2D::left_normal
    } else {
        Vector2D::right_normal
    };

    let mut edge_directions = Vec::with_capacity(vertices.len());
    for index in 0..vertices.len() {
        let edge = vertices[(index + 1) % vertices.len()] - vertices[index];
        if edge.length() <= tolerance {
            return None;
        }
        edge_directions.push(edge.normalize()?);
    }

    let mut offset = Vec::with_capacity(vertices.len());
    for index in 0..vertices.len() {
        let current = vertices[index];
        let incoming = edge_directions[(index + vertices.len() - 1) % vertices.len()];
        let outgoing = edge_directions[index];
        let incoming_anchor = current + inward_normal(incoming) * distance;
        let outgoing_anchor = current + inward_normal(outgoing) * distance;
        let corner = line_intersection(
            incoming_anchor,
            incoming,
            outgoing_anchor,
            outgoing,
            tolerance,
        )?;
        if corner.distance(current) > max_miter * distance {
            return None;
        }
        offset.push(corner);
    }

    let offset_area = signed_area(&offset);
    if !offset_area.is_finite()
        || offset_area * area.signum() <= tolerance
        || self_intersects(&offset, tolerance)
    {
        return None;
    }
    for index in 0..offset.len() {
        let next = (index + 1) % offset.len();
        if (offset[next] - offset[index]).dot(edge_directions[index]) <= tolerance {
            return None;
        }
        let midpoint = offset[index].midpoint(offset[next]);
        if !contains_point(vertices, offset[index], tolerance)
            || !contains_point(vertices, midpoint, tolerance)
        {
            return None;
        }
    }
    Some(offset)
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::empty(vec![], 0.0)]
    #[case::two_points(vec![Point2D::zero(), Point2D::new(1.0, 0.0)], 0.0)]
    #[case::ccw_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ],
        4.0
    )]
    #[case::cw_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(0.0, 2.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(2.0, 0.0),
        ],
        -4.0
    )]
    #[case::shifted_triangle(
        vec![
            Point2D::new(1e7, 1e7),
            Point2D::new(1e7 + 4.0, 1e7),
            Point2D::new(1e7, 1e7 + 3.0),
        ],
        6.0
    )]
    fn test_signed_area(#[case] vertices: Vec<Point2D>, #[case] expected: f64) {
        assert!((signed_area(&vertices) - expected).abs() < 1e-12);
    }

    #[rstest]
    #[case::triangle(
        vec![Point2D::new(0.0, 0.0), Point2D::new(3.0, 0.0), Point2D::new(0.0, 3.0)],
        Some(Point2D::new(1.0, 1.0))
    )]
    #[case::subdivided_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(0.5, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ],
        Some(Point2D::new(1.0, 1.0))
    )]
    #[case::degenerate_collinear(
        vec![Point2D::new(0.0, 0.0), Point2D::new(1.0, 0.0), Point2D::new(2.0, 0.0)],
        None
    )]
    #[case::too_few(vec![Point2D::zero(), Point2D::new(1.0, 0.0)], None)]
    #[case::nan_vertex(
        vec![Point2D::zero(), Point2D::new(1.0, 0.0), Point2D::new(f64::NAN, 1.0)],
        None
    )]
    fn test_centroid(#[case] vertices: Vec<Point2D>, #[case] expected: Option<Point2D>) {
        match (centroid(&vertices), expected) {
            (Some(actual), Some(expected)) => {
                assert!((actual.x - expected.x).abs() < 1e-12);
                assert!((actual.y - expected.y).abs() < 1e-12);
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }

    #[rstest]
    #[case::interior(Point2D::new(1.0, 1.0), true)]
    #[case::on_edge(Point2D::new(1.0, 0.0), true)]
    #[case::on_vertex(Point2D::new(0.0, 0.0), true)]
    #[case::outside(Point2D::new(3.0, 1.0), false)]
    #[case::nan_point(Point2D::new(f64::NAN, 1.0), false)]
    fn test_contains_point(#[case] point: Point2D, #[case] expected: bool) {
        let square = [
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ];
        assert_eq!(contains_point(&square, point, 1e-9), expected);
    }

    #[rstest]
    #[case::simple_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ],
        false
    )]
    #[case::bowtie(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
            Point2D::new(2.0, 0.0),
        ],
        true
    )]
    #[case::triangle(
        vec![Point2D::new(0.0, 0.0), Point2D::new(1.0, 0.0), Point2D::new(0.0, 1.0)],
        false
    )]
    fn test_self_intersects(#[case] vertices: Vec<Point2D>, #[case] expected: bool) {
        assert_eq!(self_intersects(&vertices, 1e-9), expected);
    }

    #[rstest]
    #[case::ccw_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ],
        0.25,
        Some(vec![
            Point2D::new(0.25, 0.25),
            Point2D::new(1.75, 0.25),
            Point2D::new(1.75, 1.75),
            Point2D::new(0.25, 1.75),
        ])
    )]
    #[case::cw_square(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(0.0, 2.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(2.0, 0.0),
        ],
        0.25,
        Some(vec![
            Point2D::new(0.25, 0.25),
            Point2D::new(0.25, 1.75),
            Point2D::new(1.75, 1.75),
            Point2D::new(1.75, 0.25),
        ])
    )]
    #[case::collapsed(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(1.0, 0.0),
            Point2D::new(1.0, 1.0),
            Point2D::new(0.0, 1.0),
        ],
        0.6,
        None
    )]
    #[case::non_positive_distance(
        vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(2.0, 0.0),
            Point2D::new(2.0, 2.0),
            Point2D::new(0.0, 2.0),
        ],
        0.0,
        None
    )]
    fn test_offset_inward(
        #[case] vertices: Vec<Point2D>,
        #[case] distance: f64,
        #[case] expected: Option<Vec<Point2D>>,
    ) {
        match (offset_inward(&vertices, distance, 4.0, 1e-9), expected) {
            (Some(actual), Some(expected)) => {
                assert_eq!(actual.len(), expected.len());
                for (actual, expected) in actual.iter().zip(&expected) {
                    assert!((actual.x - expected.x).abs() < 1e-12);
                    assert!((actual.y - expected.y).abs() < 1e-12);
                }
            }
            (actual, expected) => assert_eq!(actual, expected),
        }
    }
}
