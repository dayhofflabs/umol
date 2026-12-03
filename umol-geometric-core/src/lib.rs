//! Geometric primitives for umol.

pub(crate) mod bounds;
pub(crate) mod orientation;
pub(crate) mod plane;
pub(crate) mod point;
pub mod polygon;
pub(crate) mod segment;
pub(crate) mod vector;

pub use bounds::Bounds2D;
pub use orientation::{orientation_2d, same_side_of_axis, signed_volume, AXIS_SIDE_TOLERANCE};
pub use plane::{
    complementary_direction, complementary_direction_2d, largest_angular_gap, AngularGap,
};
pub use point::{Point2D, Point3D};
pub use segment::{line_intersection, Segment2D};
pub use vector::{Vector2D, Vector3D};
