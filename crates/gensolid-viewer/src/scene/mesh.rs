//! Shared local geometry for shaded faces and the original CAD edges.

use gensolid_core::{Error, ErrorCode, Result};
use gensolid_math::{Aabb, Point3};

/// One display mesh in the prototype's coordinate system.
#[derive(Debug)]
pub struct Mesh {
    /// Local positions shared by triangles and boundary segments.
    pub positions: Vec<Point3>,
    /// Triples of indices into `positions`.
    pub triangles: Vec<[u32; 3]>,
    /// Segments sampled from model edges, excluding triangulation diagonals.
    pub edges: Vec<[u32; 2]>,
    /// Axis-aligned bounds of the local display positions.
    pub bounds: Aabb,
}

impl Mesh {
    /// Build a mesh with checked index ranges and finite bounds.
    /// Closed surfaces such as spheres can have no topological edges.
    pub fn new(
        positions: Vec<Point3>,
        triangles: Vec<[u32; 3]>,
        edges: Vec<[u32; 2]>,
    ) -> Result<Self> {
        if triangles.is_empty() && edges.is_empty() {
            return Err(Error::degenerate("display mesh has no primitives"));
        }
        if u32::try_from(positions.len()).is_err()
            || triangles.len() > u32::MAX as usize / 3
            || edges.len() > u32::MAX as usize / 2
        {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "display mesh exceeds 32-bit draw limits",
            ));
        }
        if !positions.iter().all(|p| p.is_finite()) {
            return Err(Error::invalid_argument("non-finite display position"));
        }
        let bounds = Aabb::from_points(positions.iter().copied())
            .ok_or_else(|| Error::degenerate("display mesh has no positions"))?;
        if triangles
            .iter()
            .flatten()
            .chain(edges.iter().flatten())
            .any(|&i| i as usize >= positions.len())
        {
            return Err(Error::new(
                ErrorCode::OutOfRange,
                "display index outside the position buffer",
            ));
        }
        Ok(Self {
            positions,
            triangles,
            edges,
            bounds,
        })
    }
}
