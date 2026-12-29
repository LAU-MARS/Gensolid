//! Prototype references, placements and assembly extents.

use super::Mesh;
use gensolid_core::{Error, ErrorCode, Result};
use gensolid_math::{Aabb, Frame, Vec3};

/// Geometry shared by every placement of the same source item.
#[derive(Debug)]
pub struct Prototype {
    /// Source item ID, local to the loaded document.
    pub item: u32,
    /// Optional normalized RGB supplied for the whole source item.
    pub color: Option<[f64; 3]>,
    /// Display geometry before applying any occurrence transform.
    pub mesh: Mesh,
}

/// One placed use of a prototype. The scene index identifies the occurrence.
#[derive(Debug)]
pub struct Occurrence {
    /// Index in [`Scene::prototypes`].
    pub prototype: usize,
    /// Cumulative rigid transform from prototype coordinates to world coordinates.
    pub transform: Frame,
    /// Human-readable label. Repeated placements may have the same name.
    pub name: String,
    /// Source representation at the top of this assembly branch.
    pub root: u32,
    /// Ordered source usage IDs from the root to the placed geometry.
    pub path: Vec<u32>,
}

impl Occurrence {
    /// Transform all eight local box corners, including for rotated placements.
    /// This bounds the displayed mesh without expanding its vertices per use.
    pub fn world_bounds(&self, mesh: &Mesh) -> Result<Aabb> {
        let lo = mesh.bounds.min();
        let hi = mesh.bounds.max();
        let mut bounds = None::<Aabb>;
        for x in [lo.x, hi.x] {
            for y in [lo.y, hi.y] {
                for z in [lo.z, hi.z] {
                    let point = self.transform.to_world(Vec3::new(x, y, z));
                    if !point.is_finite() {
                        return Err(Error::new(ErrorCode::OutOfRange, "non-finite placement"));
                    }
                    bounds = match bounds {
                        Some(b) => Some(b.including(point)),
                        None => Aabb::from_points([point]),
                    };
                }
            }
        }
        bounds.ok_or_else(|| Error::internal("empty placement bounds"))
    }
}

/// A fully assembled display scene with one mesh per distinct item.
#[derive(Debug)]
pub struct Scene {
    /// Shared geometry in stable source order.
    pub prototypes: Vec<Prototype>,
    /// Placed items in assembly traversal order.
    pub occurrences: Vec<Occurrence>,
    /// Union of the transformed display boxes in world coordinates.
    pub bounds: Aabb,
}

impl Scene {
    /// Check references and compute world bounds in linear time in the number of uses.
    pub fn new(prototypes: Vec<Prototype>, occurrences: Vec<Occurrence>) -> Result<Self> {
        if u32::try_from(occurrences.len()).is_err() {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "scene exceeds 32-bit instance limit",
            ));
        }
        let mut bounds = None::<Aabb>;
        for occurrence in &occurrences {
            let prototype = prototypes
                .get(occurrence.prototype)
                .ok_or_else(|| Error::not_found("missing scene prototype"))?;
            let placed = occurrence.world_bounds(&prototype.mesh)?;
            bounds = Some(bounds.map_or(placed, |b| b.union(placed)));
        }
        let bounds = bounds.ok_or_else(|| Error::degenerate("assembly has no placed items"))?;
        if !bounds.diagonal().length().is_finite() {
            return Err(Error::new(ErrorCode::OutOfRange, "assembly span overflow"));
        }
        Ok(Self {
            prototypes,
            occurrences,
            bounds,
        })
    }
}
