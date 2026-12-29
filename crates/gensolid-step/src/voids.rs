//! Conservative certification of BREP_WITH_VOIDS shell relationships.
//!
//! The immutable body checker checks manifold uses and geometric carriers. It does
//! not establish shell containment, so unsupported relationships are refused here.
//! The document reader also handles spheres and full right cylinders as inner
//! or outer shells, and the visibility kernel of a star-shaped polyhedron.

mod cylinder;
#[cfg(test)]
mod extended_tests;

use std::collections::{HashMap, HashSet};

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{Curve, Surface};
use gensolid_math::{Interval, Point2, Point3, Sign, Vec3, orient2d, orient3d};
use gensolid_topo::{BodyId, EdgeId, FaceId, Model, Sense, ShellId};

struct Halfspace {
    origin: Point3,
    normal: Vec3,
}

enum Shape {
    Polygonal,
    Sphere(gensolid_geom::Sphere),
    Cylinder(gensolid_geom::Cylinder),
}

/// A convex polygonal cavity is the convex hull of its vertices, a cylinder
/// of its end disks. Keep the supporting geometry analytic.
struct Boundary {
    shape: Shape,
    planes: Vec<Halfspace>,
    centers: Vec<Point3>,
}

impl Boundary {
    fn radius(&self) -> Interval {
        Interval::point(match &self.shape {
            Shape::Polygonal => 0.0,
            Shape::Sphere(sphere) => sphere.radius(),
            Shape::Cylinder(cylinder) => cylinder.radius(),
        })
    }

    /// Is a plane at signed distance `gap` from a support centre separated
    /// from the entire supporting point, ball or disk? For a disk the support
    /// along n is r |axis x n|. Compare squared magnitudes after checking sign.
    fn clears(&self, gap: Interval, normal: Vec3) -> bool {
        if gap.sign() != Some(Sign::Positive) {
            return false;
        }
        let extent = match &self.shape {
            Shape::Polygonal => return true,
            Shape::Sphere(_) => self.radius().sqr(),
            Shape::Cylinder(c) => {
                self.radius().sqr() * norm_squared(cross(vector(c.frame().z()), vector(normal)))
            }
        };
        (gap.sqr() - extent).sign() == Some(Sign::Positive)
    }
}

fn vector(v: Vec3) -> [Interval; 3] {
    [v.x, v.y, v.z].map(Interval::point)
}

fn norm_squared([x, y, z]: [Interval; 3]) -> Interval {
    x.sqr() + y.sqr() + z.sqr()
}

fn coordinate(value: f64, reference: f64) -> Interval {
    Interval::point(value) - Interval::point(reference)
}

fn point_vector(point: Point3, reference: Point3) -> [Interval; 3] {
    [
        coordinate(point.x, reference.x),
        coordinate(point.y, reference.y),
        coordinate(point.z, reference.z),
    ]
}

fn dot(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [Interval; 3], b: [Interval; 3]) -> [Interval; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Halfspace {
    fn side(&self, point: Point3) -> Interval {
        dot(
            point_vector(point, self.origin),
            [
                Interval::point(self.normal.x),
                Interval::point(self.normal.y),
                Interval::point(self.normal.z),
            ],
        )
    }
}

/// Called only after the immutable checker established all carrier/manifold checks.
pub(crate) fn validate(model: &Model, body: BodyId) -> Result<()> {
    validate_shells(model, body, false)
}

/// As with `validate`, the caller must first run the complete body checker.
pub(crate) fn validate_extended(model: &Model, body: BodyId) -> Result<()> {
    validate_shells(model, body, true)
}

fn validate_shells(model: &Model, body: BodyId, extended: bool) -> Result<()> {
    let regions = &model.body(body)?.regions;
    if regions.len() <= 2 {
        return Ok(());
    }
    let mut boundaries = None;
    for id in regions {
        let region = model.region(*id)?;
        if region.solid {
            if boundaries.is_some() {
                return Err(Error::unimplemented(
                    "STEP void certification needs one connected material region",
                ));
            }
            boundaries = Some(region.shells.as_slice());
        }
    }
    let boundaries = boundaries
        .ok_or_else(|| Error::invalid_argument("STEP void body has no material region"))?;
    // A repaired vertex or an explicit STEP uncertainty can widen either
    // boundary. Leave room for the two largest possible local envelopes.
    let mut local = model.precision().default_local();
    if extended {
        for vertex in model.body_vertices(body)? {
            if let Some(t) = model.vertex(vertex)?.tolerance {
                local = local.max(t.value());
            }
        }
        for edge in model.body_edges(body)? {
            if let Some(t) = model.edge(edge)?.tolerance {
                local = local.max(t.value());
            }
        }
    }
    let clearance = Interval::point(model.precision().linear().max(2.0 * local));
    let outer_shell = boundaries
        .first()
        .ok_or_else(|| Error::internal("void body has no outer shell"))?;
    let outer = match boundary(model, *outer_shell, false, extended) {
        Ok(outer) => Some(outer),
        Err(error)
            if extended
                && error.code() == gensolid_core::ErrorCode::Unimplemented
                && model.shell(*outer_shell)?.faces.len() >= 4 =>
        {
            None
        }
        Err(error) => return Err(error),
    };
    let cavities = boundaries
        .iter()
        .skip(1)
        .map(|shell| boundary(model, *shell, true, extended))
        .collect::<Result<Vec<_>>>()?;
    if let Some(outer) = outer {
        inside_planes(&outer.planes, &cavities, clearance, true)?;
        for cavity in &cavities {
            inside_radius(&outer, cavity, clearance)?;
        }
    } else {
        polyhedron(model, *outer_shell, false, Some((&cavities, clearance)))?;
    }
    for (index, a) in cavities.iter().enumerate() {
        for b in &cavities[index + 1..] {
            if separated(a, b, clearance) || separated(b, a, clearance) {
                continue;
            }
            return Err(Error::unimplemented(
                "STEP cavities have no certified separating surface",
            ));
        }
    }
    Ok(())
}

fn boundary(model: &Model, shell: ShellId, cavity: bool, extended: bool) -> Result<Boundary> {
    if extended {
        let faces = &model.shell(shell)?.faces;
        if let [id] = faces.as_slice() {
            let face = model.face(*id)?;
            let surface = face
                .surface
                .ok_or_else(|| Error::invalid_argument("STEP void face has no surface"))?;
            if let Surface::Sphere(s) = model.geom().surface(surface)? {
                if face.back != Some(shell) || !face.loops.is_empty() {
                    return Err(Error::unimplemented(
                        "STEP spherical shell must be a single complete sphere",
                    ));
                }
                if (face.sense == Sense::Negative) != cavity {
                    return Err(Error::invalid_argument(
                        "STEP spherical shell has reversed orientation",
                    ));
                }
                return Ok(Boundary {
                    shape: Shape::Sphere(*s),
                    planes: Vec::new(),
                    centers: vec![s.frame().origin()],
                });
            }
        }
        if faces.len() == 3 {
            return cylinder::boundary(model, shell, cavity);
        }
    }
    polyhedron(model, shell, cavity, None)
}

/// The maximum distance to a sphere centre over a disk at displacement d
/// has square |d|² + r² + 2 r |d x axis|. For a cylindrical outer shell
/// bound each end disk by its enclosing ball (conservative for skew axes).
fn inside_radius(outer: &Boundary, cavity: &Boundary, clearance: Interval) -> Result<()> {
    let radius = outer.radius();
    let available = radius - clearance;
    for &p in &cavity.centers {
        let (distance, projection) = match &outer.shape {
            Shape::Polygonal => return Ok(()),
            Shape::Sphere(ball) => {
                let offset = point_vector(p, ball.frame().origin());
                let d2 = norm_squared(offset);
                let projected = match &cavity.shape {
                    Shape::Cylinder(c) => norm_squared(cross(offset, vector(c.frame().z()))),
                    _ => d2,
                };
                (d2, projected)
            }
            Shape::Cylinder(c) => {
                let d2 = cylinder::radial_squared(c, p);
                (d2, d2)
            }
        };
        if (distance - (radius + clearance).sqr()).sign() == Some(Sign::Positive) {
            return Err(Error::invalid_argument(
                "STEP cavity extends outside its curved outer shell",
            ));
        }
        let remainder = available.sqr() - distance - cavity.radius().sqr();
        if available.sign() != Some(Sign::Positive)
            || remainder.sign() != Some(Sign::Positive)
            || (remainder.sqr() - Interval::point(4.0) * cavity.radius().sqr() * projection).sign()
                != Some(Sign::Positive)
        {
            return Err(Error::unimplemented(
                "STEP cavity lacks certified radial clearance",
            ));
        }
    }
    Ok(())
}

fn inside_planes(
    planes: &[Halfspace],
    cavities: &[Boundary],
    clearance: Interval,
    convex: bool,
) -> Result<()> {
    for cavity in cavities {
        for point in &cavity.centers {
            for plane in planes {
                let side = plane.side(*point);
                // A full linear-precision margin keeps a closed cavity distinct
                // from the outer boundary, including uncertain rounded placements.
                if cavity.clears(-side - clearance, plane.normal) {
                    continue;
                }
                if convex && (side - clearance).sign() == Some(Sign::Positive) {
                    return Err(Error::invalid_argument(
                        "STEP cavity lies outside its convex outer shell",
                    ));
                }
                return Err(Error::unimplemented(
                    "STEP cavity containment cannot be certified at session precision",
                ));
            }
        }
    }
    Ok(())
}

fn separated(a: &Boundary, b: &Boundary, clearance: Interval) -> bool {
    if let (Shape::Sphere(first), Shape::Sphere(second)) = (&a.shape, &b.shape) {
        let distance = norm_squared(point_vector(
            first.frame().origin(),
            second.frame().origin(),
        ));
        return (distance - (a.radius() + b.radius() + clearance).sqr()).sign()
            == Some(Sign::Positive);
    }
    a.planes.iter().any(|plane| {
        b.centers
            .iter()
            .all(|point| b.clears(plane.side(*point) - clearance, plane.normal))
    })
}

/// Faceted STEP solids use the same orientation, connectivity and convexity
/// certificate as the planar shells of a BREP_WITH_VOIDS.
pub(super) fn certify_faceted(model: &Model, shell: ShellId) -> Result<()> {
    polyhedron(model, shell, false, None).map(drop)
}

fn polyhedron(
    model: &Model,
    shell: ShellId,
    cavity: bool,
    kernel: Option<(&[Boundary], Interval)>,
) -> Result<Boundary> {
    let face_ids = &model.shell(shell)?.faces;
    let mut vertices = Vec::new();
    let mut planes = Vec::new();
    let mut polygons = Vec::new();
    let mut uses: HashMap<EdgeId, Vec<(FaceId, Sense)>> = HashMap::new();
    for face_id in face_ids {
        let face = model.face(*face_id)?;
        if face.back != Some(shell) || face.loops.len() != 1 {
            return Err(Error::unimplemented(
                "STEP void certification needs one polygon per face bounding the material shell",
            ));
        }
        let surface = face
            .surface
            .ok_or_else(|| Error::invalid_argument("STEP void face has no surface"))?;
        let Surface::Plane(plane) = model.geom().surface(surface)? else {
            return Err(Error::unimplemented(
                "STEP void containment for curved faces is not implemented",
            ));
        };
        let loop_id = face
            .loops
            .first()
            .ok_or_else(|| Error::invalid_argument("STEP void face has no loop"))?;
        let mut polygon = Vec::new();
        for fin in &model.loop_(*loop_id)?.fins {
            let fin_value = model.fin(*fin)?;
            uses.entry(fin_value.edge)
                .or_default()
                .push((*face_id, fin_value.sense));
            let edge = model.edge(fin_value.edge)?;
            let curve = edge
                .curve
                .ok_or_else(|| Error::invalid_argument("STEP void edge has no curve"))?;
            if !matches!(model.geom().curve(curve)?, Curve::Line(_)) {
                return Err(Error::unimplemented(
                    "STEP void certification needs straight polygon edges",
                ));
            }
            let (start, _) = model.fin_vertices(*fin)?;
            let start = start.ok_or_else(|| {
                Error::unimplemented("STEP void certification needs polygon vertices")
            })?;
            polygon.push(model.vertex(start)?.point);
        }
        if polygon.len() < 3 {
            return Err(Error::invalid_argument(
                "STEP void polygon has fewer than three vertices",
            ));
        }
        let projected: Vec<_> = polygon
            .iter()
            .map(|point| {
                let local = plane.frame().to_local(*point);
                Point2::new(local.x, local.y)
            })
            .collect();
        let expected = if face.sense == Sense::Positive {
            Sign::Positive
        } else {
            Sign::Negative
        };
        certify_loop(&projected, expected, kernel.is_some())?;
        let face_normal = if face.sense == Sense::Positive {
            plane.frame().z()
        } else {
            -plane.frame().z()
        };
        let halfspace = Halfspace {
            origin: plane.frame().origin(),
            normal: if cavity { -face_normal } else { face_normal },
        };
        let tolerance = Interval::point(model.precision().linear());
        for &vertex in &polygon {
            if (halfspace.side(vertex).sqr() - tolerance.sqr()).sign() != Some(Sign::Negative) {
                return Err(Error::unimplemented(
                    "STEP polygon planarity cannot be certified at session precision",
                ));
            }
        }
        planes.push(halfspace);
        vertices.extend(polygon.iter().copied());
        polygons.push(polygon);
    }
    let mut adjacency: HashMap<FaceId, Vec<FaceId>> = HashMap::new();
    for edge_uses in uses.values() {
        let [(a, sense_a), (b, sense_b)] = edge_uses.as_slice() else {
            return Err(Error::invalid_argument(
                "STEP void boundary shell is not a closed manifold",
            ));
        };
        if a == b || sense_a == sense_b {
            return Err(Error::invalid_argument(
                "STEP void boundary has inconsistent manifold edge uses",
            ));
        }
        adjacency.entry(*a).or_default().push(*b);
        adjacency.entry(*b).or_default().push(*a);
    }
    let first_face = face_ids
        .first()
        .ok_or_else(|| Error::invalid_argument("STEP void shell is empty"))?;
    let mut seen = HashSet::new();
    let mut pending = vec![*first_face];
    while let Some(face) = pending.pop() {
        if seen.insert(face)
            && let Some(neighbors) = adjacency.get(&face)
        {
            pending.extend(neighbors);
        }
    }
    if seen.len() != face_ids.len() {
        return Err(Error::invalid_argument(
            "STEP closed shell has disconnected face components",
        ));
    }
    let precision = model.precision();
    if let Some((cavities, clearance)) = kernel {
        inside_planes(&planes, cavities, clearance, false)?;
        let witness = cavities
            .first()
            .and_then(|c| c.centers.first())
            .ok_or_else(|| Error::invalid_argument("STEP void has no interior witness"))?;
        certify_single_crossing(&polygons, *witness)?;
    } else {
        certify_convexity(&planes, &vertices, precision)?;
    }
    certify_orientation(&polygons, &vertices, cavity)?;
    Ok(Boundary {
        shape: Shape::Polygonal,
        planes,
        centers: vertices,
    })
}

fn certify_loop(points: &[Point2], expected: Sign, star: bool) -> Result<()> {
    if star {
        // A strict fan of directions making one turn proves a simple star-shaped
        // loop. This also handles a split straight side after a frame change,
        // without pretending that independently rounded points are collinear.
        let n = points.len() as f64;
        let center = Point2::new(
            points.iter().map(|p| p.x).sum::<f64>() / n,
            points.iter().map(|p| p.y).sum::<f64>() / n,
        );
        let above = |p| {
            orient2d(Point2::new(0.0, center.y), Point2::new(1.0, center.y), p)
                == Some(Sign::Positive)
        };
        let mut turns = 0;
        for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
            if orient2d(a, b, center) != Some(expected) {
                return Err(Error::unimplemented(
                    "STEP shell face has no certified visibility centre",
                ));
            }
            if !above(a) && above(b) {
                turns += 1;
            }
        }
        return if turns == 1 {
            Ok(())
        } else {
            Err(Error::invalid_argument("STEP polygon winds more than once"))
        };
    }
    let mut noncollinear = false;
    for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
        for &point in points {
            match orient2d(a, b, point) {
                Some(Sign::Zero) => (),
                Some(sign) if sign == expected => noncollinear = true,
                Some(_) => {
                    return Err(Error::unimplemented(
                        "STEP certification needs convex face loops with consistent normal orientation",
                    ));
                }
                None => return Err(Error::degenerate("non-finite STEP polygon projection")),
            }
        }
    }
    if !noncollinear {
        return Err(Error::degenerate("STEP polygon is collinear"));
    }
    Ok(())
}

/// The cavity vertices lie strictly behind every oriented face. From any such
/// vertex all crossings of the closed shell are exits. Verify winding number
/// one along the ray to the first face's centroid. Membership is then constant
/// throughout the intersection of the open halfspaces, including the entire
/// convex hull of every cavity. Simple star loops and paired fins are checked above.
fn certify_single_crossing(polygons: &[Vec<Point3>], witness: Point3) -> Result<()> {
    let target = polygons
        .first()
        .ok_or_else(|| Error::invalid_argument("STEP shell is empty"))?;
    // The unscaled sum avoids division by the vertex count.
    let mut ray = [Interval::point(0.0); 3];
    for point in target {
        let direction = point_vector(*point, witness);
        for (r, d) in ray.iter_mut().zip(direction) {
            *r = *r + d;
        }
    }
    for (index, polygon) in polygons.iter().enumerate() {
        let side = |a, b| {
            dot(
                cross(point_vector(a, witness), point_vector(b, witness)),
                ray,
            )
            .sign()
        };
        let certified = if index == 0 {
            polygon
                .iter()
                .zip(polygon.iter().cycle().skip(1))
                .all(|(&a, &b)| side(a, b) == Some(Sign::Positive))
        } else {
            // Only accept a separating plane through the witness if every
            // vertex is on the other side. Try edges and chords over a split
            // side. An unsatisfied test leaves the result unsupported.
            [1, 2].into_iter().any(|step| {
                polygon
                    .iter()
                    .zip(polygon.iter().cycle().skip(step))
                    .any(|(&a, &b)| {
                        side(a, b) == Some(Sign::Negative)
                            && polygon.iter().all(|&p| {
                                matches!(
                                    orient3d(a, b, p, witness),
                                    Some(Sign::Positive | Sign::Zero)
                                )
                            })
                    })
            })
        };
        if !certified {
            return Err(Error::unimplemented(
                "STEP void shell winding cannot be certified",
            ));
        }
    }
    Ok(())
}

fn certify_convexity(
    planes: &[Halfspace],
    vertices: &[Point3],
    precision: &Precision,
) -> Result<()> {
    let tolerance = precision.linear();
    let uncertainty = Interval::new(-tolerance, tolerance)
        .ok_or_else(|| Error::internal("invalid session precision interval"))?;
    for plane in planes {
        for point in vertices {
            let distance = plane.side(*point);
            // Input vertices and elementary placements are only required to agree
            // at session precision. Include that uncertainty before certifying a side.
            match (distance + uncertainty).sign() {
                Some(Sign::Negative | Sign::Zero) => (),
                Some(Sign::Positive) => {
                    return Err(Error::unimplemented(
                        "STEP void certification needs a convex, consistently oriented shell",
                    ));
                }
                None => {
                    // Explicit tolerance fallback for an interval straddling zero:
                    // tolerate a coincident boundary only within the session envelope.
                    if distance.hi() > tolerance {
                        return Err(Error::unimplemented(
                            "STEP shell convexity is unresolved at session precision",
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

fn certify_orientation(polygons: &[Vec<Point3>], vertices: &[Point3], cavity: bool) -> Result<()> {
    let reference = vertices
        .first()
        .copied()
        .ok_or_else(|| Error::invalid_argument("STEP void shell has no vertices"))?;
    let mut signed_six_volume = Interval::point(0.0);
    for polygon in polygons {
        let origin = polygon
            .first()
            .copied()
            .ok_or_else(|| Error::internal("empty certified polygon"))?;
        for pair in polygon[1..].windows(2) {
            signed_six_volume = signed_six_volume
                + dot(
                    point_vector(origin, reference),
                    cross(point_vector(pair[0], origin), point_vector(pair[1], origin)),
                );
        }
    }
    let expected = if cavity {
        Sign::Negative
    } else {
        Sign::Positive
    };
    match signed_six_volume.sign() {
        Some(sign) if sign == expected => (),
        Some(_) => {
            return Err(Error::invalid_argument(
                "STEP shell volume orientation does not bound a finite solid or cavity",
            ));
        }
        None => {
            return Err(Error::unimplemented(
                "STEP shell volume sign cannot be certified",
            ));
        }
    }
    Ok(())
}
