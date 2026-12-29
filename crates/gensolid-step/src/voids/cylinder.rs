//! Check a full right cylinder bounded by two single-circle disks. A circle
//! must be shared by the disk and lateral face, with the seam traversed twice.
//! For a cavity, flip the material normals to get outward disk normals.

use super::{Boundary, Halfspace, Shape, cross, dot, norm_squared, point_vector, vector};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{Circle, Curve, Cylinder, Surface};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use gensolid_topo::{EdgeId, Fin, Model, Sense, ShellId};

pub(super) fn radial_squared(cylinder: &Cylinder, point: Point3) -> Interval {
    let axis = vector(cylinder.frame().z());
    norm_squared(cross(point_vector(point, cylinder.frame().origin()), axis))
}

fn require(condition: bool) -> Result<()> {
    if !condition {
        return Err(Error::unimplemented(
            "STEP void certification needs a full cylindrical side, axial seam and two oriented circular caps",
        ));
    }
    Ok(())
}

fn aligned(a: Vec3, b: Vec3, precision: &Precision) -> bool {
    let tilt = norm_squared(cross(vector(a), vector(b)));
    (tilt - Interval::point(precision.angular()).sqr()).sign() == Some(Sign::Negative)
}

struct Cap {
    plane: Halfspace,
    edge: EdgeId,
    circle: Circle,
}

impl Cap {
    fn check(&self, cylinder: &Cylinder, opposite: &Cap, precision: &Precision) -> Result<()> {
        let axis = cylinder.frame().z();
        let normal = self.plane.normal;
        let center = self.circle.frame().origin();
        let ring_axis = self.circle.frame().z();
        let radius = Interval::point(self.circle.radius());
        let tolerance = Interval::point(precision.linear());
        require(aligned(normal, axis, precision) && aligned(ring_axis, axis, precision))?;
        // Bound the effects of centre, radius and angular displacement around
        // the entire circle. Checking the seam point alone cannot prove this.
        let ring_tilt = norm_squared(cross(vector(ring_axis), vector(axis)));
        let plane_tilt = norm_squared(cross(vector(ring_axis), vector(normal)));
        let radius_error = radius - Interval::point(cylinder.radius());
        let radial_error =
            radial_squared(cylinder, center) + radius_error.sqr() + radius.sqr() * ring_tilt;
        let plane_error = self.plane.side(center).sqr() + radius.sqr() * plane_tilt;
        // Cauchy-Schwarz: (a+b+c)^2 <= 3(a^2+b^2+c^2).
        require(
            (Interval::point(3.0) * radial_error - tolerance.sqr()).sign() == Some(Sign::Negative),
        )?;
        require(
            (Interval::point(2.0) * plane_error - tolerance.sqr()).sign() == Some(Sign::Negative),
        )?;
        let other = opposite.circle.frame().origin();
        require((self.plane.side(other) + tolerance).sign() == Some(Sign::Negative))
    }
}

fn cap(model: &Model, fin: &Fin, plane: Halfspace, cavity: bool) -> Result<Cap> {
    let edge = model.edge(fin.edge)?;
    require(edge.start.is_some() && edge.start == edge.end)?;
    let curve = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("STEP disk has no curve"))?;
    let Curve::Circle(circle) = model.geom().curve(curve)? else {
        return Err(Error::unimplemented(
            "STEP cylindrical cap needs a single circle",
        ));
    };
    let expected = if (fin.sense == Sense::Positive) != cavity {
        Sign::Positive
    } else {
        Sign::Negative
    };
    require(dot(vector(circle.frame().z()), vector(plane.normal)).sign() == Some(expected))?;
    Ok(Cap {
        plane,
        edge: fin.edge,
        circle: *circle,
    })
}

pub(super) fn boundary(model: &Model, shell: ShellId, cavity: bool) -> Result<Boundary> {
    let precision = model.precision();
    let mut side = None;
    let mut disks = Vec::new();
    for id in &model.shell(shell)?.faces {
        let face = model.face(*id)?;
        require(face.back == Some(shell))?;
        let [boundary] = face.loops.as_slice() else {
            return Err(Error::unimplemented("STEP cylindrical face needs one loop"));
        };
        let fins = &model.loop_(*boundary)?.fins;
        let surface = face
            .surface
            .ok_or_else(|| Error::invalid_argument("STEP face has no surface"))?;
        match (model.geom().surface(surface)?, fins.as_slice()) {
            (Surface::Cylinder(cylinder), [_, _, _, _])
                if (face.sense == Sense::Positive) != cavity =>
            {
                side = Some((cylinder, fins));
            }
            (Surface::Plane(plane), [fin]) => {
                let normal = plane.frame().z();
                let disk = Halfspace {
                    origin: plane.frame().origin(),
                    normal: if (face.sense == Sense::Positive) != cavity {
                        normal
                    } else {
                        -normal
                    },
                };
                disks.push(cap(model, model.fin(*fin)?, disk, cavity)?);
            }
            _ => {
                return Err(Error::unimplemented(
                    "STEP cylindrical shell has unsupported trims",
                ));
            }
        }
    }
    let (Some((cylinder, fins)), [a, b]) = (side, disks.as_slice()) else {
        return Err(Error::unimplemented(
            "STEP void shell is not a capped cylinder",
        ));
    };
    a.check(cylinder, b, precision)?;
    b.check(cylinder, a, precision)?;
    require(a.edge != b.edge)?;
    let mut seam = Vec::new();
    let mut rings = Vec::new();
    for id in fins {
        let fin = model.fin(*id)?;
        if fin.edge == a.edge || fin.edge == b.edge {
            rings.push(fin.edge);
        } else {
            seam.push(fin.edge);
        }
    }
    // The body checker established exactly two opposite fin senses per edge
    // and closed vertex chains. The seam must connect the two ring vertices.
    let [first, second] = seam.as_slice() else {
        return Err(Error::unimplemented("STEP cylinder lacks two seam uses"));
    };
    require(first == second && rings.contains(&a.edge) && rings.contains(&b.edge))?;
    let edge = model.edge(*first)?;
    let ends = [model.edge(a.edge)?.start, model.edge(b.edge)?.start];
    require(edge.start != edge.end && ends.contains(&edge.start) && ends.contains(&edge.end))?;
    let curve = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("STEP seam has no curve"))?;
    let Curve::Line(line) = model.geom().curve(curve)? else {
        return Err(Error::unimplemented("STEP cylinder seam must be a line"));
    };
    require(aligned(line.direction(), cylinder.frame().z(), precision))?;

    Ok(Boundary {
        shape: Shape::Cylinder(*cylinder),
        centers: disks
            .iter()
            .map(|disk| disk.circle.frame().origin())
            .collect(),
        planes: disks.into_iter().map(|disk| disk.plane).collect(),
    })
}
