//! A cliff has a sharp guide and a conventional tangent support. XT
//! names the guide by a zero-radius blend of the incident faces. It has
//! no independent patch and must never be accepted as one.
use super::*;
use gensolid_geom::RollingBall;
fn bad() -> Error {
    Error::unimplemented("uncertified XT cliff guide or spine")
}

#[cfg(test)]
#[test]
fn guides_close_to_both_faces_can_miss_the_intersection() -> Result<()> {
    let p = Precision::DEFAULT;
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let frame = Frame::from_axis(Point3::new(0., 0., 1. + p.linear() / 4.), Vec3::Z, &p)?;
    let sphere = Surface::Sphere(Sphere::new(frame, 1., &p)?);
    let circle = Curve::Circle(Circle::new(Frame::WORLD, (p.linear() / 2.).sqrt(), &p)?);
    assert!(validate(&circle, [plane.clone(), sphere], &p).is_err());
    let f = Frame::from_axis(
        Point3::new(0., 0., p.linear() / 2.),
        Vec3::Z - Vec3::X * (2. * p.angular()),
        &p,
    )?;
    let line = Curve::Line(gensolid_geom::Line::new(Point3::ORIGIN, Vec3::Y, &p)?);
    assert!(validate(&line, [plane, Surface::Plane(Plane::new(f))], &p).is_err());
    Ok(())
}

fn guide(s: &SurfaceGeometry) -> Option<(BrepId, [BrepId; 2])> {
    let SurfaceKind::BlendedEdge {
        blend_type,
        supporting_surfaces,
        spine_curve,
        ranges,
        thumb_weights,
        boundary_surfaces: [None, None],
        start: None,
        end: None,
    } = &s.kind
    else {
        return None;
    };
    if blend_type.as_str() != "rolling_ball"
        || ranges
            .iter()
            .any(|&r| Interval::point(r).sign() != Some(Sign::Zero))
        || thumb_weights.iter().any(|w| w.to_bits() != 1_f64.to_bits())
    {
        return None;
    }
    Some((*spine_curve, *supporting_surfaces))
}

pub(super) fn construction(s: &SurfaceGeometry, m: &BrepModel) -> Result<bool> {
    if guide(s).is_none() {
        return Ok(false);
    }
    let id = s.id;
    if m.faces.iter().any(|f| f.surface == Some(id))
        || m.curves.iter().any(|c| match c.kind {
            CurveKind::SurfaceParametric { surface, .. } => surface == id,
            CurveKind::Intersection { surfaces, .. } => surfaces.contains(&id),
            _ => false,
        })
    {
        return Err(bad());
    }
    let mut used = false;
    for surf in &m.surfaces {
        match &surf.kind {
            SurfaceKind::BlendedEdge {
                blend_type,
                supporting_surfaces,
                boundary_surfaces,
                ..
            } => {
                if boundary_surfaces.contains(&Some(id)) {
                    return Err(bad());
                }
                if supporting_surfaces.contains(&id) {
                    if blend_type.as_str() != "cliff_edge" {
                        return Err(bad());
                    }
                    used = true;
                }
            }
            SurfaceKind::BlendBoundary { blend_surface, .. } if *blend_surface == id => {
                return Err(bad());
            }
            SurfaceKind::Offset { basis_surface, .. } if *basis_surface == id => return Err(bad()),
            _ => {}
        }
    }
    if !used {
        return Err(bad());
    }
    Ok(true)
}

fn validate(guide: &Curve, faces: [Surface; 2], p: &Precision) -> Result<()> {
    // Check coincidence on the entire line or circle, not just the
    // named start point on either side of the cliff.
    let [a, b] = faces;
    let (plane, other) = match (a, b) {
        (Surface::Plane(pl), x) | (x, Surface::Plane(pl)) => (pl, x),
        _ => return Err(bad()),
    };
    let f = plane.frame();
    let on_plane = |q: Point3| (q - f.origin()).dot(f.z()).abs();
    let parallel = |u: Vec3, v: Vec3| u.cross(v).length();
    let mismatch = match (guide, other) {
        (Curve::Line(l), Surface::Plane(y)) => {
            let g = y.frame();
            if (Interval::point(parallel(f.z(), g.z())) - Interval::point(p.angular())).sign()
                != Some(Sign::Positive)
            {
                return Err(bad());
            }
            // Near parallelism can make the distance to the intersection
            // much larger than either individual plane residual.
            let axis = f.z().cross(g.z());
            let angle = parallel(axis.normalized(p.angular()).ok_or_else(bad)?, l.direction());
            if angle > p.angular() {
                return Err(bad());
            }
            let a = (l.origin() - f.origin()).dot(f.z());
            let b = (l.origin() - g.origin()).dot(g.z());
            (g.z() * a - f.z() * b).length() / axis.length() + p.size() * angle
        }
        (Curve::Circle(c), other) => {
            let h = c.frame();
            let tilt = parallel(h.z(), f.z());
            if tilt > p.angular() {
                return Err(bad());
            }
            let error = on_plane(h.origin()) + tilt * c.radius();
            let extra = match other {
                Surface::Cylinder(y) => {
                    let g = y.frame();
                    let slope = parallel(h.z(), g.z());
                    if slope > p.angular() {
                        return Err(bad());
                    }
                    (g.origin() - h.origin()).cross(g.z()).length()
                        + (c.radius() - y.radius()).abs()
                        + slope * c.radius()
                }
                Surface::Sphere(y) => {
                    let o = y.frame().origin();
                    let height = (o - f.origin()).dot(f.z());
                    let i = Interval::point;
                    let r = (i(y.radius()) - i(height.abs())) * (i(y.radius()) + i(height.abs()));
                    if r.sign() != Some(Sign::Positive) {
                        return Err(bad());
                    }
                    let gap = (r.lo().sqrt().next_down() - c.radius())
                        .abs()
                        .max((r.hi().sqrt().next_up() - c.radius()).abs());
                    (o - f.z() * height).distance(h.origin()) + gap + tilt * c.radius()
                }
                _ => return Err(bad()),
            };
            error.max(extra)
        }
        _ => return Err(bad()),
    };
    if !mismatch.is_finite() || mismatch > p.linear() {
        return Err(bad());
    }
    Ok(())
}

pub(super) fn resolve(
    geometry: &SurfaceGeometry,
    m: &BrepModel,
    spine: &Curve,
    p: &Precision,
) -> Result<Surface> {
    let SurfaceKind::BlendedEdge {
        supporting_surfaces,
        spine_curve,
        ranges,
        start: None,
        end: None,
        ..
    } = geometry.kind
    else {
        return Err(bad());
    };
    let get = |id| m.surfaces.iter().find(|x| x.id == id).ok_or_else(bad);
    let curve = |id| m.curves.iter().find(|x| x.id == id).ok_or_else(bad);
    let center = curve(spine_curve)?;
    let CurveKind::Intersection {
        surfaces,
        chart_points,
        start_points,
        end_points,
        ..
    } = &center.kind
    else {
        return Err(bad());
    };
    let sides = [get(supporting_surfaces[0])?, get(supporting_surfaces[1])?];
    let k = sides
        .iter()
        .position(|s| guide(s).is_some())
        .ok_or_else(bad)?;
    let (guide_id, faces) = guide(sides[k]).ok_or_else(bad)?;
    let rail = crate::import::curve(curve(guide_id)?, p)?;
    let surface = |id| crate::import::surface(get(id)?, p);
    validate(&rail, [surface(faces[0])?, surface(faces[1])?], p)?;
    let face = sides[1 - k];
    let support = crate::import::surface(face, p)?;
    let signed = face.sense.multiplier().ok_or_else(bad)? * ranges[1 - k];
    let radius = signed.abs();
    if !radius.is_finite() || radius <= p.linear() || radius.to_bits() != ranges[k].abs().to_bits()
    {
        return Err(bad());
    }
    let first = support_order(center.sense)?[0] == k;
    let ball = match (&rail, &support, spine) {
        (Curve::Line(l), Surface::Cylinder(c), Curve::CylinderSection(section)) => {
            RollingBall::on_cliff_line(*l, *c, signed, first, section, p)?
        }
        (
            Curve::Circle(c),
            Surface::Cylinder(d),
            Curve::PatchSection(_) | Curve::QuadricSection(_),
        ) if matches!(spine, Curve::PatchSection(_))
            || matches!(surface(surfaces[0])?, Surface::Spindle(_))
            || matches!(surface(surfaces[1])?, Surface::Spindle(_)) =>
        {
            let offset = parallel(&support, signed, p)?;
            let (u, v) = (surface(surfaces[0])?, surface(surfaces[1])?);
            let tube = if same_support(&offset, &u, p) {
                v
            } else if same_support(&offset, &v, p) {
                u
            } else {
                return Err(bad());
            };
            let (f, (major, minor)) = match &tube {
                Surface::Torus(t) => (t.frame(), t.radii()),
                Surface::Spindle(t) => (t.frame(), t.radii()),
                _ => return Err(bad()),
            };
            let tilt = f.z().cross(c.frame().z()).length();
            let gap = f.origin().distance(c.frame().origin())
                + (c.radius() - major).abs()
                + (radius - minor).abs();
            if tilt > p.angular() || gap + tilt * p.size() > p.linear() {
                return Err(bad());
            }
            let mut points = chart_points
                .iter()
                .map(|q| Point3::new(q.x, q.y, q.z))
                .collect::<Vec<_>>();
            if points.len() < 2 {
                return Err(bad());
            }
            let r = spine.range();
            let n = points.len();
            // A periodic cylinder section is the complete carrier. The
            // rolling ball follows the directed interval between XT limits,
            // not a full turn of the spindle or its complementary arc.
            for (i, t, limit) in [(0, r.lo, start_points), (n - 1, r.hi, end_points)] {
                let t = if let Curve::QuadricSection(s) = spine {
                    let q = limit.first().ok_or_else(bad)?;
                    let q = Point3::new(q.x, q.y, q.z);
                    let t = s.parameter(q);
                    if s.eval(t).point.distance(q) > p.linear() {
                        return Err(bad());
                    }
                    t
                } else {
                    t
                };
                let pt = spine.eval(t).point;
                if !pt.is_finite() || points[i].distance(pt) > p.linear() {
                    return Err(bad());
                }
                points[i] = pt;
            }
            RollingBall::on_cliff_arc(*c, *d, signed, first, &points, p)?
        }
        (Curve::Circle(c), _, Curve::QuadricSection(_) | Curve::TorusSection(_))
            if spine.range().periodic =>
        {
            let offset = parallel(&support, signed, p)?;
            let tube = Surface::Torus(Torus::new(*c.frame(), c.radius(), radius, p)?);
            let (u, v) = (surface(surfaces[0])?, surface(surfaces[1])?);
            if !(same_support(&offset, &u, p) && same_support(&tube, &v, p)
                || same_support(&offset, &v, p) && same_support(&tube, &u, p))
            {
                return Err(bad());
            }
            let point = chart_points.first().ok_or_else(bad)?;
            let q = Point3::new(point.x, point.y, point.z);
            let t = match spine {
                Curve::QuadricSection(s) => s.parameter(q),
                Curve::TorusSection(s) => s.parameter(q),
                _ => return Err(bad()),
            };
            RollingBall::on_cliff_circle(*c, &support, signed, first, spine.eval(t), p)?
        }
        _ => return Err(bad()),
    };
    Ok(Surface::RollingBall(Box::new(ball)))
}
