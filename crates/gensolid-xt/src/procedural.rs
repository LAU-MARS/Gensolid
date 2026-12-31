//! Exact carriers for XT spindle tori, rolling balls, revolutions and regular offsets.
//! See the XT Format Reference (April 2008), printed pp. 60–66 and 74–76.

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{
    BCurve, Circle, Curve, CurveId, Cylinder, GeomStore, Plane, Sphere, Spun, Surface, Torus,
    cylindrical_offset, nurbs_curve_ops, rust_surface,
};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};
use parasolid_core::brep::{
    BrepId, BrepModel, CurveKind, Sense, SurfaceGeometry, SurfaceKind, Vector3,
};
use std::collections::BTreeMap;

mod boundary;
mod cliff;
pub(crate) use boundary::{construction_bound, contact};

// XT numbers the transverse boundaries opposite to the support
// list. In increasing natural spine parameter, a forward spine runs
// from support 1 to support 0. Reversing the spine swaps them. Use
// the same order for surface normals and both contact curves.
fn support_order(sense: Sense) -> Result<[usize; 2]> {
    match sense {
        Sense::Positive => Ok([1, 0]),
        Sense::Negative => Ok([0, 1]),
        Sense::Unknown => Err(Error::unimplemented("ambiguous XT blend orientation")),
    }
}

/// XT Format Reference (April 2008), printed pp. 62–63. The spine supplies
/// the first parameter. Its sense only orders the transverse contacts.
pub(crate) fn blend(
    geometry: &SurfaceGeometry,
    source: &BrepModel,
    curves: &BTreeMap<BrepId, CurveId>,
    store: &GeomStore,
    extra: &crate::automate::Sweeps,
    p: &Precision,
) -> Result<Surface> {
    if let SurfaceKind::BlendedEdge {
        spine_curve,
        blend_type,
        ..
    } = geometry.kind
        && (blend_type.as_str() == "cliff_edge"
            || source
                .curves
                .iter()
                .any(|c| c.id == spine_curve && matches!(c.kind, CurveKind::Intersection { .. })))
    {
        require_free_parameters(source, geometry.id)?;
    }
    let mut carrier = blend_for_traces(geometry, source, curves, store, extra, p)?;
    // This path has no transmitted UV data. Preserve the regular
    // interior chart for trace verification and add only genuine
    // double-point terminations to the face.
    if let SurfaceKind::BlendedEdge {
        spine_curve,
        supporting_surfaces,
        ..
    } = geometry.kind
        && let Surface::RollingBall(ball) = &mut carrier
        && let Some(CurveKind::Intersection {
            start_points,
            end_points,
            ..
        }) = source
            .curves
            .iter()
            .find(|c| c.id == spine_curve)
            .map(|c| &c.kind)
        && (start_points.len() == 2 || end_points.len() == 2)
        && supporting_surfaces.iter().any(|id| {
            source
                .surfaces
                .iter()
                .any(|s| s.id == *id && matches!(s.kind, SurfaceKind::Cylinder { .. }))
        })
        && supporting_surfaces.iter().any(|id| {
            source
                .surfaces
                .iter()
                .any(|s| s.id == *id && matches!(s.kind, SurfaceKind::Torus { .. }))
        })
    {
        let tips = [start_points, end_points].map(|points| match points.as_slice() {
            [q, _] => Some(Point3::new(q.x, q.y, q.z)),
            _ => None,
        });
        **ball = ball.as_ref().clone().with_contact_limits(tips, p)?;
    }
    Ok(carrier)
}

/// Construct only the 3D carrier. The caller must certify the change of
/// spine coordinates before associating any XT pcurve with this surface.
pub(crate) fn blend_for_traces(
    geometry: &SurfaceGeometry,
    source: &BrepModel,
    curves: &BTreeMap<BrepId, CurveId>,
    store: &GeomStore,
    extra: &crate::automate::Sweeps,
    p: &Precision,
) -> Result<Surface> {
    let SurfaceKind::BlendedEdge {
        blend_type,
        supporting_surfaces,
        spine_curve,
        ranges,
        thumb_weights,
        boundary_surfaces: [None, None],
        start,
        end,
    } = &geometry.kind
    else {
        return Err(Error::unimplemented(
            "unsupported XT blend type or boundary data",
        ));
    };
    if !matches!(blend_type.as_str(), "rolling_ball" | "cliff_edge")
        || thumb_weights
            .iter()
            .any(|w| w.to_bits() != 1.0f64.to_bits())
    {
        return Err(Error::unimplemented(
            "unsupported XT blend family or weights",
        ));
    }
    let center = source
        .curves
        .iter()
        .find(|c| c.id == *spine_curve)
        .ok_or_else(|| Error::parse("missing XT blend spine"))?;
    // LIMIT records follow the sensed spine. The carrier always increases
    // in natural ellipse parameter, so a negative spine reverses both
    // the endpoints and the two transverse contact roles.
    let (start, end) = if center.sense == Sense::Negative {
        (end, start)
    } else {
        (start, end)
    };
    let limits = match (start, end) {
        (None, None) => None,
        (Some(a), Some(b))
            if a.node_type == 41 && b.node_type == 41 && a.node_index != b.node_index =>
        {
            Some([
                extra.termination(a.node_index)?,
                extra.termination(b.node_index)?,
            ])
        }
        _ => return Err(Error::parse("incomplete XT blend limits")),
    };

    let id = *curves
        .get(spine_curve)
        .ok_or_else(|| Error::unimplemented("unmapped XT blend spine"))?;
    let curve = store.curve(id)?;
    if blend_type.as_str() == "cliff_edge" {
        return cliff::resolve(geometry, source, curve, p);
    }
    let support = |i: usize| -> Result<(Surface, f64)> {
        let s = source
            .surfaces
            .iter()
            .find(|s| s.id == supporting_surfaces[i])
            .ok_or_else(|| Error::parse("missing XT blend support"))?;
        let sign = s
            .sense
            .multiplier()
            .ok_or_else(|| Error::parse("missing XT support orientation"))?;
        Ok((crate::import::surface(s, p)?, ranges[i] * sign))
    };
    let [first, second] = support_order(center.sense)?;
    if let (CurveKind::Intersection { surfaces, .. }, Curve::PatchSection(section)) =
        (&center.kind, curve)
        && limits.is_none()
        && section.is_offset()
    {
        let bad = || Error::unimplemented("inconsistent XT offset extrusion and cylinder");
        let geometry = |id| source.surfaces.iter().find(|s| s.id == id).ok_or_else(bad);
        let basis = match (&geometry(surfaces[0])?.kind, &geometry(surfaces[1])?.kind) {
            (SurfaceKind::Offset { basis_surface, .. }, SurfaceKind::Cylinder { .. })
            | (SurfaceKind::Cylinder { .. }, SurfaceKind::Offset { basis_surface, .. }) => {
                *basis_surface
            }
            _ => return Err(bad()),
        };
        let sweep = supporting_surfaces
            .iter()
            .position(|&id| id == basis)
            .ok_or_else(bad)?;
        let cyl = 1 - sweep;
        let (Surface::Cylinder(cut), shift) = support(cyl)? else {
            return Err(bad());
        };
        let offset = ranges[sweep] * geometry(basis)?.sense.multiplier().ok_or_else(bad)?;
        let ball = gensolid_geom::RollingBall::on_extrusion_cylinder(
            section,
            cut,
            shift,
            offset,
            second == cyl,
            p,
        )?;
        return Ok(Surface::RollingBall(Box::new(ball)));
    }
    if let (CurveKind::Intersection { surfaces, .. }, Curve::OffsetSection(section)) =
        (&center.kind, curve)
        && limits.is_none()
    {
        let bad = || Error::unimplemented("inconsistent XT extrusion blend offsets");
        let geometry = |id| source.surfaces.iter().find(|s| s.id == id).ok_or_else(bad);
        let basis = match (&geometry(surfaces[0])?.kind, &geometry(surfaces[1])?.kind) {
            (SurfaceKind::Offset { basis_surface, .. }, SurfaceKind::Plane { .. })
            | (SurfaceKind::Plane { .. }, SurfaceKind::Offset { basis_surface, .. }) => {
                *basis_surface
            }
            _ => return Err(bad()),
        };
        // The section came from this exact extrusion, not merely a
        // coincident generator at one of the chart points.
        let sweep = supporting_surfaces
            .iter()
            .position(|&id| id == basis)
            .ok_or_else(bad)?;
        let plane = 1 - sweep;
        let (Surface::Plane(cut), shift) = support(plane)? else {
            return Err(bad());
        };
        let offset = ranges[sweep] * geometry(basis)?.sense.multiplier().ok_or_else(bad)?;
        let ball =
            gensolid_geom::RollingBall::on_sweep(section, cut, shift, offset, second == plane, p)?;
        return Ok(Surface::RollingBall(Box::new(ball)));
    }
    let [(a, x), (b, y)] = [support(first)?, support(second)?];
    let ball = match (&center.kind, curve) {
        (CurveKind::Ellipse { .. }, Curve::Ellipse(spine)) => {
            gensolid_geom::RollingBall::new(*spine, [&a, &b], [x, y], limits, p)?
        }
        (CurveKind::Intersection { .. }, Curve::BCurve(spine))
            if limits.is_none()
                && matches!(
                    (&a, &b),
                    (Surface::Cone(_), Surface::Plane(_)) | (Surface::Plane(_), Surface::Cone(_))
                ) =>
        {
            // The kernel verifies the entire rational arc against both
            // signed offsets, including the positive nappe of the cone.
            gensolid_geom::RollingBall::on_cone_plane(spine.clone(), [&a, &b], [x, y], p)?
        }
        (CurveKind::Intersection { .. }, Curve::CylinderSection(section)) if limits.is_none() => {
            // The support intersection is reparameterized by the kernel.
            let (Surface::Cylinder(c), Surface::Cylinder(d)) = (a, b) else {
                return Err(Error::unimplemented(
                    "unsupported XT support pair for rolling ball",
                ));
            };
            gensolid_geom::RollingBall::on_cylinders(section, [c, d], [x, y], p)?
        }
        (
            CurveKind::Intersection {
                surfaces,
                chart_points,
                ..
            },
            Curve::TorusSection(_) | Curve::QuadricSection(_),
        ) if limits.is_none() => {
            let q = chart_points
                .first()
                .ok_or_else(|| Error::parse("empty XT rolling ball spine"))?;
            let point = Point3::new(q.x, q.y, q.z);
            let parameter = match curve {
                Curve::TorusSection(c) if c.range().periodic => c.parameter(point),
                Curve::QuadricSection(c) => c.parameter(point),
                _ => return Err(Error::unimplemented("unsupported rolling ball projection")),
            };
            let offset = |id| -> Result<Surface> {
                let s = source
                    .surfaces
                    .iter()
                    .find(|s| s.id == id)
                    .ok_or_else(|| Error::parse("missing XT rolling ball offset"))?;
                crate::import::surface(s, p)
            };
            let (left, right) = (offset(surfaces[0])?, offset(surfaces[1])?);
            let (u, v) = (parallel(&a, x, p)?, parallel(&b, y, p)?);
            if !(same_support(&u, &left, p) && same_support(&v, &right, p)
                || same_support(&u, &right, p) && same_support(&v, &left, p))
            {
                return Err(Error::unimplemented(
                    "XT spine references inconsistent offset supports",
                ));
            }
            let arc = if matches!(curve, Curve::QuadricSection(_)) {
                let points = chart_points
                    .iter()
                    .map(|q| Point3::new(q.x, q.y, q.z))
                    .collect::<Vec<_>>();
                gensolid_geom::RollingBall::on_torus_arc([&a, &b], [x, y], &points, p).ok()
            } else {
                None
            };
            match arc {
                Some(ball) => ball,
                None => gensolid_geom::RollingBall::on_torus(
                    [&a, &b],
                    [x, y],
                    curve.eval(parameter),
                    p,
                )?,
            }
        }
        _ => return Err(Error::unimplemented("unsupported XT rolling-ball spine")),
    };
    Ok(Surface::RollingBall(Box::new(ball)))
}

fn same_support(a: &Surface, b: &Surface, p: &Precision) -> bool {
    let compatible = |a: &Frame, b: &Frame, error: f64| {
        let angle = a.z().cross(b.z()).length();
        angle <= p.angular() && angle * p.size() + error <= p.linear()
    };
    match (a, b) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            let (f, g) = (a.frame(), b.frame());
            compatible(f, g, (f.origin() - g.origin()).dot(f.z()).abs())
        }
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let (f, g) = (a.frame(), b.frame());
            compatible(
                f,
                g,
                (f.origin() - g.origin()).cross(f.z()).length() + (a.radius() - b.radius()).abs(),
            )
        }
        (Surface::Torus(a), Surface::Torus(b)) => {
            let (f, g) = (a.frame(), b.frame());
            let radii = (a.radii().0 - b.radii().0).abs() + (a.radii().1 - b.radii().1).abs();
            compatible(f, g, f.origin().distance(g.origin()) + radii)
        }
        _ => false,
    }
}

pub(crate) fn surface(
    geometry: &SurfaceGeometry,
    source: &BrepModel,
    curves: &BTreeMap<BrepId, CurveId>,
    store: &mut GeomStore,
    p: &Precision,
) -> Result<Surface> {
    match geometry.kind {
        SurfaceKind::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
            x_axis,
        } => {
            if (Interval::point(major_radius)
                - Interval::point(minor_radius)
                - Interval::point(p.linear()))
            .sign()
                == Some(Sign::Positive)
            {
                return crate::import::surface(geometry, p);
            }
            // Keep longitude and meridian in the transmitted order when
            // PCurves explicitly use them. A rational spun profile uses a
            // different parameter even when its locus is the same circle.
            if has_parameter_curves(source, geometry.id) {
                return crate::import::surface(geometry, p);
            }
            let origin = Point3::new(center.x, center.y, center.z);
            let frame = Frame::new(origin, unit(axis, p)?, unit(x_axis, p)?, p)?;
            torus_branch(frame, major_radius, minor_radius, store, p)
        }
        SurfaceKind::Spun {
            profile,
            base,
            axis,
            start,
            end,
            start_parameter,
            end_parameter,
            x_axis,
        } => {
            let generator = source
                .curves
                .iter()
                .find(|c| c.id == profile)
                .ok_or_else(|| Error::parse("missing XT spin profile"))?;
            if !matches!(
                generator.kind,
                CurveKind::Line { .. }
                    | CurveKind::Circle { .. }
                    | CurveKind::Ellipse { .. }
                    | CurveKind::Nurbs(_)
            ) || generator.sense != Sense::Positive
            {
                return Err(Error::unimplemented(
                    "XT revolution requires a forward, untrimmed profile",
                ));
            }
            let id = *curves
                .get(&profile)
                .ok_or_else(|| Error::parse("unmapped XT spin profile"))?;
            let origin = Point3::new(base.x, base.y, base.z);
            let axis = unit(axis, p)?;
            if let Some(x) = x_axis
                && unit(x, p)?.dot(axis).abs() > p.angular()
            {
                return Err(Error::invalid_argument(
                    "XT spin radial direction is not perpendicular to axis",
                ));
            }
            let mut spin = Spun::new(id, origin, axis, p)?;
            let profile = store.curve(id)?;
            let lo = pole(&spin, profile, start, start_parameter, p)?;
            let hi = pole(&spin, profile, end, end_parameter, p)?;
            // A rational arc has the same locus but not the same angle
            // parameter. Retain the angle whenever a PCurve uses the chart.
            if let Curve::Line(line) = profile
                && (lo.is_some() || hi.is_some())
            {
                // One pole selects one side of the line. Keep the original
                // length parameter for all transmitted UV curves.
                let (t, increasing) = match (lo, hi) {
                    (Some(t), None) => (t, true),
                    (None, Some(t)) => (t, false),
                    _ => return Err(Error::unimplemented("line has two XT spin poles")),
                };
                let cross = line.direction().cross(axis);
                if (Interval::point(cross.length()) - Interval::point(p.angular())).sign()
                    != Some(Sign::Positive)
                {
                    return Err(Error::degenerate("axial XT spin line"));
                }
                let ray = gensolid_geom::Ray::new(*line, t, increasing)?;
                spin.profile = store.add_curve(Curve::Ray(ray))?;
            } else if let (Some(a), Some(b)) = (lo, hi)
                && matches!(profile, Curve::Circle(_) | Curve::Ellipse(_))
                && has_parameter_curves(source, geometry.id)
            {
                let ellipse = match profile {
                    Curve::Circle(c) => {
                        gensolid_geom::Ellipse::new(*c.frame(), c.radius(), c.radius(), p)?
                    }
                    Curve::Ellipse(e) => *e,
                    _ => return Err(Error::internal("missing XT spin conic")),
                };
                let arc = gensolid_geom::ConicArc::new(ellipse, [a, b], p)?;
                spin.profile = store.add_curve(Curve::ConicArc(arc))?;
            } else if let Some(limited) = limit_profile(profile, lo, hi, p)? {
                spin.profile = store.add_curve(Curve::BCurve(limited))?;
            }
            Ok(Surface::Spun(spin))
        }
        SurfaceKind::Offset { .. } => offset(geometry, source, &BTreeMap::new(), p),
        _ => Err(Error::unimplemented("unsupported XT procedural surface")),
    }
}

pub(crate) fn offset(
    geometry: &SurfaceGeometry,
    source: &BrepModel,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
    p: &Precision,
) -> Result<Surface> {
    let SurfaceKind::Offset {
        basis_surface,
        offset,
    } = geometry.kind
    else {
        return Err(Error::parse("expected XT offset surface"));
    };
    let basis = source
        .surfaces
        .iter()
        .find(|s| s.id == basis_surface)
        .ok_or_else(|| Error::parse("missing XT offset basis"))?;
    if geometry.id == basis_surface
        || basis.sense != geometry.sense
        || !offset.is_finite()
        || offset.abs() <= p.linear()
    {
        return Err(Error::invalid_argument(
            "invalid XT offset reference, sense or distance",
        ));
    }
    // The signed distance follows the oriented basis normal. The
    // surface's own sense is applied to its faces by the importer.
    let orientation = basis
        .sense
        .multiplier()
        .ok_or_else(|| Error::unimplemented("unknown XT offset orientation"))?;
    let d = orientation * offset;
    if let Some(&(id, direction)) = sweeps.get(&basis_surface) {
        let c = source
            .curves
            .iter()
            .find(|c| c.id == id)
            .ok_or_else(|| Error::parse("missing XT offset profile"))?;
        let Curve::BCurve(profile) = crate::import::curve(c, p)? else {
            return Err(Error::unimplemented("unsupported XT offset profile"));
        };
        let s = gensolid_geom::NormalOffset::swept(profile, direction, d, p)?;
        return Ok(Surface::Offset(Box::new(s)));
    }
    let carrier = crate::import::surface(basis, p)?;
    match parallel(&carrier, d, p) {
        Err(_) if matches!(carrier, Surface::BSurface(_)) => {
            let Surface::BSurface(s) = carrier else {
                return Err(Error::internal("invalid XT offset basis"));
            };
            Ok(Surface::Offset(Box::new(gensolid_geom::NormalOffset::new(
                s, d, p,
            )?)))
        }
        other => other,
    }
}

fn has_parameter_curves(source: &BrepModel, id: BrepId) -> bool {
    source
        .curves
        .iter()
        .any(|c| matches!(c.kind,CurveKind::SurfaceParametric{surface,..} if surface==id))
}

// These exact constructions change the parameterization. Never associate
// input UV curves with the new chart without an exact coordinate change.
fn require_free_parameters(source: &BrepModel, id: BrepId) -> Result<()> {
    if has_parameter_curves(source, id) {
        return Err(Error::unimplemented(
            "XT pcurve needs the original surface parameters",
        ));
    }
    Ok(())
}

fn unit(v: Vector3, p: &Precision) -> Result<Vec3> {
    let d = Vec3::new(v.x, v.y, v.z);
    if !d.is_finite() || (d.length() - 1.).abs() > p.angular() {
        return Err(Error::invalid_argument("non-unit XT spin direction"));
    }
    Ok(d)
}

/// A finite spin limit represents a singular circle of zero radius. Check
/// the supplied position against both the profile and the axis.
fn pole(
    spin: &Spun,
    curve: &Curve,
    value: Option<Vector3>,
    parameter: Option<f64>,
    p: &Precision,
) -> Result<Option<f64>> {
    let (point, t) = match (value, parameter) {
        (None, None) => return Ok(None),
        (Some(q), Some(t)) if t.is_finite() => (Point3::new(q.x, q.y, q.z), t),
        _ => return Err(Error::parse("incomplete XT spin limit")),
    };
    let eval = curve.eval(t).point;
    if !point.is_finite()
        || !eval.is_finite()
        || point.distance(eval) > p.linear()
        || (point - spin.axis_origin)
            .cross(spin.axis_direction)
            .length()
            > p.linear()
    {
        return Err(Error::invalid_argument(
            "XT spin limit disagrees with axis or profile",
        ));
    }
    Ok(Some(t))
}

/// Store the generating arc, not the full conic swept twice across a pole.
/// The positive rational arc parametrization preserves the locus, limits
/// and increasing direction. The original XT curve is retained separately.
pub(crate) fn limit_profile(
    curve: &Curve,
    lo: Option<f64>,
    hi: Option<f64>,
    p: &Precision,
) -> Result<Option<BCurve>> {
    if lo.is_none() && hi.is_none() {
        return Ok(None);
    }
    let range = curve.range();
    let bounds = [lo.unwrap_or(range.lo), hi.unwrap_or(range.hi)];
    let (frame, a, b) = match curve {
        Curve::BCurve(spline) => {
            if bounds[0].total_cmp(&range.lo).is_eq() && bounds[1].total_cmp(&range.hi).is_eq() {
                return Ok(None);
            }
            return Ok(Some(spline.trim(bounds)?));
        }
        Curve::Circle(c) => (*c.frame(), c.radius(), c.radius()),
        Curve::Ellipse(e) => {
            let (major, minor) = e.radii();
            (*e.frame(), major, minor)
        }
        _ => {
            return Err(Error::unimplemented(
                "bounded XT spin profile is not a spline or conic",
            ));
        }
    };
    if lo.is_none() || hi.is_none() {
        return Err(Error::unimplemented("one-sided XT spin conic limit"));
    }
    let arc = nurbs_curve_ops::arc(Point3::ORIGIN, a, bounds, p)?;
    let points = arc
        .points()
        .iter()
        .map(|q| frame.origin() + frame.x() * q.x + frame.y() * (q.y * (b / a)))
        .collect();
    BCurve::new(
        arc.degree(),
        arc.knots().to_vec(),
        points,
        arc.weights().map(<[f64]>::to_vec),
    )
    .map(Some)
}

/// Only families closed under the requested offset are admitted. For
/// splines require a certified offset over the complete parameter domain.
fn parallel(basis: &Surface, distance: f64, p: &Precision) -> Result<Surface> {
    Ok(match basis {
        Surface::Plane(plane) => {
            let f = plane.frame();
            Surface::Plane(Plane::new(Frame::new(
                f.origin() + f.z() * distance,
                f.z(),
                f.x(),
                p,
            )?))
        }
        Surface::Cylinder(c) => {
            Surface::Cylinder(Cylinder::new(*c.frame(), c.radius() + distance, p)?)
        }
        Surface::Sphere(s) => Surface::Sphere(Sphere::new(*s.frame(), s.radius() + distance, p)?),
        Surface::Torus(t) => {
            let (major, minor) = t.radii();
            Surface::Torus(Torus::new(*t.frame(), major, minor + distance, p)?)
        }
        Surface::BSurface(s) if s.degrees() == (1, 1) => {
            Surface::BSurface(rust_surface::offset_planar(s, distance, p)?)
        }
        Surface::BSurface(s) if s.degrees() == (2, 1) => {
            Surface::BSurface(cylindrical_offset::offset_cylindrical(s, distance, p)?)
        }
        _ => return Err(Error::unimplemented("unsupported XT offset basis geometry")),
    })
}

/// XT uses precisely the arc with radial coordinate a + b cos(v) >= 0.
/// For a > 0 this is the outer (apple) arc; for a < 0 the inner (lemon)
/// arc. At a = b its two ends coincide. Spun swaps the two parameters;
/// traversing the meridian from the upper pole to the lower one keeps
/// du × dv in the same direction as the original XT torus.
///
/// Each piece is a rational quadratic with its middle pole at the
/// intersection of the two end tangents and weight cos(half-angle).
/// Splitting at the radial and axial extrema gives regular quadrants
/// even for a meridian close to a half circle.
fn torus_branch(
    frame: Frame,
    major: f64,
    minor: f64,
    store: &mut GeomStore,
    p: &Precision,
) -> Result<Surface> {
    use std::f64::consts::FRAC_1_SQRT_2;
    let sign = Interval::point(major).sign();
    if !major.is_finite() || !minor.is_finite() || minor <= p.linear() || sign == Some(Sign::Zero) {
        return Err(Error::invalid_argument("invalid XT spindle torus radii"));
    }
    let (a, b) = (major, minor);
    let radial = |r, h| frame.origin() + frame.x() * r + frame.z() * h;
    let meridian = if (Interval::point(a) - Interval::point(b)).sign() == Some(Sign::Positive) {
        // An open ring bore smaller than the constructor's resolution
        // still has a full circular profile. Never snap it to a horn.
        let f = Frame::new(radial(a, 0.), frame.y(), frame.x(), p)?;
        Curve::Circle(Circle::new(f, b, p)?)
    } else {
        if !a.total_cmp(&b).is_eq()
            && (Interval::point(b) - Interval::point(a.abs())).sign() != Some(Sign::Positive)
        {
            return Err(Error::invalid_argument("invalid XT spindle torus branch"));
        }
        let h = ((b - a) * (b + a)).sqrt();
        if !h.is_finite() || b + a <= p.linear() {
            return Err(Error::degenerate("unresolved XT spindle torus meridian"));
        }
        let mut top = vec![(0., h, 1.)];
        if sign == Some(Sign::Positive) {
            top.extend([
                (a * (h / (b + h)), b, ((b + h) / (2. * b)).sqrt()),
                (a, b, 1.),
                (a + b, b, FRAC_1_SQRT_2),
            ]);
        } else {
            top.push((a + b, b * ((a + b) / h), ((b - a) / (2. * b)).sqrt()));
        }
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (r, z, w) in top
            .iter()
            .copied()
            .chain([(a + b, 0., 1.)])
            .chain(top.iter().rev().map(|&(r, z, w)| (r, -z, w)))
        {
            points.push(radial(r, z));
            weights.push(w);
        }
        let mut knots = vec![-1.];
        for i in 0..=top.len() {
            let knot = 2. * (i as f64 / top.len() as f64) - 1.;
            knots.extend([knot, knot]);
        }
        knots.push(1.);
        Curve::BCurve(BCurve::new(2, knots, points, Some(weights))?)
    };
    let id = store.add_curve(meridian)?;
    Ok(Surface::Spun(Spun::new(id, frame.origin(), frame.z(), p)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_geom::Ellipse;
    use proptest::prelude::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn rolling_ball_contact_order_preserves_the_xt_surface_normal() -> Result<()> {
        let p = Precision::DEFAULT;
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, 3., &p)?);
        let center = Frame::new(Point3::new(0., 0., 1.), Vec3::Z, Vec3::X, &p)?;
        let spine = Ellipse::new(center, 4., 4., &p)?;
        let supports = [&plane, &cylinder];
        for (sense, sign) in [(Sense::Positive, -1.), (Sense::Negative, 1.)] {
            let [first, second] = support_order(sense)?;
            let ball = gensolid_geom::RollingBall::new(
                spine,
                [supports[first], supports[second]],
                [1., 1.],
                None,
                &p,
            )?;
            let mid = ball.eval(0., 0.5);
            let n = mid
                .normal(&p)
                .ok_or_else(|| Error::degenerate("missing blend normal"))?;
            assert!(n.dot(Vec3::X) * sign > 0.);
            assert!(n.dot(Vec3::Z) * sign > 0.);
            let start = ball.eval(0., 0.).point;
            let mut store = GeomStore::new();
            let sid = store.add_surface(supports[first].clone())?;
            assert!(store.distance_to_surface(sid, start, &p)? < p.solver());
        }
        assert!(support_order(Sense::Unknown).is_err());
        Ok(())
    }

    fn branch_checks(frame: Frame, major: f64, minor: f64) -> Result<bool> {
        let p = &Precision::DEFAULT;
        let mut store = GeomStore::new();
        let surface = torus_branch(frame, major, minor, &mut store, p)?;
        let id = store.add_surface(surface)?;
        let (range, _) = store.surface_ranges(id)?;
        let longitude = PI / 3.;
        let radial = frame.x() * longitude.cos() + frame.y() * longitude.sin();
        let height = ((minor - major) * (minor + major)).sqrt();
        for (t, z) in [(range.lo, height), (range.hi, -height)] {
            if store
                .eval_surface(id, t, longitude)?
                .point
                .distance(frame.origin() + frame.z() * z)
                > p.solver()
            {
                return Ok(false);
            }
        }
        for i in 1..32 {
            let t = range.lo + (range.hi - range.lo) * (i as f64 / 32.);
            let d = store.eval_surface(id, t, longitude)?;
            let rel = d.point - frame.origin();
            let r = rel.dot(radial);
            let z = rel.dot(frame.z());
            let normal = radial * ((r - major) / minor) + frame.z() * (z / minor);
            if r.is_sign_negative()
                || ((r - major).hypot(z) - minor).abs() > p.solver()
                || d.normal(p)
                    .is_none_or(|n| (n - normal).length() > p.angular())
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    proptest! {
        #[test]
        fn signed_torus_has_one_sheet_and_keeps_xt_normals(
            radius in 0.01_f64..4.,
            ratio in 0.05_f64..0.99,
            angle in -PI..PI,
        ) {
            let axis = Vec3::new(angle.cos(), 0., angle.sin());
            let frame = Frame::new(Point3::new(1., -2., 0.), axis, Vec3::Y, &Precision::DEFAULT)?;
            for a in [ratio * radius, -ratio * radius, radius] {
                prop_assert!(branch_checks(frame, a, radius)?);
            }
        }
    }

    #[test]
    fn torus_limits_are_distinct_from_small_open_bores() -> Result<()> {
        let p = &Precision::DEFAULT;
        let mut store = GeomStore::new();
        for invalid in [0., -1., -2.] {
            assert!(torus_branch(Frame::WORLD, invalid, 1., &mut store, p).is_err());
        }
        let major = 1. + p.default_local();
        let s = torus_branch(Frame::WORLD, major, 1., &mut store, p)?;
        let id = store.add_surface(s)?;
        assert!(store.surface_ranges(id)?.0.periodic);
        let inner = store.eval_surface(id, PI, 0.)?;
        assert!((inner.point.x - (major - 1.)).abs() <= p.solver());
        assert!(
            inner
                .normal(p)
                .is_some_and(|n| (n + Vec3::X).length() <= p.angular())
        );
        assert!(branch_checks(Frame::WORLD, 1_f64.next_down(), 1.)?);
        Ok(())
    }

    #[test]
    fn finite_revolution_keeps_only_the_supplied_elliptic_arc() -> Result<()> {
        let p = &Precision::DEFAULT;
        let curve = Curve::Ellipse(Ellipse::new(Frame::WORLD, 2., 1., p)?);
        let (lo, hi) = (3. * FRAC_PI_2, 5. * FRAC_PI_2);
        let restricted = limit_profile(&curve, Some(lo), Some(hi), p)?
            .ok_or_else(|| Error::internal("missing finite profile"))?;
        for t in [lo, lo.midpoint(hi), hi] {
            assert!(restricted.eval(t).point.distance(curve.eval(t).point) <= p.solver());
        }
        for i in 0..16 {
            let q = restricted.eval(lo + (hi - lo) * i as f64 / 16.).point;
            assert!((q.x.hypot(2. * q.y) - 2.).abs() <= p.solver());
            assert!(q.x >= -p.solver());
        }
        assert!(limit_profile(&curve, None, Some(hi), p).is_err());
        Ok(())
    }
}
