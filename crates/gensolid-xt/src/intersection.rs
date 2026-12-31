//! Recover an XT intersection from its support equations. The ordered chart
//! identifies and orients a branch. It never supplies interpolation poles.
//! See XT Format Reference, INTERSECTION / CHART / LIMIT, pp. 42–45.

mod conic;
mod offset;
mod patch;
mod quadric;
mod spin;
mod sweep;
#[cfg(test)]
mod tests;

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{
    Circle, Curve, CylinderSection, Ellipse, GeomStore, IntersectionSet, Line, Surface,
    TorusSection, intersect_surfaces,
};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};
use parasolid_core::brep::{BrepId, BrepModel, CurveKind, Vector3};
use std::collections::BTreeMap;

fn unsupported() -> Error {
    Error::unimplemented("XT intersection has no unique certified carrier branch")
}

fn dot(a: Vec3, b: Vec3) -> Interval {
    let i = Interval::point;
    i(a.x) * i(b.x) + i(a.y) * i(b.y) + i(a.z) * i(b.z)
}

pub(crate) fn resolve(model: &BrepModel, id: BrepId, precision: &Precision) -> Result<Curve> {
    with_sweeps(model, id, &std::collections::BTreeMap::new(), precision)
}

pub(crate) fn with_sweeps(
    model: &BrepModel,
    id: BrepId,
    sweeps: &std::collections::BTreeMap<BrepId, (BrepId, Vec3)>,
    precision: &Precision,
) -> Result<Curve> {
    with_supports(model, id, sweeps, None, precision)
}

pub(crate) fn with_supports(
    model: &BrepModel,
    id: BrepId,
    sweeps: &BTreeMap<BrepId, (BrepId, Vec3)>,
    mut continued: Option<&mut BTreeMap<BrepId, gensolid_geom::BSurface>>,
    precision: &Precision,
) -> Result<Curve> {
    if let Some(contact) = crate::procedural::contact(model, id, sweeps, precision)? {
        return Ok(contact);
    }
    let geometry = model
        .curves
        .iter()
        .find(|c| c.id == id)
        .ok_or_else(|| Error::parse("missing XT intersection geometry"))?;
    let CurveKind::Intersection {
        surfaces,
        chart_points,
        start_points,
        end_points,
        ..
    } = &geometry.kind
    else {
        return Err(unsupported());
    };
    let carrier = |id| -> Result<(Surface, f64)> {
        let s = model
            .surfaces
            .iter()
            .find(|s| s.id == id)
            .ok_or_else(|| Error::parse("missing XT intersection surface"))?;
        let support = if let Some(patch) = continued.as_ref().and_then(|m| m.get(&id)) {
            Surface::BSurface(patch.clone())
        } else if matches!(s.kind, parasolid_core::brep::SurfaceKind::Offset { .. }) {
            crate::procedural::offset(s, model, sweeps, precision)?
        } else if matches!(s.kind, parasolid_core::brep::SurfaceKind::Spun { .. }) {
            let q = chart_points
                .get(chart_points.len() / 2)
                .ok_or_else(unsupported)?;
            Surface::BSurface(spin::chart(
                model,
                s,
                Point3::new(q.x, q.y, q.z),
                precision,
            )?)
        } else {
            crate::import::surface(s, precision)?
        };
        Ok((support, s.sense.multiplier().ok_or_else(unsupported)?))
    };
    let cv = |p: &Vector3| Point3::new(p.x, p.y, p.z);
    let points = chart_points.iter().map(cv).collect::<Vec<_>>();
    // At a terminator the second record identifies the incident branch;
    // the first is the actual singular point, absent from the chart.
    let limit = |data: &[Vector3], sample: Option<&Point3>| -> Result<Point3> {
        let (tip, near) = match data {
            [q] => (q, q),
            [q, witness] => (q, witness),
            _ => return Err(Error::parse("invalid XT intersection limit")),
        };
        if !cv(near).is_finite()
            || cv(near).distance(*sample.ok_or_else(unsupported)?) > precision.linear()
        {
            return Err(unsupported());
        }
        Ok(cv(tip))
    };
    let endpoints = [
        limit(start_points, points.first())?,
        limit(end_points, points.last())?,
    ];
    if surfaces.iter().any(|s| sweeps.contains_key(s)) {
        return sweep::resolve(model, id, sweeps, *surfaces, &points, endpoints, precision);
    }
    let (a, sa) = carrier(surfaces[0])?;
    let (b, sb) = carrier(surfaces[1])?;
    let pair = [a, b];
    if matches!(
        &pair,
        [
            Surface::Offset(_),
            Surface::Cylinder(_) | Surface::Offset(_)
        ] | [Surface::Cylinder(_), Surface::Offset(_)]
    ) && !sweeps.values().any(|&(profile, _)| profile == id)
    {
        return offset::edge(
            model,
            geometry,
            &pair,
            sa * sb,
            &points,
            endpoints,
            precision,
        );
    }
    if let [Surface::Offset(s), Surface::Plane(_)] | [Surface::Plane(_), Surface::Offset(s)] = &pair
        && s.direction().is_some()
        && !sweeps.values().any(|&(profile, _)| profile == id)
    {
        if sweep::construction_only(model, id) {
            return sweep::spine(&pair, sa * sb, &points, endpoints, precision);
        }
        return match select(pair.clone(), sa * sb, &points, endpoints, precision) {
            Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                sweep::finite_edge(model, id, &pair, sa * sb, &points, endpoints, precision)
            }
            other => other,
        };
    }
    let Some(cache) = continued.as_mut() else {
        return select(pair, sa * sb, &points, endpoints, precision);
    };
    let eligible = matches!(&pair, [Surface::BSurface(_), _] | [_, Surface::BSurface(_)]);
    if !eligible {
        return select(pair, sa * sb, &points, endpoints, precision);
    }
    let error = match select(pair.clone(), sa * sb, &points, endpoints, precision) {
        Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => e,
        result => return result,
    };
    // Section charts sometimes extend past the nominal end of a
    // clamped spline. Keep the section and its owning surface on one
    // basis. A support with independent fin lifts is not eligible here.
    let mut trial = pair;
    let mut changes = Vec::new();
    for (&sid, s) in surfaces.iter().zip(&mut trial) {
        if let Surface::BSurface(bs) = s
            && model.surfaces.iter().any(|s| {
                s.id == sid && matches!(s.kind, parasolid_core::brep::SurfaceKind::Nurbs(_))
            })
            && !model
                .curves
                .iter()
                .any(|c| matches!(c.kind,CurveKind::SurfaceParametric{surface,..} if surface==sid))
            && let Ok(next) = patch::continue_chart(bs, &points, endpoints, precision)
        {
            if cache.contains_key(&sid) {
                let raw = model
                    .surfaces
                    .iter()
                    .find(|s| s.id == sid)
                    .ok_or_else(unsupported)?;
                let Surface::BSurface(original) = crate::import::surface(raw, precision)? else {
                    return Err(error);
                };
                if !patch::local_extension(&original, &next) {
                    return Err(error);
                }
            }
            *bs = next;
            changes.push((sid, bs.clone()));
        }
    }
    if !changes.is_empty()
        && let Ok(curve) = select(trial, sa * sb, &points, endpoints, precision)
    {
        cache.extend(changes);
        return Ok(curve);
    }
    Err(error)
}

fn select(
    pair: [Surface; 2],
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    // Prefer a complete analytic component. If none is available, a
    // regular *finite* branch can still be certified in a rational chart.
    let eligible = |sheet: &Surface, cut: &Surface| {
        matches!(sheet, Surface::Torus(_) | Surface::Spindle(_))
            && matches!(
                cut,
                Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
                    | Surface::Spindle(_)
            )
    };
    let [a, b] = &pair;
    match (a, b) {
        (Surface::Offset(s), Surface::Plane(c)) if s.direction().is_some() => {
            return sweep::offset_section(s, *c, orientation, chart, limits, p);
        }
        (Surface::Plane(c), Surface::Offset(s)) if s.direction().is_some() => {
            return sweep::offset_section(s, *c, -orientation, chart, limits, p);
        }
        (Surface::Offset(s), Surface::Plane(c)) | (Surface::Plane(c), Surface::Offset(s))
            if chart.len() >= 2 && chart[0] == limits[0] && chart[chart.len() - 1] == limits[1] =>
        {
            let sense = if matches!(a, Surface::Offset(_)) {
                orientation
            } else {
                -orientation
            };
            let arc = gensolid_geom::OffsetSection::patch_plane(s, *c, sense, chart, p)?;
            return Ok(Curve::OffsetSection(Box::new(arc)));
        }
        _ => {}
    }
    if !eligible(a, b) && !eligible(b, a) {
        return direct(pair, orientation, chart, limits, p);
    }
    let error = match direct(pair.clone(), orientation, chart, limits, p) {
        Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => e,
        other => return other,
    };
    if chart.len() >= 2 && chart.iter().chain(&limits).all(|q| q.is_finite()) {
        for (sheet, cut, first) in [(a, b, true), (b, a, false)] {
            if eligible(sheet, cut)
                && !matches!(cut, Surface::Spindle(_))
                && let Ok(surface) = patch::toroidal(sheet, chart[chart.len() / 2], p)
                && let Ok(curve) = patch::resolve(
                    &surface,
                    cut,
                    orientation.is_sign_negative() ^ first,
                    chart,
                    limits,
                    p,
                )
            {
                return Ok(curve);
            }
        }
        if matches!(a, Surface::Torus(_) | Surface::Spindle(_))
            && matches!(b, Surface::Torus(_) | Surface::Spindle(_))
        {
            let seed = chart[chart.len() / 2];
            let bounded = |s: &Surface| patch::toroidal(s, seed, p)?.with_periods(false, false, p);
            if let (Ok(x), Ok(y)) = (bounded(a), bounded(b)) {
                for (s, cut, first) in [(&x, &y, true), (&y, &x, false)] {
                    if let Ok(c) = patch::resolve(
                        s,
                        &Surface::BSurface(cut.clone()),
                        orientation.is_sign_negative() ^ first,
                        chart,
                        limits,
                        p,
                    ) {
                        return Ok(c);
                    }
                }
            }
        }
    }
    Err(error)
}

fn direct(
    pair: [Surface; 2],
    orientation: f64,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    let [a, b] = &pair;
    if chart.len() < 2 || !chart.iter().chain(&limits).all(|x| x.is_finite()) {
        return Err(unsupported());
    }
    let curves = match (a, b) {
        (Surface::Cylinder(_), Surface::Cone(_) | Surface::Torus(_))
        | (Surface::Cone(_) | Surface::Torus(_), Surface::Cylinder(_)) => {
            vec![quadric::section(a, b, orientation, chart, limits, p)?]
        }
        (Surface::Cylinder(_), Surface::Sphere(_) | Surface::Spindle(_))
        | (Surface::Sphere(_) | Surface::Spindle(_), Surface::Cylinder(_)) => {
            match intersect_surfaces(a, b, p) {
                Ok(IntersectionSet::Curves(c)) => c,
                Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                    match quadric::section(a, b, orientation, chart, limits, p) {
                        Ok(c) => vec![c],
                        // Keep the finite-patch fallback for skew, coaxial
                        // or singular spindle cuts.
                        Err(_)
                            if matches!(a, Surface::Spindle(_))
                                || matches!(b, Surface::Spindle(_)) =>
                        {
                            return Err(e);
                        }
                        Err(other) => return Err(other),
                    }
                }
                _ => return Err(unsupported()),
            }
        }
        (Surface::Cylinder(x), Surface::Cylinder(y)) => {
            let reverse = orientation.is_sign_negative();
            let section = CylinderSection::new(*x, *y, chart[0], reverse, p).or_else(|e| {
                if e.code() != gensolid_core::ErrorCode::Unimplemented {
                    return Err(e);
                }
                let seed = chart[chart.len() / 2];
                CylinderSection::terminated(*x, *y, seed, limits, reverse, p)
            })?;
            vec![Curve::CylinderSection(Box::new(section))]
        }
        (Surface::Plane(plane), Surface::Cylinder(cylinder))
        | (Surface::Cylinder(cylinder), Surface::Plane(plane)) => {
            match intersect_surfaces(a, b, p) {
                Ok(IntersectionSet::Curves(c)) => c,
                Err(e) if e.code() == gensolid_core::ErrorCode::Unsupported => {
                    vec![conic::cylinder_arc(plane, cylinder, limits, p).map_err(|_| e)?]
                }
                Err(e) => return Err(e),
                _ => return Err(unsupported()),
            }
        }
        (Surface::Plane(plane), Surface::Cone(cone))
        | (Surface::Cone(cone), Surface::Plane(plane)) => {
            // At a parabolic cut, rounding the obliquity can turn the
            // formal complete conic into an ellipse with enormous axes.
            // Use finite homogeneous controls instead, provided the full
            // segment certifies. Keep the exact apex-generator case below.
            let cosine = dot(plane.frame().z(), cone.frame().z());
            let threshold = cone.shape().1.sin() + p.angular();
            if cosine.hi() >= -threshold
                && cosine.lo() <= threshold
                && let Ok(arc) = conic::section(plane, cone, None, limits, p)
            {
                vec![arc]
            } else {
                match intersect_surfaces(a, b, p) {
                    Ok(IntersectionSet::Curves(c)) => c,
                    Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                        vec![conic::section(plane, cone, None, limits, p)?]
                    }
                    _ => return Err(unsupported()),
                }
            }
        }
        (Surface::Cone(x), Surface::Cone(y)) => vec![conic::parallel_cones(x, y, limits, p)?],
        (Surface::Plane(plane), Surface::Spindle(spindle))
        | (Surface::Spindle(spindle), Surface::Plane(plane)) => {
            let reverse = orientation.is_sign_negative() ^ matches!(a, Surface::Spindle(_));
            vec![Curve::TorusSection(Box::new(TorusSection::spindle(
                *plane,
                *spindle,
                chart[chart.len() / 2],
                reverse,
                p,
            )?))]
        }
        (Surface::Torus(x), Surface::Torus(y)) => {
            let reversed = orientation.is_sign_negative();
            if let Ok(arc) =
                TorusSection::inner_bisector(*x, *y, limits, reversed, p).or_else(|_| {
                    TorusSection::equal_tube_arm(*x, *y, chart[chart.len() / 2], reversed, p)
                })
            {
                vec![Curve::TorusSection(Box::new(arc))]
            } else {
                match intersect_surfaces(a, b, p)? {
                    IntersectionSet::Curves(c) => c,
                    _ => return Err(unsupported()),
                }
            }
        }
        (Surface::Plane(plane), Surface::Torus(torus))
        | (Surface::Torus(torus), Surface::Plane(plane)) => match intersect_surfaces(a, b, p) {
            Ok(IntersectionSet::Curves(c)) => c,
            Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                let reverse = orientation.is_sign_negative() ^ matches!(a, Surface::Torus(_));
                let seed = *chart.first().ok_or_else(unsupported)?;
                let curve = match TorusSection::new(*plane, *torus, seed, reverse, p) {
                    Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                        TorusSection::oval(*plane, *torus, seed, reverse, p).or_else(|e| {
                            if e.code() != gensolid_core::ErrorCode::Unimplemented {
                                return Err(e);
                            }
                            TorusSection::terminated(
                                *plane,
                                *torus,
                                chart[chart.len() / 2],
                                limits,
                                reverse,
                                p,
                            )
                        })?
                    }
                    other => other?,
                };
                vec![Curve::TorusSection(Box::new(curve))]
            }
            _ => return Err(unsupported()),
        },
        (Surface::BSurface(x), Surface::BSurface(y)) => {
            for (s, cut, first) in [(x, b, true), (y, a, false)] {
                if let Ok(c) = patch::resolve(
                    s,
                    cut,
                    orientation.is_sign_negative() ^ first,
                    chart,
                    limits,
                    p,
                ) {
                    return Ok(c);
                }
            }
            return Err(unsupported());
        }
        (Surface::BSurface(s), cutter) | (cutter, Surface::BSurface(s)) => {
            if let Ok(c) = patch::resolve(
                s,
                cutter,
                orientation.is_sign_negative() ^ matches!(a, Surface::BSurface(_)),
                chart,
                limits,
                p,
            ) {
                return Ok(c);
            }
            match intersect_surfaces(a, b, p)? {
                IntersectionSet::Curves(c) => c,
                _ => return Err(unsupported()),
            }
        }
        _ => match intersect_surfaces(a, b, p)? {
            IntersectionSet::Curves(c) => c,
            _ => return Err(unsupported()),
        },
    };
    let mut store = GeomStore::new();
    let [a, b] = pair;
    let ids = [store.add_surface(a)?, store.add_surface(b)?];
    let mut witnesses = Vec::with_capacity(chart.len());
    for &point in chart {
        let normal = |id| -> Result<Vec3> {
            let q = store.project_to_surface(id, point, p)?;
            if q.distance > p.linear() {
                return Err(unsupported());
            }
            store
                .eval_surface(id, q.u, q.v)?
                .normal(p)
                .ok_or_else(unsupported)
        };
        let axis = normal(ids[0])?.cross(normal(ids[1])?) * orientation;
        witnesses.push((point, axis.normalized(p.angular()).ok_or_else(unsupported)?));
    }
    let mut matched = None;
    for curve in curves {
        if let Some(c) = oriented_branch(curve, &witnesses, limits, p)?
            && matched.replace(c).is_some()
        {
            return Err(unsupported());
        }
    }
    matched.ok_or_else(unsupported)
}

// XT's curve sense is applied separately by the topology mapper. The
// increasing parameter must follow the oriented support-normal product.
fn oriented_branch(
    curve: Curve,
    chart: &[(Point3, Vec3)],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Option<Curve>> {
    let mut store = GeomStore::new();
    let id = store.add_curve(curve)?;
    let period = store.curve_range(id)?.period();
    let projection = |q| -> Result<(f64, f64)> {
        let curve = store.curve(id)?;
        let param = match curve {
            Curve::CylinderSection(section) => Some(section.parameter(q)),
            Curve::QuadricSection(section) => Some(section.parameter(q)),
            Curve::TorusSection(section) => Some(section.parameter(q)),
            _ => None,
        };
        if let Some(t) = param {
            let point = curve.eval(t).point;
            if !point.is_finite() {
                return Err(unsupported());
            }
            Ok((t, point.distance(q)))
        } else {
            let v = store.project_to_curve(id, q, p)?;
            Ok((v.param, v.distance))
        }
    };
    // A closed XT section can repeat an identical limit with independently
    // rounded chart samples. Check each sample below, but measure the turn
    // from the shared limit so those two residuals cannot add a second lap.
    let delta = limits[0] - limits[1];
    let shared_limit = [delta.x, delta.y, delta.z]
        .into_iter()
        .all(|v| Interval::point(v).sign() == Some(Sign::Zero));
    let closure = if period.is_some()
        && shared_limit
        && chart
            .first()
            .is_some_and(|x| x.0.distance(limits[0]) <= p.linear())
        && chart
            .last()
            .is_some_and(|x| x.0.distance(limits[1]) <= p.linear())
    {
        Some(projection(limits[0])?.0)
    } else {
        None
    };
    let mut direction = None::<f64>;
    let mut previous = None::<f64>;
    let mut travel = 0.;
    for (index, &(q, tangent)) in chart.iter().enumerate() {
        let (param, distance) = projection(q)?;
        if distance > p.linear() {
            return Ok(None);
        }
        let d = store
            .eval_curve(id, param)?
            .d1
            .normalized(p.solver())
            .ok_or_else(unsupported)?;
        let sign = match dot(d, tangent).sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Ok(None),
        };
        if direction
            .replace(sign)
            .is_some_and(|old: f64| old.is_sign_positive() != sign.is_sign_positive())
        {
            return Ok(None);
        }
        let step_param = if index == 0 || index + 1 == chart.len() {
            closure.unwrap_or(param)
        } else {
            param
        };
        if let Some(t) = previous {
            let mut delta = (step_param - t) * sign;
            if let Some(turn) = period {
                delta = delta.rem_euclid(turn);
                travel += delta;
                // Neither a second traversal nor a jump over the opposite
                // side of a closed section certifies the stated direction.
                let i = Interval::point;
                if (i(turn) * i(0.5) - i(delta)).sign() != Some(Sign::Positive)
                    || (i(turn) + i(p.angular()) - i(travel)).sign() != Some(Sign::Positive)
                {
                    return Ok(None);
                }
            }
            if Interval::point(delta).sign() != Some(Sign::Positive) {
                return Ok(None);
            }
        }
        previous = Some(step_param);
    }
    for q in limits {
        if projection(q)?.1 > p.linear() {
            return Ok(None);
        }
    }
    let curve = store.curve(id)?;
    if direction.ok_or_else(unsupported)?.is_sign_positive() {
        return Ok(Some(curve.clone()));
    }
    let reversed = |f: &Frame| Frame::new(f.origin(), -f.z(), f.x(), p);
    Ok(Some(match curve {
        Curve::Line(c) => Curve::Line(Line::new(c.origin(), -c.direction(), p)?),
        Curve::Circle(c) => Curve::Circle(Circle::new(reversed(c.frame())?, c.radius(), p)?),
        Curve::Ellipse(c) => {
            let (a, b) = c.radii();
            Curve::Ellipse(Ellipse::new(reversed(c.frame())?, a, b, p)?)
        }
        Curve::BCurve(c) => Curve::BCurve(c.reversed()?),
        _ => return Err(unsupported()),
    }))
}
