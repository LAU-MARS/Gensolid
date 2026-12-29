//! Recover an XT intersection from its support equations. The ordered chart
//! identifies and orients a branch. It never supplies interpolation poles.
//! See XT Format Reference, INTERSECTION / CHART / LIMIT, pp. 42–45.

mod conic;
mod patch;
mod quadric;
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
    if let Some(contact) = crate::procedural::contact(model, id, precision)? {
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
        Ok((
            crate::import::surface(s, precision)?,
            s.sense.multiplier().ok_or_else(unsupported)?,
        ))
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
        return sweep::resolve(model, sweeps, *surfaces, &points, endpoints, precision);
    }
    let (a, sa) = carrier(surfaces[0])?;
    let (b, sb) = carrier(surfaces[1])?;
    select([a, b], sa * sb, &points, endpoints, precision)
}

fn select(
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
        (Surface::Cylinder(_), Surface::Sphere(_)) | (Surface::Sphere(_), Surface::Cylinder(_)) => {
            match intersect_surfaces(a, b, p) {
                Ok(IntersectionSet::Curves(c)) => c,
                Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                    vec![quadric::section(a, b, orientation, chart, limits, p)?]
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
        (Surface::BSurface(_), Surface::BSurface(_)) => return Err(unsupported()),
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
