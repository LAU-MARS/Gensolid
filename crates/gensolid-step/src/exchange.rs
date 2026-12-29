//! Exact representations of exchange curves and procedural surfaces.
//! See ISO 10303-42 geometric representation schema, in particular 4.5.
//! https://www.steptools.com/stds/smrl/data/resource_docs/geometric_and_topological_representation/sys/4_schema.htm
use super::*;
use gensolid_geom::{
    BCurve, Circle, Cone, Cylinder, GeomStore, Plane, Sphere, Spun, Swept, Torus,
    nurbs_curve_ops::{arc, line_segment},
};
use gensolid_math::{Interval, Sign};
use std::f64::consts::TAU;

type Data = HashMap<u32, Instance>;

pub(crate) fn surface(
    model: &mut Model,
    data: &Data,
    id: u32,
    p: &Precision,
) -> Result<(Surface, bool)> {
    let e = instance(data, id)?;
    match e.type_name.as_str() {
        "SURFACE_OF_LINEAR_EXTRUSION" | "SURFACE_OF_REVOLUTION" => {
            let [Value::Str(_), Value::Ref(profile), Value::Ref(axis)] = e.args.as_slice() else {
                return Err(Error::parse("incomplete STEP swept surface"));
            };
            let profile = geometry::read_curve(data, *profile, p)?;
            let cid = model.raw().geom_mut().add_curve(profile)?;
            if e.type_name == "SURFACE_OF_LINEAR_EXTRUSION" {
                let [Value::Ref(d), Value::Num(length)] = expect_type(data, *axis, "VECTOR")?
                else {
                    return Err(Error::parse("invalid sweep vector"));
                };
                if *length <= 0.0 {
                    return Err(Error::parse("nonpositive STEP sweep magnitude"));
                }
                return Ok((
                    Surface::Swept(Swept::new(cid, direction(data, *d)?, p)?),
                    false,
                ));
            }
            let [Value::Ref(origin), dir] = expect_type(data, *axis, "AXIS1_PLACEMENT")? else {
                return Err(Error::parse("invalid spin axis"));
            };
            let dir = if matches!(dir, Value::Unset) {
                Vec3::Z
            } else {
                direction(data, ref_of(dir)?)?
            };
            // STEP u is the rotation angle. Gensolid v is the angle, hence
            // the natural surface normal reverses with the parameter swap.
            Ok((
                Surface::Spun(Spun::new(cid, cartesian(data, *origin)?, dir, p)?),
                true,
            ))
        }
        "OFFSET_SURFACE" => {
            let [Value::Str(_), Value::Ref(basis), Value::Num(d), _] = e.args.as_slice() else {
                return Err(Error::parse("invalid offset surface"));
            };
            let s = geometry::read_surface(data, *basis, p)?;
            let shifted = |f: &Frame, z: f64| Frame::new(f.origin() + f.z() * z, f.z(), f.x(), p);
            let result = match s {
                Surface::Plane(s) => Surface::Plane(Plane::new(shifted(s.frame(), *d)?)),
                Surface::Cylinder(s) => {
                    Surface::Cylinder(Cylinder::new(*s.frame(), s.radius() + d, p)?)
                }
                Surface::Sphere(s) => Surface::Sphere(Sphere::new(*s.frame(), s.radius() + d, p)?),
                Surface::Torus(s) => {
                    let (a, b) = s.radii();
                    Surface::Torus(Torus::new(*s.frame(), a, b + d, p)?)
                }
                Surface::Cone(s) => {
                    let (r, a) = s.shape();
                    Surface::Cone(Cone::new(
                        shifted(s.frame(), -d * a.sin())?,
                        r + d * a.cos(),
                        a,
                        p,
                    )?)
                }
                _ => return Err(Error::unimplemented("offset of non-analytic STEP surface")),
            };
            Ok((result, false))
        }
        _ => Ok((geometry::read_surface(data, id, p)?, false)),
    }
}

fn basis(data: &Data, id: u32, p: &Precision) -> Result<Curve> {
    let e = instance(data, id)?;
    // Only primitive bases here. Avoid recursing indefinitely on a circular
    // TRIMMED_CURVE / SURFACE_CURVE graph.
    if matches!(
        e.type_name.as_str(),
        "TRIMMED_CURVE" | "OFFSET_CURVE_3D" | "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE"
    ) {
        return Err(Error::unimplemented("nested trimmed or offset curve"));
    }
    geometry::read_curve(data, id, p)
}

fn trim_param(
    data: &Data,
    base_id: u32,
    base: &Curve,
    values: &Value,
    cart: bool,
    p: &Precision,
) -> Result<f64> {
    let Value::List(values) = values else {
        return Err(Error::parse("invalid trim selector"));
    };
    let mut point = None;
    let mut param = None;
    for v in values {
        match v {
            Value::Ref(id) if point.is_none() => point = Some(cartesian(data, *id)?),
            Value::Typed(k, a) if k == "PARAMETER_VALUE" && param.is_none() => {
                let [Value::Num(t)] = a.as_slice() else {
                    return Err(Error::parse("invalid STEP trim parameter"));
                };
                let mut x = *t;
                if matches!(base, Curve::Line(_)) {
                    let [_, Value::Ref(v)] = expect_type(data, base_id, "LINE")? else {
                        return Err(Error::parse("invalid trim line"));
                    };
                    let [_, Value::Num(magnitude)] = expect_type(data, *v, "VECTOR")? else {
                        return Err(Error::parse("invalid line magnitude"));
                    };
                    x *= magnitude;
                }
                param = Some(x);
            }
            _ => return Err(Error::parse("invalid trim selector type")),
        }
    }
    if let Some(t) = param {
        let range = base.range();
        if !t.is_finite() || (!range.periodic && !(range.lo..=range.hi).contains(&t)) {
            return Err(Error::invalid_argument(
                "trim parameter outside basis domain",
            ));
        }
        if let Some(pt) = point
            && base.eval(t).point.distance(pt) > p.linear()
        {
            return Err(Error::invalid_argument("inconsistent STEP trim selectors"));
        }
    }
    if let Some(pt) = point
        && (cart || param.is_none())
    {
        let mut store = GeomStore::new();
        let id = store.add_curve(base.clone())?;
        let projection = store.project_to_curve(id, pt, p)?;
        if projection.distance > p.linear() {
            return Err(Error::invalid_argument("trim point off curve"));
        }
        return Ok(projection.param);
    }
    param.ok_or_else(|| Error::parse("empty trim select"))
}

fn bounded(base: &Curve, lo: f64, mut hi: f64, p: &Precision) -> Result<BCurve> {
    if base.range().period().is_some()
        && (Interval::point(hi) - Interval::point(lo)).sign() == Some(Sign::Negative)
    {
        hi += TAU;
    }
    if !(lo.is_finite()
        && hi.is_finite()
        && (Interval::point(hi) - Interval::point(lo)).sign() == Some(Sign::Positive))
    {
        return Err(Error::parse("invalid STEP trim interval"));
    }
    match base {
        Curve::Line(l) => line_segment(l.eval(lo).point, l.eval(hi).point, p),
        Curve::BCurve(c) => c.trim([lo, hi]),
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let (f, (a, b)) = match base {
                Curve::Circle(c) => (c.frame(), (c.radius(), c.radius())),
                Curve::Ellipse(e) => (e.frame(), e.radii()),
                _ => return Err(Error::internal("unexpected conic type")),
            };
            let c = arc(Point3::ORIGIN, a, [lo, hi], p)?;
            BCurve::new(
                c.degree(),
                c.knots().to_vec(),
                c.points()
                    .iter()
                    .map(|v| f.to_world(Vec3::new(v.x, v.y * (b / a), 0.0)))
                    .collect(),
                c.weights().map(<[f64]>::to_vec),
            )
        }
        _ => Err(Error::unimplemented("trim interval on unknown carrier")),
    }
}

pub(crate) fn curve(data: &Data, id: u32, p: &Precision) -> Result<Curve> {
    let e = instance(data, id)?;
    match (e.type_name.as_str(), e.args.as_slice()) {
        (
            "TRIMMED_CURVE",
            [
                Value::Str(_),
                Value::Ref(r),
                a,
                b,
                Value::Bool(sense),
                Value::Enum(pref),
            ],
        ) => {
            if !matches!(pref.as_str(), "CARTESIAN" | "PARAMETER" | "UNSPECIFIED") {
                return Err(Error::parse("unknown STEP trimming preference"));
            }
            if matches!(
                instance(data, *r)?.type_name.as_str(),
                "HYPERBOLA" | "PARABOLA"
            ) {
                return conics::trimmed(data, *r, a, b, *sense, p);
            }
            let base = basis(data, *r, p)?;
            let a = trim_param(data, *r, &base, a, pref == "CARTESIAN", p)?;
            let b = trim_param(data, *r, &base, b, pref == "CARTESIAN", p)?;
            Ok(Curve::BCurve(if *sense {
                bounded(&base, a, b, p)?
            } else {
                bounded(&base, b, a, p)?.reversed()?
            }))
        }
        ("POLYLINE", [Value::Str(_), list]) => {
            let points = refs(list)?
                .into_iter()
                .map(|id| cartesian(data, id))
                .collect::<Result<Vec<_>>>()?;
            if points.len() < 2 {
                return Err(Error::parse("STEP polyline needs two points"));
            }
            if points
                .windows(2)
                .any(|v| v[0].distance(v[1]) <= p.degenerate_length())
            {
                return Err(Error::degenerate("zero length STEP polyline segment"));
            }
            let knots = std::iter::once(0.0)
                .chain((0..points.len()).map(|v| v as f64))
                .chain(std::iter::once((points.len() - 1) as f64))
                .collect();
            Ok(Curve::BCurve(BCurve::new(1, knots, points, None)?))
        }
        (
            "OFFSET_CURVE_3D",
            [
                Value::Str(_),
                Value::Ref(r),
                Value::Num(d),
                _,
                Value::Ref(dir),
            ],
        ) => {
            let axis = direction(data, *dir)?
                .normalized(p.angular())
                .ok_or_else(|| Error::degenerate("invalid offset vector"))?;
            match basis(data, *r, p)? {
                Curve::Line(l) => {
                    let delta = axis
                        .cross(l.direction())
                        .normalized(p.angular())
                        .ok_or_else(|| Error::degenerate("offset parallel to line"))?;
                    Ok(Curve::Line(Line::new(
                        l.origin() + delta * *d,
                        l.direction(),
                        p,
                    )?))
                }
                Curve::Circle(c) if axis.cross(c.frame().z()).length() <= p.angular() => {
                    Ok(Curve::Circle(Circle::new(
                        *c.frame(),
                        c.radius() - d * axis.dot(c.frame().z()),
                        p,
                    )?))
                }
                _ => Err(Error::unimplemented("non-canonical 3D offset curve")),
            }
        }
        _ => Err(Error::parse(format!("invalid STEP {} fields", e.type_name))),
    }
}

pub(crate) fn segments(data: &Data, id: u32, p: &Precision) -> Result<Vec<(u32, Curve)>> {
    let e = instance(data, id)?;
    if e.type_name != "COMPOSITE_CURVE" {
        return Ok(vec![(id, geometry::read_curve(data, id, p)?)]);
    }
    let [Value::Str(_), list, _] = e.args.as_slice() else {
        return Err(Error::parse("malformed composite curve"));
    };
    let mut curves = Vec::new();
    for seg in refs(list)? {
        let seg_e = instance(data, seg)?;
        let [Value::Enum(_), Value::Bool(forward), Value::Ref(ref_id)] = seg_e.args.as_slice()
        else {
            return Err(Error::parse("invalid composite segment"));
        };
        if seg_e.type_name != "COMPOSITE_CURVE_SEGMENT" {
            return Err(Error::unimplemented("unsupported composite segment type"));
        }
        let c = geometry::read_curve(data, *ref_id, p)?;
        let Curve::BCurve(c) = c else {
            return Err(Error::unimplemented("unbounded composite segment"));
        };
        curves.push((seg, Curve::BCurve(if *forward { c } else { c.reversed()? })));
    }
    if curves.is_empty() {
        return Err(Error::parse("empty composite curve"));
    }
    Ok(curves)
}
