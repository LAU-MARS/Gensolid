//! STEP parameter curves. A FinGeometry is always in the direction of the
//! spatial carrier; the traversal of the boundary is given by the fin sense.
//! Both uses of a periodic seam therefore share a 3D interval but use distinct
//! UV curves. No UV curves are built by fitting or tessellating a boundary.

use std::collections::HashMap;
use std::f64::consts::TAU;

use gensolid_core::{Error, Precision, Result, effective_tolerance};
use gensolid_geom::{
    BCurve, Curve, CurveId, GeomStore, ParamRange, Surface, SurfaceId, nurbs_curve_ops,
};
use gensolid_math::{Interval, Point2, Point3, Sign, Vec3, orient2d};
use gensolid_topo::{EdgeId, FinGeometry, FinId, Model};

use crate::parse::{Instance, Value, name_skipped, nums, ref_of, refs};
use crate::{expect_type, geometry, instance};

type Data = HashMap<u32, Instance>;

/// Read the surface-specific representation, not merely the first one in
/// associated_geometry. A plain 3D carrier has no source UV to import.
pub(crate) fn attach(
    model: &mut Model,
    instances: &Data,
    fin: FinId,
    curve_id: u32,
    surface_id: u32,
    precision: &Precision,
    units: (f64, f64),
) -> Result<Option<(u32, u32)>> {
    let wrapper = instance(instances, curve_id)?;
    let seam = match wrapper.type_name.as_str() {
        "SEAM_CURVE" => true,
        "SURFACE_CURVE" | "INTERSECTION_CURVE" => false,
        _ => return Ok(None),
    };
    let [_, associated, _] = name_skipped(&wrapper.args)? else {
        return Err(Error::parse("invalid STEP surface curve"));
    };
    let mut matching = Vec::new();
    for id in refs(associated)? {
        let item = instance(instances, id)?;
        // The SELECT also permits a surface, with no explicit 2D geometry.
        if item.type_name != "PCURVE" {
            continue;
        }
        let [surface, representation] = name_skipped(&item.args)? else {
            return Err(Error::parse(format!("invalid PCURVE #{id}")));
        };
        if ref_of(surface)? != surface_id {
            continue;
        }
        let args = expect_type(
            instances,
            ref_of(representation)?,
            "DEFINITIONAL_REPRESENTATION",
        )?;
        let [Value::List(items), context] = args else {
            return Err(Error::parse(format!("invalid PCURVE representation #{id}")));
        };
        let [curve] = items.as_slice() else {
            return Err(Error::parse(format!("PCURVE #{id} requires one curve")));
        };
        ref_of(context)?;
        matching.push((id, ref_of(curve)?));
    }
    if seam && matching.len() != 2 {
        return Err(Error::invalid_argument(format!(
            "STEP SEAM_CURVE #{curve_id} needs two PCURVEs on surface #{surface_id}"
        )));
    }
    if matching.is_empty() {
        return Ok(None);
    }
    let use_ = EdgeUse::new(model, fin, precision)?;
    let transform = UvMap::new(
        instances,
        surface_id,
        use_.geom.surface(use_.surface)?,
        units,
    )?;
    let mut curves = Vec::new();
    for (source, id) in matching {
        let pc = use_
            .read(instances, id, transform)
            .and_then(|pc| {
                use_.validate(&pc)?;
                Ok(pc)
            })
            .map_err(|err| {
                Error::new(
                    err.code(),
                    format!(
                        "STEP 2D curve #{id} on surface #{surface_id}: {}",
                        err.message()
                    ),
                )
            })?;
        curves.push(((source, id), pc));
    }
    let (source, pcurve) = match curves.as_slice() {
        [one] => one,
        [a, b] => {
            if std::ptr::eq(use_.seam_side(&a.1, &b.1)?, &a.1) {
                a
            } else {
                b
            }
        }
        _ => return Err(Error::parse("invalid STEP PCURVE count")),
    };
    let edge_range = use_.range;
    model.raw().set_fin_geometry(
        fin,
        FinGeometry {
            pcurve: pcurve.clone(),
            edge_range,
        },
    )?;
    Ok(Some(*source))
}

/// Recovery is separate from source import. Restrict it to exact analytic
/// pullbacks, retaining the rejection of unsupported free-form projections.
pub(crate) fn rebuild(model: &mut Model, fin: FinId) -> Result<bool> {
    if model.fin_geometry(fin)?.is_some() {
        return Ok(false);
    }
    let use_ = EdgeUse::new(model, fin, model.precision())?;
    let Some(pcurve) = use_.recover(model, fin)? else {
        return Ok(false);
    };
    use_.validate(&pcurve)?;
    let edge_range = use_.range;
    model
        .raw()
        .set_fin_geometry(fin, FinGeometry { pcurve, edge_range })?;
    Ok(true)
}

fn xy(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn pair(data: &Data, id: u32, class: &str) -> Result<Point3> {
    let [value] = expect_type(data, id, class)? else {
        return Err(Error::parse(format!("invalid 2D {class} #{id}")));
    };
    let numbers = nums(value)?;
    let [x, y] = numbers.as_slice() else {
        return Err(Error::parse(format!("{class} #{id} needs two coordinates")));
    };
    Ok(xy(*x, *y))
}

fn positive(value: &Value) -> Result<f64> {
    match value {
        Value::Num(n) if n.is_finite() && *n > 0.0 => Ok(*n),
        _ => Err(Error::parse(
            "expected positive PCURVE radius or vector magnitude",
        )),
    }
}

#[derive(Clone, Copy)]
struct UvMap {
    u: Vec3,
    v: Vec3,
}

impl UvMap {
    fn new(data: &Data, id: u32, surface: &Surface, units: (f64, f64)) -> Result<Self> {
        let (length, angle) = units;
        let diagonal = |u, v| Self {
            u: Vec3::X * u,
            v: Vec3::Y * v,
        };
        Ok(match surface {
            Surface::Plane(_) => diagonal(length, length),
            // Both formats measure cone v along the axis.
            Surface::Cylinder(_) | Surface::Cone(_) => diagonal(angle, length),
            Surface::Sphere(_) | Surface::Torus(_) => diagonal(angle, angle),
            Surface::BSurface(_) => diagonal(1.0, 1.0),
            Surface::Swept(_) | Surface::Spun(_) => {
                let [profile, axis] = name_skipped(&instance(data, id)?.args)? else {
                    return Err(Error::unimplemented(
                        "unsupported procedural PCURVE mapping",
                    ));
                };
                let vector_magnitude = |v| -> Result<f64> {
                    let [_, magnitude] = expect_type(data, v, "VECTOR")? else {
                        return Err(Error::parse("invalid extrusion vector"));
                    };
                    // 3D VECTOR magnitudes are already in the target length unit.
                    positive(magnitude)
                };
                let curve = instance(data, ref_of(profile)?)?;
                let profile_scale = match curve.type_name.as_str() {
                    "CIRCLE" | "ELLIPSE" => angle,
                    "LINE" => {
                        let [_, vector] = name_skipped(&curve.args)? else {
                            return Err(Error::parse("invalid linear profile"));
                        };
                        vector_magnitude(ref_of(vector)?)?
                    }
                    "B_SPLINE_CURVE_WITH_KNOTS" | "BEZIER_CURVE" => 1.0,
                    _ if curve.components.contains_key("B_SPLINE_CURVE") => 1.0,
                    _ => return Err(Error::unimplemented("STEP PCURVE profile parameterization")),
                };
                if matches!(surface, Surface::Spun(_)) {
                    // STEP uses (rotation, profile), Spun uses (profile, rotation).
                    Self {
                        u: Vec3::Y * angle,
                        v: Vec3::X * profile_scale,
                    }
                } else {
                    diagonal(profile_scale, vector_magnitude(ref_of(axis)?)?)
                }
            }
            _ => return Err(Error::unimplemented("STEP PCURVE surface parameterization")),
        })
    }

    fn apply(self, v: Vec3) -> Vec3 {
        self.u * v.x + self.v * v.y
    }
}

fn segment(a: Point3, b: Point3, range: ParamRange) -> Result<BCurve> {
    BCurve::new(
        1,
        vec![range.lo, range.lo, range.hi, range.hi],
        vec![a, b],
        None,
    )
}

/// Exact affine image of a unit rational arc. The interior rational parameter
/// is not in general the polar angle, hence the independent 3D interval.
fn conic(
    origin: Point3,
    a: Vec3,
    b: Vec3,
    start: f64,
    sweep: f64,
    p: &Precision,
) -> Result<BCurve> {
    let unit = nurbs_curve_ops::arc(Point3::ORIGIN, 1.0, [0.0, sweep.abs().min(TAU)], p)?;
    let (sn, cs) = start.sin_cos();
    let x = a * cs + b * sn;
    let y = (b * cs - a * sn) * sweep.signum();
    let points = unit
        .points()
        .iter()
        .map(|v| origin + x * v.x + y * v.y)
        .collect();
    BCurve::new(
        unit.degree(),
        unit.knots().to_vec(),
        points,
        unit.weights().map(<[_]>::to_vec),
    )
}

fn nearer(value: f64, anchor: f64, range: ParamRange) -> f64 {
    match range.period() {
        Some(period) => value + ((anchor - value) / period).round() * period,
        None => value,
    }
}

/// Recover the bounded interval of a 3D carrier, including edges without
/// explicit UV data. Periodic endpoints are unwrapped in carrier direction.
pub(crate) fn edge_range(model: &Model, id: EdgeId) -> Result<ParamRange> {
    let edge = model.edge(id)?;
    for &fin in &edge.fins {
        if let Some(g) = model.fin_geometry(fin)? {
            return Ok(g.edge_range);
        }
    }
    let geom = model.geom();
    let precision = model.precision();
    let curve = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("STEP edge without curve"))?;
    let domain = geom.curve_range(curve)?;
    let (Some(a), Some(b)) = (edge.start, edge.end) else {
        if edge.start.is_none() && edge.end.is_none() && domain.periodic {
            return Ok(domain);
        }
        return Err(Error::invalid_argument("STEP edge missing endpoints"));
    };
    let tolerance = effective_tolerance(edge.tolerance, precision) + precision.default_local();
    let param = |v| -> Result<f64> {
        let point = model.vertex(v)?.point;
        Ok(geom.project_to_curve(curve, point, precision)?.param)
    };
    let range = if a == b && !domain.periodic {
        if !domain.is_bounded()
            || geom
                .eval_curve(curve, domain.lo)?
                .point
                .distance(geom.eval_curve(curve, domain.hi)?.point)
                > tolerance
        {
            return Err(Error::invalid_argument(
                "open STEP curve used as closed edge",
            ));
        }
        domain
    } else {
        let lo = param(a)?;
        let mut hi = param(b)?;
        if let Some(period) = domain.period()
            && (a == b
                || (Interval::point(hi) - Interval::point(lo)).sign() == Some(Sign::Negative))
        {
            hi += period;
        }
        if (Interval::point(hi) - Interval::point(lo)).sign() != Some(Sign::Positive) {
            return Err(Error::invalid_argument(
                "unresolved STEP edge parameter interval",
            ));
        }
        ParamRange::bounded(lo, hi)
    };
    Ok(range)
}

struct EdgeUse<'a> {
    geom: &'a GeomStore,
    curve: CurveId,
    surface: SurfaceId,
    range: ParamRange,
    precision: &'a Precision,
    tolerance: f64,
    /// True when the left side of the positive carrier faces the material in UV.
    left: bool,
    closed: bool,
}

impl<'a> EdgeUse<'a> {
    fn new(model: &'a Model, fin: FinId, precision: &'a Precision) -> Result<Self> {
        let fin = model.fin(fin)?;
        let edge = model.edge(fin.edge)?;
        let face = model.face(model.loop_(fin.owner)?.face)?;
        let geom = model.geom();
        let curve = edge
            .curve
            .ok_or_else(|| Error::invalid_argument("STEP edge without curve"))?;
        let surface = face
            .surface
            .ok_or_else(|| Error::invalid_argument("STEP face without surface"))?;
        let tolerance = effective_tolerance(edge.tolerance, precision) + precision.default_local();
        let range = edge_range(model, fin.edge)?;
        Ok(Self {
            geom,
            curve,
            surface,
            range,
            precision,
            tolerance,
            left: fin.sense == face.sense,
            closed: edge.start == edge.end,
        })
    }

    fn point(&self, fraction: f64) -> Result<Point3> {
        let t = self.range.lo + (self.range.hi - self.range.lo) * fraction;
        Ok(self.geom.eval_curve(self.curve, t)?.point)
    }

    fn uv(&self, fraction: f64) -> Result<Point3> {
        let p =
            self.geom
                .project_to_surface(self.surface, self.point(fraction)?, self.precision)?;
        Ok(xy(p.u, p.v))
    }

    fn on_surface(&self, uv: Point3) -> Result<gensolid_geom::SurfaceDerivs> {
        // Spline evaluation clamps to its knot domain. Do not allow that
        // clamping to make an out-of-domain parameter curve appear valid.
        let (u, v) = self.geom.surface_ranges(self.surface)?;
        for (value, domain) in [(uv.x, u), (uv.y, v)] {
            if !domain.periodic && !(domain.lo..=domain.hi).contains(&value) {
                return Err(Error::invalid_argument(
                    "STEP PCURVE leaves its surface domain",
                ));
            }
        }
        self.geom.eval_surface(self.surface, uv.x, uv.y)
    }

    fn lift(&self, uv: Point3) -> Result<Point3> {
        Ok(self.on_surface(uv)?.point)
    }

    /// Follow each angular coordinate through its branch cut. These evaluations
    /// only identify the periodic sheet. The returned geometry is the actual
    /// line supplied in the file, trimmed by its projected endpoints.
    fn line(&self, origin: Point3, direction: Vec3) -> Result<BCurve> {
        let (u, v) = self.geom.surface_ranges(self.surface)?;
        let aligned = |value: Point3, near: Point3| {
            xy(nearer(value.x, near.x, u), nearer(value.y, near.y, v))
        };
        let a = aligned(self.uv(0.0)?, origin);
        let mut b = a;
        if u.periodic || v.periodic {
            for k in 1..4 {
                b = aligned(self.uv(f64::from(k) / 4.0)?, b);
            }
        }
        b = aligned(self.uv(1.0)?, b);
        let d = direction
            .normalized(0.0)
            .ok_or_else(|| Error::degenerate("invalid 2D STEP line"))?;
        let foot = |p: Point3| origin + d * (p - origin).dot(d);
        segment(foot(a), foot(b), self.range)
    }

    fn read(&self, data: &Data, id: u32, transform: UvMap) -> Result<BCurve> {
        let item = instance(data, id)?;
        let uv = |id| -> Result<Point3> {
            let p = pair(data, id, "CARTESIAN_POINT")?;
            Ok(Point3::from_vec(transform.apply(p.to_vec())))
        };
        if item.components.contains_key("B_SPLINE_CURVE")
            || matches!(
                item.type_name.as_str(),
                "B_SPLINE_CURVE_WITH_KNOTS" | "BEZIER_CURVE"
            )
        {
            let spline = geometry::read_bcurve_with(item, uv)?;
            return self.trim_spline(spline);
        }
        let direction = |id| -> Result<Vec3> {
            pair(data, id, "DIRECTION")?
                .to_vec()
                .normalized(0.0)
                .ok_or_else(|| Error::degenerate("invalid 2D direction"))
        };
        let scale_vec = |d: Vec3| transform.apply(d);
        let args = name_skipped(&item.args)?;
        match (item.type_name.as_str(), args) {
            ("POLYLINE", [points]) => {
                let points = refs(points)?
                    .into_iter()
                    .map(uv)
                    .collect::<Result<Vec<_>>>()?;
                if points.len() < 2 {
                    return Err(Error::parse("STEP UV polyline requires two points"));
                }
                // One knot span per original segment. Preserve the supplied
                // breakpoints and validate every span on the spatial carrier.
                let last = points.len() - 1;
                let knots = std::iter::once(0.0)
                    .chain((0..=last).map(|i| i as f64))
                    .chain(std::iter::once(last as f64))
                    .collect();
                self.trim_spline(BCurve::new(1, knots, points, None)?)
            }
            ("LINE", [point, vector]) => {
                let [axis, magnitude] = expect_type(data, ref_of(vector)?, "VECTOR")? else {
                    return Err(Error::parse("invalid PCURVE vector"));
                };
                positive(magnitude)?;
                self.line(uv(ref_of(point)?)?, scale_vec(direction(ref_of(axis)?)?))
            }
            ("CIRCLE", [placement, r]) | ("ELLIPSE", [placement, r, _]) => {
                let [center, axis] = expect_type(data, ref_of(placement)?, "AXIS2_PLACEMENT_2D")?
                else {
                    return Err(Error::parse("invalid PCURVE conic frame"));
                };
                let origin = uv(ref_of(center)?)?;
                let axis = if matches!(axis, Value::Unset) {
                    Vec3::X
                } else {
                    direction(ref_of(axis)?)?
                };
                let a = scale_vec(axis) * positive(r)?;
                let b = scale_vec(Vec3::new(-axis.y, axis.x, 0.0))
                    * positive(args.get(2).unwrap_or(r))?;
                let orientation = orient2d(
                    Point2::new(0., 0.),
                    Point2::new(a.x, a.y),
                    Point2::new(b.x, b.y),
                );
                let sign_det = match orientation {
                    Some(Sign::Positive) => 1.0,
                    Some(Sign::Negative) => -1.0,
                    _ => return Err(Error::degenerate("invalid PCURVE conic axes")),
                };
                let polar = |d: Vec3| {
                    ((a.x * d.y - a.y * d.x) * sign_det).atan2((d.x * b.y - d.y * b.x) * sign_det)
                };
                let angle = polar(self.uv(0.0)? - origin);
                let (sn, cs) = angle.sin_cos();
                let tangent = b * cs - a * sn;
                let start = self.geom.eval_surface(
                    self.surface,
                    origin.x + a.x * cs + b.x * sn,
                    origin.y + a.y * cs + b.y * sn,
                )?;
                let spatial = self.geom.eval_curve(self.curve, self.range.lo)?.d1;
                let orientation = dot_sign(start.du * tangent.x + start.dv * tangent.y, spatial);
                let sign = match orientation {
                    Some(Sign::Positive) => 1.0,
                    Some(Sign::Negative) => -1.0,
                    _ => return Err(Error::unimplemented("ambiguous conic PCURVE orientation")),
                };
                let sweep = if self.closed {
                    TAU
                } else {
                    let end = polar(self.uv(1.0)? - origin);
                    ((end - angle) * sign).rem_euclid(TAU)
                };
                conic(origin, a, b, angle, sweep * sign, self.precision)
            }
            ("LINE" | "CIRCLE" | "ELLIPSE" | "POLYLINE", _) => {
                Err(Error::parse("malformed STEP PCURVE"))
            }
            _ => Err(Error::unimplemented(format!(
                "STEP PCURVE {}",
                item.type_name
            ))),
        }
    }

    fn trim_spline(&self, spline: BCurve) -> Result<BCurve> {
        let r = spline.range();
        let a = self.lift(spline.eval(r.lo).point)?;
        let b = self.lift(spline.eval(r.hi).point)?;
        let (start, end) = (self.point(0.0)?, self.point(1.0)?);
        if a.distance(start) <= self.tolerance && b.distance(end) <= self.tolerance {
            return Ok(spline);
        }
        if a.distance(end) <= self.tolerance && b.distance(start) <= self.tolerance {
            return spline.reversed();
        }
        let mut parameter_space = GeomStore::new();
        let id = parameter_space.add_curve(Curve::BCurve(spline.clone()))?;
        let endpoint = |f| -> Result<f64> {
            Ok(parameter_space
                .project_to_curve(id, self.uv(f)?, self.precision)?
                .param)
        };
        let (lo, hi) = (endpoint(0.0)?, endpoint(1.0)?);
        match (Interval::point(hi) - Interval::point(lo)).sign() {
            Some(Sign::Positive) => spline.trim([lo, hi]),
            Some(Sign::Negative) => spline.trim([hi, lo])?.reversed(),
            _ => Err(Error::unimplemented("ambiguous B-spline PCURVE interval")),
        }
    }

    /// Test both endpoints and each nonempty knot span against the original
    /// spatial carrier. This consistency check does not certify a global maximum
    /// and deliberately does not assume identical 2D and 3D parameter speeds.
    fn validate(&self, curve: &BCurve) -> Result<()> {
        let r = curve.range();
        let mismatch = || Error::invalid_argument("STEP PCURVE disagrees with its 3D edge");
        for (t, f) in [(r.lo, 0.0), (r.hi, 1.0)] {
            let lifted = self.lift(curve.eval(t).point)?;
            if lifted.distance(self.point(f)?) > self.tolerance {
                return Err(mismatch());
            }
        }
        for pair in curve.knots().windows(2) {
            let a = pair[0].max(r.lo);
            let b = pair[1].min(r.hi);
            if b <= a {
                continue;
            }
            for f in [0.25, 0.5, 0.75] {
                let uv = curve.eval(a + (b - a) * f);
                let s = self.on_surface(uv.point)?;
                let projection = self
                    .geom
                    .project_to_curve(self.curve, s.point, self.precision)?;
                if projection.distance > self.tolerance {
                    return Err(mismatch());
                }
                let tangent = s.du * uv.d1.x + s.dv * uv.d1.y;
                let carrier = self.geom.eval_curve(self.curve, projection.param)?.d1;
                if dot_sign(tangent, carrier) != Some(Sign::Positive) {
                    return Err(mismatch());
                }
                let t = nearer(
                    projection.param,
                    (self.range.lo + self.range.hi) * 0.5,
                    self.geom.curve_range(self.curve)?,
                );
                if !self.range.is_bounded() || !(self.range.lo..=self.range.hi).contains(&t) {
                    return Err(mismatch());
                }
            }
        }
        Ok(())
    }

    /// Choose the copy whose inward side faces the other copy, independent
    /// of the order in the STEP associated_geometry list.
    fn seam_side<'b>(&self, a: &'b BCurve, b: &'b BCurve) -> Result<&'b BCurve> {
        // A seam identifies neighboring chart boundaries. Simply comparing
        // the lifted points would also accept coincident copies or two turns.
        let (u, v) = self.geom.surface_ranges(self.surface)?;
        if u.periodic || v.periodic {
            let delta = a.eval(a.range().lo).point - b.eval(b.range().lo).point;
            let turns = |d: f64, domain: ParamRange| {
                domain
                    .period()
                    .map_or(0, |period| (d.abs() / period).round() as u64)
            };
            if turns(delta.x, u).saturating_add(turns(delta.y, v)) != 1 {
                return Err(Error::invalid_argument(
                    "STEP seam must join adjacent UV sheets",
                ));
            }
        }
        let mid = |c: &BCurve| c.eval((c.range().lo + c.range().hi) * 0.5);
        let (p, q) = (mid(a), mid(b));
        let origin = Point2::new(0.0, 0.0);
        let side = orient2d(
            origin,
            Point2::new(p.d1.x, p.d1.y),
            Point2::new(q.point.x - p.point.x, q.point.y - p.point.y),
        );
        match side {
            Some(Sign::Positive) => Ok(if self.left { a } else { b }),
            Some(Sign::Negative) => Ok(if self.left { b } else { a }),
            _ => Err(Error::invalid_argument(
                "STEP seam has no distinct UV branches",
            )),
        }
    }

    fn recover(&self, model: &Model, fin: FinId) -> Result<Option<BCurve>> {
        let carrier = self.geom.curve(self.curve)?;
        let surface = self.geom.surface(self.surface)?;
        if let Surface::Plane(plane) = surface {
            let flatten = |point| {
                let p = plane.frame().to_local(point);
                xy(p.x, p.y)
            };
            let project =
                |v: Vec3| Vec3::new(v.dot(plane.frame().x()), v.dot(plane.frame().y()), 0.0);
            let ellipse = |frame: &gensolid_math::Frame, a, b| {
                conic(
                    flatten(frame.origin()),
                    project(frame.x() * a),
                    project(frame.y() * b),
                    self.range.lo,
                    self.range.hi - self.range.lo,
                    self.precision,
                )
            };
            let curve = match carrier {
                Curve::Line(_) => segment(self.uv(0.0)?, self.uv(1.0)?, self.range)?,
                Curve::Circle(c) => ellipse(c.frame(), c.radius(), c.radius())?,
                Curve::Ellipse(c) => ellipse(c.frame(), c.radii().0, c.radii().1)?,
                Curve::BCurve(c) => {
                    let spline = BCurve::new(
                        c.degree(),
                        c.knots().to_vec(),
                        c.points().iter().map(|p| flatten(*p)).collect(),
                        c.weights().map(<[_]>::to_vec),
                    )?;
                    if c.range() == self.range {
                        spline
                    } else {
                        spline.trim([self.range.lo, self.range.hi])?
                    }
                }
                _ => return Ok(None),
            };
            return Ok(Some(curve));
        }
        // A generator of a cylinder/cone and a coaxial circular section have
        // straight pullbacks. Other surface intersections need a separate solver.
        let frame = match surface {
            Surface::Cylinder(s) => s.frame(),
            Surface::Cone(s) => s.frame(),
            _ => return Ok(None),
        };
        let mut a = self.uv(0.0)?;
        a.x = nearer(a.x, 0.0, ParamRange::FULL_TURN);
        let mut b = self.uv(1.0)?;
        match carrier {
            Curve::Circle(c)
                if frame.z().cross(c.frame().z()).length() <= self.precision.angular() =>
            {
                let direction = match dot_sign(frame.z(), c.frame().z()) {
                    Some(Sign::Positive) => 1.0,
                    Some(Sign::Negative) => -1.0,
                    _ => return Ok(None),
                };
                b = xy(a.x + direction * (self.range.hi - self.range.lo), a.y);
            }
            Curve::Line(_) => {
                b.x = a.x;
                let owner = model.fin(fin)?.owner;
                let edge = model.edge(model.fin(fin)?.edge)?;
                let mut seam = false;
                for &other in &edge.fins {
                    if other != fin && model.fin(other)?.owner == owner {
                        seam = true;
                    }
                }
                if seam {
                    // Use the adjoining section's chart. A cone whose
                    // section runs opposite to increasing u commonly uses
                    // [-TAU, 0] instead of [0, TAU].
                    for &neighbor in &model.loop_(owner)?.fins {
                        let candidate = model.edge(model.fin(neighbor)?.edge)?;
                        let Some(id) = candidate.curve else { continue };
                        let Curve::Circle(section) = self.geom.curve(id)? else {
                            continue;
                        };
                        if let Some(g) = model.fin_geometry(neighbor)? {
                            let r = g.pcurve.range();
                            let base = g.pcurve.eval(r.lo).point.x.min(g.pcurve.eval(r.hi).point.x);
                            a.x = nearer(a.x, base, ParamRange::FULL_TURN);
                        } else if dot_sign(frame.z(), section.frame().z()) == Some(Sign::Negative) {
                            a.x -= TAU;
                        }
                        b.x = a.x;
                        break;
                    }
                    let low = segment(a, b, self.range)?;
                    let high = segment(a + Vec3::X * TAU, b + Vec3::X * TAU, self.range)?;
                    return Ok(Some(self.seam_side(&low, &high)?.clone()));
                }
            }
            _ => return Ok(None),
        }
        Ok(Some(segment(a, b, self.range)?))
    }
}

fn dot_sign(a: Vec3, b: Vec3) -> Option<Sign> {
    let p = Interval::point;
    (p(a.x) * p(b.x) + p(a.y) * p(b.y) + p(a.z) * p(b.z)).sign()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{LengthUnit, StepDocument, StepOptions, StepRepair, read_step};
    use gensolid_core::{ErrorCode, Tolerance};
    use gensolid_topo::{EntityRef, Sense};
    use proptest::prelude::*;

    const CYLINDER: &str = include_str!("../tests/fixtures/cylinder.step");

    fn fin(document: &StepDocument, id: u32) -> Result<&FinGeometry> {
        let Some([EntityRef::Fin(f)]) = document.sources.get(&id).map(Vec::as_slice) else {
            return Err(Error::not_found(format!("source fin #{id}")));
        };
        document
            .model
            .fin_geometry(*f)?
            .ok_or_else(|| Error::not_found(format!("missing curve for #{id}")))
    }

    fn assert_uv_loops(document: &StepDocument) -> Result<()> {
        let model = &document.model;
        for body in model.bodies() {
            for face in model.body_faces(body)? {
                for &lp in &model.face(face)?.loops {
                    let fins = &model.loop_(lp)?.fins;
                    let end = |id: FinId, at_end: bool| -> Result<Point3> {
                        let curve = &model
                            .fin_geometry(id)?
                            .ok_or_else(|| Error::not_found("missing PCURVE"))?
                            .pcurve;
                        let increasing = model.fin(id)?.sense == Sense::Positive;
                        let t = if increasing == at_end {
                            curve.range().hi
                        } else {
                            curve.range().lo
                        };
                        Ok(curve.eval(t).point)
                    };
                    for (&a, &b) in fins.iter().zip(fins.iter().cycle().skip(1)) {
                        let left = end(a, true)?;
                        let right = end(b, false)?;
                        assert!(
                            left.distance(right) <= model.precision().linear(),
                            "{left:?} -> {right:?}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn source_curves_close_the_parameter_domains() -> Result<()> {
        for text in [
            CYLINDER,
            include_str!("../tests/fixtures/cone.step"),
            include_str!("../tests/fixtures/torus.step"),
            include_str!("../tests/fixtures/block.step"),
            include_str!("../tests/fixtures/block_with_hole.step"),
        ] {
            let doc = read_step(text, StepOptions::default())?;
            assert_uv_loops(&doc)?;
            assert!(doc.repairs.is_empty());
        }
        Ok(())
    }

    #[test]
    fn seams_select_the_same_branch_after_source_reordering_and_unit_conversion() -> Result<()> {
        let options = StepOptions {
            unit: LengthUnit::Metre,
            ..Default::default()
        };
        let doc = read_step(&CYLINDER.replace("(#63,#70)", "(#70,#63)"), options)?;
        assert_uv_loops(&doc)?;
        let left = fin(&doc, 54)?;
        let right = fin(&doc, 104)?;
        let p = options.precision;
        assert_eq!(left.edge_range, right.edge_range);
        assert!((left.edge_range.hi - left.edge_range.lo - 3.0 / 1000.0).abs() <= p.linear());
        assert!(left.pcurve.eval(left.pcurve.range().lo).point.x.abs() <= p.angular());
        assert!((right.pcurve.eval(right.pcurve.range().hi).point.x - TAU).abs() <= p.angular());
        assert!(fin(&doc, 108)?.pcurve.weights().is_some());
        Ok(())
    }

    #[test]
    fn procedural_surfaces_keep_profile_and_angular_parameters() -> Result<()> {
        let extrusion = CYLINDER
            .replace(
                "#31 = CYLINDRICAL_SURFACE('',#32,2.);",
                "#31 = SURFACE_OF_LINEAR_EXTRUSION('',#80,#119);
            #119 = VECTOR('',#34,2.);",
            )
            .replace(
                "#38 = CARTESIAN_POINT('',(0.,3.));",
                "#38 = CARTESIAN_POINT('',(0.,1.5));",
            );
        let doc = read_step(&extrusion, StepOptions::default())?;
        assert_uv_loops(&doc)?;
        let top = &fin(&doc, 20)?.pcurve;
        assert!((top.eval(top.range().lo).point.y - 3.).abs() <= Precision::DEFAULT.linear());

        let revolution = CYLINDER
            .replace("#31 = CYLINDRICAL_SURFACE('',#32,2.);",
            "#31 = SURFACE_OF_REVOLUTION('',#119,#120);
            #119 = B_SPLINE_CURVE_WITH_KNOTS('',1,(#57,#23),.POLYLINE_FORM.,.F.,.F.,(2,2),(0.,3.),.UNSPECIFIED.);
            #120 = AXIS1_PLACEMENT('',#33,#34);");
        let doc = read_step(&revolution, StepOptions::default())?;
        assert_uv_loops(&doc)?;
        let top = &fin(&doc, 20)?.pcurve;
        assert!((top.eval(top.range().lo).point.x - 3.).abs() <= Precision::DEFAULT.linear());
        Ok(())
    }

    #[test]
    fn rational_uv_keeps_knots_weights_and_separate_spatial_domain() -> Result<()> {
        let data=CYLINDER.replace("#65 = LINE('',#66,#67);",
            "#119 = CARTESIAN_POINT('',(6.28318530718,3.));
             #65 = (BOUNDED_CURVE() B_SPLINE_CURVE(1,(#66,#119),.POLYLINE_FORM.,.F.,.F.)
             B_SPLINE_CURVE_WITH_KNOTS((2,2),(4.,8.),.UNSPECIFIED.) CURVE()
             GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,2.)) REPRESENTATION_ITEM(''));");
        let doc = read_step(&data, StepOptions::default())?;
        let f = fin(&doc, 104)?;
        assert_eq!(f.pcurve.range(), ParamRange::bounded(4., 8.));
        assert_eq!(f.pcurve.weights(), Some(&[1., 2.][..]));
        assert!((f.edge_range.hi - 3.).abs() <= Precision::DEFAULT.linear());
        assert_uv_loops(&doc)
    }

    #[test]
    fn a_second_revolution_is_not_a_valid_seam_copy() {
        let source = CYLINDER.replace("6.28318530718,-0.", "12.56637061436,-0.");
        assert!(read_step(&source, StepOptions::default()).is_err());
    }

    #[test]
    fn bad_and_missing_pcurves_require_explicit_healing() -> Result<()> {
        let bad = CYLINDER.replace("6.28318530718,-0.", "3.,-0.");
        let strict = StepOptions::default();
        let options = StepOptions {
            healing: Some(Tolerance::new(
                strict.precision.linear(),
                &strict.precision,
            )?),
            ..strict
        };
        let error = read_step(&bad, strict)
            .err()
            .ok_or_else(|| Error::internal("accepted invalid PCURVE"))?;
        assert_eq!(error.code(), ErrorCode::InvalidArgument);
        let missing = CYLINDER.replace("EDGE_CURVE('',#56,#22,#58,", "EDGE_CURVE('',#56,#22,#59,");
        for source in [&bad, &missing] {
            let doc = read_step(source, options)?;
            assert_uv_loops(&doc)?;
            assert_eq!(
                doc.repairs
                    .iter()
                    .filter(|a| matches!(a, StepRepair::RebuiltPCurve(_)))
                    .count(),
                2
            );
        }
        Ok(())
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(24))]
        #[test]
        fn planar_recovery_respects_rotated_frames(
            x in -1.0f64..1.0, y in -1.0f64..1.0, scale in 2.0f64..9.0, small in any::<bool>()
        ){
            let p=Precision::DEFAULT;
            let frame=gensolid_math::Frame::from_axis(Point3::new(x,y,0.0),Vec3::new(x,y,1.0),&p).unwrap();
            let h=if small{p.degenerate_length()*scale}else{scale};
            let data=crate::write_block_step(h,2.*h,3.*h,&frame,p).unwrap();
            let mut model=crate::read_solids(&data,p).unwrap();
            let bodies:Vec<_>=model.bodies().collect();
            for body in bodies{
                for edge in model.body_edges(body).unwrap(){
                    for fin in model.edge(edge).unwrap().fins.clone(){
                        prop_assert!(rebuild(&mut model,fin).unwrap());
                        prop_assert!(!rebuild(&mut model,fin).unwrap());
                    }
                }
                prop_assert!(gensolid_check::check_body(&model,body,&Default::default()).unwrap().is_valid());
            }
        }
    }
}
