//! Select a simple exact carrier where possible, or compose a UV spline
//! with its support and retain this parameterization as a spatial curve.
//! No polygonal fit or interpolation is used to create an edge carrier.

pub(super) mod align;
mod bound;
use super::{Side, lookup};
pub(crate) use bound::spline as derivatives;
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Circle, Curve, Line, PairedTrace, ParamRange, Surface};
use gensolid_math::Interval as I;
use gensolid_math::{Frame, Point3, Sign, Vec3};
use parasolid_core::brep::BrepId;
use std::collections::BTreeMap;
use std::f64::consts::TAU;

pub(super) enum Support {
    Surface(Surface),
    Sweep(Curve, Vec3),
    Spin(Curve, Point3, Vec3),
}

fn rotate(point: Point3, origin: Point3, axis: Vec3, angle: f64) -> Point3 {
    let (s, c) = angle.sin_cos();
    let v = point - origin;
    origin + (v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1. - c)))
}

impl Support {
    fn point(&self, q: Point3) -> Result<Point3> {
        match self {
            Self::Surface(s) => eval(s, q),
            Self::Spin(c, o, k) => {
                let r = c.range();
                if !r.periodic && (q.x < r.lo || q.x > r.hi) {
                    return Err(Error::unimplemented(
                        "XT fin exceeds the spin profile domain",
                    ));
                }
                let point = rotate(c.eval(q.x).point, *o, *k, q.y);
                if !point.is_finite() {
                    return Err(Error::degenerate("nonfinite XT spin trace"));
                }
                Ok(point)
            }
            Self::Sweep(c, d) => {
                let range = c.range();
                if !range.periodic && (q.x < range.lo || q.x > range.hi) {
                    return Err(Error::unimplemented("XT fin exceeds sweep profile domain"));
                }
                let pt = c.eval(q.x).point + *d * q.y;
                if !pt.is_finite() {
                    return Err(Error::degenerate("nonfinite swept fin point"));
                }
                Ok(pt)
            }
        }
    }
}

fn eval(s: &Surface, q: Point3) -> Result<Point3> {
    let (u, v) = (q.x, q.y);
    let d = match s {
        Surface::Plane(s) => s.eval(u, v),
        Surface::Cylinder(s) => s.eval(u, v),
        Surface::Cone(s) => s.eval(u, v),
        Surface::Sphere(s) => s.eval(u, v),
        Surface::Torus(s) => s.eval(u, v),
        Surface::Spindle(s) => s.eval(u, v),
        Surface::BSurface(s) => s.eval(u, v),
        Surface::Offset(s) => s.eval(u, v),
        Surface::RollingBall(s) => s.eval(u, v),
        _ => return Err(Error::unimplemented("unsupported XT fin support surface")),
    };
    if !d.point.is_finite() {
        return Err(Error::parse("nonfinite XT fin lift"));
    }
    Ok(d.point)
}

struct Carrier {
    curve: Curve,
    range: ParamRange,
}

fn affine(c: &BCurve) -> bool {
    c.points().len() == 2
        && c.degree() == 1
        && c.weights().is_none_or(|w| w[0].to_bits() == w[1].to_bits())
}

fn spline(c: BCurve, p: &Precision) -> Result<Carrier> {
    require_continuity(&c)?;
    if affine(&c) {
        let (a, b) = (c.points()[0], c.points()[1]);
        return Ok(Carrier {
            curve: Curve::Line(Line::through(a, b, p)?),
            range: ParamRange::bounded(0., a.distance(b)),
        });
    }
    Ok(Carrier {
        range: c.range(),
        curve: Curve::BCurve(c),
    })
}

fn require_continuity(c: &BCurve) -> Result<()> {
    // No full knot breaks inside the trim. The two one-sided limits at a
    // subdivision point must refer to the same position.
    let r = c.range();
    if c.knots()
        .windows(c.degree() + 1)
        .any(|w| w[0] > r.lo && w[0] < r.hi && w[0] >= w[c.degree()])
    {
        return Err(Error::unimplemented("discontinuous XT fin spline"));
    }
    Ok(())
}

fn circle(
    center: Point3,
    normal: Vec3,
    start: Point3,
    delta: f64,
    p: &Precision,
) -> Result<Carrier> {
    let z = match I::point(delta).sign() {
        Some(Sign::Positive) => normal,
        Some(Sign::Negative) => -normal,
        _ => return Err(Error::degenerate("zero sweep in XT fin circle")),
    };
    let radial = start - center;
    let frame = Frame::new(center, z, radial, p)?;
    Ok(Carrier {
        curve: Curve::Circle(Circle::new(frame, radial.length(), p)?),
        range: ParamRange::bounded(0., delta.abs()),
    })
}

fn simple_lift(s: &Support, c: &BCurve, p: &Precision) -> Result<Option<Carrier>> {
    let pts = c.points();
    let a = pts[0];
    let b = pts[pts.len() - 1];
    // Equality of stored coordinates describes the spline representation.
    // A near-isoparameter is never snapped to an isoparameter.
    let bits = |x: f64| (x + 0.).to_bits(); // Canonicalize the sign of zero.
    let fixed_u = pts.iter().all(|v| bits(v.x) == bits(a.x));
    let fixed_v = pts.iter().all(|v| bits(v.y) == bits(a.y));
    if matches!(
        s,
        Support::Surface(Surface::Plane(_)) | Support::Sweep(Curve::Line(_), _)
    ) || (fixed_u
        && matches!(
            s,
            Support::Surface(Surface::Cylinder(_) | Surface::Cone(_)) | Support::Sweep(..)
        ))
    {
        let poles = pts
            .iter()
            .map(|&v| s.point(v))
            .collect::<Result<Vec<_>>>()?;
        return spline(
            BCurve::new(
                c.degree(),
                c.knots().to_vec(),
                poles,
                c.weights().map(<[f64]>::to_vec),
            )?,
            p,
        )
        .map(Some);
    }
    if !affine(c) || (!fixed_u && !fixed_v) {
        return Ok(None);
    }
    // An unwrapped interval can span two different knot ranges of
    // a periodic profile. Preserve the composition through the seam.
    if let Support::Spin(Curve::BCurve(profile), ..) | Support::Sweep(Curve::BCurve(profile), ..) =
        s
        && profile.range().periodic
        && (a.x.min(b.x) < profile.range().lo || a.x.max(b.x) > profile.range().hi)
    {
        return Ok(None);
    }
    let s = match s {
        Support::Spin(_, o, k) if fixed_u => {
            let start = s.point(a)?;
            let center = *o + *k * k.dot(start - *o);
            return circle(center, *k, start, b.y - a.y, p).map(Some);
        }
        Support::Spin(Curve::BCurve(profile), o, k) => {
            let section = super::restrict::trim(profile, [a.x.min(b.x), a.x.max(b.x)])?;
            let poles = section
                .points()
                .iter()
                .map(|&q| rotate(q, *o, *k, a.y))
                .collect();
            let mut lifted = BCurve::new(
                section.degree(),
                section.knots().to_vec(),
                poles,
                section.weights().map(<[f64]>::to_vec),
            )?;
            if (I::point(b.x) - I::point(a.x)).sign() == Some(Sign::Negative) {
                lifted = lifted.reversed()?;
            }
            return spline(lifted, p).map(Some);
        }
        Support::Spin(Curve::Line(_) | Curve::Ray(_), _, _) => {
            return spline(
                BCurve::new(1, c.knots().to_vec(), vec![s.point(a)?, s.point(b)?], None)?,
                p,
            )
            .map(Some);
        }
        Support::Spin(..) => return Ok(None),
        Support::Sweep(Curve::BCurve(profile), d) => {
            let section = super::restrict::trim(profile, [a.x.min(b.x), a.x.max(b.x)])?;
            let mut lifted = BCurve::new(
                section.degree(),
                section.knots().to_vec(),
                section.points().iter().map(|&q| q + *d * a.y).collect(),
                section.weights().map(<[f64]>::to_vec),
            )?;
            if (I::point(b.x) - I::point(a.x)).sign() == Some(Sign::Negative) {
                lifted = lifted.reversed()?;
            }
            return spline(lifted, p).map(Some);
        }
        Support::Sweep(Curve::Circle(arc), d) => {
            let f = arc.frame();
            return circle(f.origin() + *d * a.y, f.z(), s.point(a)?, b.x - a.x, p).map(Some);
        }
        Support::Sweep(..) => return Ok(None),
        Support::Surface(surface) => surface,
    };
    if let Surface::BSurface(bs) = s {
        let (fixed, lo, hi) = if fixed_u {
            (a.x, a.y, b.y)
        } else {
            (a.y, a.x, b.x)
        };
        let iso = bs.iso_curve(fixed_u, fixed)?;
        if lo.min(hi) < iso.range().lo || lo.max(hi) > iso.range().hi {
            if iso.range().periodic {
                return Ok(None);
            }
            return Err(Error::unimplemented(
                "XT fin isoparameter outside spline domain",
            ));
        }
        let mut trimmed = super::restrict::trim(&iso, [lo.min(hi), lo.max(hi)])?;
        if (I::point(hi) - I::point(lo)).sign() == Some(Sign::Negative) {
            trimmed = trimmed.reversed()?;
        }
        return spline(trimmed, p).map(Some);
    }
    let start = eval(s, a)?;
    if fixed_v {
        let (frame, z) = match s {
            Surface::Cylinder(s) => (s.frame(), a.y),
            Surface::Cone(s) => (s.frame(), a.y),
            Surface::Sphere(s) => (s.frame(), s.radius() * a.y.sin()),
            Surface::Torus(s) => (s.frame(), s.radii().1 * a.y.sin()),
            _ => return Ok(None),
        };
        return circle(
            frame.origin() + frame.z() * z,
            frame.z(),
            start,
            b.x - a.x,
            p,
        )
        .map(Some);
    }
    let (frame, major) = match s {
        Surface::Sphere(s) => (s.frame(), 0.),
        Surface::Torus(s) => (s.frame(), s.radii().0),
        _ => return Ok(None),
    };
    let radial = frame.x() * a.x.cos() + frame.y() * a.x.sin();
    circle(
        frame.origin() + radial * major,
        radial.cross(frame.z()),
        start,
        b.y - a.y,
        p,
    )
    .map(Some)
}

pub(super) fn trace(s: &Support, c: &BCurve, p: &Precision) -> Result<gensolid_geom::SurfaceTrace> {
    require_continuity(c)?;
    let trace = match s {
        Support::Surface(surface) => gensolid_geom::SurfaceTrace::new(surface, c.clone())?,
        Support::Spin(profile, origin, axis) => {
            gensolid_geom::SurfaceTrace::spun(profile, *origin, *axis, c.clone(), p)?
        }
        Support::Sweep(profile, axis) => {
            gensolid_geom::SurfaceTrace::swept(profile, *axis, c.clone())?
        }
    };
    Ok(trace)
}

fn lift(s: &Support, c: &BCurve, p: &Precision) -> Result<Carrier> {
    if let Some(result) = simple_lift(s, c, p)? {
        return Ok(result);
    }
    let trace = trace(s, c, p)?;
    Ok(Carrier {
        range: c.range(),
        curve: Curve::SurfaceTrace(Box::new(trace)),
    })
}

// An interior control point can be outside a patch even when the complete
// UV trace is in its domain. Subdivide just those basis functions. A
// degree-fold knot fixes the actual position, so there is nothing more to
// gain once the interior knots of a pole's support all coincide.
pub(super) fn tighten_hull(
    c: &mut BCurve,
    u: ParamRange,
    v: ParamRange,
    p: &Precision,
) -> Result<()> {
    let d = c.degree();
    if d < 2 {
        return Ok(());
    }
    let periodic = c.range().periodic;
    let outside = |x: f64, r: ParamRange| !r.periodic && (x < r.lo || x > r.hi);
    for _ in 0..128 {
        let knots = c.knots();
        let Some((a, b)) = c.points().iter().enumerate().find_map(|(i, q)| {
            let (a, b) = (knots[i + 1], knots[i + d]);
            ((outside(q.x, u) || outside(q.y, v)) && a < b).then_some((a, b))
        }) else {
            break;
        };
        let m = a.midpoint(b);
        if !(a < m && m < b) {
            break;
        }
        let n = knots.partition_point(|&x| x <= m) - knots.partition_point(|&x| x < m);
        if n >= d {
            break;
        }
        *c = c.insert_knots(&vec![m; d - n])?;
    }
    if periodic && !c.range().periodic {
        *c = c.clone().into_periodic(p)?;
    }
    Ok(())
}

// Decimal XT limits can also differ from knot limits by rounding. The
// support's two parameters can have very different units and spans. Use
// the actual spatial derivative bounds to decide solver accuracy and
// charge the entire displacement to the edge, never increasing its radius.
fn reconcile_domain(s: &Support, uv: &mut BCurve, p: &Precision) -> Result<f64> {
    let (u, v) = match s {
        Support::Spin(c @ (Curve::ConicArc(_) | Curve::Ray(_)), ..) => {
            (c.range(), ParamRange::FULL_TURN)
        }
        Support::Surface(Surface::Spindle(s)) => (ParamRange::FULL_TURN, s.meridian_range()),
        Support::Sweep(Curve::BCurve(c), _) | Support::Spin(Curve::BCurve(c), ..) => {
            (c.range(), ParamRange::UNBOUNDED)
        }
        Support::Surface(Surface::BSurface(patch)) => patch.ranges(),
        Support::Surface(Surface::Offset(patch)) => patch.ranges(),
        Support::Surface(Surface::RollingBall(ball)) => ball.ranges(),
        Support::Surface(Surface::Sphere(_)) => {
            let pole = std::f64::consts::FRAC_PI_2;
            (ParamRange::FULL_TURN, ParamRange::bounded(-pole, pole))
        }
        _ => return Ok(0.),
    };
    tighten_hull(uv, u, v, p)?;
    let clamp = |x: f64, r: ParamRange| if r.periodic { x } else { r.normalize(x) };
    let mut shifts = [0.0_f64; 2];
    for q in uv.points() {
        for (axis, (x, r)) in [(q.x, u), (q.y, v)].into_iter().enumerate() {
            let y = clamp(x, r);
            if x.to_bits() != y.to_bits() {
                shifts[axis] = shifts[axis].max(magnitude(I::point(x) - I::point(y)));
            }
        }
    }
    if shifts.iter().all(|&delta| delta <= 0.) {
        return Ok(0.);
    }
    let poles = uv
        .points()
        .iter()
        .map(|q| Point3::new(clamp(q.x, u), clamp(q.y, v), q.z))
        .collect();
    let mut fixed = BCurve::new(
        uv.degree(),
        uv.knots().to_vec(),
        poles,
        uv.weights().map(<[f64]>::to_vec),
    )?;
    if uv.range().periodic {
        fixed = fixed.into_periodic(p)?;
    }
    // Positive rational basis functions form a partition of unity.
    // Both UV coordinate shifts are bounded by the largest moved pole.
    let [du, dv, ..] = bound::bounds(s, &fixed)?;
    let error = (I::point(du) * I::point(shifts[0]) + I::point(dv) * I::point(shifts[1])).hi();
    if !error.is_finite() || error > p.solver() {
        return Err(Error::unimplemented(match s {
            Support::Sweep(..) => "XT fin exceeds sweep profile domain",
            Support::Spin(..) => "XT fin exceeds the spin profile domain",
            Support::Surface(Surface::Sphere(_)) => "XT fin exceeds sphere latitude range",
            _ => "XT fin leaves the spline support domain",
        }));
    }
    *uv = fixed;
    Ok(error)
}

// A full isocurve can close through a periodic support even when its
// two UV endpoints differ by a full parameter period.
fn full_iso(s: &Support, c: &BCurve, p: &Precision) -> bool {
    let Support::Surface(Surface::BSurface(bs)) = s else {
        return false;
    };
    if !affine(c) {
        return false;
    }
    let (u, v) = bs.ranges();
    let (a, b) = (c.points()[0], c.points()[1]);
    let complete = |r: ParamRange, d: f64| {
        r.periodic
            && magnitude(I::point(d.abs()) - (I::point(r.hi) - I::point(r.lo)))
                <= p.angular() * (r.hi - r.lo)
    };
    (super::restrict::same(a.x, b.x) && complete(v, b.y - a.y))
        || (super::restrict::same(a.y, b.y) && complete(u, b.x - a.x))
}
pub(super) fn has_full_circle(
    sides: &[Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    p: &Precision,
) -> bool {
    sides.iter().any(|side| {
        surfaces.get(&side.surface).is_some_and(|s| {
            matches!(simple_lift(s,&side.uv,p),Ok(Some(Carrier{curve:Curve::Circle(_),range}))
            if magnitude(I::point(range.hi)-I::point(TAU))<=p.angular())
        })
    })
}

pub(super) fn carrier(
    sides: &[Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    ring: bool,
    tol: f64,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    select(sides, surfaces, ring, tol, p, Choice::Single)
}

#[derive(Clone, Copy, PartialEq)]
enum Choice {
    Single,
    Center,
}

fn select(
    sides: &[Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    ring: bool,
    tol: f64,
    p: &Precision,
    choice: Choice,
) -> Result<(Curve, ParamRange)> {
    let mut candidates = Vec::new();
    let mut budget = tol;
    for side in sides {
        let s = lookup(surfaces, side.surface)?;
        require_continuity(&side.uv)?;
        let seam = bound::seam_cost(s, &side.uv, p)?;
        if seam > 0. {
            budget = (I::point(budget) - I::point(seam)).lo();
            if budget <= 0. {
                return Err(Error::unimplemented("XT fin has no seam allowance"));
            }
        }
        let r = side.uv.range();
        for (t, point) in [r.lo, r.hi].into_iter().zip(side.endpoints) {
            if !point.is_finite() || s.point(side.uv.eval(t).point)?.distance(point) > tol {
                return Err(Error::unimplemented(
                    "XT fin lift disagrees with the stored trim endpoint",
                ));
            }
        }
        let mut candidate = lift(s, &side.uv, p)?;
        if let Curve::Circle(circle) = &candidate.curve {
            let span = candidate.range.hi;
            if (ring && magnitude(I::point(span) - I::point(TAU)) > p.angular())
                || (!ring && span > TAU)
            {
                return Err(Error::unimplemented("inconsistent XT fin circle span"));
            }
            if ring {
                // XT may spell one turn a few ULPs either side of TAU.
                // Account for this change for each circle before either
                // is used as a carrier or as part of a centre curve.
                let delta = magnitude(I::point(span) - I::point(TAU));
                budget = (I::point(budget) - I::point(circle.radius()) * I::point(delta)).lo();
                if budget <= 0. {
                    return Err(Error::unimplemented("inconsistent XT fin ring period"));
                }
                candidate.range = ParamRange::FULL_TURN;
            }
        }
        candidates.push(candidate);
    }
    // Simpler carriers may have a cheaper, analytic inverse. If neither
    // side has such a representation, retain the first UV composition.
    let which = if ring {
        candidates
            .iter()
            .position(|c| matches!(c.curve, Curve::Circle(_)))
            .or_else(|| sides.iter().position(|side| side.uv.range().periodic))
            .or_else(|| {
                sides.iter().position(|side| {
                    surfaces
                        .get(&side.surface)
                        .is_some_and(|s| full_iso(s, &side.uv, p))
                })
            })
            .ok_or_else(|| Error::unimplemented("no complete period for XT fin ring"))?
    } else {
        candidates
            .iter()
            .position(|c| !matches!(c.curve, Curve::SurfaceTrace(_)))
            .unwrap_or(0)
    };
    let reference = &candidates[which];
    let trace = |j: usize| -> Result<Trace<'_>> {
        let candidate = &candidates[j];
        if !matches!(candidate.curve, Curve::SurfaceTrace(_)) {
            return Ok(Trace::Spatial(candidate));
        }
        let support = lookup(surfaces, sides[j].surface)?;
        let c = &sides[j].uv;
        Ok(Trace::Parametric(support, c, bound::bounds(support, c)?))
    };
    let x = trace(which)?;
    let y = trace(1 - which)?;
    if choice == Choice::Center {
        // Only independent trims of a tolerant edge reach this path. The
        // source has no shared 3D curve. Keep both exact lifts, giving each
        // its own original tube around their pointwise midline.
        check_pair(x, y, budget, choice, p)?;
        let [a, b]: [Carrier; 2] = candidates
            .try_into()
            .map_err(|_| Error::internal("missing XT fin carrier"))?;
        let mut c = PairedTrace::new(a.curve, a.range, b.curve, b.range)?;
        if ring {
            c = c.into_periodic(p)?;
        }
        let r = c.range();
        return Ok((Curve::PairedTrace(Box::new(c)), r));
    }
    let mut range = reference.range;
    check_pair(x, y, budget, choice, p)?;
    let mut curve = candidates.swap_remove(which).curve;
    if ring
        && !range.periodic
        && let Curve::BCurve(c) = curve
    {
        // An exact plane or generator lift retains the UV period and
        // may only repeat when the spatial seam also closes.
        curve = Curve::BCurve(c.into_periodic(p)?);
        range = curve.range();
    }
    Ok((curve, range))
}

#[derive(Clone, Copy)]
enum Trace<'a> {
    Spatial(&'a Carrier),
    Parametric(&'a Support, &'a BCurve, bound::Bounds),
}

struct Enclosure {
    ends: [Point3; 2],
    error: f64,
}

fn magnitude(v: I) -> f64 {
    v.lo().abs().max(v.hi().abs())
}
pub(super) fn inv(x: I) -> Result<I> {
    if x.sign() != Some(Sign::Positive) {
        return Err(Error::degenerate("nonpositive XT fin domain width"));
    }
    I::new((1. / x.hi()).next_down(), (1. / x.lo()).next_up())
        .ok_or_else(|| Error::degenerate("unbounded XT fin quotient"))
}
fn coordinates(p: Point3) -> [I; 3] {
    [p.x, p.y, p.z].map(I::point)
}
fn distance(a: Point3, b: Point3) -> f64 {
    coordinates(a)
        .into_iter()
        .zip(coordinates(b))
        .fold(I::point(0.), |sum, (x, y)| sum + (x - y).sqr())
        .hi()
        .sqrt()
        .next_up()
}

/// The Greville abscissae reproduce the affine parameter in the polynomial
/// basis. For rational weights add the maximum change in barycentric position
/// caused by weighting. Subdivision contracts both terms.
fn chord_error(c: &BCurve) -> Result<Vec3> {
    let pts = c.points();
    let (a, b) = (coordinates(pts[0]), coordinates(pts[pts.len() - 1]));
    let d = c.degree();
    let knots = c.knots();
    let r = c.range();
    let mut max = [0f64; 3];
    let origin = I::point(r.lo);
    let scale = inv((I::point(r.hi) - origin) * I::point(d as f64))?;
    for (i, &q) in pts.iter().enumerate() {
        let g = knots[i + 1..=i + d]
            .iter()
            .fold(I::point(0.), |sum, &v| sum + (I::point(v) - origin))
            * scale;
        for (k, v) in coordinates(q).into_iter().enumerate() {
            max[k] = max[k].max(magnitude((v - a[k]) - (b[k] - a[k]) * g));
        }
    }
    if let Some(w) = c.weights() {
        let lo = w.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = w.iter().copied().fold(0., f64::max);
        let f = (I::point(hi) - I::point(lo)) * inv(I::point(lo))?;
        for k in 0..3 {
            max[k] = (max[k] + magnitude((b[k] - a[k]) * f)).next_up();
        }
    }
    let max = Vec3::new(max[0], max[1], max[2]);
    if !max.is_finite() {
        return Err(Error::degenerate("nonfinite XT PCurve bound"));
    }
    Ok(max)
}

/// Along a straight UV segment, the departure from its chord is bounded
/// by sup |S''|/8. Add the two first-derivative terms for the departure
/// of the actual UV spline from the straight UV segment.
fn lifted_error(s: &Support, bounds: bound::Bounds, c: &BCurve) -> Result<f64> {
    let q = c.points();
    let e = chord_error(c)?;
    let u = I::point(magnitude(I::point(q[q.len() - 1].x) - I::point(q[0].x)));
    let v = I::point(magnitude(I::point(q[q.len() - 1].y) - I::point(q[0].y)));
    let [ru, rv, uu, uv, vv] = bounds;
    let bend =
        I::point(uu) * u.sqr() + I::point(2.) * I::point(uv) * u * v + I::point(vv) * v.sqr();
    let estimate = if bound::crosses_join(s, c) {
        // Across a crease bound the chord error by Lipschitz continuity:
        // (1-t)|f(t)-f(0)|+t|f(t)-f(1)| <= 2t(1-t)*L <= L/2.
        (I::point(ru) * u + I::point(rv) * v) * I::point(0.5)
    } else {
        bend * I::point(0.125)
    };
    Ok((I::point(ru) * I::point(e.x) + I::point(rv) * I::point(e.y) + estimate).hi())
}

impl Trace<'_> {
    fn enclose(self, a: f64, b: f64) -> Result<Enclosure> {
        let r = match self {
            Self::Spatial(c) => c.range,
            Self::Parametric(_, q, _) => q.range(),
        };
        let at = |x: f64| {
            if x >= 1. {
                r.hi
            } else {
                r.lo + (r.hi - r.lo) * x
            }
        };
        let (l, h) = (at(a), at(b));
        let interval = [l, h];
        let (ends, error) = match self {
            Self::Spatial(c) => {
                let e = match &c.curve {
                    Curve::Line(_) => 0.,
                    Curve::Circle(c) => {
                        (I::point(c.radius()) * (I::point(h) - I::point(l)).sqr() * I::point(0.125))
                            .hi()
                    }
                    Curve::BCurve(c) => {
                        let d = chord_error(&super::restrict::trim(c, interval)?)?;
                        (I::point(d.x).sqr() + I::point(d.y).sqr() + I::point(d.z).sqr())
                            .hi()
                            .sqrt()
                    }
                    _ => return Err(Error::unimplemented("unsupported XT fin carrier bound")),
                };
                ([c.curve.eval(l).point, c.curve.eval(h).point], e)
            }
            Self::Parametric(s, c, bounds) => {
                let segment = super::restrict::trim(c, interval)?;
                (
                    [s.point(c.eval(l).point)?, s.point(c.eval(h).point)?],
                    lifted_error(s, bounds, &segment)?,
                )
            }
        };
        if !ends.iter().all(|q| q.is_finite()) || !error.is_finite() {
            return Err(Error::degenerate("nonfinite XT fin trace"));
        }
        Ok(Enclosure {
            ends,
            error: error.next_up(),
        })
    }
}

impl Choice {
    // For C=(A+B)/2 the two offsets are opposite, each exactly half
    // the separation. This applies to the chord and the two chord-error
    // remainders together. Enclose rounding of the spatial midpoint too.
    fn offset(self, separation: f64, rounding: f64) -> f64 {
        match self {
            Self::Single => separation,
            Self::Center => (I::point(separation) * I::point(0.5) + I::point(rounding)).hi(),
        }
    }
}

fn check_pair(a: Trace<'_>, b: Trace<'_>, tol: f64, choice: Choice, p: &Precision) -> Result<()> {
    // Two concentric parameterizations need not have the same angular
    // origin. Bound the constant, cosine and sine coefficients and use
    // the circular speed for any difference in the transmitted spans.
    if choice == Choice::Single
        && let (Trace::Spatial(x), Trace::Spatial(y)) = (a, b)
        && let (Curve::Circle(xc), Curve::Circle(yc)) = (&x.curve, &y.curve)
    {
        let (f, g) = (xc.frame(), yc.frame());
        let coefficient = |u: Vec3, v: Vec3| {
            [(u.x, v.x), (u.y, v.y), (u.z, v.z)]
                .into_iter()
                .fold(I::point(0.), |sum, (s, t)| {
                    sum + (I::point(s) * I::point(xc.radius())
                        - I::point(t) * I::point(yc.radius()))
                    .sqr()
                })
                .hi()
                .sqrt()
                .next_up()
        };
        let delta = magnitude(I::point(x.range.hi) - I::point(y.range.hi));
        let bound = I::point(distance(f.origin(), g.origin()))
            + I::point(coefficient(f.x(), g.x()))
            + I::point(coefficient(f.y(), g.y()))
            + I::point(delta) * I::point(yc.radius());
        if bound.hi() <= tol {
            return Ok(());
        }
    }
    let mut stack = vec![(0., 1.)];
    let mut budget = if choice == Choice::Center {
        32768usize
    } else {
        8192
    };
    let mut aligned = false;
    while let Some((lo, hi)) = stack.pop() {
        let x = a.enclose(lo, hi)?;
        let y = b.enclose(lo, hi)?;
        let worst = x
            .ends
            .iter()
            .zip(y.ends)
            .map(|(u, v)| distance(*u, v))
            .fold(0., f64::max);
        let rounding = if choice == Choice::Center {
            let max = x
                .ends
                .iter()
                .chain(&y.ends)
                .flat_map(|q| [q.x.abs(), q.y.abs(), q.z.abs()])
                .fold(0., f64::max);
            let bound = (max + x.error.max(y.error)).next_up();
            (bound.next_up() - bound) * 2.
        } else {
            0.
        };
        if choice.offset(worst, rounding) > tol {
            return Err(Error::unimplemented(align::MISMATCH));
        }
        let limit = ((worst + x.error).next_up() + y.error).next_up();
        if choice.offset(limit, rounding) <= tol {
            if choice == Choice::Center {
                // Require resolved motion in a common direction. In
                // particular, two opposite or collapsed trims cannot be
                // turned into a zero-length edge even inside a wide tube.
                let u = x.ends[1] - x.ends[0];
                let v = y.ends[1] - y.ends[0];
                let dot = I::point(u.x) * I::point(v.x)
                    + I::point(u.y) * I::point(v.y)
                    + I::point(u.z) * I::point(v.z);
                if dot.sign() == Some(Sign::Negative) {
                    return Err(Error::unimplemented("opposing XT fin directions"));
                }
                aligned |=
                    (dot - I::point(p.degenerate_length()).sqr()).sign() == Some(Sign::Positive);
            }
            continue;
        }
        let m = (lo + hi) * 0.5;
        if budget == 0 || m <= lo || m >= hi {
            return Err(Error::unimplemented(align::UNRESOLVED));
        }
        budget -= 1;
        stack.extend([(lo, m), (m, hi)]);
    }
    if choice == Choice::Center && !aligned {
        return Err(Error::unimplemented("unresolved XT fin directions"));
    }
    Ok(())
}
