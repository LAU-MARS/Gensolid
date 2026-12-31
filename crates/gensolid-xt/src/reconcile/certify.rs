//! Full-span edge incidence from the chord error bound on a twice
//! differentiable map, or its Lipschitz bound across repeated knots.
use super::{
    Curve, CurveId, I, ParamRange, Point3, Precision, Result, Surface, SurfaceId, norm,
    strictly_less, unresolved,
};
use crate::fins::derivatives;
use gensolid_geom::{GeomStore, SurfaceProjection};

fn witness_near(
    g: &GeomStore,
    sid: SurfaceId,
    query: Point3,
    a: SurfaceProjection,
    b: SurfaceProjection,
    p: &Precision,
) -> Option<SurfaceProjection> {
    let (ur, vr) = g.surface_ranges(sid).ok()?;
    let mut q = a;
    q.u = a.u.midpoint(b.u);
    q.v = a.v.midpoint(b.v);
    for _ in 0..8 {
        let z = g.eval_surface(sid, q.u, q.v).ok()?;
        q.point = z.point;
        q.distance = query.distance(q.point);
        let r = query - z.point;
        let (su, sv) = (z.du.length(), z.dv.length());
        let u = z.du.normalized(0.)?;
        let v = z.dv.normalized(0.)?;
        let (gu, gv) = (u.dot(r), v.dot(r));
        if gu.abs().max(gv.abs()) <= p.solver() {
            return Some(q);
        }
        let c = u.dot(v);
        let det = 1. - c * c;
        if det <= p.angular() {
            return None;
        }
        q.u = ur.normalize(q.u + (gu - c * gv) / (det * su));
        q.v = vr.normalize(q.v + (gv - c * gu) / (det * sv));
    }
    None
}

fn crosses(knots: &[f64], degree: usize, a: f64, b: f64) -> bool {
    let i = knots.partition_point(|&k| k <= a.min(b));
    let j = knots.partition_point(|&k| k < a.max(b));
    i < j
        && knots[i..j]
            .windows(degree)
            .any(|w| (w[0] + 0.).to_bits() == (w[degree - 1] + 0.).to_bits())
}

fn curve(c: &Curve) -> Result<(f64, f64)> {
    match c {
        Curve::Line(_) => Ok((1., 0.)),
        Curve::Circle(a) => Ok((a.radius(), a.radius())),
        Curve::Ellipse(a) => Ok((a.radii().0, a.radii().0)),
        Curve::BCurve(b) => {
            let v = derivatives(
                b.points(),
                b.weights(),
                [b.points().len(), 1],
                [b.degree(), 0],
                [b.knots(), &[]],
            )?;
            Ok((v[0], v[2]))
        }
        _ => Err(unresolved()),
    }
}

// First and second partial bounds. For a cone only its angular second
// partial depends on the axial parameter; include both segment limits.
fn surface(g: &GeomStore, s: &Surface) -> Result<[f64; 5]> {
    match s {
        Surface::Plane(_) => Ok([1., 1., 0., 0., 0.]),
        Surface::Cylinder(c) => Ok([c.radius(), 1., c.radius(), 0., 0.]),
        Surface::Sphere(c) => Ok([c.radius(); 5]),
        Surface::Cone(c) => Ok([0., 0., 0., c.shape().1.tan().abs().next_up(), 0.]),
        Surface::Torus(c) => {
            let (r, t) = c.radii();
            Ok([(r + t).next_up(), t, (r + t).next_up(), t, t])
        }
        Surface::Spindle(c) => {
            // The meridian centre can be negative, and the polar
            // limits bound v. Only the longitude is periodic.
            let (r, t) = c.radii();
            let reach = (r.abs() + t).next_up();
            Ok([reach, t, reach, t, t])
        }
        Surface::BSurface(s) => {
            let (a, b) = s.counts();
            let (du, dv) = s.degrees();
            let (u, v) = s.knots();
            derivatives(s.points(), s.weights(), [a, b], [du, dv], [u, v])
        }
        Surface::Swept(s) => {
            let (a, b) = curve(g.curve(s.profile)?)?;
            Ok([a, 1., b, 0., 0.])
        }
        Surface::Spun(s) => {
            // S(u,v) = O + R(v)(C(u) - O). One angular derivative is
            // a cross product with the unit axis. Bound the lever arm
            // by convexity for a positive-weight spline profile.
            let profile = g.curve(s.profile)?;
            let (speed, bend) = curve(profile)?;
            let reach = match profile {
                Curve::BCurve(c) => c
                    .points()
                    .iter()
                    .map(|&q| norm(q, s.axis_origin))
                    .fold(0., f64::max),
                Curve::Circle(c) => {
                    (norm(c.frame().origin(), s.axis_origin) + c.radius()).next_up()
                }
                Curve::Ellipse(e) => {
                    (norm(e.frame().origin(), s.axis_origin) + e.radii().0).next_up()
                }
                _ => return Err(unresolved()),
            };
            Ok([speed, reach, bend, speed, reach])
        }
        _ => Err(unresolved()),
    }
}

fn abs(x: I) -> f64 {
    x.lo().abs().max(x.hi().abs())
}

fn lift_bound(
    g: &GeomStore,
    s: &Surface,
    deriv: [f64; 5],
    mut a: SurfaceProjection,
    mut b: SurfaceProjection,
) -> Result<f64> {
    let [su, sv, mut uu, uv, vv] = deriv;
    // Join spline witnesses within a single, unwrapped knot domain.
    // In particular a parameter at the upper periodic limit evaluates
    // at the lower limit. Its raw UV value could hide a seam jump.
    match s {
        Surface::BSurface(patch) => {
            let (u, v) = patch.ranges();
            for q in [&mut a, &mut b] {
                q.u = u.normalize(q.u);
                q.v = v.normalize(q.v);
            }
        }
        Surface::Swept(gensolid_geom::Swept { profile, .. })
        | Surface::Spun(gensolid_geom::Spun { profile, .. }) => {
            if let Curve::BCurve(c) = g.curve(*profile)? {
                a.u = c.range().normalize(a.u);
                b.u = c.range().normalize(b.u);
            }
        }
        _ => {}
    }
    let mut du = abs(I::point(b.u) - I::point(a.u));
    let mut dv = abs(I::point(b.v) - I::point(a.v));
    let angle = |lo: f64, hi: f64| -> Result<f64> {
        let tau = std::f64::consts::TAU;
        let period = I::new(tau.next_down(), tau.next_up()).ok_or_else(unresolved)?;
        let width = I::point(lo.max(hi)) - I::point(lo.min(hi));
        Ok(width.hi().min(abs(period - width)))
    };
    if matches!(
        s,
        Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::Spindle(_)
    ) {
        du = angle(a.u, b.u)?;
    }
    if matches!(s, Surface::Torus(_) | Surface::Spun(_)) {
        dv = angle(a.v, b.v)?;
    }
    if let Surface::Cone(c) = s {
        let (r, angle) = c.shape();
        let radial = |v| abs(I::point(r) + I::point(v) * I::point(angle.tan()));
        uu = radial(a.v).max(radial(b.v));
    }
    let crease = match s {
        Surface::BSurface(bs) => {
            let (u, v) = bs.knots();
            let (p, q) = bs.degrees();
            crosses(u, p, a.u, b.u) || crosses(v, q, a.v, b.v)
        }
        Surface::Swept(gensolid_geom::Swept { profile, .. })
        | Surface::Spun(gensolid_geom::Spun { profile, .. }) => {
            matches!(g.curve(*profile)?,Curve::BCurve(bc) if crosses(bc.knots(),bc.degree(),a.u,b.u))
        }
        _ => false,
    };
    let (u, v) = (I::point(du), I::point(dv));
    if crease {
        Ok(((I::point(su) * u + I::point(sv) * v) * I::point(0.5)).hi())
    } else {
        Ok(((I::point(uu) * u.sqr()
            + I::point(2.) * I::point(uv) * u * v
            + I::point(vv) * v.sqr())
            * I::point(0.125))
        .hi())
    }
}

pub(super) fn whole(
    g: &GeomStore,
    cid: CurveId,
    r: ParamRange,
    sid: SurfaceId,
    radius: f64,
    p: &Precision,
) -> Result<()> {
    let c = g.curve(cid)?;
    let s = g.surface(sid)?;
    let (speed, bend) = curve(c)?;
    let deriv = surface(g, s)?;
    let witness = |t: f64, near: Option<(SurfaceProjection, SurfaceProjection)>| {
        let point = c.eval(t).point;
        let q = if let Some((a, b)) = near
            && matches!(
                s,
                Surface::BSurface(_) | Surface::Swept(_) | Surface::Spun(_)
            )
            && let Some(candidate) = witness_near(g, sid, point, a, b, p)
            && candidate.distance < radius
        {
            candidate
        } else {
            g.project_to_surface(sid, point, p)?
        };
        let residual = norm(q.point, point);
        if !strictly_less(residual, radius) {
            return Err(unresolved());
        }
        Ok((q, residual))
    };
    let mut stack = vec![(r.lo, witness(r.lo, None)?, r.hi, witness(r.hi, None)?)];
    let mut budget = 32768;
    while let Some((lo, (a, x), hi, (b, y))) = stack.pop() {
        let h = I::point(hi) - I::point(lo);
        let ce = if matches!(c,Curve::BCurve(bc) if crosses(bc.knots(),bc.degree(),lo,hi)) {
            I::point(speed) * h * I::point(0.5)
        } else {
            I::point(bend) * h.sqr() * I::point(0.125)
        };
        let se = lift_bound(g, s, deriv, a, b)?;
        if strictly_less((I::point(x.max(y)) + ce + I::point(se)).hi(), radius) {
            continue;
        }
        let mid = lo.midpoint(hi);
        if budget == 0 || !strictly_less(lo, mid) || !strictly_less(mid, hi) {
            return Err(unresolved());
        }
        budget -= 1;
        let w = witness(mid, Some((a, b)))?;
        stack.extend([(mid, w, hi, (b, y)), (lo, (a, x), mid, w)]);
    }
    Ok(())
}
