//! Enclose all first and second derivatives on the natural spine chart.
//! Windows cover the entire parameter range. A zero denominator, parallel
//! contacts or an unsupported spine leave the trace unverified.
use super::super::{Path, Radial, Support};
use super::{I, Sign, Vector as V, cross, dot, unsupported, vector};
use gensolid_core::Result;
use gensolid_math::Point3;

type Motion = [V; 3];

fn add(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k] + b[k])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|k| a[k] - b[k])
}
fn scale(x: V, t: I) -> V {
    x.map(|q| q * t)
}
fn length(v: V) -> Option<I> {
    let n = v[0].sqr() + v[1].sqr() + v[2].sqr();
    I::new(
        n.lo().max(0.).sqrt().next_down().max(0.),
        n.hi().sqrt().next_up(),
    )
}
fn inverse(x: I) -> Option<I> {
    if x.sign() != Some(Sign::Positive) {
        return None;
    }
    I::new((1. / x.hi()).next_down(), (1. / x.lo()).next_up())
}

// Jet of q and |q|, from q = u |q|. Orthogonality dot(u',u) = 0
// removes u'' from the second derivative of the length.
fn normalize([q, d, dd]: Motion) -> Option<(Motion, [I; 3])> {
    let h = length(q)?;
    // Split broad enclosures before using h in successive quotients.
    // This only controls the tightness of the bound; a positive lower
    // endpoint is always required by inverse.
    if h.width() * 8. > h.lo() {
        return None;
    }
    let inv = inverse(h)?;
    let u = scale(q, inv);
    let dh = dot(u, d);
    let du = scale(sub(d, scale(u, dh)), inv);
    let ddh = dot(u, dd) + dot(du, d);
    let ddu = scale(
        sub(sub(dd, scale(u, ddh)), scale(du, I::point(2.) * dh)),
        inv,
    );
    Some(([u, du, ddu], [h, dh, ddh]))
}

// Homogeneous quadratic. on_cone_plane already checks the knot vector,
// control count and positive weights. Re-centre at the first pole.
fn conic(c: &crate::BCurve, t: I) -> Option<Motion> {
    let [p0, p1, p2] = *c.points() else {
        return None;
    };
    let i = I::point;
    let (s, two) = (i(1.) - t, i(2.));
    let w = c.weights().unwrap_or(&[1.; 3]);
    let [a, b, c] = [w[0], w[1], w[2]].map(i);

    let dh = two * ((b - a) * s + (c - b) * t);
    let ddh = two * (a - two * b + c);
    let p = |q| vector(q - Point3::ORIGIN);
    let base = p(p0);
    let x = scale(sub(p(p1), base), b);
    let y = scale(sub(p(p2), base), c);
    // Restrict the homogeneous polynomial to the window by blossoming.
    // Its positive denominator and the three dehomogenized poles give
    // independent convex hulls, even near a small cone radius.
    let pole = |l: I, r: I| {
        let (u, v) = (i(1.) - l, i(1.) - r);
        let m = u * r + v * l;
        let h = a * u * v + b * m + c * l * r;
        let q = scale(add(scale(x, m), scale(y, l * r)), inverse(h)?);
        Some((q, h))
    };
    let (l, r) = (i(t.lo()), i(t.hi()));
    let [(q0, h0), (q1, h1), (q2, h2)] = [pole(l, l)?, pole(l, r)?, pole(r, r)?];
    let q = std::array::from_fn(|k| q0[k].hull(q1[k]).hull(q2[k]));
    let inv = inverse(h0.hull(h1).hull(h2))?;
    let d = scale(add(scale(x, s - t), scale(y, t)), two);
    let dd = scale(sub(y, scale(x, two)), two);
    let velocity = scale(sub(d, scale(q, dh)), inv);
    let acceleration = scale(sub(sub(dd, scale(q, ddh)), scale(velocity, two * dh)), inv);
    Some([add(base, q), velocity, acceleration])
}

fn contact(k: &Radial, mut center: Motion) -> Option<Motion> {
    let i = I::point;
    let sign = i(-k.offset.signum());
    let zero = [i(0.); 3];
    let (origin, axis, divisor) = match k.support {
        Support::Plane(p) => return Some([scale(vector(p.frame().z()), sign), zero, zero]),
        Support::Cylinder(c) => (
            c.frame().origin(),
            c.frame().z(),
            Some(c.radius() + k.offset),
        ),
        Support::Line(l) => (l.origin(), l.direction(), Some(k.offset)),
        Support::Cone(c) => (c.frame().origin(), c.frame().z(), None),
        Support::Torus(t) => (t.frame().origin(), t.frame().z(), None),
        _ => return None,
    };
    let z = vector(axis);
    center[0] = sub(center[0], vector(origin - Point3::ORIGIN));
    let radial = center.map(|q| sub(q, scale(z, dot(q, z))));
    if let Some(r) = divisor {
        let factor = sign * inverse(i(r))?;
        return Some(radial.map(|v| scale(v, factor)));
    }
    if let Support::Torus(t) = k.support {
        let (a, b) = t.radii();
        let (unit, _) = normalize(radial)?;
        let factor = sign * inverse(i(b + k.offset))?;
        return Some(std::array::from_fn(|j| {
            scale(sub(center[j], scale(unit[j], i(a))), factor)
        }));
    }
    let Support::Cone(c) = k.support else {
        return None;
    };
    let (sin, cos) = c.shape().1.sin_cos();
    let (unit, _) = normalize(radial)?;
    let mut normal = unit.map(|v| scale(v, i(cos) * sign));
    normal[0] = sub(normal[0], scale(z, i(sin) * sign));
    Some(normal)
}

fn window(center: Motion, contacts: &[Radial; 2], radius: f64) -> Option<[f64; 5]> {
    let i = I::point;
    let two = i(2.);
    let [x, dx, ddx] = contact(&contacts[0], center)?;
    let [b, db, ddb] = contact(&contacts[1], center)?;
    // T is the unit cross product used by RollingBall::eval.
    let ([t, dt, ddt], [s, ds, dds]) = normalize([
        cross(x, b),
        add(cross(dx, b), cross(x, db)),
        add(add(cross(ddx, b), scale(cross(dx, db), two)), cross(x, ddb)),
    ])?;
    let y = cross(t, x);
    let dy = add(cross(dt, x), cross(t, dx));
    let ddy = add(add(cross(ddt, x), scale(cross(dt, dx), two)), cross(t, ddx));
    // dot(b, T cross x) = |x cross b| = s > 0. The angle is smooth on
    // the entire interval, and differentiating atan2 needs no trig bounds.
    let c = dot(x, b);
    let dc = dot(dx, b) + dot(x, db);
    let ddc = dot(ddx, b) + two * dot(dx, db) + dot(x, ddb);
    let inv = inverse(s.sqr() + c.sqr())?;
    let da = (c * ds - s * dc) * inv;
    let dda = (c * dds - s * ddc - two * da * (s * ds + c * dc)) * inv;
    let abs = |v: I| i(v.hi().abs().max(v.lo().abs()));
    let (da, dda) = (abs(da), abs(dda));
    let angle = i(std::f64::consts::PI.next_up());
    // For 0 <= v <= 1 the two rotations of (x,y) are bounded
    // by the sum of the column norms, including the differentiated bases.
    let w = length(x)? + length(y)?;
    let dw = length(dx)? + length(dy)?;
    let ddw = length(ddx)? + length(ddy)?;
    let du = dw + w * da;
    let r = i(radius);
    let bounds = [
        length(center[1])? + r * du,
        r * angle * w,
        length(center[2])? + r * (ddw + two * dw * da + w * (dda + da.sqr())),
        r * (angle * du + w * da),
        r * angle.sqr() * w,
    ]
    .map(I::hi);
    bounds.iter().all(|q| q.is_finite()).then_some(bounds)
}

pub(super) fn bounds(
    curve: &Path,
    contacts: &[Radial; 2],
    radius: f64,
    range: crate::ParamRange,
) -> Result<[f64; 5]> {
    enclose(curve, range, |c| window(c, contacts, radius))
}

pub(super) fn spine_bounds(curve: &Path, range: crate::ParamRange) -> Result<[f64; 2]> {
    enclose(curve, range, |c| {
        Some([length(c[1])?.hi(), length(c[2])?.hi()])
    })
}

fn enclose<const N: usize>(
    curve: &Path,
    range: crate::ParamRange,
    project: impl Fn(Motion) -> Option<[f64; N]>,
) -> Result<[f64; N]> {
    let mut stack = match curve {
        Path::Conic(_) if 0. <= range.lo && range.lo <= range.hi && range.hi <= 1. => {
            vec![(range.lo, range.hi, false, 0)]
        }
        Path::Cross(c) if c.range().periodic => vec![(-1., 1., false, 0), (-1., 1., true, 0)],
        Path::CircleTube(c) if c.range().periodic && !range.periodic => {
            vec![(range.lo, range.hi, false, 0)]
        }
        _ => return Err(unsupported()),
    };
    let mut result = [0_f64; N];
    while let Some((lo, hi, other, depth)) = stack.pop() {
        // Start with a fixed dyadic partition for tightness. Further
        // subdivision resolves uncertain signs and broad normalization bounds.
        if depth >= 6 {
            let t = I::new(lo, hi).ok_or_else(unsupported)?;
            let center = match curve {
                Path::Conic(c) => conic(c, t),
                Path::Cross(c) => c.half_circle_bounds(t, other),
                Path::CircleTube(c) => c.angle_bounds(t),
                _ => None,
            };
            if let Some(part) = center
                .and_then(&project)
                .filter(|data| data.iter().all(|v| v.is_finite()))
            {
                result = std::array::from_fn(|j| result[j].max(part[j]));
                continue;
            }
            if depth >= 14 {
                return Err(unsupported());
            }
        }
        let mid = lo.midpoint(hi);
        stack.push((lo, mid, other, depth + 1));
        stack.push((mid, hi, other, depth + 1));
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rolling_ball::{RollingBall, Spine};
    use crate::{BCurve, Cone, Cylinder, CylinderSection, Line, ParamRange, Plane, Surface};
    use gensolid_core::Precision;
    use gensolid_math::{Frame, Vec3};
    use proptest::prelude::*;
    use std::f64::consts::TAU;

    const P: Precision = Precision::DEFAULT;

    fn verify(ball: &RollingBall, u: f64, v: f64, h: f64) -> Result<()> {
        let Spine::Crossing { curve, .. } = &ball.spine else {
            return Err(unsupported());
        };
        let [du, dv, uu, uv, vv] = ball.trace_bounds()?;
        let a = ball.eval(u, v);
        let b = ball.eval(u + h, v);
        let c = ball.eval(u, v + h);
        assert!(a.du.length() <= du && a.dv.length() <= dv);
        assert!((b.du - a.du).length() <= h * uu);
        assert!((b.dv - a.dv).length() <= h * uv);
        assert!((c.du - a.du).length() <= h * uv);
        assert!((c.dv - a.dv).length() <= h * vv);
        let [speed, accel] = spine_bounds(curve, ParamRange::bounded(u, u + h))?;
        let d = curve.eval(u).d1;
        assert!(d.length() <= speed);
        assert!((curve.eval(u + h).d1 - d).length() <= h * accel);
        Ok(())
    }

    proptest! {
        #[test]
        fn cylinder_bounds_include_both_periodic_charts(
            scale in 0.01f64..1.,
            u in -TAU..TAU,
            v in 0f64..0.75,
            h in 0.01f64..0.25,
            oval in any::<bool>(),
            reversed in any::<bool>(),
            cliff in any::<bool>(),
        ){
            let distance=scale*if oval{2.}else{0.5};
            let small=Frame::from_axis(Point3::new(distance,0.,0.),Vec3::Z,&P)?;
            let large=Frame::from_axis(Point3::ORIGIN,Vec3::Y,&P)?;
            let x=distance-2.*scale;
            let seed=Point3::new(x,0.,(9.*scale*scale-x*x).sqrt());
            let curve=CylinderSection::new(Cylinder::new(small,2.*scale,&P)?,Cylinder::new(large,3.*scale,&P)?,seed,reversed,&P)?;
            let ball=if cliff{
                let line=Line::new(small.origin(),small.z(),&P)?;
                RollingBall::on_cliff_line(line,Cylinder::new(large,scale,&P)?,2.*scale,reversed,&curve,&P)?
            }else{
                let supports=[Cylinder::new(small,scale,&P)?,Cylinder::new(large,2.*scale,&P)?];
                RollingBall::on_cylinders(&curve,supports,[scale;2],&P)?
            };
            verify(&ball,u,v,h)?;
        }
    }

    #[test]
    fn cone_bounds_cover_the_rational_arc_but_not_its_continuation() -> Result<()> {
        let plane = Surface::Plane(Plane::new(Frame::from_axis(
            Point3::new(3., 0., 0.),
            Vec3::X,
            &P,
        )?));
        let cone = Surface::Cone(Cone::new(Frame::WORLD, 3., 0.5_f64.atan(), &P)?);
        let z = 2. * (1. - 1_f64.hypot(0.5));
        let arc = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::new(4., 0., z),
                Point3::new(4., 2., z),
                Point3::new(4., 16. / 3., z + 16. / 3.),
            ],
            Some(vec![1., 1., 0.75]),
        )?;
        let path = Path::Conic(arc.clone());
        assert!(spine_bounds(&path, ParamRange::bounded(-1., 1.)).is_err());
        for supports in [[&cone, &plane], [&plane, &cone]] {
            let ball = RollingBall::on_cone_plane(arc.clone(), supports, [1., 1.], &P)?;
            for j in 0..16 {
                verify(&ball, f64::from(j) / 16., 0.5, 1. / 16.)?;
            }
        }
        Ok(())
    }
}
