//! Whole-domain derivative bounds for traces on rolling-ball surfaces.
mod crossing;
use super::{RollingBall, Spine, unsupported};
use gensolid_core::Result;
use gensolid_math::{Interval as I, Sign, Vec3};

type Vector = [I; 3];

fn vector(v: Vec3) -> Vector {
    [v.x, v.y, v.z].map(I::point)
}

fn dot(a: Vector, b: Vector) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

// Range of (a cos u + b sin u) · (c cos u + d sin u). The diagonal
// terms are a convex combination and |sin u cos u| <= 1/2.
fn harmonic(a: Vector, b: Vector, c: Vector, d: Vector) -> I {
    let mixed = (dot(a, d) + dot(b, c)) * I::point(0.5);
    dot(a, c).hull(dot(b, d)) + mixed.hull(-mixed)
}

/// Bounds on speed and acceleration on a segment of the natural spine.
/// The two half-circle charts cover every period of a closed section.
pub(super) fn spine_bounds(curve: &super::Path, range: crate::ParamRange) -> Result<[f64; 2]> {
    if let super::Path::Swept(section) = curve {
        return Ok(section.derivative_bounds());
    }
    crossing::spine_bounds(curve, range)
}

impl RollingBall {
    /// Bounds on the norms of Su, Sv, Suu, Suv and Svv, in that order.
    /// Supports periodic plane-cylinder ellipses, regular periodic cylinder
    /// intersections, and rational quadratic cone-plane sections.
    pub fn trace_bounds(&self) -> Result<[f64; 5]> {
        if matches!(self.spine, Spine::Swept { .. }) {
            return self.swept_bounds();
        }
        if let Spine::Charted(chart) = &self.spine {
            return chart.trace_bounds();
        }
        if let Spine::Crossing { curve, contacts } = &self.spine {
            return crossing::bounds(curve, contacts, self.radius, self.range);
        }
        let Spine::Elliptic { curve, contacts } = &self.spine else {
            return Err(unsupported());
        };
        let [a, b] = contacts;
        let (fixed, moving) = if a.base == Vec3::ZERO { (b, a) } else { (a, b) };
        if !self.range.periodic
            || moving.base != Vec3::ZERO
            || fixed.cos != Vec3::ZERO
            || fixed.sin != Vec3::ZERO
        {
            return Err(unsupported());
        }
        let i = I::point;
        let (major, minor) = curve.radii();
        let x = vector(curve.frame().y()).map(|q| q * i(minor));
        let y = vector(curve.frame().x()).map(|q| q * i(-major));
        let speed2 = harmonic(x, y, x, y);
        let f = vector(fixed.base);
        let (c, d) = (vector(moving.cos), vector(moving.sin));
        // Up to sign, this is speed * sin(angle) in the atan2 chart
        // used by eval. Its sign excludes both a pole and a branch cut.
        let sine = harmonic(x, y, cross(f, c), cross(f, d));
        if speed2.sign() != Some(Sign::Positive)
            || !matches!(sine.sign(), Some(Sign::Positive | Sign::Negative))
        {
            return Err(unsupported());
        }
        let speed = i(speed2.hi().sqrt().next_up());
        let inverse_sine = speed * i((1. / sine.lo().abs().min(sine.hi().abs())).next_up());
        let amplitude = i(harmonic(c, d, c, d).hi().sqrt().next_up());
        let constant = i(dot(f, f).hi().sqrt().next_up());
        // Differentiating the unit tangent T = C'/|C'|. All positive
        // derivatives of an ellipse have the same maximum norm.
        let dt = speed * i((1. / speed2.lo().sqrt().next_down()).next_up());
        let ddt = dt + i(3.) * dt.sqr();
        // Let z = (end · X, end · (T × X)). Only one of X and end
        // moves. Use |z| >= |Im z| and the norm of each derivative of
        // z to bound the first and second derivatives of its argument.
        let scale = amplitude * constant * inverse_sine;
        let da = scale * (i(2.) + dt);
        let dda = scale * (i(2.) + i(2.) * dt + ddt) + i(3.) * da.sqr();
        let (x, dx) = if a.base == Vec3::ZERO {
            (amplitude, amplitude)
        } else {
            (constant, i(0.))
        };
        // Bound X cos(v angle) + (T × X) sin(v angle) and its rotation
        // by a quarter turn. Both coefficient sums have the same bound.
        let r = i(self.radius);
        let angle = i(std::f64::consts::PI.next_up());
        let w = i(2.) * x;
        let dw = i(2.) * dx + dt * x;
        let ddw = i(2.) * dx + i(2.) * dt * dx + ddt * x;
        let du = dw + w * da;
        let partials = [
            speed + r * du,
            r * angle * w,
            speed + r * (ddw + i(2.) * dw * da + w * (dda + da.sqr())),
            r * (angle * du + w * da),
            r * angle.sqr() * w,
        ]
        .map(I::hi);
        if !partials.iter().all(|v| v.is_finite()) {
            return Err(unsupported());
        }
        Ok(partials)
    }
}

#[cfg(test)]
mod tests {
    use crate::{Cylinder, Ellipse, Plane, RollingBall, Surface};
    use gensolid_core::Precision;
    use gensolid_math::{Frame, Point3, Vec3};
    use proptest::prelude::*;
    use std::f64::consts::TAU;

    proptest! {
        #[test]
        fn partial_and_variation_bounds_hold_in_either_contact_order(
            slope in -1.5f64..1.5,
            radius in 0.01f64..2.,
            u in -TAU..TAU, v in 0f64..1.,
            h in 0.001f64..0.5, reverse in any::<bool>(),
        ) {
            let p = Precision::DEFAULT;
            let f = Frame::new(Point3::ORIGIN, Vec3::Z - Vec3::X * slope, Vec3::X + Vec3::Z * slope, &p)?;
            let spine = Ellipse::new(f, 4. * radius * (1. + slope * slope).sqrt(), 4. * radius, &p)?;
            let plane = Surface::Plane(Plane::new(Frame::from_axis(f.origin() - f.z() * radius, f.z(), &p)?));
            let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, 3. * radius, &p)?);
            let mut supports = [&plane, &cylinder];
            if reverse { supports.reverse(); }
            let ball = RollingBall::new(spine, supports, [radius; 2], None, &p)?;
            let [du,dv,uu,uv,vv] = ball.trace_bounds()?;
            let q = ball.eval(u,v);
            let a = ball.eval(u + h,v);
            let b = ball.eval(u,if v < 0.5 { v + h } else { v - h });
            prop_assert!(q.du.length() <= du && q.dv.length() <= dv);
            prop_assert!((a.du - q.du).length() <= h * uu);
            prop_assert!((a.dv - q.dv).length() <= h * uv);
            prop_assert!((b.du - q.du).length() <= h * uv);
            prop_assert!((b.dv - q.dv).length() <= h * vv);
        }
    }
}
