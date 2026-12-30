//! Parallel cylinder internally tangent at the torus bore. The
//! meridian angle regularizes the turn where the cylinder angle stalls.
use super::*;
use crate::Torus;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Meridian {
    distance: f64,
    major: f64,
    tube: f64,
    side: f64,
    height: f64,
}

impl QuadricSection {
    pub(super) fn bore_arm(
        c: Cylinder,
        t: Torus,
        q: Point3,
        limits: [Point3; 2],
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let (major, tube) = t.radii();
        let r = c.radius();
        let axis = c.frame().z();
        let delta = c.frame().origin() - t.frame().origin();
        let origin = c.frame().origin() - axis * delta.dot(axis);
        let radial = origin - t.frame().origin();
        let d = radial.cross(axis).length();
        let tilt = axis.cross(t.frame().z()).length();
        let i = I::point;
        let inner = major - tube;
        if !positive(i(inner) - i(p.linear()))
            || !positive(i(d) - i(p.linear()))
            || !positive(i(d) + i(r) - i(major) - i(tube) - i(p.linear()))
            || !below(tilt, p.angular())
            || !below(
                (d + r + major + tube) * tilt
                    + radial.dot(axis).abs()
                    + ((d - r).abs() - inner).abs(),
                p.solver(),
            )
        {
            return Err(bad());
        }
        let frame = Frame::new(origin, axis, radial, p)?;
        let v = frame.to_local(q);
        let side = signed(v.y, p.solver())?;
        let height = signed(v.z, p.solver())?;
        // For positive meridian angle the z component of N_c x N_t
        // has sign -y*cos(angle). Reverse in the negative height half.
        let direction = side * height * if reverse { 1. } else { -1. };
        let arc = Self {
            frame,
            radius: r,
            direction,
            law: Law::Meridian(Meridian {
                distance: d,
                major,
                tube,
                side,
                height,
            }),
        };
        let tip = origin - frame.x() * r;
        if !limits.iter().any(|a| a.distance(tip) <= p.solver())
            || !limits.into_iter().chain([q]).all(|a| {
                let sample = arc.eval(arc.parameter(a));
                sample.d1.is_finite() && sample.point.distance(a) <= p.linear()
            })
        {
            return Err(bad());
        }
        Ok(arc)
    }
}

impl Meridian {
    pub(super) fn parameter(self, q: Vec3, dir: f64) -> f64 {
        let rho = (q.x + self.distance).hypot(q.y);
        let u = q.z.abs().atan2(rho - self.major);
        if dir.is_sign_positive() { u } else { PI - u }
    }
    pub(super) fn eval(self, r: f64, u: f64, dir: f64) -> (Vec3, Vec3) {
        let t = if dir.is_sign_positive() { u } else { PI - u };
        let (s, c) = t.sin_cos();
        let (sh, ch) = (0.5 * t).sin_cos();
        let d = self.distance;
        let rho = self.major + self.tube * c;
        let dr = -self.tube * s;
        let x = (rho * rho - r * r - d * d) / (2. * d);
        let dx = rho * dr / d;
        // y² = ((d+r)²-rho²)(rho+inner)(rho-inner)/(4d²).
        // Substitute rho-inner = 2*tube*cos²(t/2) before taking
        // the root, giving a finite nonzero derivative at the tip.
        let (a, b) = (d + r + rho, d + r - rho);
        let e = rho + (self.major - self.tube);
        let scale = self.side * (2. * self.tube * a * b * e).sqrt() / (2. * d);
        let y = ch * scale;
        let dy = 0.5 * (y * dr * (1. / a - 1. / b + 1. / e) - sh * scale);
        let k = self.tube * self.height;
        (Vec3::new(x, y, k * s), Vec3::new(dx, dy, k * c) * dir)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    const P: Precision = Precision::DEFAULT;

    proptest! {
        #[test]
        fn inner_tip_keeps_a_regular_tangent(
            angle in -PI..PI,
            scale in 0.01f64..1.,
            reverse in any::<bool>(),
            negative in any::<bool>(),
        ){
            let origin=Point3::new(1.,-2.,0.5);
            let frame=Frame::from_axis(origin,Vec3::new(angle.cos(),angle.sin(),1.),&P)?;
            let d=5.*scale;
            let r=4.*scale;
            let other=Frame::from_axis(origin+frame.x()*d,frame.z(),&P)?;
            let c=Cylinder::new(other,r,&P)?;
            let t=Torus::new(frame,2.*scale,scale,&P)?;
            let x=(4.*scale*scale-r*r-d*d)/(2.*d);
            let y=(r*r-x*x).sqrt();
            let h=if negative{-scale}else{scale};
            let seed=other.to_world(Vec3::new(x,y,h));
            let tip=origin+frame.x()*scale;
            let arc=QuadricSection::tangent_torus_arc(c,t,seed,[seed,tip],reverse,&P)?;
            let q=arc.eval(arc.parameter(tip));
            prop_assert!(q.point.distance(tip)<=P.solver());
            prop_assert!(q.d1.is_finite() && q.d1.length()>P.solver());
            for j in 0..=16{
                let q=arc.eval(f64::from(j)*PI/16.);
                let a=frame.to_local(q.point);
                let b=other.to_local(q.point);
                prop_assert!((b.x.hypot(b.y)-r).abs()<=P.solver());
                prop_assert!(((a.x.hypot(a.y)-2.*scale).hypot(a.z)-scale).abs()<=P.solver());
                prop_assert!(q.point.distance(arc.eval(arc.parameter(q.point)).point)<=P.solver());
            }
            prop_assert!(QuadricSection::tangent_torus_arc(c,t,seed,[seed,seed],reverse,&P).is_err());
        }
    }
}
