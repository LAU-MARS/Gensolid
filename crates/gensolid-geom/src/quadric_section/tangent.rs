//! Arc on a cylinder internally tangent in height to a perpendicular
//! torus. The two arms meet transversally at their tips. Keep only the
//! arm selected by the incident chart, without wrapping around a tip.

use super::{
    Frame, I, Law, ParamRange, Point3, Precision, QuadricSection, Result, Vec3, bad, below,
    positive, signed,
};
use crate::{Cylinder, Torus};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Tangent {
    major: f64,
    tube: f64,
    offset: f64,
    x_sign: f64,
    y_sign: f64,
    pub(super) range: ParamRange,
}

impl QuadricSection {
    /// A directed arc on the inner side of a torus, bounded by the two
    /// common extrema of the torus tube and a smaller transverse cylinder.
    /// At least one supplied limit must be a true tangency. A regular
    /// witness and the ordered limits select the side of the double point.
    pub fn tangent_torus_arc(
        cylinder: Cylinder,
        torus: Torus,
        seed: Point3,
        limits: [Point3; 2],
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let (major, tube) = torus.radii();
        let r = cylinder.radius();
        let axis = cylinder.frame().z();
        let center = torus.frame().origin();
        let normal = torus.frame().z();
        if below(axis.cross(normal).length(), p.angular()) {
            return Self::bore_arm(cylinder, torus, seed, limits, reverse, p);
        }
        let origin =
            cylinder.frame().origin() + axis * (center - cylinder.frame().origin()).dot(axis);
        let i = I::point;
        if !below(axis.dot(normal), p.angular()) || !positive(i(tube) - i(r) - i(p.linear())) {
            return Err(bad());
        }
        let frame = Frame::new(origin, axis, normal.cross(axis), p)?;
        let delta = origin - center;
        let x = delta.dot(frame.x());
        let y = delta.dot(frame.y());
        let x_sign = signed(x, p.linear())?;
        let y_sign = signed(y, p.linear())?;
        let offset = x.abs();
        // The idealized axis and height must describe the same supports
        // throughout the arc, including at the common extremum.
        let tilt = (frame.y() - normal).length();
        let gap = i(y.abs()) - (i(tube) - i(r));
        let error = i(gap.lo().abs().max(gap.hi().abs()))
            + i(delta.dot(axis).abs())
            + i(tilt) * (i(major) + i(tube));
        if !positive(i(p.solver().min(p.angular() * r)) - error) {
            return Err(bad());
        }
        // Write the common height as tube - s^2. Then the cylinder
        // transverse coordinate is X = s sqrt(2r-s^2), and the inward
        // displacement of the torus radius is U = s sqrt(2tube-s^2).
        // For 0 <= s <= sqrt(r), X increases and U strictly increases.
        // Hence H=(major-U)^2-(offset+X)^2 strictly decreases. Certify
        // the bracket H(0)>0>H(sqrt(r)) for every axial height in range.
        let gap = i(major) - i(offset);
        let run = gap - i(r);
        let end = i(r) * (i(2.) * i(tube) - i(r));
        if !positive(gap - i(p.linear()))
            || !(positive(-run - i(p.linear())) || positive(end - (run + i(p.linear())).sqr()))
        {
            return Err(bad());
        }
        let height = ((major - offset) * (major + offset)).sqrt();
        if !height.is_finite() {
            return Err(bad());
        }
        let arc = Tangent {
            major,
            tube,
            offset,
            x_sign,
            y_sign,
            range: ParamRange::bounded(-height, height),
        };
        // In the chosen frame the axial component of N_cyl x N_torus
        // has sign x_sign*y_sign throughout the open arc.
        let section = Self {
            frame,
            radius: r,
            law: Law::Tangent(arc),
            direction: if reverse {
                -x_sign * y_sign
            } else {
                x_sign * y_sign
            },
        };
        let [a, b, c] = [limits[0], limits[1], seed].map(|q| section.parameter(q));
        // A nearby regular point can have the same axial projection
        // as the extremum within solver precision. Require its full 3D
        // position as evidence before terminating this incident arm.
        let first = section.eval(-height).point.distance(limits[0]);
        let last = section.eval(height).point.distance(limits[1]);
        if !positive(i(b) - i(a) - i(p.linear()))
            || !positive(i(height) - i(c.abs()) - i(p.solver()))
            || !positive(i(c) - i(a) + i(p.solver()))
            || !positive(i(b) - i(c) + i(p.solver()))
            || !(below(first, p.solver()) || below(last, p.solver()))
        {
            return Err(bad());
        }
        for (q, t) in [(limits[0], a), (limits[1], b), (seed, c)] {
            let d = section.eval(t);
            if !q.is_finite()
                || !d.point.is_finite()
                || !d.d1.is_finite()
                || d.point.distance(q) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(section)
    }
}

impl Tangent {
    pub(super) fn eval(self, r: f64, h: f64) -> (Vec3, Vec3) {
        let h = self.range.normalize(h);
        let mut lo = 0_f64;
        let mut hi = r.sqrt();
        // Monotone inversion is regular even at a tip. The full branch
        // has an explicit axial coordinate, including through h=0.
        for _ in 0..=f64::MANTISSA_DIGITS {
            let s = lo.midpoint(hi);
            let x = self.offset + s * (2. * r - s * s).sqrt();
            let rho = self.major - s * (2. * self.tube - s * s).sqrt();
            if ((rho - x) * (rho + x) - h * h).is_sign_positive() {
                lo = s
            } else {
                hi = s
            }
        }
        let s = lo.midpoint(hi);
        let a = (2. * r - s * s).sqrt();
        let b = (2. * self.tube - s * s).sqrt();
        let x = s * a;
        let rho = self.major - s * b;
        let dx = 2. * (r - s * s) / a;
        let du = 2. * (self.tube - s * s) / b;
        let ds = -h / (rho * du + (self.offset + x) * dx);
        (
            Vec3::new(self.x_sign * x, self.y_sign * (r - s * s), h),
            Vec3::new(self.x_sign * dx * ds, -self.y_sign * 2. * s * ds, 1.),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Surface;
    use proptest::prelude::*;
    use std::f64::consts::TAU;

    const P: Precision = Precision::DEFAULT;

    proptest! {
        #[test]
        fn tangent_arc_has_a_single_inner_arm_in_either_direction(
            angle in 0_f64..TAU,
            tilt in 0_f64..TAU,
            shift in prop::array::uniform3(-1.0f64..1.),
            r in 0.02f64..2.,
            sign_x in any::<bool>(),
            sign_y in any::<bool>(),
            reverse in any::<bool>(),
            t in -0.99_f64..0.99,
        ){
            let (s,c)=angle.sin_cos();
            let (v,w)=tilt.sin_cos();
            let [a,b,h]=shift;
            let o=Point3::new(a,b,h);
            let f=Frame::new(o,Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
            let (x,y,z)=(f.x(),f.y(),f.z());
            let sx=if sign_x{1.}else{-1.};
            let sy=if sign_y{1.}else{-1.};
            let direction=sx*sy*if reverse{-1.}else{1.};
            let (major,tube,d)=(2.75*r,2.*r,0.75*r);
            let origin=o+x*(sx*d)+y*(sy*r);
            let cylinder=Cylinder::new(Frame::from_axis(origin,z,&P)?,r,&P)?;
            let torus=Torus::new(Frame::from_axis(o,y,&P)?,major,tube,&P)?;
            let extent=((major-d)*(major+d)).sqrt();
            let limits=[-extent,extent].map(|u|origin+y*(sy*r)+z*(direction*u));
            // A witness at a common height drop of r/4.
            let qx=d+0.5*r*1.75_f64.sqrt();
            let rho=major-0.5*r*3.75_f64.sqrt();
            let seed=o+x*(sx*qx)+y*(sy*1.75*r)+z*((rho-qx)*(rho+qx)).sqrt();
            let sec=QuadricSection::tangent_torus_arc(cylinder,torus,seed,limits,reverse,&P)?;
            let range=sec.range();
            prop_assert!(!range.periodic);
            for u in [range.lo,range.hi,t*extent,0.]{
                let q=sec.eval(u);
                prop_assert!(q.d1.length()>P.solver());
                prop_assert!((u-sec.parameter(q.point)).abs()<P.solver());
                for face in [Surface::Cylinder(cylinder),Surface::Torus(torus)]{
                    prop_assert!(face.analytic_distance(q.point).is_some_and(|e|e<P.solver()));
                }
                let a=q.point-origin;
                let n=a-z*z.dot(a);
                let b=q.point-o;
                let m=b-(b-y*y.dot(b)).normalized(P.solver()).ok_or_else(bad)?*major;
                prop_assert!(n.dot(q.d1).abs()<P.solver());
                prop_assert!(m.dot(q.d1).abs()<P.solver());
            }
            let mut backwards=limits;
            backwards.reverse();
            prop_assert!(QuadricSection::tangent_torus_arc(cylinder,torus,seed,backwards,reverse,&P).is_err());
            let off_tips=limits.map(|q|q+x*(P.linear()*0.25));
            prop_assert!(QuadricSection::tangent_torus_arc(cylinder,torus,seed,off_tips,reverse,&P).is_err());
            let near=Cylinder::new(Frame::from_axis(origin+y*P.linear(),z,&P)?,r,&P)?;
            prop_assert!(QuadricSection::tangent_torus_arc(near,torus,seed,limits,reverse,&P).is_err());
        }
    }
}
