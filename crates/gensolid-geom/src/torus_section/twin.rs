//! A pair of congruent ring tori in the same axial plane. The two
//! meridian equations imply either equal radial distances or two
//! distances adding up to twice the major radius. The former branch is
//! the perpendicular bisector; it must stop where those factors meet.

use super::*;

impl TorusSection {
    /// Finite inner arc in the symmetry plane of two coplanar ring tori.
    /// Both limits must be the distinct common extrema on the same side
    /// of the axial plane, in support-normal order (or reversed).
    pub fn inner_bisector(
        first: Torus,
        second: Torus,
        limits: [Point3; 2],
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let bad = || Error::unimplemented("unresolved torus bisector branch");
        let i = Interval::point;
        let positive = |v: Interval| v.sign() == Some(Sign::Positive);
        let (major, tube) = first.radii();
        let (other, minor) = second.radii();
        if major.to_bits() != other.to_bits()
            || tube.to_bits() != minor.to_bits()
            || !limits.iter().all(|q| q.is_finite())
        {
            return Err(bad());
        }
        let origin = first.frame().origin();
        let axis = first.frame().z();
        let offset = second.frame().origin() - origin;
        let y = axis.cross(offset).normalized(p.linear()).ok_or_else(bad)?;
        let x = y.cross(axis).normalized(p.angular()).ok_or_else(bad)?;
        let d = offset.dot(x) * 0.5;
        let tilt = axis.cross(second.frame().z()).length();
        // For every point of the first ring, translating the reflected
        // centre and rotating the second axis contributes at most this
        // displacement on the second torus.
        let error = i((offset - x * (2. * d)).length()) + i(2.) * i(tilt) * (i(major) + i(tube));
        let guard = i(p.linear());
        if !positive(i(p.angular()) - i(tilt))
            || !positive(i(p.solver()) - error)
            || !positive(i(d) - (i(major) - i(tube)) - guard)
            || !positive(i(major) - i(d) - guard)
        {
            return Err(bad());
        }
        let side = match dot(delta(limits[0], origin), components(axis)).sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(bad()),
        };
        let half = ((major - d) * (major + d)).sqrt();
        if !half.is_finite() {
            return Err(bad());
        }
        let range = ParamRange::bounded(-half, half);
        // The Y component of N1 cross N2 has sign z*(major-rho).
        // On this open interval rho<major, and z never vanishes since
        // d>major-tube. No other common tangent lies in the interior.
        let arc = Self {
            torus: first,
            x_axis: x,
            y_axis: y,
            height: d,
            horizontal: 1.,
            axial: 0.,
            component: Component::Twin { range, side },
            orientation: if reverse { -side } else { side },
        };
        for (t, q) in [(range.lo, limits[0]), (range.hi, limits[1])] {
            let d = arc.eval(t);
            if !d.point.is_finite() || !d.d1.is_finite() || d.point.distance(q) > p.solver() {
                return Err(bad());
            }
        }
        Ok(arc)
    }

    pub(super) fn twin_eval(&self, t: f64, side: f64) -> CurveDerivs {
        let f = self.torus.frame();
        let (major, tube) = self.torus.radii();
        let y = self.orientation * self.range().normalize(t);
        let rho = self.height.hypot(y);
        let u = rho - major;
        let z = side * ((tube - u) * (tube + u)).sqrt();
        let dz = -u * y / (rho * z);
        CurveDerivs {
            point: f.origin() + self.x_axis * self.height + self.y_axis * y + f.z() * z,
            d1: (self.y_axis + f.z() * dz) * self.orientation,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Surface;
    use gensolid_math::Frame;
    use proptest::prelude::*;

    const P: Precision = Precision::DEFAULT;

    proptest! {
        #[test]
        fn mirrored_ring_arcs_are_bounded_by_the_two_contacts(
            angle in 0.0_f64..TAU,
            tilt in 0.0_f64..TAU,
            shift in prop::array::uniform3(-1.0_f64..1.),
            r in 0.01f64..2.,
            d in 2.1f64..2.9,
            t in -0.99_f64..0.99,
            reverse in any::<bool>(),
            lower in any::<bool>(),
            flip in any::<bool>(),
        ){
            let (s,c)=angle.sin_cos();
            let (v,w)=tilt.sin_cos();
            let [a,b,h]=shift;
            let o=Point3::new(a,b,h);
            let f=Frame::new(o,Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
            let (x,y,z)=(f.x(),f.y(),f.z());
            let d=d*r;
            let major=3.*r;
            let h=((major-d)*(major+d)).sqrt();
            let first=Torus::new(f,major,r,&P)?;
            let axis=if flip{-z}else{z};
            let other=Frame::from_axis(o+x*(2.*d),axis,&P)?;
            let second=Torus::new(other,major,r,&P)?;
            let side=if lower{-1.}else{1.};
            let sign=if reverse{-side}else{side};
            let limits=[-h,h].map(|q|o+x*d+y*(q*sign)+z*(side*r));
            let arc=TorusSection::inner_bisector(first,second,limits,reverse,&P)?;
            let range=arc.range();
            prop_assert!(!range.periodic);
            for u in [range.lo,0.,h*t,range.hi]{
                let q=arc.eval(u);
                prop_assert!(q.d1.length()>P.solver());
                prop_assert!((u-arc.parameter(q.point)).abs()<P.solver());
                for face in [first,second]{
                    prop_assert!(Surface::Torus(face).analytic_distance(q.point).is_some_and(|e|e<P.solver()));
                    let local=q.point-face.frame().origin();
                    let n=local-(local-z*z.dot(local)).normalized(P.solver()).ok_or_else(||Error::degenerate("test normal"))?*major;
                    prop_assert!(n.dot(q.d1).abs()<P.solver());
                }
            }
            let mut backwards=limits;
            backwards.reverse();
            prop_assert!(TorusSection::inner_bisector(first,second,backwards,reverse,&P).is_err());
            let different=Torus::new(other,major,r+P.linear(),&P)?;
            prop_assert!(TorusSection::inner_bisector(first,different,limits,reverse,&P).is_err());
        }
    }
}
