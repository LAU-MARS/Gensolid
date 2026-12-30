//! Coplanar ring tori with equal tube radii. At height r sin(t), the
//! radial distances are A + sa r cos(t) and B + sb r cos(t), with sa,
//! sb fixed until the two support normals coincide at an axial extremum.
//! Each circle pair then has two ordinary planar intersections.

use super::*;
use std::f64::consts::FRAC_PI_2;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Arm {
    other: f64,
    signs: [f64; 2],
    side: f64,
}

impl Arm {
    pub(super) const RANGE: ParamRange = ParamRange::bounded(-FRAC_PI_2, FRAC_PI_2);

    pub(super) fn eval(self, section: &TorusSection, u: f64) -> CurveDerivs {
        let (s, c) = (section.orientation * Self::RANGE.normalize(u)).sin_cos();
        let (major, tube) = section.torus.radii();
        let [ka, kb] = self.signs;
        let a = major + ka * tube * c;
        let da = -ka * tube * s;
        let d = section.height;
        // Form the radial difference before adding the common harmonic.
        // For nearly concentric rings the centre separation can be much
        // smaller than either radius, and both x and dx divide by it.
        let diff = (major - self.other) + (ka - kb) * tube * c;
        let sum = (major + self.other) + (ka + kb) * tube * c;
        let x = (diff * sum + d * d) / (2. * d);
        // The four factors remain positive on the entire half-turn.
        let y = self.side * ((sum - d) * (sum + d) * (d - diff) * (d + diff)).sqrt() / (2. * d);
        let dx = -tube * s * ((ka - kb) * sum + (ka + kb) * diff) / (2. * d);
        let dy = (a * da - x * dx) / y;
        let f = section.torus.frame();
        CurveDerivs {
            point: f.origin() + section.x_axis * x + section.y_axis * y + f.z() * (tube * s),
            d1: (section.x_axis * dx + section.y_axis * dy + f.z() * (tube * c))
                * section.orientation,
        }
    }
}

impl TorusSection {
    /// Recover one arm of two coplanar tori of equal tube radius. The
    /// regular witness selects the signed radial distances and the side
    /// of the centre line. The arm ends at the two tangent heights.
    pub fn equal_tube_arm(
        first: Torus,
        second: Torus,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let bad = || Error::unimplemented("uncertified equal-tube torus intersection");
        let i = Interval::point;
        let positive = |v: Interval| v.sign() == Some(Sign::Positive);
        let (a, r) = first.radii();
        let (b, other) = second.radii();
        if r.to_bits() != other.to_bits() || !seed.is_finite() {
            return Err(bad());
        }
        let origin = first.frame().origin();
        let w = first.frame().z();
        let span = second.frame().origin() - origin;
        let y = w.cross(span).normalized(p.linear()).ok_or_else(bad)?;
        let x = y.cross(w).normalized(p.angular()).ok_or_else(bad)?;
        let d = span.dot(x);
        let tilt = w.cross(second.frame().z()).length();
        let error = i((span - x * d).length()) + i(2.) * i(tilt) * (i(b) + i(r));
        if !positive(i(p.angular()) - i(tilt))
            || !positive(i(p.solver()) - error)
            || !positive(i(d) - i(p.linear()))
        {
            return Err(bad());
        }
        let signed = |v: Interval| -> Result<f64> {
            if positive(v - i(p.linear())) {
                Ok(1.)
            } else if positive(-v - i(p.linear())) {
                Ok(-1.)
            } else {
                Err(bad())
            }
        };
        let v = delta(seed, origin);
        let px = dot(v, components(x));
        let py = dot(v, components(y));
        let ka = signed(sqrt_interval(px.sqr() + py.sqr()) - i(a))?;
        let kb = signed(sqrt_interval((px - i(d)).sqr() + py.sqr()) - i(b))?;
        let side = signed(py)?;
        // All three triangle inequalities are affine in cos(t) on
        // this arm. Testing their endpoint values certifies two distinct
        // roots at each height, including the two tangent limits.
        for h in [0., r] {
            let a = i(a) + i(ka) * i(h);
            let b = i(b) + i(kb) * i(h);
            if [a + b - i(d), i(d) + a - b, i(d) + b - a]
                .into_iter()
                .any(|q| !positive(q - i(p.linear())))
            {
                return Err(bad());
            }
        }
        // (N1 cross N2) dot Z = ka kb cos(t)^2 d y / (a b).
        // The un-oriented height derivative is positive in the interior.
        let orientation = ka * kb * side * if reverse { -1. } else { 1. };
        let arm = Self {
            torus: first,
            x_axis: x,
            y_axis: y,
            height: d,
            horizontal: 1.,
            axial: 0.,
            orientation,
            component: Component::EqualTube(Arm {
                other: b,
                signs: [ka, kb],
                side,
            }),
        };
        let q = arm.eval(arm.parameter(seed));
        if !q.point.is_finite() || !q.d1.is_finite() || q.point.distance(seed) > p.linear() {
            return Err(bad());
        }
        Ok(arm)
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
        fn all_signed_arms_preserve_both_supports_and_oriented_tangents(
            angle in 0f64..TAU,
            tilt in 0f64..TAU,
            offset in prop::array::uniform3(-1.0f64..1.),
            size in 0.01f64..1.,
            flags in prop::array::uniform5(any::<bool>()),
            t in -1.5f64..1.5,
        ){
            let (s,c)=angle.sin_cos();
            let (v,w)=tilt.sin_cos();
            let [a,b,h]=offset;
            let o=Point3::new(a,b,h);
            let f=Frame::new(o,Vec3::new(c*v,s*v,w),Vec3::new(-s,c,0.),&P)?;
            let (x,y,z)=(f.x(),f.y(),f.z());
            let [outer_a,outer_b,side,flip,reverse]=flags;
            let d=4.*size;
            let (a,b)=(5.*size,4.*size);
            let first=Torus::new(f,a,size,&P)?;
            let axis=if flip{-z}else{z};
            let second=Torus::new(Frame::from_axis(o+x*d,axis,&P)?,b,size,&P)?;
            let ra=a+if outer_a{size}else{-size};
            let rb=b+if outer_b{size}else{-size};
            let px=(d*d+ra*ra-rb*rb)/(2.*d);
            let py=((ra+px)*(ra-px)).sqrt();
            let seed=o+x*px+y*if side{py}else{-py};
            let arc=TorusSection::equal_tube_arm(first,second,seed,reverse,&P)?;
            let range=arc.range();
            prop_assert!(!range.periodic);
            for u in [range.lo,0.,t,range.hi]{
                let q=arc.eval(u);
                prop_assert!(q.d1.length()>P.solver());
                prop_assert!((arc.parameter(q.point)-u).abs()<P.solver());
                for face in [first,second]{
                    prop_assert!(Surface::Torus(face).analytic_distance(q.point).is_some_and(|e|e<P.solver()));
                }
                let normal=|surface:Torus|->Result<Vec3>{
                    let u=q.point-surface.frame().origin();
                    let v=(u-z*z.dot(u)).normalized(P.solver()).ok_or_else(||Error::degenerate("test normal"))?;
                    Ok(u-v*surface.radii().0)
                };
                let (n,m)=(normal(first)?,normal(second)?);
                prop_assert!(q.d1.dot(n).abs()<P.solver());
                prop_assert!(q.d1.dot(m).abs()<P.solver());
                if u.abs()<1.5{
                    prop_assert_eq!(q.d1.dot(n.cross(m)).is_sign_negative(),reverse);
                }
            }
            let tip=arc.eval(range.lo).point;
            prop_assert!(TorusSection::equal_tube_arm(first,second,tip,reverse,&P).is_err());
        }
    }

    #[test]
    fn a_regular_seed_cannot_cross_a_radial_turn() -> Result<()> {
        // At the witness both radii are large enough. At axial
        // extremality a+b<d, so this arm cannot span a half-turn.
        let a = Torus::new(Frame::WORLD, 5., 1., &P)?;
        let f = Frame::from_axis(Point3::new(10., 0., 0.), Vec3::Z, &P)?;
        let b = Torus::new(f, 4., 1., &P)?;
        let x = (100_f64 + 36. - 25.) / 20.;
        let q = Point3::new(x, (36. - x * x).sqrt(), 0.);
        for face in [a, b] {
            assert!(
                Surface::Torus(face)
                    .analytic_distance(q)
                    .is_some_and(|e| e < P.solver())
            );
        }
        assert!(TorusSection::equal_tube_arm(a, b, q, false, &P).is_err());
        Ok(())
    }
}
