//! Additional inverse candidates near a fold of a cylinder blend. A local
//! closest-point iteration can converge to the adjacent stationary point.
//! For every exact hit the query is in the plane of a circular section.
//! Bracket that scalar plane equation independently, then recover the
//! contact fraction by its signed angle. This is a numerical search only;
//! the returned witness always comes from evaluating the original surface.

use super::{Path, Precision, Radial, RollingBall, Spine, SurfaceProjection};
use crate::{CylinderSection, ProjectionKind};
use gensolid_math::Point3;

impl RollingBall {
    pub(super) fn section_projection(&self, q: Point3, p: &Precision) -> Option<SurfaceProjection> {
        let Spine::Crossing { curve, contacts } = &self.spine else {
            return None;
        };
        let Path::Cross(c) = curve.as_ref() else {
            return None;
        };
        let residual = |u: f64| {
            let center = c.eval(u);
            let [a, b] = contacts.each_ref().map(|k| k.eval(center).0);
            (q - center.point).dot(a.cross(b))
        };
        let mut best = None;
        let r = self.range;
        let mut left = r.lo;
        let mut previous = residual(left);
        const WINDOWS: i32 = 128;
        for j in 1..=WINDOWS {
            let right = r.lo + (r.hi - r.lo) * (f64::from(j) / f64::from(WINDOWS));
            let current = residual(right);
            if previous.is_sign_negative() != current.is_sign_negative() {
                let (mut lo, mut hi) = (left, right);
                for _ in 0..=f64::MANTISSA_DIGITS {
                    let mid = lo.midpoint(hi);
                    if residual(mid).is_sign_negative() == previous.is_sign_negative() {
                        lo = mid
                    } else {
                        hi = mid
                    }
                }
                let u = r.normalize(lo.midpoint(hi));
                if let Some(v) = fraction(c, contacts, q, u, p) {
                    let point = self.eval(u, v).point;
                    let distance = point.distance(q);
                    if distance <= p.solver()
                        && best.is_none_or(|x: SurfaceProjection| distance < x.distance)
                    {
                        best = Some(SurfaceProjection {
                            u,
                            v,
                            point,
                            distance,
                            kind: ProjectionKind::NumericalCandidate,
                        });
                    }
                }
            }
            left = right;
            previous = current;
        }
        best
    }
}

fn fraction(
    curve: &CylinderSection,
    contacts: &[Radial; 2],
    q: Point3,
    u: f64,
    p: &Precision,
) -> Option<f64> {
    let c = curve.eval(u);
    let [a, b] = contacts.each_ref().map(|k| k.eval(c).0);
    let y = a.cross(b).normalized(p.angular())?.cross(a);
    let angle = b.dot(y).atan2(b.dot(a));
    let n = q - c.point;
    let v = n.dot(y).atan2(n.dot(a)) / angle;
    v.is_finite().then(|| v.clamp(0., 1.))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Line};
    use gensolid_core::Result;
    use gensolid_math::{Frame, Vec3};

    #[test]
    fn cliff_projection_recovers_the_correct_stationary_plane() -> Result<()> {
        let p = Precision::DEFAULT;
        let d = 0.863;
        let radius = 1.375;
        let origin = Point3::new(d, 0., 1.);
        let axis = -Vec3::Y;
        let rail = Line::new(origin, axis, &p)?;
        let small = Cylinder::new(Frame::from_axis(origin, axis, &p)?, 1., &p)?;
        let large = Cylinder::new(Frame::WORLD, radius, &p)?;
        let support = Cylinder::new(Frame::WORLD, radius - 1., &p)?;
        let z = (radius * radius - d * d).sqrt();
        let seed = Point3::new(d, z, 0.);
        let section = CylinderSection::new(small, large, seed, false, &p)?;
        let ball = RollingBall::on_cliff_line(rail, support, 1., false, &section, &p)?;
        for sign in [1., -1.] {
            let center = Point3::new(d, z * sign, 0.);
            let n = (center - Point3::ORIGIN) / radius;
            // Midpoint of the quarter circle between the cylinder and line.
            let q = center + (Vec3::Z - n) * std::f64::consts::FRAC_1_SQRT_2;
            let hit = ball
                .section_projection(q, &p)
                .ok_or_else(super::super::unsupported)?;
            assert!(ball.eval(hit.u, hit.v).point.distance(q) <= p.solver());
            assert!(ball.project(q, &p)?.distance <= p.solver());
        }
        assert!(
            ball.section_projection(Point3::new(0., 0., 4.), &p)
                .is_none()
        );
        Ok(())
    }
}
