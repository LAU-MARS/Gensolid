//! A plane perpendicular to the sweep axis has a constant normal.
//! Its contact radius is orthogonal to the sweep contact radius for
//! every profile parameter, including on rational generators.
use super::*;
use crate::{OffsetSection, Plane};
use std::f64::consts::FRAC_PI_2;

impl RollingBall {
    /// Blend between a regular offset support and a transverse plane. The
    /// section must be cut on the offset of the same signed plane.
    pub fn on_sweep(
        section: &OffsetSection,
        plane: Plane,
        plane_offset: f64,
        sweep_offset: f64,
        plane_second: bool,
        p: &Precision,
    ) -> Result<Self> {
        section.verify_ball(plane, plane_offset, sweep_offset, p)?;
        Ok(Self {
            spine: Spine::Swept {
                curve: Box::new(section.clone()),
                plane_second,
                plane_offset,
            },
            radius: plane_offset.abs(),
            range: section.range(),
        })
    }
    pub(super) fn swept_bounds(&self) -> Result<[f64; 5]> {
        let Spine::Swept { curve, .. } = &self.spine else {
            return Err(unsupported());
        };
        // A graph with a varying contact angle does not admit the
        // quarter-circle acceleration bound used for extrusions.
        if curve.is_graph() {
            return Err(unsupported());
        }
        let i = Interval::point;
        let [u, uu] = curve.derivative_bounds().map(i);
        let turn = i(FRAC_PI_2.next_up());
        let r = i(self.radius);
        // S = centre + f(v) R(u) + g(v) A. Here A is constant,
        // |f| <= 1 and both the projected centre derivative and
        // the radial derivative are enclosed by u (likewise uu).
        let bounds = [u + u, turn * r, uu + uu, turn * u, turn.sqr() * r].map(Interval::hi);
        if !bounds.iter().all(|x| x.is_finite()) {
            return Err(unsupported());
        }
        Ok(bounds)
    }
}

pub(super) fn eval(
    curve: &OffsetSection,
    plane_second: bool,
    plane_offset: f64,
    u: f64,
    v: f64,
) -> SurfaceDerivs {
    let (c, r, dr) = curve.with_radius(u);
    let a = curve.plane_radial(plane_offset);
    if curve.is_graph() {
        // Both contact radii are normal to the section tangent.
        // Interpolate their smaller directed arc from the plane.
        let radius = plane_offset.abs();
        let x = a / radius;
        let end = r / radius;
        let de = dr / radius;
        let axis = x.cross(end);
        let tangent = axis / axis.length();
        let delta = x.cross(de);
        let dt = (delta - tangent * tangent.dot(delta)) / axis.length();
        let y = tangent.cross(x);
        let dy = dt.cross(x);
        let angle = axis.length().atan2(x.dot(end));
        let w = if plane_second { 1. - v } else { v };
        let (s, k) = (w * angle).sin_cos();
        let turn = y * k - x * s;
        return SurfaceDerivs {
            point: c.point + (x * k + y * s) * radius,
            du: c.d1 + (dy * s + turn * (w * de.dot(y))) * radius,
            dv: turn * (angle * if plane_second { -radius } else { radius }),
        };
    }
    let (s, cos) = (FRAC_PI_2 * v).sin_cos();
    let (f, g, df, dg) = if plane_second {
        (cos, s, -s, cos)
    } else {
        (s, cos, cos, -s)
    };
    SurfaceDerivs {
        point: c.point + r * f + a * g,
        du: c.d1 + dr * f,
        dv: (r * df + a * dg) * FRAC_PI_2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BCurve, NormalOffset};
    use gensolid_math::Frame;

    #[test]
    fn extrusion_contacts_and_extended_chart_stay_on_the_actual_support() -> Result<()> {
        let p = Precision::DEFAULT;
        let profile = BCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![
                Point3::ORIGIN,
                Point3::new(0.5, 0., 0.),
                Point3::new(1., 1., 0.),
            ],
            None,
        )?;
        let radius = 0.125;
        let sweep = NormalOffset::swept(profile.clone(), Vec3::Z, radius, &p)?;
        let plane = Plane::new(Frame::WORLD);
        let cut = Plane::new(Frame::from_axis(
            Point3::ORIGIN + Vec3::Z * radius,
            Vec3::Z,
            &p,
        )?);
        let section = OffsetSection::new(&sweep, cut, [1., 0.], &p)?;
        let ball = RollingBall::on_sweep(&section, plane, radius, radius, true, &p)?;
        assert!(RollingBall::on_sweep(&section, plane, radius, -radius, true, &p).is_err());
        assert!(RollingBall::on_sweep(&section, plane, -radius, radius, true, &p).is_err());
        let trace = ball.contact(false)?;
        let plane_trace = ball.contact(true)?;
        for j in 0..=8 {
            let u = -(j as f64) / 8.;
            let contact = profile.eval(-u);
            let edge = trace.eval(u);
            assert!(edge.point.distance(contact.point + Vec3::Z * radius) < p.solver());
            assert!((edge.d1 + contact.d1).length() < p.solver());
            assert!((trace.parameter(edge.point) - u).abs() < p.solver());
            assert!(edge.point.distance(ball.eval(u, 0.).point) < p.solver());
            assert!(plane_trace.eval(u).point.distance(ball.eval(u, 1.).point) < p.solver());
            assert!(plane_trace.eval(u).point.z.abs() < p.solver());
        }
        let start = section.eval(-1.);
        let end = section.eval(0.);
        let mut points = [
            start.point - start.d1 * radius,
            section.eval(-0.5).point,
            end.point + end.d1 * radius,
        ];
        let mapped = ball.clone().with_spine_chart(&points, 0., 1., &p)?;
        let range = mapped.ranges().0;
        assert!(range.lo > 0.);
        assert!(
            mapped
                .eval(range.lo, 0.)
                .point
                .distance(trace.eval(-1.).point)
                < p.solver()
        );
        assert!(
            mapped
                .eval(range.hi, 0.)
                .point
                .distance(trace.eval(0.).point)
                < p.solver()
        );
        points[0] = points[0] + Vec3::Z * radius;
        assert!(ball.with_spine_chart(&points, 0., 1., &p).is_err());
        Ok(())
    }
}
