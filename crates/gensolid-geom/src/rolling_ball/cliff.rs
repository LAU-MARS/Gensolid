//! A finite cliff section cut by the offset of the tangent cylinder.
use super::*;
use crate::{BSurface, Circle, GeomStore, PatchSection, Spindle, Torus};

impl BSurface {
    /// Exact tensor product of circular arcs on a torus or the
    /// nonnegative-radius meridian of a spindle. The witness places
    /// the chart seam away from the selected branch.
    pub fn toroidal_patch(surface: &Surface, seed: Point3, p: &Precision) -> Result<BSurface> {
        use crate::nurbs_curve_ops::arc;
        use std::f64::consts::PI;
        let (frame, (major, minor), cap) = match surface {
            Surface::Torus(s) => (s.frame(), s.radii(), None),
            Surface::Spindle(s) => (s.frame(), s.radii(), Some(s.meridian_range().hi)),
            _ => return Err(unsupported()),
        };
        let q = frame.to_local(seed);
        let (sn, cs) = q.y.atan2(q.x).sin_cos();
        let x = frame.x() * cs + frame.y() * sn;
        let y = frame.y() * cs - frame.x() * sn;
        let u = arc(Point3::ORIGIN, 1., [-PI, PI], p)?;
        let half = cap.unwrap_or(PI);
        let v = arc(Point3::ORIGIN, minor, [-half, half], p)?;
        let phase = if cap.is_some() {
            0.
        } else {
            q.z.atan2(q.x.hypot(q.y) - major)
        };
        let (s, c) = phase.sin_cos();
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for (a, &wu) in u.points().iter().zip(u.weights().ok_or_else(unsupported)?) {
            let radial = x * a.x + y * a.y;
            for (b, &wv) in v.points().iter().zip(v.weights().ok_or_else(unsupported)?) {
                let rho = major + c * b.x - s * b.y;
                let z = s * b.x + c * b.y;
                poles.push(frame.origin() + radial * rho + frame.z() * z);
                weights.push(wu * wv);
            }
        }
        BSurface::new(
            u.degree(),
            v.degree(),
            u.knots().to_vec(),
            v.knots().to_vec(),
            u.points().len(),
            v.points().len(),
            poles,
            Some(weights),
        )?
        .with_periods(true, cap.is_none(), p)
    }
}

impl RollingBall {
    /// Recover a sharp circular contact on a finite cylinder/tube cut.
    /// The patch certifies its regular branch between ordered witnesses.
    pub fn on_cliff_arc(
        circle: Circle,
        support: Cylinder,
        signed: f64,
        first: bool,
        points: &[Point3],
        p: &Precision,
    ) -> Result<Self> {
        let radius = signed.abs();
        if !(2..=4096).contains(&points.len()) || !radius.is_finite() || radius <= p.linear() {
            return Err(unsupported());
        }
        let f = circle.frame();
        let a = circle.radius();
        let cut = Surface::Cylinder(Cylinder::new(
            *support.frame(),
            support.radius() + signed,
            p,
        )?);
        let tube = if (Interval::point(a) - Interval::point(radius) - Interval::point(p.linear()))
            .sign()
            == Some(Sign::Positive)
        {
            Surface::Torus(Torus::new(*f, a, radius, p)?)
        } else {
            // The guide normal is undefined on the axis. In a strip
            // rho <= linear, the meridian equation bounds the axial
            // shift from one of the poles by sqrt(2*a*rho+rho²).
            let spindle = Spindle::new(*f, a, radius, p)?;
            let e = Interval::point(p.linear());
            let reach = e + Interval::point(
                (Interval::point(2. * a) * e + e.sqr())
                    .hi()
                    .sqrt()
                    .next_up(),
            );
            let h = ((radius - a) * (radius + a)).sqrt();
            for z in [-h, h] {
                let pole = f.origin() + f.z() * z;
                let gap = cut.analytic_distance(pole).ok_or_else(unsupported)?;
                if (Interval::point(gap) - reach - Interval::point(p.solver())).sign()
                    != Some(Sign::Positive)
                {
                    return Err(unsupported());
                }
            }
            Surface::Spindle(spindle)
        };
        let patch = BSurface::toroidal_patch(&tube, points[points.len() / 2], p)?;
        let mut g = GeomStore::new();
        let pid = g.add_surface(Surface::BSurface(patch.clone()))?;
        let mut locations = Vec::new();
        for &q in points {
            let s = g.project_to_surface(pid, q, p)?;
            if s.distance > p.linear() {
                return Err(unsupported());
            }
            locations.push([s.u, s.v]);
        }
        let section = PatchSection::new(&patch, &cut, &locations, p)?;
        for (&q, [u, v]) in points.iter().zip(locations) {
            let c = section.eval(section.parameter(u, v));
            if !c.point.is_finite() || !c.d1.is_finite() || c.point.distance(q) > p.linear() {
                return Err(unsupported());
            }
        }
        let rail = Radial {
            support: Support::Circle(circle),
            offset: radius,
        };
        let face = Radial {
            support: Support::Cylinder(support),
            offset: signed,
        };
        let contacts = if first { [rail, face] } else { [face, rail] };
        let range = section.range();
        Ok(Self {
            spine: Spine::Crossing {
                curve: Box::new(Path::Patch(Box::new(section), *p)),
                contacts,
            },
            radius,
            range,
        })
    }
}
