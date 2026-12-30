//! Tangency on a regular offset intersection. Each contact point is
//! obtained by moving the centre back along the support normal.

use super::*;
use crate::{Plane, QuadricSection, Torus, TorusSection};

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Path {
    Swept(Box<crate::OffsetSection>),
    Conic(crate::BCurve),
    Patch(Box<crate::PatchSection>, Precision),
    Cross(CylinderSection),
    Plane(TorusSection),
    CircleTube(QuadricSection),
    ClosedTube(QuadricSection, [Option<f64>; 2]),
}

impl Path {
    pub(super) fn eval(&self, u: f64) -> CurveDerivs {
        match self {
            Self::Swept(c) => c.eval(u),
            Self::Patch(c, _) => c.eval(u),
            Self::Conic(e) => e.eval(u),
            Self::Cross(c) => c.eval(u),
            Self::Plane(c) => c.eval(u),
            Self::CircleTube(c) | Self::ClosedTube(c, _) => c.eval(u),
        }
    }
    pub(super) fn parameter(&self, q: Point3) -> f64 {
        match self {
            Self::Swept(c) => c.parameter(q),
            Self::Conic(e) => {
                // The projected controls are strictly increasing, so the
                // rational Bernstein numerator has at most one interior root.
                let axis = e.points()[2] - e.points()[0];
                let w = e.weights().unwrap_or(&[1.; 3]);
                let [a, b, c] = [0, 1, 2].map(|j| (e.points()[j] - q).dot(axis) * w[j]);
                let (mut lo, mut hi) = (0_f64, 1_f64);
                for _ in 0..=f64::MANTISSA_DIGITS {
                    let mid = lo.midpoint(hi);
                    let left = 1. - mid;
                    let y = (a * left + b * mid) * left + (b * left + c * mid) * mid;
                    if y.is_sign_positive() {
                        hi = mid
                    } else {
                        lo = mid
                    }
                }
                lo.midpoint(hi)
            }
            Self::Patch(c, p) => {
                crate::project::closest_on_spline(|t| c.eval(t), c.range(), c.knots(), q, p)
                    .map_or(f64::NAN, |v| v.param)
            }
            Self::Cross(c) => c.parameter(q),
            Self::Plane(c) => c.parameter(q),
            Self::CircleTube(c) | Self::ClosedTube(c, _) => c.parameter(q),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Support {
    Plane(Plane),
    Line(crate::Line),
    Circle(crate::Circle),
    Cone(crate::Cone),
    Cylinder(Cylinder),
    Torus(Torus),
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Radial {
    pub(super) support: Support,
    pub(super) offset: f64,
}

impl Radial {
    pub(super) fn matches(&self, actual: Cylinder, p: &Precision) -> bool {
        let Support::Cylinder(c) = self.support else {
            return false;
        };
        let f = c.frame();
        let g = actual.frame();
        let radius = c.radius() + self.offset;
        if (Interval::point(radius) - Interval::point(p.linear())).sign() != Some(Sign::Positive) {
            return false;
        }
        let gap = (actual.radius() - radius).abs();
        let angle = f.z().cross(g.z()).length();
        let shift = (g.origin() - f.origin()).cross(f.z()).length();
        // A contact displacement includes both the spine displacement
        // and the normal error times the ball radius. This matters for
        // a small remaining cylinder after an inward offset.
        let scale = (1. + (self.offset.abs() / radius).next_up()).next_up();
        let i = Interval::point;
        let error = (i(gap) + i(shift) + i(angle) * i(p.size())) * i(scale);
        (i(p.linear()) - error).sign() == Some(Sign::Positive) && angle <= p.angular()
    }

    // Return the support normal at a point on the original surface
    // (offset=0) or on the centre locus (offset=self.offset).
    fn normal(&self, q: Point3, d: Vec3, offset: f64) -> (Vec3, Vec3) {
        let flatten = |v: Vec3, z: Vec3| v - z * z.dot(v);
        match self.support {
            Support::Plane(s) => (s.frame().z(), Vec3::ZERO),
            Support::Line(l) => {
                let n = flatten(q - l.origin(), l.direction());
                (n / self.offset, flatten(d, l.direction()) / self.offset)
            }
            Support::Circle(c) => {
                let f = c.frame();
                let v = q - f.origin();
                let r = flatten(v, f.z());
                let dr = flatten(d, f.z());
                let x = r / r.length();
                let dx = (dr - x * x.dot(dr)) / r.length();
                (
                    (v - x * c.radius()) / self.offset,
                    (d - dx * c.radius()) / self.offset,
                )
            }
            Support::Cylinder(c) => {
                let f = c.frame();
                let radius = c.radius() + offset;
                (
                    flatten(q - f.origin(), f.z()) / radius,
                    flatten(d, f.z()) / radius,
                )
            }
            Support::Cone(c) => {
                let z = c.frame().z();
                let (s, k) = c.shape().1.sin_cos();
                let r = flatten(q - c.frame().origin(), z);
                let v = r / r.length();
                let dr = flatten(d, z);
                (v * k - z * s, (dr - v * v.dot(dr)) * (k / r.length()))
            }
            Support::Torus(t) => {
                let f = t.frame();
                let (a, b) = t.radii();
                let v = q - f.origin();
                let radial = flatten(v, f.z());
                let dr = flatten(d, f.z());
                // A regular offset ring has a strictly positive bore.
                let x = radial / radial.length();
                let dx = (dr - x * x.dot(dr)) / radial.length();
                ((v - x * a) / (b + offset), (d - dx * a) / (b + offset))
            }
        }
    }

    pub(super) fn lift(&self, q: Point3) -> Point3 {
        let (n, _) = self.normal(q, Vec3::ZERO, 0.);
        q + n * self.offset
    }

    pub(super) fn eval(&self, c: CurveDerivs) -> (Vec3, Vec3) {
        let (n, dn) = self.normal(c.point, c.d1, self.offset);
        let sign = -self.offset.signum();
        (n * sign, dn * sign)
    }
}

impl RollingBall {
    /// A finite component of a cylinder/torus rolling ball. The full
    /// intersection can have points of tangency outside this chart.
    /// Reconstruct the section from both offsets and require transverse
    /// contacts everywhere between the first and last witnesses.
    pub fn on_torus_arc(
        supports: [&Surface; 2],
        offsets: [f64; 2],
        points: &[Point3],
        p: &Precision,
    ) -> Result<Self> {
        let (torus, cylinder, k) = match supports {
            [Surface::Torus(t), Surface::Cylinder(c)] => (*t, *c, 0),
            [Surface::Cylinder(c), Surface::Torus(t)] => (*t, *c, 1),
            _ => return Err(unsupported()),
        };
        let radius = offsets[0].abs();
        if !radius.is_finite()
            || radius <= p.linear()
            || radius.to_bits() != offsets[1].abs().to_bits()
            || !(2..=4096).contains(&points.len())
            || !points.iter().all(|q| q.is_finite())
        {
            return Err(unsupported());
        }
        let (a, b) = torus.radii();
        let tube = Surface::Torus(Torus::new(*torus.frame(), a, b + offsets[k], p)?);
        let cyl = Cylinder::new(*cylinder.frame(), cylinder.radius() + offsets[1 - k], p)?;
        let positive = |d: Interval| d.sign() == Some(Sign::Positive);
        let i = Interval::point;
        let seed = points[0];
        let branch = |reverse| QuadricSection::new(cyl, &tube, seed, reverse, p);
        let mut c = branch(false)?;
        if !c.range().periodic {
            return Err(unsupported());
        }
        if positive(i((c.parameter(points[1]) - c.parameter(seed)).rem_euclid(TAU)) - i(PI)) {
            c = branch(true)?;
        }
        let lo = c.parameter(seed);
        let mut hi = lo;
        for &q in points.iter().skip(1) {
            let t = c.parameter(q);
            let step = (t - hi).rem_euclid(TAU);
            if !positive(i(step))
                || !positive(i(PI) - i(step))
                || c.eval(t).point.distance(q) > p.linear()
            {
                return Err(unsupported());
            }
            let next = lo + (t - lo).rem_euclid(TAU);
            if !positive(i(next) - i(hi)) {
                return Err(unsupported());
            }
            hi = next;
        }
        let mut contacts = [
            Radial {
                support: Support::Torus(torus),
                offset: offsets[k],
            },
            Radial {
                support: Support::Cylinder(cylinder),
                offset: offsets[1 - k],
            },
        ];
        if k == 1 {
            contacts.reverse();
        }
        let ball = Self {
            radius,
            range: ParamRange::bounded(lo, hi),
            spine: Spine::Crossing {
                curve: Box::new(Path::CircleTube(c)),
                contacts,
            },
        };
        ball.trace_bounds()?;
        Ok(ball)
    }

    /// A regular component of a ring-torus offset cut by a plane or cylinder
    /// offset. The seed selects the component and its direction, independently
    /// of the order of the contact surfaces.
    pub fn on_torus(
        supports: [&Surface; 2],
        offsets: [f64; 2],
        seed: CurveDerivs,
        p: &Precision,
    ) -> Result<Self> {
        let radius = offsets[0].abs();
        if !radius.is_finite()
            || radius <= p.linear()
            || radius.to_bits() != offsets[1].abs().to_bits()
        {
            return Err(unsupported());
        }
        let (torus, which) = match supports {
            [Surface::Torus(t), _] => (*t, 0),
            [_, Surface::Torus(t)] => (*t, 1),
            _ => return Err(unsupported()),
        };
        let (a, b) = torus.radii();
        let offset = Torus::new(*torus.frame(), a, b + offsets[which], p)?;
        Self::on_tube(
            Radial {
                support: Support::Torus(torus),
                offset: offsets[which],
            },
            offset,
            supports[1 - which],
            offsets[1 - which],
            which == 0,
            seed,
            p,
        )
    }

    /// Build a blend that contacts a sharp line on one side, and is
    /// tangent to a cylindrical face on the other. Its spine must be
    /// the intersection of the two given cylindrical offsets.
    pub fn on_cliff_line(
        line: crate::Line,
        support: Cylinder,
        signed: f64,
        rail_first: bool,
        curve: &CylinderSection,
        p: &Precision,
    ) -> Result<Self> {
        let radius = signed.abs();
        if !radius.is_finite() || radius <= p.linear() || !curve.range().periodic {
            return Err(unsupported());
        }
        let rail = Radial {
            support: Support::Line(line),
            offset: radius,
        };
        let face = Radial {
            support: Support::Cylinder(support),
            offset: signed,
        };
        let same = |c: Cylinder| {
            let theta = c.frame().z().cross(line.direction()).length();
            let error = (c.frame().origin() - line.origin())
                .cross(line.direction())
                .length()
                + (c.radius() - radius).abs();
            theta <= p.angular() && error + theta * p.size() <= p.solver()
        };
        let [a, b] = curve.cylinders();
        if !(same(a) && face.matches(b, p) || same(b) && face.matches(a, p)) {
            return Err(unsupported());
        }
        let contacts = if rail_first {
            [rail, face]
        } else {
            [face, rail]
        };
        Ok(Self {
            spine: Spine::Crossing {
                curve: Box::new(Path::Cross(curve.clone())),
                contacts,
            },
            radius,
            range: curve.range(),
        })
    }

    /// A sharp circle and a regular face define a constant-radius cliff.
    /// The offset of the circle is a tube with that circle as its axis.
    pub fn on_cliff_circle(
        circle: crate::Circle,
        support: &Surface,
        signed: f64,
        rail_first: bool,
        seed: CurveDerivs,
        p: &Precision,
    ) -> Result<Self> {
        let radius = signed.abs();
        let offset = Torus::new(*circle.frame(), circle.radius(), radius, p)?;
        Self::on_tube(
            Radial {
                support: Support::Circle(circle),
                offset: radius,
            },
            offset,
            support,
            signed,
            rail_first,
            seed,
            p,
        )
    }

    fn on_tube(
        rail: Radial,
        offset: Torus,
        support: &Surface,
        signed: f64,
        rail_first: bool,
        seed: CurveDerivs,
        p: &Precision,
    ) -> Result<Self> {
        let radius = rail.offset.abs();
        let make = |reverse| -> Result<(Path, Support)> {
            match support {
                Surface::Cylinder(c) => {
                    let section = Cylinder::new(*c.frame(), c.radius() + signed, p)?;
                    // For parallel axes the normals are collinear only at
                    // a tangency of the projected cylinder circle with a
                    // radial extremum of the torus. Exclude such roots for
                    // the entire turn before dividing by the normal product.
                    let axis = offset.frame().z();
                    let angle = axis.cross(c.frame().z()).length();
                    if angle > p.angular() || angle * p.size() > p.linear() {
                        return Err(unsupported());
                    }
                    let d = (c.frame().origin() - offset.frame().origin())
                        .cross(axis)
                        .length();
                    let (major, minor) = offset.radii();
                    for end in [d + section.radius(), (d - section.radius()).abs()] {
                        for r in [major + minor, major - minor] {
                            let sep = Interval::point(end) - Interval::point(r);
                            if (sep.sqr() - Interval::point(p.linear()).sqr()).sign()
                                != Some(Sign::Positive)
                            {
                                return Err(unsupported());
                            }
                        }
                    }
                    let path = QuadricSection::new(
                        section,
                        &Surface::Torus(offset),
                        seed.point,
                        reverse,
                        p,
                    )?;
                    Ok((Path::CircleTube(path), Support::Cylinder(*c)))
                }
                Surface::Plane(s) => {
                    let f = s.frame();
                    let shifted = Plane::new(gensolid_math::Frame::new(
                        f.origin() + f.z() * signed,
                        f.z(),
                        f.x(),
                        p,
                    )?);
                    let curve = match TorusSection::new(shifted, offset, seed.point, reverse, p) {
                        Err(e) if e.code() == gensolid_core::ErrorCode::Unimplemented => {
                            TorusSection::oval(shifted, offset, seed.point, reverse, p)?
                        }
                        v => v?,
                    };
                    Ok((Path::Plane(curve), Support::Plane(*s)))
                }
                _ => Err(unsupported()),
            }
        };
        let (mut curve, s) = make(false)?;
        let tangent = curve.eval(curve.parameter(seed.point)).d1;
        let unit = |d: Vec3| d.normalized(p.solver()).ok_or_else(unsupported);
        if unit(tangent)?.cross(unit(seed.d1)?).length() > p.angular() {
            return Err(unsupported());
        }
        match Interval::point(tangent.dot(seed.d1)).sign() {
            Some(Sign::Positive) => {}
            Some(Sign::Negative) => curve = make(true)?.0,
            _ => return Err(unsupported()),
        }
        let mut contacts = [
            rail,
            Radial {
                support: s,
                offset: signed,
            },
        ];
        if !rail_first {
            contacts.reverse();
        }
        Ok(Self {
            spine: Spine::Crossing {
                curve: Box::new(curve),
                contacts,
            },
            radius,
            range: ParamRange::FULL_TURN,
        })
    }
}

impl RollingBall {
    /// Rational quadratic rolling-ball spine on the positive sheet of a cone and a plane.
    /// Verify the entire spine against both signed parallel surfaces.
    pub fn on_cone_plane(
        spine: crate::BCurve,
        supports: [&Surface; 2],
        offsets: [f64; 2],
        p: &Precision,
    ) -> Result<Self> {
        let (cone, plane, k) = match supports {
            [Surface::Cone(c), Surface::Plane(s)] => (*c, *s, 0),
            [Surface::Plane(s), Surface::Cone(c)] => (*c, *s, 1),
            _ => return Err(unsupported()),
        };
        let radius = offsets[0].abs();
        if !radius.is_finite()
            || radius <= p.linear()
            || radius.to_bits() != offsets[1].abs().to_bits()
        {
            return Err(unsupported());
        }
        if spine.degree() != 2
            || spine.points().len() != 3
            || spine.range().periodic
            || !spine
                .knots()
                .iter()
                .zip([0_f64, 0., 0., 1., 1., 1.])
                .all(|(x, y)| x.to_bits() == y.to_bits())
        {
            return Err(unsupported());
        }
        let z = cone.frame().z();
        let (r, a) = cone.shape();
        let i = Interval::point;
        let positive = |x: Interval| x.sign() == Some(Sign::Positive);
        let dot = |u: Vec3, v: Vec3| i(u.x) * i(v.x) + i(u.y) * i(v.y) + i(u.z) * i(v.z);
        // A cone normal has fixed axial component. For a parabolic
        // section one generator can be parallel to the plane; in that case
        // prove separation over this arc by the transverse component.
        let plane_axis = plane.frame().z();
        let cos = dot(plane_axis, z);
        let globally_regular =
            positive((cos.sqr() - i(a.sin()).sqr()).sqr() - i(2. * p.angular()).sqr());
        let transverse = plane_axis.cross(z);
        let mut side = None;
        let mut lower = i(f64::MAX);
        let axis = spine.points()[2] - spine.points()[0];
        for pair in spine.points().windows(2) {
            if !positive(dot(pair[1] - pair[0], axis)) {
                return Err(unsupported());
            }
        }
        let mut data = Vec::new();
        let weights = spine.weights().unwrap_or(&[1.; 3]);
        let mut min_weight = 1_f64;
        for (j, &q) in spine.points().iter().enumerate() {
            let signed = dot(plane.frame().z(), q - plane.frame().origin()) - i(offsets[1 - k]);
            if !positive(i(p.solver()).sqr() - signed.sqr()) {
                return Err(unsupported());
            }
            let d = q - cone.frame().origin();
            let h = dot(d, z);
            let rad = i(r) + i(offsets[k] / a.cos()) + h * i(a.tan());
            if !positive(rad - i(offsets[k].max(0.)) * i(a.cos()) - i(p.linear()) - i(p.solver())) {
                return Err(unsupported());
            }
            if !globally_regular {
                // The signed perpendicular distances of the three poles
                // bound the entire rational arc by convexity. Divide by
                // the upper radial bound to get the angular separation.
                let gap = dot(d, transverse) * i(a.cos());
                let bound = (rad + i(p.solver())) * i(p.angular());
                if !positive(gap.sqr() - bound.sqr()) {
                    return Err(unsupported());
                }
                let sign = gap.sign().ok_or_else(unsupported)?;
                if side.replace(sign).is_some_and(|old| old != sign) {
                    return Err(unsupported());
                }
            }
            lower = i(lower.lo().min(rad.lo()));
            min_weight = min_weight.min(weights[j]);
            data.push((d, h, rad, i(weights[j]) * i([1., 2., 1.][j])));
        }
        // Substitute the homogeneous quadratic into the cone. The
        // weighted degree-four Bernstein coefficients enclose its
        // residual throughout the entire interval, including endpoints.
        // The factors C(2,i) are included in data. Omitting division
        // by C(4,i+j) is conservative. The rational denominator is at
        // least min_weight squared, and the sum of the actual and
        // target radii is greater than the minimum target radius.
        let mut terms = [i(0.); 5];
        for (j, &(x, hx, rx, wx)) in data.iter().enumerate() {
            for (m, &(y, hy, ry, wy)) in data.iter().enumerate() {
                terms[j + m] = terms[j + m] + (dot(x, y) - hx * hy - rx * ry) * wx * wy;
            }
        }
        let bound = terms
            .into_iter()
            .fold(i(0.), |a, t| a + i(t.hi().abs().max(t.lo().abs())));
        if !positive(i(p.solver()) * lower * i(min_weight).sqr() - bound) {
            return Err(unsupported());
        }
        let mut contacts = [
            Radial {
                support: Support::Cone(cone),
                offset: offsets[k],
            },
            Radial {
                support: Support::Plane(plane),
                offset: offsets[1 - k],
            },
        ];
        if k == 1 {
            contacts.reverse();
        }
        Ok(Self {
            spine: Spine::Crossing {
                curve: Box::new(Path::Conic(spine)),
                contacts,
            },
            radius,
            range: ParamRange::bounded(0., 1.),
        })
    }
}
