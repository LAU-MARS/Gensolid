//! Constant-radius blends with elliptic and regular intersection spines.
//! For an ellipse, the contact normals of
//! planes and cylinders on this spine are constant or first harmonics.
//! Their coefficients also certify tangency over the whole parameter domain.

use crate::{
    CurveDerivs, Cylinder, CylinderSection, Ellipse, ParamRange, Surface, SurfaceDerivs,
    SurfaceProjection, project,
};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use std::f64::consts::{PI, TAU};

#[cfg(test)]
mod tests;

#[derive(Clone, Debug, PartialEq)]
struct Contact {
    base: Vec3,
    cos: Vec3,
    sin: Vec3,
}

fn unsupported() -> Error {
    Error::unimplemented("rolling ball requires regular tangent supports")
}

impl Contact {
    // As a function of the spine parameter, the contact radius vector is
    // r times this unit vector. Verify the coefficient identities before
    // accepting a support. There is no interpolation between witnesses.
    fn new(spine: Ellipse, surface: &Surface, offset: f64, p: &Precision) -> Result<Self> {
        let frame = spine.frame();
        let (a, b) = spine.radii();
        let ex = frame.x() * a;
        let ey = frame.y() * b;
        let sign = offset.signum();
        let zero = Vec3::ZERO;
        match surface {
            Surface::Plane(plane) => {
                let f = plane.frame();
                let n = f.z();
                let err = ((frame.origin() - f.origin()).dot(n) - offset).abs()
                    + ex.dot(n).hypot(ey.dot(n));
                if !err.is_finite() || err > p.linear() || n.cross(frame.z()).length() > p.angular()
                {
                    return Err(unsupported());
                }
                Ok(Self {
                    base: n * (-sign),
                    cos: zero,
                    sin: zero,
                })
            }
            Surface::Cylinder(c) => {
                let axis = c.frame().z();
                let flat = |v: Vec3| v - axis * v.dot(axis);
                let r = c.radius() + offset;
                if (Interval::point(r) - Interval::point(p.linear())).sign() != Some(Sign::Positive)
                {
                    return Err(unsupported());
                }
                let cos = flat(ex) * (-sign / r);
                let sin = flat(ey) * (-sign / r);
                let delta = flat(frame.origin() - c.frame().origin());
                // The Gram matrix bounds the radial error of every unit
                // combination of these two projected axes.
                let gram = (cos.length_squared() - 1.).abs()
                    + (sin.length_squared() - 1.).abs()
                    + cos.dot(sin).abs();
                let err = delta.length() + r * gram;
                if !err.is_finite() || err > p.linear() || gram > p.angular() {
                    return Err(unsupported());
                }
                Ok(Self {
                    base: zero,
                    cos,
                    sin,
                })
            }
            _ => Err(unsupported()),
        }
    }
    fn eval(&self, u: f64) -> (Vec3, Vec3) {
        let (s, c) = u.sin_cos();
        (
            self.base + self.cos * c + self.sin * s,
            self.sin * c - self.cos * s,
        )
    }
}

mod intersection;
use intersection::{Path, Radial, Support};

#[derive(Clone, Debug, PartialEq)]
enum Spine {
    Elliptic {
        curve: Ellipse,
        contacts: [Contact; 2],
    },
    Crossing {
        curve: Box<Path>,
        contacts: [Radial; 2],
    },
}

/// Tangency locus on a support of a rolling-ball blend. Moving along the
/// support normal back to the ball centre recovers the spine parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct BlendContact {
    spine: Path,
    support: Radial,
    direction: f64,
}

impl BlendContact {
    /// Invert the contact map for a point known to lie on this locus.
    pub fn parameter(&self, q: Point3) -> f64 {
        let center = self.support.lift(q);
        (self.direction * self.spine.parameter(center)).rem_euclid(TAU)
    }
    /// Reverse parameter direction while retaining the periodic cut.
    pub fn reversed(mut self) -> Self {
        self.direction = -self.direction;
        self
    }
    /// Point and tangent on the support.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let c = self.spine.eval(self.direction * t);
        let (q, dq) = self.support.eval(c);
        let radius = self.support.offset.abs();
        CurveDerivs {
            point: c.point + q * radius,
            d1: (c.d1 + dq * radius) * self.direction,
        }
    }
}

/// Circular cross-sections spanning the two points of tangency on each
/// sphere. The first coordinate follows the spine, the second is the
/// fraction of the signed minor arc between its contacts.
#[derive(Clone, Debug, PartialEq)]
pub struct RollingBall {
    spine: Spine,
    radius: f64,
    range: ParamRange,
}

impl RollingBall {
    /// Build a closed plane-cylinder blend or a half-ellipse between two
    /// cylinders. Offsets follow the natural support normals. Use contacts
    /// in the desired transverse order, independent of the ellipse sense.
    pub fn new(
        spine: Ellipse,
        supports: [&Surface; 2],
        offsets: [f64; 2],
        limits: Option<[Point3; 2]>,
        p: &Precision,
    ) -> Result<Self> {
        let radius = offsets[0].abs();
        if !radius.is_finite()
            || radius <= p.linear()
            || radius.to_bits() != offsets[1].abs().to_bits()
        {
            return Err(unsupported());
        }
        let contacts = [
            Contact::new(spine, supports[0], offsets[0], p)?,
            Contact::new(spine, supports[1], offsets[1], p)?,
        ];
        let range = match (supports, limits) {
            (
                [Surface::Cylinder(a), Surface::Plane(b)]
                | [Surface::Plane(b), Surface::Cylinder(a)],
                None,
            ) => {
                // The plane normal cannot coincide with a cylinder normal
                // when its projection on the cylinder axis is nonzero.
                let dot = a.frame().z().dot(b.frame().z());
                if (Interval::point(dot.abs()) - Interval::point(p.angular())).sign()
                    != Some(Sign::Positive)
                {
                    return Err(unsupported());
                }
                ParamRange::FULL_TURN
            }
            ([Surface::Cylinder(a), Surface::Cylinder(b)], Some([first, last])) => {
                let axis = a
                    .frame()
                    .z()
                    .cross(b.frame().z())
                    .normalized(p.angular())
                    .ok_or_else(unsupported)?;
                if !first.is_finite() || !last.is_finite() {
                    return Err(unsupported());
                }
                let q = spine.frame().to_local(first);
                let (major, minor) = spine.radii();
                let lo = (q.y / minor).atan2(q.x / major).rem_euclid(TAU);
                // Parallel contact radii on nonparallel cylinders must lie
                // on the common normal. Their only two coincidences are
                // antipodes, so one open half-period is a single chart.
                for (u, point) in [(lo, first), (lo + PI, last)] {
                    let x = contacts[0].eval(u).0;
                    let y = contacts[1].eval(u).0;
                    if spine.eval(u).point.distance(point) > p.linear()
                        || (x - y).length() > p.angular()
                        || x.cross(axis).length() > p.angular()
                    {
                        return Err(unsupported());
                    }
                }
                ParamRange::bounded(lo, lo + PI)
            }
            _ => return Err(unsupported()),
        };
        Ok(Self {
            spine: Spine::Elliptic {
                curve: spine,
                contacts,
            },
            radius,
            range,
        })
    }

    /// Use one certified periodic intersection of the two offset
    /// cylinders. The ball radius must agree with both offsets.
    pub fn on_cylinders(
        curve: &CylinderSection,
        supports: [Cylinder; 2],
        offsets: [f64; 2],
        p: &Precision,
    ) -> Result<Self> {
        let radius = offsets[0].abs();
        if !curve.range().periodic
            || !radius.is_finite()
            || radius <= p.linear()
            || radius.to_bits() != offsets[1].abs().to_bits()
        {
            return Err(unsupported());
        }
        let contacts = std::array::from_fn(|i| Radial {
            support: Support::Cylinder(supports[i]),
            offset: offsets[i],
        });
        let [a, b] = curve.cylinders();
        if !(contacts[0].matches(a, p) && contacts[1].matches(b, p)
            || contacts[0].matches(b, p) && contacts[1].matches(a, p))
        {
            return Err(Error::unimplemented(
                "rolling-ball spine is not the intersection of the two offset cylinders",
            ));
        }
        Ok(Self {
            spine: Spine::Crossing {
                curve: Box::new(Path::Cross(curve.clone())),
                contacts,
            },
            radius,
            range: ParamRange::FULL_TURN,
        })
    }

    /// Extract the tangency line at a transverse endpoint.
    pub fn contact(&self, second: bool) -> Result<BlendContact> {
        let Spine::Crossing { curve, contacts } = &self.spine else {
            return Err(unsupported());
        };
        Ok(BlendContact {
            spine: (**curve).clone(),
            support: contacts[usize::from(second)].clone(),
            direction: 1.,
        })
    }

    /// Longitudinal domain and normalized cross-section interval.
    pub fn ranges(&self) -> (ParamRange, ParamRange) {
        (self.range, ParamRange::bounded(0., 1.))
    }

    /// Evaluate the circular section and both exact partial derivatives.
    pub fn eval(&self, u: f64, v: f64) -> SurfaceDerivs {
        let u = self.range.normalize(u);
        let (center, tangent, dt, (x, dx), (end, de)) = match &self.spine {
            Spine::Elliptic { curve, contacts } => {
                let c = curve.eval(u);
                let speed = c.d1.length();
                let tangent = c.d1 / speed;
                let acceleration = curve.frame().origin() - c.point;
                let dt = (acceleration - tangent * tangent.dot(acceleration)) / speed;
                (c, tangent, dt, contacts[0].eval(u), contacts[1].eval(u))
            }
            Spine::Crossing { curve, contacts } => {
                // The two radial directions are the support normals,
                // independent on a certified regular intersection.
                let c = curve.eval(u);
                let (a, da) = contacts[0].eval(c);
                let (b, db) = contacts[1].eval(c);
                let n = a.cross(b);
                let dn = da.cross(b) + a.cross(db);
                let tangent = n / n.length();
                let dt = (dn - tangent * tangent.dot(dn)) / n.length();
                (c, tangent, dt, (a, da), (b, db))
            }
        };
        let y = tangent.cross(x);
        let dy = dt.cross(x) + tangent.cross(dx);
        let (s, c) = (end.dot(y), end.dot(x));
        let ds = de.dot(y) + end.dot(dy);
        let dc = de.dot(x) + end.dot(dx);
        let angle = s.atan2(c);
        let rate = (c * ds - s * dc) / (s * s + c * c);
        let (sv, cv) = (angle * v).sin_cos();
        let turn = y * cv - x * sv;
        SurfaceDerivs {
            point: center.point + (x * cv + y * sv) * self.radius,
            du: center.d1 + (dx * cv + dy * sv + turn * (v * rate)) * self.radius,
            dv: turn * (angle * self.radius),
        }
    }

    /// Bounded numerical projection including both contacts and the ends.
    pub fn project(&self, point: Point3, p: &Precision) -> Result<SurfaceProjection> {
        let (u, v) = self.ranges();
        project::closest_on_patch(|u, v| self.eval(u, v), u, v, point, p)
    }
}
