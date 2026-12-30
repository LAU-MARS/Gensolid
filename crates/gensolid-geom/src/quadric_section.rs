//! Analytic sections of a cylinder with a cone, sphere or toroidal surface.
//! Use the cylinder azimuth, or a regular change of variable at the turns
//! of an oval. Input points select a component, never its shape.
mod bounds;
mod crossed;
mod height;
mod meridian;
mod skew;
mod tangent;

use crate::{CurveDerivs, Cylinder, ParamRange, Surface};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Frame, Interval as I, Point3, Sign, Vec3};
use height::{Denominator, Product, Wave};
use std::f64::consts::TAU;

fn bad() -> Error {
    Error::unimplemented("no certified cylinder section on this support")
}
fn positive(v: I) -> bool {
    v.sign() == Some(Sign::Positive)
}
fn signed(x: f64, guard: f64) -> Result<f64> {
    if positive(I::point(x) - I::point(guard)) {
        Ok(1.)
    } else if positive(-I::point(x) - I::point(guard)) {
        Ok(-1.)
    } else {
        Err(bad())
    }
}
fn below(x: f64, bound: f64) -> bool {
    positive(I::point(bound) - I::point(x.abs()))
}

#[derive(Clone, Debug, PartialEq)]
enum Law {
    Cone {
        offset: f64,
        radius: f64,
        slope: f64,
    },
    Product(Product),
    Skew(skew::Skew),
    Crossed(crossed::Crossed),
    Tangent(tangent::Tangent),
    ParallelTouch(Denominator, f64),
    Meridian(meridian::Meridian),
}

/// A complete component or a branch between two tangent limits on a cylinder.
/// At the seed its positive tangent
/// follows the cross product of the outward support normals unless reversed.
#[derive(Clone, Debug, PartialEq)]
pub struct QuadricSection {
    frame: Frame,
    radius: f64,
    law: Law,
    direction: f64,
}

impl QuadricSection {
    /// Phase of the first possible contact on a cylinder/ring section.
    /// Only called on the tube branches of a rolling-ball construction.
    pub(crate) fn contact_phase(&self) -> Option<f64> {
        match self.law {
            // h is a nonzero multiple of sin(t) divided by a positive
            // denominator. The torus normal has a nonzero axial component
            // except at integer multiples of pi.
            Law::ParallelTouch(..) => Some(0.),
            // On perpendicular equal-radius supports rho-R = +/-r cos(t).
            // A full height graph has h != 0, so the torus normal has
            // nonzero projection onto the cylinder axis except at cos(t)=0.
            Law::Product(product)
                if matches!(product.height_law(), (_, None, height::Domain::Full(_))) =>
            {
                Some(std::f64::consts::FRAC_PI_2)
            }
            _ => None,
        }
    }

    /// Select the branch through a regular point. The cylinder is the first
    /// support. Includes parallel cuts of a spindle's nonnegative radial
    /// sheet. Ambiguous roots and singular seeds return an error.
    pub fn new(
        cylinder: Cylinder,
        other: &Surface,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        if !seed.is_finite() {
            return Err(Error::invalid_argument("non-finite cylinder section seed"));
        }
        let base = cylinder.frame();
        let axis = base.z();
        let r = cylinder.radius();
        let (center, z, main, minor) = match other {
            Surface::Cone(c) => (
                c.frame().origin(),
                c.frame().z(),
                c.shape().0,
                c.shape().1.tan(),
            ),
            Surface::Sphere(s) => (s.frame().origin(), axis, 0., s.radius()),
            Surface::Torus(t) => (t.frame().origin(), t.frame().z(), t.radii().0, t.radii().1),
            Surface::Spindle(t) => (t.frame().origin(), t.frame().z(), t.radii().0, t.radii().1),
            _ => return Err(bad()),
        };
        let origin = base.origin() + axis * (center - base.origin()).dot(axis);
        let delta = origin - center;
        let d = delta.length();
        let parallel = below(axis.cross(z).length(), p.angular());
        let orthogonal = below(axis.dot(z), p.angular());
        let x = if parallel {
            if below(d, p.linear()) {
                return Err(bad());
            }
            delta / d
        } else if orthogonal || matches!(other, Surface::Cone(_)) {
            z.cross(axis)
        } else {
            return Err(bad());
        };
        let frame = Frame::new(origin, axis, x, p)?;
        let q = frame.to_local(seed);
        let one = Wave(1., 0., 0.);
        let product = |f, g, w| Product::new([f, g], w, q, p).map(Law::Product);
        let twice = 2. * r * d;
        let mut extent = d + r;
        let law = match other {
            Surface::Cone(_) if parallel => {
                if below(d - r, p.linear()) {
                    return Err(bad());
                }
                let slope = minor * signed(axis.dot(z), p.angular())?;
                extent += (extent + main) / minor;
                Law::Cone {
                    offset: d,
                    radius: main,
                    slope,
                }
            }
            Surface::Cone(c) if !orthogonal => Law::Skew(skew::Skew::new(&frame, r, c, q, p)?),
            Surface::Cone(_) => {
                // In this frame the cone axis is Y. Its positive nappe
                // requires both factors R+mY ± X to be positive.
                let x = delta.dot(frame.x());
                let radius = main + minor * delta.dot(frame.y());
                extent += radius.abs() + minor * r;
                product(
                    Wave(radius - x, -r, r * minor),
                    Wave(radius + x, r, r * minor),
                    None,
                )?
            }
            Surface::Sphere(_) => {
                extent += minor;
                product(
                    Wave((minor - d) * (minor + d) - r * r, -twice, 0.),
                    one,
                    None,
                )?
            }
            Surface::Spindle(_) if parallel => {
                extent += minor;
                Law::Product(Product::spindle(d, r, main, minor, q, p)?)
            }
            Surface::Torus(_) if parallel => {
                let inner = main - minor;
                let outer = main + minor;
                let denominator = Denominator { d, inner, outer };
                extent += minor;
                let gap = ((d - r).abs() - inner).abs() + (d + r - outer).abs();
                if below(gap, p.solver()) {
                    // Equal offsets give (outer²-rho²)(rho²-inner²)
                    // = (2dr sin u)². Keep the signed factor across the
                    // two isolated contacts, selecting it at the seed.
                    let side = signed(q.z, p.linear())? * signed(q.y, p.linear())?;
                    Law::ParallelTouch(denominator, side)
                } else {
                    product(
                        Wave((outer - d) * (outer + d) - r * r, -twice, 0.),
                        Wave((d - inner) * (d + inner) + r * r, twice, 0.),
                        Some(denominator),
                    )?
                }
            }
            Surface::Torus(_)
                if !below((r - minor).abs() + delta.dot(frame.y()).abs(), p.solver()) =>
            {
                extent += main + minor;
                Law::Crossed(crossed::Crossed::new(
                    r,
                    main,
                    minor,
                    delta.dot(frame.x()),
                    delta.dot(frame.y()),
                    q,
                    p,
                )?)
            }
            Surface::Torus(_) => {
                let offset = delta.dot(frame.x());
                extent += main + minor;
                // At equal radii in the torus midplane, rho-R = ±r cos u.
                // Thus the axial square factors into a constant and a
                // single sinusoid, even for a cut ending at tangency.
                let rho = (q.x + offset).hypot(q.z);
                let k = signed(rho - main, p.linear())? * signed(q.x, p.linear())?;
                let a = main - k * offset;
                let b = main + k * offset;
                if !positive(I::point(a) - I::point(p.linear())) {
                    return Err(bad());
                }
                product(Wave(a, 0., 0.), Wave(b, k * 2. * r, 0.), None)?
            }
            _ => return Err(bad()),
        };
        // The angular guard is applied to the entire section. Replacing
        // nearly parallel or perpendicular input axes by their common
        // frame must contribute less than a solver unit of position error.
        let tilt = if matches!(law, Law::Skew(_)) {
            0.
        } else if parallel {
            axis.cross(z).length()
        } else {
            (frame.y() - z).length()
        };
        if !extent.is_finite() || !below(extent * tilt, p.solver()) {
            return Err(bad());
        }
        let mut section = Self {
            frame,
            radius: r,
            law,
            direction: 1.,
        };
        let witness = section.eval(section.parameter(seed));
        if !witness.point.is_finite()
            || !witness.d1.is_finite()
            || witness.point.distance(seed) > p.linear()
        {
            return Err(Error::invalid_argument(
                "section seed off cylinder or support",
            ));
        }
        let unit = |v: Vec3| v.normalized(p.solver()).ok_or_else(bad);
        let n = unit(frame.x() * q.x + frame.y() * q.y)?;
        let v = seed - center;
        if matches!(other, Surface::Cone(_))
            && !positive(
                I::point(main) + I::point(minor) * I::point(v.dot(z)) - I::point(p.solver()),
            )
        {
            return Err(bad());
        }
        let radial = v - z * v.dot(z);
        let m = match other {
            Surface::Cone(_) => unit(unit(radial)? - z * minor)?,
            Surface::Sphere(_) => unit(v)?,
            Surface::Torus(_) | Surface::Spindle(_) => unit(v - unit(radial)? * main)?,
            _ => return Err(bad()),
        };
        let alignment = unit(witness.d1)?.dot(n.cross(m));
        section.direction = signed(alignment, p.angular())? * if reverse { -1. } else { 1. };
        Ok(section)
    }

    /// One turn around a regular component or a finite axial interval.
    pub const fn range(&self) -> ParamRange {
        match self.law {
            Law::Tangent(c) => c.range,
            Law::Meridian(_) => ParamRange::bounded(0., std::f64::consts::PI),
            _ => ParamRange::FULL_TURN,
        }
    }

    /// Inverse at a point on the selected component. This need not be the
    /// closest parameter for a point outside the intersection.
    pub fn parameter(&self, point: Point3) -> f64 {
        let q = self.frame.to_local(point);
        let t = match self.law {
            Law::Product(product) => product.parameter(self.radius, q),
            Law::Skew(curve) => curve.parameter(self.radius, q),
            Law::Crossed(curve) => curve.parameter(self.radius, q),
            Law::Tangent(c) => return c.range.normalize(q.z * self.direction),
            Law::Meridian(c) => return c.parameter(q, self.direction),
            _ => q.y.atan2(q.x),
        };
        (self.direction * t).rem_euclid(TAU)
    }

    /// Evaluate position and exact first derivative of the section.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let r = self.radius;
        let input = t;
        let t = t * self.direction;
        let (u, du, h, dh) = match self.law {
            Law::Cone {
                offset,
                radius,
                slope,
            } => {
                let (s, c) = t.sin_cos();
                let rho = (offset + r * c).hypot(r * s);
                (
                    t,
                    1.,
                    (rho - radius) / slope,
                    -offset * r * s / (rho * slope),
                )
            }
            Law::Product(product) => product.eval(r, t),
            Law::Skew(curve) => curve.eval(r, t),
            Law::Tangent(curve) => {
                let (point, tangent) = curve.eval(r, t);
                return CurveDerivs {
                    point: self.frame.to_world(point),
                    d1: self.frame.vector_to_world(tangent) * self.direction,
                };
            }
            Law::Crossed(curve) => {
                let (point, tangent) = curve.eval(r, t);
                return CurveDerivs {
                    point: self.frame.to_world(point),
                    d1: self.frame.vector_to_world(tangent) * self.direction,
                };
            }
            Law::ParallelTouch(d, k) => {
                let (h, dh) = height::parallel_touch(d, r, k, t);
                (t, 1., h, dh)
            }
            Law::Meridian(m) => {
                let (q, d) = m.eval(r, self.range().normalize(input), self.direction);
                return CurveDerivs {
                    point: self.frame.to_world(q),
                    d1: self.frame.vector_to_world(d),
                };
            }
        };
        let (s, c) = u.sin_cos();
        CurveDerivs {
            point: self.frame.to_world(Vec3::new(r * c, r * s, h)),
            d1: self
                .frame
                .vector_to_world(Vec3::new(-r * s * du, r * c * du, dh))
                * self.direction,
        }
    }
}

#[cfg(test)]
mod tests;
