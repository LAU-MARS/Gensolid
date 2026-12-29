//! Tangency on a regular offset intersection. Each contact point is
//! obtained by moving the centre back along the support normal.

use super::*;
use crate::{Plane, QuadricSection, Torus, TorusSection};

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Path {
    Cross(CylinderSection),
    Plane(TorusSection),
    CircleTube(QuadricSection),
}

impl Path {
    pub(super) fn eval(&self, u: f64) -> CurveDerivs {
        match self {
            Self::Cross(c) => c.eval(u),
            Self::Plane(c) => c.eval(u),
            Self::CircleTube(c) => c.eval(u),
        }
    }
    pub(super) fn parameter(&self, q: Point3) -> f64 {
        match self {
            Self::Cross(c) => c.parameter(q),
            Self::Plane(c) => c.parameter(q),
            Self::CircleTube(c) => c.parameter(q),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Support {
    Plane(Plane),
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
        let gap = (actual.radius() - (c.radius() + self.offset)).abs();
        let angle = f.z().cross(g.z()).length();
        let shift = (g.origin() - f.origin()).cross(f.z()).length();
        gap + shift + angle * p.size() < p.linear() && angle <= p.angular()
    }

    // Return the support normal at a point on the original surface
    // (offset=0) or on the centre locus (offset=self.offset).
    fn normal(&self, q: Point3, d: Vec3, offset: f64) -> (Vec3, Vec3) {
        let flatten = |v: Vec3, z: Vec3| v - z * z.dot(v);
        match self.support {
            Support::Plane(s) => (s.frame().z(), Vec3::ZERO),
            Support::Cylinder(c) => {
                let f = c.frame();
                let radius = c.radius() + offset;
                (
                    flatten(q - f.origin(), f.z()) / radius,
                    flatten(d, f.z()) / radius,
                )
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
        let other = 1 - which;
        let make = |reverse| -> Result<(Path, Support)> {
            match supports[other] {
                Surface::Cylinder(c) => {
                    let section = Cylinder::new(*c.frame(), c.radius() + offsets[other], p)?;
                    // For parallel axes the normals are collinear only at
                    // a tangency of the projected cylinder circle with a
                    // radial extremum of the torus. Exclude such roots for
                    // the entire turn before dividing by the normal product.
                    let axis = torus.frame().z();
                    let angle = axis.cross(c.frame().z()).length();
                    if angle > p.angular() || angle * p.size() > p.linear() {
                        return Err(unsupported());
                    }
                    let d = (c.frame().origin() - torus.frame().origin())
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
                        f.origin() + f.z() * offsets[other],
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
            Radial {
                support: Support::Torus(torus),
                offset: offsets[which],
            },
            Radial {
                support: s,
                offset: offsets[other],
            },
        ];
        if which == 1 {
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
