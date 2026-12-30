//! A spatial curve given exactly by a UV spline and its support.
//! The support owns its data. Store-local geometry IDs cannot escape here.

use crate::{
    BCurve, BSurface, Cone, Curve, CurveDerivs, Cylinder, ParamRange, Plane, Sphere, Surface, Torus,
};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval, Point3, Sign, Vec3};

#[derive(Clone, Debug, PartialEq)]
enum Support {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Spindle(crate::Spindle),
    Patch(BSurface),
    Offset(Box<crate::NormalOffset>),
    RollingBall(Box<crate::RollingBall>),
    Sweep(Curve, Vec3),
    Spin(Curve, Point3, Vec3),
}

/// The image of a UV curve under a surface parameterization. Domain and
/// orientation come from the UV spline, including its nonuniform knots.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceTrace {
    support: Support,
    uv: BCurve,
}

impl SurfaceTrace {
    /// Lift a UV spline on a self-contained surface. The convex hull of its
    /// poles must stay in the support's nonperiodic parameter ranges.
    pub fn new(surface: &Surface, uv: BCurve) -> Result<Self> {
        let (u, v) = surface.intrinsic_ranges().ok_or_else(|| {
            Error::unimplemented("trace needs the profile of a procedural surface")
        })?;
        check_domain(&uv, u, v)?;
        let support = match surface {
            Surface::Plane(s) => Support::Plane(*s),
            Surface::Cylinder(s) => Support::Cylinder(*s),
            Surface::Cone(s) => Support::Cone(*s),
            Surface::Sphere(s) => Support::Sphere(*s),
            Surface::Torus(s) => Support::Torus(*s),
            Surface::Spindle(s) => Support::Spindle(*s),
            Surface::BSurface(s) => Support::Patch(s.clone()),
            Surface::Offset(s) => Support::Offset(s.clone()),
            Surface::RollingBall(s) => Support::RollingBall(s.clone()),
            _ => return Err(Error::unimplemented("unsupported trace surface")),
        };
        Ok(Self { support, uv })
    }

    /// Compose a UV spline with an extrusion using the same translation
    /// vector as the owning surface. The profile is stored by value.
    pub fn swept(profile: &Curve, direction: Vec3, uv: BCurve) -> Result<Self> {
        if !direction.is_finite()
            || Interval::point(direction.length()).sign() != Some(Sign::Positive)
        {
            return Err(Error::invalid_argument("invalid trace sweep direction"));
        }
        if matches!(profile, Curve::SurfaceTrace(_) | Curve::PairedTrace(_)) {
            return Err(Error::unimplemented("nested trace sweep"));
        }
        check_domain(&uv, profile.range(), ParamRange::UNBOUNDED)?;
        Ok(Self {
            support: Support::Sweep(profile.clone(), direction),
            uv,
        })
    }

    /// Lift a trim on a surface of revolution. U is the generator
    /// parameter and V the rotation angle about the supplied unit axis.
    pub fn spun(
        profile: &Curve,
        origin: Point3,
        axis: Vec3,
        uv: BCurve,
        precision: &Precision,
    ) -> Result<Self> {
        if !origin.is_finite()
            || !axis.is_finite()
            || (axis.length() - 1.).abs() > precision.angular()
        {
            return Err(Error::invalid_argument("invalid trace revolution axis"));
        }
        if matches!(profile, Curve::SurfaceTrace(_) | Curve::PairedTrace(_)) {
            return Err(Error::unimplemented("nested trace revolution"));
        }
        check_domain(&uv, profile.range(), ParamRange::FULL_TURN)?;
        Ok(Self {
            support: Support::Spin(profile.clone(), origin, axis),
            uv,
        })
    }

    /// Restrict a non-wrapping interval in the original parameter.
    pub fn trim(&self, span: [f64; 2]) -> Result<Self> {
        Ok(Self {
            support: self.support.clone(),
            uv: self.uv.trim(span)?,
        })
    }

    /// Underlying UV spline.
    pub fn parameter_curve(&self) -> &BCurve {
        &self.uv
    }

    /// Parameter interval inherited from the UV spline.
    pub fn range(&self) -> ParamRange {
        self.uv.range()
    }

    /// Evaluate S(u(t), v(t)) and its first derivative using the chain rule.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        self.compose(self.uv.eval(t))
    }

    pub(crate) fn upper_limit(&self) -> CurveDerivs {
        self.compose(self.uv.upper_limit())
    }

    /// Verify the spatial end limits, independently of the UV periodic
    /// flag. A small UV gap can expand on a large or steep support.
    pub fn check_closure(&self, precision: &Precision) -> Result<()> {
        let first = self.eval(self.range().lo).point;
        // Evaluating a periodic curve at hi would wrap to lo.
        let last = self.upper_limit().point;
        if !crate::paired_trace::seam_closed(first, last, precision) {
            return Err(Error::unimplemented("open spatial surface trace seam"));
        }
        Ok(())
    }

    fn compose(&self, q: CurveDerivs) -> CurveDerivs {
        let (u, v) = (q.point.x, q.point.y);
        let d = match &self.support {
            Support::Plane(s) => s.eval(u, v),
            Support::Cylinder(s) => s.eval(u, v),
            Support::Cone(s) => s.eval(u, v),
            Support::Sphere(s) => s.eval(u, v),
            Support::Torus(s) => s.eval(u, v),
            Support::Spindle(s) => s.eval(u, v),
            Support::Patch(s) => s.eval(u, v),
            Support::Offset(s) => s.eval(u, v),
            Support::RollingBall(s) => s.eval(u, v),
            Support::Spin(profile, origin, axis) => {
                let c = profile.eval(u);
                let (sin, cos) = v.sin_cos();
                let rotate =
                    |w: Vec3| w * cos + axis.cross(w) * sin + *axis * (axis.dot(w) * (1. - cos));
                let rel = rotate(c.point - *origin);
                return CurveDerivs {
                    point: *origin + rel,
                    d1: rotate(c.d1) * q.d1.x + axis.cross(rel) * q.d1.y,
                };
            }
            Support::Sweep(profile, axis) => {
                let c = profile.eval(u);
                return CurveDerivs {
                    point: c.point + *axis * v,
                    d1: c.d1 * q.d1.x + *axis * q.d1.y,
                };
            }
        };
        CurveDerivs {
            point: d.point,
            d1: d.du * q.d1.x + d.dv * q.d1.y,
        }
    }
}

fn check_domain(uv: &BCurve, u: ParamRange, v: ParamRange) -> Result<()> {
    let outside = |x: f64, r: ParamRange| !r.periodic && (x < r.lo || x > r.hi);
    if uv.points().iter().any(|q| {
        Interval::point(q.z).sign() != Some(Sign::Zero) || outside(q.x, u) || outside(q.y, v)
    }) {
        return Err(Error::invalid_argument(
            "UV trace poles outside the parameter domain",
        ));
    }
    Ok(())
}
