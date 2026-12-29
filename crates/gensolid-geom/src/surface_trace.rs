//! A spatial curve given exactly by a UV spline and its support.
//! The support owns its data. Store-local geometry IDs cannot escape here.

use crate::{
    BCurve, BSurface, Cone, Curve, CurveDerivs, Cylinder, ParamRange, Plane, Sphere, Surface, Torus,
};
use gensolid_core::{Error, Result};
use gensolid_math::{Interval, Sign, Vec3};

#[derive(Clone, Debug, PartialEq)]
enum Support {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Patch(BSurface),
    Sweep(Curve, Vec3),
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
            Surface::BSurface(s) => Support::Patch(s.clone()),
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

    fn compose(&self, q: CurveDerivs) -> CurveDerivs {
        let (u, v) = (q.point.x, q.point.y);
        let d = match &self.support {
            Support::Plane(s) => s.eval(u, v),
            Support::Cylinder(s) => s.eval(u, v),
            Support::Cone(s) => s.eval(u, v),
            Support::Sphere(s) => s.eval(u, v),
            Support::Torus(s) => s.eval(u, v),
            Support::Patch(s) => s.eval(u, v),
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
