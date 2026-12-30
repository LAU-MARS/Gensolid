//! Curves.

use std::f64::consts::TAU;

use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Frame, Point3, Vec3};

use crate::nurbs::BCurve;
use crate::param::ParamRange;

/// Point and first derivative of a curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveDerivs {
    /// Position.
    pub point: Point3,
    /// First derivative with respect to the parameter.
    pub d1: Vec3,
}

/// Infinite line `origin + t * direction`, with unit `direction`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    origin: Point3,
    direction: Vec3,
}

impl Line {
    /// Creates a line; `direction` is normalised.
    pub fn new(origin: Point3, direction: Vec3, precision: &Precision) -> Result<Self> {
        if !origin.is_finite() {
            return Err(Error::invalid_argument("line origin is not finite"));
        }
        let direction = direction
            .normalized(precision.degenerate_length())
            .ok_or_else(|| Error::degenerate("line direction has zero length"))?;
        Ok(Self { origin, direction })
    }

    /// Line through two distinct points, parameterised by arc length from `a`.
    pub fn through(a: Point3, b: Point3, precision: &Precision) -> Result<Self> {
        Self::new(a, b - a, precision)
    }

    /// Point at `t = 0`.
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    /// Unit direction.
    pub const fn direction(&self) -> Vec3 {
        self.direction
    }

    /// Point and derivative at `t`.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        CurveDerivs {
            point: self.origin + self.direction * t,
            d1: self.direction,
        }
    }

    /// Parameter of the closest point to `p`.
    pub fn closest_param(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.direction)
    }
}

/// A half-line retaining the parameter of its supporting line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ray {
    line: Line,
    end: f64,
    increasing: bool,
}
impl Ray {
    /// Keep the parameters above the endpoint if increasing, below otherwise.
    pub fn new(line: Line, end: f64, increasing: bool) -> Result<Self> {
        if !end.is_finite() || !line.eval(end).point.is_finite() {
            return Err(Error::invalid_argument("nonfinite ray endpoint"));
        }
        Ok(Self {
            line,
            end,
            increasing,
        })
    }
    /// Unrestricted support.
    pub const fn line(&self) -> &Line {
        &self.line
    }
    /// Parameter at the finite endpoint.
    pub const fn end(&self) -> f64 {
        self.end
    }
    /// Sign of parameter change from the endpoint into the ray.
    pub const fn direction(&self) -> f64 {
        if self.increasing { 1. } else { -1. }
    }
    /// Domain in the original parameter.
    pub const fn range(&self) -> ParamRange {
        if self.increasing {
            ParamRange::bounded(self.end, f64::INFINITY)
        } else {
            ParamRange::bounded(f64::NEG_INFINITY, self.end)
        }
    }
}

/// Circle in the `x`-`y` plane of `frame`, centred on its origin; `t` is the angle from `x`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle {
    frame: Frame,
    radius: f64,
}

impl Circle {
    /// Creates a circle; the radius must exceed linear precision.
    pub fn new(frame: Frame, radius: f64, precision: &Precision) -> Result<Self> {
        if !(radius.is_finite() && radius > precision.linear()) {
            return Err(Error::degenerate(
                "circle radius must exceed linear precision",
            ));
        }
        Ok(Self { frame, radius })
    }

    /// Frame: origin is the centre, `z` the axis.
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// Radius.
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// Point and derivative at angle `t`.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let (s, c) = t.sin_cos();
        let (x, y) = (self.frame.x(), self.frame.y());
        CurveDerivs {
            point: self.frame.origin() + (x * c + y * s) * self.radius,
            d1: (y * c - x * s) * self.radius,
        }
    }

    /// Angle in `[0, 2π)` of the closest point to `p` (0 for points on the axis).
    pub fn closest_param(&self, p: Point3) -> f64 {
        let local = self.frame.to_local(p);
        if local.x == 0.0 && local.y == 0.0 {
            return 0.0;
        }
        local.y.atan2(local.x).rem_euclid(TAU)
    }
}

/// Ellipse in the `x`-`y` plane of `frame`; the major axis lies along `x`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse {
    frame: Frame,
    major: f64,
    minor: f64,
}

impl Ellipse {
    /// Creates an ellipse with `major >= minor > linear precision`.
    pub fn new(frame: Frame, major: f64, minor: f64, precision: &Precision) -> Result<Self> {
        if !(minor.is_finite() && minor > precision.linear()) {
            return Err(Error::degenerate(
                "ellipse minor radius must exceed linear precision",
            ));
        }
        if !(major.is_finite() && major >= minor) {
            return Err(Error::invalid_argument(
                "ellipse major radius must be at least the minor",
            ));
        }
        Ok(Self {
            frame,
            major,
            minor,
        })
    }

    /// Frame: origin is the centre, `x` the major axis.
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// Major and minor radii.
    pub const fn radii(&self) -> (f64, f64) {
        (self.major, self.minor)
    }

    /// Point and derivative at `t`.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let (s, c) = t.sin_cos();
        let (x, y) = (self.frame.x(), self.frame.y());
        CurveDerivs {
            point: self.frame.origin() + x * (self.major * c) + y * (self.minor * s),
            d1: y * (self.minor * c) - x * (self.major * s),
        }
    }
}

/// An arc of a circle or ellipse parametrized by its original angle.
/// Angles may cross the zero meridian without being reduced modulo a turn.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConicArc {
    ellipse: Ellipse,
    range: ParamRange,
}

impl ConicArc {
    /// Restrict an ellipse to a nondegenerate, increasing angular span.
    pub fn new(ellipse: Ellipse, [lo, hi]: [f64; 2], p: &Precision) -> Result<Self> {
        use gensolid_math::{Interval, Sign};
        let span = Interval::point(hi) - Interval::point(lo);
        if !lo.is_finite()
            || !hi.is_finite()
            || (span - Interval::point(p.angular())).sign() != Some(Sign::Positive)
            || (Interval::point(TAU) - span).sign() != Some(Sign::Positive)
        {
            return Err(Error::invalid_argument("invalid conic arc limits"));
        }
        Ok(Self {
            ellipse,
            range: ParamRange::bounded(lo, hi),
        })
    }

    /// Underlying, unbounded-in-angle ellipse.
    pub const fn ellipse(&self) -> &Ellipse {
        &self.ellipse
    }
}

/// Every curve class of the kernel.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Curve {
    /// Infinite line.
    Line(Line),
    /// Half-line in the underlying line parameter.
    Ray(Ray),
    /// Full circle.
    Circle(Circle),
    /// Full ellipse.
    Ellipse(Ellipse),
    /// Circle or ellipse restricted to a finite angle interval.
    ConicArc(ConicArc),
    /// NURBS curve.
    BCurve(BCurve),
    /// One regular periodic branch of a cylinder/cylinder intersection.
    CylinderSection(Box<crate::CylinderSection>),
    /// One regular periodic branch of the intersection of a plane and torus.
    TorusSection(Box<crate::TorusSection>),
    /// Exact composition of a support and its parametric trim.
    SurfaceTrace(Box<crate::SurfaceTrace>),
    /// Centre curve of two oriented traces on a tolerant edge.
    PairedTrace(Box<crate::PairedTrace>),
    /// A regular component on a cylinder cut by a cone, sphere or torus.
    QuadricSection(Box<crate::QuadricSection>),
    /// Contact curve of a rolling-ball blend on its support.
    BlendContact(Box<crate::BlendContact>),
    /// Certified transverse section of a rolling-ball blend.
    BlendSection(Box<crate::BlendSection>),
    /// Plane cut through a regular offset extrusion.
    OffsetSection(Box<crate::OffsetSection>),
    /// Regular graph of a NURBS patch cut by a plane, quadric or ring torus.
    PatchSection(Box<crate::PatchSection>),
}

impl Curve {
    /// Parameter range.
    pub fn range(&self) -> ParamRange {
        match self {
            Self::Line(_) => ParamRange::UNBOUNDED,
            Self::Ray(r) => r.range(),
            Self::ConicArc(c) => c.range,
            Self::TorusSection(c) => c.range(),
            Self::Circle(_) | Self::Ellipse(_) => ParamRange::FULL_TURN,
            Self::BlendContact(c) => c.range(),
            Self::CylinderSection(c) => c.range(),
            Self::BCurve(c) => c.range(),
            Self::SurfaceTrace(c) => c.range(),
            Self::PairedTrace(c) => c.range(),
            Self::QuadricSection(c) => c.range(),
            Self::BlendSection(c) => c.range(),
            Self::OffsetSection(c) => c.range(),
            Self::PatchSection(c) => c.range(),
        }
    }

    /// Point and first derivative at `t`.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        match self {
            Self::Line(c) => c.eval(t),
            Self::Ray(r) => r.line.eval(r.range().normalize(t)),
            Self::Circle(c) => c.eval(t),
            Self::Ellipse(c) => c.eval(t),
            Self::ConicArc(c) => c.ellipse.eval(c.range.normalize(t)),
            Self::BCurve(c) => c.eval(t),
            Self::CylinderSection(c) => c.eval(t),
            Self::TorusSection(c) => c.eval(t),
            Self::SurfaceTrace(c) => c.eval(t),
            Self::PairedTrace(c) => c.eval(t),
            Self::QuadricSection(c) => c.eval(t),
            Self::BlendContact(c) => c.eval(t),
            Self::BlendSection(c) => c.eval(t),
            Self::OffsetSection(c) => c.eval(t),
            Self::PatchSection(c) => c.eval(t),
        }
    }

    /// Parameter knots or subdivision boundaries for tracing the curve.
    pub fn parameter_knots(&self) -> Option<&[f64]> {
        match self {
            Self::BCurve(c) => Some(c.knots()),
            Self::PatchSection(c) => Some(c.knots()),
            Self::BlendSection(c) => Some(c.knots()),
            Self::OffsetSection(c) => Some(c.knots()),
            Self::SurfaceTrace(c) => Some(c.parameter_curve().knots()),
            Self::PairedTrace(c) => Some(c.knots()),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_PI_2;

    use super::*;

    #[test]
    fn circle_eval_and_inverse() {
        let p = Precision::DEFAULT;
        let frame = Frame::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z, Vec3::X, &p).unwrap();
        let c = Circle::new(frame, 2.0, &p).unwrap();
        let d = c.eval(FRAC_PI_2);
        assert!(d.point.distance(Point3::new(1.0, 2.0, 0.0)) <= p.linear());
        assert!((d.d1 - Vec3::new(-2.0, 0.0, 0.0)).length() <= p.linear());
        assert!((c.closest_param(Point3::new(1.0, 5.0, 3.0)) - FRAC_PI_2).abs() <= p.angular());
    }

    #[test]
    fn rejects_degenerate_line() {
        let p = Precision::DEFAULT;
        assert!(Line::through(Point3::ORIGIN, Point3::ORIGIN, &p).is_err());
    }
}
