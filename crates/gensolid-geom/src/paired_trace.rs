//! Centre curves of tolerant edges with two independent surface trims.

use crate::{Curve, CurveDerivs, ParamRange};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval, Point3, Sign, Vec3};

pub(crate) fn seam_closed(a: Point3, b: Point3, p: &Precision) -> bool {
    if !a.is_finite() || !b.is_finite() {
        return false;
    }
    let distance2 = [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
        .into_iter()
        .fold(Interval::point(0.), |d, (x, y)| {
            d + (Interval::point(x) - Interval::point(y)).sqr()
        });
    match (distance2 - Interval::point(p.linear()).sqr()).sign() {
        Some(Sign::Positive) => false,
        Some(_) => true,
        // Rounded enclosure straddles the session precision boundary.
        None => a.distance(b) <= p.linear(),
    }
}

fn at_limit(c: &Curve, hi: f64) -> CurveDerivs {
    // A UV seam can be close in parameter space but far apart in 3D.
    // Reading the wrapped value there would only compare the start to itself.
    if c.range().periodic && c.range().hi.to_bits() == hi.to_bits() {
        match c {
            Curve::BCurve(b) => return b.upper_limit(),
            Curve::SurfaceTrace(s) => return s.upper_limit(),
            _ => {}
        }
    }
    c.eval(hi)
}

/// At every common edge fraction the point is equidistant from the two
/// lifted trims. The caller establishes the orientation, regularity and
/// tolerance bound of the correspondence before attaching it to an edge.
#[derive(Clone, Debug, PartialEq)]
pub struct PairedTrace {
    sides: [(Curve, ParamRange); 2],
    knots: Vec<f64>,
    periodic: bool,
}

impl PairedTrace {
    /// Store two oriented carriers and their finite trimmed parameter ranges.
    /// The common parameter is the fraction of each trim, initially in [0, 1].
    pub fn new(a: Curve, ar: ParamRange, b: Curve, br: ParamRange) -> Result<Self> {
        let sides = [(a, ar), (b, br)];
        let mut knots = vec![0., 1.];
        for (curve, r) in &sides {
            let width = r.hi - r.lo;
            if !r.is_bounded()
                || !width.is_finite()
                || (Interval::point(r.hi) - Interval::point(r.lo)).sign() != Some(Sign::Positive)
            {
                return Err(Error::invalid_argument("invalid paired trace interval"));
            }
            let domain = curve.range();
            match curve {
                Curve::Line(_) => {}
                Curve::Circle(_) if width <= std::f64::consts::TAU => {}
                Curve::BCurve(_) | Curve::SurfaceTrace(_)
                    if r.lo >= domain.lo && r.hi <= domain.hi => {}
                Curve::BCurve(_) | Curve::SurfaceTrace(_) | Curve::Circle(_) => {
                    return Err(Error::invalid_argument(
                        "paired trace outside carrier domain",
                    ));
                }
                _ => return Err(Error::unimplemented("unsupported paired trace carrier")),
            }
            for &k in curve.parameter_knots().unwrap_or_default() {
                if k > r.lo && k < r.hi {
                    let t = (k - r.lo) / width;
                    if !(0. < t && t < 1.) {
                        return Err(Error::degenerate("paired trace knot collapsed at limit"));
                    }
                    knots.push(t);
                }
            }
            for q in [curve.eval(r.lo), at_limit(curve, r.hi)] {
                if !q.point.is_finite() || !(q.d1 * width).is_finite() {
                    return Err(Error::degenerate("non-finite paired trace limit"));
                }
            }
        }
        knots.sort_unstable_by(f64::total_cmp);
        knots.dedup_by(|u, v| u.to_bits() == v.to_bits());
        Ok(Self {
            sides,
            knots,
            periodic: false,
        })
    }

    /// Mark a full turn after checking both trims and their centre at the seam.
    /// The caller must independently establish that the trim covers one turn.
    pub fn into_periodic(mut self, p: &Precision) -> Result<Self> {
        for (curve, r) in &self.sides {
            if !seam_closed(curve.eval(r.lo).point, at_limit(curve, r.hi).point, p) {
                return Err(Error::unimplemented("open paired trace trim"));
            }
        }
        if !seam_closed(self.at(0.).point, self.at(1.).point, p) {
            return Err(Error::unimplemented("open paired trace seam"));
        }
        self.periodic = true;
        Ok(self)
    }

    /// Common parameter range of the two trims.
    pub const fn range(&self) -> ParamRange {
        ParamRange {
            lo: 0.,
            hi: 1.,
            periodic: self.periodic,
        }
    }

    /// Sorted union of both carriers' interior knots in common coordinates,
    /// including the endpoints.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Evaluate the centre and the derivative with respect to edge fraction.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        self.at(self.range().normalize(t))
    }

    fn at(&self, f: f64) -> CurveDerivs {
        let sample = |(curve, r): &(Curve, ParamRange)| {
            let width = r.hi - r.lo;
            let q = if f >= 1. {
                at_limit(curve, r.hi)
            } else {
                curve.eval(r.lo + width * f)
            };
            (q.point, q.d1 * width)
        };
        let (a, u) = sample(&self.sides[0]);
        let (b, v) = sample(&self.sides[1]);
        CurveDerivs {
            point: Point3::new(a.x.midpoint(b.x), a.y.midpoint(b.y), a.z.midpoint(b.z)),
            d1: Vec3::new(u.x.midpoint(v.x), u.y.midpoint(v.y), u.z.midpoint(v.z)),
        }
    }
}
