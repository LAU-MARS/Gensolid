//! Regular intersections of two non-parallel cylinders. The projection
//! onto the common normal determines whether the intersection has one or
//! two components. At internal tangency XT can instead transmit a bounded
//! regular arc ending at the singular point.

use crate::{CurveDerivs, Cylinder, ParamRange};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval, Point3, Sign, Vec3};
use std::f64::consts::TAU;

mod bounds;

#[derive(Clone, Debug, PartialEq)]
enum Branch {
    // Each generator of the smaller cylinder meets the larger one twice.
    Through {
        root_sign: f64,
    },
    Terminated {
        root_sign: f64,
        transverse: Vec3,
        range: ParamRange,
    },
    // Partial overlap. The two square roots change signs at opposite ends.
    Oval {
        distance: f64,
        span: f64,
        transverse: Vec3,
    },
}

/// One component or a bounded regular arc of a cylinder-cylinder intersection.
#[derive(Clone, Debug, PartialEq)]
pub struct CylinderSection {
    small: Cylinder,
    large: Cylinder,
    normal: Vec3,
    along: Vec3,
    slope: f64,
    branch: Branch,
    orientation: f64,
}

fn coords(v: Vec3) -> [Interval; 3] {
    [v.x, v.y, v.z].map(Interval::point)
}

fn dot(a: [Interval; 3], b: [Interval; 3]) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl CylinderSection {
    /// Domain of a complete component or of an arc with a singular limit.
    pub fn range(&self) -> ParamRange {
        match self.branch {
            Branch::Terminated { range, .. } => range,
            _ => ParamRange::FULL_TURN,
        }
    }

    /// Recover an internally tangent section only with explicit directed
    /// limits and a regular witness. At the double point the two possible
    /// tangents must not be silently joined into a periodic curve.
    pub fn terminated(
        first: Cylinder,
        second: Cylinder,
        seed: Point3,
        limits: [Point3; 2],
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let bad = || Error::unimplemented("unsupported cylinder section termination");
        let (small, large, swapped) = if first.radius().total_cmp(&second.radius()).is_gt() {
            (second, first, true)
        } else {
            (first, second, false)
        };
        let (a, b) = (small.frame(), large.frame());
        let (r, big) = (small.radius(), large.radius());
        let axis = b.z().cross(a.z()).normalized(p.angular()).ok_or_else(bad)?;
        let delta = a.origin() - b.origin();
        let side = match dot(coords(delta), coords(axis)).sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(bad()),
        };
        let normal = axis * side;
        let i = Interval::point;
        let gap = i(big) - i(r);
        let mismatch = dot(coords(delta), coords(normal)) - gap;
        // Decimal transmit round-off at the contact is accepted only
        // inside the solver budget; ambiguous nearby open cuts are refused.
        let budget = i(p.solver().min(big * p.angular()));
        if (gap - i(p.linear())).sign() != Some(Sign::Positive)
            || (budget - mismatch).sign() != Some(Sign::Positive)
            || (budget + mismatch).sign() != Some(Sign::Positive)
        {
            return Err(bad());
        }
        let transverse = a.z().cross(normal);
        let along = normal.cross(b.z());
        let slope = a.z().dot(along);
        let root_sign = match dot(coords(seed - b.origin()), coords(along)).sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(bad()),
        };
        let orientation = if reverse ^ swapped {
            side * root_sign
        } else {
            -side * root_sign
        };
        let mut s = Self {
            small,
            large,
            normal,
            along,
            slope,
            orientation,
            branch: Branch::Terminated {
                root_sign,
                transverse,
                range: ParamRange::bounded(0., TAU),
            },
        };
        let tip = s.eval(0.).point;
        let lo = if tip.distance(limits[0]) <= p.linear() {
            0.
        } else {
            s.parameter(limits[0])
        };
        let hi = if tip.distance(limits[1]) <= p.linear() {
            TAU
        } else {
            s.parameter(limits[1])
        };
        if !tip.is_finite()
            || !seed.is_finite()
            || tip.distance(seed) <= p.linear()
            || (i(hi) - i(lo) - i(p.angular())).sign() != Some(Sign::Positive)
        {
            return Err(bad());
        }
        s.branch = Branch::Terminated {
            root_sign,
            transverse,
            range: ParamRange::bounded(lo, hi),
        };
        for (t, q) in [(lo, limits[0]), (hi, limits[1]), (s.parameter(seed), seed)] {
            let d = s.eval(t);
            if !q.is_finite()
                || !d.point.is_finite()
                || !d.d1.is_finite()
                || d.point.distance(q) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(s)
    }
    /// Ordered carriers of the certified component, for contact validation.
    pub(crate) fn cylinders(&self) -> [Cylinder; 2] {
        [self.small, self.large]
    }

    /// Construct the branch through the seed. Its tangent follows the cross
    /// product of the first and second outward normals unless reversed.
    /// Tangencies, parallel axes and ambiguous roots are rejected.
    pub fn new(
        first: Cylinder,
        second: Cylinder,
        seed: Point3,
        reverse: bool,
        p: &Precision,
    ) -> Result<Self> {
        let unsupported =
            || Error::unimplemented("cylinder section has no certified regular component");
        if !seed.is_finite() {
            return Err(Error::invalid_argument("non-finite cylinder section seed"));
        }
        // Choosing a parameterization only. Both orders work for equal radii.
        let (small, large, swapped) = if first.radius().total_cmp(&second.radius()).is_gt() {
            (second, first, true)
        } else {
            (first, second, false)
        };
        let (a, b) = (small.frame(), large.frame());
        let [x, y, z] = coords(b.z());
        let [u, v, w] = coords(a.z());
        let n = [y * w - z * v, z * u - x * w, x * v - y * u];
        let n2 = dot(n, n);
        let origin = coords(a.origin() - Point3::ORIGIN);
        let offset = coords(b.origin() - Point3::ORIGIN);
        let delta = std::array::from_fn(|i| origin[i] - offset[i]);
        // |delta . n| / |n| is the axis separation. Clear the denominator
        // before squaring so the entire azimuth domain is tested at once.
        let (big, little, guard) = (
            Interval::point(large.radius()),
            Interval::point(small.radius()),
            Interval::point(p.linear()),
        );
        let gap = big - little - guard;
        let projection = dot(delta, n);
        let d2 = projection.sqr();
        let positive = |v: Interval| v.sign() == Some(Sign::Positive);
        if !positive(n2 - Interval::point(p.angular()).sqr()) {
            return Err(unsupported());
        }
        let axis = b
            .z()
            .cross(a.z())
            .normalized(p.angular())
            .ok_or_else(unsupported)?;
        let (normal, along, branch, direction) = if positive(gap) && positive(gap.sqr() * n2 - d2) {
            let along = axis.cross(b.z());
            let s = coords(seed - Point3::ORIGIN);
            let root_sign =
                match dot(std::array::from_fn(|i| s[i] - offset[i]), coords(along)).sign() {
                    Some(Sign::Positive) => 1.,
                    Some(Sign::Negative) => -1.,
                    _ => return Err(unsupported()),
                };
            (axis, along, Branch::Through { root_sign }, -root_sign)
        } else if positive(d2 - (big - little + guard).sqr() * n2)
            && positive(big + little - guard)
            && positive((big + little - guard).sqr() * n2 - d2)
        {
            let sign = match projection.sign() {
                Some(Sign::Positive) => 1.,
                Some(Sign::Negative) => -1.,
                _ => return Err(unsupported()),
            };
            let normal = axis * sign;
            let distance = (a.origin() - b.origin()).dot(normal);
            let span = large.radius() + small.radius() - distance;
            let transverse = a.z().cross(normal);
            (
                normal,
                b.z().cross(normal),
                Branch::Oval {
                    distance,
                    span,
                    transverse,
                },
                -sign,
            )
        } else {
            return Err(unsupported());
        };
        let slope = a.z().dot(along);
        let orientation = if reverse ^ swapped {
            -direction
        } else {
            direction
        };
        let section = Self {
            small,
            large,
            normal,
            along,
            slope,
            branch,
            orientation,
        };
        let q = section.eval(section.parameter(seed));
        if !q.point.is_finite() || !q.d1.is_finite() || q.point.distance(seed) > p.linear() {
            return Err(Error::invalid_argument(
                "cylinder section seed is not on both carriers",
            ));
        }
        Ok(section)
    }

    /// Parameter of a known point on this component. Off the intersection
    /// this inverse need not give an orthogonal projection.
    pub fn parameter(&self, point: Point3) -> f64 {
        let a = self.small.frame();
        let angle = match self.branch {
            Branch::Terminated {
                transverse, range, ..
            } => {
                let d = point - a.origin();
                let t = (self.orientation * d.dot(transverse).atan2(d.dot(self.normal)))
                    .rem_euclid(TAU);
                let near = |t: f64| (range.lo - t).max(t - range.hi).max(0.);
                let t = [t, t - TAU, t + TAU]
                    .into_iter()
                    .min_by(|a, b| near(*a).total_cmp(&near(*b)))
                    .unwrap_or(t);
                return range.normalize(t);
            }
            Branch::Through { .. } => {
                let q = a.to_local(point);
                q.y.atan2(q.x)
            }
            Branch::Oval {
                distance,
                transverse,
                ..
            } => {
                let da = point - a.origin();
                let db = point - self.large.frame().origin();
                let x = db
                    .dot(self.normal)
                    .max(distance - self.small.radius())
                    .min(self.large.radius());
                let s = da.dot(transverse) / (distance + self.small.radius() - x).sqrt();
                let c = db.dot(self.along) / (self.large.radius() + x).sqrt();
                s.atan2(c)
            }
        };
        (self.orientation * angle).rem_euclid(TAU)
    }

    /// Point and first derivative from the two cylinder equations.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let t = self.orientation * t;
        let (a, b) = (self.small.frame(), self.large.frame());
        let big = self.large.radius();
        let (base, derivative, root, droot) = match self.branch {
            Branch::Terminated {
                root_sign,
                transverse,
                ..
            } => {
                // x = R - 2 r sin²(t/2). Factor the vanishing square root
                // analytically to retain its one-sided derivative at the tip.
                let r = self.small.radius();
                let (sn, cs) = t.sin_cos();
                let (s, c) = (t * 0.5).sin_cos();
                let h = (r * (big - r * s * s)).sqrt();
                let scale = root_sign * self.orientation;
                (
                    a.origin() + (self.normal * cs + transverse * sn) * r,
                    (transverse * cs - self.normal * sn) * r,
                    scale * 2. * s * h,
                    scale * c * (h - r * r * s * s / h),
                )
            }
            Branch::Through { root_sign } => {
                let c = self.small.eval(t, 0.);
                let x = (c.point - b.origin()).dot(self.normal);
                let root = root_sign * ((big - x) * (big + x)).sqrt();
                (c.point, c.du, root, -x * c.du.dot(self.normal) / root)
            }
            Branch::Oval {
                distance,
                span,
                transverse,
            } => {
                // x ranges from d-r to R. Factoring both circle equations
                // and using sin²(t) avoids a singularity at either turn.
                let (s, c) = t.sin_cos();
                let x = distance - self.small.radius() + span * s * s;
                let dx = 2. * span * s * c;
                let ra = (distance + self.small.radius() - x).sqrt();
                let rb = (big + x).sqrt();
                let scale = span.sqrt();
                let y = scale * s * ra;
                let dy = scale * (c * ra - s * dx / (2. * ra));
                (
                    a.origin() + self.normal * (x - distance) + transverse * y,
                    self.normal * dx + transverse * dy,
                    scale * c * rb,
                    scale * (-s * rb + c * dx / (2. * rb)),
                )
            }
        };
        let h = (root - (base - b.origin()).dot(self.along)) / self.slope;
        let dh = (droot - derivative.dot(self.along)) / self.slope;
        CurveDerivs {
            point: base + a.z() * h,
            d1: (derivative + a.z() * dh) * self.orientation,
        }
    }
}
