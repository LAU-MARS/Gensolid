//! A plane section of a tensor-product normal offset, represented by
//! its own u parameter and the unique transverse v root at each u.
use super::*;
use gensolid_math::{Interval as I, Sign};

impl NormalOffset {
    // Long helical surfaces can contain dozens of turns between uniform
    // seeds. A control point suggests a local starting parameter only.
    // Always verify incidence on the actual offset before returning.
    pub(super) fn incident(
        &self,
        patch: &BSurface,
        q: Point3,
        p: &Precision,
    ) -> Option<SurfaceProjection> {
        let (_, nv) = patch.counts();
        let (a, b) = patch.degrees();
        let (ku, kv) = patch.knots();
        let (ur, vr) = patch.ranges();
        let mut best = f64::INFINITY;
        let mut index = 0;
        for (i, &x) in patch.points().iter().enumerate() {
            let r = (x - q).length_squared();
            if r < best {
                best = r;
                index = i;
            }
        }
        let greville =
            |k: &[f64], d: usize, i: usize| k[i + 1..=i + d].iter().sum::<f64>() / (d as f64);
        let mut u = ur.normalize(greville(ku, a, index / nv));
        let mut v = vr.normalize(greville(kv, b, index % nv));
        for _ in 0..16 {
            let s = self.eval(u, v);
            let r = q - s.point;
            if r.length() <= p.solver() {
                return Some(SurfaceProjection {
                    u,
                    v,
                    point: s.point,
                    distance: r.length(),
                    kind: ProjectionKind::NumericalCandidate,
                });
            }
            let n = s.du.cross(s.dv);
            let du = r.dot(s.dv.cross(n)) / n.length_squared();
            let dv = r.dot(n.cross(s.du)) / n.length_squared();
            let (a, b) = (ur.normalize(u + du), vr.normalize(v + dv));
            if !a.is_finite()
                || !b.is_finite()
                || (a.to_bits() == u.to_bits() && b.to_bits() == v.to_bits())
            {
                break;
            }
            (u, v) = (a, b);
        }
        None
    }
}

fn increasing(a: f64, b: f64) -> bool {
    (I::point(b) - I::point(a)).sign() == Some(Sign::Positive)
}

impl OffsetSection {
    /// Select a complete transverse graph by the directed XT chart.
    /// The witnesses only select the oriented interval, never its shape.
    pub fn patch_plane(
        surface: &NormalOffset,
        plane: crate::Plane,
        orientation: f64,
        chart: &[Point3],
        p: &Precision,
    ) -> Result<Self> {
        let Basis::Patch(patch) = &surface.basis else {
            return Err(unsupported());
        };
        if !(2..=4096).contains(&chart.len()) || !orientation.is_finite() {
            return Err(unsupported());
        }
        let f = plane.frame();
        let (ur, vr) = patch.ranges();
        let start = surface.eval(ur.lo, vr.lo);
        // This is only a proposal; the interval certificate verifies
        // both boundary signs and the sign at every potential root.
        let slope = if (start.point - f.origin()).dot(f.z()).is_sign_negative() {
            1.
        } else {
            -1.
        };
        certificate::plane::certify(surface, plane, slope, p)?;
        // (Su x Sv) x N = Sv F_u - Su F_v.
        let reverse = match (I::point(orientation) * I::point(slope)).sign() {
            Some(Sign::Positive) => true,
            Some(Sign::Negative) => false,
            _ => return Err(unsupported()),
        };
        let sign = if reverse { -1. } else { 1. };
        let closed = chart[0] == chart[chart.len() - 1];
        if closed && !ur.periodic {
            return Err(unsupported());
        }
        let mut params = Vec::with_capacity(chart.len());
        let mut shift = 0.;
        for &q in chart {
            if !q.is_finite() {
                return Err(unsupported());
            }
            let r = surface.project(q, p)?;
            if !r.distance.is_finite() || r.distance > p.linear() {
                return Err(unsupported());
            }
            let mut t = sign * r.u + shift;
            if let Some(&prev) = params.last() {
                if let Some(period) = ur.period() {
                    if !increasing(prev, t) {
                        shift += period;
                        t = sign * r.u + shift;
                    }
                    if !increasing(t - prev, period * 0.5) {
                        return Err(unsupported());
                    }
                }
                if !increasing(prev, t) {
                    return Err(unsupported());
                }
            }
            params.push(t);
        }
        let (lo, hi) = (params[0], params[params.len() - 1]);
        if let Some(period) = ur.period() {
            if closed {
                if shift.to_bits() != period.to_bits() {
                    return Err(unsupported());
                }
            } else if !increasing(hi - lo, period) {
                return Err(unsupported());
            }
        }
        let range = ParamRange {
            lo,
            hi,
            periodic: closed,
        };
        let mut knots = vec![lo, hi];
        for &k in patch.knots().0 {
            if k < ur.lo || k > ur.hi {
                continue;
            }
            for t in [sign * k, sign * k + shift] {
                if t > lo && t < hi {
                    knots.push(t);
                }
            }
        }
        knots.sort_by(f64::total_cmp);
        knots.dedup_by(|a, b| a.to_bits() == b.to_bits());
        let result = Self {
            surface: surface.clone(),
            plane,
            axis: Vec3::ZERO,
            graph: Some(slope),
            range,
            knots,
            reverse,
            precision: *p,
        };
        for (t, &q) in params.into_iter().zip(chart) {
            let a = result.eval(t);
            if !a.point.is_finite() || !a.d1.is_finite() || a.point.distance(q) > p.linear() {
                return Err(unsupported());
            }
        }
        Ok(result)
    }

    pub(crate) fn graph_parameter(&self, q: Point3, base: bool) -> Option<f64> {
        self.graph?;
        let Basis::Patch(patch) = &self.surface.basis else {
            return None;
        };
        let s = if base {
            project::closest_on_spline_patch(patch, q, &self.precision).ok()?
        } else {
            self.surface.project(q, &self.precision).ok()?
        };
        let mut t = if self.reverse { -s.u } else { s.u };
        if let Some(period) = patch.ranges().0.period() {
            t = self.range.lo + (t - self.range.lo).rem_euclid(period);
        }
        Some(self.range.normalize(t))
    }
    pub(super) fn eval_graph(&self, t: f64) -> (CurveDerivs, Vec3, Vec3) {
        let sign = if self.reverse { -1. } else { 1. };
        let u = sign * self.range.normalize(t);
        let r = self.surface.ranges().1;
        let (mut lo, mut hi) = (r.lo, r.hi);
        let f = self.plane.frame();
        let n = f.z();
        let mut v = lo.midpoint(hi);
        let mut best = None;
        let mut error = f64::INFINITY;
        for step in 0..64 {
            let a = self.surface.eval(u, v);
            let y = n.dot(a.point - f.origin());
            let dy = n.dot(a.dv);
            if y.abs() < error {
                error = y.abs();
                let slope = n.dot(a.du) / dy;
                let curve = CurveDerivs {
                    point: a.point,
                    d1: (a.du - a.dv * slope) * sign,
                };
                if let Basis::Patch(patch) = &self.surface.basis {
                    let b = patch.eval(u, v);
                    best = Some((
                        curve,
                        b.point - curve.point,
                        (b.du - b.dv * slope) * sign - curve.d1,
                    ));
                }
            }
            if error <= self.precision.solver() * 0.125 {
                break;
            }
            // For the certified monotone crossing the sign of F_v at
            // the root is known even away from the zero set.
            if y.is_sign_positive() == self.graph.is_some_and(|s| s.is_sign_positive()) {
                hi = v;
            } else {
                lo = v;
            }
            let next = v - y / dy;
            v = if step < 8 && lo < next && next < hi {
                next
            } else {
                lo.midpoint(hi)
            };
        }
        best.filter(|_| error <= self.precision.solver())
            .unwrap_or((
                CurveDerivs {
                    point: Point3::new(f64::NAN, 0., 0.),
                    d1: Vec3::ZERO,
                },
                Vec3::ZERO,
                Vec3::ZERO,
            ))
    }
}
