//! Chord coordinates of an intersection spine. The chart fixes the
//! parameter on the analytic curve. Its chords never replace the curve.
use super::{Path, RollingBall, Spine, trace};
use crate::{ParamRange, SurfaceDerivs};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Interval as I, Point3, Sign, Vec3};
use std::f64::consts::TAU;

#[cfg(test)]
mod tests;

fn bad() -> Error {
    Error::unimplemented("uncertified rolling-ball spine chart")
}
fn positive(v: I) -> bool {
    v.sign() == Some(Sign::Positive)
}
fn dot(x: Vec3, y: Vec3) -> I {
    I::point(x.x) * I::point(y.x) + I::point(x.y) * I::point(y.y) + I::point(x.z) * I::point(y.z)
}

#[derive(Clone, Debug, PartialEq)]
struct Span {
    native: ParamRange,
    source: ParamRange,
    start: Point3,
    axis: Vec3,
    scale: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Chart {
    ball: RollingBall,
    curve: Box<Path>,
    first: Span,
    rest: Vec<Span>,
    bounds: Option<[f64; 5]>,
    pub(super) transverse: ParamRange,
}

// The projection must be strictly increasing over every span, including
// between witnesses. Bound its velocity over a window by the mean value
// theorem using the whole-span acceleration enclosure.
fn inverse_bounds(
    curve: &Path,
    span: &Span,
    acc: f64,
    p: &Precision,
    budget: &mut usize,
) -> Result<[f64; 2]> {
    let i = I::point;
    let axis = span.axis;
    let accel = i(acc) * i(dot(axis, axis).hi().sqrt().next_up());
    let mut todo = vec![(span.native.lo, span.native.hi)];
    let mut lower = f64::INFINITY;
    while let Some((lo, hi)) = todo.pop() {
        *budget = budget.checked_sub(1).ok_or_else(bad)?;
        let mid = lo.midpoint(hi);
        let h = I::new(lo, hi).ok_or_else(bad)? - i(mid);
        let derivative = dot(curve.eval(mid).d1, axis);
        let slack = i(p.solver()) + accel * i(h.lo().abs().max(h.hi().abs()));
        if positive(derivative * i(0.5) - slack) {
            lower = lower.min((derivative - slack).lo());
        } else if lo < mid && mid < hi && positive(derivative) {
            todo.extend([(lo, mid), (mid, hi)]);
        } else {
            return Err(bad());
        }
    }
    let m = i(lower) * i(span.scale);
    if !positive(m) {
        return Err(bad());
    }
    let inverse = i((1. / m.lo()).next_up());
    Ok([
        inverse.hi(),
        (accel * i(span.scale) * inverse.sqr() * inverse).hi(),
    ])
}

impl Chart {
    pub(super) fn trace_bounds(&self) -> Result<[f64; 5]> {
        // The angle and its derivatives are multiplied by v. In Su and
        // Suv this contributes at most one power of v, in Suu at most two.
        let m = I::point(self.transverse.hi.max(-self.transverse.lo));
        let [du, dv, duu, duv, dvv] = self.bounds.ok_or_else(bad)?.map(I::point);
        Ok([du * m, dv, duu * m.sqr(), duv * m, dvv].map(I::hi))
    }

    pub(super) fn eval(&self, u: f64, v: f64) -> SurfaceDerivs {
        let n = self.rest.partition_point(|s| s.source.lo <= u);
        let span = if n == 0 {
            &self.first
        } else {
            &self.rest[n - 1]
        };
        let (mut lo, mut hi) = (span.native.lo, span.native.hi);
        let f = (u - span.source.lo) / (span.source.hi - span.source.lo);
        let mut t = if u <= span.source.lo {
            lo
        } else if u >= span.source.hi {
            hi
        } else {
            lo + (hi - lo) * f
        };
        // A bracket is always retained. Use Newton steps only when they
        // stay in that bracket and bisect to machine resolution otherwise.
        let distance = (u - span.source.lo) / span.scale;
        if lo < t && t < hi {
            for step in 0..(f64::MANTISSA_DIGITS + 12) {
                let c = self.curve.eval(t);
                let residual = (c.point - span.start).dot(span.axis) - distance;
                let next = t - residual / c.d1.dot(span.axis);
                if next.to_bits() == t.to_bits() {
                    break;
                }
                if residual.is_sign_positive() {
                    hi = t;
                } else {
                    lo = t;
                }
                t = if step < 10 && next > lo && next < hi {
                    next
                } else {
                    lo.midpoint(hi)
                };
                if t <= lo || t >= hi {
                    break;
                }
            }
        }
        let mut d = self.ball.eval(t, v);
        d.du = d.du / (span.scale * self.curve.eval(t).d1.dot(span.axis));
        d
    }
}

impl RollingBall {
    /// Recover the transmitted longitudinal coordinate of a rolling ball
    /// from its ordered intersection chart and first chord scale.
    pub fn with_spine_chart(
        self,
        points: &[Point3],
        origin: f64,
        initial_scale: f64,
        p: &Precision,
    ) -> Result<Self> {
        let i = I::point;
        if !(2..=4096).contains(&points.len())
            || !origin.is_finite()
            || !initial_scale.is_finite()
            || !positive(i(initial_scale))
            || !points.iter().all(|q| q.is_finite())
        {
            return Err(bad());
        }
        let curve = match &self.spine {
            Spine::Crossing { curve, .. } => curve.clone(),
            Spine::Swept { curve, .. } => Box::new(Path::Swept(curve.clone())),
            _ => return Err(bad()),
        };
        let natural = self.range;
        let project = |q: Point3, index: usize| {
            if let Path::Swept(c) = curve.as_ref()
                && (index == 0 || index == points.len() - 1)
            {
                return c.projected_limit(q, index == 0, p);
            }
            let t = curve.parameter(q);
            let t = if matches!(curve.as_ref(), Path::CircleTube(_)) && !natural.periodic {
                let t = natural.lo + (t - natural.lo).rem_euclid(TAU);
                if t > natural.hi {
                    return Err(bad());
                }
                t
            } else {
                t
            };
            let pt = curve.eval(t).point;
            if !t.is_finite() || !pt.is_finite() || pt.distance(q) > p.linear() {
                return Err(bad());
            }
            Ok(t)
        };
        let [du, dv, duu, duv, dvv] = self.trace_bounds()?.map(i);
        let mut a = project(points[0], 0)?;
        let start = a;
        let mut u = origin;
        let mut scale = initial_scale;
        let mut previous = None;
        let mut spans = Vec::with_capacity(points.len() - 1);
        let mut budget = 65536usize;
        let (mut dt, mut ddt) = (0_f64, 0_f64);
        let [_, acc] = trace::spine_bounds(&curve, natural)?;
        for (j, pair) in points.windows(2).enumerate() {
            let mut b = project(pair[1], j + 1)?;
            if natural.periodic {
                b = a + (b - a).rem_euclid(TAU);
                if !positive(i(TAU * 0.5) - (i(b) - i(a)))
                    || !positive(i(TAU) + i(p.angular()) - (i(b) - i(start)))
                {
                    return Err(bad());
                }
            }
            if !positive(i(b) - i(a)) {
                return Err(bad());
            }
            let chord = pair[1] - pair[0];
            let axis = chord.normalized(p.degenerate_length()).ok_or_else(bad)?;
            let c = curve.eval(a);
            let velocity = c.d1;
            if !positive(dot(velocity, axis)) {
                return Err(bad());
            }
            // At a join both coordinates must give the same derivative
            // along the tangent, regardless of the spine's native speed.
            if let Some(prev) = previous {
                scale *= velocity.dot(prev) / velocity.dot(axis);
            }
            previous = Some(axis);
            let next = u + scale * chord.length();
            if !next.is_finite() || !positive(i(next) - i(u)) {
                return Err(bad());
            }
            // Normalize to the actual carrier endpoints, so both inverse
            // maps meet at the very same parameter even at roundoff.
            let end = curve.eval(b).point;
            let actual = (end - c.point).dot(axis);
            // The XT chart may extend along an end tangent. Keep its
            // chord directions and origin, but expose only the parameter
            // interval on which both supports actually exist.
            let swept = matches!(curve.as_ref(), Path::Swept(_));
            let left = if swept && j == 0 {
                (c.point - pair[0]).dot(axis)
            } else {
                0.
            };
            let right = if swept && j + 2 == points.len() {
                (end - pair[1]).dot(axis)
            } else {
                0.
            };
            let lo = u + scale * left;
            let hi = next + scale * right;
            if !positive(i(actual) - i(p.degenerate_length()))
                || (actual + left - right - chord.length()).abs() > p.solver()
                || !positive(i(hi) - i(lo))
            {
                return Err(bad());
            }
            let span = Span {
                native: ParamRange::bounded(a, b),
                source: ParamRange::bounded(lo, hi),
                axis,
                start: c.point,
                scale: (hi - lo) / actual,
            };
            let [first, second] = inverse_bounds(&curve, &span, acc, p, &mut budget)?;
            dt = dt.max(first);
            ddt = ddt.max(second);
            spans.push(span);
            a = b;
            u = next;
        }
        let bounds = [
            du * i(dt),
            dv,
            duu * i(dt).sqr() + du * i(ddt),
            duv * i(dt),
            dvv,
        ]
        .map(I::hi);
        if !bounds.iter().all(|x| x.is_finite()) {
            return Err(bad());
        }
        let last = spans.last().ok_or_else(bad)?.source.hi;
        let mut iter = spans.into_iter();
        let first = iter.next().ok_or_else(bad)?;
        let radius = self.radius;
        Ok(Self {
            radius,
            range: ParamRange::bounded(first.source.lo, last),
            spine: Spine::Charted(Box::new(Chart {
                ball: self,
                curve,
                first,
                rest: iter.collect(),
                bounds: Some(bounds),
                transverse: ParamRange::bounded(0., 1.),
            })),
        })
    }

    /// Attach explicit tangent limits outside the regular UV spans. The
    /// original spans remain unchanged, including their certified trims.
    /// Continue only the end chord coordinate on the analytic spine.
    pub fn with_chart_limits(mut self, tips: [Option<Point3>; 2], p: &Precision) -> Result<Self> {
        let Spine::Charted(chart) = &mut self.spine else {
            return Ok(self);
        };
        if !matches!(chart.curve.as_ref(), Path::CircleTube(_)) || tips == [None, None] {
            return Ok(self);
        }
        let limited = chart.ball.clone().with_contact_limits(tips, p)?;
        let mut budget = 65536;
        for (left, end) in [(true, limited.range.lo), (false, limited.range.hi)] {
            let span = if left {
                &chart.first
            } else {
                chart.rest.last().unwrap_or(&chart.first)
            };
            let (a, b) = if left {
                (end, span.native.lo)
            } else {
                (span.native.hi, end)
            };
            if a.to_bits() == b.to_bits() {
                continue;
            }
            if !positive(I::point(b) - I::point(a)) {
                return Err(bad());
            }
            let native = ParamRange::bounded(a, b);
            let start = chart.curve.eval(a).point;
            let distance = (chart.curve.eval(b).point - start).dot(span.axis) * span.scale;
            let source = if left {
                ParamRange::bounded(span.source.lo - distance, span.source.lo)
            } else {
                ParamRange::bounded(span.source.hi, span.source.hi + distance)
            };
            if !distance.is_finite() || !positive(I::point(source.hi) - I::point(source.lo)) {
                return Err(bad());
            }
            let extra = Span {
                native,
                source,
                start,
                axis: span.axis,
                scale: span.scale,
            };
            let [_, acc] = trace::spine_bounds(&chart.curve, native)?;
            inverse_bounds(&chart.curve, &extra, acc, p, &mut budget)?;
            if left {
                chart
                    .rest
                    .insert(0, std::mem::replace(&mut chart.first, extra));
                self.range.lo = source.lo;
            } else {
                chart.rest.push(extra);
                self.range.hi = source.hi;
            }
            // Normalization of a vanishing normal product is not a
            // valid second-derivative bound at the tangent limit.
            chart.bounds = None;
        }
        chart.ball = limited;
        Ok(self)
    }

    /// Extend a charted torus contact past a tangency boundary on its
    /// own circular section. The contacts at v=0,1 stay fixed. A width
    /// below two minor arcs excludes an ambiguous full turn at every u.
    pub fn include_transverse_arc(&mut self, v: f64) -> Result<()> {
        let Spine::Charted(chart) = &mut self.spine else {
            return Err(bad());
        };
        if !matches!(chart.curve.as_ref(), Path::CircleTube(_)) || !v.is_finite() {
            return Err(bad());
        }
        let lo = chart.transverse.lo.min(v);
        let hi = chart.transverse.hi.max(v);
        if !positive(I::point(2.) - (I::point(hi) - I::point(lo))) {
            return Err(bad());
        }
        chart.transverse = ParamRange::bounded(lo, hi);
        Ok(())
    }

    /// A chord crossing a change of coordinate needs a piecewise bound.
    pub fn crosses_join(&self, a: f64, b: f64) -> bool {
        let Spine::Charted(chart) = &self.spine else {
            return false;
        };
        let n = chart.rest.partition_point(|s| s.source.lo <= a.min(b));
        chart.rest.get(n).is_some_and(|s| s.source.lo < a.max(b))
    }
}
