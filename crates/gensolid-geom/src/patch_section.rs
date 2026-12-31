//! Regular sections of a positive-weight NURBS surface by a plane, quadric,
//! ring torus or another positive-weight NURBS surface.
//! Input UV locations only identify a sequence of implicit-function boxes.
//! Within each box the intersection is defined by the two support equations.
mod certificate;
mod offset;
mod pair;

use crate::{BSurface, CurveDerivs, NormalOffset, ParamRange, Surface, SurfaceDerivs};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Frame, Interval as I, Point3, Sign, Vec3};

fn bad() -> Error {
    Error::unimplemented("no certified monotone spline section")
}
fn positive(v: I) -> bool {
    v.sign() == Some(Sign::Positive)
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Cutter {
    frame: Frame,
    radius: f64,
    major: Option<f64>,
    slope: f64,
    plane: bool,
    sphere: bool,
}
impl Cutter {
    fn new(surface: &Surface) -> Result<Self> {
        let (frame, radius, slope) = match surface {
            Surface::Plane(s) => (*s.frame(), 0., 0.),
            Surface::Cone(s) => (*s.frame(), s.shape().0, s.shape().1.tan()),
            Surface::Cylinder(s) => (*s.frame(), s.radius(), 0.),
            Surface::Sphere(s) => (*s.frame(), s.radius(), 0.),
            Surface::Torus(s) => (*s.frame(), s.radii().1, 0.),
            _ => return Err(bad()),
        };
        Ok(Self {
            frame,
            radius,
            major: if let Surface::Torus(s) = surface {
                Some(s.radii().0)
            } else {
                None
            },
            slope,
            plane: matches!(surface, Surface::Plane(_)),
            sphere: matches!(surface, Surface::Sphere(_)),
        })
    }

    fn field(&self, q: Point3) -> (f64, Vec3) {
        let f = &self.frame;
        let v = f.to_local(q);
        if self.plane {
            return (v.z, f.z());
        }
        if let Some(major) = self.major {
            // The other factor of the quartic is strictly positive on
            // a ring torus. Use the meridian equation for stable Newton
            // refinement, retaining exactly the same sign as the quartic.
            let rho = v.x.hypot(v.y);
            let r = rho - major;
            let radial = (f.x() * v.x + f.y() * v.y) * (r / rho);
            return (
                r * r + v.z * v.z - self.radius * self.radius,
                (radial + f.z() * v.z) * 2.,
            );
        }
        let r = self.radius + v.z * self.slope;
        let z = if self.sphere { v.z } else { 0. };
        (
            v.x * v.x + v.y * v.y + z * z - r * r,
            (f.x() * v.x + f.y() * v.y + f.z() * (z - r * self.slope)) * 2.,
        )
    }

    fn distance(&self, q: Point3) -> f64 {
        let v = self.frame.to_local(q);
        if self.plane {
            v.z.abs()
        } else if let Some(major) = self.major {
            ((v.x.hypot(v.y) - major).hypot(v.z) - self.radius).abs()
        } else if self.sphere {
            (v.length() - self.radius).abs()
        } else {
            let r = self.radius + v.z * self.slope;
            (v.x.hypot(v.y) - r.abs()).abs() / self.slope.hypot(1.)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Window {
    lo: f64,
    hi: f64,
    a: f64,
    b: f64,
}

#[derive(Clone, Debug, PartialEq)]
enum Sheet {
    Spline(BSurface),
    Offset(Box<NormalOffset>),
}

impl Sheet {
    fn ranges(&self) -> (ParamRange, ParamRange) {
        match self {
            Self::Spline(s) => s.ranges(),
            Self::Offset(s) => s.ranges(),
        }
    }

    fn eval(&self, u: f64, v: f64) -> SurfaceDerivs {
        match self {
            Self::Spline(s) => s.eval(u, v),
            Self::Offset(s) => s.eval(u, v),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Graph {
    patch: Sheet,
    cutter: Cutter,
    u_first: bool,
    positive: bool,
    max_distance: f64,
}

impl Graph {
    fn axes<T>(&self, (a, b): (T, T)) -> [T; 2] {
        if self.u_first { [a, b] } else { [b, a] }
    }
    fn sample(&self, t: f64, r: f64) -> SurfaceDerivs {
        let [u, v] = self.axes((t, r));
        self.patch.eval(u, v)
    }
    fn equation(&self, t: f64, r: f64) -> (f64, f64) {
        let s = self.sample(t, r);
        let (value, grad) = self.cutter.field(s.point);
        let [_, dr] = self.axes((s.du, s.dv));
        (value, grad.dot(dr))
    }
    // Safeguarded Newton on the certified bracket. During construction
    // this also supplies subdivision candidates, never a proof by sampling.
    fn root(&self, t: f64, w: Window) -> f64 {
        let (mut a, mut b) = (w.a, w.b);
        let mut x = a.midpoint(b);
        // The cleared polynomial is monotone. The rational quotient used
        // for Newton need not be. A root can also be many binary exponents
        // from the midpoint, so finish by bisection down to adjacent floats.
        let newton_steps = f64::MANTISSA_DIGITS as i32;
        let bisections = f64::MAX_EXP - f64::MIN_EXP + newton_steps;
        for step in 0..newton_steps + bisections {
            let (f, d) = self.equation(t, x);
            if !f.is_finite() || I::point(f).sign() == Some(Sign::Zero) {
                break;
            }
            if f.is_sign_positive() == self.positive {
                b = x
            } else {
                a = x
            }
            let mid = a.midpoint(b);
            if mid <= a || mid >= b {
                if self.equation(t, a).0.abs() < self.equation(t, b).0.abs() {
                    return a;
                }
                return b;
            }
            if step >= newton_steps {
                x = mid;
                continue;
            }
            let y = x - f / d;
            if y.to_bits() == x.to_bits()
                && self.cutter.distance(self.sample(t, x).point) <= self.max_distance
            {
                break;
            }
            x = if y > a && y < b { y } else { mid };
        }
        x
    }
    fn derivative(&self, t: f64, r: f64) -> CurveDerivs {
        let s = self.sample(t, r);
        let (_, grad) = self.cutter.field(s.point);
        let [dt, dr] = self.axes((s.du, s.dv));
        CurveDerivs {
            point: s.point,
            d1: dt - dr * (grad.dot(dt) / grad.dot(dr)),
        }
    }

    // Matching the two patch boundaries within linear precision does not
    // guarantee matching roots near a grazing cut. Evaluate both one-sided
    // limits without periodic parameter reduction.
    fn check_seams(&self, windows: &[Window], p: &Precision) -> Result<()> {
        let [domain, _] = self.axes(self.patch.ranges());
        if !domain.periodic {
            return Ok(());
        }
        let Sheet::Spline(base) = &self.patch else {
            return Err(bad());
        };
        let open = Self {
            patch: Sheet::Spline(base.clone().with_periods(false, false, p)?),
            ..*self
        };
        for seam in [domain.lo, domain.hi] {
            let mut adjacent = windows.iter().filter(|w| w.lo <= seam && seam <= w.hi);
            let Some(&left) = adjacent.next() else {
                continue;
            };
            let right = adjacent.next().copied().unwrap_or(left);
            let limit = |t, w| open.sample(t, open.root(t, w)).point;
            let a = limit(domain.hi, left);
            let b = limit(domain.lo, right);
            if !a.is_finite()
                || !b.is_finite()
                || self.cutter.distance(a) > self.max_distance
                || self.cutter.distance(b) > self.max_distance
                || a.distance(b) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(())
    }

    fn cover(&self, pairs: &[[f64; 2]]) -> Result<Vec<Window>> {
        let [domain, dep] = self.axes(self.patch.ranges());
        let mut result = Vec::new();
        let mut previous_normal = None;
        let mut budget = 4096usize;
        for pair in pairs.windows(2) {
            let mut stack = vec![(pair[0], pair[1], 0)];
            while let Some(([lo, x], [hi, y], depth)) = stack.pop() {
                if budget == 0 || depth > 26 || !positive(I::point(hi) - I::point(lo)) {
                    return Err(bad());
                }
                budget -= 1;
                let mut slack = (x - y)
                    .abs()
                    .max((dep.hi - dep.lo) * ((hi - lo) / (domain.hi - domain.lo)));
                if matches!(self.patch, Sheet::Offset(_)) {
                    // A winding longitudinal parameter can be much faster
                    // than a transverse one. Propose comparable physical
                    // widths, keeping the bracket inside both boundaries.
                    let s = self.sample(lo, x);
                    let [dt, dr] = self.axes((s.du, s.dv));
                    let room = (x.min(y) - dep.lo).min(dep.hi - x.max(y));
                    let width = (hi - lo) * dt.length() / dr.length();
                    slack = slack.max(width.min(room));
                }
                let mut w = Window {
                    lo,
                    hi,
                    a: (x.min(y) - slack).max(dep.lo),
                    b: (x.max(y) + slack).min(dep.hi),
                };
                if !positive(I::point(w.b) - I::point(w.a)) {
                    return Err(bad());
                }
                let mut certified = self.certify(&w, &mut previous_normal)?;
                if !certified && self.cutter.major.is_none() {
                    // A root can run almost parallel to an isoparameter
                    // on a very long strip. The full-domain aspect ratio
                    // needlessly crosses remote knots or other roots.
                    // Try a bracket scaled to this ruling's derivative.
                    // Acceptance still requires the full Bernstein test.
                    let scale = |t, r| {
                        let s = self.sample(t, r);
                        let [dt, dr] = self.axes((s.du, s.dv));
                        let (f, n) = self.cutter.field(s.point);
                        ((hi - lo) * n.dot(dt).abs() + f.abs() + self.max_distance * n.length())
                            / n.dot(dr).abs()
                    };
                    let local = scale(lo, x).max(scale(hi, y)).max((x - y).abs());
                    if local.is_finite() && local < slack {
                        let test = Window {
                            a: (x.min(y) - local).max(dep.lo),
                            b: (x.max(y) + local).min(dep.hi),
                            ..w
                        };
                        if positive(I::point(test.b) - I::point(test.a))
                            && self.certify(&test, &mut previous_normal)?
                        {
                            w = test;
                            certified = true;
                        }
                    }
                }
                if certified {
                    // Adjacent boxes contain their common parameter seed.
                    // Their union at that t is monotone with the same sign,
                    // so the two certified roots must coincide.
                    result.push(w);
                } else {
                    let mid = lo.midpoint(hi);
                    let center = [mid, self.root(mid, w)];
                    stack.extend([(center, [hi, y], depth + 1), ([lo, x], center, depth + 1)]);
                }
            }
        }
        if result.is_empty() {
            return Err(bad());
        }
        Ok(result)
    }
}

/// A single, bounded, implicitly evaluated intersection branch.
#[derive(Clone, Debug, PartialEq)]
pub struct PatchSection {
    equation: Equation,
    knots: Vec<f64>,
    range: ParamRange,
    reversed: bool,
}

#[derive(Clone, Debug, PartialEq)]
enum Equation {
    Extrusion(Box<crate::normal_offset::CylinderSpine>),
    Scalar {
        graph: Box<Graph>,
        windows: Vec<Window>,
    },
    Pair(Box<pair::System>),
}

impl PatchSection {
    /// UV parameters are ordered witnesses, including the two limits. The
    /// caller verifies their spatial positions and oriented tangents.
    pub fn new(
        patch: &BSurface,
        cut: &Surface,
        locations: &[[f64; 2]],
        p: &Precision,
    ) -> Result<Self> {
        if locations.len() < 2 || locations.len() > 4096 {
            return Err(bad());
        }
        let (u, v) = patch.ranges();
        let (ku, kv) = patch.knots();
        let (pu, pv) = patch.degrees();
        for (k, d, r) in [(ku, pu, u), (kv, pv, v)] {
            if !(1..=5).contains(&d)
                || k.windows(d + 1)
                    .any(|w| w[0] > r.lo && w[0] < r.hi && w[0] >= w[d])
            {
                return Err(bad());
            }
        }
        if locations.iter().any(|uv| {
            uv.iter()
                .zip([u, v])
                .any(|(&t, r)| !t.is_finite() || t < r.lo || t > r.hi)
        }) {
            return Err(bad());
        }
        let cutter = Cutter::new(cut)?;
        let du = locations
            .windows(2)
            .map(|a| (a[0][0] - a[1][0]).abs())
            .sum::<f64>()
            / (u.hi - u.lo);
        let dv = locations
            .windows(2)
            .map(|a| (a[0][1] - a[1][1]).abs())
            .sum::<f64>()
            / (v.hi - v.lo);
        let first = du.total_cmp(&dv).is_gt();
        for u_first in [first, !first] {
            let graph = Graph {
                patch: Sheet::Spline(patch.clone()),
                cutter,
                u_first,
                positive: true,
                max_distance: p.solver(),
            };
            if let Ok(section) = Self::build(graph, locations, p) {
                return Ok(section);
            }
        }
        Err(bad())
    }
    fn build(mut graph: Graph, locations: &[[f64; 2]], p: &Precision) -> Result<Self> {
        let [domain, dependent] = graph.axes(graph.patch.ranges());
        // Only the independent parameter is unwrapped below. Switching
        // axes must not replace a seam crossing by its complementary arc.
        if dependent.periodic {
            let half = I::point(dependent.hi - dependent.lo) * I::point(0.5);
            for pair in locations.windows(2) {
                let [a, b] = [pair[0], pair[1]].map(|[u, v]| graph.axes((u, v))[1]);
                if !positive(half - I::point((a - b).abs())) {
                    return Err(bad());
                }
            }
        }
        let period = domain.hi - domain.lo;
        let mut pairs = Vec::new();
        let mut previous = None;
        let mut shift = 0.;
        for &[u, v] in locations {
            let [t, r] = graph.axes((u, v));
            if let Some(prev) = previous
                && domain.periodic
            {
                let delta = I::point(t) - I::point(prev);
                let half = I::point(period) * I::point(0.5);
                if positive(delta - half) {
                    shift -= period
                } else if positive(-delta - half) {
                    shift += period
                } else if !positive(half - delta) || !positive(half + delta) {
                    return Err(bad());
                }
            }
            pairs.push([t + shift, r]);
            previous = Some(t);
        }
        let last = pairs.len() - 1;
        let reversed = positive(I::point(pairs[0][0]) - I::point(pairs[last][0]));
        if reversed {
            pairs.reverse()
        }
        // The knot coordinates may be scaled arbitrarily. Compare fractions
        // of a turn so that rescaling the knot vector cannot change closure.
        let span = I::point(pairs[last][0]) - I::point(pairs[0][0]);
        let period = I::point(period);
        let guard = period * I::point(p.angular());
        if !positive(period + guard - span) {
            return Err(bad());
        }
        let closed = domain.periodic
            && locations[0]
                .iter()
                .zip(locations[last])
                .all(|(a, b)| I::point(a - b).sign() == Some(Sign::Zero));
        if closed && !positive(span + guard - period) {
            return Err(bad());
        }
        let m = pairs[pairs.len() / 2];
        graph.positive = match I::point(graph.equation(m[0], m[1]).1).sign() {
            Some(Sign::Positive) => true,
            Some(Sign::Negative) => false,
            _ => return Err(bad()),
        };
        let windows = match graph.cover(&pairs) {
            Ok(w) => w,
            Err(_) if !closed => {
                // At a corner the root can coincide with the transverse
                // boundary. Enclose from just inside both endpoint balls,
                // then check the actual 3D endpoint displacement below.
                for (i, side) in [(0, 1.), (last, -1.)] {
                    let [t, r] = pairs[i];
                    let speed = graph.derivative(t, r).d1.length();
                    if !speed.is_finite() || speed <= p.solver() {
                        return Err(bad());
                    }
                    pairs[i][0] += side * (p.linear() * 0.125 / speed);
                }
                graph.cover(&pairs)?
            }
            Err(e) => return Err(e),
        };
        graph.check_seams(&windows, p)?;
        let range = ParamRange {
            lo: pairs[0][0],
            hi: pairs[last][0],
            periodic: closed,
        };
        let mut knots = vec![range.lo];
        knots.extend(windows.iter().map(|w| w.hi));
        if reversed {
            knots.reverse();
            for k in &mut knots {
                *k = range.lo + (range.hi - *k);
            }
        }
        let result = Self {
            equation: Equation::Scalar {
                graph: Box::new(graph),
                windows,
            },
            range,
            reversed,
            knots,
        };
        let Equation::Scalar { graph, .. } = &result.equation else {
            return Err(bad());
        };
        for (i, t) in [(0, range.lo), (last, range.hi)] {
            let [u, v] = locations[i];
            let q = result.eval(t);
            if !q.point.is_finite()
                || !q.d1.is_finite()
                || q.point.distance(graph.patch.eval(u, v).point) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(result)
    }

    /// Natural parameter domain of the graph.
    pub fn range(&self) -> ParamRange {
        self.range
    }
    /// Endpoints of the certified graph intervals.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }
    /// The independent parameter of an on-branch UV point.
    pub fn parameter(&self, u: f64, v: f64) -> f64 {
        let (mut t, d) = match &self.equation {
            Equation::Extrusion(c) => return c.sign * u,
            Equation::Scalar { graph, .. } => {
                (graph.axes((u, v))[0], graph.axes(graph.patch.ranges())[0])
            }
            Equation::Pair(system) => system.parameter(u, v),
        };
        if d.periodic {
            let w = d.hi - d.lo;
            t = [t, t + w, t - w]
                .into_iter()
                .min_by(|a, b| {
                    let dist = |t: f64| (self.range.lo - t).max(t - self.range.hi).max(0.);
                    dist(*a).total_cmp(&dist(*b))
                })
                .unwrap_or(t);
        }
        if self.reversed {
            Self::reflected(self.range, t)
        } else {
            t
        }
    }

    fn reflected(range: ParamRange, t: f64) -> f64 {
        if t.to_bits() == range.lo.to_bits() {
            range.hi
        } else if t.to_bits() == range.hi.to_bits() {
            range.lo
        } else {
            range.lo + (range.hi - t)
        }
    }
    /// Evaluate by solving the unique certified root and differentiating
    /// the implicit equation along the graph.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let t = self.range.normalize(t);
        let x = if self.reversed {
            self.range.normalize(Self::reflected(self.range, t))
        } else {
            t
        };
        let mut q = match &self.equation {
            Equation::Extrusion(c) => c.eval(x).0,
            Equation::Scalar { graph, windows } => graph.eval(windows, x),
            Equation::Pair(system) => system.eval(x),
        };
        if self.reversed {
            q.d1 = -q.d1
        }
        q
    }
}

impl Graph {
    fn eval(&self, windows: &[Window], x: f64) -> CurveDerivs {
        let idx = windows.partition_point(|w| w.hi < x).min(windows.len() - 1);
        let r = self.root(x, windows[idx]);
        let mut q = self.derivative(x, r);
        // Even a certified real root can fall between representable UVs.
        // GeomStore::eval_curve must reject an unresolved sample instead
        // of treating an off-surface point as a successful evaluation.
        let residual = self.cutter.distance(q.point);
        if !residual.is_finite() || residual > self.max_distance {
            q.point = Point3::new(f64::NAN, f64::NAN, f64::NAN);
        }
        q
    }
}
