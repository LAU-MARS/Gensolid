//! Regular transverse section of a rolling ball with a rational chart. Use the chord
//! fraction between the contact directions as parameter and normalize the
//! chord back onto the ball. In a half-angle chart all that remains for
//! the spine coordinate is a scalar equation with a certified simple root.

use super::{Contact, Path, Radial, RollingBall, Spine, Support};
use crate::{CurveDerivs, Ellipse, ParamRange, Surface};
use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Frame, Interval as I, Point3, Sign, Vec3};
mod tangent;
use tangent::Solution;

fn bad() -> Error {
    Error::unimplemented("no certified transverse rolling-ball section")
}

fn positive(x: I) -> bool {
    x.sign() == Some(Sign::Positive)
}

type V = [I; 3];
fn vector(q: Vec3) -> V {
    [q.x, q.y, q.z].map(I::point)
}
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn scale(a: V, k: I) -> V {
    a.map(|v| v * k)
}
fn dot(a: V, b: V) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm2(a: V) -> I {
    a[0].sqr() + a[1].sqr() + a[2].sqr()
}
fn independent(ds: V, dt: V) -> bool {
    [(1, 2), (2, 0), (0, 1)].into_iter().any(|(i, j)| {
        matches!(
            (ds[i] * dt[j] - ds[j] * dt[i]).sign(),
            Some(Sign::Positive | Sign::Negative)
        )
    })
}
fn reciprocal(k: I) -> I {
    if positive(k) {
        I::new((1. / k.hi()).next_down(), (1. / k.lo()).next_up()).unwrap_or(I::ENTIRE)
    } else {
        I::ENTIRE
    }
}

// Both supported spines have rational coordinates. The two derivatives
// are taken before normalizing the chord. Keep its unit normal in the
// same chart as the centre, including for a swapped implicit graph.
#[derive(Clone, Debug, PartialEq)]
enum Chart {
    Extrusion(Box<super::extrusion::Blend>),
    Ellipse {
        spine: Ellipse,
        contacts: [Contact; 2],
        phase: (f64, f64),
    },
    Conic {
        spine: crate::BCurve,
        contacts: Box<[Radial; 2]>,
    },
}
struct Motion<T, D> {
    center: T,
    velocity: D,
    contacts: [(D, D); 2],
}
impl Chart {
    fn parameter(&self, u: f64, origin: f64) -> Result<f64> {
        match self {
            Self::Ellipse { .. } => {
                let angle = (u - origin).sin().atan2((u - origin).cos());
                if !positive(I::point(std::f64::consts::FRAC_PI_2) - I::point(angle.abs())) {
                    return Err(bad());
                }
                Ok((angle * 0.5).tan())
            }
            Self::Conic { .. } | Self::Extrusion(_) => Ok(u),
        }
    }
    fn sample(&self, s: f64) -> Motion<Point3, Vec3> {
        match self {
            Self::Extrusion(blend) => {
                let (c, contacts) = blend.eval(blend.range.normalize(s));
                Motion {
                    center: c.point,
                    velocity: c.d1,
                    contacts,
                }
            }
            Self::Conic { spine, contacts } => {
                let c = spine.eval(s);
                Motion {
                    center: c.point,
                    velocity: c.d1,
                    contacts: contacts.each_ref().map(|k| k.eval(c)),
                }
            }
            Self::Ellipse {
                spine,
                contacts,
                phase,
            } => {
                let inv = 1. / (1. + s * s);
                let (a, b) = (2. * s * inv, (1. - s * s) * inv);
                let (su, cu) = (phase.0 * b + phase.1 * a, phase.1 * b - phase.0 * a);
                let harmonic = |x: Vec3, y: Vec3| (x * cu + y * su, (y * cu - x * su) * (2. * inv));
                let f = spine.frame();
                let (a, b) = spine.radii();
                let (disp, velocity) = harmonic(f.x() * a, f.y() * b);
                let contacts = contacts.each_ref().map(|k| {
                    let (v, dv) = harmonic(k.cos, k.sin);
                    (k.base + v, dv)
                });
                Motion {
                    center: f.origin() + disp,
                    velocity,
                    contacts,
                }
            }
        }
    }
    fn bounds(&self, s: I, origin: Point3) -> Option<Motion<V, V>> {
        let i = I::point;
        let one = i(1.);
        let relative = |a: Point3, b: Point3| sub(vector(a.to_vec()), vector(b.to_vec()));
        match self {
            Self::Extrusion(blend) => {
                if s.lo() < blend.range.lo || s.hi() > blend.range.hi {
                    return None;
                }
                let m = blend.spine.bounds(s, &blend.precision).ok()?;
                let cyl = blend.spine.cylinder;
                let f = cyl.frame();
                let x = vector(f.x());
                let y = vector(f.y());
                let factor = i(-blend.offset.signum()) * reciprocal(i(cyl.radius()));
                let radial = |v| scale(add(scale(x, dot(v, x)), scale(y, dot(v, y))), factor);
                let inv = reciprocal(i(blend.offset.abs()));
                let mut contacts = [
                    (scale(m.radius, inv), scale(m.change, inv)),
                    (
                        radial(sub(m.center, vector(f.origin().to_vec()))),
                        radial(m.velocity),
                    ),
                ];
                if !blend.cylinder_second {
                    contacts.reverse();
                }
                Some(Motion {
                    center: sub(m.center, vector(origin.to_vec())),
                    velocity: m.velocity,
                    contacts,
                })
            }
            Self::Ellipse {
                spine,
                contacts,
                phase,
            } => {
                let inv = reciprocal(one + s.sqr());
                let (a, b) = (s * i(2.) * inv, (one - s.sqr()) * inv);
                let (su, cu) = (
                    i(phase.0) * b + i(phase.1) * a,
                    i(phase.1) * b - i(phase.0) * a,
                );
                let harmonic = |x: V, y: V| {
                    (
                        add(scale(x, cu), scale(y, su)),
                        scale(sub(scale(y, cu), scale(x, su)), i(2.) * inv),
                    )
                };
                let f = spine.frame();
                let (a, b) = spine.radii();
                let (disp, velocity) =
                    harmonic(scale(vector(f.x()), i(a)), scale(vector(f.y()), i(b)));
                let contacts = contacts.each_ref().map(|k| {
                    let (v, dv) = harmonic(vector(k.cos), vector(k.sin));
                    (add(vector(k.base), v), dv)
                });
                Some(Motion {
                    center: add(relative(f.origin(), origin), disp),
                    velocity,
                    contacts,
                })
            }
            Self::Conic { spine, contacts } => {
                // on_cone_plane certified a single clamped rational
                // quadratic. Enclose the homogeneous polynomial and
                // derivative with the first pole as local origin.
                let [p0, p1, p2] = *spine.points() else {
                    return None;
                };
                let w = spine.weights().unwrap_or(&[1.; 3]);
                let [a, b, c] = [w[0], w[1], w[2]].map(i);
                let t = one - s;
                let two = i(2.);
                let h = a * t.sqr() + b * two * t * s + c * s.sqr();
                if !positive(h) {
                    return None;
                }
                let dh = two * ((b - a) * t + (c - b) * s);
                let (x, y) = (scale(relative(p1, p0), b), scale(relative(p2, p0), c));
                let q = scale(add(scale(x, two * t * s), scale(y, s.sqr())), reciprocal(h));
                let dq = scale(add(scale(x, t - s), scale(y, s)), two);
                let velocity = scale(sub(dq, scale(q, dh)), reciprocal(h));
                let normal = |k: &Radial| -> Option<(V, V)> {
                    let sign = i(-k.offset.signum());
                    match k.support {
                        Support::Plane(plane) => {
                            Some((scale(vector(plane.frame().z()), sign), vector(Vec3::ZERO)))
                        }
                        Support::Cone(cone) => {
                            let f = cone.frame();
                            let z = vector(f.z());
                            let (sn, cs) = cone.shape().1.sin_cos();
                            let flat = |v| sub(v, scale(z, dot(z, v)));
                            let x = flat(add(relative(p0, f.origin()), q));
                            let dx = flat(velocity);
                            let h = norm2(x);
                            if !positive(h) {
                                return None;
                            }
                            let inv = reciprocal(I::new(
                                h.lo().sqrt().next_down(),
                                h.hi().sqrt().next_up(),
                            )?);
                            let v = scale(x, inv);
                            let dv = scale(sub(dx, scale(v, dot(v, dx))), inv);
                            Some((
                                scale(sub(scale(v, i(cs)), scale(z, i(sn))), sign),
                                scale(dv, i(cs) * sign),
                            ))
                        }
                        _ => None,
                    }
                };
                let [a, b] = contacts.each_ref().map(normal);
                Some(Motion {
                    center: add(relative(p0, origin), q),
                    velocity,
                    contacts: [a?, b?],
                })
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Graph {
    chart: Chart,
    radius: f64,
    frame: Frame,
    cylinder: Option<f64>,
    swap: bool,
}

#[derive(Clone, Copy)]
struct Sample {
    point: Point3,
    ds: Vec3,
    dt: Vec3,
    field: f64,
    grad: Vec3,
}

impl Graph {
    // s = tan((u - phase) / 2). The chart is finite and du/ds > 0.
    fn sample(&self, a: f64, b: f64) -> Sample {
        let (s, t) = if self.swap { (b, a) } else { (a, b) };
        let Motion {
            center,
            velocity,
            contacts: [(x, dx), (y, dy)],
        } = self.chart.sample(s);
        let chord = x * (1. - t) + y * t;
        let n = chord / chord.length();
        let turn = |d: Vec3| (d - n * n.dot(d)) * (self.radius / chord.length());
        let point = center + n * self.radius;
        let dt = turn(y - x);
        let ds = velocity + turn(dx * (1. - t) + dy * t);
        let q = point - self.frame.origin();
        let z = self.frame.z();
        let (field, grad) = if let Some(r) = self.cylinder {
            let v = q - z * q.dot(z);
            (v.length_squared() - r * r, v * 2.)
        } else {
            (q.dot(z), z)
        };
        let (ds, dt) = if self.swap { (dt, ds) } else { (ds, dt) };
        Sample {
            point,
            ds,
            dt,
            field,
            grad,
        }
    }

    // Enclose both the implicit function and its derivative with respect
    // to both chart variables, including du/ds for the half-angle chart.
    fn enclose(&self, a: I, b: I) -> (I, I, I, bool) {
        let (s, t) = if self.swap { (b, a) } else { (a, b) };
        let i = I::point;
        let one = i(1.);
        let Some(Motion {
            center,
            velocity,
            contacts: [(x, dx), (y, dy)],
        }) = self.chart.bounds(s, self.frame.origin())
        else {
            return (I::ENTIRE, I::ENTIRE, I::ENTIRE, false);
        };
        let chord = add(scale(x, one - t), scale(y, t));
        let dc = add(scale(dx, one - t), scale(dy, t));
        let h = norm2(chord);
        if !positive(h) {
            return (I::ENTIRE, I::ENTIRE, I::ENTIRE, false);
        }
        let inv_norm = reciprocal(
            I::new(h.lo().sqrt().next_down(), h.hi().sqrt().next_up()).unwrap_or(I::ENTIRE),
        );
        let r = i(self.radius) * inv_norm;
        let q = add(center, scale(chord, r));
        let turn = |w| scale(sub(w, scale(chord, dot(chord, w) * reciprocal(h))), r);
        let ds = add(velocity, turn(dc));
        let dt = turn(sub(y, x));
        let (dq, dv) = if self.swap { (dt, ds) } else { (ds, dt) };
        // A simple scalar root alone would also admit a rank-one sheet.
        // Certify at least one nonzero normal component on the rectangle.
        let regular = independent(dq, dv);
        let z = vector(self.frame.z());
        if let Some(radius) = self.cylinder {
            let flat = |v| sub(v, scale(z, dot(v, z)));
            (
                norm2(flat(q)) - i(radius).sqr(),
                i(2.) * dot(flat(q), flat(dq)),
                i(2.) * dot(flat(q), flat(dv)),
                regular,
            )
        } else {
            (dot(q, z), dot(dq, z), dot(dv, z), regular)
        }
    }

    fn certified(&self, w: Window) -> bool {
        let t = I::point(w.start).hull(I::point(w.end));
        let interval = I::point(w.lo).hull(I::point(w.hi));
        let signed = |x: I| if w.increasing { x } else { -x };
        let side = |x: f64| {
            let u = I::point(x);
            let m = I::point(w.start.midpoint(w.end));
            self.enclose(u, m).0 + self.enclose(u, t).2 * (t - m)
        };
        let (_, slope, _, regular) = self.enclose(interval, t);
        regular
            && positive(signed(slope))
            && positive(-signed(side(w.lo)))
            && positive(signed(side(w.hi)))
    }

    fn root(&self, w: Window, t: f64) -> Sample {
        let (mut a, mut b) = (w.lo, w.hi);
        let mut s = a.midpoint(b);
        for step in 0..(f64::MANTISSA_DIGITS as i32 + f64::MAX_EXP - f64::MIN_EXP) {
            let q = self.sample(s, t);
            if I::point(q.field).sign() == Some(Sign::Zero) {
                return q;
            }
            if q.field.is_sign_positive() == w.increasing {
                b = s
            } else {
                a = s
            }
            let mid = a.midpoint(b);
            if mid <= a || mid >= b {
                let (x, y) = (self.sample(a, t), self.sample(b, t));
                return if x.field.abs() < y.field.abs() { x } else { y };
            }
            let next = s - q.field / q.grad.dot(q.ds);
            if next.to_bits() == s.to_bits() {
                return q;
            }
            s = if step < 32 && next > a && next < b {
                next
            } else {
                mid
            };
        }
        self.sample(s, t)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Window {
    start: f64,
    end: f64,
    lo: f64,
    hi: f64,
    increasing: bool,
}

/// A regular branch of the intersection between a rolling-ball
/// blend and a plane or cylinder. Subdivision stores only root brackets.
#[derive(Clone, Debug, PartialEq)]
pub struct BlendSection {
    solution: Solution,
    knots: Vec<f64>,
    range: ParamRange,
    direction: f64,
    max_distance: f64,
}

impl BlendSection {
    /// Recover the branch traversed by the ordered witnesses. The witnesses
    /// select an interval, never provide controls for the geometric curve.
    pub fn new(
        ball: &RollingBall,
        cut: &Surface,
        points: &[Point3],
        p: &Precision,
    ) -> Result<Self> {
        if !(2..=4096).contains(&points.len()) || !points[0].is_finite() {
            return Err(bad());
        }
        if let Spine::Crossing { curve, contacts } = &ball.spine
            && let Path::Cross(c) = curve.as_ref()
            && let Surface::Plane(plane) = cut
        {
            return tangent::section(ball, c, contacts, *plane, points, p);
        }
        let origin = ball.project(points[0], p)?.u;
        let chart = match &ball.spine {
            Spine::Extrusion(blend) => Chart::Extrusion(blend.clone()),
            Spine::Elliptic { curve, contacts } if ball.range.periodic => Chart::Ellipse {
                spine: *curve,
                contacts: contacts.clone(),
                phase: origin.sin_cos(),
            },
            Spine::Crossing { curve, contacts } => match curve.as_ref() {
                Path::Conic(c) => Chart::Conic {
                    spine: c.clone(),
                    contacts: Box::new(contacts.clone()),
                },
                _ => return Err(bad()),
            },
            _ => return Err(bad()),
        };
        let (frame, cylinder) = match cut {
            Surface::Plane(plane) => (*plane.frame(), None),
            Surface::Cylinder(c) => (*c.frame(), Some(c.radius())),
            _ => return Err(bad()),
        };
        let mut sites = Vec::new();
        for &q in points {
            if !q.is_finite() {
                return Err(bad());
            }
            let projected = ball.project(q, p)?;
            if projected.distance > p.linear() {
                return Err(bad());
            }
            let s = chart.parameter(projected.u, origin)?;
            let Motion {
                center,
                contacts: [(x, _), (y, _)],
                ..
            } = chart.sample(s);
            let n = q - center;
            let (a, b) = (x.cross(n).length(), y.cross(n).length());
            let t = if (n - x * ball.radius).length() <= p.solver() {
                0.
            } else if (n - y * ball.radius).length() <= p.solver() {
                1.
            } else {
                a / (a + b)
            };
            if !t.is_finite() {
                return Err(bad());
            }
            sites.push([s, t]);
        }
        let graph = Graph {
            swap: false,
            chart,
            radius: ball.radius,
            frame,
            cylinder,
        };
        match Self::build(graph.clone(), points, &sites, p) {
            Ok(section) => Ok(section),
            Err(e) => {
                if sites.iter().any(|s| s[1] <= 0. || s[1] >= 1.) {
                    return Err(e);
                }
                for s in &mut sites {
                    s.swap(0, 1)
                }
                Self::build(
                    Graph {
                        swap: true,
                        ..graph
                    },
                    points,
                    &sites,
                    p,
                )
            }
        }
    }
    fn build(graph: Graph, points: &[Point3], sites: &[[f64; 2]], p: &Precision) -> Result<Self> {
        let dt = I::point(sites[sites.len() - 1][1]) - I::point(sites[0][1]);
        let direction = match dt.sign() {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(bad()),
        };
        let mut windows = Vec::new();
        let mut knots = vec![sites[0][1] * direction];
        let seed = graph.sample(sites[0][0], sites[0][1]);
        let increasing = match I::point(seed.grad.dot(seed.ds)).sign() {
            Some(Sign::Positive) => true,
            Some(Sign::Negative) => false,
            _ => return Err(bad()),
        };
        let mut budget = 8192;
        for pair in sites.windows(2) {
            let mut stack = vec![(pair[0], pair[1], 0)];
            while let Some(([a, t], [b, v], depth)) = stack.pop() {
                if budget == 0
                    || depth > 32
                    || !positive((I::point(v) - I::point(t)) * I::point(direction))
                {
                    return Err(bad());
                }
                budget -= 1;
                // The bracket includes both seeds. At a common endpoint the
                // two windows overlap and have the same derivative sign,
                // hence cannot lock onto two different roots.
                let mut slack = (a - b).abs().max((v - t).abs());
                let mut found = false;
                for _ in 0..4 {
                    let w = Window {
                        start: t,
                        end: v,
                        lo: a.min(b) - slack,
                        hi: a.max(b) + slack,
                        increasing,
                    };
                    let w = if graph.swap || matches!(graph.chart, Chart::Conic { .. }) {
                        Window {
                            lo: w.lo.max(0.),
                            hi: w.hi.min(1.),
                            ..w
                        }
                    } else if let Chart::Extrusion(blend) = &graph.chart {
                        Window {
                            lo: w.lo.max(blend.range.lo),
                            hi: w.hi.min(blend.range.hi),
                            ..w
                        }
                    } else {
                        w
                    };
                    if positive(I::point(w.hi) - I::point(w.lo)) && graph.certified(w) {
                        windows.push(w);
                        knots.push(v * direction);
                        found = true;
                        break;
                    }
                    slack *= 2.;
                }
                if !found {
                    let middle = t.midpoint(v);
                    let mut s = a.midpoint(b);
                    for _ in 0..8 {
                        let x = graph.sample(s, middle);
                        let next = s - x.field / x.grad.dot(x.ds);
                        if !next.is_finite()
                            || next.to_bits() == s.to_bits()
                            || next.abs() > 2.
                            || ((graph.swap || matches!(graph.chart, Chart::Conic { .. }))
                                && !(0.0..=1.0).contains(&next))
                        {
                            break;
                        }
                        s = next;
                    }
                    let mid = [s, middle];
                    stack.extend([(mid, [b, v], depth + 1), ([a, t], mid, depth + 1)]);
                }
            }
        }
        let range = ParamRange::bounded(knots[0], knots[knots.len() - 1]);
        let section = Self {
            solution: Solution::Graph {
                graph: Box::new(graph),
                windows,
            },
            knots,
            range,
            direction,
            max_distance: p.solver(),
        };
        for (site, q) in sites.iter().zip(points) {
            let d = section.eval(site[1] * direction);
            if !d.point.is_finite() || !d.d1.is_finite() || d.point.distance(*q) > p.linear() {
                return Err(bad());
            }
        }
        Ok(section)
    }
    /// Bounded chart interval in increasing traversal order.
    pub fn range(&self) -> ParamRange {
        self.range
    }
    /// Whether traversal follows the natural blend normal crossed with
    /// the natural cutter normal. The chart swap reverses the normal.
    pub fn follows_normal_cross(&self) -> bool {
        // (ds × dt) × grad = dt (grad · ds) - ds (grad · dt).
        // The sign of grad · ds is certified for every window.
        match &self.solution {
            Solution::Graph { graph, windows } => {
                windows[0].increasing ^ self.direction.is_sign_negative() ^ graph.swap
            }
            Solution::Tangent(arc) => arc.follows,
        }
    }
    /// Breaks of the certified windows.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }
    /// Evaluate the exact section and its implicit first derivative.
    pub fn eval(&self, t: f64) -> CurveDerivs {
        let t = self.range.normalize(t);
        let (graph, windows) = match &self.solution {
            Solution::Graph { graph, windows } => (graph, windows),
            Solution::Tangent(arc) => {
                let mut d = arc.eval(t * self.direction);
                d.d1 = d.d1 * self.direction;
                return d;
            }
        };
        let index = self
            .knots
            .partition_point(|&k| k < t)
            .saturating_sub(1)
            .min(windows.len() - 1);
        let q = graph.root(windows[index], t * self.direction);
        // A certified real root can lie between representable parameters.
        // The cylinder gradient has length twice the distance to its axis.
        // Return a nonfinite point for GeomStore::eval_curve to reject.
        let residual = match graph.cylinder {
            Some(r) => (q.grad.length() * 0.5 - r).abs(),
            None => q.field.abs(),
        };
        let point = if !residual.is_finite() || residual > self.max_distance {
            Point3::new(f64::NAN, f64::NAN, f64::NAN)
        } else {
            q.point
        };
        CurveDerivs {
            point,
            d1: (q.dt - q.ds * (q.grad.dot(q.dt) / q.grad.dot(q.ds))) * self.direction,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn certification_rejects_an_unresolved_surface_normal() {
        let x = vector(Vec3::X);
        let y = vector(Vec3::Y);
        let mut uncertain = y;
        uncertain[1] = I::point(-1.).hull(I::point(1.));
        assert!(independent(x, y));
        assert!(independent(y, x));
        assert!(!independent(x, scale(x, I::point(-2.))));
        assert!(!independent(x, uncertain));
    }
}
