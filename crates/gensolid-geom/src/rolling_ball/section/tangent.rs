//! Section of an outward blend of perpendicular cylinders by the plane
//! tangent to the smaller cylinder. The ordinary scalar graph loses its
//! simple root at tangency. Factor the double zero before taking a root.
use super::*;
use crate::{CylinderSection, Plane, project};

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Solution {
    Graph {
        graph: Box<Graph>,
        windows: Vec<Window>,
    },
    Tangent(Arc),
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Arc {
    origin: Point3,
    axis: Vec3,
    transverse: Vec3,
    offset: f64,
    large: f64,
    height: f64,
    ball: f64,
    pub(super) follows: bool,
}

impl Arc {
    // For small cylinder meridian (s,c), c>0, write the radial vector
    // as -a N_large - b N_small. The plane fixes b. The unit length
    // condition is quadratic in a, with 1-b² = s² h(1+b)/(rc(1+c)).
    pub(super) fn eval(&self, s: f64) -> CurveDerivs {
        let (h, r, big) = (self.height, self.ball, self.large);
        let small = h + r;
        let c = ((1. - s) * (1. + s)).sqrt();
        let dc = -s / c;
        let y = self.offset + small * s;
        let x = ((big - y) * (big + y)).sqrt();
        let dx = -y * small / x;
        let g = y / big;
        let b = (small - h / c) / r;
        let db = h * dc / (r * c * c);
        let k = h / (r * c * (1. + c));
        let dk = -k * dc * (1. / c + 1. / (1. + c));
        let m = b * g;
        let dm = db * g + b * small / big;
        let root = (k * (1. + b) + m * m).sqrt();
        let a = s * (root - m);
        let da = root - m + s * ((dk * (1. + b) + k * db + 2. * m * dm) / (2. * root) - dm);
        let scale = 1. - r * a / big;
        let ds = -r * da / big;
        CurveDerivs {
            point: self.origin
                + self.axis * (x * scale)
                + self.transverse * (y * scale - r * b * s),
            d1: self.axis * (dx * scale + x * ds)
                + self.transverse * (small * scale + y * ds - r * (b + s * db)),
        }
    }

    // The large cylinder azimuthal direction e = (-Y,X)/B satisfies
    // X/B e·P' = h/c + rb(Y/B)² - rR a/B + h s²/c³ (1-(Y/B)²).
    // Positive values prove a regular section, including the factored end.
    fn regular(&self, s: I) -> bool {
        let i = I::point;
        let one = i(1.);
        let (h, r, big) = (i(self.height), i(self.ball), i(self.large));
        let small = h + r;
        let sqrt =
            |v: I| I::new(v.lo().sqrt().next_down(), v.hi().sqrt().next_up()).unwrap_or(I::ENTIRE);
        let c = sqrt(one - s.sqr());
        if !positive(c) {
            return false;
        }
        let g = (i(self.offset) + small * s) * reciprocal(big);
        let b = (small - h * reciprocal(c)) * reciprocal(r);
        let m = b * g;
        let disc = h * (one + b) * reciprocal(r * c * (one + c)) + m.sqr();
        if !positive(disc) || !positive(one - g.sqr()) {
            return false;
        }
        let a = s * (sqrt(disc) - m);
        positive(
            h * reciprocal(c) + r * b * g.sqr() - r * small * a * reciprocal(big)
                + h * s.sqr() * reciprocal(c.sqr() * c) * (one - g.sqr()),
        )
    }

    fn fit(
        mut self,
        ball: &RollingBall,
        plane: Plane,
        points: &[Point3],
        p: &Precision,
    ) -> Result<BlendSection> {
        let ratio = self.height / (self.height + self.ball);
        let hi = ((1. - ratio) * (1. + ratio)).sqrt();
        let range = ParamRange::bounded(0., hi);
        let mut knots = Vec::new();
        let mut last = None;
        let mut direction = None;
        for &q in points {
            if !q.is_finite() {
                return Err(bad());
            }
            let s = if q.distance(self.eval(0.).point) <= p.solver() {
                0.
            } else if q.distance(self.eval(hi).point) <= p.solver() {
                hi
            } else {
                project::closest_on_curve(|s| self.eval(s), range, q, p)?.param
            };
            let d = self.eval(s);
            if !d.point.is_finite() || !d.d1.is_finite() || d.point.distance(q) > p.linear() {
                return Err(bad());
            }
            if let Some(l) = last {
                let forward = match (I::point(s) - I::point(l)).sign() {
                    Some(Sign::Positive) => true,
                    Some(Sign::Negative) => false,
                    _ => return Err(bad()),
                };
                if direction.replace(forward).is_some_and(|was| was != forward) {
                    return Err(bad());
                }
            }
            last = Some(s);
            knots.push(s);
        }
        let direction = if direction.ok_or_else(bad)? { 1. } else { -1. };
        for t in &mut knots {
            *t *= direction;
        }
        let range = ParamRange::bounded(knots[0], knots[knots.len() - 1]);
        let mut stack = vec![(range.lo, range.hi, 0)];
        let mut budget = 4096usize;
        while let Some((l, r, depth)) = stack.pop() {
            if budget == 0 || depth > 26 {
                return Err(bad());
            }
            budget -= 1;
            if !self.regular(I::point(l * direction).hull(I::point(r * direction))) {
                let mid = l.midpoint(r);
                stack.extend([(l, mid, depth + 1), (mid, r, depth + 1)]);
            }
        }
        let d = self.eval(range.lo.midpoint(range.hi) * direction);
        let q = ball.project(d.point, p)?;
        if q.distance > p.linear() {
            return Err(bad());
        }
        let n = ball.eval(q.u, q.v).normal(p).ok_or_else(bad)?;
        self.follows =
            match dot(vector(n.cross(plane.frame().z())), vector(d.d1 * direction)).sign() {
                Some(Sign::Positive) => true,
                Some(Sign::Negative) => false,
                _ => return Err(bad()),
            };
        Ok(BlendSection {
            solution: Solution::Tangent(self),
            knots,
            range,
            direction,
            max_distance: p.solver(),
        })
    }
}

pub(super) fn section(
    ball: &RollingBall,
    spine: &CylinderSection,
    contacts: &[Radial; 2],
    plane: Plane,
    points: &[Point3],
    p: &Precision,
) -> Result<BlendSection> {
    let [small, large] = spine.cylinders();
    let a = small.frame();
    let b = large.frame();
    let f = plane.frame();
    let i = I::point;
    if !spine.range().periodic
        || contacts
            .iter()
            .any(|c| !matches!(c.support, Support::Cylinder(_)) || !positive(i(c.offset)))
        || !(f.z() == b.z() || f.z() == -b.z())
        || vector(a.z())
            .into_iter()
            .zip(vector(b.z()))
            .any(|(x, y)| x.sign() != Some(Sign::Zero) && y.sign() != Some(Sign::Zero))
    {
        return Err(bad());
    }
    let height = small.radius() - ball.radius;
    let h = (f.origin() - a.origin()).dot(f.z());
    if !positive(i(height) - i(p.linear())) || (h.abs() - height).abs() > p.solver() {
        return Err(bad());
    }
    let axis = match dot(vector(spine.eval(0.).point - b.origin()), vector(a.z())).sign() {
        Some(Sign::Positive) => a.z(),
        Some(Sign::Negative) => -a.z(),
        _ => return Err(bad()),
    };
    let origin = b.origin() + f.z() * (f.origin() - b.origin()).dot(f.z());
    let transverse = f.z().cross(axis);
    let offset = (a.origin() - b.origin()).dot(transverse);
    if !positive(i(large.radius()) - i(offset.abs()) - i(small.radius()) - i(p.linear())) {
        return Err(bad());
    }
    let mut result = None;
    for sign in [1., -1.] {
        let arc = Arc {
            origin,
            axis,
            transverse: transverse * sign,
            offset: offset * sign,
            large: large.radius(),
            height,
            ball: ball.radius,
            follows: false,
        };
        if let Ok(candidate) = arc.fit(ball, plane, points, p)
            && result.replace(candidate).is_some()
        {
            return Err(bad());
        }
    }
    result.ok_or_else(bad)
}
