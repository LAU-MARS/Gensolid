//! Finite transverse intersection of two NURBS supports.
//!
//! Fix one coordinate of A and solve F(t,x) = A(t,r) - B(u,v) = 0,
//! x=(r,u,v).  A candidate box is accepted only if for **every** t
//! the preconditioned map x -> x - M F(t,x) takes its interior into
//! itself and contracts in a weighted max norm.  Newton iterates only
//! propose boxes and evaluate already certified branches.
use super::{Equation, PatchSection, Sheet, bad, positive};
use crate::{BSurface, CurveDerivs, ParamRange, SurfaceDerivs, nurbs_bounds::bound_surface};
use gensolid_core::{Precision, Result};
use gensolid_math::{Interval as I, Point3, Sign, Vec3};
mod ruled;

type Bounds = [I; 3];
type Matrix = [Bounds; 3];
type Unknown = [f64; 3];

fn dot(a: Bounds, b: Bounds) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: Bounds, b: Bounds) -> Bounds {
    [(1, 2), (2, 0), (0, 1)].map(|(j, k)| a[j] * b[k] - a[k] * b[j])
}
fn iv(a: Vec3) -> Bounds {
    [a.x, a.y, a.z].map(I::point)
}
fn hull(a: Bounds, b: Bounds) -> Bounds {
    std::array::from_fn(|i| a[i].hull(b[i]))
}
fn signed(a: I) -> bool {
    matches!(a.sign(), Some(Sign::Negative | Sign::Positive))
}
fn range(i: I) -> ParamRange {
    ParamRange::bounded(i.lo(), i.hi())
}

/// Split at all intervening knots, including both one-sided partials
/// for a C0 knot lying exactly on a box boundary.
fn partials(patch: &BSurface, u: I, v: I) -> Result<[Bounds; 2]> {
    let (ku, kv) = patch.knots();
    let (nu, nv) = patch.counts();
    let (du, dv) = patch.degrees();
    let spans = |k: &[f64], d: usize, n: usize, t: I| {
        let i = k.partition_point(|&x| x < t.lo()).saturating_sub(1).max(d);
        let last = k.partition_point(|&x| x <= t.hi()).min(n);
        (i..last)
            .filter_map(|j| {
                (k[j] < k[j + 1]).then_some((
                    j,
                    ParamRange::bounded(t.lo().max(k[j]), t.hi().min(k[j + 1])),
                ))
            })
            .collect::<Vec<_>>()
    };
    let us = spans(ku, du, nu, u);
    let vs = spans(kv, dv, nv, v);
    if us.len().saturating_mul(vs.len()) > 32 {
        return Err(bad());
    }
    let mut result = None::<[Bounds; 2]>;
    for &(i, a) in &us {
        for &(j, b) in &vs {
            let x = if (du, dv) == (1, 2) {
                ruled::bound(patch, i, j, a, b)?
            } else {
                crate::nurbs_bounds::bound_surface_span(patch, i, j, a, b)?
            };
            result = Some(match result {
                None => [x.du, x.dv],
                Some([du, dv]) => [hull(du, x.du), hull(dv, x.dv)],
            });
        }
    }
    result.ok_or_else(bad)
}

#[cfg(test)]
#[test]
fn a_fold_at_an_endpoint_needs_both_one_sided_derivatives() -> Result<()> {
    let mut poles = Vec::new();
    for x in [0., 1., 0.] {
        for y in [-1., 1.] {
            poles.push(Point3::new(x, y, 0.));
        }
    }
    let s = BSurface::new(
        1,
        1,
        vec![0., 0., 1., 2., 2.],
        vec![0., 0., 1., 1.],
        3,
        2,
        poles,
        None,
    )?;
    let [du, _] = partials(&s, I::point(1.), I::point(0.5))?;
    assert!(du[0].contains(-1.) && du[0].contains(1.));
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Node {
    t: f64,
    x: Unknown,
}

#[derive(Clone, Debug, PartialEq)]
struct Slab {
    t: I,
    x: Bounds,
    seed: Unknown,
    correction: Bounds,
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct System {
    pub(super) a: Sheet,
    b: Sheet,
    u_first: bool,
    slabs: Vec<Slab>,
    precision: Precision,
}

struct Sample {
    a: SurfaceDerivs,
    error: Vec3,
    dt: Vec3,
    dr: Vec3,
    inverse: [Vec3; 3],
}

impl Sample {
    fn derivs(&self) -> CurveDerivs {
        let [r, _, _] = self.inverse.map(|w| -w.dot(self.dt));
        let d1 = self.dt + self.dr * r;
        CurveDerivs {
            point: self.a.point,
            d1,
        }
    }
}

struct BoundsAtSlab {
    dt: Bounds,
    j: Matrix,
    normal: Bounds,
}

impl System {
    fn axes<T>(&self, u: T, v: T) -> [T; 2] {
        if self.u_first { [u, v] } else { [v, u] }
    }
    fn domains(&self) -> [ParamRange; 3] {
        let (a, b) = self.a.ranges();
        let (u, v) = self.b.ranges();
        [self.axes(a, b)[1], u, v]
    }
    pub(super) fn parameter(&self, u: f64, v: f64) -> (f64, ParamRange) {
        let (a, b) = self.a.ranges();
        (self.axes(u, v)[0], self.axes(a, b)[0])
    }

    fn sample(&self, t: f64, x: Unknown) -> Result<Sample> {
        let [u, v] = self.axes(t, x[0]);
        let a = self.a.eval(u, v);
        let b = self.b.eval(x[1], x[2]);
        let [dt, dr] = self.axes(a.du, a.dv);
        let c = b.du.cross(b.dv);
        let det = dr.dot(c);
        if !det.is_finite() || !signed(dot(iv(dr), cross(iv(b.du), iv(b.dv)))) {
            return Err(bad());
        }
        let inverse = [c, dr.cross(b.dv), b.du.cross(dr)].map(|a| a / det);
        Ok(Sample {
            a,
            error: a.point - b.point,
            dt,
            dr,
            inverse,
        })
    }
    fn refine(&self, t: f64, mut x: Unknown, bounds: Bounds) -> Result<(Node, Sample)> {
        let p = self.precision;
        let threshold = p.solver() * (p.solver() / p.linear());
        let mut sample = self.sample(t, x)?;
        for _ in 0..f64::MANTISSA_DIGITS {
            let norm = sample.error.length();
            // A small *normal* separation can still place us a long way
            // along a nearly tangent surface. Resolve the displacement in
            // A's transverse coordinate as well as the spatial residual.
            let correction = sample.inverse[0].dot(sample.error).abs() * sample.dr.length();
            if norm <= threshold && correction <= threshold {
                break;
            }
            let next = std::array::from_fn(|k| {
                let step = sample.inverse[k].dot(sample.error);
                (x[k] - step).clamp(bounds[k].lo(), bounds[k].hi())
            });
            let s = self.sample(t, next)?;
            if s.error.length() >= norm {
                break;
            }
            sample = s;
            x = next;
        }
        if !sample.error.is_finite() || sample.error.length() > p.solver() {
            return Err(bad());
        }
        Ok((Node { t, x }, sample))
    }

    fn residual(&self, n: Node) -> Result<Bounds> {
        let [r, u, v] = n.x.map(I::point);
        let [a, b] = self.axes(I::point(n.t), r);
        let point = |sheet: &Sheet, a: I, b: I| -> Result<Bounds> {
            let patch = match sheet {
                Sheet::Offset(s) => return Ok(s.enclose(a, b)?.point),
                Sheet::Spline(s) => s,
            };
            if patch.degrees() == (1, 2) {
                let (ku, kv) = patch.knots();
                let (nu, nv) = patch.counts();
                let i = crate::nurbs::find_span(nu - 1, 1, a.lo(), ku);
                let j = crate::nurbs::find_span(nv - 1, 2, b.lo(), kv);
                Ok(ruled::bound(patch, i, j, range(a), range(b))?.point)
            } else {
                Ok(bound_surface(patch, range(a), range(b))?.point)
            }
        };
        let x = point(&self.a, a, b)?;
        let y = point(&self.b, u, v)?;
        Ok(std::array::from_fn(|i| x[i] - y[i]))
    }
    fn jacobian(&self, t: I, x: Bounds) -> Result<BoundsAtSlab> {
        let derivatives = |sheet: &Sheet, u, v| match sheet {
            Sheet::Spline(s) => partials(s, u, v),
            Sheet::Offset(s) => s.enclose(u, v).map(|b| [b.du, b.dv]),
        };
        let [a, b] = self.axes(t, x[0]);
        let [du, dv] = derivatives(&self.a, a, b)?;
        let [dt, dr] = self.axes(du, dv);
        let [u, v] = derivatives(&self.b, x[1], x[2])?;
        Ok(BoundsAtSlab {
            dt,
            j: [dr, u.map(|e| -e), v.map(|e| -e)],
            normal: cross(du, dv),
        })
    }

    // For fixed t on the common boundary, the derivative with respect
    // to x over the hull of both boxes has nonsingular interval bounds.
    // Thus the two roots must coincide by the integral mean-value formula.
    fn joint(&self, prev: &Slab, next: &Slab) -> Result<()> {
        let t = I::point(next.t.lo());
        let [r, u, v] = self.jacobian(t, hull(prev.x, next.x))?.j;
        if !signed(dot(r, cross(u, v))) {
            return Err(bad());
        }
        Ok(())
    }

    fn certify(&self, left: Node, right: Node, mid: Node, s: &Sample) -> Result<Slab> {
        let t = I::new(left.t, right.t).ok_or_else(bad)?;
        let dt = t - I::point(mid.t);
        let domains = self.domains();
        let mut x = [I::ENTIRE; 3];
        let mut radius = [0.; 3];
        for i in 0..3 {
            let c = mid.x[i];
            let d = domains[i];
            let velocity = s.inverse[i].dot(s.dt).abs();
            let speed = s.inverse[i].length();
            // A nearly constant coordinate still needs room for the
            // transverse residual of the other two directions. Scale
            // that allowance with the arc length of this slab.
            let excursion = (c - left.x[i])
                .abs()
                .max((c - right.x[i]).abs())
                .max(velocity * t.width() * 0.5)
                .max(speed * s.dt.length() * t.width() * 0.25)
                .max(speed * self.precision.solver());
            let r = (excursion * 2.).min((c - d.lo).min(d.hi - c));
            if !r.is_finite() || !positive(I::point(r)) {
                return Err(bad());
            }
            x[i] = I::new((c - r).max(d.lo), (c + r).min(d.hi)).ok_or_else(bad)?;
            radius[i] = (c - x[i].lo()).min(x[i].hi() - c).next_down();
            if !positive(I::point(radius[i])) {
                return Err(bad());
            }
        }
        let derivatives = self.jacobian(t, x)?;
        let normal = derivatives.normal;
        if !positive(dot(normal, normal)) {
            return Err(bad());
        }
        let residual = self.residual(mid)?;
        for (i, m) in s.inverse.map(iv).into_iter().enumerate() {
            let mut bound = dot(m, residual) + dot(m, derivatives.dt) * dt;
            for (j, &column) in derivatives.j.iter().enumerate() {
                let e = dot(m, column) - I::point(if i == j { 1. } else { 0. });
                let h = x[j] - I::point(mid.x[j]);
                let r = h.lo().abs().max(h.hi().abs());
                bound = bound + e * I::new(-r, r).ok_or_else(bad)?;
            }
            let mag = bound.lo().abs().max(bound.hi().abs());
            if !positive(I::point(radius[i]) - I::point(mag)) {
                return Err(bad());
            }
        }
        // At fixed t the integral mean Jacobian from the computed x to
        // the true root lies in these same intervals. The first row of
        // its inverse is (Bu × Bv) / det(J). Multiply by a bound on
        // |A_r| so the dot product with a residual bounds the error in
        // the resulting *spatial* point, even at a grazing intersection.
        let [dr, bu, bv] = derivatives.j;
        let n = cross(bu, bv);
        let det = dot(dr, n);
        let speed = I::point(
            dr.iter()
                .fold(I::point(0.), |s, d| s + d.sqr())
                .hi()
                .sqrt()
                .next_up(),
        );
        let correction = {
            let factor = crate::nurbs_bounds::divide(speed, det)?;
            n.map(|x| x * factor)
        };
        let slab = Slab {
            t,
            x,
            seed: mid.x,
            correction,
        };
        if let Some(prev) = self.slabs.last() {
            self.joint(prev, &slab)?;
        }
        Ok(slab)
    }
    fn cover(&mut self, nodes: &[Node]) -> Result<()> {
        let domains = self.domains().map(|r| I::point(r.lo).hull(I::point(r.hi)));
        let mut budget = if matches!(self.a, Sheet::Offset(_)) {
            4096usize
        } else {
            512usize
        };
        for pair in nodes.windows(2) {
            let mut stack = vec![(pair[0], pair[1], 0)];
            while let Some((left, right, depth)) = stack.pop() {
                if budget == 0 || depth > 32 {
                    return Err(bad());
                }
                budget -= 1;
                let t = left.t.midpoint(right.t);
                if !positive(I::point(t) - I::point(left.t))
                    || !positive(I::point(right.t) - I::point(t))
                {
                    return Err(bad());
                }
                let seed = std::array::from_fn(|k| left.x[k].midpoint(right.x[k]));
                let (mid, s) = self.refine(t, seed, domains)?;
                if let Ok(slab) = self.certify(left, right, mid, &s) {
                    self.slabs.push(slab);
                } else {
                    stack.extend([(mid, right, depth + 1), (left, mid, depth + 1)]);
                }
            }
        }
        Ok(())
    }
    pub(super) fn eval(&self, t: f64) -> CurveDerivs {
        let k = self
            .slabs
            .partition_point(|w| w.t.hi() < t)
            .min(self.slabs.len() - 1);
        let slab = &self.slabs[k];
        if slab.t.contains(t)
            && let Ok((node, s)) = self.refine(t, slab.seed, slab.x)
            && let Ok(residual) = self.residual(node)
            && let bound = dot(slab.correction, residual)
            && positive(
                I::point(self.precision.solver())
                    - I::point(bound.lo().abs().max(bound.hi().abs())),
            )
        {
            return s.derivs();
        }
        CurveDerivs {
            point: Point3::new(f64::NAN, f64::NAN, f64::NAN),
            d1: Vec3::ZERO,
        }
    }
}

impl PatchSection {
    /// Certify a transverse branch between two spline patches. Each
    /// witness is (u,v) on the first patch and (s,r) on the second.
    /// A single coordinate on the first patch must order the witnesses.
    pub fn between(a: &BSurface, b: &BSurface, uvst: &[[f64; 4]], p: &Precision) -> Result<Self> {
        if !(2..=4096).contains(&uvst.len()) {
            return Err(bad());
        }
        for (s, offset) in [(a, 0), (b, 2)] {
            let (u, v) = s.ranges();
            let (ku, kv) = s.knots();
            let (du, dv) = s.degrees();
            for (k, d, r, i) in [(ku, du, u, offset), (kv, dv, v, offset + 1)] {
                if r.periodic
                    || !(1..=5).contains(&d)
                    || k.windows(d + 1)
                        .any(|w| w[0] > r.lo && w[0] < r.hi && w[0] >= w[d])
                    || uvst
                        .iter()
                        .any(|q| !q[i].is_finite() || q[i] < r.lo || q[i] > r.hi)
                {
                    return Err(bad());
                }
            }
        }
        Self::sheets(Sheet::Spline(a.clone()), Sheet::Spline(b.clone()), uvst, p)
    }

    pub(super) fn sheets(a: Sheet, b: Sheet, uvst: &[[f64; 4]], p: &Precision) -> Result<Self> {
        let last = uvst.len() - 1;
        let (u, v) = a.ranges();
        let du = (uvst[last][0] - uvst[0][0]).abs() / (u.hi - u.lo);
        let dv = (uvst[last][1] - uvst[0][1]).abs() / (v.hi - v.lo);
        let first = du.total_cmp(&dv).is_gt();
        for u_first in [first, !first] {
            let sys = System {
                a: a.clone(),
                b: b.clone(),
                u_first,
                slabs: Vec::new(),
                precision: *p,
            };
            if let Ok(x) = Self::construct_pair(sys, uvst, p) {
                return Ok(x);
            }
        }
        Err(bad())
    }
    fn construct_pair(mut system: System, uvst: &[[f64; 4]], p: &Precision) -> Result<Self> {
        let mut nodes = uvst
            .iter()
            .map(|&[u, v, s, r]| {
                let [t, z] = system.axes(u, v);
                Node { t, x: [z, s, r] }
            })
            .collect::<Vec<_>>();
        let last = nodes.len() - 1;
        let reversed = positive(I::point(nodes[0].t) - I::point(nodes[last].t));
        if reversed {
            nodes.reverse()
        }
        if nodes
            .windows(2)
            .any(|a| !positive(I::point(a[1].t) - I::point(a[0].t)))
        {
            return Err(bad());
        }
        // A transverse branch can stop on a boundary of either support.
        // If a strict inclusion box has no room there, move *inside*
        // the endpoint ball and verify both spatial limits afterwards.
        if system.cover(&nodes).is_err() {
            system.slabs.clear();
            for (i, sign) in [(0, 1.), (last, -1.)] {
                let n = nodes[i];
                let speed = system.sample(n.t, n.x)?.derivs().d1.length();
                if !speed.is_finite() || speed <= p.solver() {
                    return Err(bad());
                }
                nodes[i].t += sign * p.linear() * 0.125 / speed;
            }
            system.cover(&nodes)?;
        }
        let range = ParamRange::bounded(nodes[0].t, nodes[last].t);
        let mut knots = vec![range.lo];
        knots.extend(system.slabs.iter().map(|w| w.t.hi()));
        if reversed {
            knots.reverse();
            for k in &mut knots {
                *k = Self::reflected(range, *k);
            }
            if knots
                .windows(2)
                .any(|w| !positive(I::point(w[1]) - I::point(w[0])))
            {
                return Err(bad());
            }
        }
        let result = Self {
            equation: Equation::Pair(Box::new(system)),
            knots,
            range,
            reversed,
        };
        let Equation::Pair(sys) = &result.equation else {
            return Err(bad());
        };
        for &[u, v, s, r] in uvst {
            let q = result.eval(result.parameter(u, v));
            if !q.point.is_finite()
                || !q.d1.is_finite()
                || q.point.distance(sys.a.eval(u, v).point) > p.linear()
                || q.point.distance(sys.b.eval(s, r).point) > p.linear()
            {
                return Err(bad());
            }
        }
        Ok(result)
    }
}
