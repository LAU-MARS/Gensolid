//! Local homogeneous derivative nets, followed by the rational quotient
//! rule. Check positive definiteness of I - d II (the first fundamental
//! form minus distance times the second) throughout each knot cell.
use super::{Grid, unsupported};
use crate::nurbs_bounds::divide;
use gensolid_core::{Precision, Result};
use gensolid_math::{Interval as I, Sign};
mod cylinder;
mod joins;
pub(crate) use cylinder::CylinderSpine;
mod local;
pub(super) mod plane;
type V = [I; 3];
type H = [I; 4];
const ORDERS: [(usize, usize); 10] = [
    (0, 0),
    (1, 0),
    (0, 1),
    (2, 0),
    (1, 1),
    (0, 2),
    (3, 0),
    (2, 1),
    (1, 2),
    (0, 3),
];
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn scale(a: V, b: I) -> V {
    a.map(|x| x * b)
}
fn cross(a: V, b: V) -> V {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j] * b[k] - a[k] * b[j]
    })
}
fn dot(a: V, b: V) -> I {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sq(a: V) -> I {
    a[0].sqr() + a[1].sqr() + a[2].sqr()
}
fn norm(a: V) -> I {
    let n = sq(a);
    I::new(n.lo().max(0.).sqrt().next_down(), n.hi().sqrt().next_up()).unwrap_or(I::ENTIRE)
}
fn positive(x: I) -> bool {
    x.sign() == Some(Sign::Positive)
}

struct Net {
    degree: [usize; 2],
    poles: Vec<H>,
}
impl Net {
    fn local(g: &Grid<'_>, span: [usize; 2]) -> Self {
        let origin = (span[0] - g.degree[0]) * g.n[1] + span[1] - g.degree[1];
        Self::relative(g, span, origin)
    }
    fn relative(g: &Grid<'_>, span: [usize; 2], origin: usize) -> Self {
        let [a, b] = g.degree;
        let [i, j] = span;
        let mut poles = Vec::with_capacity((a + 1) * (b + 1));
        let origin = g.points[origin];
        for r in i - a..=i {
            for l in j - b..=j {
                let id = r * g.n[1] + l;
                let q = g.points[id];
                let w = I::point(g.weights.map_or(1., |w| w[id]));
                let [x, y, z] = [(q.x, origin.x), (q.y, origin.y), (q.z, origin.z)]
                    .map(|(x, y)| (I::point(x) - I::point(y)) * w);
                poles.push([x, y, z, w]);
            }
        }
        Self {
            degree: g.degree,
            poles,
        }
    }
    fn derivative(&self, axis: usize, g: &Grid<'_>, span: [usize; 2]) -> Result<Self> {
        let mut degree = self.degree;
        let d = degree[axis];
        if d == 0 {
            return Ok(Self {
                degree: [0, 0],
                poles: vec![[I::point(0.); 4]],
            });
        }
        degree[axis] -= 1;
        let k = g.knots[axis];
        let mut factors = Vec::with_capacity(d);
        for n in 0..d {
            let j = span[axis] - d + 1 + n;
            factors.push(divide(
                I::point(d as f64),
                I::point(k[j + d]) - I::point(k[j]),
            )?);
        }
        let nv = self.degree[1] + 1;
        let stride = if axis == 0 { nv } else { 1 };
        let mut poles = Vec::new();
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                let id = i * nv + j;
                let factor = factors[if axis == 0 { i } else { j }];
                let p = self.poles[id];
                let q = self.poles[id + stride];
                poles.push(std::array::from_fn(|k| (q[k] - p[k]) * factor));
            }
        }
        Ok(Self { degree, poles })
    }
    fn hull(&self) -> H {
        let mut h = self.poles[0];
        for p in self.poles.iter().skip(1) {
            h = std::array::from_fn(|i| h[i].hull(p[i]));
        }
        h
    }

    // On an inconclusive knot cell, extract each Bezier derivative net
    // once. Subdividing these nets avoids dependency growth from using
    // the same interval parameter at every de Boor layer.
    fn extract(&mut self, g: &Grid<'_>, span: [usize; 2]) -> Result<()> {
        self.restrict(
            g,
            span,
            std::array::from_fn(|i| [g.knots[i][span[i]], g.knots[i][span[i] + 1]]),
        )
    }

    fn restrict(&mut self, g: &Grid<'_>, span: [usize; 2], limits: [[f64; 2]; 2]) -> Result<()> {
        for (axis, s) in span.into_iter().enumerate() {
            let k = g.knots[axis];
            let d = self.degree[axis];
            for j in 0..=self.degree[1 - axis] {
                let index = |i: usize| {
                    if axis == 0 {
                        i * (self.degree[1] + 1) + j
                    } else {
                        j * (self.degree[1] + 1) + i
                    }
                };
                let row: Vec<_> = (0..=d).map(|i| self.poles[index(i)]).collect();
                for i in 0..=d {
                    self.poles[index(i)] = joins::blossom(&row, k, s, limits[axis], i)?;
                }
            }
        }
        Ok(())
    }

    fn split(mut self, axis: usize) -> (Self, Self) {
        let d = self.degree[axis];
        let mut right = Self {
            degree: self.degree,
            poles: self.poles.clone(),
        };
        for j in 0..=self.degree[1 - axis] {
            let index = |i: usize| {
                if axis == 0 {
                    i * (self.degree[1] + 1) + j
                } else {
                    j * (self.degree[1] + 1) + i
                }
            };
            for level in 1..=d {
                for i in (level..=d).rev() {
                    let (a, b) = (self.poles[index(i - 1)], self.poles[index(i)]);
                    self.poles[index(i)] = std::array::from_fn(|m| (a[m] + b[m]) * I::point(0.5));
                }
                right.poles[index(d - level)] = self.poles[index(d)];
            }
        }
        (self, right)
    }
}

fn cartesian(net: &[H], g: &Grid<'_>) -> Result<[V; 10]> {
    let inv = divide(I::point(1.), net[0][3])?;
    let mut xyz = [[I::point(0.); 3]; 10];
    // D^a(X)=sum_{b<=a} binom(a,b) D^b(S) D^(a-b)(W).
    let choose = |n: usize, k: usize| if k == 0 || k == n { 1. } else { n as f64 };
    let idx = |u: usize, v: usize| (u + v) * (u + v + 1) / 2 + v;
    for (n, (u, v)) in ORDERS.into_iter().enumerate() {
        let [x, y, z, _] = net[n];
        let mut a = [x, y, z];
        for (i, (r, s)) in ORDERS.into_iter().take(n).enumerate() {
            if r <= u && s <= v {
                let w = net[idx(u - r, v - s)][3];
                a = add(a, scale(xyz[i], -w * I::point(choose(u, r) * choose(v, s))));
            }
        }
        xyz[n] = scale(a, inv);
    }
    if let Some(d) = g.sweep {
        xyz[2] = [d.x, d.y, d.z].map(I::point);
    }
    Ok(xyz)
}

fn bounds(x: [V; 10], distance: f64, p: &Precision) -> Result<[f64; 5]> {
    let [_, u, v, uu, uv, vv, uuu, uuv, uvv, vvv] = x;
    let a = cross(u, v);
    let length = norm(a);
    if !positive(length - I::point(p.angular()) * norm(u) * norm(v)) {
        return Err(unsupported());
    }
    let inv = divide(I::point(1.), length)?;
    let n = scale(a, inv);
    let d = I::point(distance);
    let e = sq(u) - d * dot(n, uu);
    let f = dot(u, v) - d * dot(n, uv);
    let h = sq(v) - d * dot(n, vv);
    if !positive(e) || !positive(e * h - f.sqr()) {
        return Err(unsupported());
    }
    let au = add(cross(uu, v), cross(u, uv));
    let av = add(cross(uv, v), cross(u, vv));
    let auu = add(
        add(cross(uuu, v), scale(cross(uu, uv), I::point(2.))),
        cross(u, uuv),
    );
    let auv = add(add(cross(uuv, v), cross(uu, vv)), cross(u, uvv));
    let avv = add(
        add(cross(uvv, v), scale(cross(uv, vv), I::point(2.))),
        cross(u, vvv),
    );
    // n_i = (Id - nn^T) a_i / |a|. Differentiating once more
    // contributes two terms from nn^T and one from the reciprocal.
    let (nu, nv) = (norm(au) * inv, norm(av) * inv);
    let second = |b: V, r: I, s: I| norm(b) * inv + I::point(3.) * r * s;
    let d = I::point(distance.abs());
    let result = [
        norm(u) + d * nu,
        norm(v) + d * nv,
        norm(uu) + d * second(auu, nu, nu),
        norm(uv) + d * second(auv, nu, nv),
        norm(vv) + d * second(avv, nv, nv),
    ]
    .map(I::hi);
    if !result.iter().all(|a| a.is_finite()) {
        return Err(unsupported());
    }
    Ok(result)
}

fn span_range(g: &Grid<'_>, axis: usize, i: usize) -> Result<I> {
    I::new(g.knots[axis][i], g.knots[axis][i + 1]).ok_or_else(unsupported)
}

pub(super) fn prove(g: &Grid<'_>, distance: f64, p: &Precision) -> Result<[f64; 5]> {
    let mut maximum = [0f64; 5];
    let mut budget = 65536usize;
    joins::prove(g, distance, p)?;
    for i in g.degree[0]..g.n[0] {
        let u = span_range(g, 0, i)?;
        if u.lo() >= u.hi() {
            continue;
        }
        for j in g.degree[1]..g.n[1] {
            let v = span_range(g, 1, j)?;
            if v.lo() >= v.hi() {
                continue;
            }
            let span = [i, j];
            let mut nets = vec![Net::local(g, span)];
            for (prev, axis) in [
                (0, 0),
                (0, 1),
                (1, 0),
                (1, 1),
                (2, 1),
                (3, 0),
                (3, 1),
                (4, 1),
                (5, 1),
            ] {
                nets.push(nets[prev].derivative(axis, g, span)?);
            }
            let mut todo = vec![(nets, 0)];
            while let Some((mut nets, depth)) = todo.pop() {
                budget = budget.checked_sub(1).ok_or_else(unsupported)?;
                let h: [H; 10] = std::array::from_fn(|i| nets[i].hull());
                if let Ok(b) = bounds(cartesian(&h, g)?, distance, p) {
                    for k in 0..5 {
                        maximum[k] = maximum[k].max(b[k]);
                    }
                    continue;
                }
                if depth >= 14 {
                    return Err(unsupported());
                }
                if depth == 0 {
                    for net in &mut nets {
                        net.extract(g, span)?;
                    }
                }
                let axis = if g.sweep.is_some() { 0 } else { depth % 2 };
                let (left, right) = nets.into_iter().map(|net| net.split(axis)).unzip();
                todo.push((left, depth + 1));
                todo.push((right, depth + 1));
            }
        }
    }
    Ok(maximum)
}
