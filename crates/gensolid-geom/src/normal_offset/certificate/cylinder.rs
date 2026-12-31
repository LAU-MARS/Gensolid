//! A cylinder cuts a translated profile Q(u) + v D at two explicit roots.
//! Write (x,y) = dot/cross of D and Q in the cylinder's normal plane,
//! k = |D_perp|². Then (x + k v)² = k R² - y². Its strict positivity
//! over each full interval separates both roots and certifies transverse
//! support normals. An outer construction limit may lie on the terminal
//! tangent plane. Such a continuation never extends the profile contact.
use super::*;
use crate::{CurveDerivs, Cylinder, NormalOffset, ParamRange};
use gensolid_math::{Point3, Vec3};

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct CylinderSpine {
    pub(crate) sheet: NormalOffset,
    pub(crate) cylinder: Cylinder,
    axis: Vec3,
    side: f64,
    pub(crate) sign: f64,
}

fn vector(v: Vec3) -> V {
    [v.x, v.y, v.z].map(I::point)
}

pub(crate) struct Motion {
    pub(crate) center: V,
    pub(crate) velocity: V,
    pub(crate) radius: V,
    pub(crate) change: V,
}

impl CylinderSpine {
    pub(crate) fn new(
        sheet: &NormalOffset,
        cylinder: Cylinder,
        sense: f64,
        chart: &[Point3],
        p: &Precision,
    ) -> Result<(Self, ParamRange, Vec<f64>)> {
        let axis = sheet.direction().ok_or_else(unsupported)?;
        let dom = sheet.ranges().0;
        if dom.periodic
            || !(2..=4096).contains(&chart.len())
            || chart.iter().any(|q| !q.is_finite())
            || sense.abs().to_bits() != 1f64.to_bits()
        {
            return Err(unsupported());
        }
        let f = cylinder.frame();
        let a = dot(vector(axis), vector(f.x()));
        let b = dot(vector(axis), vector(f.y()));
        let side_at = |q: Point3| {
            let r = [q.x, q.y, q.z];
            let o = f.origin();
            let diff = std::array::from_fn(|j| I::point(r[j]) - I::point([o.x, o.y, o.z][j]));
            (a * dot(diff, vector(f.x())) + b * dot(diff, vector(f.y()))).sign()
        };
        let side = match side_at(chart[0]) {
            Some(Sign::Positive) => 1.,
            Some(Sign::Negative) => -1.,
            _ => return Err(unsupported()),
        };
        // (Qu × D) × N = D (Qu · N) - Qu (D · N).
        let sign = -sense * side;
        let c = Self {
            sheet: sheet.clone(),
            cylinder,
            axis,
            side,
            sign,
        };
        let mut parameters = Vec::new();
        let mut interior = false;
        for &q in chart {
            if side_at(q) != I::point(side).sign() {
                return Err(unsupported());
            }
            let hit = sheet.project(q, p)?;
            let mut u = hit.u;
            if hit.distance > p.solver() {
                let h = sheet.eval(u, 0.);
                let flat = h.du - axis * h.du.dot(axis);
                let step = (q - h.point).dot(flat) / flat.length_squared();
                if !(u.to_bits() == dom.lo.to_bits()
                    && I::point(step).sign() == Some(Sign::Negative)
                    || u.to_bits() == dom.hi.to_bits() && positive(I::point(step)))
                {
                    return Err(unsupported());
                }
                u += step;
            } else {
                interior = true;
            }
            let t = sign * u;
            let d = c.eval(t).0;
            if !d.point.is_finite()
                || !d.d1.is_finite()
                || d.point.distance(q) > p.linear()
                || parameters
                    .last()
                    .is_some_and(|&a| !positive(I::point(t) - I::point(a)))
            {
                return Err(unsupported());
            }
            parameters.push(t);
        }
        if !interior {
            return Err(unsupported());
        }
        let range = ParamRange::bounded(parameters[0], parameters[parameters.len() - 1]);
        let mut knots = vec![range.lo, range.hi];
        for &k in sheet.basis.grid().knots[0] {
            let t = sign * k;
            if t > range.lo && t < range.hi {
                knots.push(t);
            }
        }
        knots.sort_by(f64::total_cmp);
        knots.dedup_by(|x, y| x.to_bits() == y.to_bits());
        let mut budget = 4096usize;
        for ends in knots.windows(2) {
            let mut stack = vec![(ends[0], ends[1], 0)];
            while let Some((l, r, depth)) = stack.pop() {
                if budget == 0 || depth > 26 {
                    return Err(unsupported());
                }
                budget -= 1;
                if c.bounds(I::new(l, r).ok_or_else(unsupported)?, p).is_err() {
                    let mid = l.midpoint(r);
                    stack.extend([(l, mid, depth + 1), (mid, r, depth + 1)]);
                }
            }
        }
        Ok((c, range, knots))
    }

    pub(crate) fn eval(&self, t: f64) -> (CurveDerivs, Vec3, Vec3) {
        let u = self.sign * t;
        let s = self.sheet.ranges().0.normalize(u);
        let (q, r, dr) = self.sheet.with_radius(s, 0.);
        let point = q.point + q.du * (u - s);
        let f = self.cylinder.frame();
        let a = self.axis.dot(f.x());
        let b = self.axis.dot(f.y());
        let k = a * a + b * b;
        let xy = |v: Vec3| {
            (
                a * f.x().dot(v) + b * f.y().dot(v),
                a * f.y().dot(v) - b * f.x().dot(v),
            )
        };
        let (x, y) = xy(point - f.origin());
        let (dx, dy) = xy(q.du);
        let root = self.side * (k * self.cylinder.radius().powi(2) - y * y).sqrt();
        let v = (root - x) / k;
        let dv = (-y * dy / root - dx) / k;
        (
            CurveDerivs {
                point: point + self.axis * v,
                d1: (q.du + self.axis * dv) * self.sign,
            },
            r,
            if u.to_bits() == s.to_bits() {
                dr * self.sign
            } else {
                Vec3::ZERO
            },
        )
    }

    fn profile(&self, u: I) -> Result<[V; 4]> {
        let g = self.sheet.basis.grid();
        let k = g.knots[0];
        let d = g.degree[0];
        let dom = self.sheet.ranges().0;
        let a = dom.normalize(u.lo());
        let b = dom.normalize(u.hi());
        let first = k.partition_point(|&x| x < a).saturating_sub(1).max(d);
        let last = k.partition_point(|&x| x <= b).min(g.n[0]);
        let mut hull = None::<[V; 4]>;
        for j in first..last {
            if k[j] >= k[j + 1] {
                continue;
            }
            let span = [j, 0];
            let mut net = Net::local(&g, span);
            let mut h = [[I::point(0.); 4]; 10];
            for index in [0, 1, 3] {
                let mut local = Net {
                    degree: net.degree,
                    poles: net.poles.clone(),
                };
                local.restrict(&g, span, [[a.max(k[j]), b.min(k[j + 1])], [0., 0.]])?;
                h[index] = local.hull();
                net = net.derivative(0, &g, span)?;
            }
            let [q, du, dv, uu, ..] = cartesian(&h, &g)?;
            let cross_uv = cross(du, dv);
            let inv = divide(I::point(1.), norm(cross_uv))?;
            let n = scale(cross_uv, inv);
            let dn = cross(uu, dv);
            let distance = I::point(self.sheet.distance);
            let r = scale(n, -distance);
            let dr = scale(add(dn, scale(n, -dot(n, dn))), -distance * inv);
            let velocity = add(du, scale(dr, I::point(-1.)));
            let base = add(vector(g.points[j - d].to_vec()), add(q, scale(n, distance)));
            let extension = (I::point(u.lo()) - I::point(a)).hull(I::point(u.hi()) - I::point(b));
            let (point, change) = if u.lo() < dom.lo || u.hi() > dom.hi {
                (
                    add(base, scale(velocity, extension)),
                    dr.map(|v| v.hull(I::point(0.))),
                )
            } else {
                (base, dr)
            };
            let cell = [point, velocity, r, change];
            hull = Some(match hull {
                None => cell,
                Some(old) => {
                    std::array::from_fn(|i| std::array::from_fn(|j| old[i][j].hull(cell[i][j])))
                }
            });
        }
        hull.ok_or_else(unsupported)
    }

    pub(crate) fn bounds(&self, t: I, p: &Precision) -> Result<Motion> {
        let u = if self.sign.is_sign_negative() { -t } else { t };
        let [q, dq, r, dr] = self.profile(u)?;
        let f = self.cylinder.frame();
        let axis = vector(self.axis);
        let a = dot(axis, vector(f.x()));
        let b = dot(axis, vector(f.y()));
        let k = a.sqr() + b.sqr();
        let xy = |v| {
            (
                a * dot(v, vector(f.x())) + b * dot(v, vector(f.y())),
                a * dot(v, vector(f.y())) - b * dot(v, vector(f.x())),
            )
        };
        let (x, mut y) = xy(add(q, vector(-f.origin().to_vec())));
        let (dx, dy) = xy(dq);
        let radius = I::point(self.cylinder.radius());
        // Projecting a tall rotated cell as an axis-aligned box can lose
        // the full axial cancellation. Use an interval mean value bound.
        if !positive(k * radius.sqr() - y.sqr()) {
            let mid = I::point(u.lo().midpoint(u.hi()));
            y = xy(add(self.profile(mid)?[0], vector(-f.origin().to_vec()))).1 + dy * (u - mid);
        }
        let disc = k * radius.sqr() - y.sqr();
        if !positive(disc - (radius * I::point(p.angular()) + I::point(p.solver())).sqr()) {
            return Err(unsupported());
        }
        let root = I::point(self.side)
            * I::new(disc.lo().sqrt().next_down(), disc.hi().sqrt().next_up())
                .ok_or_else(unsupported)?;
        let v = divide(root - x, k)?;
        let dv = divide(-divide(y * dy, root)? - dx, k)?;
        Ok(Motion {
            center: add(q, scale(axis, v)),
            velocity: scale(add(dq, scale(axis, dv)), I::point(self.sign)),
            radius: r,
            change: scale(dr, I::point(self.sign)),
        })
    }
}
