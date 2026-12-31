//! Enclose the displaced point and both partials on a finite rectangle.
//! Restrict the derivative nets before applying the rational quotient and
//! unit-normal derivatives. At a join include both one-sided limits.
use super::*;
use crate::{NormalOffset, nurbs_bounds::NurbsBounds};

impl NormalOffset {
    pub(crate) fn enclose(&self, u: I, v: I) -> Result<NurbsBounds> {
        let g = self.basis.grid();
        let mut spans = [Vec::new(), Vec::new()];
        for (axis, t) in [u, v].into_iter().enumerate() {
            let k = g.knots[axis];
            let d = g.degree[axis];
            let n = g.n[axis];
            if d == 0 || g.periodic[axis] || t.lo() < k[d] || t.hi() > k[n] {
                return Err(unsupported());
            }
            let first = k.partition_point(|&x| x < t.lo()).saturating_sub(1).max(d);
            let last = k.partition_point(|&x| x <= t.hi()).min(n);
            for j in first..last {
                if k[j] < k[j + 1] {
                    spans[axis].push((j, [t.lo().max(k[j]), t.hi().min(k[j + 1])]));
                    if spans[axis].len() > 32 {
                        return Err(unsupported());
                    }
                }
            }
        }
        let mut out = None::<NurbsBounds>;
        let hull = |a: V, b: V| std::array::from_fn(|i| a[i].hull(b[i]));
        for &(i, a) in &spans[0] {
            for &(j, b) in &spans[1] {
                let span = [i, j];
                let mut nets = vec![Net::local(&g, span)];
                for (prev, axis) in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 1)] {
                    nets.push(nets[prev].derivative(axis, &g, span)?);
                }
                let mut h = [[I::point(0.); 4]; 10];
                for (value, net) in h.iter_mut().zip(&mut nets) {
                    net.restrict(&g, span, [a, b])?;
                    *value = net.hull();
                }
                let [q, du, dv, uu, uv, vv, ..] = cartesian(&h, &g)?;
                let normal = cross(du, dv);
                let inv = divide(I::point(1.), norm(normal))?;
                let n = scale(normal, inv);
                let d = I::point(self.distance);
                let displaced = |t, x, y| {
                    let dn = add(cross(x, dv), cross(du, y));
                    add(t, scale(add(dn, scale(n, -dot(n, dn))), d * inv))
                };
                let o = g.points[(i - g.degree[0]) * g.n[1] + j - g.degree[1]];
                let cell = NurbsBounds {
                    point: add(add([o.x, o.y, o.z].map(I::point), q), scale(n, d)),
                    du: displaced(du, uu, uv),
                    dv: displaced(dv, uv, vv),
                };
                out = Some(match out {
                    None => cell,
                    Some(old) => NurbsBounds {
                        point: hull(old.point, cell.point),
                        du: hull(old.du, cell.du),
                        dv: hull(old.dv, cell.dv),
                    },
                });
            }
        }
        out.ok_or_else(unsupported)
    }
}
