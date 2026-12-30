//! Certify the signed plane residual F over complete knot cells.
//! Every zero crosses the plane in the same direction along v.
//! Opposite signs on the two v boundaries then give one root per u.
use super::*;
use crate::Plane;
use gensolid_math::Point3;

struct Cut {
    plane: Plane,
    d: I,
    sign: I,
    tol: I,
    angular: I,
}

impl Cut {
    fn accepts(&self, h: &[H; 10], origin: Point3, g: &Grid<'_>, sides: [bool; 2]) -> Result<bool> {
        let [x, u, v, _, uv, vv, ..] = cartesian(h, g)?;
        let f = self.plane.frame();
        let z = f.z();
        let direction = scale([z.x, z.y, z.z].map(I::point), self.sign);
        let p = f.origin();
        let q = [(origin.x, p.x), (origin.y, p.y), (origin.z, p.z)]
            .map(|(a, b)| I::point(a) - I::point(b));
        let base = dot(add(q, x), direction);
        let aside =
            |r: I| (!sides[0] && positive(r - self.tol)) || (!sides[1] && positive(-r - self.tol));
        // Exclude whole cells before interval normalization of the normal.
        if aside(
            base + I::new(-self.d.hi().abs(), self.d.hi().abs()).ok_or_else(unsupported)?
                * norm(direction),
        ) {
            return Ok(true);
        }
        let a = cross(u, v);
        let inv = divide(I::point(1.), norm(a))?;
        let n = scale(a, inv);
        let r = base + self.d * dot(n, direction);
        if aside(r) {
            return Ok(true);
        }
        if sides[0] || sides[1] {
            return Ok(false);
        }
        // d_v normalize(a) = (Id - n n^T) a_v / |a|.
        let av = add(cross(uv, v), cross(u, vv));
        let slope = dot(v, direction)
            + self.d * inv * (dot(av, direction) - dot(n, direction) * dot(av, n));
        Ok(positive(
            slope - self.angular * (norm(v) + I::point(self.d.hi().abs()) * norm(av) * inv),
        ))
    }
}

pub(crate) fn certify(
    s: &super::super::NormalOffset,
    plane: Plane,
    sign: f64,
    p: &Precision,
) -> Result<()> {
    let g = &s.basis.grid();
    if g.periodic[1] || g.sweep.is_some() {
        return Err(unsupported());
    }
    let cut = Cut {
        plane,
        d: I::point(s.distance),
        sign: I::point(sign),
        tol: I::point(p.solver()),
        angular: I::point(p.angular()),
    };
    let mut budget = 65536usize;
    for i in g.degree[0]..g.n[0] {
        if g.knots[0][i] >= g.knots[0][i + 1] {
            continue;
        }
        for j in g.degree[1]..g.n[1] {
            if g.knots[1][j] >= g.knots[1][j + 1] {
                continue;
            }
            let span = [i, j];
            let origin = g.points[(i - g.degree[0]) * g.n[1] + j - g.degree[1]];
            let mut nets = vec![Net::local(g, span)];
            for (prev, axis) in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 1)] {
                nets.push(nets[prev].derivative(axis, g, span)?);
            }
            let k = g.knots[1];
            let sides = [k[j] <= k[g.degree[1]], k[j + 1] >= k[g.n[1]]];
            let mut stack = vec![(nets, sides, 0)];
            while let Some((mut nets, sides, depth)) = stack.pop() {
                budget = budget.checked_sub(1).ok_or_else(unsupported)?;
                let mut h = [[I::point(0.); 4]; 10];
                for (q, net) in h.iter_mut().zip(&nets) {
                    *q = net.hull();
                }
                if cut.accepts(&h, origin, g, sides).is_ok_and(|x| x) {
                    continue;
                }
                if depth >= 20 {
                    return Err(unsupported());
                }
                if depth == 0 {
                    for net in &mut nets {
                        net.extract(g, span)?;
                    }
                }
                let axis = 1 - depth % 2;
                let (a, b) = nets.into_iter().map(|n| n.split(axis)).unzip();
                stack.push((a, [sides[0], sides[1] && axis == 0], depth + 1));
                stack.push((b, [sides[0] && axis == 0, sides[1]], depth + 1));
            }
        }
    }
    Ok(())
}
