//! Certify a single implicit root on every ruling of a parameter box.
//! Blossom evaluation restricts one knot cell to a tensor Bernstein net.
//! All weights are positive. Clearing their denominator preserves signs.
use super::{Cutter, Graph, Sheet, Window};
use crate::nurbs_bounds::divide;
use gensolid_core::{Error, Result};
use gensolid_math::{Interval as I, Sign};
// Weighted local X, Y, Z, radius law and weight.
type Homogeneous = [I; 5];
type Net = Vec<Vec<Homogeneous>>;

fn bad() -> Error {
    Error::unimplemented("uncertified spline section rectangle")
}

#[derive(Clone, Copy)]
struct Span {
    index: usize,
    lo: f64,
    hi: f64,
}

fn restrict(input: &[Homogeneous], knots: &[f64], span: Span) -> Result<Vec<Homogeneous>> {
    let degree = input.len() - 1;
    let mut output = Vec::with_capacity(input.len());
    for right in 0..=degree {
        let mut q = input.to_vec();
        for j in 1..=degree {
            let t = if j <= degree - right {
                span.lo
            } else {
                span.hi
            };
            for i in (j..=degree).rev() {
                let a = I::point(knots[span.index - degree + i]);
                let b = I::point(knots[span.index + 1 + i - j]);
                // At a knot use the exact endpoint of the affine map.
                // Subtracting vastly different weights loses this identity.
                if I::point(t) == b {
                    continue;
                }
                if I::point(t) == a {
                    q[i] = q[i - 1];
                    continue;
                }
                let alpha = divide(I::point(t) - a, b - a)?;
                q[i] = std::array::from_fn(|k| q[i - 1][k] + alpha * (q[i][k] - q[i - 1][k]));
            }
        }
        output.push(q[degree]);
    }
    Ok(output)
}

impl Graph {
    fn net(&self, t: Span, r: Span) -> Result<Net> {
        let Sheet::Spline(patch) = &self.patch else {
            return Err(bad());
        };
        let [pt, pr] = self.axes(patch.degrees());
        let [kt, kr] = self.axes(patch.knots());
        let n = patch.counts().1;
        let mut rows = Vec::new();
        for i in t.index - pt..=t.index {
            let mut line = Vec::new();
            for j in r.index - pr..=r.index {
                let id = if self.u_first { i * n + j } else { j * n + i };
                let w = patch.weights().map_or(1., |ws| ws[id]);
                line.push(self.cutter.local(patch.points()[id], w));
            }
            rows.push(restrict(&line, kr, r)?);
        }
        let mut out = vec![vec![[I::point(0.); 5]; pr + 1]; pt + 1];
        for j in 0..=pr {
            let col = rows.iter().map(|row| row[j]).collect::<Vec<_>>();
            for (i, h) in restrict(&col, kt, t)?.into_iter().enumerate() {
                out[i][j] = h;
            }
        }
        Ok(out)
    }

    /// F has opposite signs on the lower and upper boundaries and
    /// dF/dr has one strict sign on the whole (possibly multi-span) box.
    pub(super) fn certify(&self, w: &Window, previous_normal: &mut Option<[I; 3]>) -> Result<bool> {
        let patch = match &self.patch {
            Sheet::Offset(s) => return Ok(self.certify_offset(s, w).is_ok_and(|v| v)),
            Sheet::Spline(patch) => patch,
        };
        let mut normals = None::<[I; 3]>;
        let [kt, kr] = self.axes(patch.knots());
        let [dt, dr] = self.axes(patch.degrees());
        let [nt, nr] = self.axes(patch.counts());
        let [domain, _] = self.axes(self.patch.ranges());
        let segments = |k: &[f64], degree: usize, count: usize, lo: f64, hi: f64| {
            let first = k
                .partition_point(|&v| v <= lo)
                .saturating_sub(1)
                .max(degree);
            let last = k.partition_point(|&v| v < hi).min(count);
            (first..last)
                .filter_map(|i| {
                    let l = k[i].max(lo);
                    let h = k[i + 1].min(hi);
                    (l < h).then_some(Span {
                        index: i,
                        lo: l,
                        hi: h,
                    })
                })
                .collect::<Vec<_>>()
        };
        let rs = segments(kr, dr, nr, w.a, w.b);
        if rs.is_empty() {
            return Ok(false);
        }
        let period = domain.hi - domain.lo;
        let mut covered = false;
        for shift in if domain.periodic { -1..=1 } else { 0..=0 } {
            let offset = period * f64::from(shift);
            for t in segments(kt, dt, nt, w.lo - offset, w.hi - offset) {
                covered = true;
                for (k, &r) in rs.iter().enumerate() {
                    let net = self.net(t, r)?;
                    if self.cutter.major.is_some() {
                        // A single valid quartic root per ruling does not
                        // exclude a fold between two individually regular
                        // cells. Bound the normal cone on both sides of
                        // each knot, including knots at window boundaries.
                        let n = normal_bounds(&net)?;
                        normals = Some(match normals {
                            None => n,
                            Some(h) => std::array::from_fn(|k| h[k].hull(n[k])),
                        });
                    } else if !regular(&net)? {
                        return Ok(false);
                    }
                    let coeff = self.cutter.residual(&net)?;
                    for row in &coeff {
                        let sign = |x: I| if self.positive { x.sign() } else { (-x).sign() };
                        if (k == 0 && sign(row[0]) != Some(Sign::Negative))
                            || (k + 1 == rs.len()
                                && sign(row[row.len() - 1]) != Some(Sign::Positive))
                            || row
                                .windows(2)
                                .any(|v| sign(v[1] - v[0]) != Some(Sign::Positive))
                        {
                            return Ok(false);
                        }
                    }
                }
            }
        }
        if let Some(n) = normals {
            let agrees = |b: [I; 3]| {
                (n[0] * b[0] + n[1] * b[1] + n[2] * b[2]).sign() == Some(Sign::Positive)
            };
            if !agrees(n) || !previous_normal.is_none_or(agrees) {
                return Ok(false);
            }
            *previous_normal = Some(n);
        }
        Ok(covered)
    }
}

// A unique parameter root on a folded patch can still retrace the same
// spatial arc. Prove rank two on each cell. For S=X/W the partials, up
// to positive factors, are convex combinations of dX - S*dW. Bound S
// by the rational control hull and each derivative by its differences.
fn regular(net: &Net) -> Result<bool> {
    if net[0].len() == 2 && ruled_regular(net)? {
        return Ok(true);
    }
    Ok(normal_bounds(net)?
        .into_iter()
        .any(|v| matches!(v.sign(), Some(Sign::Positive | Sign::Negative))))
}

fn normal_bounds(net: &Net) -> Result<[I; 3]> {
    let first = net[0][0];
    let mut hull = [I::point(0.); 3];
    for k in 0..3 {
        hull[k] = divide(first[k], first[4])?;
    }
    for h in net.iter().flatten() {
        for k in 0..3 {
            hull[k] = hull[k].hull(divide(h[k], h[4])?);
        }
    }
    let delta = |a: Homogeneous, b: Homogeneous| -> [I; 3] {
        std::array::from_fn(|k| b[k] - a[k] - hull[k] * (b[4] - a[4]))
    };
    let mut dt = delta(first, net[1][0]);
    let mut dr = delta(first, net[0][1]);
    for (i, row) in net.iter().enumerate() {
        for (j, &q) in row.iter().enumerate() {
            if i > 0 {
                let d = delta(net[i - 1][j], q);
                dt = std::array::from_fn(|k| dt[k].hull(d[k]));
            }
            if j > 0 {
                let d = delta(row[j - 1], q);
                dr = std::array::from_fn(|k| dr[k].hull(d[k]));
            }
        }
    }
    Ok([(1, 2), (2, 0), (0, 1)].map(|(i, j)| dt[i] * dr[j] - dt[j] * dr[i]))
}

// On a rational ruled patch, the transverse tangent points from one
// boundary curve to the other. Modulo that ruling, the longitudinal
// tangent is a positive blend of the boundary derivatives. Each rational
// Bezier derivative is a positive sum of forward control chords. Prove
// one common projected orientation for those chords and all rulings.
fn ruled_regular(net: &Net) -> Result<bool> {
    let mut rows = [Vec::new(), Vec::new()];
    for pair in net {
        for side in 0..2 {
            let [x, y, z, _, w] = pair[side];
            rows[side].push([divide(x, w)?, divide(y, w)?, divide(z, w)?]);
        }
    }
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let mut orientation = None;
        let mut valid = true;
        for side in 0..2 {
            let row = &rows[side];
            for (k, a) in row.iter().enumerate() {
                for b in &row[k + 1..] {
                    for c in &rows[1 - side] {
                        let area = (b[i] - a[i]) * (c[j] - a[j]) - (b[j] - a[j]) * (c[i] - a[i]);
                        let sign = if side == 0 {
                            area.sign()
                        } else {
                            (-area).sign()
                        };
                        valid &= matches!(sign, Some(Sign::Positive | Sign::Negative))
                            && (orientation.is_none() || orientation == sign);
                        orientation = sign;
                    }
                }
            }
        }
        if valid {
            return Ok(true);
        }
    }
    Ok(false)
}

fn binomial(n: usize, k: usize) -> f64 {
    let mut c = 1usize;
    for j in 0..k {
        c = c * (n - j) / (j + 1);
    }
    c as f64
}

impl Cutter {
    /// Coordinates of a homogeneous control point in the cutting frame.
    /// For a cone the last coordinate includes the linear radius law.
    fn local(self, q: gensolid_math::Point3, weight: f64) -> Homogeneous {
        let frame = self.frame;
        let p = frame.origin();
        let dot = |axis: gensolid_math::Vec3| {
            ((I::point(q.x) - I::point(p.x)) * I::point(axis.x)
                + (I::point(q.y) - I::point(p.y)) * I::point(axis.y)
                + (I::point(q.z) - I::point(p.z)) * I::point(axis.z))
                * I::point(weight)
        };
        let z = dot(frame.z());
        let w = I::point(self.radius) * I::point(weight) + I::point(self.slope) * z;
        [dot(frame.x()), dot(frame.y()), z, w, I::point(weight)]
    }

    // Products of two Bernstein polynomials have degree 2n. Keep the
    // combinatorial factors explicit so cancellation is enclosed as well.
    fn residual(self, h: &Net) -> Result<Vec<Vec<I>>> {
        if self.plane {
            return Ok(h
                .iter()
                .map(|row| row.iter().map(|v| v[2]).collect())
                .collect());
        }
        if let Some(major) = self.major {
            return torus_residual(h, major);
        }
        let (n, m) = (h.len() - 1, h[0].len() - 1);
        let mut result = vec![vec![I::point(0.); 2 * m + 1]; 2 * n + 1];
        for (i, row) in h.iter().enumerate() {
            for (j, x) in row.iter().enumerate() {
                for (k, line) in h.iter().enumerate() {
                    for (l, y) in line.iter().enumerate() {
                        let mut term = x[0] * y[0] + x[1] * y[1] - x[3] * y[3];
                        if self.sphere {
                            term = term + x[2] * y[2];
                        }
                        let factor =
                            binomial(n, i) * binomial(n, k) * binomial(m, j) * binomial(m, l);
                        result[i + k][j + l] = result[i + k][j + l] + term * I::point(factor);
                    }
                }
            }
        }
        for (i, line) in result.iter_mut().enumerate() {
            for (j, v) in line.iter_mut().enumerate() {
                *v = divide(*v, I::point(binomial(2 * n, i) * binomial(2 * m, j)))?;
                if !v.lo().is_finite() || !v.hi().is_finite() {
                    return Err(bad());
                }
            }
        }
        Ok(result)
    }
}

// With homogeneous coordinates (X,Y,Z,W), form
// H = X² + Y² + Z² + (R²-r²)W², A = 2R X W, B = 2R Y W.
// The quartic H²-A²-B² is the original equation times a positive
// denominator and a factor bounded below by R²-r². This argument is
// restricted to ring tori. Keep Bernstein coefficients multiplied by
// their binomials across both products so only the final step divides.
fn torus_residual(h: &Net, major: f64) -> Result<Vec<Vec<I>>> {
    let (n, m) = (h.len() - 1, h[0].len() - 1);
    let zero = I::point(0.);
    let mut quad = vec![vec![[zero; 3]; 2 * m + 1]; 2 * n + 1];
    let r = I::point(major);
    let scaled = h
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, x)| {
                    let weight = I::point(binomial(n, i) * binomial(m, j));
                    x.map(|q| q * weight)
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for (i, row) in scaled.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            for (k, line) in scaled.iter().enumerate() {
                for (l, y) in line.iter().enumerate() {
                    let q = &mut quad[i + k][j + l];
                    q[0] = q[0] + x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + r.sqr() * x[4] * y[4]
                        - x[3] * y[3];
                    q[1] = q[1] + (r + r) * x[0] * y[4];
                    q[2] = q[2] + (r + r) * x[1] * y[4];
                }
            }
        }
    }
    let mut out = vec![vec![zero; 4 * m + 1]; 4 * n + 1];
    for (i, row) in quad.iter().enumerate() {
        for (j, x) in row.iter().enumerate() {
            for (k, line) in quad.iter().enumerate() {
                for (l, y) in line.iter().enumerate() {
                    let v = &mut out[i + k][j + l];
                    *v = *v + x[0] * y[0] - x[1] * y[1] - x[2] * y[2];
                }
            }
        }
    }
    for (i, row) in out.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = divide(*x, I::point(binomial(4 * n, i) * binomial(4 * m, j)))?;
            if !x.lo().is_finite() || !x.hi().is_finite() {
                return Err(bad());
            }
        }
    }
    Ok(out)
}
