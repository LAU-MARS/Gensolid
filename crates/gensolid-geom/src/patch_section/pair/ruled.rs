//! Tight interval jets on a degree-(1,2) rational knot rectangle.
//! Form H = H0(v) + u (H1(v)-H0(v)) in a common local frame. Taking
//! control differences *before* interval evaluation avoids losing the
//! small transverse derivative in nearly parallel ruled strips.
use crate::{
    BSurface, ParamRange,
    nurbs_bounds::{NurbsBounds, divide},
};
use gensolid_core::Result;
use gensolid_math::Interval as I;

pub(super) fn bound(
    s: &BSurface,
    i: usize,
    j: usize,
    ur: ParamRange,
    vr: ParamRange,
) -> Result<NurbsBounds> {
    let (ku, kv) = s.knots();
    let n = s.counts().1;
    let pt = I::point;
    let u0 = pt(ku[i]);
    let v0 = pt(kv[j]);
    let du = pt(ku[i + 1]) - u0;
    let dv = pt(kv[j + 1]) - v0;
    let u = divide(pt(ur.lo).hull(pt(ur.hi)) - u0, du)?;
    let v = divide(pt(vr.lo).hull(pt(vr.hi)) - v0, dv)?;
    let origin = s.points()[(i - 1) * n + j - 1];
    let coord = [origin.x, origin.y, origin.z].map(pt);
    let pole = |index: usize| {
        let q = s.points()[index];
        let w = pt(s.weights().map_or(1., |w| w[index]));
        [
            (pt(q.x) - coord[0]) * w,
            (pt(q.y) - coord[1]) * w,
            (pt(q.z) - coord[2]) * w,
            w,
        ]
    };
    let row = |index: usize| [pole(index - 2), pole(index - 1), pole(index)];
    let [a, b, c] = row((i - 1) * n + j);
    let [d, e, f] = row(i * n + j);
    let left = divide(dv, pt(kv[j + 1]) - pt(kv[j - 1]))?;
    let right = divide(dv, pt(kv[j + 2]) - v0)?;
    let mut h = [pt(0.); 4];
    let mut hu = h;
    let mut hv = h;
    // Quadratic polar form on this cell: Bezier controls
    // (b + left*(a-b), b, b + right*(c-b)).
    let eval = |a: I, b: I, c: I| {
        let x = left * (a - b);
        let y = right * (c - b);
        let z = (x + y) * v;
        (b + x + v * (z - x - x), (z - x) * pt(2.))
    };
    for k in 0..4 {
        let (base, db) = eval(a[k], b[k], c[k]);
        let (slope, ds) = eval(d[k] - a[k], e[k] - b[k], f[k] - c[k]);
        h[k] = base + u * slope;
        hu[k] = slope;
        hv[k] = db + u * ds;
    }
    let mut out = NurbsBounds {
        point: coord,
        du: coord,
        dv: coord,
    };
    let wu = h[3] * du;
    let wv = h[3] * dv;
    for k in 0..3 {
        let q = divide(h[k], h[3])?;
        out.point[k] = coord[k] + q;
        out.du[k] = divide(hu[k] - q * hu[3], wu)?;
        out.dv[k] = divide(hv[k] - q * hv[3], wv)?;
    }
    Ok(out)
}
