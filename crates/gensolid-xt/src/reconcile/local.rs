//! Local corrections on an independent, finite XT carrier. Use the same
//! parameter on the source and replacement. Every nonempty replacement
//! span is a cubic Bezier with an independently checked control net.
use super::*;
use gensolid_geom::nurbs_bounds::bound_curve;

type Vector = [I; 3];

fn coords(x: Vec3) -> Vector {
    [x.x, x.y, x.z].map(I::point)
}

fn minus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|k| a[k] - b[k])
}

fn squared(v: Vector) -> I {
    v.into_iter().fold(I::point(0.), |s, z| s + z.sqr())
}

fn length(v: Vector) -> f64 {
    squared(v).hi().sqrt().next_up()
}

// Position and one-sided derivative. Passing a nonempty interval to
// de Boor selects the correct side of a multiple knot even at a crease.
fn jet(c: &Curve, t: f64, other: f64) -> Result<(Vector, Vector)> {
    match c {
        Curve::Circle(a) => {
            let f = a.frame();
            let (s, co) = pivot::trig(t)?;
            let x = coords(f.x());
            let y = coords(f.y());
            let o = coords(f.origin().to_vec());
            let r = I::point(a.radius());
            Ok((
                std::array::from_fn(|k| o[k] + r * (x[k] * co + y[k] * s)),
                std::array::from_fn(|k| r * (y[k] * co - x[k] * s)),
            ))
        }
        Curve::BCurve(b) => {
            let range = if strictly_less(t, other) {
                ParamRange::bounded(t, t.next_up())
            } else {
                ParamRange::bounded(t.next_down(), t)
            };
            let bounds = bound_curve(b, range)?;
            Ok((bounds.point, bounds.du))
        }
        _ => Err(unresolved()),
    }
}

// On a polynomial span of degree <= 3 the Hermite interpolant is exact.
// For a circle, project the error on an arbitrary unit vector and use
// the scalar Hermite remainder max |f''''| * h^4 / 384. This bounds its
// Euclidean norm too. The sum of axis lengths bounds the fourth derivative
// including roundoff in the stored frame.
fn remainder(c: &Curve, width: I) -> I {
    if let Curve::Circle(a) = c {
        let f = a.frame();
        let axes = I::point(length(coords(f.x()))) + I::point(length(coords(f.y())));
        axes * I::point(a.radius()) * width.sqr().sqr() * I::point((1.0_f64 / 384.).next_up())
    } else {
        I::point(0.)
    }
}

fn certify_span(c: &Curve, a: f64, b: f64, poles: &[Point3; 4], radius: f64) -> Result<()> {
    let (p, u) = jet(c, a, b)?;
    let (q, v) = jet(c, b, a)?;
    let h = I::point(b) - I::point(a);
    let third = 1.0_f64 / 3.;
    let d = h * I::new(third.next_down(), third.next_up()).ok_or_else(unresolved)?;
    let original = [
        p,
        std::array::from_fn(|k| p[k] + d * u[k]),
        std::array::from_fn(|k| q[k] - d * v[k]),
        q,
    ];
    let actual = poles.map(|w| coords(w.to_vec()));
    let bound = remainder(c, h);
    for (x, y) in original.into_iter().zip(actual) {
        // Bezier basis functions are nonnegative and sum to one.
        if !strictly_less((I::point(length(minus(x, y))) + bound).hi(), radius) {
            return Err(unresolved());
        }
    }
    // The derivative of a polynomial Bezier lies in the cone spanned
    // by its control differences. For a circle traversed over less than
    // half a turn, the endpoint derivatives span that cone instead.
    let positive = |x: Vector, y: Vector| {
        x.into_iter()
            .zip(y)
            .fold(I::point(0.), |s, (i, j)| s + i * j)
            .sign()
            == Some(Sign::Positive)
    };
    for w in actual.windows(2) {
        let t = minus(w[1], w[0]);
        let aligned = if matches!(c, Curve::Circle(_)) {
            positive(t, u) && positive(t, v)
        } else {
            original.windows(2).all(|w| positive(t, minus(w[1], w[0])))
        };
        if !aligned {
            return Err(unresolved());
        }
    }
    Ok(())
}

fn sites(c: &Curve, r: ParamRange, radius: f64) -> Result<Vec<f64>> {
    let mut cuts = vec![r.lo];
    match c {
        Curve::Circle(_)
            if strictly_less(
                (I::point(r.hi) - I::point(r.lo)).hi(),
                std::f64::consts::FRAC_PI_2.next_down(),
            ) => {}
        Curve::BCurve(b) if b.degree() <= 3 && !b.range().periodic && b.weights().is_none() => {
            // A full interior break does not admit a shared endpoint.
            if b.knots().windows(b.degree() + 1).any(|w| {
                strictly_less(b.range().lo, w[0])
                    && strictly_less(w[0], b.range().hi)
                    && (w[0] + 0.).to_bits() == (w[b.degree()] + 0.).to_bits()
            }) {
                return Err(unresolved());
            }
            for &t in b.knots() {
                if strictly_less(r.lo, t)
                    && strictly_less(t, r.hi)
                    && cuts.last().is_some_and(|&a| strictly_less(a, t))
                {
                    cuts.push(t);
                }
            }
        }
        _ => return Err(unresolved()),
    }
    cuts.push(r.hi);
    let mut result = vec![r.lo];
    for pair in cuts.windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        let mut count = if cuts.len() == 2 { 16 } else { 8 };
        while count < 128
            && !strictly_less(
                remainder(c, I::point((hi - lo) / f64::from(count))).hi(),
                radius / 64.,
            )
        {
            count *= 2;
        }
        if result.len() + count as usize > 257 {
            return Err(unresolved());
        }
        for i in 1..count {
            result.push(lo + (hi - lo) * (f64::from(i) / f64::from(count)));
        }
        result.push(hi);
    }
    if result.windows(2).any(|w| !strictly_less(w[0], w[1])) {
        return Err(unresolved());
    }
    Ok(result)
}

fn correction(model: &Model, sides: &[SurfaceId], q: Point3, radius: f64) -> Result<Vec3> {
    let mut slabs = Slabs::default();
    slabs.add(q, sides, model)?;
    let half = slabs.0.iter().map(|s| s.1).fold(0., f64::max) * 0.5;
    if !strictly_less(half, radius) {
        return Err(unresolved());
    }
    // First try to divide each discrepancy evenly between the two
    // original tubes, leaving margin for variation between sites.
    slabs
        .translation(half.midpoint(radius).midpoint(half))
        .or_else(|_| slabs.translation(radius))
}

fn build(
    model: &Model,
    sides: &[SurfaceId],
    c: &Curve,
    r: ParamRange,
    radius: f64,
) -> Result<BCurve> {
    let params = sites(c, r, radius)?;
    let shifts = params
        .iter()
        .map(|&t| correction(model, sides, c.eval(t).point, radius))
        .collect::<Result<Vec<_>>>()?;
    let slope = |i: usize| {
        let a = i.saturating_sub(1);
        let b = (i + 1).min(params.len() - 1);
        (shifts[b] - shifts[a]) / (params[b] - params[a])
    };
    let evaluate = |i: usize| c.eval(params[i]).point + shifts[i];
    let mut points = vec![evaluate(0)];
    let mut knots = vec![r.lo; 4];
    for (i, w) in params.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let d = (b - a) / 3.;
        let x = evaluate(i);
        let y = evaluate(i + 1);
        // Propose using each span's interior tangent. The proof below
        // uses enclosures of the true one-sided endpoint derivatives.
        let net = [
            x,
            x + (c.eval(a).d1 + slope(i)) * d,
            y - (c.eval(b.next_down()).d1 + slope(i + 1)) * d,
            y,
        ];
        certify_span(c, a, b, &net, radius)?;
        points.extend_from_slice(&net[1..]);
        knots.extend([b; 3]);
    }
    knots.push(r.hi);
    BCurve::new(3, knots, points, None)
}

pub(super) fn propose(model: &Model, id: EdgeId) -> Result<(Curve, ParamRange)> {
    let e = model.edge(id)?;
    let cid = e.curve.ok_or_else(unresolved)?;
    let c = model.geom().curve(cid)?;
    // Keep the same-type conic if it already admits a rigid motion.
    if !matches!(c, Curve::BCurve(_)) {
        let rigid = super::propose(model, id, false);
        if rigid.is_ok() || !matches!(c, Curve::Circle(_)) {
            return rigid;
        }
    }
    for &f in &e.fins {
        if model.fin_geometry(f)?.is_some() {
            return Err(unresolved());
        }
    }
    if e.start.is_none() || e.end.is_none() || e.start == e.end {
        return Err(unresolved());
    }
    let r = span(model, id, cid)?;
    let sides = supports(model, id)?;
    if sides.len() != 2 {
        return Err(unresolved());
    }
    let radius = effective_tolerance(e.tolerance, model.precision());
    match build(model, &sides, c, r, radius) {
        Ok(spline) => Ok((Curve::BCurve(spline), r)),
        Err(_) if matches!(c, Curve::BCurve(_)) => {
            super::propose(model, id, false).or_else(|_| super::propose(model, id, true))
        }
        Err(e) => Err(e),
    }
}

// Both ends must still match their original vertices unambiguously,
// even if projection placed a trim just inside the new spline domain.
pub(super) fn check_limits(
    model: &Model,
    id: EdgeId,
    r: ParamRange,
    after: ParamRange,
) -> Result<()> {
    let edge = model.edge(id)?;
    let c = model.geom().curve(edge.curve.ok_or_else(unresolved)?)?;
    let p = model.precision();
    let ends = [c.eval(r.lo).point, c.eval(r.hi).point];
    for (i, (v, t)) in [(edge.start, after.lo), (edge.end, after.hi)]
        .into_iter()
        .enumerate()
    {
        let vertex = model.vertex(v.ok_or_else(unresolved)?)?;
        let limit = I::point(effective_tolerance(vertex.tolerance, p))
            + I::point(effective_tolerance(edge.tolerance, p));
        let other = squared(minus(
            coords(vertex.point.to_vec()),
            coords(ends[1 - i].to_vec()),
        ));
        if !strictly_less(norm(vertex.point, ends[i]), limit.lo())
            || !strictly_less(norm(vertex.point, c.eval(t).point), limit.lo())
            || !strictly_less(limit.sqr().hi(), other.lo())
        {
            return Err(unresolved());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
