//! Adjust a spline's poles only, keeping its degree, knots, weights and
//! parameterization. The linearized slab solver only proposes candidates.
use super::*;

// Nonzero rational B-spline coefficients at t. The degree-p active
// controls are span-p through span. Repeated zero-width intervals have
// no contribution.
fn basis(c: &BCurve, t: f64) -> Result<(usize, Vec<f64>)> {
    let p = c.degree();
    let k = c.knots();
    let span = k
        .partition_point(|&x| x <= t)
        .saturating_sub(1)
        .clamp(p, c.points().len() - 1);
    let mut n = vec![0.; p + 1];
    n[0] = 1.;
    for j in 1..=p {
        let mut last = 0.;
        for (i, value) in n.iter_mut().take(j).enumerate() {
            let (a, b) = (k[span + i + 1 - j], k[span + i + 1]);
            let basis = if b > a { *value / (b - a) } else { 0. };
            *value = last + (b - t) * basis;
            last = (t - a) * basis;
        }
        n[j] = last;
    }
    let start = span - p;
    if let Some(w) = c.weights() {
        for (i, z) in n.iter_mut().enumerate() {
            *z *= w[i + start];
        }
    }
    let sum = n.iter().sum::<f64>();
    if !(sum > 0. && sum.is_finite()) {
        return Err(unresolved());
    }
    for b in &mut n {
        *b /= sum;
    }
    Ok((start, n))
}

struct Target {
    start: usize,
    basis: Vec<f64>,
    slabs: Slabs,
}
// A pole displacement contributes its rational basis weight times
// the displacement at each sample. Project the active displacements
// onto the sample slab, then each pole onto its own ball.
fn solve(targets: &[Target], count: usize, radius: f64) -> Result<Vec<Vec3>> {
    let peak = targets
        .iter()
        .flat_map(|t| t.slabs.0.iter().map(|x| x.1))
        .fold(0., f64::max);
    if !strictly_less(peak * 0.5, radius) {
        return Err(unresolved());
    }
    let mut desired = (peak * 0.5).midpoint(radius);
    let mut shifts = vec![Vec3::ZERO; count];
    for _ in 0..6 {
        for _ in 0..32 {
            let mut done = true;
            for t in targets {
                let active = &mut shifts[t.start..t.start + t.basis.len()];
                let denom = t.basis.iter().map(|b| b * b).sum::<f64>();
                for &(normal, d) in &t.slabs.0 {
                    let offset = d - active
                        .iter()
                        .zip(&t.basis)
                        .map(|(x, b)| normal.dot(*x) * b)
                        .sum::<f64>();
                    if offset.abs() <= desired {
                        continue;
                    }
                    done = false;
                    let delta = normal * ((offset - offset.clamp(-desired, desired)) / denom);
                    for (x, b) in active.iter_mut().zip(&t.basis) {
                        *x += delta * (*b);
                        let n = x.length();
                        if n > desired {
                            *x = *x * (desired / n);
                        }
                    }
                }
            }
            if done {
                return Ok(shifts);
            }
        }
        let acceptable = desired.midpoint(radius);
        if targets.iter().all(|t| {
            let active = &shifts[t.start..t.start + t.basis.len()];
            t.slabs.0.iter().all(|&(normal, d)| {
                let offset = d - active
                    .iter()
                    .zip(&t.basis)
                    .map(|(x, b)| normal.dot(*x) * b)
                    .sum::<f64>();
                offset.abs() < acceptable
            })
        }) {
            return Ok(shifts);
        }
        desired = acceptable;
    }

    Err(unresolved())
}

// On each nonempty knot span, the quotient rule writes the tangent
// as a positive combination of w[i+1](P[i+1]-C) - w[i](P[i]-C).
// C is in the convex hull of the active poles. Bound all those
// directions, ignoring their positive scale factors.
fn tangent(c: &BCurve, span: usize) -> [I; 3] {
    let p = c.degree();
    let poles = &c.points()[span - p..=span];
    let weight = |i| I::point(c.weights().map_or(1., |w| w[span - p + i]));
    let axis = |q: Point3| [I::point(q.x), I::point(q.y), I::point(q.z)];
    let mut hull = None::<[I; 3]>;
    for i in 0..p {
        let (a, b) = (axis(poles[i]), axis(poles[i + 1]));
        for &q in poles {
            let x = axis(q);
            let v: [I; 3] =
                std::array::from_fn(|k| weight(i + 1) * (b[k] - x[k]) - weight(i) * (a[k] - x[k]));
            hull = Some(match hull {
                Some(h) => std::array::from_fn(|k| h[k].hull(v[k])),
                None => v,
            });
        }
    }
    hull.unwrap_or([I::ENTIRE; 3])
}

pub(super) fn orientation(a: &BCurve, b: &BCurve) -> Result<()> {
    for (span, k) in a
        .knots()
        .windows(2)
        .enumerate()
        .take(a.points().len())
        .skip(a.degree())
    {
        if (k[0] + 0.).to_bits() == (k[1] + 0.).to_bits() {
            continue;
        }
        let (u, v) = (tangent(a, span), tangent(b, span));
        let dot = u
            .into_iter()
            .zip(v)
            .fold(I::point(0.), |s, (x, y)| s + x * y);
        if dot.sign() != Some(Sign::Positive) {
            return Err(unresolved());
        }
    }
    Ok(())
}

pub(super) fn poles(
    c: &BCurve,
    model: &Model,
    sides: &[SurfaceId],
    r: ParamRange,
    radius: f64,
) -> Result<Curve> {
    // Bound the active basis storage for this optional proposal.
    if c.range().periodic || c.points().len().saturating_mul(c.degree() + 1) > 32768 {
        return Err(unresolved());
    }
    let mut targets = vec![];
    for k in c.knots().windows(2) {
        let (l, h) = (k[0].max(r.lo), k[1].min(r.hi));
        if l >= h {
            continue;
        }
        for j in 0..=32 {
            let t = if j == 32 {
                h
            } else {
                l + (h - l) * f64::from(j) / 32.
            };
            let (start, basis) = basis(c, t)?;
            let mut slabs = Slabs::default();
            slabs.add(c.eval(t).point, sides, model)?;
            targets.push(Target {
                start,
                basis,
                slabs,
            });
        }
    }

    let shifts = solve(&targets, c.points().len(), radius)?;
    let points = c
        .points()
        .iter()
        .zip(shifts)
        .map(|(&x, d)| x + d)
        .collect::<Vec<_>>();
    let new = within_tube(c, points, radius)?;
    orientation(c, &new)?;
    Ok(Curve::BCurve(new))
}

pub(super) fn within_tube(c: &BCurve, points: Vec<Point3>, radius: f64) -> Result<BCurve> {
    if points
        .iter()
        .zip(c.points())
        .any(|(&v, &q)| !strictly_less(norm(v, q), radius))
    {
        return Err(unresolved());
    }
    BCurve::new(
        c.degree(),
        c.knots().to_vec(),
        points,
        c.weights().map(<[f64]>::to_vec),
    )
}
