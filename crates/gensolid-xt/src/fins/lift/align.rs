//! Preserve the entire trace by composing a clamped UV spline with a
//! continuous strictly increasing piecewise-affine parameter map.
use super::{Choice, Side, Support, carrier, distance, lift, lookup, select};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve, ParamRange};
use gensolid_math::{Interval, Sign};
use parasolid_core::brep::BrepId;
use std::collections::BTreeMap;

pub(super) const MISMATCH: &str = "XT fin parameter correspondence exceeds edge tolerance";
pub(super) const UNRESOLVED: &str = "cannot bound XT fin parameter correspondence";

mod overlap;
pub(in crate::fins) use overlap::resolve_open;
mod spans;

use spans::Pass;

pub(in crate::fins) fn resolve(
    sides: &mut [Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    ring: bool,
    tol: f64,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    let tol = reconcile(sides, surfaces, tol, p)?;
    solve(sides, surfaces, ring, tol, p)
}

fn reconcile(
    sides: &mut [Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    tol: f64,
    p: &Precision,
) -> Result<f64> {
    let mut tol = tol;
    for side in &mut *sides {
        let cost = super::reconcile_domain(lookup(surfaces, side.surface)?, &mut side.uv, p)?;
        if cost > 0. {
            tol = (Interval::point(tol) - Interval::point(cost)).lo();
            if tol <= 0. {
                return Err(Error::unimplemented("no remaining XT edge tolerance"));
            }
        }
    }
    Ok(tol)
}

fn solve(
    sides: &mut [Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    ring: bool,
    tol: f64,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    let err = match carrier(sides, surfaces, ring, tol, p) {
        Err(e) if matches!(e.message(), MISMATCH | UNRESOLVED) => e,
        other => return other,
    };
    // A candidate map can miss a narrow extremum between probes. Only
    // retry directions for which a monotone map existed and the final
    // enclosure rejected it. Keep the original trim until certification.
    let mut retry = [false; 2];
    for (choice, pass) in [
        (Choice::Single, Pass::First),
        (Choice::Center, Pass::First),
        (Choice::Center, Pass::Uniform),
        (Choice::Center, Pass::Knots),
    ] {
        if choice == Choice::Center
            && pass == Pass::First
            && let Ok(pair) = select(sides, surfaces, ring, tol, p, choice)
        {
            return Ok(pair);
        }
        for (index, retry_direction) in retry.iter_mut().enumerate() {
            if pass != Pass::First && !*retry_direction {
                continue;
            }
            let other = 1 - index;
            let s = lookup(surfaces, sides[other].surface)?;
            let c = lift(lookup(surfaces, sides[index].surface)?, &sides[index].uv, p)?;
            let Ok(uv) = align(&c, s, &sides[other].uv, tol, choice, pass) else {
                *retry_direction = false;
                continue;
            };
            // The search only proposes a change of parameter. Redo the complete
            // endpoint, continuity and whole-span discrepancy tests before use.
            let uv = if sides[other].uv.range().periodic {
                uv.into_periodic(p)?
            } else {
                uv
            };
            let original = std::mem::replace(&mut sides[other].uv, uv);
            match select(sides, surfaces, ring, tol, p, choice) {
                Ok(pair) => return Ok(pair),
                Err(e) => {
                    *retry_direction = choice == Choice::Center
                        && (e.message() == MISMATCH
                            || (pass == Pass::First && e.message() == UNRESOLVED));
                }
            }
            sides[other].uv = original;
        }
    }
    Err(err)
}

// Minimize inside a candidate bracket. Even an exact minimizer here is
// only a proposed parameter, never the acceptance test for a span.
fn minimize(mut left: f64, mut right: f64, cost: &impl Fn(f64) -> Result<f64>) -> Result<f64> {
    for _ in 0..56 {
        let u = left + (right - left) / 3.;
        let v = right - (right - left) / 3.;
        if cost(u)?.total_cmp(&cost(v)?).is_lt() {
            right = v;
        } else {
            left = u;
        }
    }
    Ok(left.midpoint(right))
}

// A sample on a neighbouring turn can be closer than any sample on
// the correct turn. Refine each local minimum, preserving the bracket
// fixed by already matched correspondences.
fn nearest(l: f64, h: f64, cost: &impl Fn(f64) -> Result<f64>) -> Result<f64> {
    const N: usize = 64;
    let mut costs = [0.; N + 1];
    let at = |i: usize| {
        if i == N {
            h
        } else {
            l + (h - l) * (i as f64 / N as f64)
        }
    };
    for (i, d) in costs.iter_mut().enumerate() {
        *d = cost(at(i))?;
    }
    let mut best = (costs[N / 2], at(N / 2));
    for i in 0..=N {
        let a = i.saturating_sub(1);
        let b = (i + 1).min(N);
        if costs[i] > costs[a] || costs[i] > costs[b] {
            continue;
        }
        let t = minimize(at(a), at(b), cost)?;
        let d = cost(t)?;
        if d.total_cmp(&best.0).is_lt() {
            best = (d, t);
        }
    }
    Ok(best.1)
}

fn align(
    c: &super::Carrier,
    s: &Support,
    uv: &BCurve,
    tol: f64,
    choice: Choice,
    pass: Pass,
) -> Result<BCurve> {
    let refine = pass != Pass::First;
    let bad = || Error::unimplemented("no monotone XT fin correspondence");
    if uv.points().len() > 2048 || uv.degree() > 8 {
        return Err(bad());
    }
    let r = uv.range();
    let point = |t| {
        c.curve
            .eval(c.range.lo + (c.range.hi - c.range.lo) * t)
            .point
    };
    let sample = |u| s.point(uv.eval(u).point);
    let mut stack = vec![(0., 1., r.lo, r.hi)];
    let mut map = vec![(r.lo, 0.)];
    let mut probes = 8192usize;
    let subdivisions = if pass == Pass::Knots {
        512
    } else if choice == Choice::Center {
        4096usize
    } else {
        384
    };
    let mut budget = subdivisions;
    while let Some((a, b, l, h)) = stack.pop() {
        let mut err = 0f64;
        for f in [
            1. / 32.,
            0.1,
            0.2,
            1. / 3.,
            0.5,
            2. / 3.,
            0.8,
            0.9,
            31. / 32.,
        ] {
            err = err.max(distance(point(a + (b - a) * f), sample(l + (h - l) * f)?));
        }
        // A failed whole-interval test can have coincident quarter
        // samples (often original spline knots). Force the first split
        // and use off-knot probes to guide subsequent subdivisions.
        let limit = match choice {
            Choice::Single => tol * (15. / 16.),
            Choice::Center => {
                // Keep room for narrow extrema between probes. Where the
                // irreducible transverse offset consumes most of the tube,
                // use a fraction of the remaining slack at the limits.
                let ends = distance(point(a), sample(l)?).max(distance(point(b), sample(h)?));
                let used = choice.offset(ends, 0.);
                if used > tol {
                    return Err(bad());
                }
                if refine {
                    (tol * 0.35).max(used + (tol - used) / 8.)
                } else {
                    (tol * 0.75).max(used.midpoint(tol))
                }
            }
        };
        // On retry force four levels before letting local probes stop
        // subdivision. The final pass has its own work budget.
        let ready = if refine {
            b - a <= 1. / 16.
        } else {
            budget < subdivisions
        };
        if pass == Pass::Knots && ready && choice.offset(err, 0.) <= limit {
            let width = c.range.hi - c.range.lo;
            for (knots, start, end) in [
                (uv.knots(), l, h),
                (
                    c.curve.parameter_knots().unwrap_or_default(),
                    c.range.lo + width * a,
                    c.range.lo + width * b,
                ),
            ] {
                spans::probe(knots, start, end, &mut probes, |f| {
                    err = err.max(distance(point(a + (b - a) * f), sample(l + (h - l) * f)?));
                    Ok(())
                })?;
            }
        }
        if ready && choice.offset(err, 0.) <= limit {
            map.push((h, b));
            continue;
        }
        if budget == 0 {
            return Err(bad());
        }
        budget -= 1;
        let m = a.midpoint(b);
        let target = point(m);
        let cost = |u| Ok(target.distance(sample(u)?));
        let mut u = minimize(l, h, &cost)?;
        if choice == Choice::Center && choice.offset(cost(u)?, 0.) > tol {
            u = nearest(l, h, &cost)?;
        }
        // Prefer an existing break when its lift is just as close. This
        // avoids creating a spurious sub-ulp span after reparameterization.
        if choice == Choice::Center {
            let k = uv.knots().partition_point(|&x| x < u);
            for &site in uv.knots().iter().skip(k.saturating_sub(1)).take(2) {
                if site > l
                    && site < h
                    && target.distance(sample(site)?) <= target.distance(sample(u)?)
                {
                    u = site;
                }
            }
        }
        if choice.offset(distance(sample(u)?, target), 0.) > tol
            || ![(l, u), (u, h), (a, m), (m, b)].into_iter().all(|(x, y)| {
                (Interval::point(y) - Interval::point(x)).sign() == Some(Sign::Positive)
            })
        {
            return Err(bad());
        }
        stack.extend([(m, b, u, h), (a, m, l, u)]);
    }
    if map.len() < 3 {
        return Err(bad());
    }
    remap(uv, &map)
}

// At multiplicity degree the spline joins at a single shared pole. Affine
// knot scaling on each side is independent and leaves all poles and weights
// unchanged after exact knot insertion.
fn remap(uv: &BCurve, map: &[(f64, f64)]) -> Result<BCurve> {
    let positive = |a, b| (Interval::point(b) - Interval::point(a)).sign() == Some(Sign::Positive);
    for pair in map.windows(2) {
        if !positive(pair[0].0, pair[1].0) || !positive(pair[0].1, pair[1].1) {
            return Err(Error::unimplemented("non-monotone XT parameter map"));
        }
    }
    // Insert from left to right. Only the active degree-sized window
    // changes at each step. Repeatedly converting the entire UV polygon
    // to and from homogeneous coordinates also moves untouched poles.
    let d = uv.degree();
    let mut source = uv.knots().to_vec();
    let mut poles = uv.points().to_vec();
    let mut weights = uv.weights().map(<[f64]>::to_vec);
    for &(k, _) in map.iter().skip(1).take(map.len().saturating_sub(2)) {
        let first = source.partition_point(|&x| x < k);
        let count = source.partition_point(|&x| x <= k) - first;
        if first <= d || first + count > poles.len() {
            return Err(Error::invalid_argument(
                "XT map break outside spline domain",
            ));
        }
        for s in count..d {
            let span = first + s - 1;
            poles.insert(first, poles[first - 1]);
            if let Some(w) = &mut weights {
                w.insert(first, w[first - 1]);
            }
            for i in (span - d + 1..first).rev() {
                let a = (k - source[i]) / (source[i + d] - source[i]);
                let fraction = if let Some(w) = &mut weights {
                    let right = w[i] * a;
                    w[i] = w[i - 1] * (1. - a) + right;
                    right / w[i]
                } else {
                    a
                };
                poles[i] = poles[i - 1] + (poles[i] - poles[i - 1]) * fraction;
            }
            source.insert(span + 1, k);
        }
    }
    let mut knots = Vec::with_capacity(source.len());
    for &t in &source {
        let i = map.partition_point(|&(u, _)| u < t);
        let &(b, y) = map
            .get(i)
            .ok_or_else(|| Error::internal("missing XT parameter interval"))?;
        let value = if t.to_bits() == b.to_bits() || i == 0 {
            y
        } else {
            let (a, x) = map[i - 1];
            let v = x + (y - x) * ((t - a) / (b - a));
            if !positive(x, v) || !positive(v, y) {
                return Err(Error::unimplemented("collapsed XT parameter interval"));
            }
            v
        };
        knots.push(value);
    }
    if source
        .windows(2)
        .zip(knots.windows(2))
        .any(|(u, v)| u[0] < u[1] && !positive(v[0], v[1]))
    {
        return Err(Error::unimplemented("merged XT spline intervals"));
    }
    BCurve::new(d, knots, poles, weights)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gensolid_math::Point3;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn rational_remap_preserves_every_original_span(
            weights in prop::array::uniform5(0.25_f64..4.),
            join in 0.1_f64..0.45, phase in 0.55_f64..0.9
        ) {
            let Ok(uv)=BCurve::new(2,vec![0.,0.,0.,0.5,0.5,1.,1.,1.],
                vec![Point3::ORIGIN,Point3::new(0.2,0.5,0.),Point3::new(0.6,0.25,0.),
                    Point3::new(0.9,0.4,0.),Point3::new(1.,0.,0.)],Some(weights.to_vec())) else {
                return Err(TestCaseError::fail("invalid test curve"));
            };
            let map=[(0.,0.),(join,0.125),(0.5,0.25),(phase,0.8),(1.,1.)];
            let new=remap(&uv,&map).map_err(|e|TestCaseError::fail(e.to_string()))?;
            for w in map.windows(2) {
                for j in 0..=16 {
                    let t=f64::from(j)/16.;
                    let a=uv.eval(w[0].0+(w[1].0-w[0].0)*t);
                    let b=new.eval(w[0].1+(w[1].1-w[0].1)*t);
                    prop_assert!(a.point.distance(b.point)<Precision::DEFAULT.solver());
                }
            }
        }
    }
}
