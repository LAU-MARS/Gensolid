//! Two open trims can terminate at different points inside a vertex ball.
//! Restrict only an overhang whose *entire* lift belongs to that vertex.
use super::super::{Trace, bound, coordinates};
use super::{MISMATCH, Side, Support, distance, lift, lookup, nearest, reconcile, solve};
use crate::fins::restrict::trim;
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{BCurve, Curve, ParamRange};
use gensolid_math::{Interval as I, Point3, Sign};
use parasolid_core::brep::BrepId;
use std::collections::BTreeMap;

type Ball = (Point3, f64);

pub(in crate::fins) fn resolve_open(
    sides: &mut [Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    vertices: [Ball; 2],
    tol: f64,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    let budget = reconcile(sides, surfaces, tol, p)?;
    let error = match solve(sides, surfaces, false, budget, p) {
        Err(e) if e.message() == MISMATCH => e,
        result => return result,
    };
    // The source trace may have been moved by rounding at the support
    // boundary. Reserve the same cost for the vertex containment proof.
    let shift = (I::point(tol) - I::point(budget)).hi();
    overlap(sides, surfaces, vertices, budget, shift, p).map_err(|_| error)
}

fn separated(a: Point3, b: Point3, limit: I) -> bool {
    let d2 = coordinates(a)
        .into_iter()
        .zip(coordinates(b))
        .fold(I::point(0.), |acc, (u, v)| acc + (u - v).sqr());
    (d2 - limit.sqr()).sign() == Some(Sign::Positive)
}

fn overlap(
    sides: &mut [Side; 2],
    surfaces: &BTreeMap<BrepId, Support>,
    vertices: [Ball; 2],
    tol: f64,
    shift: f64,
    p: &Precision,
) -> Result<(Curve, ParamRange)> {
    let bad = || Error::unimplemented("unresolved XT fin overlap");
    if vertices
        .iter()
        .any(|(q, r)| !q.is_finite() || !r.is_finite() || r.is_sign_negative())
    {
        return Err(bad());
    }
    let [(a, ra), (b, rb)] = vertices;
    if !separated(a, b, I::point(ra) + I::point(rb)) {
        return Err(bad());
    }
    // The unmodified solve has already verified both source limits and
    // continuity. Keep those original limits for the final vertex test.
    let supports = [
        lookup(surfaces, sides[0].surface)?,
        lookup(surfaces, sides[1].surface)?,
    ];
    let mut intervals = sides.each_ref().map(|s| [s.uv.range().lo, s.uv.range().hi]);
    let mut endpoints = sides.each_ref().map(|s| s.endpoints);
    let mut changed = false;
    for (k, (q, radius)) in vertices.into_iter().enumerate() {
        let point = |j: usize, u: f64| supports[j].point(sides[j].uv.eval(u).point);
        let ends = [point(0, intervals[0][k])?, point(1, intervals[1][k])?];
        let diameter = I::point(tol) * I::point(2.);
        if !separated(ends[0], ends[1], diameter) {
            continue;
        }
        let radius = I::point(radius) - I::point(shift);
        if ends
            .into_iter()
            .chain(endpoints.map(|e| e[k]))
            .any(|x| (radius - I::point(distance(x, q))).sign() != Some(Sign::Positive))
        {
            return Err(bad());
        }
        let mut selected = None;
        for i in 0..2 {
            let [lo, hi] = intervals[i];
            let cost = |u| Ok(ends[1 - i].distance(point(i, u)?));
            let t = nearest(lo, hi, &cost)?;
            if (diameter - I::point(distance(ends[1 - i], point(i, t)?))).sign()
                != Some(Sign::Positive)
                || (I::point(t) - I::point(lo)).sign() != Some(Sign::Positive)
                || (I::point(hi) - I::point(t)).sign() != Some(Sign::Positive)
            {
                continue;
            }
            let tail = trim(&sides[i].uv, if k == 0 { [lo, t] } else { [t, hi] })?;
            if in_ball(supports[i], &tail, (q, radius.lo()), p)? {
                selected = Some((i, t, point(i, t)?));
                break;
            }
        }
        let (i, t, end) = selected.ok_or_else(bad)?;
        endpoints[i][k] = end;
        intervals[i][k] = t;
        changed = true;
    }
    if !changed {
        return Err(bad());
    }
    let candidate = |i: usize| -> Result<Side> {
        Ok(Side {
            id: sides[i].id,
            surface: sides[i].surface,
            uv: trim(&sides[i].uv, intervals[i])?,
            endpoints: endpoints[i],
        })
    };
    let mut candidates = [candidate(0)?, candidate(1)?];
    let carrier = solve(&mut candidates, surfaces, false, tol, p)?;
    for (side, c) in sides.iter_mut().zip(candidates) {
        side.uv = c.uv;
    }
    Ok(carrier)
}

fn in_ball(s: &Support, uv: &BCurve, (q, r): Ball, p: &Precision) -> Result<bool> {
    let c = lift(s, uv, p)?;
    let trace = if matches!(c.curve, Curve::SurfaceTrace(_)) {
        Trace::Parametric(s, uv, bound::bounds(s, uv)?)
    } else {
        Trace::Spatial(&c)
    };
    let budget = I::point(r) - I::point(bound::seam_cost(s, uv, p)?);
    let mut stack = vec![(0., 1.)];
    let mut splits = 128;
    while let Some((lo, hi)) = stack.pop() {
        let envelope = trace.enclose(lo, hi)?;
        let worst = distance(envelope.ends[0], q).max(distance(envelope.ends[1], q));
        // The ball is convex, so the full chord lies at most 'worst'
        // from its centre. Account for the departure of the actual lift.
        let remaining = budget - I::point(worst);
        if (remaining - I::point(envelope.error)).sign() == Some(Sign::Positive) {
            continue;
        }
        let mid = lo.midpoint(hi);
        if remaining.sign() != Some(Sign::Positive) || splits == 0 || mid <= lo || mid >= hi {
            return Ok(false);
        }
        splits -= 1;
        stack.extend([(lo, mid), (mid, hi)]);
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
