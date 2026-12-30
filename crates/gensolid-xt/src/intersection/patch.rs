//! XT witnesses select and orient a regular graph on the spline support.
//! The geometric branch itself is evaluated from the two support equations.
use super::{dot, unsupported};
use gensolid_core::{Precision, Result};
use gensolid_geom::{BSurface, Curve, GeomStore, PatchSection, Surface};
use gensolid_math::{Point3, Sign};

/// An outward normal-cone projection identifies a clamped boundary
/// strip. Continue only its original homogeneous polynomial, then
/// independently reproject *every* witness and certify the whole branch.
pub(super) fn continue_chart(
    patch: &BSurface,
    chart: &[Point3],
    ends: [Point3; 2],
    p: &Precision,
) -> Result<BSurface> {
    if !(2..=4096).contains(&chart.len()) {
        return Err(unsupported());
    }
    let mut store = GeomStore::new();
    let pid = store.add_surface(Surface::BSurface(patch.clone()))?;
    let (u, v) = patch.ranges();
    let (ku, kv) = patch.knots();
    let (du, dv) = patch.degrees();
    let (nu, nv) = patch.counts();
    let mut distances = [[0_f64; 2]; 2];
    let mut anchored = false;
    for &q in chart.iter().chain(&ends) {
        let a = store.project_to_surface(pid, q, p)?;
        if a.distance <= p.linear() {
            anchored = true;
            continue;
        }
        let s = patch.eval(a.u, a.v);
        for (i, (t, r, d)) in [(a.u, u, s.du), (a.v, v, s.dv)].into_iter().enumerate() {
            if r.periodic {
                continue;
            }
            let delta = q - s.point;
            let side = match dot(delta, d).sign() {
                Some(Sign::Negative) if t.total_cmp(&r.lo).is_eq() => 0,
                Some(Sign::Positive) if t.total_cmp(&r.hi).is_eq() => 1,
                _ => continue,
            };
            let normal = s.du.cross(s.dv);
            let dual = if i == 0 {
                s.dv.cross(normal)
            } else {
                normal.cross(s.du)
            };
            let travel = delta.dot(dual) / normal.length_squared();
            if !travel.is_finite() {
                return Err(unsupported());
            }
            distances[i][side] = distances[i][side].max(travel.abs());
        }
    }
    let mut out = patch.clone();
    let mut changed = false;
    for (axis, (r, k, d, n)) in [(u, ku, du, nu), (v, kv, dv, nv)].into_iter().enumerate() {
        for (side, (end, neighbor, sign)) in [(r.lo, k[d + 1], -1.), (r.hi, k[n - 1], 1.)]
            .into_iter()
            .enumerate()
        {
            let shift = distances[axis][side];
            if gensolid_math::Interval::point(shift).sign() == Some(Sign::Positive) {
                let x = end + sign * (2. * shift).min((end - neighbor).abs() * 0.75);
                out = out.continued(axis == 0, x, p)?;
                changed = true;
            }
        }
    }
    if !changed || !anchored {
        return Err(unsupported());
    }
    Ok(out)
}

/// Several cuts can refer to the same sheet. Never compound repeated
/// continuations beyond the source's first or last knot interval.
pub(super) fn local_extension(source: &BSurface, next: &BSurface) -> bool {
    let (u, v) = source.ranges();
    let (a, b) = next.ranges();
    let (ku, kv) = source.knots();
    let (du, dv) = source.degrees();
    let (nu, nv) = source.counts();
    let i = gensolid_math::Interval::point;
    [(u, a, ku, du, nu), (v, b, kv, dv, nv)]
        .into_iter()
        .all(|(r, n, k, d, count)| {
            [(r.lo, n.lo, k[d + 1]), (r.hi, n.hi, k[count - 1])]
                .into_iter()
                .all(|(old, new, neighbor)| {
                    old.total_cmp(&new).is_eq()
                        || ((i(neighbor) - i(old)).sqr() - (i(new) - i(old)).sqr()).sign()
                            == Some(Sign::Positive)
                })
        })
}

/// Tensor product of the two rational circular arcs, restricted to
/// nonnegative meridian radius. The witness only locates the seams.
pub(super) fn toroidal(surface: &Surface, seed: Point3, p: &Precision) -> Result<BSurface> {
    BSurface::toroidal_patch(surface, seed, p)
}

pub(super) fn resolve(
    patch: &BSurface,
    cut: &Surface,
    reverse: bool,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    if !(2..=4096).contains(&chart.len()) {
        return Err(unsupported());
    }
    let mut store = GeomStore::new();
    let pid = store.add_surface(Surface::BSurface(patch.clone()))?;
    let cid = store.add_surface(cut.clone())?;
    // A two-record termination supplies a singular tip and the nearest
    // regular witness. A graph cannot include a rank-deficient endpoint.
    // Use the incident secant only to seed the first regular box *inside*
    // the tip's tolerance ball. Keep every transmitted witness in order,
    // and check both the true tip and the final box against both supports.
    let mut expanded = Vec::new();
    let mut targets = limits;
    let last = chart.len() - 1;
    for (i, j) in [(0, 0), (1, last)] {
        let tip = limits[i];
        let delta = chart[j] - tip;
        if delta.length() <= p.linear() {
            continue;
        }
        let a = store.project_to_surface(pid, tip, p)?;
        let b = store.project_to_surface(cid, tip, p)?;
        let na = patch.eval(a.u, a.v).normal(p).ok_or_else(unsupported)?;
        let nb = store
            .eval_surface(cid, b.u, b.v)?
            .normal(p)
            .ok_or_else(unsupported)?;
        if a.distance > p.solver() || b.distance > p.solver() || na.cross(nb).length() > p.angular()
        {
            return Err(unsupported());
        }
        let ray = delta.normalized(p.linear()).ok_or_else(unsupported)?;
        targets[i] = tip + ray * (p.linear() * 0.25);
        if expanded.is_empty() {
            expanded.extend_from_slice(chart);
        }
        if i == 0 {
            expanded.insert(0, targets[i]);
        } else {
            expanded.push(targets[i]);
        }
    }
    let chart = if expanded.is_empty() {
        chart
    } else {
        &expanded
    };
    let mut locations = Vec::with_capacity(chart.len());
    let mut both = Vec::new();
    let mut tangents = Vec::with_capacity(chart.len());
    for (i, &point) in chart.iter().enumerate() {
        let loc = if i == 0 {
            targets[0]
        } else if i + 1 == chart.len() {
            targets[1]
        } else {
            point
        };
        let a = store.project_to_surface(pid, loc, p)?;
        let b = store.project_to_surface(cid, loc, p)?;
        if a.distance > p.linear() || b.distance > p.linear() {
            return Err(unsupported());
        }
        let na = patch.eval(a.u, a.v).normal(p).ok_or_else(unsupported)?;
        let nb = store
            .eval_surface(cid, b.u, b.v)?
            .normal(p)
            .ok_or_else(unsupported)?;
        let tangent = nb
            .cross(na)
            .normalized(p.angular())
            .ok_or_else(unsupported)?;
        tangents.push(if reverse { -tangent } else { tangent });
        locations.push([a.u, a.v]);
        if matches!(cut, Surface::BSurface(_)) {
            both.push([a.u, a.v, b.u, b.v]);
        }
    }
    let section = if let Surface::BSurface(other) = cut {
        PatchSection::between(patch, other, &both, p)?
    } else {
        PatchSection::new(patch, cut, &locations, p)?
    };
    for ((&point, tangent), [u, v]) in chart.iter().zip(tangents).zip(locations) {
        let t = section.parameter(u, v);
        let d = section.eval(t);
        if !d.point.is_finite()
            || d.point.distance(point) > p.linear()
            || dot(d.d1, tangent).sign() != Some(Sign::Positive)
        {
            return Err(unsupported());
        }
    }
    let r = section.range();
    for (t, q) in [(r.lo, limits[0]), (r.hi, limits[1])] {
        let tip = section.eval(t).point;
        if !tip.is_finite() || tip.distance(q) > p.linear() {
            return Err(unsupported());
        }
    }
    Ok(Curve::PatchSection(Box::new(section)))
}
