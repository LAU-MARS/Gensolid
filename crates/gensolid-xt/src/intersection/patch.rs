//! XT witnesses select and orient a regular graph on the spline support.
//! The geometric branch itself is evaluated from the two support equations.
use super::{dot, unsupported};
use gensolid_core::{Precision, Result};
use gensolid_geom::{BSurface, Curve, GeomStore, PatchSection, Surface};
use gensolid_math::{Point3, Sign};

pub(super) fn resolve(
    patch: &BSurface,
    cut: &Surface,
    reverse: bool,
    chart: &[Point3],
    limits: [Point3; 2],
    p: &Precision,
) -> Result<Curve> {
    if chart.len() < 2
        || chart.len() > 4096
        || chart[0].distance(limits[0]) > p.linear()
        || chart[chart.len() - 1].distance(limits[1]) > p.linear()
    {
        return Err(unsupported());
    }
    let mut store = GeomStore::new();
    let pid = store.add_surface(Surface::BSurface(patch.clone()))?;
    let cid = store.add_surface(cut.clone())?;
    let mut locations = Vec::with_capacity(chart.len());
    let mut tangents = Vec::with_capacity(chart.len());
    for (i, &point) in chart.iter().enumerate() {
        let loc = if i == 0 {
            limits[0]
        } else if i + 1 == chart.len() {
            limits[1]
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
    }
    let section = PatchSection::new(patch, cut, &locations, p)?;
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
        if section.eval(t).point.distance(q) > p.linear() {
            return Err(unsupported());
        }
    }
    Ok(Curve::PatchSection(Box::new(section)))
}
