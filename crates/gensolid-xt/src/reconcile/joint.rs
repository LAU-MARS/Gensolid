//! A face mismatch near a corner can affect several carriers. An edge
//! with valid interior samples may still leave the support at an end.
use super::*;

pub(super) fn include_incident(
    model: &Model,
    selected: &mut BTreeSet<EdgeId>,
    incident: &[(EdgeId, ParamRange)],
    eligible: &HashSet<EdgeId>,
) -> Result<()> {
    for &(id, before) in incident {
        if selected.contains(&id) {
            continue;
        }
        let edge = model.edge(id)?;
        let cid = edge.curve.ok_or_else(unresolved)?;
        let p = model.precision();
        let radius = effective_tolerance(edge.tolerance, p);
        for sid in supports(model, id)? {
            if certify::whole(model.geom(), cid, before, sid, radius, p).is_err() {
                if !eligible.contains(&id) {
                    return Err(unresolved());
                }
                selected.insert(id);
                break;
            }
        }
    }
    Ok(())
}

// On a line, opposite support discrepancies at the two ends can
// preclude a single translation. Fit their offsets separately, keeping
// the original arc-length parameter at the midpoint.
pub(super) fn propose(model: &Model, id: EdgeId) -> Result<(Curve, ParamRange)> {
    let edge = model.edge(id)?;
    let cid = edge.curve.ok_or_else(unresolved)?;
    let Curve::Line(line) = model.geom().curve(cid)? else {
        return local::propose(model, id);
    };
    // Interior variation on a curved support can require an offset even
    // when both tips lie on the support. Prefer the full set of slab
    // constraints if a single translation satisfies them.
    if let Ok(rigid) = super::propose(model, id, false) {
        return Ok(rigid);
    }
    for &f in &edge.fins {
        if model.fin_geometry(f)?.is_some() {
            return Err(unresolved());
        }
    }
    let p = model.precision();
    let radius = effective_tolerance(edge.tolerance, p);
    let sides = supports(model, id)?;
    let r = span(model, id, cid)?;
    let corrected = |t| {
        let x = line.eval(t).point;
        let mut slabs = Slabs::default();
        slabs.add(x, &sides, model)?;
        Ok::<_, Error>(x + slabs.translation(radius)?)
    };
    let (a, b) = (corrected(r.lo)?, corrected(r.hi)?);
    let axis = Line::through(a, b, p)?.direction();
    let origin = a + (b - a) * 0.5 - axis * r.lo.midpoint(r.hi);
    Ok((Curve::Line(Line::new(origin, axis, p)?), r))
}

// The norm of the difference of two affine maps is convex. Bound it at
// both ends of the union of the old and reprojected parameter intervals.
pub(super) fn check_line(a: &Line, b: &Line, r: ParamRange, radius: f64) -> Result<()> {
    let coords = |v: Vec3| [v.x, v.y, v.z].map(I::point);
    let (x, y) = (coords(a.origin().to_vec()), coords(b.origin().to_vec()));
    let (u, v) = (coords(a.direction()), coords(b.direction()));
    let dot = (0..3).fold(I::point(0.), |sum, k| sum + u[k] * v[k]);
    if dot.sign() != Some(Sign::Positive) {
        return Err(unresolved());
    }
    for t in [r.lo, r.hi] {
        let squared = (0..3).fold(I::point(0.), |sum, k| {
            sum + (x[k] - y[k] + I::point(t) * (u[k] - v[k])).sqr()
        });
        if !strictly_less(squared.hi(), I::point(radius).sqr().lo()) {
            return Err(unresolved());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
