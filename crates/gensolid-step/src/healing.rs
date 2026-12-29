//! Repairs are opt-in. No coordinates are moved. A repair can never override
//! the immutable body checker, or raise local tolerance beyond the user's cap.
use super::*;
use gensolid_core::{Tolerance, effective_tolerance};
use gensolid_topo::{LoopId, VertexId};

pub(crate) fn reorder(model: &mut Model, lp: LoopId) -> Result<bool> {
    let fins = &model.loop_(lp)?.fins;
    if fins.len() < 2 {
        return Ok(false);
    }
    let mut next = HashMap::new();
    let mut previous = None;
    let mut ordered = true;
    for &fin in fins {
        let (a, b) = model.fin_vertices(fin)?;
        let (Some(a), Some(b)) = (a, b) else {
            return Ok(false);
        };
        if next.insert(a, (fin, b)).is_some() {
            return Ok(false);
        }
        if previous.is_some_and(|x| x != a) {
            ordered = false;
        }
        previous = Some(b);
    }
    if ordered {
        return Ok(false);
    }
    let Some(first) = fins.first() else {
        return Ok(false);
    };
    let Some(origin) = model.fin_vertices(*first)?.0 else {
        return Ok(false);
    };
    let mut at = origin;
    let mut rebuilt = Vec::new();
    while let Some((fin, end)) = next.remove(&at) {
        rebuilt.push(fin);
        at = end;
    }
    if at != origin || !next.is_empty() {
        return Ok(false);
    }
    model.raw().loop_mut(lp)?.fins = rebuilt;
    Ok(true)
}

pub(crate) fn tolerances(
    model: &mut Model,
    body: BodyId,
    uncertainty: Option<f64>,
    cap: Option<Tolerance>,
    transfer: &mut Transfer,
) -> Result<()> {
    let p = *model.precision();
    let vertices = model.body_vertices(body)?;
    let edges = model.body_edges(body)?;
    if let Some(value) = uncertainty
        && value > p.default_local()
    {
        let t = Tolerance::new(value, &p)?;
        for &v in &vertices {
            model.raw().vertex_mut(v)?.tolerance = Some(t);
        }
        for &e in &edges {
            model.raw().edge_mut(e)?.tolerance = Some(t);
        }
    }
    let Some(cap) = cap else { return Ok(()) };
    let cap = Tolerance::new(cap.value(), &p)?;
    let mut distances: HashMap<VertexId, f64> = HashMap::new();
    for id in edges {
        let edge = model.edge(id)?;
        let Some(curve) = edge.curve else { continue };
        for v in [edge.start, edge.end].into_iter().flatten() {
            let pt = model.vertex(v)?.point;
            let mut distance = model.geom().project_to_curve(curve, pt, &p)?.distance;
            for &fin in &edge.fins {
                let face = model.loop_(model.fin(fin)?.owner)?.face;
                if let Some(surface) = model.face(face)?.surface {
                    distance = distance.max(model.geom().distance_to_surface(surface, pt, &p)?);
                }
            }
            let d = distances.entry(v).or_default();
            *d = d.max(distance);
        }
    }
    for v in vertices {
        let Some(&distance) = distances.get(&v) else {
            continue;
        };
        let old = effective_tolerance(model.vertex(v)?.tolerance, &p);
        // Explicitly a tolerance decision about a measured residual, never a
        // change to edge connectivity or the geometry stored on the vertex.
        if distance > old && distance <= cap.value() {
            let t = Tolerance::new(distance, &p)?;
            model.raw().vertex_mut(v)?.tolerance = Some(t);
            transfer
                .repairs
                .push(StepRepair::VertexTolerance(v, old, distance));
        }
    }
    Ok(())
}
