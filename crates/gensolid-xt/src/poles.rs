//! XT represents a pole as a single self-linked fin without an edge.
//! Preserve this zero-dimensional boundary separately from ordinary loops.
//! Other isolated vertices (e.g. a point in a plane) have different semantics.
use gensolid_core::{Error, Result};
use parasolid_core::brep::{BrepId, BrepModel, SurfaceKind};
use std::collections::{BTreeMap, HashSet};

pub(crate) fn isolated(model: &BrepModel) -> Result<BTreeMap<BrepId, BrepId>> {
    let mut out = BTreeMap::new();
    if !model
        .half_edges
        .iter()
        .any(|f| !f.dummy && f.edge.is_none())
    {
        return Ok(out);
    }
    let loops: BTreeMap<_, _> = model.loops.iter().map(|l| (l.id, l)).collect();
    let faces: BTreeMap<_, _> = model.faces.iter().map(|f| (f.id, f)).collect();
    let candidates: HashSet<_> = model
        .surfaces
        .iter()
        .filter(|s| {
            matches!(
                s.kind,
                SurfaceKind::Cone { .. } | SurfaceKind::Spun { .. } | SurfaceKind::Torus { .. }
            )
        })
        .map(|s| s.id)
        .collect();
    let mut used: HashSet<_> = model
        .edges
        .iter()
        .flat_map(|e| [e.start_vertex, e.end_vertex])
        .flatten()
        .collect();
    for fin in model
        .half_edges
        .iter()
        .filter(|f| !f.dummy && f.edge.is_none())
    {
        let lp = fin
            .loop_id
            .and_then(|l| loops.get(&l))
            .ok_or_else(|| Error::parse("isolated fin without loop"))?;
        let face = faces
            .get(&lp.face)
            .ok_or_else(|| Error::parse("orphan XT point loop"))?;
        if !face.surface.is_some_and(|s| candidates.contains(&s)) || face.loops.len() < 2 {
            return Err(Error::unimplemented(
                "isolated XT loop is not a supported surface pole",
            ));
        }
        let vertex = fin
            .vertex
            .ok_or_else(|| Error::parse("isolated fin without vertex"))?;
        if lp.half_edges.as_slice() != [fin.id]
            || !face.loops.contains(&lp.id)
            || fin.forward != Some(fin.id)
            || fin.backward != Some(fin.id)
            || fin.other.is_some()
            || fin.curve.is_some()
            || !used.insert(vertex)
            || out.insert(lp.id, vertex).is_some()
        {
            return Err(Error::parse("inconsistent XT pole topology"));
        }
    }
    Ok(out)
}
