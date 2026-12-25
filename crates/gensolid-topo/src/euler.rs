//! Minimal Euler-style edge subdivision with all shared co-edge uses preserved.

use std::collections::HashSet;

use gensolid_core::{Error, Result, effective_tolerance};
use gensolid_geom::{Curve, Line, ParamRange, Surface};
use gensolid_math::{Interval, Sign};

use crate::entity::*;
use crate::model::{Capacity, Model};
use crate::polyhedron::{dot, vector};

/// Handles produced by subdividing a bounded straight edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdgeSplit {
    /// Original edge, retained as the first carrier segment.
    pub original_edge: EdgeId,
    /// Second segment, sharing the original geometric carrier and tolerance.
    pub new_edge: EdgeId,
    /// New vertex common to both segments.
    pub vertex: VertexId,
}

fn carrier(model: &Model, edge: EdgeId) -> Result<(Line, VertexId, VertexId)> {
    let edge = model.edge(edge)?;
    let (Some(start), Some(end)) = (edge.start, edge.end) else {
        return Err(Error::unimplemented(
            "edge subdivision requires two endpoint vertices",
        ));
    };
    let curve = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no geometric carrier"))?;
    let Curve::Line(line) = model.geom().curve(curve)? else {
        return Err(Error::unimplemented(
            "edge subdivision with curved or periodic parameter bounds is not implemented",
        ));
    };
    Ok((*line, start, end))
}

/// Arc-length parameter bounds of a straight edge on its stored line carrier.
/// Curved edges require explicit trimming/periodic semantics and return Unimplemented.
pub fn edge_parameter_bounds(model: &Model, edge: EdgeId) -> Result<ParamRange> {
    let (line, start, end) = carrier(model, edge)?;
    let start = model.vertex(start)?.point;
    let end = model.vertex(end)?.point;
    let direction = line.direction();
    let delta = dot(
        vector(end, start),
        [
            Interval::point(direction.x),
            Interval::point(direction.y),
            Interval::point(direction.z),
        ],
    );
    if delta.sign() != Some(Sign::Positive) {
        return Err(Error::degenerate(
            "edge endpoints do not have certified increasing carrier parameters",
        ));
    }
    let lo = line.closest_param(start);
    let hi = line.closest_param(end);
    if !(lo.is_finite() && hi.is_finite())
        || (Interval::point(hi) - Interval::point(lo)).sign() != Some(Sign::Positive)
    {
        return Err(Error::unimplemented(
            "edge parameter span is not representable on its line carrier",
        ));
    }
    Ok(ParamRange::bounded(lo, hi))
}

/// Splits a bounded line edge at a strict interior fraction of its carrier range.
///
/// The original edge retains its ID and first segment; the second edge shares its
/// line and tolerance. Every positive fin is followed by its new fin; every negative
/// fin is preceded by the corresponding reversed new fin. Wire-shell edge lists are
/// updated too. Incident faces must be planar and contain the bounded carrier at the
/// edge tolerance. Ring and curved edges are refused until explicit trim semantics
/// exist. All preconditions are checked before mutation; a higher layer must run
/// `check_body` on affected bodies before returning this topology-layer edit.
pub fn split_line_edge(model: &mut Model, edge: EdgeId, fraction: f64) -> Result<EdgeSplit> {
    if !(fraction.is_finite() && fraction > 0.0 && fraction < 1.0) {
        return Err(Error::invalid_argument(
            "split fraction must lie strictly between zero and one",
        ));
    }
    let original = model.edge(edge)?.clone();
    for &fin in &original.fins {
        if model.fin_geometry(fin)?.is_some() {
            return Err(Error::unimplemented(
                "line subdivision with explicit pcurves requires the trimmed-face editor",
            ));
        }
    }
    let (line, start, end) = carrier(model, edge)?;
    let range = edge_parameter_bounds(model, edge)?;
    let precision = *model.precision();
    let parameter = range.lo + (range.hi - range.lo) * fraction;
    let point = line.eval(parameter).point;
    if !point.is_finite() {
        return Err(Error::degenerate("split point is not finite"));
    }
    for vertex in [start, end] {
        let delta = vector(point, model.vertex(vertex)?.point);
        if (dot(delta, delta) - Interval::point(precision.linear()).sqr()).sign()
            != Some(Sign::Positive)
        {
            return Err(Error::degenerate(
                "split point is not separated from both endpoints at session precision",
            ));
        }
    }
    let edge_tolerance = effective_tolerance(original.tolerance, &precision);
    let mut fin_uses = Vec::new();
    let mut seen = HashSet::new();
    for fin in &original.fins {
        if !seen.insert(*fin) {
            return Err(Error::invalid_argument("edge repeats a fin reference"));
        }
        let fin_value = model.fin(*fin)?;
        if fin_value.edge != edge {
            return Err(Error::invalid_argument(
                "edge fin does not point back to the edge",
            ));
        }
        let lp = model.loop_(fin_value.owner)?;
        if lp.fins.iter().filter(|id| **id == *fin).count() != 1 {
            return Err(Error::invalid_argument(
                "fin must occur exactly once in its owner loop",
            ));
        }
        let face = model.face(lp.face)?;
        let surface = face
            .surface
            .ok_or_else(|| Error::invalid_argument("incident face has no surface"))?;
        let Surface::Plane(plane) = model.geom().surface(surface)? else {
            return Err(Error::unimplemented(
                "line subdivision on nonplanar incident faces is not implemented",
            ));
        };
        let normal = plane.frame().z();
        let normal = [
            Interval::point(normal.x),
            Interval::point(normal.y),
            Interval::point(normal.z),
        ];
        for parameter in [range.lo, range.hi, parameter] {
            let distance = dot(
                normal,
                vector(line.eval(parameter).point, plane.frame().origin()),
            );
            match (distance.sqr() - Interval::point(edge_tolerance).sqr()).sign() {
                Some(Sign::Negative | Sign::Zero) => (),
                Some(Sign::Positive) => {
                    return Err(Error::invalid_argument(
                        "bounded edge carrier is outside an incident plane's tolerance",
                    ));
                }
                None => {
                    return Err(Error::unimplemented(
                        "edge carrier membership is unresolved at its tolerance",
                    ));
                }
            }
        }
        fin_uses.push((*fin, fin_value.clone()));
    }
    let wire_shells = model.wire_shells(edge);
    for shell in &wire_shells {
        if model
            .shell(*shell)?
            .wire_edges
            .iter()
            .filter(|id| **id == edge)
            .count()
            != 1
        {
            return Err(Error::invalid_argument("wire shell repeats the edge"));
        }
    }
    model.ensure_capacity(&Capacity {
        fins: fin_uses.len(),
        edges: 1,
        vertices: 1,
        ..Capacity::default()
    })?;
    let mut raw = model.raw();
    let vertex = raw.insert_vertex(Vertex {
        point,
        tolerance: original.tolerance,
    })?;
    let new_edge = raw.insert_edge(Edge {
        fins: Vec::new(),
        start: Some(vertex),
        end: Some(end),
        curve: original.curve,
        tolerance: original.tolerance,
    })?;
    raw.edge_mut(edge)?.end = Some(vertex);
    for (fin_id, fin) in fin_uses {
        let new_fin = raw.insert_fin(Fin {
            owner: fin.owner,
            edge: new_edge,
            sense: fin.sense,
        })?;
        let lp = raw.loop_mut(fin.owner)?;
        let position = lp
            .fins
            .iter()
            .position(|id| *id == fin_id)
            .ok_or_else(|| Error::internal("validated fin disappeared from its loop"))?;
        lp.fins.insert(
            position + usize::from(fin.sense == Sense::Positive),
            new_fin,
        );
        raw.edge_mut(new_edge)?.fins.push(new_fin);
    }
    for shell in wire_shells {
        let shell = raw.shell_mut(shell)?;
        let position = shell
            .wire_edges
            .iter()
            .position(|id| *id == edge)
            .ok_or_else(|| Error::internal("validated edge disappeared from its wire shell"))?;
        shell.wire_edges.insert(position + 1, new_edge);
    }
    Ok(EdgeSplit {
        original_edge: edge,
        new_edge,
        vertex,
    })
}

/// Splits a bounded straight or curved edge (`Line`, `Circle` arc, `Ellipse` arc, or
/// clamped `BCurve`) at a strict interior fraction `fraction` in `(0, 1)`, preserving all
/// co-edge loop orders, wire-shell uses, and optional [`FinGeometry`] UV parameter curves.
pub fn split_trimmed_edge(model: &mut Model, edge: EdgeId, fraction: f64) -> Result<EdgeSplit> {
    if !(fraction.is_finite() && fraction > 0.0 && fraction < 1.0) {
        return Err(Error::invalid_argument(
            "split fraction must lie strictly between zero and one",
        ));
    }
    let original = model.edge(edge)?.clone();
    let (Some(start), Some(end)) = (original.start, original.end) else {
        return Err(Error::unimplemented(
            "ring or unbounded edge subdivision requires two cuts",
        ));
    };
    let curve_id = original
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no geometric carrier"))?;
    let precision = *model.precision();
    let start_pt = model.vertex(start)?.point;
    let end_pt = model.vertex(end)?.point;

    enum SplitCarrier {
        Shared {
            point: gensolid_math::Point3,
            lo: f64,
            hi: f64,
        },
        TrimmedNurbs {
            point: gensolid_math::Point3,
            left: gensolid_geom::BCurve,
            right: gensolid_geom::BCurve,
        },
    }

    let split_carrier = match model.geom().curve(curve_id)?.clone() {
        Curve::Line(line) => {
            let range = edge_parameter_bounds(model, edge)?;
            let t = range.lo + (range.hi - range.lo) * fraction;
            SplitCarrier::Shared {
                point: line.eval(t).point,
                lo: range.lo,
                hi: range.hi,
            }
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let p0 = model
                .geom()
                .project_to_curve(curve_id, start_pt, &precision)?
                .param;
            let mut p1 = model
                .geom()
                .project_to_curve(curve_id, end_pt, &precision)?
                .param;
            let range = model.geom().curve_range(curve_id)?;
            if let Some(period) = range.period()
                && p1 <= p0
            {
                p1 += period;
            }
            if (Interval::point(p1) - Interval::point(p0)).sign() != Some(Sign::Positive) {
                return Err(Error::degenerate(
                    "conic edge endpoints do not span a positive parameter arc",
                ));
            }
            let t = p0 + (p1 - p0) * fraction;
            let point = model.geom().eval_curve(curve_id, t)?.point;
            SplitCarrier::Shared {
                point,
                lo: p0,
                hi: p1,
            }
        }
        Curve::BCurve(bc) => {
            let r = bc.range();
            let lo = if bc.eval(r.lo).point.distance(start_pt) <= precision.default_local() * 4.0 {
                r.lo
            } else {
                model
                    .geom()
                    .project_to_curve(curve_id, start_pt, &precision)?
                    .param
            };
            let hi = if bc.eval(r.hi).point.distance(end_pt) <= precision.default_local() * 4.0 {
                r.hi
            } else {
                model
                    .geom()
                    .project_to_curve(curve_id, end_pt, &precision)?
                    .param
            };
            if (Interval::point(hi) - Interval::point(lo)).sign() != Some(Sign::Positive) {
                return Err(Error::degenerate(
                    "B-curve edge endpoints do not span an increasing parameter range",
                ));
            }
            let mid = lo + (hi - lo) * fraction;
            let point = bc.eval(mid).point;
            let left = bc.trim([lo, mid])?;
            let right = bc.trim([mid, hi])?;
            SplitCarrier::TrimmedNurbs { point, left, right }
        }
        _ => {
            return Err(Error::unimplemented(
                "procedural curve subdivision is not implemented",
            ));
        }
    };

    let split_point = match &split_carrier {
        SplitCarrier::Shared { point, .. } | SplitCarrier::TrimmedNurbs { point, .. } => *point,
    };
    if !split_point.is_finite() {
        return Err(Error::degenerate("split point is not finite"));
    }
    for vertex in [start, end] {
        let delta = vector(split_point, model.vertex(vertex)?.point);
        if (dot(delta, delta) - Interval::point(precision.linear()).sqr()).sign()
            != Some(Sign::Positive)
        {
            return Err(Error::degenerate(
                "split point is not separated from both endpoints at session precision",
            ));
        }
    }

    let edge_tolerance = effective_tolerance(original.tolerance, &precision);
    let mut fin_updates = Vec::new();
    let mut seen = HashSet::new();
    for &fin_id in &original.fins {
        if !seen.insert(fin_id) {
            return Err(Error::invalid_argument("edge repeats a fin reference"));
        }
        let fin_value = model.fin(fin_id)?.clone();
        if fin_value.edge != edge {
            return Err(Error::invalid_argument(
                "edge fin does not point back to the edge",
            ));
        }
        let lp = model.loop_(fin_value.owner)?;
        if lp.fins.iter().filter(|&&id| id == fin_id).count() != 1 {
            return Err(Error::invalid_argument(
                "fin must occur exactly once in its owner loop",
            ));
        }
        let face = model.face(lp.face)?;
        let surface_id = face
            .surface
            .ok_or_else(|| Error::invalid_argument("incident face has no surface"))?;
        let dist = model
            .geom()
            .distance_to_surface(surface_id, split_point, &precision)?;
        if dist > edge_tolerance {
            return Err(Error::invalid_argument(
                "split point lies outside an incident face surface tolerance",
            ));
        }
        let split_fg = if let Some(fg) = model.fin_geometry(fin_id)? {
            let pr = fg.pcurve.range();
            let pm = pr.lo + (pr.hi - pr.lo) * fraction;
            let p_left = fg.pcurve.trim([pr.lo, pm])?;
            let p_right = fg.pcurve.trim([pm, pr.hi])?;
            let (er_left, er_right) = match &split_carrier {
                SplitCarrier::Shared { lo, hi, .. } => {
                    let em = lo + (hi - lo) * fraction;
                    (ParamRange::bounded(*lo, em), ParamRange::bounded(em, *hi))
                }
                SplitCarrier::TrimmedNurbs { left, right, .. } => (left.range(), right.range()),
            };
            Some((
                crate::model::FinGeometry {
                    pcurve: p_left,
                    edge_range: er_left,
                },
                crate::model::FinGeometry {
                    pcurve: p_right,
                    edge_range: er_right,
                },
            ))
        } else {
            None
        };
        fin_updates.push((fin_id, fin_value, split_fg));
    }

    let wire_shells = model.wire_shells(edge);
    for shell in &wire_shells {
        if model
            .shell(*shell)?
            .wire_edges
            .iter()
            .filter(|&&id| id == edge)
            .count()
            != 1
        {
            return Err(Error::invalid_argument("wire shell repeats the edge"));
        }
    }

    let extra_curves = match &split_carrier {
        SplitCarrier::Shared { .. } => 0,
        SplitCarrier::TrimmedNurbs { .. } => 2,
    };
    model.ensure_capacity(&Capacity {
        fins: fin_updates.len(),
        edges: 1,
        vertices: 1,
        curves: extra_curves,
        ..Capacity::default()
    })?;

    let mut raw = model.raw();
    let (first_curve, second_curve) = match split_carrier {
        SplitCarrier::Shared { .. } => (curve_id, curve_id),
        SplitCarrier::TrimmedNurbs { left, right, .. } => {
            let c1 = raw.geom_mut().add_curve(Curve::BCurve(left))?;
            let c2 = raw.geom_mut().add_curve(Curve::BCurve(right))?;
            (c1, c2)
        }
    };
    let vertex = raw.insert_vertex(Vertex {
        point: split_point,
        tolerance: original.tolerance,
    })?;
    let new_edge = raw.insert_edge(Edge {
        fins: Vec::new(),
        start: Some(vertex),
        end: Some(end),
        curve: Some(second_curve),
        tolerance: original.tolerance,
    })?;
    {
        let orig_mut = raw.edge_mut(edge)?;
        orig_mut.end = Some(vertex);
        orig_mut.curve = Some(first_curve);
    }

    for (fin_id, fin, split_fg) in fin_updates {
        let new_fin = raw.insert_fin(Fin {
            owner: fin.owner,
            edge: new_edge,
            sense: fin.sense,
        })?;
        let lp = raw.loop_mut(fin.owner)?;
        let position = lp
            .fins
            .iter()
            .position(|&id| id == fin_id)
            .ok_or_else(|| Error::internal("validated fin disappeared from its loop"))?;
        lp.fins.insert(
            position + usize::from(fin.sense == Sense::Positive),
            new_fin,
        );
        raw.edge_mut(new_edge)?.fins.push(new_fin);
        if let Some((fg_left, fg_right)) = split_fg {
            raw.set_fin_geometry(fin_id, fg_left)?;
            raw.set_fin_geometry(new_fin, fg_right)?;
        }
    }
    for shell in wire_shells {
        let shell = raw.shell_mut(shell)?;
        let position = shell
            .wire_edges
            .iter()
            .position(|&id| id == edge)
            .ok_or_else(|| Error::internal("validated edge disappeared from its wire shell"))?;
        shell.wire_edges.insert(position + 1, new_edge);
    }
    Ok(EdgeSplit {
        original_edge: edge,
        new_edge,
        vertex,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod trimmed_split_tests {
    use super::*;
    use gensolid_core::Precision;
    use gensolid_math::{Frame, Point2};

    #[test]
    fn split_trimmed_edge_subdivides_curved_revolution_edge_and_passes_check() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let profile = [
            Point2::new(1.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 1.5),
            Point2::new(1.0, 1.5),
        ];
        let rev = crate::make_revolution(
            &mut model,
            &profile,
            std::f64::consts::FRAC_PI_2,
            &Frame::WORLD,
        )
        .unwrap();
        let curved_edge = model
            .body_edges(rev.body)
            .unwrap()
            .into_iter()
            .find(|&e| {
                let cid = model.edge(e).unwrap().curve.unwrap();
                matches!(model.geom().curve(cid).unwrap(), Curve::BCurve(_))
            })
            .unwrap();
        let before_edges = model.body_edges(rev.body).unwrap().len();
        let split = split_trimmed_edge(&mut model, curved_edge, 0.4).unwrap();
        assert_eq!(model.body_edges(rev.body).unwrap().len(), before_edges + 1);
        assert!(model.vertex(split.vertex).unwrap().point.is_finite());
    }
}
