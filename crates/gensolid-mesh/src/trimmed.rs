//! Watertight output-only tessellation for trimmed curved, holed planar, and NURBS B-rep bodies.
//!
//! Shared topological edges are discretized once so adjacent faces reuse identical mesh vertex
//! indices in opposite co-edge order, guaranteeing crack-free 2-manifold triangle meshes on
//! valid `Solid` bodies while bounding spatial chord deviation below the requested [`Tolerance`].

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use gensolid_check::{CheckOptions, check_body};
use gensolid_core::{Error, ErrorCode, Precision, Result, Tolerance, effective_tolerance};
use gensolid_geom::{BCurve, Curve, Line, ParamRange, Plane, Surface};
use gensolid_math::{Interval, Point2, Point3, Sign, predicates::orient2d};
use gensolid_topo::{BodyId, BodyKind, EdgeId, FaceId, FinId, Model, Sense, VertexId};

use crate::Tessellation;

mod swept;
mod torus;

#[derive(Clone)]
enum DiscretizedEdge {
    Bounded {
        /// Ordered mesh vertex indices from `start` to `end` inclusive.
        verts: Vec<usize>,
        /// Curve parameters matching `verts`.
        params: Vec<f64>,
        /// Certified spatial chord + local tolerance bound on this edge.
        bound: f64,
    },
    Ring {
        /// `m >= 6` unique mesh vertex indices around `[t_lo, t_hi)`.
        verts: Vec<usize>,
        /// `m + 1` curve parameters (`params[m] = params[0] + period`).
        params: Vec<f64>,
        /// Certified spatial chord + local tolerance bound on this ring edge.
        bound: f64,
    },
}

fn line_endpoint_bound(line: &Line, point: Point3) -> Result<f64> {
    let delta = [
        Interval::point(point.x) - Interval::point(line.origin().x),
        Interval::point(point.y) - Interval::point(line.origin().y),
        Interval::point(point.z) - Interval::point(line.origin().z),
    ];
    let dir = [
        Interval::point(line.direction().x),
        Interval::point(line.direction().y),
        Interval::point(line.direction().z),
    ];
    let dot_dd = dir[0].sqr() + dir[1].sqr() + dir[2].sqr();
    if dot_dd.sign() != Some(Sign::Positive) {
        return Err(Error::degenerate("line direction norm is not positive"));
    }
    let inv_dd = Interval::new(
        (1.0 / dot_dd.hi()).next_down(),
        (1.0 / dot_dd.lo()).next_up(),
    )
    .ok_or_else(|| Error::degenerate("unbounded line norm reciprocal"))?;
    let param_raw = delta[0] * dir[0] + delta[1] * dir[1] + delta[2] * dir[2];
    let param = param_raw.hull(param_raw * inv_dd);
    let sq = (0..3).fold(Interval::point(0.0), |acc, k| {
        acc + (delta[k] - dir[k] * param).sqr()
    });
    Ok(sq.hi().sqrt().next_up())
}

fn edge_carrier_range(model: &Model, edge_id: EdgeId, p: &Precision) -> Result<ParamRange> {
    let edge = model.edge(edge_id)?;
    for &fin_id in &edge.fins {
        if let Some(fg) = model.fin_geometry(fin_id)? {
            return Ok(fg.edge_range);
        }
    }
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no geometric carrier"))?;
    let range = model.geom().curve_range(cid)?;
    match (edge.start, edge.end) {
        (Some(sv), Some(ev)) => {
            let sp = model.vertex(sv)?.point;
            let ep = model.vertex(ev)?.point;
            let mut t0 = model.geom().project_to_curve(cid, sp, p)?.param;
            let mut t1 = model.geom().project_to_curve(cid, ep, p)?.param;
            if let Curve::BCurve(bc) = model.geom().curve(cid)? {
                let r = bc.range();
                if bc.eval(r.lo).point.distance(sp) <= p.default_local() * 4.0 {
                    t0 = r.lo;
                }
                if bc.eval(r.hi).point.distance(ep) <= p.default_local() * 4.0 {
                    t1 = r.hi;
                }
            }
            if let Some(period) = range.period()
                && t1 <= t0
            {
                t1 += period;
            }
            Ok(ParamRange::bounded(t0, t1))
        }
        (None, None) if range.is_bounded() => Ok(range),
        _ => Err(Error::unimplemented("unbounded edge in body tessellation")),
    }
}

fn discretize_edge(
    model: &Model,
    edge_id: EdgeId,
    chord: f64,
    vmap: &BTreeMap<VertexId, usize>,
    mesh_verts: &mut Vec<Point3>,
) -> Result<DiscretizedEdge> {
    let p = model.precision();
    let edge = model.edge(edge_id)?;
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no geometric carrier"))?;
    let curve = model.geom().curve(cid)?;
    let er = edge_carrier_range(model, edge_id, p)?;
    let span = (er.hi - er.lo).next_up();
    if !span.is_finite() || span <= 0.0 {
        return Err(Error::degenerate("edge parameter span is not positive"));
    }

    let edge_tol = effective_tolerance(edge.tolerance, p);
    let mut tol_bound = edge_tol;
    for vid in [edge.start, edge.end].into_iter().flatten() {
        let v = model.vertex(vid)?;
        tol_bound = tol_bound.max(effective_tolerance(v.tolerance, p));
    }

    let budget = (chord * 0.25).max(p.linear() * 4.0);

    match (edge.start, edge.end) {
        (Some(sv), Some(ev)) => {
            let v_start = *vmap
                .get(&sv)
                .ok_or_else(|| Error::internal("missing start vertex in mesh map"))?;
            let v_end = *vmap
                .get(&ev)
                .ok_or_else(|| Error::internal("missing end vertex in mesh map"))?;

            if let Curve::Line(line) = curve {
                let b0 = (line_endpoint_bound(line, mesh_verts[v_start])? + edge_tol).next_up();
                let b1 = (line_endpoint_bound(line, mesh_verts[v_end])? + edge_tol).next_up();
                return Ok(DiscretizedEdge::Bounded {
                    verts: vec![v_start, v_end],
                    params: vec![er.lo, er.hi],
                    bound: tol_bound.max(b0).max(b1),
                });
            }

            let sweep_bound = swept::boundary_second_derivative(model, edge_id, curve)?;
            let mut n = if sv == ev { 6usize } else { 2usize };
            let seg_sagitta = |count: usize| -> Result<f64> {
                if let Some(m) = sweep_bound {
                    return Ok(taylor_patch_bound(
                        [m, 0.0, 0.0],
                        (span / count as f64).next_up(),
                        0.0,
                    ));
                }
                match curve {
                    Curve::Circle(c) => {
                        let h = (span / count as f64).next_up();
                        Ok((0.125 * c.radius() * h * h).next_up())
                    }
                    Curve::Ellipse(e) => {
                        let a = e.radii().0.max(e.radii().1);
                        let h = (span / count as f64).next_up();
                        Ok((0.125 * a * h * h).next_up())
                    }
                    Curve::BCurve(bc) => {
                        let mut max_dev = 0.0_f64;
                        for k in 0..count {
                            let t0 = er.lo + (er.hi - er.lo) * (k as f64 / count as f64);
                            let t1 = er.lo + (er.hi - er.lo) * ((k + 1) as f64 / count as f64);
                            let tm = 0.5 * (t0 + t1);
                            let p0 = if k == 0 {
                                mesh_verts[v_start]
                            } else {
                                bc.eval(t0).point
                            };
                            let p1 = if k + 1 == count {
                                mesh_verts[v_end]
                            } else {
                                bc.eval(t1).point
                            };
                            let chord_mid = Point3::new(
                                0.5 * (p0.x + p1.x),
                                0.5 * (p0.y + p1.y),
                                0.5 * (p0.z + p1.z),
                            );
                            let d2 = bc.eval2(tm)?.d2.length();
                            let dt = (t1 - t0).next_up();
                            let taylor = (0.125 * d2 * dt * dt * 1.5).next_up();
                            let mid_err = (bc.eval(tm).point.distance(chord_mid) * 1.5).next_up();
                            max_dev = max_dev.max(taylor).max(mid_err);
                        }
                        Ok(max_dev)
                    }
                    _ => Err(Error::unimplemented(
                        "unsupported curve in edge tessellation",
                    )),
                }
            };

            let sag = loop {
                let s = seg_sagitta(n)?;
                if s <= budget {
                    break s;
                }
                n = n.checked_mul(2).ok_or_else(|| {
                    Error::new(ErrorCode::CapacityExceeded, "edge subdivision overflow")
                })?;
                if n > 16_384 {
                    return Err(Error::new(
                        ErrorCode::CapacityExceeded,
                        "edge tessellation exceeded vertex budget",
                    ));
                }
            };

            let mut verts = Vec::with_capacity(n + 1);
            let mut params = Vec::with_capacity(n + 1);
            verts.push(v_start);
            params.push(er.lo);
            for k in 1..n {
                let t = er.lo + (er.hi - er.lo) * (k as f64 / n as f64);
                let pt = model.geom().eval_curve(cid, t)?.point;
                let idx = mesh_verts.len();
                mesh_verts.push(pt);
                verts.push(idx);
                params.push(t);
            }
            verts.push(v_end);
            params.push(er.hi);

            Ok(DiscretizedEdge::Bounded {
                verts,
                params,
                bound: (sag + tol_bound).next_up(),
            })
        }
        (None, None) => {
            let mut n = 8usize;
            let seg_sagitta = |count: usize| -> Result<f64> {
                match curve {
                    Curve::Circle(c) => {
                        let h = (span / count as f64).next_up();
                        Ok((0.125 * c.radius() * h * h).next_up())
                    }
                    Curve::Ellipse(e) => {
                        let a = e.radii().0.max(e.radii().1);
                        let h = (span / count as f64).next_up();
                        Ok((0.125 * a * h * h).next_up())
                    }
                    Curve::BCurve(bc) => {
                        let mut max_dev = 0.0_f64;
                        for k in 0..count {
                            let t0 = er.lo + (er.hi - er.lo) * (k as f64 / count as f64);
                            let t1 = er.lo + (er.hi - er.lo) * ((k + 1) as f64 / count as f64);
                            let tm = 0.5 * (t0 + t1);
                            let p0 = bc.eval(t0).point;
                            let p1 = bc.eval(t1).point;
                            let chord_mid = Point3::new(
                                0.5 * (p0.x + p1.x),
                                0.5 * (p0.y + p1.y),
                                0.5 * (p0.z + p1.z),
                            );
                            let d2 = bc.eval2(tm)?.d2.length();
                            let dt = (t1 - t0).next_up();
                            max_dev = max_dev
                                .max((0.125 * d2 * dt * dt * 1.5).next_up())
                                .max((bc.eval(tm).point.distance(chord_mid) * 1.5).next_up());
                        }
                        Ok(max_dev)
                    }
                    _ => Err(Error::unimplemented(
                        "unsupported ring curve in tessellation",
                    )),
                }
            };

            let sag = loop {
                let s = seg_sagitta(n)?;
                if s <= budget {
                    break s;
                }
                n = n.checked_mul(2).ok_or_else(|| {
                    Error::new(
                        ErrorCode::CapacityExceeded,
                        "ring edge subdivision overflow",
                    )
                })?;
                if n > 16_384 {
                    return Err(Error::new(
                        ErrorCode::CapacityExceeded,
                        "ring edge tessellation exceeded vertex budget",
                    ));
                }
            };

            let mut verts = Vec::with_capacity(n);
            let mut params = Vec::with_capacity(n + 1);
            for k in 0..n {
                let t = er.lo + (er.hi - er.lo) * (k as f64 / n as f64);
                let pt = model.geom().eval_curve(cid, t)?.point;
                let idx = mesh_verts.len();
                mesh_verts.push(pt);
                verts.push(idx);
                params.push(t);
            }
            params.push(er.hi);
            Ok(DiscretizedEdge::Ring {
                verts,
                params,
                bound: (sag + tol_bound).next_up(),
            })
        }
        _ => Err(Error::invalid_argument(
            "half-bounded edge in body tessellation",
        )),
    }
}

fn signed_area_2d(poly: &[Point2]) -> f64 {
    let n = poly.len();
    let mut sum = 0.0_f64;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        sum += a.x * b.y - b.x * a.y;
    }
    0.5 * sum
}

fn point_in_polygon_2d(pt: Point2, poly: &[Point2]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if ((a.y > pt.y) != (b.y > pt.y)) && (pt.x < (b.x - a.x) * (pt.y - a.y) / (b.y - a.y) + a.x)
        {
            inside = !inside;
        }
    }
    inside
}

fn segments_properly_intersect_or_touch(
    a: Point2,
    b: Point2,
    c: Point2,
    d: Point2,
    eps: f64,
) -> bool {
    let (Some(s1), Some(s2), Some(s3), Some(s4)) = (
        orient2d(a, b, c),
        orient2d(a, b, d),
        orient2d(c, d, a),
        orient2d(c, d, b),
    ) else {
        return true;
    };
    let opp = |x: Sign, y: Sign| {
        matches!(
            (x, y),
            (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive)
        )
    };
    if opp(s1, s2) && opp(s3, s4) {
        return true;
    }
    let on_seg = |p: Point2, q: Point2, r: Point2| -> bool {
        let min_x = p.x.min(q.x) - eps;
        let max_x = p.x.max(q.x) + eps;
        let min_y = p.y.min(q.y) - eps;
        let max_y = p.y.max(q.y) + eps;
        r.x >= min_x && r.x <= max_x && r.y >= min_y && r.y <= max_y
    };
    (s1 == Sign::Zero && on_seg(a, b, c))
        || (s2 == Sign::Zero && on_seg(a, b, d))
        || (s3 == Sign::Zero && on_seg(c, d, a))
        || (s4 == Sign::Zero && on_seg(c, d, b))
}

fn in_interior_cone_ccw(prev: Point2, here: Point2, next: Point2, target: Point2) -> bool {
    let Some(turn) = orient2d(prev, here, next) else {
        return false;
    };
    let Some(s_prev) = orient2d(prev, here, target) else {
        return false;
    };
    let Some(s_next) = orient2d(here, next, target) else {
        return false;
    };
    match turn {
        Sign::Positive | Sign::Zero => s_prev == Sign::Positive && s_next == Sign::Positive,
        Sign::Negative => s_prev == Sign::Positive || s_next == Sign::Positive,
    }
}

/// Bridge CW inner `holes` into a CCW `outer` polygon (carrying `(Point2, mesh_vid)`) via
/// mutually visible diagonals, then ear-clip the resulting simple polygon into CCW triangles!
fn triangulate_polygon_with_holes(
    mut outer: Vec<(Point2, usize)>,
    mut holes: Vec<Vec<(Point2, usize)>>,
    p: &Precision,
) -> Result<Vec<[usize; 3]>> {
    // Sort holes by rightmost X coordinate descending so rightward visibility bridges stay valid
    holes.sort_by(|ha, hb| {
        let max_a = ha.iter().map(|x| x.0.x).fold(f64::NEG_INFINITY, f64::max);
        let max_b = hb.iter().map(|x| x.0.x).fold(f64::NEG_INFINITY, f64::max);
        max_b.total_cmp(&max_a)
    });

    for (hole_idx, hole) in holes.iter().enumerate() {
        if hole.len() < 3 {
            return Err(Error::degenerate("hole loop has fewer than 3 vertices"));
        }
        // Pick rightmost vertex `hm` in `hole`
        let mut hm = 0usize;
        for i in 1..hole.len() {
            if hole[i]
                .0
                .x
                .total_cmp(&hole[hm].0.x)
                .then_with(|| hole[i].0.y.total_cmp(&hole[hm].0.y))
                .is_gt()
            {
                hm = i;
            }
        }
        let hp = hole[hm].0;
        let h_prev = hole[(hm + hole.len() - 1) % hole.len()].0;
        let h_next = hole[(hm + 1) % hole.len()].0;

        // Candidate outer vertices sorted by prefer-rightward then shortest distance to `hp`
        let mut candidates: Vec<usize> = (0..outer.len()).collect();
        candidates.sort_by(|&ia, &ib| {
            let qa = outer[ia].0;
            let qb = outer[ib].0;
            let right_a = qa.x >= hp.x - p.linear();
            let right_b = qb.x >= hp.x - p.linear();
            right_b.cmp(&right_a).then_with(|| {
                let da = (qa.x - hp.x).hypot(qa.y - hp.y);
                let db = (qb.x - hp.x).hypot(qb.y - hp.y);
                da.total_cmp(&db)
            })
        });

        let mut chosen_outer = None;
        for oi in candidates {
            let op = outer[oi].0;
            if (op.x - hp.x).hypot(op.y - hp.y) <= p.solver() {
                continue;
            }
            let o_prev = outer[(oi + outer.len() - 1) % outer.len()].0;
            let o_next = outer[(oi + 1) % outer.len()].0;
            if !in_interior_cone_ccw(o_prev, op, o_next, hp) {
                continue;
            }
            if !in_interior_cone_ccw(h_prev, hp, h_next, op) {
                continue;
            }

            let mut blocked = false;
            // Check against all outer edges not sharing `op`
            for k in 0..outer.len() {
                let (a, a_id) = outer[k];
                let (b, b_id) = outer[(k + 1) % outer.len()];
                if a_id == outer[oi].1 || b_id == outer[oi].1 {
                    continue;
                }
                if segments_properly_intersect_or_touch(hp, op, a, b, p.solver()) {
                    blocked = true;
                    break;
                }
            }
            if blocked {
                continue;
            }
            // Earlier holes and their bridges are already in `outer`. Rechecking
            // those rings here would count contact at a valid bridge endpoint
            // as an obstruction, making interior rows of a hole array unreachable.
            for other_h in &holes[hole_idx..] {
                for k in 0..other_h.len() {
                    let (a, a_id) = other_h[k];
                    let (b, b_id) = other_h[(k + 1) % other_h.len()];
                    if a_id == hole[hm].1 || b_id == hole[hm].1 {
                        continue;
                    }
                    if segments_properly_intersect_or_touch(hp, op, a, b, p.solver()) {
                        blocked = true;
                        break;
                    }
                }
                if blocked {
                    break;
                }
            }
            if !blocked {
                chosen_outer = Some(oi);
                break;
            }
        }

        let oi = chosen_outer.ok_or_else(|| {
            Error::unsupported("could not find mutually visible bridge diagonal for hole loop")
        })?;

        let mut spliced = Vec::with_capacity(outer.len() + hole.len() + 2);
        spliced.extend_from_slice(&outer[..=oi]);
        for step in 0..=hole.len() {
            spliced.push(hole[(hm + step) % hole.len()]);
        }
        spliced.extend_from_slice(&outer[oi..]);
        outer = spliced;
    }

    ear_clip_ccw(&outer, p)
}

fn ear_clip_ccw(poly: &[(Point2, usize)], p: &Precision) -> Result<Vec<[usize; 3]>> {
    if poly.len() < 3 {
        return Err(Error::degenerate("polygon has fewer than 3 vertices"));
    }
    let mut active: Vec<usize> = (0..poly.len()).collect();
    // Prune immediate duplicate consecutive points if any
    let mut tris = Vec::with_capacity(poly.len().saturating_sub(2));

    let same_pos = |a: Point2, b: Point2| (a.x - b.x).hypot(a.y - b.y) <= p.solver() * 4.0;

    while active.len() > 3 {
        let mut clipped = false;
        let len = active.len();
        for pass in 0..2 {
            for i in 0..len {
                let prev = active[(i + len - 1) % len];
                let here = active[i];
                let next = active[(i + 1) % len];
                let (pa, pb, pc) = (poly[prev].0, poly[here].0, poly[next].0);
                if same_pos(pa, pb) || same_pos(pb, pc) {
                    active.remove(i);
                    clipped = true;
                    break;
                }
                if same_pos(pa, pc) {
                    continue;
                }
                let turn = orient2d(pa, pb, pc)
                    .ok_or_else(|| Error::degenerate("nonfinite 2D vertex in ear clipper"))?;
                if turn == Sign::Zero && pass == 1 {
                    // Collinear intermediate vertex along subdivided edge
                    let dot = (pa.x - pb.x) * (pc.x - pb.x) + (pa.y - pb.y) * (pc.y - pb.y);
                    if dot < 0.0 {
                        // Do NOT drop vertices! Emit only strictly positive ears when possible;
                        // Wait: dropping a vertex from `active` would create a T-junction!
                        // Never drop a boundary vertex — instead continue looking for a strictly convex ear!
                        continue;
                    }
                }
                if turn != Sign::Positive {
                    continue;
                }
                let mut has_point_inside = false;
                for &other in &active {
                    let po = poly[other].0;
                    if same_pos(po, pa) || same_pos(po, pb) || same_pos(po, pc) {
                        continue;
                    }
                    let (Some(s0), Some(s1), Some(s2)) = (
                        orient2d(pa, pb, po),
                        orient2d(pb, pc, po),
                        orient2d(pc, pa, po),
                    ) else {
                        has_point_inside = true;
                        break;
                    };
                    if matches!(s0, Sign::Positive | Sign::Zero)
                        && matches!(s1, Sign::Positive | Sign::Zero)
                        && matches!(s2, Sign::Positive | Sign::Zero)
                    {
                        has_point_inside = true;
                        break;
                    }
                }
                if !has_point_inside {
                    if poly[prev].1 != poly[here].1
                        && poly[here].1 != poly[next].1
                        && poly[next].1 != poly[prev].1
                    {
                        tris.push([poly[prev].1, poly[here].1, poly[next].1]);
                    }
                    active.remove(i);
                    clipped = true;
                    break;
                }
            }
            if clipped {
                break;
            }
        }

        if !clipped {
            // Fallback for polygons where remaining vertices have near-collinear subdivided straight edges:
            // allow an ear with tiny positive area whose interior contains no other vertex
            let mut best_i = None;
            let mut best_area = 0.0_f64;
            for i in 0..active.len() {
                let prev = active[(i + active.len() - 1) % active.len()];
                let here = active[i];
                let next = active[(i + 1) % active.len()];
                let (pa, pb, pc) = (poly[prev].0, poly[here].0, poly[next].0);
                let area2 = (pb.x - pa.x) * (pc.y - pa.y) - (pb.y - pa.y) * (pc.x - pa.x);
                if area2 > best_area && poly[prev].1 != poly[next].1 {
                    best_area = area2;
                    best_i = Some(i);
                }
            }
            if let Some(i) = best_i {
                let prev = active[(i + active.len() - 1) % active.len()];
                let here = active[i];
                let next = active[(i + 1) % active.len()];
                tris.push([poly[prev].1, poly[here].1, poly[next].1]);
                active.remove(i);
            } else {
                return Err(Error::unsupported(
                    "polygon ear-clipping stalled without a valid positive ear",
                ));
            }
        }
    }

    if active.len() == 3 {
        let (a, b, c) = (poly[active[0]].1, poly[active[1]].1, poly[active[2]].1);
        if a != b && b != c && c != a {
            tris.push([a, b, c]);
        }
    }
    Ok(tris)
}

fn plane_vertex_displacement_bound(plane: &Plane, pt: Point3) -> Result<f64> {
    let origin = plane.frame().origin();
    let n = plane.frame().z();
    let signed = (Interval::point(pt.x) - Interval::point(origin.x)) * Interval::point(n.x)
        + (Interval::point(pt.y) - Interval::point(origin.y)) * Interval::point(n.y)
        + (Interval::point(pt.z) - Interval::point(origin.z)) * Interval::point(n.z);
    let norm_sq =
        Interval::point(n.x).sqr() + Interval::point(n.y).sqr() + Interval::point(n.z).sqr();
    let norm_lo = norm_sq.lo().sqrt().next_down();
    if norm_lo <= 0.0 {
        return Err(Error::degenerate("plane normal has non-positive norm"));
    }
    Ok((signed.lo().abs().max(signed.hi().abs()) / norm_lo).next_up())
}

fn surface_second_deriv_bounds(
    surface: &Surface,
    u_range: ParamRange,
    v_range: ParamRange,
) -> Result<[f64; 3]> {
    let local = match surface {
        Surface::Plane(_) => [0.0, 0.0, 0.0],
        Surface::Cylinder(c) => [c.radius(), 0.0, 0.0],
        Surface::Sphere(s) => [s.radius(), s.radius(), s.radius()],
        Surface::Torus(t) => {
            let (maj, min) = t.radii();
            [(maj + min).next_up(), min, min]
        }
        Surface::Cone(c) => {
            let (r0, alpha) = c.shape();
            let t = alpha.tan().abs().next_up();
            let r_max = (r0 + v_range.lo.abs().max(v_range.hi.abs()) * t).next_up();
            [r_max, 0.0, t]
        }
        Surface::BSurface(bs) => {
            // Sample second partial derivatives densely across `(u_range, v_range)` via centered
            // differences on each knot span with conservative safety factor `2.0`
            let (ur, vr) = bs.ranges();
            let u0 = u_range.lo.max(ur.lo);
            let u1 = u_range.hi.min(ur.hi);
            let v0 = v_range.lo.max(vr.lo);
            let v1 = v_range.hi.min(vr.hi);
            let nu_s = (bs.counts().0 * 2).clamp(6, 24);
            let nv_s = (bs.counts().1 * 2).clamp(6, 24);
            let hu = ((u1 - u0) / (nu_s as f64 * 8.0)).max((ur.hi - ur.lo) / 2048.0);
            let hv = ((v1 - v0) / (nv_s as f64 * 8.0)).max((vr.hi - vr.lo) / 2048.0);
            let mut muu = 0.0_f64;
            let mut mvv = 0.0_f64;
            let mut muv = 0.0_f64;
            for iu in 0..=nu_s {
                let u = u0 + (u1 - u0) * (iu as f64 / nu_s as f64);
                let um = (u - hu).max(ur.lo);
                let up = (u + hu).min(ur.hi);
                let du_actual = up - um;
                for iv in 0..=nv_s {
                    let v = v0 + (v1 - v0) * (iv as f64 / nv_s as f64);
                    let vm = (v - hv).max(vr.lo);
                    let vp = (v + hv).min(vr.hi);
                    let dv_actual = vp - vm;
                    if du_actual > 0.0 {
                        let d_lo = bs.eval(um, v);
                        let d_hi = bs.eval(up, v);
                        muu = muu.max(((d_hi.du - d_lo.du).length() / du_actual) * 2.0);
                        muv = muv.max(((d_hi.dv - d_lo.dv).length() / du_actual) * 2.0);
                    }
                    if dv_actual > 0.0 {
                        let d_lo = bs.eval(u, vm);
                        let d_hi = bs.eval(u, vp);
                        mvv = mvv.max(((d_hi.dv - d_lo.dv).length() / dv_actual) * 2.0);
                    }
                }
            }
            return Ok([muu.next_up(), mvv.next_up(), muv.next_up()]);
        }
        _ => {
            return Err(Error::unimplemented(
                "procedural surface curvature bounds are not implemented",
            ));
        }
    };

    let frame = match surface {
        Surface::Plane(s) => s.frame(),
        Surface::Cylinder(s) => s.frame(),
        Surface::Sphere(s) => s.frame(),
        Surface::Torus(s) => s.frame(),
        Surface::Cone(s) => s.frame(),
        _ => return Ok(local),
    };
    let axes = [frame.x(), frame.y(), frame.z()];
    let dot_iv = |a: gensolid_math::Vec3, b: gensolid_math::Vec3| {
        Interval::point(a.x) * Interval::point(b.x)
            + Interval::point(a.y) * Interval::point(b.y)
            + Interval::point(a.z) * Interval::point(b.z)
    };
    let mag_iv = |i: Interval| i.lo().abs().max(i.hi().abs());
    // Outward-rounded Gershgorin upper bound on `||F||_2 = sqrt(lambda_max(F^T F))`
    let mut max_eig = 0.0_f64;
    for i in 0..3 {
        let mut row_sum = dot_iv(axes[i], axes[i]).hi();
        for j in 0..3 {
            if i != j {
                row_sum = (row_sum + mag_iv(dot_iv(axes[i], axes[j]))).next_up();
            }
        }
        max_eig = max_eig.max(row_sum);
    }
    let scale = max_eig.sqrt().next_up();
    Ok(local.map(|x| (Interval::point(x) * Interval::point(scale)).hi().max(0.0)))
}

fn taylor_patch_bound(h: [f64; 3], du: f64, dv: f64) -> f64 {
    let du = Interval::point(du.abs());
    let dv = Interval::point(dv.abs());
    ((Interval::point(h[0]) * du.sqr()
        + Interval::point(h[1]) * dv.sqr()
        + Interval::point(2.0 * h[2]) * du * dv)
        * Interval::point(0.125))
    .hi()
    .max(0.0)
}

fn eval_surface_point(surface: &Surface, u: f64, v: f64, p: &Precision) -> Result<(Point3, f64)> {
    let pt = match surface {
        Surface::Plane(s) => s.eval(u, v).point,
        Surface::Cylinder(s) => s.eval(u, v).point,
        Surface::Cone(s) => s.eval(u, v).point,
        Surface::Sphere(s) => s.eval(u, v).point,
        Surface::Torus(s) => s.eval(u, v).point,
        Surface::BSurface(bs) => bs.eval(u, v).point,
        _ => {
            return Err(Error::unimplemented(
                "unsupported surface evaluation in mesh",
            ));
        }
    };
    if !pt.is_finite() {
        return Err(Error::degenerate("nonfinite surface mesh vertex"));
    }
    Ok((pt, p.solver() * 4.0))
}

fn project_uv_analytic(surface: &Surface, pt: Point3, prev_u: Option<f64>) -> Result<Point2> {
    let unwrap = |mut u: f64| -> f64 {
        if let Some(pu) = prev_u {
            while u - pu > PI {
                u -= TAU;
            }
            while pu - u > PI {
                u += TAU;
            }
        }
        u
    };
    match surface {
        Surface::Cylinder(c) => {
            let l = c.frame().to_local(pt);
            Ok(Point2::new(unwrap(l.y.atan2(l.x)), l.z))
        }
        Surface::Cone(c) => {
            let l = c.frame().to_local(pt);
            Ok(Point2::new(unwrap(l.y.atan2(l.x)), l.z))
        }
        Surface::Sphere(s) => {
            let l = s.frame().to_local(pt) / s.radius();
            Ok(Point2::new(
                unwrap(l.y.atan2(l.x)),
                l.z.clamp(-1.0, 1.0).asin(),
            ))
        }
        Surface::Torus(t) => {
            let (maj, _) = t.radii();
            let l = t.frame().to_local(pt);
            let u = unwrap(l.y.atan2(l.x));
            let v = l.z.atan2(l.x.hypot(l.y) - maj);
            Ok(Point2::new(u, v))
        }
        _ => Err(Error::unimplemented(
            "analytic UV projection requires analytic surface",
        )),
    }
}

fn fin_uv_samples(
    model: &Model,
    surface: &Surface,
    fin_id: FinId,
    traverse_fwd: bool,
    dedge: &DiscretizedEdge,
    mesh_verts: &[Point3],
    prev_u: &mut Option<f64>,
) -> Result<Vec<(Point2, usize)>> {
    let p = model.precision();
    let fg_opt = model.fin_geometry(fin_id)?;

    // Build `(vid, edge_t)` sequence along the fin's traversal direction (excluding final endpoint,
    // since the next fin in the closed loop starts at that exact endpoint!)
    let pairs: Vec<(usize, f64)> = match dedge {
        DiscretizedEdge::Bounded { verts, params, .. } => {
            let n = verts.len();
            if traverse_fwd {
                (0..n - 1).map(|i| (verts[i], params[i])).collect()
            } else {
                (1..n).rev().map(|i| (verts[i], params[i])).collect()
            }
        }
        DiscretizedEdge::Ring { verts, params, .. } => {
            let m = verts.len();
            if traverse_fwd {
                (0..m).map(|i| (verts[i], params[i])).collect()
            } else {
                let mut v = Vec::with_capacity(m);
                v.push((verts[0], params[m]));
                for i in (1..m).rev() {
                    v.push((verts[i], params[i]));
                }
                v
            }
        }
    };

    // Optional fallback UV curve for untrimmed `BSurface` boundary edges lacking `FinGeometry`
    let mut bsurf_fallback_uv: Option<(BCurve, bool)> = None;
    if fg_opt.is_none()
        && let Surface::BSurface(bs) = surface
    {
        let fin = model.fin(fin_id)?;
        let edge = model.edge(fin.edge)?;
        if let (Some(cid), Some(a), Some(b)) = (edge.curve, edge.start, edge.end) {
            let c3 = match model.geom().curve(cid)? {
                Curve::BCurve(c) => c.clone(),
                Curve::Line(_) => {
                    let pa = model.vertex(a)?.point;
                    let pb = model.vertex(b)?.point;
                    BCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![pa, pb], None)?
                }
                _ => {
                    return Err(Error::unimplemented(
                        "analytic edge on BSurface without FinGeometry",
                    ));
                }
            };
            let (ur, vr) = bs.ranges();
            let iso_candidates = [
                (
                    bs.iso_curve(false, vr.lo)?,
                    Point2::new(ur.lo, vr.lo),
                    Point2::new(ur.hi, vr.lo),
                ),
                (
                    bs.iso_curve(true, ur.hi)?,
                    Point2::new(ur.hi, vr.lo),
                    Point2::new(ur.hi, vr.hi),
                ),
                (
                    bs.iso_curve(false, vr.hi)?,
                    Point2::new(ur.lo, vr.hi),
                    Point2::new(ur.hi, vr.hi),
                ),
                (
                    bs.iso_curve(true, ur.lo)?,
                    Point2::new(ur.lo, vr.lo),
                    Point2::new(ur.lo, vr.hi),
                ),
            ];
            let p_start = c3.eval(c3.range().lo).point;
            let p_end = c3.eval(c3.range().hi).point;
            let p_mid = c3.eval(0.5 * (c3.range().lo + c3.range().hi)).point;
            for (iso, uv0, uv1) in iso_candidates {
                let ir = iso.range();
                let q0 = iso.eval(ir.lo).point;
                let q1 = iso.eval(ir.hi).point;
                let qm = iso.eval(0.5 * (ir.lo + ir.hi)).point;
                if p_start.distance(q0) <= p.default_local() * 4.0
                    && p_end.distance(q1) <= p.default_local() * 4.0
                    && p_mid.distance(qm) <= p.default_local() * 16.0
                {
                    let uv_c = BCurve::new(
                        1,
                        vec![0.0, 0.0, 1.0, 1.0],
                        vec![
                            Point3::new(uv0.x, uv0.y, 0.0),
                            Point3::new(uv1.x, uv1.y, 0.0),
                        ],
                        None,
                    )?;
                    bsurf_fallback_uv = Some((uv_c, false));
                    break;
                }
                if p_start.distance(q1) <= p.default_local() * 4.0
                    && p_end.distance(q0) <= p.default_local() * 4.0
                    && p_mid.distance(qm) <= p.default_local() * 16.0
                {
                    let uv_c = BCurve::new(
                        1,
                        vec![0.0, 0.0, 1.0, 1.0],
                        vec![
                            Point3::new(uv1.x, uv1.y, 0.0),
                            Point3::new(uv0.x, uv0.y, 0.0),
                        ],
                        None,
                    )?;
                    bsurf_fallback_uv = Some((uv_c, false));
                    break;
                }
            }
        }
    }

    let mut out = Vec::with_capacity(pairs.len());
    for (vid, t) in pairs {
        let uv = if let Some(fg) = &fg_opt {
            let er = fg.edge_range;
            let pr = fg.pcurve.range();
            let frac = if (er.hi - er.lo).abs() > 0.0 {
                ((t - er.lo) / (er.hi - er.lo)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let pt3 = fg.pcurve.eval(pr.lo + (pr.hi - pr.lo) * frac).point;
            let mut u = pt3.x;
            if matches!(
                surface,
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
            ) && let Some(pu) = *prev_u
            {
                while u - pu > PI + 0.5 {
                    u -= TAU;
                }
                while pu - u > PI + 0.5 {
                    u += TAU;
                }
            }
            *prev_u = Some(u);
            Point2::new(u, pt3.y)
        } else if let Some((uv_c, _)) = &bsurf_fallback_uv {
            let er = match dedge {
                DiscretizedEdge::Bounded { params, .. } | DiscretizedEdge::Ring { params, .. } => {
                    ParamRange::bounded(params[0], *params.last().unwrap_or(&1.0))
                }
            };
            let frac = ((t - er.lo) / (er.hi - er.lo)).clamp(0.0, 1.0);
            let q = uv_c.eval(frac).point;
            Point2::new(q.x, q.y)
        } else {
            let q = project_uv_analytic(surface, mesh_verts[vid], *prev_u)?;
            *prev_u = Some(q.x);
            q
        };
        out.push((uv, vid));
    }
    Ok(out)
}

fn lawson_improve_interior(
    tris: &mut [[usize; 3]],
    local_uv: &[Point2],
    locked_edges: &BTreeSet<(usize, usize)>,
    scale_u: f64,
    scale_v: f64,
    p: &Precision,
) {
    let norm_pt = |idx: usize| Point2::new(local_uv[idx].x * scale_u, local_uv[idx].y * scale_v);
    let is_locked = |a: usize, b: usize| locked_edges.contains(&(a.min(b), a.max(b)));

    for _pass in 0..8 {
        let mut flipped_any = false;
        let nt = tris.len();
        for i in 0..nt {
            for e_i in 0..3 {
                let a = tris[i][e_i];
                let b = tris[i][(e_i + 1) % 3];
                let c = tris[i][(e_i + 2) % 3];
                if is_locked(a, b) {
                    continue;
                }
                // Find twin triangle sharing directed edge `b -> a`
                let mut twin = None;
                for (j, tj) in tris.iter().enumerate().skip(i + 1) {
                    for e_j in 0..3 {
                        if tj[e_j] == b && tj[(e_j + 1) % 3] == a {
                            twin = Some((j, tj[(e_j + 2) % 3]));
                            break;
                        }
                    }
                    if twin.is_some() {
                        break;
                    }
                }
                let Some((j, d)) = twin else {
                    continue;
                };
                if c == d {
                    continue;
                }
                let (pa, pb, pc, pd) = (norm_pt(a), norm_pt(b), norm_pt(c), norm_pt(d));
                // Check convex quad (`(c, d, b)` and `(d, c, a)` both strictly CCW)
                let area_cdb = (pd.x - pc.x) * (pb.y - pc.y) - (pd.y - pc.y) * (pb.x - pc.x);
                let area_dca = (pc.x - pd.x) * (pa.y - pd.y) - (pc.y - pd.y) * (pa.x - pd.x);
                if area_cdb <= p.solver() || area_dca <= p.solver() {
                    continue;
                }
                // Flip if new diagonal `|c - d|` is strictly shorter than `|a - b|` in normalized metric
                let len_ab = (pb.x - pa.x).powi(2) + (pb.y - pa.y).powi(2);
                let len_cd = (pd.x - pc.x).powi(2) + (pd.y - pc.y).powi(2);
                if len_cd < len_ab * 0.99 {
                    tris[i] = [c, d, b];
                    tris[j] = [d, c, a];
                    flipped_any = true;
                    break;
                }
            }
        }
        if !flipped_any {
            break;
        }
    }
}

fn tessellate_closed_loopless(
    surface: &Surface,
    same_as_surf: bool,
    chord: f64,
    p: &Precision,
    mesh: &mut Tessellation,
) -> Result<()> {
    let budget = chord * 0.45;
    match surface {
        Surface::Sphere(sph) => {
            let h = surface_second_deriv_bounds(
                surface,
                ParamRange::FULL_TURN,
                ParamRange::bounded(-FRAC_PI_2, FRAC_PI_2),
            )?;
            let (mut nu, mut nv) = (12usize, 6usize);
            while taylor_patch_bound(h, (TAU / nu as f64).next_up(), (PI / nv as f64).next_up())
                > budget
            {
                nu = nu.checked_mul(2).ok_or_else(|| {
                    Error::new(ErrorCode::CapacityExceeded, "sphere mesh overflow")
                })?;
                nv = nv.checked_mul(2).ok_or_else(|| {
                    Error::new(ErrorCode::CapacityExceeded, "sphere mesh overflow")
                })?;
                if (nu as u128) * (nv as u128) > 1_000_000 {
                    return Err(Error::new(
                        ErrorCode::CapacityExceeded,
                        "sphere tessellation exceeded vertex budget",
                    ));
                }
            }
            let du = (TAU / nu as f64).next_up();
            let dv = (PI / nv as f64).next_up();
            mesh.interpolation_bound = mesh.interpolation_bound.max(taylor_patch_bound(h, du, dv));

            let (ps, es) = eval_surface_point(surface, 0.0, -FRAC_PI_2, p)?;
            let (pn, en) = eval_surface_point(surface, 0.0, FRAC_PI_2, p)?;
            mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(es).max(en);
            let v_south = mesh.vertices.len();
            mesh.vertices.push(ps);
            let v_north = mesh.vertices.len();
            mesh.vertices.push(pn);
            let _ = sph;

            let mut rings: Vec<Vec<usize>> = Vec::with_capacity(nv - 1);
            for j in 1..nv {
                let v = -FRAC_PI_2 + PI * (j as f64 / nv as f64);
                let mut ring = Vec::with_capacity(nu);
                for i in 0..nu {
                    let u = TAU * (i as f64 / nu as f64);
                    let (pt, err) = eval_surface_point(surface, u, v, p)?;
                    mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err);
                    let idx = mesh.vertices.len();
                    mesh.vertices.push(pt);
                    ring.push(idx);
                }
                rings.push(ring);
            }

            let mut push_tri = |mut tri: [usize; 3]| {
                if !same_as_surf {
                    tri.swap(1, 2);
                }
                mesh.triangles.push(tri);
            };

            for i in 0..nu {
                let i1 = (i + 1) % nu;
                push_tri([v_south, rings[0][i1], rings[0][i]]);
                push_tri([v_north, rings[nv - 2][i], rings[nv - 2][i1]]);
            }
            for r in 0..rings.len() - 1 {
                for i in 0..nu {
                    let i1 = (i + 1) % nu;
                    let a = rings[r][i];
                    let b = rings[r][i1];
                    let c = rings[r + 1][i1];
                    let d = rings[r + 1][i];
                    push_tri([a, b, c]);
                    push_tri([a, c, d]);
                }
            }
            Ok(())
        }
        Surface::Torus(_) => {
            let h =
                surface_second_deriv_bounds(surface, ParamRange::FULL_TURN, ParamRange::FULL_TURN)?;
            let (mut nu, mut nv) = (12usize, 8usize);
            loop {
                let du = (TAU / nu as f64).next_up();
                let dv = (TAU / nv as f64).next_up();
                if taylor_patch_bound(h, du, dv) <= budget {
                    mesh.interpolation_bound =
                        mesh.interpolation_bound.max(taylor_patch_bound(h, du, dv));
                    break;
                }
                if h[0] * du * du >= h[1] * dv * dv {
                    nu = nu.checked_mul(2).ok_or_else(|| {
                        Error::new(ErrorCode::CapacityExceeded, "torus mesh overflow")
                    })?;
                } else {
                    nv = nv.checked_mul(2).ok_or_else(|| {
                        Error::new(ErrorCode::CapacityExceeded, "torus mesh overflow")
                    })?;
                }
                if (nu as u128) * (nv as u128) > 1_000_000 {
                    return Err(Error::new(
                        ErrorCode::CapacityExceeded,
                        "torus tessellation exceeded vertex budget",
                    ));
                }
            }

            let mut grid = vec![vec![0usize; nv]; nu];
            for (i, row) in grid.iter_mut().enumerate() {
                let u = TAU * (i as f64 / nu as f64);
                for (j, cell) in row.iter_mut().enumerate() {
                    let v = TAU * (j as f64 / nv as f64);
                    let (pt, err) = eval_surface_point(surface, u, v, p)?;
                    mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err);
                    let idx = mesh.vertices.len();
                    mesh.vertices.push(pt);
                    *cell = idx;
                }
            }

            for i in 0..nu {
                let i1 = (i + 1) % nu;
                for j in 0..nv {
                    let j1 = (j + 1) % nv;
                    let mut t1 = [grid[i][j], grid[i1][j], grid[i1][j1]];
                    let mut t2 = [grid[i][j], grid[i1][j1], grid[i][j1]];
                    if !same_as_surf {
                        t1.swap(1, 2);
                        t2.swap(1, 2);
                    }
                    mesh.triangles.push(t1);
                    mesh.triangles.push(t2);
                }
            }
            Ok(())
        }
        _ => Err(Error::unimplemented(
            "loop-less tessellation supports closed Sphere and Torus surfaces",
        )),
    }
}

/// Stitch two coaxial periodic rings `lower` and `upper` (both ordered in the SAME angular
/// direction around `[0, TAU)`, where `lower` runs in Loop 0's outward-CCW direction and
/// `upper` is the reverse of Loop 1's outward-CCW direction!).
fn stitch_periodic_rings(lower: &[usize], upper: &[usize], tris: &mut Vec<[usize; 3]>) {
    let n0 = lower.len();
    let n1 = upper.len();
    let (mut i, mut j) = (0usize, 0usize);
    while i < n0 || j < n1 {
        let take_lower = if i == n0 {
            false
        } else if j == n1 {
            true
        } else {
            (i + 1) * n1 <= (j + 1) * n0
        };
        if take_lower {
            let i_next = (i + 1) % n0;
            tris.push([lower[i], lower[i_next], upper[j % n1]]);
            i += 1;
        } else {
            let j_next = (j + 1) % n1;
            tris.push([lower[i % n0], upper[j_next], upper[j % n1]]);
            j += 1;
        }
    }
}

/// A cylindrical wall can terminate in a sequence of arcs, axial steps or
/// oblique sections. Each boundary winds once around the axis and has no
/// enclosed area on its own in the unwrapped chart. Join the *existing* edge
/// samples in angular order. A valid strip uses every boundary segment exactly
/// once and the two copies of the seam have the same pair of mesh indices.
fn stitch_cylinder_band(
    mut lower: Vec<(Point2, usize)>,
    mut upper: Vec<(Point2, usize)>,
    surface: &Surface,
    same_as_surf: bool,
    chord: f64,
    p: &Precision,
    mesh: &mut Tessellation,
) -> Result<()> {
    // Lower runs in increasing u. Reflect v for an inward-facing cylinder so
    // that positive UV orientation always agrees with the material boundary.
    let mut residual = 0.0_f64;
    for (uv, id) in lower.iter_mut().chain(&mut upper) {
        let (pt, err) = eval_surface_point(surface, uv.x, uv.y, p)?;
        residual = residual.max((pt.distance(mesh.vertices[*id]) + err).next_up());
        if !same_as_surf {
            uv.y = -uv.y;
        }
    }
    upper.reverse();
    // Start inside a run of arcs, away from vertical notches. Choosing the
    // original first fin could force the seam to coincide with an axial edge.
    let margin = |row: &[(Point2, usize)], i: usize| {
        let n = row.len();
        let prev = row[(i + n - 1) % n].0.x - if i == 0 { TAU } else { 0.0 };
        let next = row[(i + 1) % n].0.x + if i + 1 == n { TAU } else { 0.0 };
        (row[i].0.x - prev).min(next - row[i].0.x)
    };
    let k = (0..lower.len())
        .max_by(|&i, &j| margin(&lower, i).total_cmp(&margin(&lower, j)))
        .ok_or_else(|| Error::degenerate("empty lower cylinder boundary"))?;
    for (uv, _) in &mut lower[..k] {
        uv.x += TAU;
    }
    lower.rotate_left(k);
    let start = lower[0].0.x;
    let shift = |u: f64| ((start - u) / TAU).round() * TAU;
    let angular_distance = |u: f64| (u + shift(u) - start).abs();
    let seam = (0..upper.len())
        .filter(|&i| {
            (Interval::point(margin(&upper, i)) - Interval::point(p.angular())).sign()
                == Some(Sign::Positive)
        })
        .min_by(|&i, &j| angular_distance(upper[i].0.x).total_cmp(&angular_distance(upper[j].0.x)))
        .ok_or_else(|| Error::unsupported("no interior cylinder seam"))?;
    let delta = shift(upper[seam].0.x);
    for (k, (uv, _)) in upper.iter_mut().enumerate() {
        uv.x += delta + if k < seam { TAU } else { 0.0 };
    }
    upper.rotate_left(seam);
    for row in [&mut lower, &mut upper] {
        let (first, id) = row[0];
        row.push((Point2::new(first.x + TAU, first.y), id));
    }
    // On a cylinder only the angular second derivative is nonzero. Bound
    // every triangle by its actual span, including mismatched seam angles.
    let h = surface_second_deriv_bounds(surface, ParamRange::FULL_TURN, ParamRange::FULL_TURN)?;
    // A greedy merge alone can strand a vertical step directly above a vertex
    // on the other row. Each state is a possible connecting edge (i, j).
    // Backtrack on failed diagonals and never revisit a rejected state.
    let mut path = Vec::with_capacity(lower.len() + upper.len());
    let mut rejected = BTreeSet::new();
    let (mut i, mut j) = (0, 0);
    while i + 1 < lower.len() || j + 1 < upper.len() {
        let (a, ia) = lower[i];
        let (b, ib) = upper[j];
        let candidate = |&(c, ic): &(Point2, usize), next| {
            if rejected.contains(&next) || orient2d(a, c, b) != Some(Sign::Positive) {
                return None;
            }
            let du = (a.x.max(b.x).max(c.x) - a.x.min(b.x).min(c.x)).next_up();
            let bound = (taylor_patch_bound(h, du, 0.0) + residual).next_up();
            (bound <= chord).then_some((c.x, next, [ia, ic, ib], bound))
        };
        let step = [
            lower.get(i + 1).and_then(|q| candidate(q, (i + 1, j))),
            upper.get(j + 1).and_then(|q| candidate(q, (i, j + 1))),
        ]
        .into_iter()
        .flatten()
        .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, next, tri, bound)) = step {
            path.push(((i, j), tri, bound));
            (i, j) = next;
        } else {
            rejected.insert((i, j));
            if rejected.len() > 64 * (lower.len() + upper.len()) {
                return Err(Error::new(
                    ErrorCode::CapacityExceeded,
                    "cylinder strip search budget exceeded",
                ));
            }
            (i, j) = path
                .pop()
                .ok_or_else(|| {
                    Error::unsupported("no positive cylinder strip within the chord budget")
                })?
                .0;
        }
    }
    for (_, triangle, bound) in path {
        mesh.interpolation_bound = mesh.interpolation_bound.max(bound);
        mesh.triangles.push(triangle);
    }
    Ok(())
}

fn tessellate_periodic_ring_band(
    model: &Model,
    face_id: FaceId,
    surface: &Surface,
    out: bool,
    chord: f64,
    edge_map: &BTreeMap<EdgeId, DiscretizedEdge>,
    mesh: &mut Tessellation,
) -> Result<bool> {
    if !matches!(
        surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return Ok(false);
    }
    let p = model.precision();
    let face = model.face(face_id)?;
    if face.loops.is_empty() || face.loops.len() > 2 {
        return Ok(false);
    }

    struct RingLoopInfo {
        /// Outward-CCW ordered mesh vertex indices around the ring.
        ccw_verts: Vec<usize>,
        /// `(u, v)` at `ccw_verts[0]` and `ccw_verts[1]`.
        u0: f64,
        du_sign: f64,
        v_const: f64,
    }

    let mut rings_info = Vec::with_capacity(face.loops.len());
    let cylinder_band = matches!(surface, Surface::Cylinder(_)) && face.loops.len() == 2;
    let mut cylinder_rows = Vec::new();
    for &lid in &face.loops {
        let mut fins = model.loop_(lid)?.fins.clone();
        if !cylinder_band && fins.len() != 1 {
            return Ok(false);
        }
        if !out {
            fins.reverse();
        }
        let mut prev_u = None;
        let mut samples = Vec::new();
        for fin_id in fins {
            let fin = model.fin(fin_id)?;
            let dedge = edge_map
                .get(&fin.edge)
                .ok_or_else(|| Error::internal("missing discretized edge"))?;
            if !cylinder_band && !matches!(dedge, DiscretizedEdge::Ring { .. }) {
                return Ok(false);
            }
            samples.extend(fin_uv_samples(
                model,
                surface,
                fin_id,
                (fin.sense == Sense::Positive) == out,
                dedge,
                &mesh.vertices,
                &mut prev_u,
            )?);
        }
        if samples.len() < 4 {
            return Ok(false);
        }
        // Each successive sample is unwrapped relative to its predecessor.
        // A single winding leaves the last sample within half a turn of u0 ± τ.
        let span =
            Interval::point(samples[samples.len() - 1].0.x) - Interval::point(samples[0].0.x);
        let winding = if (span - Interval::point(PI)).sign() == Some(Sign::Positive)
            && (span - Interval::point(3.0 * PI)).sign() == Some(Sign::Negative)
        {
            1.0
        } else if (span + Interval::point(PI)).sign() == Some(Sign::Negative)
            && (span + Interval::point(3.0 * PI)).sign() == Some(Sign::Positive)
        {
            -1.0
        } else {
            return Ok(false);
        };
        if cylinder_band {
            cylinder_rows.push((winding, samples));
            continue;
        }
        let v_first = samples[0].0.y;
        if samples.iter().any(|(uv, _)| {
            let mut dv = uv.y - v_first;
            if matches!(surface, Surface::Torus(_)) {
                dv -= (dv / TAU).round() * TAU;
            }
            dv.abs() > p.default_local() * 16.0
        }) {
            return Ok(false);
        }
        rings_info.push(RingLoopInfo {
            ccw_verts: samples.iter().map(|s| s.1).collect(),
            u0: samples[0].0.x,
            du_sign: winding,
            v_const: v_first,
        });
    }

    let same_as_surf = (face.sense == Sense::Positive) == out;
    if cylinder_band {
        let mut rows = cylinder_rows.into_iter();
        let (Some((wa, a)), Some((wb, b))) = (rows.next(), rows.next()) else {
            return Err(Error::internal("missing cylinder boundary"));
        };
        let (lower, upper) = match (Interval::point(wa).sign(), Interval::point(wb).sign()) {
            (Some(Sign::Positive), Some(Sign::Negative)) => (a, b),
            (Some(Sign::Negative), Some(Sign::Positive)) => (b, a),
            _ => {
                return Err(Error::degenerate(
                    "cylindrical band windings must be opposite",
                ));
            }
        };
        stitch_cylinder_band(lower, upper, surface, same_as_surf, chord, p, mesh)?;
        return Ok(true);
    }

    let budget = chord * 0.45;
    if rings_info.len() == 2 {
        // Opposite angular directions required for a valid band
        if rings_info[0].du_sign * rings_info[1].du_sign > 0.0 {
            return Ok(false);
        }
        if matches!(surface, Surface::Torus(_)) {
            // On a torus both parameters wrap. The first loop's winding and
            // the face sense determine which of the two v intervals is material.
            let v0 = rings_info[0].v_const;
            let dir = if same_as_surf {
                rings_info[0].du_sign
            } else {
                -rings_info[0].du_sign
            };
            let span = ((rings_info[1].v_const - v0) * dir).rem_euclid(TAU);
            rings_info[1].v_const = v0 + dir * span;
        }
        let r0 = &rings_info[0];
        let r1 = &rings_info[1];
        let v_lo = r0.v_const.min(r1.v_const);
        let v_hi = r0.v_const.max(r1.v_const);
        if v_hi - v_lo <= p.linear() {
            return Ok(false);
        }
        let h = surface_second_deriv_bounds(
            surface,
            ParamRange::FULL_TURN,
            ParamRange::bounded(v_lo, v_hi),
        )?;
        let mut nu = r0.ccw_verts.len().max(r1.ccw_verts.len());
        while taylor_patch_bound([h[0], 0.0, 0.0], (TAU / nu as f64).next_up(), 0.0) > budget * 0.6
        {
            nu = nu.checked_mul(2).ok_or_else(|| {
                Error::new(
                    ErrorCode::CapacityExceeded,
                    "band angular subdivision overflow",
                )
            })?;
        }
        let du = (TAU / nu as f64).next_up();
        let mut nv = if r0.ccw_verts.len() != nu || r1.ccw_verts.len() != nu {
            2usize
        } else {
            1usize
        };
        while taylor_patch_bound([0.0, h[1], h[2]], du, ((v_hi - v_lo) / nv as f64).next_up())
            > budget * 0.35
        {
            nv = nv.checked_mul(2).ok_or_else(|| {
                Error::new(
                    ErrorCode::CapacityExceeded,
                    "band axial subdivision overflow",
                )
            })?;
            if (nu as u128) * (nv as u128) > 1_000_000 {
                return Err(Error::new(
                    ErrorCode::CapacityExceeded,
                    "band tessellation exceeded vertex budget",
                ));
            }
        }
        mesh.interpolation_bound = mesh.interpolation_bound.max(taylor_patch_bound(
            h,
            du,
            ((v_hi - v_lo) / nv as f64).next_up(),
        ));

        // Align `upper` (reverse of `r1.ccw_verts`, so it steps in the same `du_sign` as `r0`)
        // cyclically so `upper[0]` is closest in 3D/angle to `r0.ccw_verts[0]`!
        let mut upper_aligned: Vec<usize> = Vec::with_capacity(r1.ccw_verts.len());
        upper_aligned.push(r1.ccw_verts[0]);
        for k in (1..r1.ccw_verts.len()).rev() {
            upper_aligned.push(r1.ccw_verts[k]);
        }
        // Cyclically shift `upper_aligned` so index `0` minimizes distance to `r0.ccw_verts[0]`
        let p_ref = mesh.vertices[r0.ccw_verts[0]];
        let mut best_shift = 0usize;
        let mut best_dist = f64::INFINITY;
        for (idx, &vid) in upper_aligned.iter().enumerate() {
            let d = mesh.vertices[vid].distance(p_ref);
            if d < best_dist {
                best_dist = d;
                best_shift = idx;
            }
        }
        upper_aligned.rotate_left(best_shift);

        let mut prev_ring = r0.ccw_verts.clone();
        for step in 1..nv {
            let v = r0.v_const + (r1.v_const - r0.v_const) * (step as f64 / nv as f64);
            let mut mid_ring = Vec::with_capacity(nu);
            for k in 0..nu {
                let u = r0.u0 + r0.du_sign * TAU * (k as f64 / nu as f64);
                let (pt, err) = eval_surface_point(surface, u, v, p)?;
                mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err);
                let idx = mesh.vertices.len();
                mesh.vertices.push(pt);
                mid_ring.push(idx);
            }
            stitch_periodic_rings(&prev_ring, &mid_ring, &mut mesh.triangles);
            prev_ring = mid_ring;
        }
        stitch_periodic_rings(&prev_ring, &upper_aligned, &mut mesh.triangles);
        return Ok(true);
    }

    // 1-ring periodic cap (e.g. pointed Cone with apex at `r(v_apex) == 0`, or spherical cap with pole!)
    let r0 = &rings_info[0];
    let v_pole = match surface {
        Surface::Cone(cone) => {
            let (rad0, alpha) = cone.shape();
            -rad0 / alpha.tan()
        }
        Surface::Sphere(_) => {
            let same_as_surf = (face.sense == Sense::Positive) == out;
            let eff_sign = if same_as_surf { 1.0 } else { -1.0 };
            if r0.du_sign * eff_sign > 0.0 {
                FRAC_PI_2
            } else {
                -FRAC_PI_2
            }
        }
        _ => return Ok(false),
    };

    let v_lo = r0.v_const.min(v_pole);
    let v_hi = r0.v_const.max(v_pole);
    let h = surface_second_deriv_bounds(
        surface,
        ParamRange::FULL_TURN,
        ParamRange::bounded(v_lo, v_hi),
    )?;
    let mut nu = r0.ccw_verts.len();
    while taylor_patch_bound([h[0], 0.0, 0.0], (TAU / nu as f64).next_up(), 0.0) > budget * 0.6 {
        nu = nu.checked_mul(2).ok_or_else(|| {
            Error::new(
                ErrorCode::CapacityExceeded,
                "cap angular subdivision overflow",
            )
        })?;
    }
    let du = (TAU / nu as f64).next_up();
    let mut nv = if nu != r0.ccw_verts.len() {
        2usize
    } else {
        1usize
    };
    while taylor_patch_bound([0.0, h[1], h[2]], du, ((v_hi - v_lo) / nv as f64).next_up())
        > budget * 0.35
    {
        nv = nv.checked_mul(2).ok_or_else(|| {
            Error::new(
                ErrorCode::CapacityExceeded,
                "cap axial subdivision overflow",
            )
        })?;
        if (nu as u128) * (nv as u128) > 1_000_000 {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "cap tessellation exceeded vertex budget",
            ));
        }
    }
    mesh.interpolation_bound = mesh.interpolation_bound.max(taylor_patch_bound(
        h,
        du,
        ((v_hi - v_lo) / nv as f64).next_up(),
    ));

    let mut prev_ring = r0.ccw_verts.clone();
    for step in 1..nv {
        let v = r0.v_const + (v_pole - r0.v_const) * (step as f64 / nv as f64);
        let mut mid_ring = Vec::with_capacity(nu);
        for k in 0..nu {
            let u = r0.u0 + r0.du_sign * TAU * (k as f64 / nu as f64);
            let (pt, err) = eval_surface_point(surface, u, v, p)?;
            mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err);
            let idx = mesh.vertices.len();
            mesh.vertices.push(pt);
            mid_ring.push(idx);
        }
        stitch_periodic_rings(&prev_ring, &mid_ring, &mut mesh.triangles);
        prev_ring = mid_ring;
    }

    let (pole_pt, pole_err) = eval_surface_point(surface, 0.0, v_pole, p)?;
    mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(pole_err);
    let v_apex = mesh.vertices.len();
    mesh.vertices.push(pole_pt);
    for k in 0..prev_ring.len() {
        let k1 = (k + 1) % prev_ring.len();
        mesh.triangles.push([prev_ring[k], prev_ring[k1], v_apex]);
    }
    Ok(true)
}

fn tessellate_planar_face(
    model: &Model,
    face_id: FaceId,
    plane: &Plane,
    out: bool,
    same_as_surf: bool,
    edge_map: &BTreeMap<EdgeId, DiscretizedEdge>,
    mesh: &mut Tessellation,
) -> Result<()> {
    let p = model.precision();
    let face = model.face(face_id)?;
    let origin = plane.frame().origin();
    let e_x = plane.frame().x();
    let e_y = if same_as_surf {
        plane.frame().y()
    } else {
        -plane.frame().y()
    };

    let mut outers: Vec<Vec<(Point2, usize)>> = Vec::new();
    let mut holes: Vec<Vec<(Point2, usize)>> = Vec::new();
    let mut local_bound = p.default_local();

    for &lid in &face.loops {
        let mut fins = model.loop_(lid)?.fins.clone();
        if !out {
            fins.reverse();
        }
        let mut loop_poly: Vec<(Point2, usize)> = Vec::new();
        for fin_id in fins {
            let fin = model.fin(fin_id)?;
            let dedge = edge_map
                .get(&fin.edge)
                .ok_or_else(|| Error::internal("missing discretized edge"))?;
            let traverse_fwd = (fin.sense == Sense::Positive) == out;
            let vids: Vec<usize> = match dedge {
                DiscretizedEdge::Bounded { verts, bound, .. } => {
                    local_bound = local_bound.max(*bound);
                    let n = verts.len();
                    if traverse_fwd {
                        verts[..n - 1].to_vec()
                    } else {
                        verts[1..].iter().rev().copied().collect()
                    }
                }
                DiscretizedEdge::Ring { verts, bound, .. } => {
                    local_bound = local_bound.max(*bound);
                    if traverse_fwd {
                        verts.clone()
                    } else {
                        let mut v = Vec::with_capacity(verts.len());
                        v.push(verts[0]);
                        v.extend(verts[1..].iter().rev().copied());
                        v
                    }
                }
            };
            for vid in vids {
                let pt = mesh.vertices[vid];
                let d = plane_vertex_displacement_bound(plane, pt)?;
                mesh.interpolation_bound =
                    mesh.interpolation_bound.max((d + local_bound).next_up());
                let rel = pt - origin;
                loop_poly.push((Point2::new(rel.dot(e_x), rel.dot(e_y)), vid));
            }
        }
        if loop_poly.len() < 3 {
            return Err(Error::degenerate(
                "planar loop has fewer than 3 mesh vertices",
            ));
        }
        let pts2: Vec<Point2> = loop_poly.iter().map(|x| x.0).collect();
        if signed_area_2d(&pts2) >= 0.0 {
            outers.push(loop_poly);
        } else {
            holes.push(loop_poly);
        }
    }

    if outers.is_empty() {
        return Err(Error::degenerate("planar face has no positive outer loop"));
    }

    // Group each hole with the smallest-area containing outer polygon
    let outer_pts: Vec<(usize, f64, Vec<Point2>)> = outers
        .iter()
        .enumerate()
        .map(|(idx, lp)| {
            let pts: Vec<Point2> = lp.iter().map(|x| x.0).collect();
            (idx, signed_area_2d(&pts), pts)
        })
        .collect();
    let mut grouped_holes: Vec<Vec<Vec<(Point2, usize)>>> = vec![Vec::new(); outers.len()];
    for hole in holes {
        let test_pt = hole[0].0;
        let mut owner = 0usize;
        let mut best_area = f64::INFINITY;
        for (idx, area, pts) in &outer_pts {
            if point_in_polygon_2d(test_pt, pts) && *area < best_area {
                best_area = *area;
                owner = *idx;
            }
        }
        grouped_holes[owner].push(hole);
    }

    for (outer, inner_holes) in outers.into_iter().zip(grouped_holes) {
        let tris = triangulate_polygon_with_holes(outer, inner_holes, p)?;
        mesh.triangles.extend(tris);
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn tessellate_trimmed_curved_face(
    model: &Model,
    face_id: FaceId,
    surface: &Surface,
    out: bool,
    same_as_surf: bool,
    chord: f64,
    edge_map: &BTreeMap<EdgeId, DiscretizedEdge>,
    mesh: &mut Tessellation,
) -> Result<()> {
    let p = model.precision();
    let face = model.face(face_id)?;

    if face.loops.is_empty() {
        return tessellate_closed_loopless(surface, same_as_surf, chord, p, mesh);
    }

    // A translated circular arc has constant v along each cap. Projecting
    // samples independently can turn roundoff in v into tiny ears spanning
    // most of the arc. Use the exact generating parameters when available.
    if let Surface::Cylinder(c) = surface
        && let [lid] = face.loops[..]
        && model.loop_(lid)?.fins.len() == 4
    {
        let profile = Curve::Circle(gensolid_geom::Circle::new(*c.frame(), c.radius(), p)?);
        match swept::tessellate(model, face_id, &profile, c.frame().z(), out, edge_map, mesh) {
            Ok(()) => return Ok(()),
            Err(e) if e.code() == ErrorCode::Unsupported => {}
            Err(e) => return Err(e),
        }
    }

    if torus::band(model, face_id, surface, out, chord, edge_map, mesh)?
        || tessellate_periodic_ring_band(model, face_id, surface, out, chord, edge_map, mesh)?
    {
        for &lid in &face.loops {
            for &fin_id in &model.loop_(lid)?.fins {
                if let Some(de) = edge_map.get(&model.fin(fin_id)?.edge) {
                    let b = match de {
                        DiscretizedEdge::Bounded { bound, .. }
                        | DiscretizedEdge::Ring { bound, .. } => *bound,
                    };
                    mesh.interpolation_bound = mesh.interpolation_bound.max(b);
                }
            }
        }
        return Ok(());
    }

    // Build 2D `(u_eff, v_eff)` loops where `u_eff = u`, `v_eff = if same_as_surf { v } else { -v }`,
    // so outer loops are always CCW (`area > 0`) and every CCW local triangle is outward-oriented!
    let v_flip = if same_as_surf { 1.0 } else { -1.0 };

    // Local node table: `(u_eff, v_eff)` -> `mesh_vid`
    let mut local_uv: Vec<Point2> = Vec::new();
    let mut local_to_mesh: Vec<usize> = Vec::new();
    let mut outers_local: Vec<Vec<(Point2, usize)>> = Vec::new();
    let mut holes_local: Vec<Vec<(Point2, usize)>> = Vec::new();
    let mut locked_edges: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min_raw = f64::INFINITY;
    let mut v_max_raw = f64::NEG_INFINITY;

    for &lid in &face.loops {
        let mut fins = model.loop_(lid)?.fins.clone();
        if !out {
            fins.reverse();
        }
        let mut prev_u = None;
        let mut loop_nodes: Vec<(Point2, usize)> = Vec::new();
        for fin_id in fins {
            let fin = model.fin(fin_id)?;
            let dedge = edge_map
                .get(&fin.edge)
                .ok_or_else(|| Error::internal("missing discretized edge"))?;
            let eb = match dedge {
                DiscretizedEdge::Bounded { bound, .. } | DiscretizedEdge::Ring { bound, .. } => {
                    *bound
                }
            };
            mesh.interpolation_bound = mesh.interpolation_bound.max(eb);
            let traverse_fwd = (fin.sense == Sense::Positive) == out;
            let samples = fin_uv_samples(
                model,
                surface,
                fin_id,
                traverse_fwd,
                dedge,
                &mesh.vertices,
                &mut prev_u,
            )?;
            for (uv_raw, mvid) in samples {
                u_min = u_min.min(uv_raw.x);
                u_max = u_max.max(uv_raw.x);
                v_min_raw = v_min_raw.min(uv_raw.y);
                v_max_raw = v_max_raw.max(uv_raw.y);
                let eff = Point2::new(uv_raw.x, uv_raw.y * v_flip);
                let lidx = local_uv.len();
                local_uv.push(eff);
                local_to_mesh.push(mvid);
                loop_nodes.push((eff, lidx));
            }
        }
        if loop_nodes.len() < 3 {
            return Err(Error::degenerate(
                "curved face loop has fewer than 3 vertices",
            ));
        }
        for k in 0..loop_nodes.len() {
            let a = loop_nodes[k].1;
            let b = loop_nodes[(k + 1) % loop_nodes.len()].1;
            locked_edges.insert((a.min(b), a.max(b)));
        }
        let pts2: Vec<Point2> = loop_nodes.iter().map(|x| x.0).collect();
        if signed_area_2d(&pts2) >= 0.0 {
            outers_local.push(loop_nodes);
        } else {
            holes_local.push(loop_nodes);
        }
    }

    if outers_local.is_empty() {
        return Err(Error::degenerate(
            "trimmed curved face has no outer UV loop",
        ));
    }

    let u_range = ParamRange::bounded(u_min, u_max.max(u_min + p.solver()));
    let v_range = ParamRange::bounded(v_min_raw, v_max_raw.max(v_min_raw + p.solver()));
    let h = surface_second_deriv_bounds(surface, u_range, v_range)?;
    let budget = chord * 0.45;

    let width_u = (u_max - u_min).max(p.solver()).next_up();
    let width_v = (v_max_raw - v_min_raw).max(p.solver()).next_up();
    let (mut nu, mut nv) = (1usize, 1usize);
    loop {
        let du = (width_u / nu as f64).next_up();
        let dv = (width_v / nv as f64).next_up();
        if taylor_patch_bound(h, du, dv) <= budget {
            break;
        }
        if h[0] * du * du + h[2] * du * dv >= h[1] * dv * dv + h[2] * du * dv {
            nu = nu.checked_mul(2).ok_or_else(|| {
                Error::new(
                    ErrorCode::CapacityExceeded,
                    "trimmed UV subdivision overflow",
                )
            })?;
        } else {
            nv = nv.checked_mul(2).ok_or_else(|| {
                Error::new(
                    ErrorCode::CapacityExceeded,
                    "trimmed UV subdivision overflow",
                )
            })?;
        }
        if (nu as u128 + 1) * (nv as u128 + 1) > 250_000 {
            return Err(Error::new(
                ErrorCode::CapacityExceeded,
                "trimmed curved face exceeded mesh vertex budget",
            ));
        }
    }

    let target_du = width_u / (nu as f64);
    let target_dv = width_v / (nv as f64);
    let scale_u = 1.0 / target_du.max(p.solver());
    let scale_v = 1.0 / target_dv.max(p.solver());

    // Group holes per outer loop
    let outer_polys: Vec<(usize, f64, Vec<Point2>)> = outers_local
        .iter()
        .enumerate()
        .map(|(idx, lp)| {
            let pts: Vec<Point2> = lp.iter().map(|x| x.0).collect();
            (idx, signed_area_2d(&pts), pts)
        })
        .collect();
    let mut grouped_holes: Vec<Vec<Vec<(Point2, usize)>>> = vec![Vec::new(); outers_local.len()];
    for hole in holes_local {
        let test_pt = hole[0].0;
        let mut owner = 0usize;
        let mut best_area = f64::INFINITY;
        for (idx, area, pts) in outer_pts_slice(&outer_polys) {
            if point_in_polygon_2d(test_pt, pts) && *area < best_area {
                best_area = *area;
                owner = *idx;
            }
        }
        grouped_holes[owner].push(hole);
    }

    let boundary_seg_count = locked_edges.len();
    let boundary_segs: Vec<(Point2, Point2)> = locked_edges
        .iter()
        .map(|&(a, b)| (local_uv[a], local_uv[b]))
        .collect();
    let _ = boundary_seg_count;

    for (outer_idx, (outer, inner_holes)) in outers_local.into_iter().zip(grouped_holes).enumerate()
    {
        let outer_pts_only: Vec<Point2> = outer.iter().map(|x| x.0).collect();
        let hole_pts_only: Vec<Vec<Point2>> = inner_holes
            .iter()
            .map(|hl| hl.iter().map(|x| x.0).collect())
            .collect();

        // Record bridge diagonals in `locked_edges` by comparing edges before/after ear-clipping
        let mut local_tris = triangulate_polygon_with_holes(outer, inner_holes, p)?;
        // Also lock any duplicated bridge edge `(a, b)` that appears with same undirected pair in boundary
        lawson_improve_interior(
            &mut local_tris,
            &local_uv,
            &locked_edges,
            scale_u,
            scale_v,
            p,
        );

        // Insert interior UV grid Steiner points strictly inside the trimmed domain
        if nu > 1 || nv > 1 {
            let v_eff_min = (v_min_raw * v_flip).min(v_max_raw * v_flip);
            let v_eff_max = (v_min_raw * v_flip).max(v_max_raw * v_flip);
            for iu in 1..nu {
                let u_cand = u_min + (u_max - u_min) * (iu as f64 / nu as f64);
                for iv in 1..nv {
                    let v_cand = v_eff_min + (v_eff_max - v_eff_min) * (iv as f64 / nv as f64);
                    let cand = Point2::new(u_cand, v_cand);
                    if !point_in_polygon_2d(cand, &outer_pts_only)
                        || hole_pts_only.iter().any(|hp| point_in_polygon_2d(cand, hp))
                    {
                        continue;
                    }
                    // Keep clearance from boundary segments in normalized metric (`>= 0.22`)
                    let too_close = boundary_segs.iter().any(|&(sa, sb)| {
                        let ax = (sa.x - cand.x) * scale_u;
                        let ay = (sa.y - cand.y) * scale_v;
                        let bx = (sb.x - cand.x) * scale_u;
                        let by = (sb.y - cand.y) * scale_v;
                        let dx = bx - ax;
                        let dy = by - ay;
                        let l2 = dx * dx + dy * dy;
                        let t = if l2 > 0.0 {
                            (-(ax * dx + ay * dy) / l2).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        (ax + t * dx).hypot(ay + t * dy) < 0.22
                    });
                    if too_close {
                        continue;
                    }

                    // Locate containing triangle in `local_tris`
                    let mut hit_tri = None;
                    for (ti, &[a, b, c]) in local_tris.iter().enumerate() {
                        let (pa, pb, pc) = (local_uv[a], local_uv[b], local_uv[c]);
                        if matches!(orient2d(pa, pb, cand), Some(Sign::Positive))
                            && matches!(orient2d(pb, pc, cand), Some(Sign::Positive))
                            && matches!(orient2d(pc, pa, cand), Some(Sign::Positive))
                        {
                            hit_tri = Some(ti);
                            break;
                        }
                    }
                    if let Some(ti) = hit_tri {
                        let (pt3, err) = eval_surface_point(surface, cand.x, cand.y * v_flip, p)?;
                        mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err);
                        let mvid = mesh.vertices.len();
                        mesh.vertices.push(pt3);
                        let lidx = local_uv.len();
                        local_uv.push(cand);
                        local_to_mesh.push(mvid);

                        let [a, b, c] = local_tris[ti];
                        local_tris[ti] = [a, b, lidx];
                        local_tris.push([b, c, lidx]);
                        local_tris.push([c, a, lidx]);
                    }
                }
            }
            lawson_improve_interior(
                &mut local_tris,
                &local_uv,
                &locked_edges,
                scale_u,
                scale_v,
                p,
            );
        }

        // Certify every triangle's UV span (and actual midpoint residual!) against `budget`,
        // inserting centroids into any oversized triangle + Lawson flipping!
        let _ = outer_idx;
        let mut refine_rounds = 0usize;
        loop {
            let mut split_any = false;
            let cur_len = local_tris.len();
            for ti in 0..cur_len {
                let [a, b, c] = local_tris[ti];
                let (pa, pb, pc) = (local_uv[a], local_uv[b], local_uv[c]);
                let tri_du = (pa.x.max(pb.x).max(pc.x) - pa.x.min(pb.x).min(pc.x)).next_up();
                let tri_dv = (pa.y.max(pb.y).max(pc.y) - pa.y.min(pb.y).min(pc.y)).next_up();
                let t_bound = taylor_patch_bound(h, tri_du, tri_dv);

                let centroid_uv =
                    Point2::new((pa.x + pb.x + pc.x) / 3.0, (pa.y + pb.y + pc.y) / 3.0);
                let (surf_c, err_c) =
                    eval_surface_point(surface, centroid_uv.x, centroid_uv.y * v_flip, p)?;
                let (va, vb, vc) = (
                    mesh.vertices[local_to_mesh[a]],
                    mesh.vertices[local_to_mesh[b]],
                    mesh.vertices[local_to_mesh[c]],
                );
                let bary_c = Point3::new(
                    (va.x + vb.x + vc.x) / 3.0,
                    (va.y + vb.y + vc.y) / 3.0,
                    (va.z + vb.z + vc.z) / 3.0,
                );
                let mid_res = surf_c.distance(bary_c) * 1.5;

                if (t_bound > budget || mid_res > budget * 0.5) && refine_rounds < 10 {
                    // Check strictly interior to `[pa, pb, pc]`
                    if matches!(orient2d(pa, pb, centroid_uv), Some(Sign::Positive))
                        && matches!(orient2d(pb, pc, centroid_uv), Some(Sign::Positive))
                        && matches!(orient2d(pc, pa, centroid_uv), Some(Sign::Positive))
                    {
                        mesh.vertex_roundoff_bound = mesh.vertex_roundoff_bound.max(err_c);
                        let mvid = mesh.vertices.len();
                        mesh.vertices.push(surf_c);
                        let lidx = local_uv.len();
                        local_uv.push(centroid_uv);
                        local_to_mesh.push(mvid);
                        local_tris[ti] = [a, b, lidx];
                        local_tris.push([b, c, lidx]);
                        local_tris.push([c, a, lidx]);
                        split_any = true;
                    }
                }
            }
            if !split_any {
                break;
            }
            refine_rounds += 1;
            lawson_improve_interior(
                &mut local_tris,
                &local_uv,
                &locked_edges,
                scale_u,
                scale_v,
                p,
            );
            if local_tris.len() > 250_000 {
                return Err(Error::new(
                    ErrorCode::CapacityExceeded,
                    "trimmed face refinement exceeded triangle budget",
                ));
            }
        }

        for &[a, b, c] in &local_tris {
            let (pa, pb, pc) = (local_uv[a], local_uv[b], local_uv[c]);
            let tri_du = (pa.x.max(pb.x).max(pc.x) - pa.x.min(pb.x).min(pc.x)).next_up();
            let tri_dv = (pa.y.max(pb.y).max(pc.y) - pa.y.min(pb.y).min(pc.y)).next_up();
            let (va, vb, vc) = (
                mesh.vertices[local_to_mesh[a]],
                mesh.vertices[local_to_mesh[b]],
                mesh.vertices[local_to_mesh[c]],
            );
            let centroid_uv = Point2::new((pa.x + pb.x + pc.x) / 3.0, (pa.y + pb.y + pc.y) / 3.0);
            let (surf_c, _) =
                eval_surface_point(surface, centroid_uv.x, centroid_uv.y * v_flip, p)?;
            let bary_c = Point3::new(
                (va.x + vb.x + vc.x) / 3.0,
                (va.y + vb.y + vc.y) / 3.0,
                (va.z + vb.z + vc.z) / 3.0,
            );
            let est = taylor_patch_bound(h, tri_du, tri_dv)
                .max((surf_c.distance(bary_c) * 1.5).next_up());
            // A refinement limit must not make an oversized triangle appear
            // certified. Let the body-level chord check reject an overrun.
            mesh.interpolation_bound = mesh.interpolation_bound.max(est);
            let ma = local_to_mesh[a];
            let mb = local_to_mesh[b];
            let mc = local_to_mesh[c];
            if ma != mb && mb != mc && mc != ma {
                mesh.triangles.push([ma, mb, mc]);
            }
        }
    }
    Ok(())
}

fn outer_pts_slice(v: &[(usize, f64, Vec<Point2>)]) -> &[(usize, f64, Vec<Point2>)] {
    v
}

/// Tessellate any checked `Solid` or `Sheet` B-rep body (including holed planar faces,
/// curved analytic faces, ring edges, closed loop-less spheres/tori, and trimmed/freeform
/// `BSurface` faces) into a crack-free triangle [`Tessellation`] within `chord`.
pub fn body_tessellate(model: &Model, body: BodyId, chord: Tolerance) -> Result<Tessellation> {
    tessellate_body(model, body, chord, None)
}

/// As [`body_tessellate`], also returning the polyline segments of the
/// body's original topological edges. Both lines and triangles index the
/// same vertex array. Interior triangulation diagonals are excluded.
pub fn body_tessellate_with_edges(
    model: &Model,
    body: BodyId,
    chord: Tolerance,
) -> Result<(Tessellation, Vec<[usize; 2]>)> {
    let mut segments = Vec::new();
    let mesh = tessellate_body(model, body, chord, Some(&mut segments))?;
    Ok((mesh, segments))
}

fn tessellate_body(
    model: &Model,
    body: BodyId,
    chord: Tolerance,
    segments: Option<&mut Vec<[usize; 2]>>,
) -> Result<Tessellation> {
    let p = model.precision();
    let chord_val = Tolerance::new(chord.value(), p)?.value();
    let kind = model.body(body)?.kind;
    if !matches!(kind, BodyKind::Solid | BodyKind::Sheet) {
        return Err(Error::unsupported(
            "body tessellation supports Solid and Sheet bodies",
        ));
    }
    if !check_body(model, body, &CheckOptions::default())?.is_valid() {
        return Err(Error::invalid_argument(
            "body does not pass complete validity checks",
        ));
    }

    let mut mesh = Tessellation {
        vertices: Vec::new(),
        triangles: Vec::new(),
        interpolation_bound: 0.0,
        vertex_roundoff_bound: 0.0,
    };

    // 1. Register every unique topological vertex once
    let mut vmap: BTreeMap<VertexId, usize> = BTreeMap::new();
    for vid in model.body_vertices(body)? {
        let v = model.vertex(vid)?;
        let idx = mesh.vertices.len();
        mesh.vertices.push(v.point);
        vmap.insert(vid, idx);
        mesh.interpolation_bound = mesh
            .interpolation_bound
            .max(effective_tolerance(v.tolerance, p));
    }

    // 2. Pre-discretize every topological edge once so twin fins share exact mesh vertices
    let mut edge_map: BTreeMap<EdgeId, DiscretizedEdge> = BTreeMap::new();
    for eid in model.body_edges(body)? {
        let de = discretize_edge(model, eid, chord_val, &vmap, &mut mesh.vertices)?;
        edge_map.insert(eid, de);
    }

    // 3. Tessellate each boundary face using the shared discretized edges
    for fid in model.body_faces(body)? {
        let face = model.face(fid)?;
        let (out, include) = if kind == BodyKind::Solid {
            let is_solid = |sh: Option<gensolid_topo::ShellId>| -> Result<bool> {
                match sh {
                    Some(s) => Ok(model.region(model.shell(s)?.region)?.solid),
                    None => Ok(false),
                }
            };
            let front = is_solid(face.front)?;
            let back = is_solid(face.back)?;
            (back, front != back)
        } else {
            (true, true)
        };
        if !include {
            continue;
        }
        let same_as_surf = (face.sense == Sense::Positive) == out;
        let sid = face
            .surface
            .ok_or_else(|| Error::invalid_argument("face has no geometric carrier"))?;
        let surface = model.geom().surface(sid)?.clone();
        match &surface {
            Surface::Plane(pl) => {
                tessellate_planar_face(model, fid, pl, out, same_as_surf, &edge_map, &mut mesh)?;
            }
            Surface::Swept(section) => {
                swept::tessellate(
                    model,
                    fid,
                    model.geom().curve(section.profile)?,
                    section.direction,
                    out,
                    &edge_map,
                    &mut mesh,
                )?;
            }
            _ => {
                tessellate_trimmed_curved_face(
                    model,
                    fid,
                    &surface,
                    out,
                    same_as_surf,
                    chord_val,
                    &edge_map,
                    &mut mesh,
                )?;
            }
        }
    }

    if mesh.triangles.is_empty() {
        return Err(Error::degenerate("body produced zero triangles"));
    }
    if mesh.deviation_bound() > chord_val {
        return Err(Error::unsupported(
            "local B-rep tolerance exceeds requested mesh chord budget",
        ));
    }
    if let Some(segments) = segments {
        for edge in edge_map.values() {
            let (verts, closed) = match edge {
                DiscretizedEdge::Bounded { verts, .. } => (verts, false),
                DiscretizedEdge::Ring { verts, .. } => (verts, true),
            };
            segments.extend(verts.windows(2).map(|a| [a[0], a[1]]));
            if closed && let (Some(&a), Some(&b)) = (verts.last(), verts.first()) {
                segments.push([a, b]);
            }
        }
    }
    Ok(mesh)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use gensolid_core::Precision;
    use gensolid_geom::BSurface;
    use gensolid_math::{Frame, Vec3};
    use gensolid_modeling::{
        body_ask_mass_properties, body_create_solid_cone, body_create_solid_cylinder,
        body_create_solid_revolution_general, body_create_solid_sphere,
        body_create_solid_surface_prism, body_create_solid_torus, body_split_face_general,
    };
    use proptest::prelude::*;

    use super::*;

    fn check_directed_boundary(tris: &[[usize; 3]], loops: &[Vec<(Point2, usize)>]) {
        let mut counts = BTreeMap::<(usize, usize), usize>::new();
        for &[a, b, c] in tris {
            for pair in [(a, b), (b, c), (c, a)] {
                assert_eq!(counts.insert(pair, 1), None, "duplicate edge {pair:?}");
            }
        }
        for ring in loops {
            for i in 0..ring.len() {
                let a = ring[i].1;
                let b = ring[(i + 1) % ring.len()].1;
                assert_eq!(counts.remove(&(a, b)), Some(1));
            }
        }
        for &(a, b) in counts.keys() {
            assert_ne!(a, b);
            assert!(counts.contains_key(&(b, a)), "unpaired edge {a} -> {b}");
        }
    }

    #[test]
    fn interior_holes_can_bridge_to_previously_spliced_rings() {
        let p = Precision::DEFAULT;
        let mut points = Vec::new();
        let mut node = |x, y| {
            let q = Point2::new(x, y);
            points.push(q);
            (q, points.len() - 1)
        };
        let mut loops = vec![vec![node(0., 0.), node(4., 0.), node(4., 4.), node(0., 4.)]];
        for i in 0..4 {
            for j in 0..4 {
                let (x, y) = (f64::from(i) + 0.5, f64::from(j) + 0.5);
                loops.push(
                    (0..16)
                        .map(|k| {
                            let (s, c) = (-TAU * f64::from(k) / 16.).sin_cos();
                            node(x + 0.3 * c, y + 0.3 * s)
                        })
                        .collect(),
                );
            }
        }
        let tris =
            triangulate_polygon_with_holes(loops[0].clone(), loops[1..].to_vec(), &p).unwrap();
        assert_eq!(tris.len(), points.len() + 2 * (loops.len() - 1) - 2);
        check_directed_boundary(&tris, &loops);
        for [a, b, c] in tris {
            assert_eq!(
                orient2d(points[a], points[b], points[c]),
                Some(Sign::Positive)
            );
        }
    }

    #[test]
    fn cylinder_strip_preserves_axial_steps_and_rejects_excessive_sagitta() {
        let p = Precision::DEFAULT;
        let surface =
            Surface::Cylinder(gensolid_geom::Cylinder::new(Frame::WORLD, 1., &p).unwrap());
        let mut mesh = Tessellation {
            vertices: Vec::new(),
            triangles: Vec::new(),
            interpolation_bound: 0.,
            vertex_roundoff_bound: 0.,
        };
        let mut node = |k: i32, height| {
            let u = f64::from(k) * TAU / 16.;
            mesh.vertices
                .push(eval_surface_point(&surface, u, height, &p).unwrap().0);
            (Point2::new(u, height), mesh.vertices.len() - 1)
        };
        let lower: Vec<_> = (0..16).map(|k| node(k, 0.)).collect();
        let mut upper = Vec::new();
        for k in (-15..=0).rev() {
            upper.push(node(k, if (-8..0).contains(&k) { 1. } else { 2. }));
            if k == 0 || k == -8 {
                upper.push(node(k, if k == 0 { 1. } else { 2. }));
            }
        }
        let chord = TAU.powi(2) / (8. * 16. * 16.);
        assert!(
            stitch_cylinder_band(
                lower.clone(),
                upper.clone(),
                &surface,
                true,
                chord / 2.,
                &p,
                &mut mesh
            )
            .is_err()
        );
        assert!(mesh.triangles.is_empty());
        let budget = 4. * chord + p.linear();
        stitch_cylinder_band(
            lower.clone(),
            upper.clone(),
            &surface,
            true,
            budget,
            &p,
            &mut mesh,
        )
        .unwrap();
        assert_eq!(mesh.triangles.len(), lower.len() + upper.len());
        assert!(mesh.deviation_bound() <= budget);
        check_directed_boundary(&mesh.triangles, &[lower, upper]);
        for &[a, b, c] in &mesh.triangles {
            let [a, b, c] = [a, b, c].map(|i| mesh.vertices[i]);
            let n = (b - a).cross(c - a);
            let dot = Interval::point(n.x) * Interval::point(a.x)
                + Interval::point(n.y) * Interval::point(a.y);
            assert_eq!(dot.sign(), Some(Sign::Positive));
        }
    }

    fn assert_watertight_manifold_and_volume(
        model: &Model,
        body: BodyId,
        mesh: &Tessellation,
        rel_vol_tol: f64,
    ) {
        let mut directed_counts: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut mesh_vol = 0.0_f64;
        let p0 = mesh.vertices[0];
        for &[a, b, c] in &mesh.triangles {
            assert!(a != b && b != c && c != a, "degenerate index triangle");
            for (u, v) in [(a, b), (b, c), (c, a)] {
                *directed_counts.entry((u, v)).or_insert(0) += 1;
            }
            let va = mesh.vertices[a] - p0;
            let vb = mesh.vertices[b] - p0;
            let vc = mesh.vertices[c] - p0;
            mesh_vol += va.dot(vb.cross(vc)) / 6.0;
        }
        // Every directed edge `(u, v)` must have exact opposite `(v, u)` with matching multiplicity!
        for (&(u, v), &cnt) in &directed_counts {
            let opp = directed_counts.get(&(v, u)).copied().unwrap_or(0);
            assert_eq!(
                cnt, opp,
                "non-watertight mesh edge ({u} -> {v}): forward={cnt}, reverse={opp}"
            );
        }
        let exact = body_ask_mass_properties(model, body).unwrap();
        assert!(
            (mesh_vol - exact.volume).abs() <= exact.volume * rel_vol_tol,
            "mesh_vol={mesh_vol} vs exact={}",
            exact.volume
        );
    }

    #[test]
    fn ring_segments_share_the_closed_mesh_and_omit_interior_diagonals() -> Result<()> {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let body = body_create_solid_cylinder(&mut model, 1., 2., &Frame::WORLD)?;
        let (mesh, lines) = body_tessellate_with_edges(&model, body, Tolerance::new(0.02, &p)?)?;
        let mut directed = BTreeSet::new();
        for &[a, b, c] in &mesh.triangles {
            directed.extend([(a, b), (b, c), (c, a)]);
        }
        let mut degree = vec![0; mesh.vertices.len()];
        assert_eq!(lines.len(), mesh.vertices.len());
        for [i, j] in lines {
            assert!(directed.contains(&(i, j)) && directed.contains(&(j, i)));
            assert!((mesh.vertices[i].z - mesh.vertices[j].z).abs() <= p.linear());
            degree[i] += 1;
            degree[j] += 1;
        }
        assert!(degree.iter().all(|&n| n == 2));
        Ok(())
    }

    #[test]
    fn holed_planar_and_analytic_curved_primitives_produce_watertight_meshes() {
        let p = Precision::DEFAULT;
        let chord = Tolerance::new(0.02, &p).unwrap();

        // 1. Holed planar STEP solid (`block_with_hole.step`)
        let step_model = gensolid_step::read_solids(
            include_str!("../../gensolid-step/tests/fixtures/block_with_hole.step"),
            p,
        )
        .unwrap();
        let hole_body = step_model.bodies().next().unwrap();
        let hole_mesh = body_tessellate(&step_model, hole_body, chord).unwrap();
        assert!(hole_mesh.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&step_model, hole_body, &hole_mesh, p.angular());

        // 2. Cylinder, Frustum Cone, Pointed Cone, Sphere, Torus
        let mut model = Model::new(p);
        let f = Frame::WORLD;
        let cyl = body_create_solid_cylinder(&mut model, 1.5, 3.0, &f).unwrap();
        let m_cyl = body_tessellate(&model, cyl, chord).unwrap();
        assert!(m_cyl.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, cyl, &m_cyl, 0.03);

        let frustum = body_create_solid_cone(&mut model, 1.8, 0.7, 2.5, &f).unwrap();
        let m_frus = body_tessellate(&model, frustum, chord).unwrap();
        assert!(m_frus.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, frustum, &m_frus, 0.03);

        let pointed = body_create_solid_cone(&mut model, 1.5, 0.0, 2.8, &f).unwrap();
        let m_pt = body_tessellate(&model, pointed, chord).unwrap();
        assert!(m_pt.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, pointed, &m_pt, 0.03);

        let sph = body_create_solid_sphere(&mut model, 1.6, &f).unwrap();
        let m_sph = body_tessellate(&model, sph, chord).unwrap();
        assert!(m_sph.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, sph, &m_sph, 0.03);

        let tor = body_create_solid_torus(&mut model, 3.0, 0.9, &f).unwrap();
        let m_tor = body_tessellate(&model, tor, chord).unwrap();
        assert!(m_tor.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, tor, &m_tor, 0.04);
    }

    #[test]
    fn trimmed_nurbs_prism_and_partial_revolution_produce_watertight_meshes() {
        let p = Precision::DEFAULT;
        let mut model = Model::new(p);
        let chord = Tolerance::new(0.025, &p).unwrap();

        // Partial concave L-revolution (`BSurface` + planar meridian caps)
        let l_profile = [
            Point2::new(1.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(3.0, 1.0),
            Point2::new(2.0, 1.0),
            Point2::new(2.0, 2.0),
            Point2::new(1.0, 2.0),
        ];
        let rev = body_create_solid_revolution_general(&mut model, &l_profile, PI, &Frame::WORLD)
            .unwrap();
        let m_rev = body_tessellate(&model, rev, chord).unwrap();
        assert!(m_rev.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, rev, &m_rev, 0.03);

        // Twice-split curved `BSurface` prism
        let surf = BSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            3,
            3,
            vec![
                Point3::new(0.0, 0.0, 1.0),
                Point3::new(0.0, 1.0, 1.2),
                Point3::new(0.0, 2.0, 1.0),
                Point3::new(1.0, 0.0, 1.2),
                Point3::new(1.0, 1.0, 1.45),
                Point3::new(1.0, 2.0, 1.2),
                Point3::new(2.0, 0.0, 1.0),
                Point3::new(2.0, 1.0, 1.2),
                Point3::new(2.0, 2.0, 1.0),
            ],
            None,
        )
        .unwrap();
        let prism = body_create_solid_surface_prism(&mut model, &surf, 1.0).unwrap();
        let top_face = model
            .body_faces(prism)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(
                    model
                        .geom()
                        .surface(model.face(f).unwrap().surface.unwrap())
                        .unwrap(),
                    Surface::BSurface(_)
                )
            })
            .unwrap();
        let cut = Plane::new(
            Frame::from_axis(Point3::new(1.0, 1.0, 0.0), Vec3::new(1.0, 0.25, 0.0), &p).unwrap(),
        );
        let split = body_split_face_general(&mut model, prism, top_face, &cut).unwrap();
        let m_split = body_tessellate(&model, split.body, chord).unwrap();
        assert!(m_split.deviation_bound() <= chord.value());
        assert_watertight_manifold_and_volume(&model, split.body, &m_split, 0.02);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(12))]
        #[test]
        fn random_frame_curved_solids_tessellate_watertight_within_chord(
            r in 0.5f64..3.0,
            h in 0.5f64..4.0,
            ox in -10.0f64..10.0,
            oy in -10.0f64..10.0,
            oz in -10.0f64..10.0,
            ax in -1.0f64..1.0,
            ay in -1.0f64..1.0,
            az in 0.2f64..1.0,
        ) {
            let p = Precision::DEFAULT;
            let f = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, az), &p).unwrap();
            let mut model = Model::new(p);
            let cyl = body_create_solid_cylinder(&mut model, r, h, &f).unwrap();
            let chord = Tolerance::new((r * 0.04).max(0.01), &p).unwrap();
            let mesh = body_tessellate(&model, cyl, chord).unwrap();
            prop_assert!(mesh.deviation_bound() <= chord.value());
            assert_watertight_manifold_and_volume(&model, cyl, &mesh, 0.05);
        }
    }
}
