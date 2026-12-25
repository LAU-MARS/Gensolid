//! General sheet offsetting (`Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`, `BSurface`),
//! solid offsetting, closed hollowing with cavity regions, and open-face solid shelling.

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::{
    body_check_complete, body_create_solid_cone, body_create_solid_cylinder,
    body_create_solid_sphere, body_create_solid_torus, body_hollow_planar, body_offset_planar,
    body_offset_sheet_backend, body_shell_planar, boundary, patch, planar::shell_multi_planar,
};
use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{
    BCurve, BSurface, Circle, Cone, Curve, Cylinder, Ellipse, Line, ParamRange, Plane, Sphere,
    Surface, Torus, loft::loft_nurbs_sections, rust_surface::RustGeometryBackend,
};
use gensolid_math::{Frame, Interval, Point3, Sign, Vec3};
use gensolid_topo::{
    Body, BodyId, BodyKind, Edge, EdgeId, Face, FaceId, Fin, FinGeometry, Loop, Model, Region,
    Sense, Shell, ShellId, Vertex, VertexId,
};

fn validate_distance_finite(distance: f64, p: &Precision) -> Result<()> {
    if !distance.is_finite() || distance.abs() > p.size() * 0.5 {
        return Err(Error::invalid_argument(
            "offset distance must be finite and within session size",
        ));
    }
    Ok(())
}

fn require_strictly_positive(val: f64, threshold: f64, message: &'static str) -> Result<()> {
    if !val.is_finite()
        || (Interval::point(val) - Interval::point(threshold)).sign() != Some(Sign::Positive)
    {
        return Err(Error::degenerate(message));
    }
    Ok(())
}

fn is_face_outward_on_solid(model: &Model, fid: FaceId) -> Result<bool> {
    let face = model.face(fid)?;
    let back_solid = match face.back {
        Some(sh) => model.region(model.shell(sh)?.region)?.solid,
        None => false,
    };
    let front_solid = match face.front {
        Some(sh) => model.region(model.shell(sh)?.region)?.solid,
        None => false,
    };
    if back_solid && !front_solid {
        Ok(true)
    } else if front_solid && !back_solid {
        Ok(false)
    } else {
        Err(Error::invalid_argument(
            "solid boundary face must separate solid and void regions",
        ))
    }
}

fn is_all_planar_linear(model: &Model, body: BodyId) -> Result<bool> {
    for fid in model.body_faces(body)? {
        let Some(sid) = model.face(fid)?.surface else {
            return Ok(false);
        };
        if !matches!(model.geom().surface(sid)?, Surface::Plane(_)) {
            return Ok(false);
        }
    }
    for eid in model.body_edges(body)? {
        let Some(cid) = model.edge(eid)?.curve else {
            return Ok(false);
        };
        if !matches!(model.geom().curve(cid)?, Curve::Line(_)) {
            return Ok(false);
        }
    }
    Ok(true)
}

fn fit_hermite_curve_3d<F>(range: ParamRange, n_spans: usize, eval_pt_d1: F) -> Result<BCurve>
where
    F: Fn(f64) -> Result<(Point3, Vec3)>,
{
    let n = n_spans.max(4);
    let dt = (range.hi - range.lo) / (n as f64);
    let mut samples = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let t = if i == n {
            range.hi
        } else {
            range.lo + (i as f64) * dt
        };
        samples.push(eval_pt_d1(t)?);
    }

    let mut knots = Vec::with_capacity(4 + 2 * (n - 1) + 4);
    knots.extend([range.lo; 4]);
    for i in 1..n {
        let tk = range.lo + (i as f64) * dt;
        knots.extend([tk, tk]);
    }
    knots.extend([range.hi; 4]);

    let mut ctrl = Vec::with_capacity(2 * (n + 1));
    for (i, &(pt, d1)) in samples.iter().enumerate().take(n + 1) {
        if i > 0 {
            ctrl.push(pt - d1 * (dt / 3.0));
        }
        if i < n {
            ctrl.push(pt + d1 * (dt / 3.0));
        }
    }
    let mut full_ctrl = Vec::with_capacity(2 * n + 2);
    full_ctrl.push(samples[0].0);
    full_ctrl.extend(ctrl);
    full_ctrl.push(samples[n].0);

    BCurve::new(3, knots, full_ctrl, None)
}

fn translate_curve(curve: &Curve, shift: Vec3, p: &Precision) -> Result<Curve> {
    match curve {
        Curve::Line(ln) => Ok(Curve::Line(Line::new(
            ln.origin() + shift,
            ln.direction(),
            p,
        )?)),
        Curve::Circle(c) => {
            let f = c.frame();
            let nf = Frame::new(f.origin() + shift, f.z(), f.x(), p)?;
            Ok(Curve::Circle(Circle::new(nf, c.radius(), p)?))
        }
        Curve::Ellipse(el) => {
            let f = el.frame();
            let (maj, min) = el.radii();
            let nf = Frame::new(f.origin() + shift, f.z(), f.x(), p)?;
            Ok(Curve::Ellipse(Ellipse::new(nf, maj, min, p)?))
        }
        Curve::BCurve(bc) => Ok(Curve::BCurve(BCurve::new(
            bc.degree(),
            bc.knots().to_vec(),
            bc.points().iter().map(|&pt| pt + shift).collect(),
            bc.weights().map(|w| w.to_vec()),
        )?)),
        _ => Err(Error::unimplemented(
            "unsupported procedural curve in sheet offset",
        )),
    }
}

fn scale_curve_uniform(curve: &Curve, center: Point3, scale: f64, p: &Precision) -> Result<Curve> {
    let map_pt = |pt: Point3| center + (pt - center) * scale;
    match curve {
        Curve::Line(ln) => Ok(Curve::Line(Line::new(
            map_pt(ln.origin()),
            ln.direction() * scale,
            p,
        )?)),
        Curve::Circle(c) => {
            let f = c.frame();
            let nf = Frame::new(map_pt(f.origin()), f.z(), f.x(), p)?;
            Ok(Curve::Circle(Circle::new(nf, c.radius() * scale, p)?))
        }
        Curve::Ellipse(el) => {
            let f = el.frame();
            let (maj, min) = el.radii();
            let nf = Frame::new(map_pt(f.origin()), f.z(), f.x(), p)?;
            Ok(Curve::Ellipse(Ellipse::new(
                nf,
                maj * scale,
                min * scale,
                p,
            )?))
        }
        Curve::BCurve(bc) => Ok(Curve::BCurve(BCurve::new(
            bc.degree(),
            bc.knots().to_vec(),
            bc.points().iter().map(|&pt| map_pt(pt)).collect(),
            bc.weights().map(|w| w.to_vec()),
        )?)),
        _ => Err(Error::unimplemented(
            "unsupported procedural curve in sheet offset",
        )),
    }
}

fn eval_curve_raw(curve: &Curve, t: f64) -> Result<CurveDerivsLocal> {
    match curve {
        Curve::Line(c) => {
            let d = c.eval(t);
            Ok(CurveDerivsLocal {
                point: d.point,
                d1: d.d1,
            })
        }
        Curve::Circle(c) => {
            let d = c.eval(t);
            Ok(CurveDerivsLocal {
                point: d.point,
                d1: d.d1,
            })
        }
        Curve::Ellipse(c) => {
            let d = c.eval(t);
            Ok(CurveDerivsLocal {
                point: d.point,
                d1: d.d1,
            })
        }
        Curve::BCurve(c) => {
            let d = c.eval(t);
            Ok(CurveDerivsLocal {
                point: d.point,
                d1: d.d1,
            })
        }
        _ => Err(Error::unimplemented(
            "unsupported procedural curve evaluation",
        )),
    }
}

struct CurveDerivsLocal {
    point: Point3,
    d1: Vec3,
}

fn edge_effective_range(model: &Model, eid: EdgeId) -> Result<ParamRange> {
    let edge = model.edge(eid)?;
    for &fin_id in &edge.fins {
        if let Some(fg) = model.fin_geometry(fin_id)? {
            return Ok(fg.edge_range);
        }
    }
    let cid = edge
        .curve
        .ok_or_else(|| Error::invalid_argument("sheet edge has no curve"))?;
    let range = model.geom().curve_range(cid)?;
    match (edge.start, edge.end) {
        (Some(sv), Some(ev)) => {
            let p = model.precision();
            let sp = model.vertex(sv)?.point;
            let ep = model.vertex(ev)?.point;
            let t0 = model.geom().project_to_curve(cid, sp, p)?.param;
            let mut t1 = model.geom().project_to_curve(cid, ep, p)?.param;
            if let Some(period) = range.period()
                && t1 <= t0
            {
                t1 += period;
            }
            Ok(ParamRange::bounded(t0.min(t1), t0.max(t1)))
        }
        (None, None) if range.is_bounded() => Ok(range),
        _ => Err(Error::unimplemented("unbounded edge without vertices")),
    }
}

/// Extract a single face of a checked solid or sheet into a standalone checked
/// [`BodyKind::Sheet`] whose face normal matches the outward normal on `body`.
pub fn body_extract_face_sheet(model: &mut Model, body: BodyId, face: FaceId) -> Result<BodyId> {
    body_check_complete(model, body)?;
    if !model.body_faces(body)?.contains(&face) {
        return Err(Error::invalid_argument("face does not belong to body"));
    }
    let body_kind = model.body(body)?.kind;
    let flip = match body_kind {
        BodyKind::Solid => !is_face_outward_on_solid(model, face)?,
        BodyKind::Sheet => false,
        _ => {
            return Err(Error::unimplemented(
                "face extraction requires solid or sheet",
            ));
        }
    };

    model.transaction(|m| {
        let new_body = {
            let mut raw = m.raw();
            let b = raw.insert_body(Body {
                kind: BodyKind::Sheet,
                regions: Vec::new(),
            })?;
            let empty = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;
            let sh = raw.insert_shell(Shell {
                region: empty,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            raw.region_mut(empty)?.shells.push(sh);
            raw.body_mut(b)?.regions.push(empty);
            copy_faces_into_shells(m, &[face], sh, None, flip)?;
            b
        };
        body_check_complete(m, new_body)?;
        Ok(new_body)
    })
}

fn copy_faces_into_shells(
    model: &mut Model,
    source_faces: &[FaceId],
    front_shell: ShellId,
    back_shell: Option<ShellId>,
    reverse_faces: bool,
) -> Result<Vec<FaceId>> {
    copy_faces_from_model_into_shells(
        model,
        None,
        source_faces,
        front_shell,
        back_shell,
        reverse_faces,
    )
}

fn copy_faces_from_model_into_shells(
    dst: &mut Model,
    src_opt: Option<&Model>,
    source_faces: &[FaceId],
    front_shell: ShellId,
    back_shell: Option<ShellId>,
    reverse_faces: bool,
) -> Result<Vec<FaceId>> {
    let mut v_map: HashMap<VertexId, VertexId> = HashMap::new();
    let mut e_map: HashMap<EdgeId, EdgeId> = HashMap::new();
    let mut new_faces = Vec::with_capacity(source_faces.len());

    // Snapshot source records first so we can mutate `dst` cleanly even when `src_opt` is `None`.
    struct SnapFin {
        edge: EdgeId,
        sense: Sense,
        fg: Option<FinGeometry>,
    }
    struct SnapEdge {
        start: Option<VertexId>,
        end: Option<VertexId>,
        curve: Curve,
        tol: Option<gensolid_core::Tolerance>,
    }
    struct SnapFace {
        surface: Surface,
        sense: Sense,
        loops: Vec<Vec<SnapFin>>,
    }

    let mut v_snaps: HashMap<VertexId, Vertex> = HashMap::new();
    let mut e_snaps: HashMap<EdgeId, SnapEdge> = HashMap::new();
    let mut f_snaps: Vec<SnapFace> = Vec::with_capacity(source_faces.len());

    {
        let src = src_opt.unwrap_or(dst);
        for &fid in source_faces {
            let fc = src.face(fid)?;
            let sid = fc
                .surface
                .ok_or_else(|| Error::invalid_argument("face missing surface"))?;
            let surf = src.geom().surface(sid)?.clone();
            let mut loops_out = Vec::with_capacity(fc.loops.len());
            for &lid in &fc.loops {
                let lp = src.loop_(lid)?;
                let mut fins_out = Vec::with_capacity(lp.fins.len());
                for &fin_id in &lp.fins {
                    let fin = src.fin(fin_id)?;
                    let fg = src.fin_geometry(fin_id)?.cloned();
                    if let std::collections::hash_map::Entry::Vacant(edge_entry) =
                        e_snaps.entry(fin.edge)
                    {
                        let ed = src.edge(fin.edge)?;
                        let cid = ed
                            .curve
                            .ok_or_else(|| Error::invalid_argument("edge missing curve"))?;
                        let curve = src.geom().curve(cid)?.clone();
                        for vid in [ed.start, ed.end].into_iter().flatten() {
                            if let std::collections::hash_map::Entry::Vacant(v_entry) =
                                v_snaps.entry(vid)
                            {
                                v_entry.insert(src.vertex(vid)?.clone());
                            }
                        }
                        edge_entry.insert(SnapEdge {
                            start: ed.start,
                            end: ed.end,
                            curve,
                            tol: ed.tolerance,
                        });
                    }
                    fins_out.push(SnapFin {
                        edge: fin.edge,
                        sense: fin.sense,
                        fg,
                    });
                }
                loops_out.push(fins_out);
            }
            f_snaps.push(SnapFace {
                surface: surf,
                sense: fc.sense,
                loops: loops_out,
            });
        }
    }

    let mut raw = dst.raw();
    for (old_vid, v_rec) in v_snaps {
        let new_vid = raw.insert_vertex(v_rec)?;
        v_map.insert(old_vid, new_vid);
    }
    for (old_eid, e_rec) in e_snaps {
        let cid = raw.geom_mut().add_curve(e_rec.curve)?;
        let new_eid = raw.insert_edge(Edge {
            fins: Vec::new(),
            start: e_rec.start.map(|v| v_map[&v]),
            end: e_rec.end.map(|v| v_map[&v]),
            curve: Some(cid),
            tolerance: e_rec.tol,
        })?;
        e_map.insert(old_eid, new_eid);
    }

    for f_rec in f_snaps {
        let sid = raw.geom_mut().add_surface(f_rec.surface)?;
        let sense = if reverse_faces {
            f_rec.sense.reversed()
        } else {
            f_rec.sense
        };
        let fid = raw.insert_face(Face {
            front: Some(front_shell),
            back: back_shell,
            loops: Vec::new(),
            surface: Some(sid),
            sense,
        })?;
        for mut fins_list in f_rec.loops {
            if reverse_faces {
                fins_list.reverse();
            }
            let lid = raw.insert_loop(Loop {
                face: fid,
                fins: Vec::new(),
            })?;
            for sfin in fins_list {
                let new_eid = e_map[&sfin.edge];
                let fin_sense = if reverse_faces {
                    sfin.sense.reversed()
                } else {
                    sfin.sense
                };
                let new_fin = raw.insert_fin(Fin {
                    owner: lid,
                    edge: new_eid,
                    sense: fin_sense,
                })?;
                raw.loop_mut(lid)?.fins.push(new_fin);
                raw.edge_mut(new_eid)?.fins.push(new_fin);
                if let Some(fg) = sfin.fg {
                    raw.set_fin_geometry(new_fin, fg)?;
                }
            }
            raw.face_mut(fid)?.loops.push(lid);
        }
        raw.shell_mut(front_shell)?.faces.push(fid);
        if let Some(bsh) = back_shell {
            raw.shell_mut(bsh)?.faces.push(fid);
        }
        new_faces.push(fid);
    }

    Ok(new_faces)
}

fn eval_offset_sample(bs: &BSurface, u: f64, v: f64, d_surf: f64, p: &Precision) -> Result<Point3> {
    let d = bs.eval(u, v);
    let n_hat =
        d.du.cross(d.dv)
            .normalized(p.degenerate_length())
            .ok_or_else(|| Error::degenerate("singular normal on source NURBS sheet"))?;
    let q = d.point + n_hat * d_surf;
    if [q.x, q.y, q.z]
        .iter()
        .any(|x| !x.is_finite() || x.abs() > p.size() * 0.5)
    {
        return Err(Error::invalid_argument(
            "offset NURBS sheet sample outside session size",
        ));
    }
    Ok(q)
}

fn solve_small_3d(
    mut a: Vec<Vec<f64>>,
    mut rhs: Vec<Point3>,
    p: &Precision,
) -> Result<Vec<Point3>> {
    let n = a.len();
    for col in 0..n {
        let mut pivot = col;
        for row in (col + 1)..n {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if a[pivot][col].abs() <= p.solver() {
            return Err(Error::degenerate(
                "singular Chebyshev Bezier interpolation matrix",
            ));
        }
        a.swap(col, pivot);
        rhs.swap(col, pivot);
        let inv = 1.0 / a[col][col];
        for cell in a[col].iter_mut().take(n).skip(col) {
            *cell *= inv;
        }
        let rc0 = rhs[col];
        rhs[col] = Point3::new(rc0.x * inv, rc0.y * inv, rc0.z * inv);
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = a[row][col];
            if factor == 0.0 {
                continue;
            }
            let slice: Vec<f64> = a[col][col..n].to_vec();
            for (k, &val) in slice.iter().enumerate() {
                a[row][col + k] -= factor * val;
            }
            let rc = rhs[col];
            rhs[row] = Point3::new(
                rhs[row].x - factor * rc.x,
                rhs[row].y - factor * rc.y,
                rhs[row].z - factor * rc.z,
            );
        }
    }
    Ok(rhs)
}

fn chebyshev_lobatto_nodes(r: ParamRange, deg: usize) -> Vec<f64> {
    (0..=deg)
        .map(|k| {
            if k == 0 {
                r.lo
            } else if k == deg {
                r.hi
            } else {
                r.lo + 0.5 * (r.hi - r.lo) * (1.0 - ((k as f64) * PI / (deg as f64)).cos())
            }
        })
        .collect()
}

fn offset_general_bsurface(bs: &BSurface, d_surf: f64, p: &Precision) -> Result<BSurface> {
    let (ur, vr) = bs.ranges();
    // Single-span degree-(12, 12) Chebyshev-Gauss-Lobatto Bezier interpolation:
    // spectral accuracy (`< 1e-10` on smooth patches) with only 1 x 1 knot span!
    let deg = 12usize;
    let n_pts = deg + 1;
    let u_nodes = chebyshev_lobatto_nodes(ur, deg);
    let v_nodes = chebyshev_lobatto_nodes(vr, deg);

    let mut u_knots = vec![ur.lo; deg + 1];
    u_knots.extend(std::iter::repeat_n(ur.hi, deg + 1));

    let u_basis: Vec<BCurve> = (0..n_pts)
        .map(|i| {
            BCurve::new(
                deg,
                u_knots.clone(),
                (0..n_pts)
                    .map(|j| Point3::new(if i == j { 1.0 } else { 0.0 }, 0.0, 0.0))
                    .collect(),
                None,
            )
        })
        .collect::<Result<_>>()?;

    let u_mat: Vec<Vec<f64>> = u_nodes
        .iter()
        .map(|&t| u_basis.iter().map(|b| b.eval(t).point.x).collect())
        .collect();

    let mut row_curves = Vec::with_capacity(n_pts);
    for &vj in &v_nodes {
        let mut row_pts = Vec::with_capacity(n_pts);
        for &ui in &u_nodes {
            row_pts.push(eval_offset_sample(bs, ui, vj, d_surf, p)?);
        }
        let ctrl = solve_small_3d(u_mat.clone(), row_pts, p)?;
        row_curves.push(BCurve::new(deg, u_knots.clone(), ctrl, None)?);
    }

    let offset_bs = loft_nurbs_sections(&row_curves, &v_nodes, deg, p)?;

    // Certify focal/cusp non-inversion and spatial offset accuracy across a dense 25 x 25 grid.
    let check_n = 25usize;
    for i in 0..check_n {
        let u = ur.lo + (ur.hi - ur.lo) * (i as f64) / ((check_n - 1) as f64);
        for j in 0..check_n {
            let v = vr.lo + (vr.hi - vr.lo) * (j as f64) / ((check_n - 1) as f64);
            let orig = bs.eval(u, v);
            let n_orig = orig
                .du
                .cross(orig.dv)
                .normalized(p.degenerate_length())
                .ok_or_else(|| Error::degenerate("singular normal on source NURBS sheet"))?;
            let off = offset_bs.eval(u, v);
            let n_off = off.du.cross(off.dv);
            let m_uu = off.du.dot(orig.du);
            let m_vv = off.dv.dot(orig.dv);
            let m_uv = 0.5 * (off.du.dot(orig.dv) + off.dv.dot(orig.du));
            let m_det = m_uu * m_vv - m_uv * m_uv;
            if (Interval::point(n_off.dot(n_orig)) - Interval::point(p.degenerate_length())).sign()
                != Some(Sign::Positive)
                || (Interval::point(m_uu) - Interval::point(p.degenerate_length())).sign()
                    != Some(Sign::Positive)
                || (Interval::point(m_vv) - Interval::point(p.degenerate_length())).sign()
                    != Some(Sign::Positive)
                || (Interval::point(m_det)
                    - Interval::point(p.degenerate_length() * p.degenerate_length()))
                .sign()
                    != Some(Sign::Positive)
            {
                return Err(Error::degenerate(
                    "NURBS sheet offset reaches or exceeds focal curvature",
                ));
            }
            let target = orig.point + n_orig * d_surf;
            let err = off.point.distance(target);
            if (Interval::point(err) - Interval::point(p.default_local() * 0.5)).sign()
                == Some(Sign::Positive)
            {
                return Err(Error::unimplemented(
                    "NURBS sheet offset exceeds tight local precision budget",
                ));
            }
        }
    }

    Ok(offset_bs)
}

/// Offset a checked [`BodyKind::Sheet`] along its face normal (`surface_normal * sense`)
/// by `distance`. Supports `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`, and smooth
/// `BSurface` sheets, deterministically rejecting focal/curvature collapse.
pub fn body_offset_sheet_general(
    model: &mut Model,
    sheet: BodyId,
    distance: f64,
) -> Result<BodyId> {
    body_check_complete(model, sheet)?;
    if model.body(sheet)?.kind != BodyKind::Sheet {
        return Err(Error::invalid_argument("operation requires a sheet body"));
    }
    let p = *model.precision();
    validate_distance_finite(distance, &p)?;

    let face_ids = model.body_faces(sheet)?;
    if face_ids.len() != 1 {
        return Err(Error::unimplemented(
            "general sheet offset currently requires a single-face sheet",
        ));
    }
    let fid = face_ids[0];

    if (Interval::point(distance.abs()) - Interval::point(p.linear())).sign()
        != Some(Sign::Positive)
    {
        return body_extract_face_sheet(model, sheet, fid);
    }

    let fc = model.face(fid)?.clone();
    let sid = fc
        .surface
        .ok_or_else(|| Error::invalid_argument("sheet face has no surface"))?;
    let surf = model.geom().surface(sid)?.clone();
    let d_surf = match fc.sense {
        Sense::Positive => distance,
        Sense::Negative => -distance,
    };

    if let Surface::BSurface(bs) = &surf {
        let backend = RustGeometryBackend::new(p);
        match body_offset_sheet_backend(model, sheet, &backend, distance) {
            Ok(b) => return Ok(b),
            Err(err) if err.code() == gensolid_core::ErrorCode::Unimplemented => {}
            Err(err) => return Err(err),
        }
        let off_bs = offset_general_bsurface(bs, d_surf, &p)?;
        let face_data = if fc.sense == Sense::Positive {
            patch::patch_face(&off_bs)?
        } else {
            boundary::reverse(&patch::patch_face(&off_bs)?)?
        };
        return model.transaction(|m| {
            let b = boundary::assemble(m, &[face_data], false)?;
            body_check_complete(m, b)?;
            Ok(b)
        });
    }

    // Analytic sheet (`Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`): preserve exact loop topology!
    let mut v_shift_cone = 0.0_f64;
    let new_surface: Surface = match &surf {
        Surface::Plane(pl) => {
            let f = pl.frame();
            let shift = f.z() * d_surf;
            Surface::Plane(Plane::new(Frame::new(
                f.origin() + shift,
                f.z(),
                f.x(),
                &p,
            )?))
        }
        Surface::Cylinder(cyl) => {
            let r_new = cyl.radius() + d_surf;
            require_strictly_positive(
                r_new,
                p.linear() * 16.0,
                "cylindrical sheet offset collapses or inverts radius",
            )?;
            Surface::Cylinder(Cylinder::new(*cyl.frame(), r_new, &p)?)
        }
        Surface::Cone(cone) => {
            let (r0, alpha) = cone.shape();
            let f = cone.frame();
            let o_base = f.origin() - f.z() * (d_surf * alpha.sin());
            let r0_raw = r0 + d_surf * alpha.cos();

            // Verify every vertex and edge midpoint stays strictly away from the offset cone apex.
            let mut v_min = f64::INFINITY;
            for vid in model.body_vertices(sheet)? {
                let pt = model.vertex(vid)?.point;
                let v = (pt - f.origin()).dot(f.z());
                v_min = v_min.min(v);
                let r_off = r0 + v * alpha.tan() + d_surf * alpha.cos();
                require_strictly_positive(
                    r_off,
                    p.linear() * 16.0,
                    "conical sheet offset collapses across cone apex",
                )?;
            }
            for eid in model.body_edges(sheet)? {
                let er = edge_effective_range(model, eid)?;
                let cid = model
                    .edge(eid)?
                    .curve
                    .ok_or_else(|| Error::invalid_argument("sheet edge missing curve"))?;
                for frac in [0.0, 0.5, 1.0] {
                    let t = er.lo + (er.hi - er.lo) * frac;
                    let pt = model.geom().eval_curve(cid, t)?.point;
                    let v = (pt - f.origin()).dot(f.z());
                    v_min = v_min.min(v);
                    let r_off = r0 + v * alpha.tan() + d_surf * alpha.cos();
                    require_strictly_positive(
                        r_off,
                        p.linear() * 16.0,
                        "conical sheet offset collapses across cone apex",
                    )?;
                }
            }
            if !v_min.is_finite() {
                v_min = 0.0;
            }
            let (o_final, r0_final) = if r0_raw < p.linear() * 16.0 {
                v_shift_cone = v_min;
                let r_at_vmin = r0_raw + v_min * alpha.tan();
                require_strictly_positive(
                    r_at_vmin,
                    p.linear() * 16.0,
                    "conical sheet offset base radius collapsed",
                )?;
                (o_base + f.z() * v_min, r_at_vmin)
            } else {
                (o_base, r0_raw)
            };
            let nf = Frame::new(o_final, f.z(), f.x(), &p)?;
            Surface::Cone(Cone::new(nf, r0_final, alpha, &p)?)
        }
        Surface::Sphere(sph) => {
            let r_new = sph.radius() + d_surf;
            require_strictly_positive(
                r_new,
                p.linear() * 16.0,
                "spherical sheet offset collapses or inverts radius",
            )?;
            Surface::Sphere(Sphere::new(*sph.frame(), r_new, &p)?)
        }
        Surface::Torus(tor) => {
            let (r_maj, r_min) = tor.radii();
            let r_min_new = r_min + d_surf;
            require_strictly_positive(
                r_min_new,
                p.linear() * 16.0,
                "toroidal sheet offset collapses minor radius",
            )?;
            require_strictly_positive(
                r_maj - r_min_new,
                p.linear() * 16.0,
                "toroidal sheet offset self-intersects major axis",
            )?;
            Surface::Torus(Torus::new(*tor.frame(), r_maj, r_min_new, &p)?)
        }
        _ => {
            return Err(Error::unimplemented(
                "sheet offset is not implemented for procedural surfaces",
            ));
        }
    };

    let map_point = |pt: Point3| -> Result<Point3> {
        let q = match &surf {
            Surface::Plane(pl) => pt + pl.frame().z() * d_surf,
            Surface::Cylinder(cyl) => {
                let o = cyl.frame().origin();
                let z = cyl.frame().z();
                let rel = pt - o;
                let v = rel.dot(z);
                let rad = rel - z * v;
                let scale = (cyl.radius() + d_surf) / cyl.radius();
                o + z * v + rad * scale
            }
            Surface::Cone(cone) => {
                let (r0, alpha) = cone.shape();
                let o = cone.frame().origin();
                let z = cone.frame().z();
                let rel = pt - o;
                let v = rel.dot(z);
                let rad = rel - z * v;
                let r_cur = (r0 + v * alpha.tan()).max(p.solver());
                let r_hat = rad * (1.0 / r_cur);
                let n_unit = r_hat * alpha.cos() - z * alpha.sin();
                pt + n_unit * d_surf
            }
            Surface::Sphere(sph) => {
                let c = sph.frame().origin();
                let scale = (sph.radius() + d_surf) / sph.radius();
                c + (pt - c) * scale
            }
            Surface::Torus(tor) => {
                let (r_maj, r_min) = tor.radii();
                let o = tor.frame().origin();
                let z = tor.frame().z();
                let rel = pt - o;
                let z_part = rel.dot(z);
                let xy_vec = rel - z * z_part;
                let xy_len = xy_vec.length().max(p.solver());
                let r_hat = xy_vec * (1.0 / xy_len);
                let tube_center = o + r_hat * r_maj;
                let tube_vec = pt - tube_center;
                let scale = (r_min + d_surf) / r_min;
                tube_center + tube_vec * scale
            }
            _ => pt,
        };
        if [q.x, q.y, q.z]
            .iter()
            .any(|x| !x.is_finite() || x.abs() > p.size() * 0.5)
        {
            return Err(Error::invalid_argument(
                "offset sheet point outside session size",
            ));
        }
        Ok(q)
    };

    let map_curve = |eid: EdgeId, old_curve: &Curve| -> Result<Curve> {
        let er = edge_effective_range(model, eid)?;
        match (&surf, old_curve) {
            (Surface::Plane(pl), _) => translate_curve(old_curve, pl.frame().z() * d_surf, &p),
            (Surface::Sphere(sph), _) => {
                let scale = (sph.radius() + d_surf) / sph.radius();
                scale_curve_uniform(old_curve, sph.frame().origin(), scale, &p)
            }
            (Surface::Cylinder(cyl), Curve::Line(ln)) => {
                if ln.direction().cross(cyl.frame().z()).length() <= p.angular() * 16.0 {
                    Ok(Curve::Line(Line::new(
                        map_point(ln.origin())?,
                        ln.direction(),
                        &p,
                    )?))
                } else {
                    let scale = (cyl.radius() + d_surf) / cyl.radius();
                    let o = cyl.frame().origin();
                    let z = cyl.frame().z();
                    Ok(Curve::BCurve(fit_hermite_curve_3d(er, 32, |t| {
                        let d = eval_curve_raw(old_curve, t)?;
                        let rel = d.point - o;
                        let vz = rel.dot(z);
                        let pt_n = o + z * vz + (rel - z * vz) * scale;
                        let d1_z = d.d1.dot(z);
                        let d1_n = z * d1_z + (d.d1 - z * d1_z) * scale;
                        Ok((pt_n, d1_n))
                    })?))
                }
            }
            (Surface::Cylinder(cyl), Curve::Circle(c))
                if c.frame().z().cross(cyl.frame().z()).length() <= p.angular() * 16.0 =>
            {
                Ok(Curve::Circle(Circle::new(
                    *c.frame(),
                    cyl.radius() + d_surf,
                    &p,
                )?))
            }
            (Surface::Cylinder(cyl), Curve::BCurve(bc)) => {
                let scale = (cyl.radius() + d_surf) / cyl.radius();
                let o = cyl.frame().origin();
                let z = cyl.frame().z();
                let pts: Vec<Point3> = bc
                    .points()
                    .iter()
                    .map(|&pt| {
                        let rel = pt - o;
                        let vz = rel.dot(z);
                        o + z * vz + (rel - z * vz) * scale
                    })
                    .collect();
                Ok(Curve::BCurve(BCurve::new(
                    bc.degree(),
                    bc.knots().to_vec(),
                    pts,
                    bc.weights().map(|w| w.to_vec()),
                )?))
            }
            (Surface::Cone(cone), Curve::Circle(c))
                if c.frame().z().cross(cone.frame().z()).length() <= p.angular() * 16.0 =>
            {
                let (r0, alpha) = cone.shape();
                let v = (c.frame().origin() - cone.frame().origin()).dot(cone.frame().z());
                let r_new = r0 + v * alpha.tan() + d_surf * alpha.cos();
                let o_new = c.frame().origin() - cone.frame().z() * (d_surf * alpha.sin());
                let nf = Frame::new(o_new, c.frame().z(), c.frame().x(), &p)?;
                Ok(Curve::Circle(Circle::new(nf, r_new, &p)?))
            }
            (Surface::Cone(cone), Curve::Line(ln)) => {
                let (_, alpha) = cone.shape();
                let z = cone.frame().z();
                if (ln.direction().dot(z).abs() - alpha.cos()).abs() <= p.angular() * 64.0 {
                    let mid = ln.eval(0.5 * (er.lo + er.hi)).point;
                    let mid_mapped = map_point(mid)?;
                    let shift = mid_mapped - mid;
                    Ok(Curve::Line(Line::new(
                        ln.origin() + shift,
                        ln.direction(),
                        &p,
                    )?))
                } else {
                    Ok(Curve::BCurve(fit_hermite_curve_3d(er, 48, |t| {
                        let h_dt = (er.hi - er.lo) * 0.0001;
                        let pt_c = map_point(eval_curve_raw(old_curve, t)?.point)?;
                        let pt_p = map_point(eval_curve_raw(old_curve, t + h_dt)?.point)?;
                        let pt_m = map_point(eval_curve_raw(old_curve, t - h_dt)?.point)?;
                        Ok((pt_c, (pt_p - pt_m) * (0.5 / h_dt)))
                    })?))
                }
            }
            (Surface::Torus(tor), Curve::Circle(c))
                if c.frame().z().cross(tor.frame().z()).length() <= p.angular() * 16.0 =>
            {
                let sample = c.eval(0.0).point;
                let mapped = map_point(sample)?;
                let o = tor.frame().origin();
                let z = tor.frame().z();
                let rel = mapped - o;
                let vz = rel.dot(z);
                let r_new = (rel - z * vz).length();
                let nf = Frame::new(o + z * vz, c.frame().z(), c.frame().x(), &p)?;
                Ok(Curve::Circle(Circle::new(nf, r_new, &p)?))
            }
            (Surface::Torus(tor), Curve::Circle(c))
                if c.frame().z().dot(tor.frame().z()).abs() <= p.angular() * 16.0
                    && (c.radius() - tor.radii().1).abs() <= p.default_local() * 4.0 =>
            {
                Ok(Curve::Circle(Circle::new(
                    *c.frame(),
                    tor.radii().1 + d_surf,
                    &p,
                )?))
            }
            _ => Ok(Curve::BCurve(fit_hermite_curve_3d(er, 48, |t| {
                let h_dt = (er.hi - er.lo) * 0.0001;
                let pt_c = map_point(eval_curve_raw(old_curve, t)?.point)?;
                let pt_p = map_point(eval_curve_raw(old_curve, t + h_dt)?.point)?;
                let pt_m = map_point(eval_curve_raw(old_curve, t - h_dt)?.point)?;
                Ok((pt_c, (pt_p - pt_m) * (0.5 / h_dt)))
            })?)),
        }
    };

    // Snapshot mapped entities before opening transaction on `model`.
    let mut mapped_verts: HashMap<VertexId, Vertex> = HashMap::new();
    for vid in model.body_vertices(sheet)? {
        let v = model.vertex(vid)?;
        mapped_verts.insert(
            vid,
            Vertex {
                point: map_point(v.point)?,
                tolerance: v.tolerance,
            },
        );
    }

    type MappedEdgeEntry = (
        Option<VertexId>,
        Option<VertexId>,
        Curve,
        Option<gensolid_core::Tolerance>,
    );
    let mut mapped_edges: HashMap<EdgeId, MappedEdgeEntry> = HashMap::new();
    for eid in model.body_edges(sheet)? {
        let ed = model.edge(eid)?;
        let cid = ed
            .curve
            .ok_or_else(|| Error::invalid_argument("sheet edge missing curve"))?;
        let nc = map_curve(eid, model.geom().curve(cid)?)?;
        mapped_edges.insert(eid, (ed.start, ed.end, nc, ed.tolerance));
    }

    let mut loops_data: Vec<Vec<(EdgeId, Sense, Option<FinGeometry>)>> = Vec::new();
    for &lid in &fc.loops {
        let lp = model.loop_(lid)?;
        let mut fins_vec = Vec::with_capacity(lp.fins.len());
        for &fin_id in &lp.fins {
            let fin = model.fin(fin_id)?;
            let mut fg_opt = model.fin_geometry(fin_id)?.cloned();
            if v_shift_cone != 0.0
                && let Some(fg) = &mut fg_opt
            {
                let shifted_pts: Vec<Point3> = fg
                    .pcurve
                    .points()
                    .iter()
                    .map(|&uv| Point3::new(uv.x, uv.y - v_shift_cone, uv.z))
                    .collect();
                fg.pcurve = BCurve::new(
                    fg.pcurve.degree(),
                    fg.pcurve.knots().to_vec(),
                    shifted_pts,
                    fg.pcurve.weights().map(|w| w.to_vec()),
                )?;
            }
            fins_vec.push((fin.edge, fin.sense, fg_opt));
        }
        loops_data.push(fins_vec);
    }

    model.transaction(|m| {
        let new_body = {
            let mut raw = m.raw();
            let b = raw.insert_body(Body {
                kind: BodyKind::Sheet,
                regions: Vec::new(),
            })?;
            let empty = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;
            let sh = raw.insert_shell(Shell {
                region: empty,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            raw.region_mut(empty)?.shells.push(sh);
            raw.body_mut(b)?.regions.push(empty);

            let mut v_id_map = HashMap::new();
            for (old_vid, v_rec) in mapped_verts {
                v_id_map.insert(old_vid, raw.insert_vertex(v_rec)?);
            }
            let mut e_id_map = HashMap::new();
            for (old_eid, (sv, ev, curve, tol)) in mapped_edges {
                let cid = raw.geom_mut().add_curve(curve)?;
                let ne = raw.insert_edge(Edge {
                    fins: Vec::new(),
                    start: sv.map(|v| v_id_map[&v]),
                    end: ev.map(|v| v_id_map[&v]),
                    curve: Some(cid),
                    tolerance: tol,
                })?;
                e_id_map.insert(old_eid, ne);
            }

            let new_sid = raw.geom_mut().add_surface(new_surface)?;
            let new_fid = raw.insert_face(Face {
                front: Some(sh),
                back: None,
                loops: Vec::new(),
                surface: Some(new_sid),
                sense: fc.sense,
            })?;
            for fins_vec in loops_data {
                let lid = raw.insert_loop(Loop {
                    face: new_fid,
                    fins: Vec::new(),
                })?;
                for (old_eid, fin_sense, fg_opt) in fins_vec {
                    let ne = e_id_map[&old_eid];
                    let nfin = raw.insert_fin(Fin {
                        owner: lid,
                        edge: ne,
                        sense: fin_sense,
                    })?;
                    raw.loop_mut(lid)?.fins.push(nfin);
                    raw.edge_mut(ne)?.fins.push(nfin);
                    if let Some(fg) = fg_opt {
                        raw.set_fin_geometry(nfin, fg)?;
                    }
                }
                raw.face_mut(new_fid)?.loops.push(lid);
            }
            raw.shell_mut(sh)?.faces.push(new_fid);
            b
        };
        body_check_complete(m, new_body)?;
        Ok(new_body)
    })
}

#[derive(Clone)]
struct DetectedCylinder {
    base_frame: Frame,
    radius: f64,
    height: f64,
    f_bot: FaceId,
    f_top: FaceId,
}

#[derive(Clone)]
struct DetectedCone {
    base_frame: Frame,
    r_bot: f64,
    r_top: f64,
    height: f64,
    f_bot: Option<FaceId>,
    f_top: Option<FaceId>,
}

fn detect_right_cylinder(model: &Model, body: BodyId) -> Result<Option<DetectedCylinder>> {
    let p = model.precision();
    let fids = model.body_faces(body)?;
    if fids.len() != 3 {
        return Ok(None);
    }
    let mut cyl_opt: Option<(Cylinder, FaceId)> = None;
    let mut planes: Vec<(Plane, FaceId, Vec3)> = Vec::new();
    for &fid in &fids {
        let fc = model.face(fid)?;
        let Some(sid) = fc.surface else {
            return Ok(None);
        };
        let out = is_face_outward_on_solid(model, fid)?;
        let sign = if (fc.sense == Sense::Positive) == out {
            1.0
        } else {
            -1.0
        };
        match model.geom().surface(sid)? {
            Surface::Cylinder(c) => {
                if sign < 0.0 || cyl_opt.is_some() {
                    return Ok(None);
                }
                cyl_opt = Some((*c, fid));
            }
            Surface::Plane(pl) => {
                planes.push((*pl, fid, pl.frame().z() * sign));
            }
            _ => return Ok(None),
        }
    }
    let Some((cyl, _)) = cyl_opt else {
        return Ok(None);
    };
    if planes.len() != 2 {
        return Ok(None);
    }
    let z = cyl.frame().z();
    let o = cyl.frame().origin();
    let mut bot: Option<(f64, FaceId)> = None;
    let mut top: Option<(f64, FaceId)> = None;
    for (pl, fid, n_out) in planes {
        if n_out.cross(z).length() > p.angular() * 16.0 {
            return Ok(None);
        }
        let z_val = (pl.frame().origin() - o).dot(z);
        if n_out.dot(z) < 0.0 {
            bot = Some((z_val, fid));
        } else {
            top = Some((z_val, fid));
        }
    }
    let (Some((z_lo, f_bot)), Some((z_hi, f_top))) = (bot, top) else {
        return Ok(None);
    };
    if z_hi - z_lo <= p.linear() * 16.0 {
        return Ok(None);
    }
    let base_frame = Frame::new(o + z * z_lo, z, cyl.frame().x(), p)?;
    Ok(Some(DetectedCylinder {
        base_frame,
        radius: cyl.radius(),
        height: z_hi - z_lo,
        f_bot,
        f_top,
    }))
}

fn detect_right_cone(model: &Model, body: BodyId) -> Result<Option<DetectedCone>> {
    let p = model.precision();
    let fids = model.body_faces(body)?;
    if fids.len() != 2 && fids.len() != 3 {
        return Ok(None);
    }
    let mut cone_opt: Option<(Cone, FaceId)> = None;
    let mut planes: Vec<(Plane, FaceId, Vec3)> = Vec::new();
    for &fid in &fids {
        let fc = model.face(fid)?;
        let Some(sid) = fc.surface else {
            return Ok(None);
        };
        let out = is_face_outward_on_solid(model, fid)?;
        let sign = if (fc.sense == Sense::Positive) == out {
            1.0
        } else {
            -1.0
        };
        match model.geom().surface(sid)? {
            Surface::Cone(c) => {
                if sign < 0.0 || cone_opt.is_some() {
                    return Ok(None);
                }
                cone_opt = Some((*c, fid));
            }
            Surface::Plane(pl) => {
                planes.push((*pl, fid, pl.frame().z() * sign));
            }
            _ => return Ok(None),
        }
    }
    let Some((cone, _)) = cone_opt else {
        return Ok(None);
    };
    let (r0, alpha) = cone.shape();
    let z = cone.frame().z();
    let o = cone.frame().origin();

    // Along `cone.frame().z()`, radius grows as `r(v) = r0 + v * tan(alpha)`.
    let mut v_small_cap: Option<(f64, FaceId)> = None;
    let mut v_large_cap: Option<(f64, FaceId)> = None;
    for (pl, fid, n_out) in planes {
        if n_out.cross(z).length() > p.angular() * 16.0 {
            return Ok(None);
        }
        let v_val = (pl.frame().origin() - o).dot(z);
        if n_out.dot(z) < 0.0 {
            v_small_cap = Some((v_val, fid));
        } else {
            v_large_cap = Some((v_val, fid));
        }
    }
    let Some((v_hi, f_hi)) = v_large_cap else {
        return Ok(None);
    };
    let (v_lo, f_lo_opt, r_lo) = match v_small_cap {
        Some((v_s, f_s)) => (v_s, Some(f_s), r0 + v_s * alpha.tan()),
        None => {
            // Pointed cone: apex is at `r0 + v_apex * tan(alpha) == 0`.
            let v_apex = -r0 / alpha.tan();
            (v_apex, None, 0.0)
        }
    };
    let r_hi = r0 + v_hi * alpha.tan();
    let height = v_hi - v_lo;
    if height <= p.linear() * 16.0 || r_hi <= p.linear() * 16.0 || r_lo < -p.linear() * 4.0 {
        return Ok(None);
    }
    let base_frame = Frame::new(o + z * v_lo, z, cone.frame().x(), p)?;
    Ok(Some(DetectedCone {
        base_frame,
        r_bot: r_lo.max(0.0),
        r_top: r_hi,
        height,
        f_bot: f_lo_opt,
        f_top: Some(f_hi),
    }))
}

fn offset_curved_solid_into(
    dst: &mut Model,
    src: &Model,
    body: BodyId,
    distance: f64,
) -> Result<BodyId> {
    let p = *src.precision();
    let fids = src.body_faces(body)?;
    if fids.len() == 1 {
        let fid = fids[0];
        let sid = src
            .face(fid)?
            .surface
            .ok_or_else(|| Error::invalid_argument("solid face missing surface"))?;
        match src.geom().surface(sid)? {
            Surface::Sphere(sph) => {
                let r_new = sph.radius() + distance;
                require_strictly_positive(
                    r_new,
                    p.linear() * 16.0,
                    "sphere solid offset collapses radius",
                )?;
                return body_create_solid_sphere(dst, r_new, sph.frame());
            }
            Surface::Torus(tor) => {
                let (r_maj, r_min) = tor.radii();
                let r_min_new = r_min + distance;
                require_strictly_positive(
                    r_min_new,
                    p.linear() * 16.0,
                    "torus solid offset collapses minor radius",
                )?;
                require_strictly_positive(
                    r_maj - r_min_new,
                    p.linear() * 16.0,
                    "torus solid offset self-intersects major axis",
                )?;
                return body_create_solid_torus(dst, r_maj, r_min_new, tor.frame());
            }
            _ => {}
        }
    }

    if let Some(cyl) = detect_right_cylinder(src, body)? {
        let r_new = cyl.radius + distance;
        let h_new = cyl.height + 2.0 * distance;
        require_strictly_positive(
            r_new,
            p.linear() * 16.0,
            "cylinder solid offset collapses radius",
        )?;
        require_strictly_positive(
            h_new,
            p.linear() * 16.0,
            "cylinder solid offset collapses height",
        )?;
        let nf = Frame::new(
            cyl.base_frame.origin() - cyl.base_frame.z() * distance,
            cyl.base_frame.z(),
            cyl.base_frame.x(),
            &p,
        )?;
        return body_create_solid_cylinder(dst, r_new, h_new, &nf);
    }

    if let Some(cone) = detect_right_cone(src, body)? {
        let dr = cone.r_top - cone.r_bot;
        let alpha = dr.atan2(cone.height);
        let z = cone.base_frame.z();
        let o = cone.base_frame.origin();
        if cone.f_bot.is_some() {
            // Frustum with two planar caps:
            let h_new = cone.height + 2.0 * distance;
            let r_bot_new = cone.r_bot + distance * ((1.0 - alpha.sin()) / alpha.cos());
            let r_top_new = cone.r_top + distance * ((1.0 + alpha.sin()) / alpha.cos());
            require_strictly_positive(
                h_new,
                p.linear() * 16.0,
                "cone frustum offset collapses height",
            )?;
            require_strictly_positive(
                r_bot_new,
                p.linear() * 16.0,
                "cone frustum offset collapses small cap radius",
            )?;
            require_strictly_positive(
                r_top_new,
                p.linear() * 16.0,
                "cone frustum offset collapses large cap radius",
            )?;
            let nf = Frame::new(o - z * distance, z, cone.base_frame.x(), &p)?;
            return body_create_solid_cone(dst, r_bot_new, r_top_new, h_new, &nf);
        }
        // Pointed cone (`r_bot == 0`, apex at `o`):
        let apex_shift = -distance / alpha.sin();
        let h_new = cone.height + distance - apex_shift;
        let r_top_new = h_new * alpha.tan();
        require_strictly_positive(
            h_new,
            p.linear() * 16.0,
            "pointed cone offset collapses height",
        )?;
        require_strictly_positive(
            r_top_new,
            p.linear() * 16.0,
            "pointed cone offset collapses base radius",
        )?;
        let nf = Frame::new(o + z * apex_shift, z, cone.base_frame.x(), &p)?;
        return body_create_solid_cone(dst, 0.0, r_top_new, h_new, &nf);
    }

    Err(Error::unimplemented(
        "solid offset is currently supported for convex polyhedra, cylinders, cones, spheres, and tori",
    ))
}

/// Offset all supporting surfaces of a checked solid outward (`distance > 0`) or inward
/// (`distance < 0`), rejecting topological or radius/height collapse.
pub fn body_offset_solid(model: &mut Model, body: BodyId, distance: f64) -> Result<BodyId> {
    body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument("operation requires a solid"));
    }
    let p = *model.precision();
    validate_distance_finite(distance, &p)?;

    if is_all_planar_linear(model, body)? {
        return body_offset_planar(model, body, distance);
    }

    let mut scratch = Model::new(p);
    let temp = offset_curved_solid_into(&mut scratch, model, body, distance)?;
    let temp_faces = scratch.body_faces(temp)?;
    model.transaction(|m| {
        let new_body = {
            let mut raw = m.raw();
            let b = raw.insert_body(Body {
                kind: BodyKind::Solid,
                regions: Vec::new(),
            })?;
            let void_r = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;
            let mat_r = raw.insert_region(Region {
                body: b,
                solid: true,
                shells: Vec::new(),
            })?;
            let void_sh = raw.insert_shell(Shell {
                region: void_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            let mat_sh = raw.insert_shell(Shell {
                region: mat_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            raw.region_mut(void_r)?.shells.push(void_sh);
            raw.region_mut(mat_r)?.shells.push(mat_sh);
            raw.body_mut(b)?.regions = vec![void_r, mat_r];
            copy_faces_from_model_into_shells(
                m,
                Some(&scratch),
                &temp_faces,
                void_sh,
                Some(mat_sh),
                false,
            )?;
            b
        };
        body_check_complete(m, new_body)?;
        Ok(new_body)
    })
}

/// Hollow a checked solid into a closed wall of uniform `thickness` enclosing an internal
/// empty cavity region (`regions.len() == 3`), rejecting wall collapse.
pub fn body_hollow_solid(model: &mut Model, body: BodyId, thickness: f64) -> Result<BodyId> {
    body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument("operation requires a solid"));
    }
    let p = *model.precision();
    require_strictly_positive(
        thickness,
        p.linear(),
        "wall thickness must exceed precision",
    )?;

    if is_all_planar_linear(model, body)? {
        return body_hollow_planar(model, body, thickness);
    }

    let mut scratch = Model::new(p);
    let inner = offset_curved_solid_into(&mut scratch, model, body, -thickness)?;
    let outer_faces = model.body_faces(body)?;
    let inner_faces = scratch.body_faces(inner)?;

    model.transaction(|m| {
        let new_body = {
            let mut raw = m.raw();
            let b = raw.insert_body(Body {
                kind: BodyKind::Solid,
                regions: Vec::new(),
            })?;
            let void_r = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;
            let mat_r = raw.insert_region(Region {
                body: b,
                solid: true,
                shells: Vec::new(),
            })?;
            let cav_r = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;

            let inf_sh = raw.insert_shell(Shell {
                region: void_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            let mat_outer_sh = raw.insert_shell(Shell {
                region: mat_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            let cav_front_sh = raw.insert_shell(Shell {
                region: cav_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            let mat_cav_sh = raw.insert_shell(Shell {
                region: mat_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;

            raw.region_mut(void_r)?.shells.push(inf_sh);
            raw.region_mut(mat_r)?.shells = vec![mat_outer_sh, mat_cav_sh];
            raw.region_mut(cav_r)?.shells.push(cav_front_sh);
            raw.body_mut(b)?.regions = vec![void_r, mat_r, cav_r];

            copy_faces_into_shells(m, &outer_faces, inf_sh, Some(mat_outer_sh), false)?;
            copy_faces_from_model_into_shells(
                m,
                Some(&scratch),
                &inner_faces,
                cav_front_sh,
                Some(mat_cav_sh),
                true,
            )?;
            b
        };
        body_check_complete(m, new_body)?;
        Ok(new_body)
    })
}

#[allow(clippy::too_many_arguments)]
fn build_revolved_frustum_shell(
    model: &mut Model,
    base_frame: &Frame,
    r_bot_out: f64,
    r_top_out: f64,
    height: f64,
    open_bot: bool,
    open_top: bool,
    thickness: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let dr = r_top_out - r_bot_out;
    let slant = (dr * dr + height * height).sqrt();
    let cos_a = height / slant;

    let z_in_bot = if open_bot { 0.0 } else { thickness };
    let z_in_top = if open_top { height } else { height - thickness };
    let h_in = z_in_top - z_in_bot;
    require_strictly_positive(h_in, p.linear() * 16.0, "shell thickness collapses height")?;

    let r_in_bot = (r_bot_out + (dr / height) * z_in_bot) - thickness / cos_a;
    let r_in_top = (r_bot_out + (dr / height) * z_in_top) - thickness / cos_a;
    require_strictly_positive(
        r_in_bot,
        p.linear() * 16.0,
        "shell thickness collapses inner bottom radius",
    )?;
    require_strictly_positive(
        r_in_top,
        p.linear() * 16.0,
        "shell thickness collapses inner top radius",
    )?;

    let mut scratch = Model::new(p);
    let outer_b = body_create_solid_cone(&mut scratch, r_bot_out, r_top_out, height, base_frame)?;
    let in_frame = Frame::new(
        base_frame.origin() + base_frame.z() * z_in_bot,
        base_frame.z(),
        base_frame.x(),
        &p,
    )?;
    let inner_b = body_create_solid_cone(&mut scratch, r_in_bot, r_in_top, h_in, &in_frame)?;

    // Identify `[lat, bot, top]` faces and `[e_bot, e_top]` circles on a 3-face cylinder/frustum.
    let classify_3 =
        |b: BodyId, f_ref: &Frame| -> Result<(FaceId, FaceId, FaceId, EdgeId, EdgeId)> {
            let mut f_lat = None;
            let mut f_b = None;
            let mut f_t = None;
            let z = f_ref.z();
            for fid in scratch.body_faces(b)? {
                let sid = scratch
                    .face(fid)?
                    .surface
                    .ok_or_else(|| Error::internal("missing surface"))?;
                match scratch.geom().surface(sid)? {
                    Surface::Cylinder(_) | Surface::Cone(_) => f_lat = Some(fid),
                    Surface::Plane(pl) => {
                        let sign = if scratch.face(fid)?.sense == Sense::Positive {
                            1.0
                        } else {
                            -1.0
                        };
                        if (pl.frame().z() * sign).dot(z) < 0.0 {
                            f_b = Some(fid);
                        } else {
                            f_t = Some(fid);
                        }
                    }
                    _ => {}
                }
            }
            let (Some(fl), Some(fb), Some(ft)) = (f_lat, f_b, f_t) else {
                return Err(Error::internal("unexpected primitive face layout"));
            };
            let eb = scratch
                .fin(scratch.loop_(scratch.face(fb)?.loops[0])?.fins[0])?
                .edge;
            let et = scratch
                .fin(scratch.loop_(scratch.face(ft)?.loops[0])?.fins[0])?
                .edge;
            Ok((fl, fb, ft, eb, et))
        };

    let (fl_out, fb_out, ft_out, eb_out, et_out) = classify_3(outer_b, base_frame)?;
    let (fl_in, fb_in, ft_in, _eb_in, _et_in) = classify_3(inner_b, &in_frame)?;

    let mut keep_out = vec![fl_out];
    let mut keep_in = vec![fl_in];
    if !open_bot {
        keep_out.push(fb_out);
        keep_in.push(fb_in);
    }
    if !open_top {
        keep_out.push(ft_out);
        keep_in.push(ft_in);
    }

    // Grab rim plane surfaces & circle curves when end caps are opened.
    let bot_rim_surf = Surface::Plane(Plane::new(*base_frame));
    let top_frame = Frame::new(
        base_frame.origin() + base_frame.z() * height,
        base_frame.z(),
        base_frame.x(),
        &p,
    )?;
    let top_rim_surf = Surface::Plane(Plane::new(top_frame));
    let cb_out = scratch
        .geom()
        .curve(
            scratch
                .edge(eb_out)?
                .curve
                .ok_or_else(|| Error::internal("no curve"))?,
        )?
        .clone();
    let ct_out = scratch
        .geom()
        .curve(
            scratch
                .edge(et_out)?
                .curve
                .ok_or_else(|| Error::internal("no curve"))?,
        )?
        .clone();

    model.transaction(|m| {
        let new_body = {
            let mut raw = m.raw();
            let b = raw.insert_body(Body {
                kind: BodyKind::Solid,
                regions: Vec::new(),
            })?;
            let void_r = raw.insert_region(Region {
                body: b,
                solid: false,
                shells: Vec::new(),
            })?;
            let mat_r = raw.insert_region(Region {
                body: b,
                solid: true,
                shells: Vec::new(),
            })?;
            let void_sh = raw.insert_shell(Shell {
                region: void_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            let mat_sh = raw.insert_shell(Shell {
                region: mat_r,
                faces: Vec::new(),
                wire_edges: Vec::new(),
                acorn_vertices: Vec::new(),
            })?;
            raw.region_mut(void_r)?.shells.push(void_sh);
            raw.region_mut(mat_r)?.shells.push(mat_sh);
            raw.body_mut(b)?.regions = vec![void_r, mat_r];

            copy_faces_from_model_into_shells(
                m,
                Some(&scratch),
                &keep_out,
                void_sh,
                Some(mat_sh),
                false,
            )?;
            copy_faces_from_model_into_shells(
                m,
                Some(&scratch),
                &keep_in,
                void_sh,
                Some(mat_sh),
                true,
            )?;

            // Find unmatched single-fin circular edges on `b` (`len == 1` iff its cap was opened!).
            let open_edges: Vec<EdgeId> = m
                .body_edges(b)?
                .into_iter()
                .filter(|&eid| m.edge(eid).is_ok_and(|ed| ed.fins.len() == 1))
                .collect();

            let find_open_edge = |m_ref: &Model, target_pt: Point3| -> Result<EdgeId> {
                for &eid in &open_edges {
                    let cid = m_ref
                        .edge(eid)?
                        .curve
                        .ok_or_else(|| Error::internal("missing curve"))?;
                    let pt = m_ref.geom().eval_curve(cid, 0.0)?.point;
                    if pt.distance(target_pt) <= p.default_local() * 4.0 {
                        return Ok(eid);
                    }
                }
                Err(Error::internal("open circular edge not found for rim face"))
            };

            if open_bot {
                let pt_out = eval_curve_raw(&cb_out, 0.0)?.point;
                let pt_in = Circle::new(*base_frame, r_in_bot, &p)?.eval(0.0).point;
                let e_out = find_open_edge(m, pt_out)?;
                let e_in = find_open_edge(m, pt_in)?;
                let s_out = m.fin(m.edge(e_out)?.fins[0])?.sense.reversed();
                let s_in = m.fin(m.edge(e_in)?.fins[0])?.sense.reversed();

                let mut raw = m.raw();
                let s_rim = raw.geom_mut().add_surface(bot_rim_surf)?;
                let f_rim = raw.insert_face(Face {
                    front: Some(void_sh),
                    back: Some(mat_sh),
                    loops: Vec::new(),
                    surface: Some(s_rim),
                    sense: Sense::Negative,
                })?;
                for (eid, fin_sense) in [(e_out, s_out), (e_in, s_in)] {
                    let lp = raw.insert_loop(Loop {
                        face: f_rim,
                        fins: Vec::new(),
                    })?;
                    let fin = raw.insert_fin(Fin {
                        owner: lp,
                        edge: eid,
                        sense: fin_sense,
                    })?;
                    raw.loop_mut(lp)?.fins.push(fin);
                    raw.edge_mut(eid)?.fins.push(fin);
                    raw.face_mut(f_rim)?.loops.push(lp);
                }
                raw.shell_mut(void_sh)?.faces.push(f_rim);
                raw.shell_mut(mat_sh)?.faces.push(f_rim);
            }

            if open_top {
                let pt_out = eval_curve_raw(&ct_out, 0.0)?.point;
                let pt_in = Circle::new(top_frame, r_in_top, &p)?.eval(0.0).point;
                let e_out = find_open_edge(m, pt_out)?;
                let e_in = find_open_edge(m, pt_in)?;
                let s_out = m.fin(m.edge(e_out)?.fins[0])?.sense.reversed();
                let s_in = m.fin(m.edge(e_in)?.fins[0])?.sense.reversed();

                let mut raw = m.raw();
                let s_rim = raw.geom_mut().add_surface(top_rim_surf)?;
                let f_rim = raw.insert_face(Face {
                    front: Some(void_sh),
                    back: Some(mat_sh),
                    loops: Vec::new(),
                    surface: Some(s_rim),
                    sense: Sense::Positive,
                })?;
                for (eid, fin_sense) in [(e_out, s_out), (e_in, s_in)] {
                    let lp = raw.insert_loop(Loop {
                        face: f_rim,
                        fins: Vec::new(),
                    })?;
                    let fin = raw.insert_fin(Fin {
                        owner: lp,
                        edge: eid,
                        sense: fin_sense,
                    })?;
                    raw.loop_mut(lp)?.fins.push(fin);
                    raw.edge_mut(eid)?.fins.push(fin);
                    raw.face_mut(f_rim)?.loops.push(lp);
                }
                raw.shell_mut(void_sh)?.faces.push(f_rim);
                raw.shell_mut(mat_sh)?.faces.push(f_rim);
            }

            b
        };
        body_check_complete(m, new_body)?;
        Ok(new_body)
    })
}

/// Shell a checked solid by removing one or more boundary faces (`open_faces`) and
/// offsetting all remaining faces inward by `thickness`. Supports convex planar solids
/// (single or multiple open faces) as well as right circular cylinders and frustum cones
/// with one or both planar end caps opened.
pub fn body_shell_solid(
    model: &mut Model,
    body: BodyId,
    open_faces: &[FaceId],
    thickness: f64,
) -> Result<BodyId> {
    body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument("operation requires a solid"));
    }
    if open_faces.is_empty() {
        return Err(Error::invalid_argument(
            "shelling requires at least one open face",
        ));
    }
    let p = *model.precision();
    require_strictly_positive(
        thickness,
        p.linear(),
        "wall thickness must exceed precision",
    )?;

    let all_faces = model.body_faces(body)?;
    for &of in open_faces {
        if !all_faces.contains(&of) {
            return Err(Error::invalid_argument("open face does not belong to body"));
        }
    }

    if is_all_planar_linear(model, body)? {
        if open_faces.len() == 1 {
            return body_shell_planar(model, body, open_faces[0], thickness);
        }
        return shell_multi_planar(model, body, open_faces, thickness);
    }

    if let Some(cyl) = detect_right_cylinder(model, body)? {
        let mut open_bot = false;
        let mut open_top = false;
        for &of in open_faces {
            if of == cyl.f_bot {
                open_bot = true;
            } else if of == cyl.f_top {
                open_top = true;
            } else {
                return Err(Error::unimplemented(
                    "shelling a cylinder by removing its curved lateral wall is unimplemented",
                ));
            }
        }
        return build_revolved_frustum_shell(
            model,
            &cyl.base_frame,
            cyl.radius,
            cyl.radius,
            cyl.height,
            open_bot,
            open_top,
            thickness,
        );
    }

    if let Some(cone) = detect_right_cone(model, body)?
        && let (Some(f_bot), Some(f_top)) = (cone.f_bot, cone.f_top)
    {
        let mut open_bot = false;
        let mut open_top = false;
        for &of in open_faces {
            if of == f_bot {
                open_bot = true;
            } else if of == f_top {
                open_top = true;
            } else {
                return Err(Error::unimplemented(
                    "shelling a cone frustum by removing its curved lateral wall is unimplemented",
                ));
            }
        }
        return build_revolved_frustum_shell(
            model,
            &cone.base_frame,
            cone.r_bot,
            cone.r_top,
            cone.height,
            open_bot,
            open_top,
            thickness,
        );
    }

    Err(Error::unimplemented(
        "shelling is currently supported for convex polyhedra and planar-capped cylinders/cones",
    ))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use gensolid_core::Precision;
    use gensolid_geom::{BSurface, Surface};
    use gensolid_math::{Frame, Point3, Vec3};
    use gensolid_topo::Model;
    use proptest::prelude::*;

    use crate::{
        body_ask_mass_properties, body_check_complete, body_create_sheet_surface,
        body_create_solid_block, body_create_solid_cone, body_create_solid_cylinder,
        body_create_solid_sphere, body_create_solid_torus,
    };

    use super::*;

    #[test]
    fn sheet_offsets_handle_analytic_and_doubly_curved_nurbs_and_reject_focal_collapse() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // 1. Cylindrical, conical, spherical, and toroidal extracted sheets:
        let cyl = body_create_solid_cylinder(&mut m, 1.5, 3.0, &Frame::WORLD).unwrap();
        let cyl_lat = m
            .body_faces(cyl)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(
                    m.geom()
                        .surface(m.face(f).unwrap().surface.unwrap())
                        .unwrap(),
                    Surface::Cylinder(_)
                )
            })
            .unwrap();
        let cyl_sheet = body_extract_face_sheet(&mut m, cyl, cyl_lat).unwrap();
        let cyl_off = body_offset_sheet_general(&mut m, cyl_sheet, 0.4).unwrap();
        body_check_complete(&m, cyl_off).unwrap();
        // Inward collapse beyond radius `-1.6` must fail cleanly:
        assert!(body_offset_sheet_general(&mut m, cyl_sheet, -1.6).is_err());

        let cone = body_create_solid_cone(&mut m, 1.8, 0.9, 2.4, &Frame::WORLD).unwrap();
        let cone_lat = m
            .body_faces(cone)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(
                    m.geom()
                        .surface(m.face(f).unwrap().surface.unwrap())
                        .unwrap(),
                    Surface::Cone(_)
                )
            })
            .unwrap();
        let cone_sheet = body_extract_face_sheet(&mut m, cone, cone_lat).unwrap();
        let cone_off = body_offset_sheet_general(&mut m, cone_sheet, 0.25).unwrap();
        body_check_complete(&m, cone_off).unwrap();

        let sph = body_create_solid_sphere(&mut m, 1.2, &Frame::WORLD).unwrap();
        let sph_f = m.body_faces(sph).unwrap()[0];
        let sph_sheet = body_extract_face_sheet(&mut m, sph, sph_f).unwrap();
        let sph_off = body_offset_sheet_general(&mut m, sph_sheet, 0.3).unwrap();
        body_check_complete(&m, sph_off).unwrap();
        assert!(body_offset_sheet_general(&mut m, sph_sheet, -1.25).is_err());

        let tor = body_create_solid_torus(&mut m, 2.5, 0.6, &Frame::WORLD).unwrap();
        let tor_f = m.body_faces(tor).unwrap()[0];
        let tor_sheet = body_extract_face_sheet(&mut m, tor, tor_f).unwrap();
        let tor_off = body_offset_sheet_general(&mut m, tor_sheet, 0.2).unwrap();
        body_check_complete(&m, tor_off).unwrap();
        assert!(body_offset_sheet_general(&mut m, tor_sheet, 2.0).is_err());

        // 2. Doubly-curved biquadratic dome `BSurface` sheet (`z = -0.125 - 0.125 * (x^2 + y^2)`):
        // Peak principal curvature at `(0, 0)` is `kappa = 0.25` -> focal radius `R_focal = 4.0` along `-Z`!
        let mut pts = Vec::new();
        for i in 0..3 {
            let x = -1.0 + (i as f64);
            for j in 0..3 {
                let y = -1.0 + (j as f64);
                let z = -0.25 * (x * x + y * y);
                pts.push(Point3::new(x, y, z));
            }
        }
        let dome_bs = BSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            3,
            3,
            pts,
            None,
        )
        .unwrap();
        let dome_sheet = body_create_sheet_surface(&mut m, &dome_bs).unwrap();
        // Safe offsets `+0.3` and `-0.5` (well below focal radius `4.0`) succeed:
        let dome_up = body_offset_sheet_general(&mut m, dome_sheet, 0.3).unwrap();
        body_check_complete(&m, dome_up).unwrap();
        let dome_dn = body_offset_sheet_general(&mut m, dome_sheet, -0.5).unwrap();
        body_check_complete(&m, dome_dn).unwrap();
        // Offset `-4.5` exceeds focal curvature radius `4.0` (umbilic inversion!) -> must be rejected!
        assert!(body_offset_sheet_general(&mut m, dome_sheet, -4.5).is_err());
    }

    #[test]
    fn curved_and_planar_solid_offsets_hollows_and_shells_match_exact_volumes() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // 1. Hollow sphere (`R = 2.0`, `t = 0.4` -> inner `1.6`):
        let sph = body_create_solid_sphere(&mut m, 2.0, &Frame::WORLD).unwrap();
        let h_sph = body_hollow_solid(&mut m, sph, 0.4).unwrap();
        body_check_complete(&m, h_sph).unwrap();
        assert_eq!(m.body(h_sph).unwrap().regions.len(), 3);
        let v_hsph = body_ask_mass_properties(&m, h_sph).unwrap().volume;
        let exp_hsph = (4.0 / 3.0) * PI * (2.0_f64.powi(3) - 1.6_f64.powi(3));
        assert!(
            (v_hsph - exp_hsph).abs() <= 0.001,
            "v_hsph={v_hsph}, exp={exp_hsph}"
        );

        // 2. Hollow torus (`R = 3.0`, `r = 0.9`, `t = 0.3` -> inner `r_in = 0.6`):
        let tor = body_create_solid_torus(&mut m, 3.0, 0.9, &Frame::WORLD).unwrap();
        let h_tor = body_hollow_solid(&mut m, tor, 0.3).unwrap();
        body_check_complete(&m, h_tor).unwrap();
        let v_htor = body_ask_mass_properties(&m, h_tor).unwrap().volume;
        let exp_htor = 2.0 * PI * PI * 3.0 * (0.9 * 0.9 - 0.6 * 0.6);
        assert!(
            (v_htor - exp_htor).abs() <= 0.002,
            "v_htor={v_htor}, exp={exp_htor}"
        );

        // 3. Cylindrical open cup (1 cap opened) AND open pipe (both caps opened):
        let cyl = body_create_solid_cylinder(&mut m, 1.5, 4.0, &Frame::WORLD).unwrap();
        let mut top_cap = None;
        let mut bot_cap = None;
        for fid in m.body_faces(cyl).unwrap() {
            let sid = m.face(fid).unwrap().surface.unwrap();
            if let Surface::Plane(_) = m.geom().surface(sid).unwrap() {
                if m.face(fid).unwrap().sense == Sense::Positive {
                    top_cap = Some(fid);
                } else {
                    bot_cap = Some(fid);
                }
            }
        }
        let cup = body_shell_solid(&mut m, cyl, &[top_cap.unwrap()], 0.3).unwrap();
        body_check_complete(&m, cup).unwrap();
        let v_cup = body_ask_mass_properties(&m, cup).unwrap().volume;
        let exp_cup = PI * 1.5 * 1.5 * 4.0 - PI * 1.2 * 1.2 * 3.7;
        assert!(
            (v_cup - exp_cup).abs() <= 0.001,
            "v_cup={v_cup}, exp={exp_cup}"
        );

        let pipe =
            body_shell_solid(&mut m, cyl, &[bot_cap.unwrap(), top_cap.unwrap()], 0.3).unwrap();
        body_check_complete(&m, pipe).unwrap();
        let v_pipe = body_ask_mass_properties(&m, pipe).unwrap().volume;
        let exp_pipe = PI * (1.5 * 1.5 - 1.2 * 1.2) * 4.0;
        assert!(
            (v_pipe - exp_pipe).abs() <= 0.001,
            "v_pipe={v_pipe}, exp={exp_pipe}"
        );

        // 4. Multi-face planar shelling: BOTH opposite faces (rectangular tube) AND adjacent faces (L-trough)!
        let blk = body_create_solid_block(&mut m, 4.0, 3.0, 5.0, &Frame::WORLD).unwrap();
        let mut z_neg = None;
        let mut z_pos = None;
        let mut y_neg = None;
        for fid in m.body_faces(blk).unwrap() {
            let sid = m.face(fid).unwrap().surface.unwrap();
            if let Surface::Plane(pl) = m.geom().surface(sid).unwrap() {
                let n = pl.frame().z()
                    * if m.face(fid).unwrap().sense == Sense::Positive {
                        1.0
                    } else {
                        -1.0
                    };
                if n.z < -0.9 {
                    z_neg = Some(fid);
                } else if n.z > 0.9 {
                    z_pos = Some(fid);
                } else if n.y < -0.9 {
                    y_neg = Some(fid);
                }
            }
        }
        let rect_tube =
            body_shell_solid(&mut m, blk, &[z_neg.unwrap(), z_pos.unwrap()], 0.4).unwrap();
        body_check_complete(&m, rect_tube).unwrap();
        let v_rtube = body_ask_mass_properties(&m, rect_tube).unwrap().volume;
        let exp_rtube = (4.0 * 3.0 - 3.2 * 2.2) * 5.0;
        assert!((v_rtube - exp_rtube).abs() <= p.linear() * 2000.0);

        let l_trough =
            body_shell_solid(&mut m, blk, &[z_pos.unwrap(), y_neg.unwrap()], 0.4).unwrap();
        body_check_complete(&m, l_trough).unwrap();
        let v_trough = body_ask_mass_properties(&m, l_trough).unwrap().volume;
        let exp_trough = 4.0 * 3.0 * 5.0 - 3.2 * 2.6 * 4.6;
        assert!((v_trough - exp_trough).abs() <= p.linear() * 2000.0);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(12))]
        #[test]
        fn cylinder_cup_shell_and_hollow_in_random_frames_match_exact_volumes(
            radius in 1.2f64..2.8,
            height in 2.4f64..5.0,
            t_frac in 0.1f64..0.32,
            ox in -4.0f64..4.0,
            oy in -4.0f64..4.0,
            oz in -4.0f64..4.0,
            ax in -0.8f64..0.8,
            ay in -0.8f64..0.8,
        ) {
            let p = Precision::DEFAULT;
            let mut m = Model::new(p);
            let frame = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, 1.0), &p).unwrap();
            let cyl = body_create_solid_cylinder(&mut m, radius, height, &frame).unwrap();
            let t = radius.min(0.5 * height) * t_frac;

            let hollow = body_hollow_solid(&mut m, cyl, t).unwrap();
            body_check_complete(&m, hollow).unwrap();
            let v_hol = body_ask_mass_properties(&m, hollow).unwrap().volume;
            let exp_hol = PI * radius * radius * height
                - PI * (radius - t) * (radius - t) * (height - 2.0 * t);
            prop_assert!((v_hol - exp_hol).abs() <= 0.002, "v_hol={v_hol}, exp={exp_hol}");

            let top_cap = m
                .body_faces(cyl)
                .unwrap()
                .into_iter()
                .find(|&fid| {
                    let sid = m.face(fid).unwrap().surface.unwrap();
                    matches!(m.geom().surface(sid).unwrap(), Surface::Plane(_))
                        && m.face(fid).unwrap().sense == Sense::Positive
                })
                .unwrap();
            let cup = body_shell_solid(&mut m, cyl, &[top_cap], t).unwrap();
            body_check_complete(&m, cup).unwrap();
            let v_cup = body_ask_mass_properties(&m, cup).unwrap().volume;
            let exp_cup = PI * radius * radius * height
                - PI * (radius - t) * (radius - t) * (height - t);
            prop_assert!((v_cup - exp_cup).abs() <= 0.002, "v_cup={v_cup}, exp={exp_cup}");
        }
    }
}
