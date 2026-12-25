//! Exact rolling-ball edge fillets (`body_fillet_edges`) and symmetric setback chamfers
//! (`body_chamfer_edges`) on B-rep solids. Zero tessellation shortcuts; every output solid
//! is verified by `body_check_complete`.

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, SQRT_2, TAU};

use gensolid_core::{Error, Precision, Result};
use gensolid_geom::{
    BCurve, BSurface, Circle, Cone, Curve, Cylinder, Ellipse, Line, ParamRange, Plane, Sphere,
    Surface, Torus,
};
use gensolid_math::predicates::orient2d;
use gensolid_math::{Frame, Interval, Point2, Point3, Sign, Vec3};
use gensolid_topo::{
    Body, BodyId, BodyKind, Edge, EdgeId, Face, Fin, FinGeometry, Loop, Model, Region, Sense,
    Shell, Vertex,
};

use crate::planar::BooleanOperation;
use crate::{body_check_complete, boundary};

#[derive(Clone, Debug)]
struct ExactLoopEdge {
    curve: Curve,
    range: ParamRange,
    forward: bool,
    is_ring: bool,
}

impl ExactLoopEdge {
    fn line(a: Point3, b: Point3, p: &Precision) -> Result<Self> {
        let ln = Line::through(a, b, p)?;
        let r = ParamRange::bounded(0.0, ln.closest_param(b));
        Ok(Self {
            curve: Curve::Line(ln),
            range: r,
            forward: true,
            is_ring: false,
        })
    }

    fn eval_pt_d1(&self, t: f64) -> (Point3, Vec3) {
        match &self.curve {
            Curve::Line(c) => {
                let d = c.eval(t);
                (d.point, d.d1)
            }
            Curve::Circle(c) => {
                let d = c.eval(t);
                (d.point, d.d1)
            }
            Curve::Ellipse(c) => {
                let d = c.eval(t);
                (d.point, d.d1)
            }
            Curve::BCurve(c) => {
                let d = c.eval(t);
                (d.point, d.d1)
            }
            _ => (Point3::ORIGIN, Vec3::ZERO),
        }
    }

    fn mid_pt(&self) -> Point3 {
        self.eval_pt_d1(0.5 * (self.range.lo + self.range.hi)).0
    }
}

#[derive(Clone, Debug)]
struct ExactFaceSpec {
    surface: Surface,
    sense: Sense,
    loops: Vec<Vec<ExactLoopEdge>>,
}

fn unwrap_angle(raw: f64, prev: Option<f64>) -> f64 {
    match prev {
        Some(p) => p + ((raw - p + PI).rem_euclid(TAU) - PI),
        None => raw.rem_euclid(TAU),
    }
}

fn project_analytic_uv_exact(
    surface: &Surface,
    pt: Point3,
    prev: Option<Point2>,
    p: &Precision,
) -> Result<Point2> {
    let pu = prev.map(|q| q.x);
    let pv = prev.map(|q| q.y);
    match surface {
        Surface::Plane(pl) => {
            let loc = pl.frame().to_local(pt);
            Ok(Point2::new(loc.x, loc.y))
        }
        Surface::Cylinder(cyl) => {
            let loc = cyl.frame().to_local(pt);
            Ok(Point2::new(unwrap_angle(loc.y.atan2(loc.x), pu), loc.z))
        }
        Surface::Cone(cone) => {
            let loc = cone.frame().to_local(pt);
            Ok(Point2::new(unwrap_angle(loc.y.atan2(loc.x), pu), loc.z))
        }
        Surface::Sphere(sph) => {
            let loc = sph.frame().to_local(pt);
            let v = (loc.z / sph.radius()).clamp(-1.0, 1.0).asin();
            let rho = loc.x.hypot(loc.y);
            let u = if rho <= p.solver() * sph.radius() {
                pu.unwrap_or(0.0)
            } else {
                unwrap_angle(loc.y.atan2(loc.x), pu)
            };
            Ok(Point2::new(u, v))
        }
        Surface::Torus(tor) => {
            let loc = tor.frame().to_local(pt);
            let (maj, _) = tor.radii();
            let u = unwrap_angle(loc.y.atan2(loc.x), pu);
            let rho = loc.x.hypot(loc.y);
            let v = unwrap_angle(loc.z.atan2(rho - maj), pv);
            Ok(Point2::new(u, v))
        }
        Surface::BSurface(bs) => {
            let mut store = gensolid_geom::store::GeomStore::default();
            let sid = store.add_surface(Surface::BSurface(bs.clone()))?;
            let proj = store.project_to_surface(sid, pt, p)?;
            Ok(Point2::new(unwrap_angle(proj.u, pu), proj.v))
        }
        _ => Err(Error::unimplemented("procedural surface in blend builder")),
    }
}

fn build_exact_pcurve(
    surface: &Surface,
    curve: &Curve,
    range: ParamRange,
    p: &Precision,
) -> Result<BCurve> {
    if let Surface::Plane(pl) = surface
        && let Curve::Line(ln) = curve
    {
        let a = pl.frame().to_local(ln.eval(range.lo).point);
        let b = pl.frame().to_local(ln.eval(range.hi).point);
        return boundary::line(Point3::new(a.x, a.y, 0.0), Point3::new(b.x, b.y, 0.0));
    }

    let n_spans = 48usize;
    let dt = (range.hi - range.lo) / (n_spans as f64);
    let mut uv_nodes = Vec::with_capacity(n_spans + 1);
    let mut uv_tans = Vec::with_capacity(n_spans + 1);
    let mut prev: Option<Point2> = None;

    for k in 0..=n_spans {
        let t = if k == n_spans {
            range.hi
        } else {
            range.lo + (k as f64) * dt
        };
        let (pt, d1) = match curve {
            Curve::Line(c) => (c.eval(t).point, c.eval(t).d1),
            Curve::Circle(c) => (c.eval(t).point, c.eval(t).d1),
            Curve::Ellipse(c) => (c.eval(t).point, c.eval(t).d1),
            Curve::BCurve(c) => (c.eval(t).point, c.eval(t).d1),
            _ => return Err(Error::unimplemented("procedural curve in blend builder")),
        };
        let mut uv = project_analytic_uv_exact(surface, pt, prev, p)?;
        // Keep `v = 2π` on upper boundary of `[3π/2, 2π]` torus bands when needed:
        if let Surface::Torus(_) = surface
            && prev.is_none()
            && uv.y < 0.0
        {
            uv.y += TAU;
        }
        prev = Some(uv);
        uv_nodes.push(uv);

        let ds = match surface {
            Surface::Plane(s) => s.eval(uv.x, uv.y),
            Surface::Cylinder(s) => s.eval(uv.x, uv.y),
            Surface::Cone(s) => s.eval(uv.x, uv.y),
            Surface::Sphere(s) => s.eval(uv.x, uv.y),
            Surface::Torus(s) => s.eval(uv.x, uv.y),
            Surface::BSurface(s) => s.eval(uv.x, uv.y),
            _ => return Err(Error::unimplemented("procedural surface in blend builder")),
        };
        let c3 = d1 * (range.hi - range.lo);
        let g11 = ds.du.dot(ds.du);
        let g12 = ds.du.dot(ds.dv);
        let g22 = ds.dv.dot(ds.dv);
        let b1 = ds.du.dot(c3);
        let b2 = ds.dv.dot(c3);
        let det = g11 * g22 - g12 * g12;
        if det > p.solver() * p.solver() {
            uv_tans.push(Point2::new(
                (g22 * b1 - g12 * b2) / det,
                (g11 * b2 - g12 * b1) / det,
            ));
        } else {
            uv_tans.push(Point2::new(0.0, 0.0));
        }
    }

    let u0 = uv_nodes[0];
    let u1 = uv_nodes[n_spans];
    let mut straight = true;
    for (k, node) in uv_nodes.iter().enumerate() {
        let s = (k as f64) / (n_spans as f64);
        let lx = u0.x + (u1.x - u0.x) * s;
        let ly = u0.y + (u1.y - u0.y) * s;
        if (node.x - lx).hypot(node.y - ly) > p.solver() * 10.0 {
            straight = false;
            break;
        }
    }
    if straight && (u1.x - u0.x).hypot(u1.y - u0.y) > p.solver() {
        return boundary::line(Point3::new(u0.x, u0.y, 0.0), Point3::new(u1.x, u1.y, 0.0));
    }

    let h = 1.0 / (n_spans as f64);
    let mut ctrl = Vec::with_capacity(3 * n_spans + 1);
    let mut knots = Vec::with_capacity(3 * n_spans + 5);
    knots.extend([0.0, 0.0, 0.0, 0.0]);
    ctrl.push(Point3::new(uv_nodes[0].x, uv_nodes[0].y, 0.0));
    for k in 0..n_spans {
        let p0 = uv_nodes[k];
        let p1 = uv_nodes[k + 1];
        let mut t0 = uv_tans[k];
        let mut t1 = uv_tans[k + 1];
        if t0.x.hypot(t0.y) <= p.solver() {
            t0 = Point2::new((p1.x - p0.x) / h, (p1.y - p0.y) / h);
        }
        if t1.x.hypot(t1.y) <= p.solver() {
            t1 = Point2::new((p1.x - p0.x) / h, (p1.y - p0.y) / h);
        }
        ctrl.push(Point3::new(
            p0.x + t0.x * (h / 3.0),
            p0.y + t0.y * (h / 3.0),
            0.0,
        ));
        ctrl.push(Point3::new(
            p1.x - t1.x * (h / 3.0),
            p1.y - t1.y * (h / 3.0),
            0.0,
        ));
        ctrl.push(Point3::new(p1.x, p1.y, 0.0));
        if k + 1 < n_spans {
            let kv = ((k + 1) as f64) * h;
            knots.extend([kv, kv, kv]);
        }
    }
    knots.extend([1.0, 1.0, 1.0, 1.0]);
    BCurve::new(3, knots, ctrl, None)
}

fn assemble_exact_solid(m: &mut Model, specs: &[ExactFaceSpec]) -> Result<BodyId> {
    let p = *m.precision();
    let body = {
        let mut raw = m.raw();
        let b = raw.insert_body(Body {
            kind: BodyKind::Solid,
            regions: Vec::new(),
        })?;
        let void_reg = raw.insert_region(Region {
            body: b,
            solid: false,
            shells: Vec::new(),
        })?;
        let void_sh = raw.insert_shell(Shell {
            region: void_reg,
            faces: Vec::new(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        raw.region_mut(void_reg)?.shells.push(void_sh);
        raw.body_mut(b)?.regions.push(void_reg);

        let mat_reg = raw.insert_region(Region {
            body: b,
            solid: true,
            shells: Vec::new(),
        })?;
        let mat_sh = raw.insert_shell(Shell {
            region: mat_reg,
            faces: Vec::new(),
            wire_edges: Vec::new(),
            acorn_vertices: Vec::new(),
        })?;
        raw.region_mut(mat_reg)?.shells.push(mat_sh);
        raw.body_mut(b)?.regions.push(mat_reg);

        let weld_tol = p.default_local() * 1.5;
        let mut verts: Vec<(Point3, gensolid_topo::VertexId)> = Vec::new();
        let mut bounded_edges: Vec<(EdgeId, usize, usize, Point3, Curve, ParamRange, usize)> =
            Vec::new();
        let mut ring_edges: Vec<(EdgeId, Curve, [Point3; 3], usize)> = Vec::new();

        for fspec in specs {
            let sid = raw.geom_mut().add_surface(fspec.surface.clone())?;
            let fid = raw.insert_face(Face {
                front: Some(void_sh),
                back: Some(mat_sh),
                loops: Vec::new(),
                surface: Some(sid),
                sense: fspec.sense,
            })?;
            for lp in &fspec.loops {
                let lpid = raw.insert_loop(Loop {
                    face: fid,
                    fins: Vec::new(),
                })?;
                for e in lp {
                    if e.is_ring {
                        let q0 = e.eval_pt_d1(0.0).0;
                        let q1 = e.eval_pt_d1(2.094_395_1).0;
                        let q2 = e.eval_pt_d1(4.188_790_2).0;
                        let mut found = None;
                        for (ri, (_, _, spts, _)) in ring_edges.iter().enumerate() {
                            if spts[0].distance(q0) <= weld_tol
                                && spts[1].distance(q1) <= weld_tol
                                && spts[2].distance(q2) <= weld_tol
                            {
                                found = Some(ri);
                                break;
                            }
                        }
                        let (eid, scurve, fsense) = if let Some(ri) = found {
                            ring_edges[ri].3 += 1;
                            let sense = if e.forward {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            (ring_edges[ri].0, ring_edges[ri].1.clone(), sense)
                        } else {
                            let cid = raw.geom_mut().add_curve(e.curve.clone())?;
                            let eid = raw.insert_edge(Edge {
                                fins: Vec::new(),
                                start: None,
                                end: None,
                                curve: Some(cid),
                                tolerance: None,
                            })?;
                            let sense = if e.forward {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            ring_edges.push((eid, e.curve.clone(), [q0, q1, q2], 1));
                            (eid, e.curve.clone(), sense)
                        };
                        let pc =
                            build_exact_pcurve(&fspec.surface, &scurve, ParamRange::FULL_TURN, &p)?;
                        let fin_id = raw.insert_fin(Fin {
                            owner: lpid,
                            edge: eid,
                            sense: fsense,
                        })?;
                        raw.edge_mut(eid)?.fins.push(fin_id);
                        raw.loop_mut(lpid)?.fins.push(fin_id);
                        raw.set_fin_geometry(
                            fin_id,
                            FinGeometry {
                                pcurve: pc,
                                edge_range: ParamRange::FULL_TURN,
                            },
                        )?;
                    } else {
                        let p_lo = e.eval_pt_d1(e.range.lo).0;
                        let p_hi = e.eval_pt_d1(e.range.hi).0;
                        let p_mid = e.mid_pt();
                        let mut get_v = |pt: Point3| -> Result<usize> {
                            for (vi, &(vp, _)) in verts.iter().enumerate() {
                                if vp.distance(pt) <= weld_tol {
                                    return Ok(vi);
                                }
                            }
                            let vid = raw.insert_vertex(Vertex {
                                point: pt,
                                tolerance: None,
                            })?;
                            verts.push((pt, vid));
                            Ok(verts.len() - 1)
                        };
                        let v_lo = get_v(p_lo)?;
                        let v_hi = get_v(p_hi)?;
                        let mut found = None;
                        for (bi, &(_, vs, ve, bm, _, _, _)) in bounded_edges.iter().enumerate() {
                            if ((vs == v_lo && ve == v_hi) || (vs == v_hi && ve == v_lo))
                                && bm.distance(p_mid) <= weld_tol * 2.0
                            {
                                found = Some((bi, vs == v_lo));
                                break;
                            }
                        }
                        let (eid, scurve, srange, fsense) = if let Some((bi, same_poles)) = found {
                            bounded_edges[bi].6 += 1;
                            let sense = if e.forward == same_poles {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            (
                                bounded_edges[bi].0,
                                bounded_edges[bi].4.clone(),
                                bounded_edges[bi].5,
                                sense,
                            )
                        } else {
                            let cid = raw.geom_mut().add_curve(e.curve.clone())?;
                            let eid = raw.insert_edge(Edge {
                                fins: Vec::new(),
                                start: Some(verts[v_lo].1),
                                end: Some(verts[v_hi].1),
                                curve: Some(cid),
                                tolerance: None,
                            })?;
                            let sense = if e.forward {
                                Sense::Positive
                            } else {
                                Sense::Negative
                            };
                            bounded_edges.push((
                                eid,
                                v_lo,
                                v_hi,
                                p_mid,
                                e.curve.clone(),
                                e.range,
                                1,
                            ));
                            (eid, e.curve.clone(), e.range, sense)
                        };
                        let pc = build_exact_pcurve(&fspec.surface, &scurve, srange, &p)?;
                        let fin_id = raw.insert_fin(Fin {
                            owner: lpid,
                            edge: eid,
                            sense: fsense,
                        })?;
                        raw.edge_mut(eid)?.fins.push(fin_id);
                        raw.loop_mut(lpid)?.fins.push(fin_id);
                        raw.set_fin_geometry(
                            fin_id,
                            FinGeometry {
                                pcurve: pc,
                                edge_range: srange,
                            },
                        )?;
                    }
                }
                raw.face_mut(fid)?.loops.push(lpid);
            }
            raw.shell_mut(void_sh)?.faces.push(fid);
            raw.shell_mut(mat_sh)?.faces.push(fid);
        }

        if bounded_edges.iter().any(|b| b.6 != 2) || ring_edges.iter().any(|r| r.3 != 2) {
            return Err(Error::unimplemented(
                "blend topology produced unmatched or nonmanifold edges",
            ));
        }
        b
    };
    body_check_complete(m, body)?;
    Ok(body)
}

struct CylinderSolidInfo {
    base_frame: Frame,
    radius: f64,
    height: f64,
    bot_edge: EdgeId,
    top_edge: EdgeId,
}

fn detect_cylinder_solid(model: &Model, body: BodyId) -> Result<Option<CylinderSolidInfo>> {
    let p = model.precision();
    let fids = model.body_faces(body)?;
    let eids = model.body_edges(body)?;
    if fids.len() != 3 || eids.len() != 2 || !model.body_vertices(body)?.is_empty() {
        return Ok(None);
    }
    if eids.iter().any(|&e| {
        model
            .edge(e)
            .map_or(true, |ed| ed.start.is_some() || ed.end.is_some())
    }) {
        return Ok(None);
    }

    let mut opt_cyl = None;
    let mut plane_count = 0usize;
    for &fid in &fids {
        let Some(sid) = model.face(fid)?.surface else {
            return Ok(None);
        };
        match model.geom().surface(sid)? {
            Surface::Cylinder(c) => opt_cyl = Some(*c),
            Surface::Plane(_) => plane_count += 1,
            _ => return Ok(None),
        }
    }
    let Some(cyl) = opt_cyl else {
        return Ok(None);
    };
    if plane_count != 2 {
        return Ok(None);
    }

    let c0 = model
        .edge(eids[0])?
        .curve
        .ok_or_else(|| Error::invalid_argument("edge missing curve"))?;
    let c1 = model
        .edge(eids[1])?
        .curve
        .ok_or_else(|| Error::invalid_argument("edge missing curve"))?;
    let p0 = model.geom().eval_curve(c0, 0.0)?.point;
    let p1 = model.geom().eval_curve(c1, 0.0)?.point;
    let z0 = cyl.frame().to_local(p0).z;
    let z1 = cyl.frame().to_local(p1).z;
    let (v_bot, v_top, bot_edge, top_edge) = if z0 <= z1 {
        (z0, z1, eids[0], eids[1])
    } else {
        (z1, z0, eids[1], eids[0])
    };
    let height = v_top - v_bot;
    if height <= p.linear() {
        return Ok(None);
    }
    let base_origin = cyl.frame().origin() + cyl.frame().z() * v_bot;
    let base_frame = Frame::new(base_origin, cyl.frame().z(), cyl.frame().x(), p)?;
    Ok(Some(CylinderSolidInfo {
        base_frame,
        radius: cyl.radius(),
        height,
        bot_edge,
        top_edge,
    }))
}

/// Build an exact rational NURBS surface of revolution for a quarter-circle arc in `(rho, z)`
/// from `(r0, z0)` with tangent `(dr0, dz0)` to `(r1, z1)` around `base_frame` (`u in [0, TAU]`,
/// `v in [0, 1]`), used when `major <= minor` (`0.5 * R <= r < R`) on a cylinder cap fillet.
fn build_quarter_torus_bsurface(
    base_frame: &Frame,
    r0: f64,
    z0: f64,
    r_mid_ctrl: f64,
    z_mid_ctrl: f64,
    r1: f64,
    z1: f64,
) -> Result<BSurface> {
    // 4-span exact rational quadratic circle in `u` (`9` control points on `[0, TAU]`):
    let q = TAU * 0.25;
    let u_knots = vec![
        0.0,
        0.0,
        0.0,
        q,
        q,
        2.0 * q,
        2.0 * q,
        3.0 * q,
        3.0 * q,
        TAU,
        TAU,
        TAU,
    ];
    let v_knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let u_dirs: [(f64, f64, f64); 9] = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, FRAC_1_SQRT_2),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, FRAC_1_SQRT_2),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, FRAC_1_SQRT_2),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, FRAC_1_SQRT_2),
        (1.0, 0.0, 1.0),
    ];
    let prof = [
        (r0, z0, 1.0),
        (r_mid_ctrl, z_mid_ctrl, FRAC_1_SQRT_2),
        (r1, z1, 1.0),
    ];
    let mut pts = Vec::with_capacity(27);
    let mut wts = Vec::with_capacity(27);
    for &(cx, sy, wu) in &u_dirs {
        for &(rad, zz, wv) in &prof {
            let pt = base_frame.origin()
                + base_frame.x() * (rad * cx)
                + base_frame.y() * (rad * sy)
                + base_frame.z() * zz;
            pts.push(pt);
            wts.push(wu * wv);
        }
    }
    BSurface::new(2, 2, u_knots, v_knots, 9, 3, pts, Some(wts))
}

fn chamfer_cylinder_caps(
    model: &mut Model,
    info: &CylinderSolidInfo,
    do_bot: bool,
    do_top: bool,
    d: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let r_cap = info.radius - d;
    let h_rem = info.height - (if do_bot { d } else { 0.0 }) - (if do_top { d } else { 0.0 });
    if r_cap <= p.linear() * 16.0 || h_rem <= p.linear() * 16.0 {
        return Err(Error::degenerate(
            "chamfer distance collapses an adjacent cylinder or cap face",
        ));
    }

    let o = info.base_frame.origin();
    let x = info.base_frame.x();
    let z = info.base_frame.z();
    let z_lo = if do_bot { d } else { 0.0 };
    let z_hi = if do_top { info.height - d } else { info.height };

    let f_bot_pl = info.base_frame;
    let f_lo = Frame::new(o + z * z_lo, z, x, &p)?;
    let f_hi = Frame::new(o + z * z_hi, z, x, &p)?;
    let f_top_pl = Frame::new(o + z * info.height, z, x, &p)?;

    let c_bot_disk = Curve::Circle(Circle::new(
        f_bot_pl,
        if do_bot { r_cap } else { info.radius },
        &p,
    )?);
    let c_cyl_lo = if do_bot {
        Curve::Circle(Circle::new(f_lo, info.radius, &p)?)
    } else {
        c_bot_disk.clone()
    };
    let c_top_disk = Curve::Circle(Circle::new(
        f_top_pl,
        if do_top { r_cap } else { info.radius },
        &p,
    )?);
    let c_cyl_hi = if do_top {
        Curve::Circle(Circle::new(f_hi, info.radius, &p)?)
    } else {
        c_top_disk.clone()
    };

    let ring = |c: Curve, fwd: bool| ExactLoopEdge {
        curve: c,
        range: ParamRange::FULL_TURN,
        forward: fwd,
        is_ring: true,
    };

    let mut specs = Vec::new();
    // Bottom planar disk:
    specs.push(ExactFaceSpec {
        surface: Surface::Plane(Plane::new(f_bot_pl)),
        sense: Sense::Negative,
        loops: vec![vec![ring(c_bot_disk.clone(), false)]],
    });
    if do_bot {
        specs.push(ExactFaceSpec {
            surface: Surface::Cone(Cone::new(f_bot_pl, r_cap, FRAC_PI_4, &p)?),
            sense: Sense::Positive,
            loops: vec![
                vec![ring(c_bot_disk, true)],
                vec![ring(c_cyl_lo.clone(), false)],
            ],
        });
    }
    specs.push(ExactFaceSpec {
        surface: Surface::Cylinder(Cylinder::new(f_bot_pl, info.radius, &p)?),
        sense: Sense::Positive,
        loops: vec![
            vec![ring(c_cyl_lo, true)],
            vec![ring(c_cyl_hi.clone(), false)],
        ],
    });
    if do_top {
        let cone_top_frame = Frame::new(o + z * info.height, -z, x, &p)?;
        specs.push(ExactFaceSpec {
            surface: Surface::Cone(Cone::new(cone_top_frame, r_cap, FRAC_PI_4, &p)?),
            sense: Sense::Positive,
            loops: vec![
                vec![ring(c_cyl_hi, true)],
                vec![ring(c_top_disk.clone(), false)],
            ],
        });
    }
    specs.push(ExactFaceSpec {
        surface: Surface::Plane(Plane::new(f_top_pl)),
        sense: Sense::Positive,
        loops: vec![vec![ring(c_top_disk, true)]],
    });

    model.transaction(|m| assemble_exact_solid(m, &specs))
}

fn fillet_cylinder_caps(
    model: &mut Model,
    info: &CylinderSolidInfo,
    do_bot: bool,
    do_top: bool,
    r: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let r_cap = info.radius - r;
    let h_rem = info.height - (if do_bot { r } else { 0.0 }) - (if do_top { r } else { 0.0 });
    if r_cap <= p.linear() * 16.0 || h_rem <= p.linear() * 16.0 {
        return Err(Error::degenerate(
            "fillet radius collapses an adjacent cylinder or cap face",
        ));
    }

    let o = info.base_frame.origin();
    let x = info.base_frame.x();
    let z = info.base_frame.z();
    let z_lo = if do_bot { r } else { 0.0 };
    let z_hi = if do_top { info.height - r } else { info.height };

    let f_bot_pl = info.base_frame;
    let f_lo = Frame::new(o + z * z_lo, z, x, &p)?;
    let f_hi = Frame::new(o + z * z_hi, z, x, &p)?;
    let f_top_pl = Frame::new(o + z * info.height, z, x, &p)?;

    let c_bot_disk = Curve::Circle(Circle::new(
        f_bot_pl,
        if do_bot { r_cap } else { info.radius },
        &p,
    )?);
    let c_cyl_lo = if do_bot {
        Curve::Circle(Circle::new(f_lo, info.radius, &p)?)
    } else {
        c_bot_disk.clone()
    };
    let c_top_disk = Curve::Circle(Circle::new(
        f_top_pl,
        if do_top { r_cap } else { info.radius },
        &p,
    )?);
    let c_cyl_hi = if do_top {
        Curve::Circle(Circle::new(f_hi, info.radius, &p)?)
    } else {
        c_top_disk.clone()
    };

    let ring = |c: Curve, fwd: bool| ExactLoopEdge {
        curve: c,
        range: ParamRange::FULL_TURN,
        forward: fwd,
        is_ring: true,
    };

    let mut specs = Vec::new();
    specs.push(ExactFaceSpec {
        surface: Surface::Plane(Plane::new(f_bot_pl)),
        sense: Sense::Negative,
        loops: vec![vec![ring(c_bot_disk.clone(), false)]],
    });
    if do_bot {
        let surf = if r_cap > r + p.linear() * 16.0 {
            let f_bot_tor = Frame::new(o + z * z_lo, -z, x, &p)?;
            Surface::Torus(Torus::new(f_bot_tor, r_cap, r, &p)?)
        } else {
            Surface::BSurface(build_quarter_torus_bsurface(
                &f_bot_pl,
                r_cap,
                0.0,
                info.radius,
                0.0,
                info.radius,
                r,
            )?)
        };
        specs.push(ExactFaceSpec {
            surface: surf,
            sense: Sense::Positive,
            loops: vec![
                vec![ring(c_bot_disk, true)],
                vec![ring(c_cyl_lo.clone(), false)],
            ],
        });
    }
    specs.push(ExactFaceSpec {
        surface: Surface::Cylinder(Cylinder::new(f_bot_pl, info.radius, &p)?),
        sense: Sense::Positive,
        loops: vec![
            vec![ring(c_cyl_lo, true)],
            vec![ring(c_cyl_hi.clone(), false)],
        ],
    });
    if do_top {
        let surf = if r_cap > r + p.linear() * 16.0 {
            Surface::Torus(Torus::new(f_hi, r_cap, r, &p)?)
        } else {
            Surface::BSurface(build_quarter_torus_bsurface(
                &f_bot_pl,
                info.radius,
                z_hi,
                info.radius,
                info.height,
                r_cap,
                info.height,
            )?)
        };
        specs.push(ExactFaceSpec {
            surface: surf,
            sense: Sense::Positive,
            loops: vec![
                vec![ring(c_cyl_hi, true)],
                vec![ring(c_top_disk.clone(), false)],
            ],
        });
    }
    specs.push(ExactFaceSpec {
        surface: Surface::Plane(Plane::new(f_top_pl)),
        sense: Sense::Positive,
        loops: vec![vec![ring(c_top_disk, true)]],
    });

    model.transaction(|m| assemble_exact_solid(m, &specs))
}

#[derive(Clone)]
struct PlanarFacePoly {
    points: Vec<Point3>,
    plane: Plane,
}

fn halfspace_dist(pl: &Plane, q: Point3) -> Interval {
    let o = pl.frame().origin();
    let n = pl.frame().z();
    (Interval::point(q.x) - Interval::point(o.x)) * Interval::point(n.x)
        + (Interval::point(q.y) - Interval::point(o.y)) * Interval::point(n.y)
        + (Interval::point(q.z) - Interval::point(o.z)) * Interval::point(n.z)
}

fn classify_plane_pt(pl: &Plane, q: Point3, p: &Precision) -> Sign {
    let d = halfspace_dist(pl, q);
    let t = Interval::point(p.default_local());
    if (d - t).sign() == Some(Sign::Positive) {
        Sign::Positive
    } else if (d + t).sign() == Some(Sign::Negative) {
        Sign::Negative
    } else {
        // Explicit tolerance fallback inside local boundary tube.
        Sign::Zero
    }
}

fn clip_convex_poly_by_plane(
    faces: &[PlanarFacePoly],
    cut: Plane,
    p: &Precision,
) -> Result<(Vec<PlanarFacePoly>, bool)> {
    let mut kept_faces = Vec::new();
    let mut cap_pts = Vec::new();

    for f in faces {
        let n = f.points.len();
        let signs: Vec<Sign> = f
            .points
            .iter()
            .map(|&q| classify_plane_pt(&cut, q, p))
            .collect();
        if signs.iter().all(|&s| s != Sign::Negative) {
            continue;
        }
        let mut ring = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            let a = f.points[i];
            let b = f.points[j];
            let sa = signs[i];
            let sb = signs[j];
            if sa != Sign::Positive {
                ring.push(a);
            }
            if sa == Sign::Zero {
                cap_pts.push(a);
            }
            if (sa == Sign::Negative && sb == Sign::Positive)
                || (sa == Sign::Positive && sb == Sign::Negative)
            {
                let da = (a - cut.frame().origin()).dot(cut.frame().z());
                let db = (b - cut.frame().origin()).dot(cut.frame().z());
                let denom = da - db;
                if denom.abs() <= p.solver() {
                    return Err(Error::degenerate(
                        "chamfer edge-plane intersection is singular",
                    ));
                }
                let t = (da / denom).clamp(0.0, 1.0);
                let hit = a + (b - a) * t;
                ring.push(hit);
                cap_pts.push(hit);
            }
        }
        // Deduplicate consecutive near-identical points:
        let mut clean = Vec::new();
        for q in ring {
            if !clean
                .last()
                .is_some_and(|&prev: &Point3| prev.distance(q) <= p.default_local() * 2.0)
            {
                clean.push(q);
            }
        }
        if clean.len() >= 2
            && clean[0].distance(*clean.last().unwrap_or(&clean[0])) <= p.default_local() * 2.0
        {
            clean.pop();
        }
        if clean.len() >= 3 {
            kept_faces.push(PlanarFacePoly {
                points: clean,
                plane: f.plane,
            });
        }
    }

    // Deduplicate `cap_pts` and sort CCW around `cut.frame().z()`:
    let mut unique_cap: Vec<Point3> = Vec::new();
    for q in cap_pts {
        if !unique_cap
            .iter()
            .any(|&u| u.distance(q) <= p.default_local() * 2.0)
        {
            unique_cap.push(q);
        }
    }
    if unique_cap.len() < 3 {
        return Ok((kept_faces, false));
    }
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;
    let inv = 1.0 / (unique_cap.len() as f64);
    for &q in &unique_cap {
        cx += q.x * inv;
        cy += q.y * inv;
        cz += q.z * inv;
    }
    let center = Point3::new(cx, cy, cz);
    let cap_frame = Frame::new(center, cut.frame().z(), unique_cap[0] - center, p)?;
    unique_cap.sort_by(|&a, &b| {
        let la = cap_frame.to_local(a);
        let lb = cap_frame.to_local(b);
        la.y.atan2(la.x).total_cmp(&lb.y.atan2(lb.x))
    });
    // Certify positive 2D area via exact `orient2d`:
    let p0_2d = {
        let l = cap_frame.to_local(unique_cap[0]);
        Point2::new(l.x, l.y)
    };
    let mut has_pos_area = false;
    for pair in unique_cap[1..].windows(2) {
        let l1 = cap_frame.to_local(pair[0]);
        let l2 = cap_frame.to_local(pair[1]);
        if orient2d(p0_2d, Point2::new(l1.x, l1.y), Point2::new(l2.x, l2.y)) == Some(Sign::Positive)
        {
            has_pos_area = true;
        }
    }
    if !has_pos_area {
        return Ok((kept_faces, false));
    }
    kept_faces.push(PlanarFacePoly {
        points: unique_cap,
        plane: Plane::new(cap_frame),
    });
    Ok((kept_faces, true))
}

struct DihedralEdgeInfo {
    p_start: Point3,
    p_end: Point3,
    t_hat: Vec3,
    length: f64,
    f1: gensolid_topo::FaceId,
    f2: gensolid_topo::FaceId,
    n1: Vec3,
    n2: Vec3,
    u1: Vec3,
    u2: Vec3,
}

fn extract_dihedral_edge_info(
    model: &Model,
    body: BodyId,
    eid: EdgeId,
) -> Result<DihedralEdgeInfo> {
    let p = model.precision();
    let body_edges = model.body_edges(body)?;
    if !body_edges.contains(&eid) {
        return Err(Error::invalid_argument("edge does not belong to body"));
    }
    let ed = model.edge(eid)?;
    let (Some(sv), Some(ev)) = (ed.start, ed.end) else {
        return Err(Error::unimplemented(
            "planar dihedral blend requires bounded straight edge",
        ));
    };
    let cid = ed
        .curve
        .ok_or_else(|| Error::invalid_argument("edge has no curve"))?;
    if !matches!(model.geom().curve(cid)?, Curve::Line(_)) {
        return Err(Error::unimplemented(
            "curved non-cylinder-cap edge blend is not supported yet",
        ));
    }
    if ed.fins.len() != 2 {
        return Err(Error::invalid_argument(
            "blend requires manifold 2-fin solid edge",
        ));
    }

    let material = |sh: Option<gensolid_topo::ShellId>| -> Result<bool> {
        match sh {
            Some(s) => Ok(model.region(model.shell(s)?.region)?.solid),
            None => Ok(false),
        }
    };

    let fin_a = model.fin(ed.fins[0])?;
    let fin_b = model.fin(ed.fins[1])?;
    let fa_id = model.loop_(fin_a.owner)?.face;
    let fb_id = model.loop_(fin_b.owner)?.face;
    if fa_id == fb_id {
        return Err(Error::invalid_argument("seam edge cannot be blended"));
    }

    let face_normal_and_dir = |fin: &Fin, fid: gensolid_topo::FaceId| -> Result<(Vec3, bool)> {
        let fc = model.face(fid)?;
        let out = material(fc.back)?;
        if out == material(fc.front)? {
            return Err(Error::invalid_argument("internal nonmanifold face on edge"));
        }
        let sid = fc
            .surface
            .ok_or_else(|| Error::invalid_argument("face missing surface"))?;
        let Surface::Plane(pl) = model.geom().surface(sid)? else {
            return Err(Error::unimplemented(
                "mixed curved-planar edge blend is only supported on cylinder caps",
            ));
        };
        let sign = if (fc.sense == Sense::Positive) == out {
            1.0
        } else {
            -1.0
        };
        let n = pl.frame().z() * sign;
        let sv_to_ev = (fin.sense == Sense::Positive) == out;
        Ok((n, sv_to_ev))
    };

    let (na, dir_a) = face_normal_and_dir(fin_a, fa_id)?;
    let (nb, dir_b) = face_normal_and_dir(fin_b, fb_id)?;
    if dir_a == dir_b {
        return Err(Error::invalid_argument(
            "inconsistent fin orientations on edge",
        ));
    }

    let p_sv = model.vertex(sv)?.point;
    let p_ev = model.vertex(ev)?.point;
    let (p_start, p_end, f1, n1, f2, n2) = if dir_a {
        (p_sv, p_ev, fa_id, na, fb_id, nb)
    } else {
        (p_sv, p_ev, fb_id, nb, fa_id, na)
    };
    let raw_t = p_end - p_start;
    let length = raw_t.length();
    let t_hat = raw_t
        .normalized(p.linear())
        .ok_or_else(|| Error::degenerate("zero-length edge"))?;

    // Check strict convexity: `(n1 × n2) · t_hat > 0`!
    let sin_dihedral = n1.cross(n2).dot(t_hat);
    if sin_dihedral <= p.angular() * 16.0 {
        return Err(Error::unimplemented(
            "blend requires strictly convex dihedral edges",
        ));
    }
    let u1 = n1
        .cross(t_hat)
        .normalized(0.0)
        .ok_or_else(|| Error::degenerate("singular face tangent u1"))?;
    let u2 = t_hat
        .cross(n2)
        .normalized(0.0)
        .ok_or_else(|| Error::degenerate("singular face tangent u2"))?;

    Ok(DihedralEdgeInfo {
        p_start,
        p_end,
        t_hat,
        length,
        f1,
        f2,
        n1,
        n2,
        u1,
        u2,
    })
}

fn read_convex_planar_faces(model: &Model, body: BodyId) -> Option<Vec<PlanarFacePoly>> {
    let p = model.precision();
    let fids = model.body_faces(body).ok()?;
    if fids.len() > 64 {
        return None;
    }
    let mut out = Vec::with_capacity(fids.len());
    for fid in fids {
        let pts = crate::edit::planar_polygon(model, fid).ok()?;
        if pts.len() < 3 {
            return None;
        }
        let a = pts[0];
        let b = pts[1];
        let c = pts[2];
        let frame = Frame::new(a, (b - a).cross(c - a), b - a, p).ok()?;
        out.push(PlanarFacePoly {
            points: pts,
            plane: Plane::new(frame),
        });
    }
    // Certify global convexity: every vertex must lie on the non-positive side of every face plane.
    for fp in &out {
        for other in &out {
            for &q in &other.points {
                if classify_plane_pt(&fp.plane, q, p) == Sign::Positive {
                    return None;
                }
            }
        }
    }
    Some(out)
}

fn chamfer_planar_solid(
    model: &mut Model,
    body: BodyId,
    unique_edges: &[EdgeId],
    distance: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let mut infos = Vec::with_capacity(unique_edges.len());
    for &eid in unique_edges {
        let info = extract_dihedral_edge_info(model, body, eid)?;
        infos.push(info);
    }

    // Validate local setback room against adjacent face extents along `u1` and `u2`:
    for info in &infos {
        for &(fid, u_dir) in &[(info.f1, info.u1), (info.f2, info.u2)] {
            let f_verts = model.loop_(model.face(fid)?.loops[0])?.fins.clone();
            let mut max_proj = 0.0_f64;
            for fin_id in f_verts {
                let (sv, ev) = model.fin_vertices(fin_id)?;
                if let Some(v) = sv {
                    max_proj = max_proj.max((model.vertex(v)?.point - info.p_start).dot(u_dir));
                }
                if let Some(v) = ev {
                    max_proj = max_proj.max((model.vertex(v)?.point - info.p_start).dot(u_dir));
                }
            }
            if distance >= max_proj - p.linear() * 16.0 {
                return Err(Error::degenerate(
                    "chamfer distance exceeds adjacent planar face width",
                ));
            }
        }
    }

    if let Some(mut poly_faces) = read_convex_planar_faces(model, body) {
        let orig_count = poly_faces.len();
        for info in &infos {
            let n_cham = (info.n1 + info.n2)
                .normalized(p.linear())
                .ok_or_else(|| Error::degenerate("degenerate opposite-normal chamfer"))?;
            let q_cham = info.p_start + info.u1 * distance;
            let cut_frame = Frame::new(q_cham, n_cham, info.t_hat, &p)?;
            let (next_faces, added) =
                clip_convex_poly_by_plane(&poly_faces, Plane::new(cut_frame), &p)?;
            if !added {
                return Err(Error::degenerate(
                    "chamfer plane failed to cut convex polyhedron",
                ));
            }
            poly_faces = next_faces;
        }
        if poly_faces.len() != orig_count + infos.len() {
            return Err(Error::degenerate(
                "chamfer distance collapsed an existing face of the solid",
            ));
        }

        return model.transaction(|m| {
            let mut vertices = Vec::new();
            let mut idx_faces = Vec::with_capacity(poly_faces.len());
            for f in &poly_faces {
                let mut f_idx = Vec::with_capacity(f.points.len());
                for &q in &f.points {
                    let pos = vertices
                        .iter()
                        .position(|&v: &Point3| v.distance(q) <= p.default_local() * 2.0);
                    let vi = match pos {
                        Some(i) => i,
                        None => {
                            vertices.push(q);
                            vertices.len() - 1
                        }
                    };
                    f_idx.push(vi);
                }
                idx_faces.push(f_idx);
            }
            let b = gensolid_topo::make_convex_polyhedron(m, &vertices, &idx_faces)?;
            body_check_complete(m, b)?;
            Ok(b)
        });
    }

    // Non-convex planar solid: subtract exact triangular/box chamfer cutters via `body_boolean`!
    model.transaction(|m| {
        let mut cur = body;
        for info in &infos {
            let n_cham = (info.n1 + info.n2)
                .normalized(p.linear())
                .ok_or_else(|| Error::degenerate("degenerate chamfer normal"))?;
            let q_cham = info.p_start + info.u1 * distance;
            let cutter_depth = distance * 4.0;
            let cutter_width = distance * 4.0;
            let cutter_len = info.length + distance * 4.0;
            let mid_edge = info.p_start + info.t_hat * (0.5 * info.length);
            let q_mid = mid_edge + n_cham * ((q_cham - mid_edge).dot(n_cham) + 0.5 * cutter_depth);
            let c_frame = Frame::new(q_mid, n_cham, info.t_hat, &p)?;
            let cutter =
                gensolid_topo::make_block(m, cutter_len, cutter_width, cutter_depth, &c_frame)?;
            let parts = crate::planar::body_boolean(m, cur, cutter, BooleanOperation::Difference)?;
            if parts.len() != 1 {
                return Err(Error::degenerate(
                    "chamfer disconnected or collapsed nonconvex solid",
                ));
            }
            cur = parts[0];
        }
        body_check_complete(m, cur)?;
        Ok(cur)
    })
}

struct OrthogonalBoxInfo {
    frame: Frame,
    half: [f64; 3],
    /// `edge_ids[ax][s1_idx][s2_idx]` where `ax in 0..3`, `s1_idx, s2_idx in 0..2` (`0 => -1, 1 => +1`),
    /// `ax1 = (ax + 1) % 3`, `ax2 = (ax + 2) % 3`.
    edge_ids: [[[EdgeId; 2]; 2]; 3],
}

fn detect_orthogonal_box(model: &Model, body: BodyId) -> Result<Option<OrthogonalBoxInfo>> {
    let p = model.precision();
    let fids = model.body_faces(body)?;
    let eids = model.body_edges(body)?;
    let vids = model.body_vertices(body)?;
    if fids.len() != 6 || eids.len() != 12 || vids.len() != 8 {
        return Ok(None);
    }

    let mut normals = Vec::with_capacity(6);
    for &fid in &fids {
        let fc = model.face(fid)?;
        let Some(sid) = fc.surface else {
            return Ok(None);
        };
        let Surface::Plane(pl) = model.geom().surface(sid)? else {
            return Ok(None);
        };
        let out = match fc.back {
            Some(s) => model.region(model.shell(s)?.region)?.solid,
            None => false,
        };
        let sign = if (fc.sense == Sense::Positive) == out {
            1.0
        } else {
            -1.0
        };
        normals.push(pl.frame().z() * sign);
    }

    // Pick `z_ax = normals[0]`, find an orthogonal `x_ax` among `normals[1..]`:
    let z_ax = normals[0];
    let Some(&x_ax) = normals[1..]
        .iter()
        .find(|&&n| n.dot(z_ax).abs() <= p.angular() * 16.0)
    else {
        return Ok(None);
    };
    let tmp_frame = Frame::new(Point3::ORIGIN, z_ax, x_ax, p)?;
    // Verify every face normal aligns with `±X`, `±Y`, or `±Z` of `tmp_frame`:
    for &n in &normals {
        let lx = n.dot(tmp_frame.x()).abs();
        let ly = n.dot(tmp_frame.y()).abs();
        let lz = n.dot(tmp_frame.z()).abs();
        let max_c = lx.max(ly).max(lz);
        if (max_c - 1.0).abs() > p.angular() * 32.0 {
            return Ok(None);
        }
    }

    let mut min_l = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_l = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &vid in &vids {
        let loc = tmp_frame.to_local(model.vertex(vid)?.point);
        min_l.x = min_l.x.min(loc.x);
        min_l.y = min_l.y.min(loc.y);
        min_l.z = min_l.z.min(loc.z);
        max_l.x = max_l.x.max(loc.x);
        max_l.y = max_l.y.max(loc.y);
        max_l.z = max_l.z.max(loc.z);
    }
    let center_loc = (min_l + max_l) * 0.5;
    let half = [
        0.5 * (max_l.x - min_l.x),
        0.5 * (max_l.y - min_l.y),
        0.5 * (max_l.z - min_l.z),
    ];
    if half.iter().any(|&h| h <= p.linear() * 4.0) {
        return Ok(None);
    }
    let center_world = tmp_frame.to_world(center_loc);
    let box_frame = Frame::new(center_world, tmp_frame.z(), tmp_frame.x(), p)?;

    // Verify all 8 vertices sit on `(±hx, ±hy, ±hz)`:
    for &vid in &vids {
        let l = box_frame.to_local(model.vertex(vid)?.point);
        if (l.x.abs() - half[0]).abs() > p.default_local() * 4.0
            || (l.y.abs() - half[1]).abs() > p.default_local() * 4.0
            || (l.z.abs() - half[2]).abs() > p.default_local() * 4.0
        {
            return Ok(None);
        }
    }

    let dummy = eids[0];
    let mut edge_ids = [[[dummy; 2]; 2]; 3];
    let mut assigned = [[[false; 2]; 2]; 3];

    for &eid in &eids {
        let ed = model.edge(eid)?;
        let (Some(sv), Some(ev)) = (ed.start, ed.end) else {
            return Ok(None);
        };
        let mid = box_frame.to_local(
            model.vertex(sv)?.point + (model.vertex(ev)?.point - model.vertex(sv)?.point) * 0.5,
        );
        let coords = [mid.x, mid.y, mid.z];
        let found_ax = coords
            .iter()
            .position(|c| c.abs() <= p.default_local() * 8.0);
        let Some(ax) = found_ax else {
            return Ok(None);
        };
        let ax1 = (ax + 1) % 3;
        let ax2 = (ax + 2) % 3;
        let i1 = usize::from(coords[ax1] > 0.0);
        let i2 = usize::from(coords[ax2] > 0.0);
        edge_ids[ax][i1][i2] = eid;
        assigned[ax][i1][i2] = true;
    }
    if assigned
        .iter()
        .flat_map(|a| a.iter().flat_map(|b| b.iter()))
        .any(|&ok| !ok)
    {
        return Ok(None);
    }

    Ok(Some(OrthogonalBoxInfo {
        frame: box_frame,
        half,
        edge_ids,
    }))
}

fn fillet_orthogonal_box(
    model: &mut Model,
    box_info: &OrthogonalBoxInfo,
    selected: &BTreeSet<EdgeId>,
    r: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let mut sel = [[[false; 2]; 2]; 3];
    for (ax, sel_ax) in sel.iter_mut().enumerate() {
        for (i1, sel_i1) in sel_ax.iter_mut().enumerate() {
            for (i2, sel_cell) in sel_i1.iter_mut().enumerate() {
                if selected.contains(&box_info.edge_ids[ax][i1][i2]) {
                    *sel_cell = true;
                    let ax1 = (ax + 1) % 3;
                    let ax2 = (ax + 2) % 3;
                    if r >= box_info.half[ax1] - p.linear() * 32.0
                        || r >= box_info.half[ax2] - p.linear() * 32.0
                    {
                        return Err(Error::degenerate(
                            "fillet radius collapses an adjacent planar face of the block",
                        ));
                    }
                }
            }
        }
    }
    // Also check along-edge shortening when perpendicular end edges are filleted:
    for ax in 0..3 {
        for i1 in 0..2 {
            for i2 in 0..2 {
                let ax1 = (ax + 1) % 3;
                let ax2 = (ax + 2) % 3;
                // Check if perpendicular edges at `s0 = -1` and `s0 = +1` trim this edge from both ends!
                let trim_neg = sel[ax1][i2][0] || sel[ax2][0][i1];
                let trim_pos = sel[ax1][i2][1] || sel[ax2][1][i1];
                let req = (if trim_neg { r } else { 0.0 }) + (if trim_pos { r } else { 0.0 });
                if req >= 2.0 * box_info.half[ax] - p.linear() * 32.0 {
                    return Err(Error::degenerate(
                        "fillet radius collapses edge length between opposite blends",
                    ));
                }
            }
        }
    }

    let axes = [box_info.frame.x(), box_info.frame.y(), box_info.frame.z()];
    let h = box_info.half;
    let origin = box_info.frame.origin();
    let world_pt =
        |c: [f64; 3]| -> Point3 { origin + axes[0] * c[0] + axes[1] * c[1] + axes[2] * c[2] };
    let is_edge_sel = |edge_ax: usize, c_full: [i32; 3]| -> bool {
        let ax1 = (edge_ax + 1) % 3;
        let ax2 = (edge_ax + 2) % 3;
        let i1 = usize::from(c_full[ax1] > 0);
        let i2 = usize::from(c_full[ax2] > 0);
        sel[edge_ax][i1][i2]
    };

    let mut specs: Vec<ExactFaceSpec> = Vec::new();

    // 1. Six planar box faces `(w, sw)`:
    for w in 0..3 {
        for &sw in &[-1i32, 1i32] {
            let (u_ax, v_ax) = if sw > 0 {
                ((w + 1) % 3, (w + 2) % 3)
            } else {
                ((w + 2) % 3, (w + 1) % 3)
            };
            let sw_f = sw as f64;
            let corners_uv = [(-1i32, -1i32), (1, -1), (1, 1), (-1, 1)];

            #[derive(Clone)]
            enum CornerFeat {
                Point(Point3),
                Arc {
                    p_in: Point3,
                    p_out: Point3,
                    edge: ExactLoopEdge,
                },
            }

            let mut feats = Vec::with_capacity(4);
            for &(su, sv) in &corners_uv {
                let mut c_sign = [0i32; 3];
                c_sign[u_ax] = su;
                c_sign[v_ax] = sv;
                c_sign[w] = sw;

                // Edge parallel to `V` at `u = su * hu` (pulls `u` inward by `r`):
                let f_u_inc = is_edge_sel(v_ax, c_sign);
                // Edge parallel to `U` at `v = sv * hv` (pulls `v` inward by `r`):
                let f_v_inc = is_edge_sel(u_ax, c_sign);
                // Perpendicular edge along `w` at `(su, sv)`:
                let f_perp = is_edge_sel(w, c_sign);

                let su_f = su as f64;
                let sv_f = sv as f64;

                if f_perp && !f_u_inc && !f_v_inc {
                    // Quarter-circle arc on this planar face!
                    let cu = su_f * (h[u_ax] - r);
                    let cv = sv_f * (h[v_ax] - r);
                    let cw = sw_f * h[w];
                    let mut center_c = [0.0; 3];
                    center_c[u_ax] = cu;
                    center_c[v_ax] = cv;
                    center_c[w] = cw;
                    let c_pt = world_pt(center_c);

                    // Determine incoming & outgoing tangent points in CCW order `[(-1,-1), (1,-1), (1,1), (-1,1)]`:
                    let (in_du, in_dv, out_du, out_dv) = match (su, sv) {
                        (-1, -1) => (-r, 0.0, 0.0, -r),
                        (1, -1) => (0.0, -r, r, 0.0),
                        (1, 1) => (r, 0.0, 0.0, r),
                        _ => (0.0, r, -r, 0.0),
                    };
                    let mut c_in = center_c;
                    c_in[u_ax] += in_du;
                    c_in[v_ax] += in_dv;
                    let mut c_out = center_c;
                    c_out[u_ax] += out_du;
                    c_out[v_ax] += out_dv;
                    let p_in = world_pt(c_in);
                    let p_out = world_pt(c_out);

                    // Build `Circle` with `x_cir = (p_in - c_pt) / r` and `z_cir = sw * axes[w]` so `+t` goes `p_in -> p_out` (`0..FRAC_PI_2`)!
                    let z_cir = axes[w] * sw_f;
                    let x_cir = p_in - c_pt;
                    let cir_frame = Frame::new(c_pt, z_cir, x_cir, &p)?;
                    let cir = Circle::new(cir_frame, r, &p)?;
                    feats.push(CornerFeat::Arc {
                        p_in,
                        p_out,
                        edge: ExactLoopEdge {
                            curve: Curve::Circle(cir),
                            range: ParamRange::bounded(0.0, FRAC_PI_2),
                            forward: true,
                            is_ring: false,
                        },
                    });
                } else {
                    let mut pt_c = [0.0; 3];
                    pt_c[u_ax] = su_f * (h[u_ax] - if f_u_inc { r } else { 0.0 });
                    pt_c[v_ax] = sv_f * (h[v_ax] - if f_v_inc { r } else { 0.0 });
                    pt_c[w] = sw_f * h[w];
                    feats.push(CornerFeat::Point(world_pt(pt_c)));
                }
            }

            let mut loop_edges = Vec::new();
            for i in 0..4 {
                let j = (i + 1) % 4;
                let end_i = match &feats[i] {
                    CornerFeat::Point(q) => *q,
                    CornerFeat::Arc { p_out, edge, .. } => {
                        loop_edges.push(edge.clone());
                        *p_out
                    }
                };
                let start_j = match &feats[j] {
                    CornerFeat::Point(q) => *q,
                    CornerFeat::Arc { p_in, .. } => *p_in,
                };
                if end_i.distance(start_j) > p.linear() * 2.0 {
                    loop_edges.push(ExactLoopEdge::line(end_i, start_j, &p)?);
                }
            }

            let mut pl_origin = [0.0; 3];
            pl_origin[w] = sw_f * h[w];
            let pl_frame = Frame::new(world_pt(pl_origin), axes[w] * sw_f, axes[u_ax], &p)?;
            specs.push(ExactFaceSpec {
                surface: Surface::Plane(Plane::new(pl_frame)),
                sense: Sense::Positive,
                loops: vec![loop_edges],
            });
        }
    }

    // 2. Cylinder blend faces on every selected edge `(ax, i1, i2)`:
    for (ax, sel_ax) in sel.iter().enumerate() {
        let ax1 = (ax + 1) % 3;
        let ax2 = (ax + 2) % 3;
        for (i1, sel_i1) in sel_ax.iter().enumerate() {
            for (i2, &is_sel) in sel_i1.iter().enumerate() {
                if !is_sel {
                    continue;
                }
                let s1 = if i1 == 0 { -1i32 } else { 1i32 };
                let s2 = if i2 == 0 { -1i32 } else { 1i32 };
                let s1_f = s1 as f64;
                let s2_f = s2 as f64;

                let mut c0_arr = [0.0; 3];
                c0_arr[ax1] = s1_f * (h[ax1] - r);
                c0_arr[ax2] = s2_f * (h[ax2] - r);
                let c0 = world_pt(c0_arr);

                // Choose `n_a` (`u = 0`) and `n_b` (`u = FRAC_PI_2`) so `(n_a × n_b) · axes[ax] = +1`:
                let (n_a, ax_face_a, s_face_a, n_b, ax_face_b, s_face_b) = if s1 * s2 > 0 {
                    (axes[ax1] * s1_f, ax1, s1, axes[ax2] * s2_f, ax2, s2)
                } else {
                    (axes[ax2] * s2_f, ax2, s2, axes[ax1] * s1_f, ax1, s1)
                };
                let cyl_frame = Frame::new(c0, axes[ax], n_a, &p)?;
                let cyl_surf = Surface::Cylinder(Cylinder::new(cyl_frame, r, &p)?);

                // Helper for end `s0 in {-1, +1}`:
                // On face `n_a` (`ax_face_a = s_face_a`), the perpendicular edge at `s0` runs along `ax_b_dir = 3 - ax - ax_face_a` (= `ax_face_b`)!
                let build_end_cap = |s0: i32| -> Result<(Point3, Point3, ExactLoopEdge)> {
                    let s0_f = s0 as f64;
                    let mut c_sign = [0i32; 3];
                    c_sign[ax] = s0;
                    c_sign[ax_face_a] = s_face_a;
                    c_sign[ax_face_b] = s_face_b;

                    let f_rail_a = is_edge_sel(ax_face_b, c_sign);
                    let f_rail_b = is_edge_sel(ax_face_a, c_sign);

                    let t_a = s0_f * (h[ax] - if f_rail_a { r } else { 0.0 });
                    let t_b = s0_f * (h[ax] - if f_rail_b { r } else { 0.0 });
                    let p_a = c0 + axes[ax] * t_a + n_a * r;
                    let p_b = c0 + axes[ax] * t_b + n_b * r;

                    let cap_edge = match (f_rail_a, f_rail_b) {
                        (false, false) | (true, true) => {
                            // Quarter-circle at `t = t_a == t_b`, `x = n_a`, `y = n_b` (`z = axes[ax]`):
                            // `+t` goes `p_a -> p_b` (`0..FRAC_PI_2`).
                            // For `s0 == -1` (bottom of cylinder), cylinder CCW wants `p_a -> p_b` (`forward = true`);
                            // for `s0 == +1` (top of cylinder), cylinder CCW wants `p_b -> p_a` (`forward = false`)!
                            let c_end = c0 + axes[ax] * t_a;
                            let cf = Frame::new(c_end, axes[ax], n_a, &p)?;
                            let cir = Circle::new(cf, r, &p)?;
                            ExactLoopEdge {
                                curve: Curve::Circle(cir),
                                range: ParamRange::bounded(0.0, FRAC_PI_2),
                                forward: s0 < 0,
                                is_ring: false,
                            }
                        }
                        (true, false) => {
                            // 2-edge miter: `p_b` is `V_outer` (`t_b = s0 * h[ax]`), `p_a` is `V_inner` (`t_a = s0 * (h[ax] - r)`)!
                            // Ellipse centered at `c_m = c0 + s0*(h[ax] - r)*axes[ax]`,
                            // major `sqrt(2)*r` along `(n_b + s0*axes[ax])/sqrt(2)` (`t=0 => p_b`),
                            // minor `r` along `n_a` (`t=FRAC_PI_2 => p_a`)!
                            let c_m = c0 + axes[ax] * t_a;
                            let maj_dir = (n_b + axes[ax] * s0_f) * FRAC_1_SQRT_2;
                            let min_dir = n_a;
                            let z_ell = maj_dir.cross(min_dir);
                            let ef = Frame::new(c_m, z_ell, maj_dir, &p)?;
                            let ell = Ellipse::new(ef, r * SQRT_2, r, &p)?;
                            // `+t` goes `p_b -> p_a`!
                            // Bottom (`s0 < 0`) wants `p_a -> p_b` (`forward = false`);
                            // Top (`s0 > 0`) wants `p_b -> p_a` (`forward = true`)!
                            ExactLoopEdge {
                                curve: Curve::Ellipse(ell),
                                range: ParamRange::bounded(0.0, FRAC_PI_2),
                                forward: s0 > 0,
                                is_ring: false,
                            }
                        }
                        (false, true) => {
                            // 2-edge miter: `p_a` is `V_outer` (`t_a = s0 * h[ax]`), `p_b` is `V_inner` (`t_b = s0 * (h[ax] - r)`)!
                            // Major `sqrt(2)*r` along `(n_a + s0*axes[ax])/sqrt(2)` (`t=0 => p_a`),
                            // minor `r` along `n_b` (`t=FRAC_PI_2 => p_b`)!
                            let c_m = c0 + axes[ax] * t_b;
                            let maj_dir = (n_a + axes[ax] * s0_f) * FRAC_1_SQRT_2;
                            let min_dir = n_b;
                            let z_ell = maj_dir.cross(min_dir);
                            let ef = Frame::new(c_m, z_ell, maj_dir, &p)?;
                            let ell = Ellipse::new(ef, r * SQRT_2, r, &p)?;
                            // `+t` goes `p_a -> p_b`!
                            // Bottom (`s0 < 0`) wants `p_a -> p_b` (`forward = true`);
                            // Top (`s0 > 0`) wants `p_b -> p_a` (`forward = false`)!
                            ExactLoopEdge {
                                curve: Curve::Ellipse(ell),
                                range: ParamRange::bounded(0.0, FRAC_PI_2),
                                forward: s0 < 0,
                                is_ring: false,
                            }
                        }
                    };
                    Ok((p_a, p_b, cap_edge))
                };

                let (pa_neg, pb_neg, cap_neg) = build_end_cap(-1)?;
                let (pa_pos, pb_pos, cap_pos) = build_end_cap(1)?;
                let rail_b = ExactLoopEdge::line(pb_neg, pb_pos, &p)?;
                let rail_a = ExactLoopEdge::line(pa_pos, pa_neg, &p)?;

                specs.push(ExactFaceSpec {
                    surface: cyl_surf,
                    sense: Sense::Positive,
                    loops: vec![vec![cap_neg, rail_b, cap_pos, rail_a]],
                });
            }
        }
    }

    // 3. Sphere octant corner patches at every vertex `(sx, sy, sz)` where all 3 edges are selected:
    for &sx in &[-1i32, 1i32] {
        for &sy in &[-1i32, 1i32] {
            for &sz in &[-1i32, 1i32] {
                let c_sign = [sx, sy, sz];
                if !(is_edge_sel(0, c_sign) && is_edge_sel(1, c_sign) && is_edge_sel(2, c_sign)) {
                    continue;
                }
                let sxf = sx as f64;
                let syf = sy as f64;
                let szf = sz as f64;
                let c_sph = world_pt([sxf * (h[0] - r), syf * (h[1] - r), szf * (h[2] - r)]);
                let oct_dir = axes[0] * sxf + axes[1] * syf + axes[2] * szf;
                let z_sph = axes[0] * sxf - axes[1] * syf;
                let sph_frame = Frame::new(c_sph, z_sph, oct_dir, &p)?;
                let sph_surf = Surface::Sphere(Sphere::new(sph_frame, r, &p)?);

                let vx = axes[0] * sxf;
                let vy = axes[1] * syf;
                let vz = axes[2] * szf;

                let make_arc = |u_from: Vec3, u_to: Vec3| -> Result<ExactLoopEdge> {
                    let z_c = u_from.cross(u_to);
                    let cf = Frame::new(c_sph, z_c, u_from, &p)?;
                    let cir = Circle::new(cf, r, &p)?;
                    Ok(ExactLoopEdge {
                        curve: Curve::Circle(cir),
                        range: ParamRange::bounded(0.0, FRAC_PI_2),
                        forward: true,
                        is_ring: false,
                    })
                };

                let tri_edges = if sx * sy * sz > 0 {
                    vec![make_arc(vx, vy)?, make_arc(vy, vz)?, make_arc(vz, vx)?]
                } else {
                    vec![make_arc(vx, vz)?, make_arc(vz, vy)?, make_arc(vy, vx)?]
                };

                specs.push(ExactFaceSpec {
                    surface: sph_surf,
                    sense: Sense::Positive,
                    loops: vec![tri_edges],
                });
            }
        }
    }

    model.transaction(|m| assemble_exact_solid(m, &specs))
}

/// Exact rolling-ball `Surface::Cylinder` fillet on vertex-disjoint straight convex dihedral
/// edges of arbitrary angle on a convex planar solid whose end-cap faces at the selected edge
/// endpoints are perpendicular to those edges (e.g. prisms and wedges).
fn fillet_disjoint_dihedral_edges(
    model: &mut Model,
    body: BodyId,
    unique_edges: &[EdgeId],
    r: f64,
) -> Result<BodyId> {
    let p = *model.precision();
    let mut infos = Vec::with_capacity(unique_edges.len());
    let mut used_verts = BTreeSet::new();
    for &eid in unique_edges {
        let ed = model.edge(eid)?;
        if let (Some(sv), Some(ev)) = (ed.start, ed.end)
            && (!used_verts.insert(sv) || !used_verts.insert(ev))
        {
            return Err(Error::unimplemented(
                "multi-edge vertex blend on general non-orthogonal polyhedra is not supported yet",
            ));
        }
        infos.push(extract_dihedral_edge_info(model, body, eid)?);
    }

    // Build per-edge rolling-ball parameters:
    struct PrismBlend {
        info: DihedralEdgeInfo,
        setback: f64,
        two_beta: f64,
        c_start: Point3,
        a1: Point3,
        b1: Point3,
        a2: Point3,
        b2: Point3,
    }

    let mut blends = Vec::with_capacity(infos.len());
    for info in infos {
        let cos_2b = info.n1.dot(info.n2).clamp(-0.999_999, 0.999_999);
        let two_beta = cos_2b.acos();
        let beta = 0.5 * two_beta;
        let setback = r * beta.tan();
        let bisector = (info.n1 + info.n2)
            .normalized(p.linear())
            .ok_or_else(|| Error::degenerate("singular dihedral bisector"))?;
        let c_start = info.p_start - bisector * (r / beta.cos());
        let a1 = info.p_start + info.u1 * setback;
        let b1 = info.p_end + info.u1 * setback;
        let a2 = info.p_start + info.u2 * setback;
        let b2 = info.p_end + info.u2 * setback;
        blends.push(PrismBlend {
            info,
            setback,
            two_beta,
            c_start,
            a1,
            b1,
            a2,
            b2,
        });
    }

    let mut specs = Vec::new();
    for fid in model.body_faces(body)? {
        let pts = crate::edit::planar_polygon(model, fid)?;
        let n = pts.len();
        let a = pts[0];
        let b = pts[1];
        let c = pts[2];
        let pl_frame = Frame::new(a, (b - a).cross(c - a), b - a, &p)?;
        let face_normal = pl_frame.z();

        // Check if any selected edge bounds `fid` (`f1` or `f2`) or has an endpoint on `fid`!
        let mut loop_edges = Vec::new();

        // Map each original polygon vertex `i` (`pts[i]`) to either a `Point(Point3)` or a perpendicular end-cap `Arc`!
        #[derive(Clone)]
        enum PolyCorner {
            Pt(Point3),
            CapArc {
                p_in: Point3,
                p_out: Point3,
                arc: ExactLoopEdge,
            },
        }

        let mut corners = Vec::with_capacity(n);
        for i in 0..n {
            let v_pt = pts[i];
            let prev_pt = pts[(i + n - 1) % n];
            let next_pt = pts[(i + 1) % n];

            // 1. Is one of the polygon sides `(prev_pt -> v_pt)` or `(v_pt -> next_pt)` a selected edge?
            let mut shifted: Option<Point3> = None;
            for bl in &blends {
                if bl.info.f1 == fid {
                    if v_pt.distance(bl.info.p_start) <= p.default_local() * 4.0 {
                        if v_pt.distance(prev_pt) <= bl.setback + p.linear() * 16.0 {
                            return Err(Error::degenerate("fillet setback exceeds polygon side"));
                        }
                        shifted = Some(bl.a1);
                        break;
                    }
                    if v_pt.distance(bl.info.p_end) <= p.default_local() * 4.0 {
                        if v_pt.distance(next_pt) <= bl.setback + p.linear() * 16.0 {
                            return Err(Error::degenerate("fillet setback exceeds polygon side"));
                        }
                        shifted = Some(bl.b1);
                        break;
                    }
                } else if bl.info.f2 == fid {
                    if v_pt.distance(bl.info.p_start) <= p.default_local() * 4.0 {
                        if v_pt.distance(next_pt) <= bl.setback + p.linear() * 16.0 {
                            return Err(Error::degenerate("fillet setback exceeds polygon side"));
                        }
                        shifted = Some(bl.a2);
                        break;
                    }
                    if v_pt.distance(bl.info.p_end) <= p.default_local() * 4.0 {
                        if v_pt.distance(prev_pt) <= bl.setback + p.linear() * 16.0 {
                            return Err(Error::degenerate("fillet setback exceeds polygon side"));
                        }
                        shifted = Some(bl.b2);
                        break;
                    }
                }
            }
            if let Some(sp) = shifted {
                corners.push(PolyCorner::Pt(sp));
                continue;
            }

            // 2. Otherwise, check if `v_pt` is an endpoint of a selected edge perpendicular to `fid`!
            let mut end_arc: Option<PolyCorner> = None;
            for bl in &blends {
                let at_start = v_pt.distance(bl.info.p_start) <= p.default_local() * 4.0;
                let at_end = v_pt.distance(bl.info.p_end) <= p.default_local() * 4.0;
                if !at_start && !at_end {
                    continue;
                }
                let align = face_normal.dot(bl.info.t_hat);
                if align.abs() < 1.0 - p.angular() * 32.0 {
                    return Err(Error::unimplemented(
                        "oblique non-perpendicular end-cap face on general prism fillet",
                    ));
                }
                if v_pt.distance(prev_pt) <= bl.setback + p.linear() * 16.0
                    || v_pt.distance(next_pt) <= bl.setback + p.linear() * 16.0
                {
                    return Err(Error::degenerate(
                        "fillet setback collapses end-cap polygon edge",
                    ));
                }
                if at_start {
                    // `face_normal == -t_hat`: loop arrives at `a2` and leaves from `a1` (`a2 -> a1` = `-u` on `Circle(c_start, +t_hat, n1)`)!
                    let cf = Frame::new(bl.c_start, bl.info.t_hat, bl.info.n1, &p)?;
                    let cir = Circle::new(cf, r, &p)?;
                    end_arc = Some(PolyCorner::CapArc {
                        p_in: bl.a2,
                        p_out: bl.a1,
                        arc: ExactLoopEdge {
                            curve: Curve::Circle(cir),
                            range: ParamRange::bounded(0.0, bl.two_beta),
                            forward: false,
                            is_ring: false,
                        },
                    });
                } else {
                    // `face_normal == +t_hat`: loop arrives at `b1` and leaves from `b2` (`b1 -> b2` = `+u` on `Circle(c_end, +t_hat, n1)`)!
                    let c_end = bl.c_start + bl.info.t_hat * bl.info.length;
                    let cf = Frame::new(c_end, bl.info.t_hat, bl.info.n1, &p)?;
                    let cir = Circle::new(cf, r, &p)?;
                    end_arc = Some(PolyCorner::CapArc {
                        p_in: bl.b1,
                        p_out: bl.b2,
                        arc: ExactLoopEdge {
                            curve: Curve::Circle(cir),
                            range: ParamRange::bounded(0.0, bl.two_beta),
                            forward: true,
                            is_ring: false,
                        },
                    });
                }
                break;
            }
            corners.push(end_arc.unwrap_or(PolyCorner::Pt(v_pt)));
        }

        for i in 0..n {
            let j = (i + 1) % n;
            let end_i = match &corners[i] {
                PolyCorner::Pt(q) => *q,
                PolyCorner::CapArc { p_out, arc, .. } => {
                    loop_edges.push(arc.clone());
                    *p_out
                }
            };
            let start_j = match &corners[j] {
                PolyCorner::Pt(q) => *q,
                PolyCorner::CapArc { p_in, .. } => *p_in,
            };
            if end_i.distance(start_j) > p.linear() * 2.0 {
                loop_edges.push(ExactLoopEdge::line(end_i, start_j, &p)?);
            }
        }

        specs.push(ExactFaceSpec {
            surface: Surface::Plane(Plane::new(pl_frame)),
            sense: Sense::Positive,
            loops: vec![loop_edges],
        });
    }

    // Add each `Surface::Cylinder` blend face:
    for bl in &blends {
        let cyl_frame = Frame::new(bl.c_start, bl.info.t_hat, bl.info.n1, &p)?;
        let cyl_surf = Surface::Cylinder(Cylinder::new(cyl_frame, r, &p)?);
        let c_end = bl.c_start + bl.info.t_hat * bl.info.length;
        let cf_bot = Frame::new(bl.c_start, bl.info.t_hat, bl.info.n1, &p)?;
        let cf_top = Frame::new(c_end, bl.info.t_hat, bl.info.n1, &p)?;

        let bot_arc = ExactLoopEdge {
            curve: Curve::Circle(Circle::new(cf_bot, r, &p)?),
            range: ParamRange::bounded(0.0, bl.two_beta),
            forward: true,
            is_ring: false,
        };
        let rail_2 = ExactLoopEdge::line(bl.a2, bl.b2, &p)?;
        let top_arc = ExactLoopEdge {
            curve: Curve::Circle(Circle::new(cf_top, r, &p)?),
            range: ParamRange::bounded(0.0, bl.two_beta),
            forward: false,
            is_ring: false,
        };
        let rail_1 = ExactLoopEdge::line(bl.b1, bl.a1, &p)?;

        specs.push(ExactFaceSpec {
            surface: cyl_surf,
            sense: Sense::Positive,
            loops: vec![vec![bot_arc, rail_2, top_arc, rail_1]],
        });
    }

    model.transaction(|m| assemble_exact_solid(m, &specs))
}

fn validate_blend_inputs(
    model: &Model,
    body: BodyId,
    edges: &[EdgeId],
    size: f64,
    label: &str,
) -> Result<BTreeSet<EdgeId>> {
    body_check_complete(model, body)?;
    if model.body(body)?.kind != BodyKind::Solid {
        return Err(Error::invalid_argument(
            "blend operation requires a solid body",
        ));
    }
    if edges.is_empty() {
        return Err(Error::invalid_argument("edge selection must not be empty"));
    }
    let p = model.precision();
    if !size.is_finite()
        || (Interval::point(size) - Interval::point(p.linear())).sign() != Some(Sign::Positive)
    {
        return Err(Error::degenerate(format!(
            "{label} must exceed linear precision"
        )));
    }
    let owned: BTreeSet<EdgeId> = model.body_edges(body)?.into_iter().collect();
    let mut selected = BTreeSet::new();
    for &e in edges {
        if !owned.contains(&e) {
            return Err(Error::invalid_argument(
                "selected edge does not belong to body",
            ));
        }
        selected.insert(e);
    }
    Ok(selected)
}

/// Apply a symmetric setback chamfer of `distance` along selected edges of a solid `body`.
/// Supports convex dihedral straight edges (single edges, chains, closed loops, and 3-edge
/// corners) on planar solids as well as circular cap ring edges on right `Cylinder` solids.
pub fn body_chamfer_edges(
    model: &mut Model,
    body: BodyId,
    edges: &[EdgeId],
    distance: f64,
) -> Result<BodyId> {
    let selected = validate_blend_inputs(model, body, edges, distance, "chamfer distance")?;
    if let Some(cyl_info) = detect_cylinder_solid(model, body)? {
        let do_bot = selected.contains(&cyl_info.bot_edge);
        let do_top = selected.contains(&cyl_info.top_edge);
        return chamfer_cylinder_caps(model, &cyl_info, do_bot, do_top, distance);
    }
    let unique: Vec<EdgeId> = selected.into_iter().collect();
    chamfer_planar_solid(model, body, &unique, distance)
}

/// Apply an exact constant-radius rolling-ball fillet of `radius` along selected edges of a
/// solid `body`. Supports any subset of edges on orthogonal blocks (single edges, L-chains,
/// 4-edge face loops, 3-edge `Sphere` corners, and 12-edge rounded boxes), arbitrary-angle
/// convex dihedral edges on prisms/polyhedra, and circular cap ring edges on `Cylinder` solids.
pub fn body_fillet_edges(
    model: &mut Model,
    body: BodyId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BodyId> {
    let selected = validate_blend_inputs(model, body, edges, radius, "fillet radius")?;
    if let Some(cyl_info) = detect_cylinder_solid(model, body)? {
        let do_bot = selected.contains(&cyl_info.bot_edge);
        let do_top = selected.contains(&cyl_info.top_edge);
        return fillet_cylinder_caps(model, &cyl_info, do_bot, do_top, radius);
    }
    if let Some(box_info) = detect_orthogonal_box(model, body)? {
        return fillet_orthogonal_box(model, &box_info, &selected, radius);
    }
    let unique: Vec<EdgeId> = selected.into_iter().collect();
    fillet_disjoint_dihedral_edges(model, body, &unique, radius)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use gensolid_core::Precision;
    use gensolid_math::{Frame, Point2, Point3, Vec3};
    use gensolid_topo::Model;
    use proptest::prelude::*;

    use super::{body_chamfer_edges, body_fillet_edges};
    use crate::{
        body_ask_mass_properties, body_check_complete, body_create_solid_block,
        body_create_solid_cylinder, body_create_solid_prism,
    };

    #[test]
    fn chamfers_on_blocks_prisms_and_cylinder_caps_pass_checks_and_exact_volumes() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        // 1. Single-edge and all-12-edge chamfers on block `(4, 4, 2)`:
        let blk = body_create_solid_block(&mut m, 4.0, 4.0, 2.0, &Frame::WORLD).unwrap();
        let eids = m.body_edges(blk).unwrap();
        // Pick a vertical Z-edge (length = 2.0):
        let z_edge = eids
            .iter()
            .copied()
            .find(|&e| {
                let ed = m.edge(e).unwrap();
                let a = m.vertex(ed.start.unwrap()).unwrap().point;
                let b = m.vertex(ed.end.unwrap()).unwrap().point;
                (a.z - b.z).abs() > 1.5
            })
            .unwrap();
        let ch1 = body_chamfer_edges(&mut m, blk, &[z_edge], 0.4).unwrap();
        body_check_complete(&m, ch1).unwrap();
        let v_ch1 = body_ask_mass_properties(&m, ch1).unwrap().volume;
        // Right triangular prism removed: `0.5 * 0.4 * 0.4 * 2.0 = 0.16` -> `32.0 - 0.16 = 31.84`!
        assert!(
            (v_ch1 - 31.84).abs() <= p.linear() * 500.0,
            "v_ch1 = {v_ch1}"
        );

        // 3-edge trihedral corner chamfer + all-12-edge chamfer:
        let ch_all = body_chamfer_edges(&mut m, blk, &eids, 0.3).unwrap();
        body_check_complete(&m, ch_all).unwrap();
        // Oversized chamfer (`distance = 1.2 > 0.5 * height = 1.0` when all edges selected) must be rejected:
        assert!(body_chamfer_edges(&mut m, blk, &eids, 1.2).is_err());

        // 2. Cylinder cap chamfer (`R = 2.0, H = 4.0`, both caps chamfered by `d = 0.5`):
        let cyl = body_create_solid_cylinder(&mut m, 2.0, 4.0, &Frame::WORLD).unwrap();
        let cyl_edges = m.body_edges(cyl).unwrap();
        let ch_cyl = body_chamfer_edges(&mut m, cyl, &cyl_edges, 0.5).unwrap();
        body_check_complete(&m, ch_cyl).unwrap();
        let v_ch_cyl = body_ask_mass_properties(&m, ch_cyl).unwrap().volume;
        // Middle cylinder `H = 3.0, R = 2.0` + 2 frusta (`R1 = 1.5, R2 = 2.0, h = 0.5`):
        let v_frustum = (PI * 0.5 / 3.0) * (1.5 * 1.5 + 1.5 * 2.0 + 2.0 * 2.0);
        let expected_cyl = PI * 4.0 * 3.0 + 2.0 * v_frustum;
        assert!(
            (v_ch_cyl - expected_cyl).abs() <= 0.001,
            "v_ch_cyl = {v_ch_cyl}, expected {expected_cyl}"
        );
    }

    #[test]
    fn fillets_on_single_edge_top_loop_trihedral_corner_prism_and_cylinder_caps_pass_checks() {
        let p = Precision::DEFAULT;
        let mut m = Model::new(p);

        let blk = body_create_solid_block(&mut m, 4.0, 4.0, 2.0, &Frame::WORLD).unwrap();
        let eids = m.body_edges(blk).unwrap();

        // 1. Single vertical edge (`L = 2.0`, `r = 0.5`): exact volume loss `(1 - π/4) * r^2 * L`!
        let z_edge = eids
            .iter()
            .copied()
            .find(|&e| {
                let ed = m.edge(e).unwrap();
                let a = m.vertex(ed.start.unwrap()).unwrap().point;
                let b = m.vertex(ed.end.unwrap()).unwrap().point;
                (a.z - b.z).abs() > 1.5
            })
            .unwrap();
        let f1 = body_fillet_edges(&mut m, blk, &[z_edge], 0.5).unwrap();
        body_check_complete(&m, f1).unwrap();
        let v_f1 = body_ask_mass_properties(&m, f1).unwrap().volume;
        let expected_f1 = 32.0 - (1.0 - 0.25 * PI) * 0.5 * 0.5 * 2.0;
        assert!(
            (v_f1 - expected_f1).abs() <= 0.001,
            "v_f1 = {v_f1}, expected {expected_f1}"
        );

        // 2. Closed 4-edge top loop (`z = +1.0` edges) using exact 45-degree Steinmetz `Ellipse` miters!
        let top_edges: Vec<_> = eids
            .iter()
            .copied()
            .filter(|&e| {
                let ed = m.edge(e).unwrap();
                let a = m.vertex(ed.start.unwrap()).unwrap().point;
                let b = m.vertex(ed.end.unwrap()).unwrap().point;
                a.z > 0.9 && b.z > 0.9
            })
            .collect();
        assert_eq!(top_edges.len(), 4);
        let f_loop = body_fillet_edges(&mut m, blk, &top_edges, 0.4).unwrap();
        body_check_complete(&m, f_loop).unwrap();

        // 3. 3-edge trihedral corner (`(+2, +2, +1)` corner) with `Surface::Sphere` octant patch + all-12-edge rounded box!
        let corner_pt = Point3::new(2.0, 2.0, 1.0);
        let tri_edges: Vec<_> = eids
            .iter()
            .copied()
            .filter(|&e| {
                let ed = m.edge(e).unwrap();
                let a = m.vertex(ed.start.unwrap()).unwrap().point;
                let b = m.vertex(ed.end.unwrap()).unwrap().point;
                a.distance(corner_pt) <= p.linear() * 10.0
                    || b.distance(corner_pt) <= p.linear() * 10.0
            })
            .collect();
        assert_eq!(tri_edges.len(), 3);
        let f_tri = body_fillet_edges(&mut m, blk, &tri_edges, 0.4).unwrap();
        body_check_complete(&m, f_tri).unwrap();

        let f_all12 = body_fillet_edges(&mut m, blk, &eids, 0.35).unwrap();
        body_check_complete(&m, f_all12).unwrap();
        // Oversized fillet (`r = 1.1 > half_z = 1.0`) must be rejected:
        assert!(body_fillet_edges(&mut m, blk, &eids, 1.1).is_err());

        // 4. Non-90-degree dihedral edge on an equilateral triangular prism (`60-degree` corner -> `2*beta = 120 deg`)!
        let tri_prof = [
            Point2::new(0.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(1.5, 2.598_076_211_353_316),
        ];
        let prism = body_create_solid_prism(&mut m, &tri_prof, 2.5, &Frame::WORLD).unwrap();
        let v_prism = body_ask_mass_properties(&m, prism).unwrap().volume;
        let prism_z_edge = m
            .body_edges(prism)
            .unwrap()
            .into_iter()
            .find(|&e| {
                let ed = m.edge(e).unwrap();
                let a = m.vertex(ed.start.unwrap()).unwrap().point;
                let b = m.vertex(ed.end.unwrap()).unwrap().point;
                (a.z - b.z).abs() > 2.0
            })
            .unwrap();
        let f_prism = body_fillet_edges(&mut m, prism, &[prism_z_edge], 0.3).unwrap();
        body_check_complete(&m, f_prism).unwrap();
        let v_fp = body_ask_mass_properties(&m, f_prism).unwrap().volume;
        assert!(v_fp < v_prism && v_fp > v_prism - 0.5);

        // 5. Cylinder cap rolling-ball `Torus` fillet (`R = 2.0, H = 4.0, r = 0.4` on both caps)!
        let cyl = body_create_solid_cylinder(&mut m, 2.0, 4.0, &Frame::WORLD).unwrap();
        let cyl_edges = m.body_edges(cyl).unwrap();
        let f_cyl = body_fillet_edges(&mut m, cyl, &cyl_edges, 0.4).unwrap();
        body_check_complete(&m, f_cyl).unwrap();
        let v_fcyl = body_ask_mass_properties(&m, f_cyl).unwrap().volume;
        let v_orig_cyl = PI * 4.0 * 4.0;
        assert!(v_fcyl < v_orig_cyl && v_fcyl > v_orig_cyl - 2.5);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(16))]
        #[test]
        fn single_edge_fillets_and_chamfers_in_random_frames_match_exact_volume_loss(
            bx in 2.0f64..5.0,
            by in 2.0f64..5.0,
            bz in 2.0f64..5.0,
            r_frac in 0.08f64..0.38,
            ox in -5.0f64..5.0,
            oy in -5.0f64..5.0,
            oz in -5.0f64..5.0,
            ax in -0.8f64..0.8,
            ay in -0.8f64..0.8,
        ) {
            let p = Precision::DEFAULT;
            let mut m = Model::new(p);
            let frame = Frame::from_axis(Point3::new(ox, oy, oz), Vec3::new(ax, ay, 1.0), &p).unwrap();
            let blk = body_create_solid_block(&mut m, bx, by, bz, &frame).unwrap();
            let min_half = (0.5 * bx).min(0.5 * by).min(0.5 * bz);
            let r = min_half * r_frac;

            let e0 = m.body_edges(blk).unwrap()[0];
            let ed = m.edge(e0).unwrap();
            let edge_len = m
                .vertex(ed.start.unwrap())
                .unwrap()
                .point
                .distance(m.vertex(ed.end.unwrap()).unwrap().point);

            let filleted = body_fillet_edges(&mut m, blk, &[e0], r).unwrap();
            body_check_complete(&m, filleted).unwrap();
            let v_fil = body_ask_mass_properties(&m, filleted).unwrap().volume;
            let expected_fil = bx * by * bz - (1.0 - 0.25 * PI) * r * r * edge_len;
            prop_assert!((v_fil - expected_fil).abs() <= 0.002, "v_fil={v_fil}, exp={expected_fil}");

            let chamfered = body_chamfer_edges(&mut m, blk, &[e0], r).unwrap();
            body_check_complete(&m, chamfered).unwrap();
            let v_ch = body_ask_mass_properties(&m, chamfered).unwrap().volume;
            let expected_ch = bx * by * bz - 0.5 * r * r * edge_len;
            prop_assert!((v_ch - expected_ch).abs() <= p.linear() * 2000.0, "v_ch={v_ch}, exp={expected_ch}");
        }
    }
}
